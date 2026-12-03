//! Overdamped Langevin dynamics and MALA (Metropolis-adjusted Langevin algorithm) for the members of a chain:
//! every member is an independent Markov chain at its own C0 and temperature kT, sampling exp(-W/kT) with the
//! penalty energy W = E + rho ((A - A_t)^2 + (V - V_t)^2) of MemRBC.CUDA `MMC()` (rho = $par$rho).
//!
//! One step from x with the Sobolev weights S (mobility, per coefficient row):
//!   y = x - dt S grad W(x) + sqrt(2 kT dt) S^(1/2) xi,   xi ~ N(0, 1)
//! MALA accepts y with probability min(1, exp(-(W(y) - W(x)) / kT) q(x | y) / q(y | x)), q the Gaussian proposal
//! density; without the test (ULA, unadjusted Langevin) every step is taken and the sampled distribution has an
//! O(dt) bias. With the power-1 weights S^(1/2) = 2 / (l (l + 1)): the noise has the l-shape of the MMC proposal,
//! and dt = sd^2 / (96 kT) gives the same variance per coefficient as MMC with step width sd.
//!
//! The random numbers come from one xoshiro256++ generator per member, seeded from the run seed and the member
//! index, so a run is reproducible whatever the number of threads.

use crate::minimize::MinModel;

// ---- random numbers -----------------------------------------------------------------------------------------

/// xoshiro256++ (Blackman & Vigna) with Gaussian numbers by the Box-Muller transform
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
    spare: Option<f64>,
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        // splitmix64 to fill the state
        let mut z = seed;
        let mut next = || {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            x ^ (x >> 31)
        };
        Rng { s: [next(), next(), next(), next()], spare: None }
    }
    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.s;
        let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    /// uniform in [0, 1)
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    /// standard normal
    pub fn normal(&mut self) -> f64 {
        if let Some(x) = self.spare.take() {
            return x;
        }
        let u1 = 1.0 - self.uniform(); // (0, 1]
        let u2 = self.uniform();
        let r = (-2.0 * u1.ln()).sqrt();
        let th = 2.0 * std::f64::consts::PI * u2;
        self.spare = Some(r * th.sin());
        r * th.cos()
    }
}

// ---- preconditioner -------------------------------------------------------------------------------------------

/// constant mobility matrix M = S^(1/2) M_z S^(1/2): the Sobolev weights S (diagonal) and, in the whitened
/// coordinates z = S^(-1/2) x, a reduced mobility c_k < 1 along a few orthonormal directions q_k (the normals of
/// the stiff Area / Volume penalty), M_z = I - sum_k (1 - c_k) q_k q_k^T. Constant during a run, so MALA stays exact.
#[derive(Clone, Debug, Default)]
pub struct Precond {
    pub s: Vec<f64>,
    pub q: Vec<Vec<f64>>,
    pub c: Vec<f64>,
}

impl Precond {
    pub fn diagonal(s: Vec<f64>) -> Precond {
        Precond { s, q: Vec::new(), c: Vec::new() }
    }
    fn zproj(&self, v: &mut [f64], f: impl Fn(f64) -> f64) {
        for (q, &c) in self.q.iter().zip(&self.c) {
            let d: f64 = q.iter().zip(v.iter()).map(|(a, b)| a * b).sum();
            let k = d * (1.0 - f(c));
            for (vi, qi) in v.iter_mut().zip(q) {
                *vi -= k * qi;
            }
        }
    }
    /// M g
    pub fn apply(&self, g: &[f64]) -> Vec<f64> {
        let mut z: Vec<f64> = g.iter().zip(&self.s).map(|(a, s)| a * s.sqrt()).collect();
        self.zproj(&mut z, |c| c);
        z.iter().zip(&self.s).map(|(a, s)| a * s.sqrt()).collect()
    }
    /// M^(1/2) xi (noise with covariance M)
    pub fn noise(&self, xi: &mut [f64]) {
        self.zproj(xi, f64::sqrt);
        for (v, s) in xi.iter_mut().zip(&self.s) {
            *v *= s.sqrt();
        }
    }
    /// r^T M^(-1) r
    pub fn inv_quad(&self, r: &[f64]) -> f64 {
        let mut w: Vec<f64> = r.iter().zip(&self.s).map(|(a, s)| a / s.sqrt()).collect();
        self.zproj(&mut w, |c| 1.0 / c);
        // w now holds M_z^(-1) w0; the quadratic form is w0 . M_z^(-1) w0
        r.iter().zip(&self.s).zip(&w).map(|((a, s), b)| a / s.sqrt() * b).sum()
    }
}

// ---- one step -----------------------------------------------------------------------------------------------

/// a density exp(-W / kT) to sample: W, its gradient and quantities to record (`Info`)
pub trait Target {
    type Info: Clone + Default;
    fn eval(&self, x: &[f64]) -> (f64, Vec<f64>, Self::Info);
}

/// state of one Markov chain
#[derive(Clone, Debug)]
pub struct State<I> {
    pub x: Vec<f64>,
    pub w: f64,
    pub g: Vec<f64>,
    pub info: I,
}

impl<I: Clone + Default> State<I> {
    pub fn new<T: Target<Info = I>>(t: &T, x: Vec<f64>) -> State<I> {
        let (w, g, info) = t.eval(&x);
        State { x, w, g, info }
    }
}

/// one Langevin step (MALA if `mala`): `m` the mobility (preconditioner), `dt` the step, `kt` the temperature.
/// Returns (accepted, acceptance probability; 1 without the test).
pub fn step<T: Target>(t: &T, st: &mut State<T::Info>, m: &Precond, dt: f64, kt: f64, mala: bool, rng: &mut Rng) -> (bool, f64) {
    let n = st.x.len();
    let sig = (2.0 * kt * dt).sqrt();
    let mut xi: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
    let lq_fwd = -0.5 * xi.iter().map(|v| v * v).sum::<f64>();
    m.noise(&mut xi);
    let drift = m.apply(&st.g);
    let y: Vec<f64> = (0..n).map(|i| st.x[i] - dt * drift[i] + sig * xi[i]).collect();
    let (w1, g1, info1) = t.eval(&y);
    if !w1.is_finite() || g1.iter().any(|v| !v.is_finite()) {
        return (false, 0.0);
    }
    let alpha = if mala {
        // reverse proposal density q(x | y)
        let d1 = m.apply(&g1);
        let r: Vec<f64> = (0..n).map(|i| st.x[i] - (y[i] - dt * d1[i])).collect();
        let lq_rev = -m.inv_quad(&r) / (4.0 * kt * dt);
        let la = -(w1 - st.w) / kt + lq_rev - lq_fwd;
        if la >= 0.0 { 1.0 } else { la.exp() }
    } else {
        1.0
    };
    let accept = !mala || rng.uniform() < alpha;
    if accept {
        *st = State { x: y, w: w1, g: g1, info: info1 };
    }
    (accept, alpha)
}

// ---- shapes ---------------------------------------------------------------------------------------------------

/// the penalty energy of a shape: W = E + rho ((A - A_t)^2 + (V - V_t)^2), as MMC() in MemRBC.CUDA
pub struct ShapeTarget<'a> {
    pub mm: &'a MinModel,
    pub c0: f64,
    pub target: [f64; 2],
    pub rho: f64,
}

/// recorded per step: Area, Volume, Curv (C), E
pub type ShapeInfo = [f64; 4];

impl Target for ShapeTarget<'_> {
    type Info = ShapeInfo;
    fn eval(&self, x: &[f64]) -> (f64, Vec<f64>, ShapeInfo) {
        let ev = self.mm.model.evaluate(x, self.c0, true);
        let e = &ev.energy;
        let (da, dv) = (e.area - self.target[0], e.volume - self.target[1]);
        let w = e.e + self.rho * (da * da + dv * dv);
        let (fa, fv) = (2.0 * self.rho * da, 2.0 * self.rho * dv);
        let g: Vec<f64> = (0..x.len()).map(|i| ev.grad_e[i] + fa * ev.grad_a[i] + fv * ev.grad_v[i]).collect();
        (w, g, [e.area, e.volume, e.curv, e.e])
    }
}

/// settings of a run (defaults as MMC() where it applies)
#[derive(Clone, Debug)]
pub struct Settings {
    /// Metropolis test (MALA); false: unadjusted Langevin (ULA)
    pub mala: bool,
    /// start step; 0: the MMC-equivalent value sd^2 / (96 kT) with sd = 0.0065 (or the step of an earlier run)
    pub dt: f64,
    /// steps whose samples are not recorded; during them dt is adapted towards `target_acc` (MALA, `adapt`)
    pub burnin: Option<usize>,
    pub adapt: bool,
    pub target_acc: f64,
    /// penalty factor; None: $par$rho of the object
    pub rho: Option<f64>,
    pub seed: u64,
    /// every `snap_every` steps all members are recorded as a snapshot ($LCh); 0: none
    pub snap_every: usize,
    /// every `sample_every` steps (after the burn-in) A, V, C, E, W and the acceptance are recorded
    pub sample_every: usize,
    /// mobility along the Area / Volume penalty normals: None: reduced to the stiffness of the other modes
    /// (estimated); Some(1.0): plain Sobolev weights
    pub mobility_c: Option<f64>,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { mala: true, dt: 0.0, burnin: None, adapt: true, target_acc: 0.574, rho: None, seed: 1, snap_every: 1000, sample_every: 1, mobility_c: None }
    }
}

/// MMC's default step width sd as a Langevin step: dt = sd^2 / (96 kT)
pub fn dt_from_sd(sd: f64, kt: f64) -> f64 {
    sd * sd / (96.0 * kt)
}

/// one member's chain
#[derive(Clone, Debug)]
pub struct Member {
    pub state: State<ShapeInfo>,
    /// mobility: Sobolev weights, reduced along the Area / Volume penalty normals
    pub precond: Precond,
    pub c0: f64,
    pub target: [f64; 2],
    pub dt: f64,
    pub rng: Rng,
    /// accepted / tried since the end of the burn-in (during the burn-in: since the start)
    pub acc: usize,
    pub tried: usize,
    /// sum of log dt over the second half of the burn-in (adaptation)
    ldt_sum: f64,
    ldt_n: usize,
    /// recorded samples: Area, Volume, Curv, E, W, accepted (0 / 1)
    pub samples: Vec<[f64; 6]>,
}

/// snapshot of all members (an entry of $LCh)
#[derive(Clone, Debug)]
pub struct Snapshot {
    pub step: usize,
    pub phi: Vec<Vec<f64>>,
    pub c0: Vec<f64>,
    pub w: Vec<f64>,
    pub kt: f64,
}

/// a Langevin / MALA run over the members of a chain
#[derive(Clone, Debug)]
pub struct Run {
    pub settings: Settings,
    pub kt: f64,
    pub rho: f64,
    pub steps: usize,
    pub burnin: usize,
    pub dt0: f64,
    pub weights: String,
    pub members: Vec<Member>,
    pub snapshots: Vec<Snapshot>,
    /// steps done
    pub step: usize,
}

impl Run {
    /// a run of `steps` steps from the coefficients `x` with C0 and Area / Volume targets per member
    pub fn new(mm: &MinModel, x: Vec<Vec<f64>>, c0: Vec<f64>, targets: Vec<[f64; 2]>, steps: usize, settings: Settings, kt: f64, rho: f64, dt_prev: Option<Vec<f64>>) -> Run {
        let dt0 = if settings.dt > 0.0 { settings.dt } else { dt_from_sd(0.0065, kt) };
        let burnin = settings.burnin.unwrap_or(steps / 10).min(steps);
        let members = x
            .into_iter()
            .enumerate()
            .map(|(j, a)| {
                let t = ShapeTarget { mm, c0: c0[j], target: targets[j], rho };
                let dt = match (&dt_prev, settings.dt > 0.0) {
                    (Some(d), false) => d.get(j).copied().filter(|v| *v > 0.0).unwrap_or(dt0),
                    _ => dt0,
                };
                let precond = constraint_precond(mm, &a, c0[j], rho, settings.mobility_c);
                Member { state: State::new(&t, a), precond, c0: c0[j], target: targets[j], dt, ldt_sum: 0.0, ldt_n: 0, rng: Rng::new(settings.seed.wrapping_mul(0x9E37_79B9).wrapping_add(j as u64)), acc: 0, tried: 0, samples: Vec::new() }
            })
            .collect();
        let weights = mm.info.rsplit_once(", ").map_or(String::new(), |x| x.1.to_string());
        Run { settings, kt, rho, steps, burnin, dt0, weights, members, snapshots: Vec::new(), step: 0 }
    }

    /// `k` steps of every member (members in parallel: threads per member as for string images)
    pub fn advance(&mut self, mm: &MinModel, k: usize) {
        let k = k.min(self.steps - self.step);
        if k == 0 {
            return;
        }
        let (n, step0) = (self.members.len(), self.step);
        let (kt, rho, burnin) = (self.kt, self.rho, self.burnin);
        let set = self.settings.clone();
        let mixed = crate::geom::precision_mixed();
        let (nt, tpi) = crate::string::parallel_layout(n);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let slots: Vec<std::sync::Mutex<&mut Member>> = self.members.iter_mut().map(std::sync::Mutex::new).collect();
        let work = || {
            // mixed precision: float32 basis tables, float64 sums (the energy differences of the test are accurate
            // to about 1e-8 aJ, far below kT)
            crate::geom::with_threads(tpi, || {
                crate::geom::with_f32(mixed, || loop {
                    let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if j >= n {
                        break;
                    }
                    let mut m = slots[j].lock().unwrap();
                    let t = ShapeTarget { mm, c0: m.c0, target: m.target, rho };
                    for i in 0..k {
                        let st = step0 + i + 1;
                        let m = &mut **m;
                        let (acc, alpha) = step(&t, &mut m.state, &m.precond, m.dt, kt, set.mala, &mut m.rng);
                        m.tried += 1;
                        m.acc += acc as usize;
                        if st <= burnin && set.mala && set.adapt {
                            // log dt follows the acceptance probability towards the target (gain 0.5 at first, so a
                            // start far off is corrected within a few dozen steps, then 0.05); at the end of the burn-in
                            // dt is fixed at the geometric mean over its second half
                            let gain = 0.05 + 0.45 * (-(st as f64) / 50.0).exp();
                            m.dt = (m.dt.ln() + gain * (alpha - set.target_acc)).exp();
                            if 2 * st > burnin {
                                m.ldt_sum += m.dt.ln();
                                m.ldt_n += 1;
                            }
                            if st == burnin && m.ldt_n > 0 {
                                m.dt = (m.ldt_sum / m.ldt_n as f64).exp();
                            }
                        }
                        if st == burnin {
                            m.acc = 0;
                            m.tried = 0;
                        }
                        if st > burnin && (st - burnin) % set.sample_every.max(1) == 0 {
                            let f = m.state.info;
                            m.samples.push([f[0], f[1], f[2], f[3], m.state.w, acc as u8 as f64]);
                        }
                    }
                })
            })
        };
        std::thread::scope(|sc| {
            for _ in 1..nt {
                sc.spawn(&work);
            }
            work();
        });
        drop(slots);
        self.step += k;
        if self.settings.snap_every > 0 && self.step % self.settings.snap_every == 0 {
            self.snapshot();
        }
    }

    fn snapshot(&mut self) {
        self.snapshots.push(Snapshot {
            step: self.step,
            phi: self.members.iter().map(|m| m.state.x.clone()).collect(),
            c0: self.members.iter().map(|m| m.c0).collect(),
            w: self.members.iter().map(|m| m.state.w).collect(),
            kt: self.kt,
        });
    }

    /// steps until the next snapshot or the end, at most `max`
    pub fn next_block(&self, max: usize) -> usize {
        let left = self.steps - self.step;
        let to_snap = if self.settings.snap_every > 0 { self.settings.snap_every - self.step % self.settings.snap_every } else { left };
        // the burn-in ends at a block boundary (acceptance counts restart there)
        let to_burn = if self.step < self.burnin { self.burnin - self.step } else { left };
        left.min(to_snap).min(to_burn).min(max.max(1))
    }

    /// acceptance rate per member (after the burn-in; during it: so far)
    pub fn acc_rate(&self) -> Vec<f64> {
        self.members.iter().map(|m| m.acc as f64 / m.tried.max(1) as f64).collect()
    }

    /// mean and standard deviation of recorded column `c` (0 A, 1 V, 2 C, 3 E, 4 W) per member
    pub fn stats(&self, c: usize) -> Vec<(f64, f64)> {
        self.members
            .iter()
            .map(|m| {
                let n = m.samples.len().max(1) as f64;
                let mu = m.samples.iter().map(|r| r[c]).sum::<f64>() / n;
                let var = m.samples.iter().map(|r| (r[c] - mu).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
                (mu, var.sqrt())
            })
            .collect()
    }
}

/// mobility of a member: the Sobolev weights S, reduced along the normals of the Area / Volume penalty. In the
/// whitened coordinates z = S^(-1/2) x the penalty 2 rho ((grad A . dx)^2 + (grad V . dx)^2) has stiffness kappa_k
/// along two directions q_k; it is far larger than that of the shape modes and would limit the step. The mobility
/// along q_k becomes c_k = kappa_ref / kappa_k (at most 1), kappa_ref the largest stiffness of the energy E in the
/// other directions (power iteration with exact Hessian-vector products, 25 products). `fixed`: c_k given.
pub fn constraint_precond(mm: &MinModel, x: &[f64], c0: f64, rho: f64, fixed: Option<f64>) -> Precond {
    let n = x.len();
    let s: Vec<f64> = (0..n).map(|i| mm.wf[i % mm.ai]).collect();
    if fixed == Some(1.0) || rho <= 0.0 {
        return Precond::diagonal(s);
    }
    let ev = mm.model.evaluate(x, c0, true);
    let sq: Vec<f64> = s.iter().map(|v| v.sqrt()).collect();
    let va: Vec<f64> = (0..n).map(|i| ev.grad_a[i] * sq[i]).collect();
    let vv: Vec<f64> = (0..n).map(|i| ev.grad_v[i] * sq[i]).collect();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    // orthonormal basis of span(va, vv)
    let na = dot(&va, &va).sqrt().max(1e-300);
    let e1: Vec<f64> = va.iter().map(|v| v / na).collect();
    let p = dot(&vv, &e1);
    let r2: Vec<f64> = vv.iter().zip(&e1).map(|(v, e)| v - p * e).collect();
    let nr = dot(&r2, &r2).sqrt();
    let mut basis = vec![e1];
    if nr > 1e-12 * na {
        basis.push(r2.iter().map(|v| v / nr).collect());
    }
    // stiffness matrix of the penalty in that basis: K = 2 rho (B^T va va^T B + B^T vv vv^T B)
    let m = basis.len();
    let pa: Vec<f64> = basis.iter().map(|b| dot(b, &va)).collect();
    let pv: Vec<f64> = basis.iter().map(|b| dot(b, &vv)).collect();
    let k = |i: usize, j: usize| 2.0 * rho * (pa[i] * pa[j] + pv[i] * pv[j]);
    // eigen-decomposition (1 x 1 or symmetric 2 x 2)
    let (lams, vecs): (Vec<f64>, Vec<[f64; 2]>) = if m == 1 {
        (vec![k(0, 0)], vec![[1.0, 0.0]])
    } else {
        let (a, b, d) = (k(0, 0), k(0, 1), k(1, 1));
        let tr = 0.5 * (a + d);
        let disc = (0.25 * (a - d) * (a - d) + b * b).sqrt();
        let (l1, l2) = (tr + disc, tr - disc);
        let th = 0.5 * (2.0 * b).atan2(a - d);
        (vec![l1, l2], vec![[th.cos(), th.sin()], [-th.sin(), th.cos()]])
    };
    let q: Vec<Vec<f64>> = vecs.iter().map(|w| (0..n).map(|i| (0..m).map(|r| w[r] * basis[r][i]).sum()).collect()).collect();
    let c: Vec<f64> = match fixed {
        Some(cf) => vec![cf.clamp(1e-12, 1.0); q.len()],
        None => {
            // largest stiffness of E in the whitened coordinates, orthogonal to the penalty normals
            let proj = |v: &mut Vec<f64>| {
                for qk in &q {
                    let d = dot(qk, v);
                    for (vi, qi) in v.iter_mut().zip(qk) {
                        *vi -= d * qi;
                    }
                }
            };
            let mut rng = Rng::new(12345);
            let mut z: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
            proj(&mut z);
            let mut lam = 0.0;
            for _ in 0..25 {
                let nz = dot(&z, &z).sqrt().max(1e-300);
                z.iter_mut().for_each(|v| *v /= nz);
                let xv: Vec<f64> = (0..n).map(|i| z[i] * sq[i]).collect();
                let h = mm.model.lagrangian_hvp(x, &xv, c0, &[0.0, 0.0]);
                let mut hz: Vec<f64> = (0..n).map(|i| h[i] * sq[i]).collect();
                proj(&mut hz);
                lam = dot(&hz, &z);
                z = hz;
            }
            let kref = lam.abs().max(1e-300);
            lams.iter().map(|&l| (kref / l.max(1e-300)).min(1.0)).collect()
        }
    };
    Precond { s, q, c }
}

