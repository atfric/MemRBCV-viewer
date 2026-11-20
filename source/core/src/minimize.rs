//! Interactive constrained minimisation of one shape, single steps (port of MemRBC.CUDA, CPU, f64):
//! * `.ch_consiter`       constraint Newton iteration onto Area / Volume targets (Utilities.R)
//! * `.ch_projsteps`      projected Sobolev steepest descent step (PRSD, method "sd"; Utilities.R)
//! * `.ch_projsteps_bb`   Barzilai-Borwein steps with non-monotone line search (PRSD, method "bb"; PRSD_Chain.R)
//! * `Newton_Chain`       one SQP trust-region iteration with projected preconditioned CG (Steihaug), rigid
//!                        rotations projected out (Newton.R); Hessian-vector products by central finite
//!                        differences of the analytic gradient (R: double autograd)
//! Energy, gradients and the Sobolev metric S = diag(wf) are those of MemRBC.CUDA; on a MemChain the stored
//! grid (U, V, wp), the stored SEN reference and the stored weights basis$wf are used.

use crate::geom::{pinv_sym, Basis, Grid, Model};
use crate::shapes::ShapeSet;

#[derive(Clone)]
pub struct MinModel {
    pub model: Model,
    /// Sobolev weights per coefficient row (S = diag(wf), broadcast over x, y, z)
    pub wf: Vec<f64>,
    pub ai: usize,
    /// description of grid / reference / weights
    pub info: String,
}

impl MinModel {
    pub fn from_set(s: &ShapeSet) -> Option<MinModel> {
        let basis = Basis::new(s.l, s.pointsym);
        let ai = basis.ai;
        match &s.min_data {
            Some(d) => {
                let n = d.u.len();
                let grid = Grid { n: 0, nu: 0, nv: 0, u: d.u.clone(), v: d.v.clone(), w: d.w.clone(), faces: Vec::new() };
                let wf = d.wf.clone().unwrap_or_else(|| basis.wf(1.0));
                let model = match &d.refs {
                    Some(r) => Model::with_refs(basis, grid, s.par.clone(), s.aref, r),
                    None => Model::new(basis, grid, s.par.clone(), s.aref),
                };
                let info = format!(
                    "stored {} grid ({n} points), {} SEN reference, {} Sobolev weights",
                    d.kind,
                    if d.refs.is_some() { "stored" } else { "ARef" },
                    if d.wf.is_some() { "stored" } else { "power-1" }
                );
                Some(MinModel { model, wf, ai, info })
            }
            None => {
                let n = crate::geom::grid_n(s.l);
                let wf = basis.wf(1.0);
                let model = Model::new(basis, Grid::gls(n), s.par.clone(), s.aref);
                Some(MinModel { model, wf, ai, info: format!("GLS grid n = {n}, ARef SEN reference, power-1 Sobolev weights") })
            }
        }
    }
    /// energy and gradient norms as R reports them (Sobolev weights wf of the object)
    pub fn evaluate_norms(&self, a: &[f64], c0: f64) -> (crate::geom::Energy, crate::geom::GradNorms) {
        let ev = self.model.evaluate(a, c0, true);
        let (pg, lam) = self.project(&ev.grad_e, &[&ev.grad_a, &ev.grad_v]);
        // Euclidean projection
        let m = 2;
        let j = [&ev.grad_a[..], &ev.grad_v[..]];
        let mut gram = vec![vec![0.0; m]; m];
        let mut rhs = vec![0.0; m];
        for p in 0..m {
            for q in 0..m {
                gram[p][q] = (0..a.len()).map(|i| j[p][i] * j[q][i]).sum();
            }
            rhs[p] = (0..a.len()).map(|i| j[p][i] * ev.grad_e[i]).sum();
        }
        let gi = pinv_sym(&gram);
        let le: Vec<f64> = (0..m).map(|p| (0..m).map(|q| gi[p][q] * rhs[q]).sum()).collect();
        let pe: f64 = (0..a.len()).map(|i| (ev.grad_e[i] - le[0] * j[0][i] - le[1] * j[1][i]).powi(2)).sum::<f64>().sqrt();
        let gn = ev.grad_e.iter().map(|x| x * x).sum::<f64>().sqrt();
        let gp = pg.iter().map(|x| x * x).sum::<f64>().sqrt();
        (ev.energy, crate::geom::GradNorms { gn, gp, gp_euclid: pe, lambda: [lam[0], lam[1]] })
    }
    pub fn energy_only(&self, a: &[f64], c0: f64) -> crate::geom::Energy {
        self.model.evaluate(a, c0, false).energy
    }
    pub fn is_stored(&self) -> bool {
        self.info.starts_with("stored")
    }
    pub(crate) fn s(&self, i: usize) -> f64 {
        self.wf[i % self.ai]
    }
    pub(crate) fn eval(&self, a: &[f64], c0: f64) -> Ev {
        let ev = self.model.evaluate(a, c0, true);
        Ev { e: ev.energy.e, q: [ev.energy.area, ev.energy.volume, ev.energy.curv], ge: ev.grad_e, gq: [ev.grad_a, ev.grad_v, ev.grad_c] }
    }
    pub(crate) fn energy(&self, a: &[f64], c0: f64) -> f64 {
        self.model.evaluate(a, c0, false).energy.e
    }
    /// S g - S J^T lam with lam = (J S J^T)^+ J S g; returns (projected vector, lam)
    pub(crate) fn project(&self, g: &[f64], j: &[&[f64]]) -> (Vec<f64>, Vec<f64>) {
        let m = j.len();
        let mut gram = vec![vec![0.0; m]; m];
        let mut rhs = vec![0.0; m];
        for a in 0..m {
            for b in 0..m {
                gram[a][b] = (0..g.len()).map(|i| j[a][i] * self.s(i) * j[b][i]).sum();
            }
            rhs[a] = (0..g.len()).map(|i| j[a][i] * self.s(i) * g[i]).sum();
        }
        let gi = pinv_sym(&gram);
        let lam: Vec<f64> = (0..m).map(|a| (0..m).map(|b| gi[a][b] * rhs[b]).sum()).collect();
        let d = (0..g.len()).map(|i| self.s(i) * (g[i] - (0..m).map(|k| lam[k] * j[k][i]).sum::<f64>())).collect();
        (d, lam)
    }
    /// |X|_W with W = 1 / wf
    pub(crate) fn nw(&self, x: &[f64]) -> f64 {
        x.iter().enumerate().map(|(i, v)| v * v / self.s(i)).sum::<f64>().sqrt()
    }
    pub(crate) fn wdot(&self, x: &[f64], y: &[f64]) -> f64 {
        x.iter().zip(y).enumerate().map(|(i, (a, b))| a * b / self.s(i)).sum()
    }
    /// constraint Newton iteration (.ch_consiter) onto the targets t = (Area, Volume[, C])
    pub(crate) fn consiter(&self, mut a: Vec<f64>, c0: f64, t: &[f64], ncons: usize, tol_r: f64) -> Vec<f64> {
        let m = t.len();
        for _ in 0..ncons {
            let ev = self.eval(&a, c0);
            let r: Vec<f64> = (0..m).map(|k| ev.q[k] - t[k]).collect();
            if r.iter().fold(0.0f64, |x, v| x.max(v.abs())) < tol_r {
                break;
            }
            let j = ev.js(m);
            let mut gram = vec![vec![0.0; m]; m];
            for p in 0..m {
                for q in 0..m {
                    gram[p][q] = (0..a.len()).map(|i| j[p][i] * self.s(i) * j[q][i]).sum();
                }
            }
            let gi = pinv_sym(&gram);
            let lam: Vec<f64> = (0..m).map(|p| (0..m).map(|q| gi[p][q] * r[q]).sum()).collect();
            for i in 0..a.len() {
                a[i] -= self.s(i) * (0..m).map(|k| lam[k] * j[k][i]).sum::<f64>();
            }
        }
        a
    }
}

pub(crate) struct Ev {
    pub(crate) e: f64,
    /// Area, Volume, C
    pub(crate) q: [f64; 3],
    pub(crate) ge: Vec<f64>,
    /// gradients of Area, Volume, C
    pub(crate) gq: [Vec<f64>; 3],
}

impl Ev {
    /// gradients of the first m constrained quantities
    pub(crate) fn js(&self, m: usize) -> Vec<&[f64]> {
        self.gq[..m].iter().map(|v| &v[..]).collect()
    }
}

/// stopping criterion of repeated minimisation steps: no further step once |Gp| is below this value (bits of an
/// f64; set with `--gp-tol`); single steps typed in the window are always done
static GP_TOL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0x3E01_2E0B_E826_D695); // 5e-10

pub fn gp_tol() -> f64 {
    f64::from_bits(GP_TOL.load(std::sync::atomic::Ordering::Relaxed))
}

pub fn set_gp_tol(x: f64) {
    GP_TOL.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
}

impl Session {
    /// |Gp| of the current point is below the stopping criterion [gp_tol]
    pub fn converged(&self) -> bool {
        self.trace.last().map_or(false, |r| r.gpn.is_finite() && r.gpn < gp_tol())
    }
}

#[derive(Clone, Debug)]
pub struct TraceRow {
    pub step: usize,
    pub method: &'static str,
    pub e_es: f64,
    pub gpn: f64,
    pub cmax: f64,
    pub info: String,
    pub seconds: f64,
}

#[derive(Default)]
struct BbState {
    alpha: Option<f64>,
    a_prev: Option<Vec<f64>>,
    d_prev: Option<Vec<f64>>,
    ehist: Vec<f64>,
}

pub struct Session {
    pub a: Vec<f64>,
    pub c0: f64,
    /// Area, Volume targets
    pub target: [f64; 2],
    /// third constraint: integrated curvature C fixed at this value (inner frames of a chain at equal C0)
    pub target_c: Option<f64>,
    pub target_from_file: bool,
    pub trace: Vec<TraceRow>,
    pub undo: Vec<(Vec<f64>, usize)>,
    /// spicule tip parameters (u, v) per trace row (filled by the viewer after each step; None: not computed)
    pub tips: Vec<Option<Vec<[f64; 2]>>>,
    /// computing time of steps undone in this session (still counted in the total elapsed minimisation time)
    pub undone_seconds: f64,
    bb: BbState,
    delta: Option<(f64, f64)>,
    newton_started: bool,
    pub settings: MinSettings,
}

#[derive(Clone, Copy, Debug)]
pub struct MinSettings {
    pub del: f64,
    pub ncons: usize,
    pub ngrad_bb: usize,
    pub alpha_min: f64,
    pub alpha_max: f64,
    pub bb_tau: f64,
    pub nm: usize,
    pub cg_max: usize,
    pub cg_tol: f64,
    pub ncons_newton: usize,
    pub tol_c: f64,
    /// relative step of the finite-difference Hessian-vector products
    pub fd_eps: f64,
}

impl Default for MinSettings {
    fn default() -> Self {
        // defaults of PRSD_Chain / Newton_Chain
        MinSettings { del: 1e-3, ncons: 2, ngrad_bb: 10, alpha_min: 1e-6, alpha_max: 1e4, bb_tau: 0.1, nm: 8, cg_max: 60, cg_tol: 0.1, ncons_newton: 3, tol_c: 1e-10, fd_eps: 1e-5 }
    }
}

/// state at a point (as `state()` in Newton_Chain)
struct State {
    e: f64,
    ge: Vec<f64>,
    j: Vec<Vec<f64>>,
    lam: Vec<f64>,
    c: Vec<f64>,
    gpn: f64,
    cmax: f64,
}

impl Session {
    /// `fix_c`: also keep the integrated curvature C at its current value (third constraint)
    pub fn new(mm: &MinModel, a: Vec<f64>, c0: f64, target: Option<[f64; 2]>, fix_c: bool) -> Session {
        let en = mm.model.evaluate(&a, c0, false).energy;
        let (target, from_file) = match target {
            Some(t) => (t, true),
            None => ([en.area, en.volume], false),
        };
        let target_c = if fix_c { Some(en.curv) } else { None };
        let mut s = Session { a, c0, target, target_c, target_from_file: from_file, trace: Vec::new(), undo: Vec::new(), tips: Vec::new(), undone_seconds: 0.0, bb: BbState::default(), delta: None, newton_started: false, settings: MinSettings::default() };
        let st = s.state(mm, &s.a.clone());
        s.trace.push(TraceRow { step: 0, method: "start", e_es: st.e / mm.model.par.es, gpn: st.gpn, cmax: st.cmax, info: String::new(), seconds: 0.0 });
        s
    }

    /// constraint targets: Area, Volume and, if fixed, C
    pub fn targets(&self) -> Vec<f64> {
        let mut t = vec![self.target[0], self.target[1]];
        if let Some(c) = self.target_c {
            t.push(c);
        }
        t
    }

    fn state(&self, mm: &MinModel, a: &[f64]) -> State {
        let t = self.targets();
        let m = t.len();
        let ev = mm.eval(a, self.c0);
        let (pg, lam) = mm.project(&ev.ge, &ev.js(m));
        let c: Vec<f64> = (0..m).map(|k| ev.q[k] - t[k]).collect();
        let cmax = c.iter().fold(0.0f64, |x, v| x.max(v.abs()));
        let Ev { e, ge, gq, .. } = ev;
        State { e, gpn: pg.iter().map(|x| x * x).sum::<f64>().sqrt(), cmax, lam, c, ge, j: gq.into_iter().take(m).collect() }
    }

    fn record(&mut self, mm: &MinModel, method: &'static str, info: String, t0: std::time::Instant) -> TraceRow {
        let st = self.state(mm, &self.a.clone());
        let r = TraceRow { step: self.trace.len(), method, e_es: st.e / mm.model.par.es, gpn: st.gpn, cmax: st.cmax, info, seconds: t0.elapsed().as_secs_f64() };
        self.trace.push(r.clone());
        r
    }

    fn push_undo(&mut self) {
        self.undo.push((self.a.clone(), self.trace.len()));
        if self.undo.len() > 200 {
            self.undo.remove(0);
        }
    }

    /// undo the last step; returns false if there is none
    pub fn undo(&mut self) -> bool {
        match self.undo.pop() {
            Some((a, n)) => {
                self.undone_seconds += self.trace.iter().skip(n).map(|r| r.seconds).sum::<f64>();
                self.a = a;
                self.trace.truncate(n);
                self.tips.truncate(n);
                self.bb = BbState::default();
                self.delta = None;
                true
            }
            None => false,
        }
    }

    /// one projected Sobolev steepest descent step with fixed step `del` (PRSD "sd"), between constraint iterations
    pub fn prsd_step(&mut self, mm: &MinModel, progress: &dyn Fn(&str)) -> TraceRow {
        let t0 = std::time::Instant::now();
        self.push_undo();
        let st = self.settings;
        progress("PRSD: constraints");
        let mut a = mm.consiter(self.a.clone(), self.c0, &self.targets(), st.ncons, 1e-7);
        progress("PRSD: gradient step");
        let ev = mm.eval(&a, self.c0);
        let (d, _) = mm.project(&ev.ge, &ev.js(self.targets().len()));
        let an: Vec<f64> = a.iter().zip(&d).map(|(x, y)| x - st.del * y).collect();
        let e1 = mm.energy(&an, self.c0);
        let accepted = e1 <= ev.e;
        if accepted {
            a = an;
        }
        a = mm.consiter(a, self.c0, &self.targets(), st.ncons, 1e-7);
        self.a = a;
        self.record(mm, "PRSD", if accepted { format!("del {}", st.del) } else { "energy rose: step rejected".into() }, t0)
    }

    /// `ngrad_bb` Barzilai-Borwein steps with non-monotone line search (PRSD "bb"), between constraint iterations;
    /// the BB state (step length, last move, energy history) is kept between calls
    pub fn prsd_bb(&mut self, mm: &MinModel, progress: &dyn Fn(&str)) -> TraceRow {
        let t0 = std::time::Instant::now();
        self.push_undo();
        let st = self.settings;
        let mut a = mm.consiter(self.a.clone(), self.c0, &self.targets(), st.ncons, 1e-7);
        let mut alpha = self.bb.alpha.unwrap_or(st.del);
        let mut moved_total = 0;
        for s in 0..st.ngrad_bb {
            progress(&format!("PRSD_BB: step {} / {}", s + 1, st.ngrad_bb));
            let ev = mm.eval(&a, self.c0);
            let (d, _) = mm.project(&ev.ge, &ev.js(self.targets().len()));
            let e0 = ev.e;
            if let (Some(ap), Some(dp)) = (&self.bb.a_prev, &self.bb.d_prev) {
                let sv: Vec<f64> = a.iter().zip(ap).map(|(x, y)| x - y).collect();
                let yv: Vec<f64> = d.iter().zip(dp).map(|(x, y)| x - y).collect();
                let ss = mm.wdot(&sv, &sv);
                let sy = mm.wdot(&sv, &yv);
                let yy = mm.wdot(&yv, &yv);
                let (bb1, bb2) = (ss / sy, sy / yy);
                let mut ab = if bb2 / bb1 < st.bb_tau { bb2 } else { bb1 };
                if !(sy > 0.0) {
                    ab = 2.0 * alpha;
                }
                if ss > 0.0 {
                    alpha = ab;
                }
                alpha = alpha.clamp(st.alpha_min, st.alpha_max);
            }
            self.bb.ehist.push(e0);
            if self.bb.ehist.len() > st.nm {
                let k = self.bb.ehist.len() - st.nm;
                self.bb.ehist.drain(0..k);
            }
            let eref = self.bb.ehist.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let dd = mm.wdot(&d, &d);
            let mut accepted = None;
            for _ in 0..12 {
                let at: Vec<f64> = a.iter().zip(&d).map(|(x, y)| x - alpha * y).collect();
                let e1 = mm.energy(&at, self.c0);
                if e1 <= eref - 1e-4 * alpha * dd {
                    accepted = Some(at);
                    break;
                }
                alpha /= 2.0;
            }
            self.bb.a_prev = Some(a.clone());
            self.bb.d_prev = Some(d);
            self.bb.alpha = Some(alpha);
            match accepted {
                Some(an) => {
                    a = an;
                    moved_total += 1;
                }
                None => break,
            }
        }
        a = mm.consiter(a, self.c0, &self.targets(), st.ncons, 1e-7);
        self.a = a;
        self.record(mm, "PRSD_BB", format!("{moved_total} BB steps, alpha {:.3e}", alpha), t0)
    }

    /// one constrained Newton (SQP trust-region) iteration as Newton_Chain, Hessian-vector products by central
    /// finite differences of the analytic gradient of the Lagrangian
    pub fn newton_fd(&mut self, mm: &MinModel, progress: &dyn Fn(&str)) -> TraceRow {
        self.newton(mm, progress, false)
    }

    /// one Newton iteration as [Session::newton_fd], with exact Hessian-vector products (forward-mode dual numbers
    /// through the analytic gradient, see hvp.rs) instead of finite differences
    pub fn newton_exact(&mut self, mm: &MinModel, progress: &dyn Fn(&str)) -> TraceRow {
        self.newton(mm, progress, true)
    }

    fn newton(&mut self, mm: &MinModel, progress: &dyn Fn(&str), exact: bool) -> TraceRow {
        let t0 = std::time::Instant::now();
        self.push_undo();
        let st = self.settings;
        let n = self.a.len();
        let tol_r = 0.1 * st.tol_c;
        if !self.newton_started {
            progress("Newton: onto the constraint manifold");
            self.a = mm.consiter(self.a.clone(), self.c0, &self.targets(), st.ncons_newton.max(5), tol_r);
            self.newton_started = true;
        }
        let anorm = mm.nw(&self.a);
        let (mut delta, dmax) = self.delta.unwrap_or((1e-2 * anorm, 0.5 * anorm));
        let a = self.a.clone();
        let s0 = self.state(mm, &a);
        // projections with the constraint gradients J and, for the tangential step, the rotation generators
        let rot = rotgen(&a, mm.ai);
        let jt: Vec<Vec<f64>> = s0.j.iter().cloned().chain(rot.into_iter()).collect();
        let gram_inv = |jj: &[Vec<f64>]| -> Vec<Vec<f64>> {
            let m = jj.len();
            let mut g = vec![vec![0.0; m]; m];
            for p in 0..m {
                for q in 0..m {
                    g[p][q] = (0..n).map(|i| jj[p][i] * mm.s(i) * jj[q][i]).sum();
                }
            }
            pinv_sym(&g)
        };
        let gi = gram_inv(&s0.j);
        let git = gram_inv(&jt);
        let proj_with = |r: &[f64], jj: &[Vec<f64>], g: &[Vec<f64>]| -> Vec<f64> {
            let m = jj.len();
            let rhs: Vec<f64> = (0..m).map(|p| (0..n).map(|i| jj[p][i] * r[i] * mm.s(i)).sum()).collect();
            let lam: Vec<f64> = (0..m).map(|p| (0..m).map(|q| g[p][q] * rhs[q]).sum()).collect();
            (0..n).map(|i| mm.s(i) * (r[i] - (0..m).map(|p| lam[p] * jj[p][i]).sum::<f64>())).collect()
        };
        let proj_t = |r: &[f64]| proj_with(r, &jt, &git);
        let lam = s0.lam.clone();
        let c0 = self.c0;
        let m = s0.j.len();
        // gradient of the Lagrangian L = E - lam_A Area - lam_V Volume (- lam_C C)
        let grad_l = |x: &[f64]| -> Vec<f64> {
            let ev = mm.eval(x, c0);
            (0..n).map(|i| ev.ge[i] - (0..m).map(|k| lam[k] * ev.gq[k][i]).sum::<f64>()).collect()
        };
        let gl: Vec<f64> = (0..n).map(|i| s0.ge[i] - (0..m).map(|k| lam[k] * s0.j[k][i]).sum::<f64>()).collect();
        let nhvp = std::cell::Cell::new(0usize);
        let hvp = |v: &[f64]| -> Vec<f64> {
            let nv = mm.nw(v);
            if nv == 0.0 {
                return vec![0.0; n];
            }
            nhvp.set(nhvp.get() + 1);
            if exact {
                return mm.model.lagrangian_hvp(&a, v, c0, &lam);
            }
            let h = st.fd_eps * anorm.max(1e-12) / nv;
            let ap: Vec<f64> = a.iter().zip(v).map(|(x, y)| x + h * y).collect();
            let am: Vec<f64> = a.iter().zip(v).map(|(x, y)| x - h * y).collect();
            let (gp, gm) = (grad_l(&ap), grad_l(&am));
            (0..n).map(|i| (gp[i] - gm[i]) / (2.0 * h)).collect()
        };
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        // normal step onto the constraints, limited to 0.8 Delta
        let rhs: Vec<f64> = (0..m).map(|p| (0..m).map(|q| gi[p][q] * s0.c[q]).sum()).collect();
        let mut pn: Vec<f64> = (0..n).map(|i| -mm.s(i) * (0..m).map(|k| s0.j[k][i] * rhs[k]).sum::<f64>()).collect();
        let sc = (0.8 * delta / (mm.nw(&pn) + 1e-300)).min(1.0);
        pn.iter_mut().for_each(|x| *x *= sc);
        progress("Newton: normal step");
        let hpn = hvp(&pn);
        // tangential step: projected preconditioned CG (Steihaug)
        let mut z = vec![0.0; n];
        let mut r: Vec<f64> = gl.iter().zip(&hpn).map(|(x, y)| x + y).collect();
        let mut y = proj_t(&r);
        let mut d: Vec<f64> = y.iter().map(|v| -v).collect();
        let mut ry = dot(&r, &y);
        let ry0 = ry;
        let rad = (delta * delta - mm.nw(&pn).powi(2)).max(0.0).sqrt();
        let etol = st.cg_tol.min(ry0.abs().sqrt().sqrt()) * ry0.abs().sqrt();
        let mut ncg = 0;
        let mut stop = "max CG";
        for _ in 0..st.cg_max {
            progress(&format!("Newton: CG {} (HVP {})", ncg + 1, nhvp.get() + 1));
            let hd = hvp(&d);
            let kap = dot(&d, &hd);
            let alpha = ry / (kap + 1e-300);
            let ztry: Vec<f64> = z.iter().zip(&d).map(|(a, b)| a + alpha * b).collect();
            let hit = kap <= 0.0 || mm.nw(&ztry) >= rad;
            let step = if hit {
                // tau >= 0 with |z + tau d|_W = Rad
                let qa = mm.wdot(&d, &d);
                let qb = 2.0 * mm.wdot(&z, &d);
                let qc = mm.wdot(&z, &z) - rad * rad;
                (-qb + (qb * qb - 4.0 * qa * qc).max(0.0).sqrt()) / (2.0 * qa + 1e-300)
            } else {
                alpha
            };
            for i in 0..n {
                z[i] += step * d[i];
                r[i] += step * hd[i];
            }
            ncg += 1;
            if hit {
                stop = if kap <= 0.0 { "negative curvature" } else { "trust region" };
                break;
            }
            let ynew = proj_t(&r);
            let rynew = dot(&r, &ynew);
            if rynew.abs().sqrt() <= etol {
                stop = "converged";
                break;
            }
            let beta = rynew / (ry + 1e-300);
            for i in 0..n {
                d[i] = -ynew[i] + beta * d[i];
            }
            ry = rynew;
            y = ynew;
        }
        let _ = &y;
        let p: Vec<f64> = pn.iter().zip(&z).map(|(a, b)| a + b).collect();
        let hz = hvp(&z);
        let hp: Vec<f64> = hpn.iter().zip(&hz).map(|(a, b)| a + b).collect();
        let pred = -(dot(&gl, &p) + 0.5 * dot(&p, &hp));
        progress("Newton: trial point");
        let at: Vec<f64> = a.iter().zip(&p).map(|(x, y)| x + y).collect();
        let at = mm.consiter(at, self.c0, &self.targets(), st.ncons_newton, tol_r);
        let st_t = self.state(mm, &at);
        let ared = s0.e - st_t.e;
        let mut rho = ared / (pred + 1e-300);
        let tiny = pred.abs() < 1e-12 * s0.e.abs();
        let ok = rho > 1e-4 || (ared >= 0.0 && pred <= 0.0) || (tiny && st_t.gpn < s0.gpn);
        let pnorm = mm.nw(&p);
        if tiny && ok {
            rho = 1.0;
        }
        if rho < 0.25 {
            delta = 0.25 * pnorm.max(1e-12);
        } else if rho > 0.75 && pnorm > 0.8 * delta {
            delta = (2.0 * delta).min(dmax);
        }
        self.delta = Some((delta, dmax));
        if ok {
            self.a = at;
        }
        self.record(mm, if exact { "Newton-HVP" } else { "Newton-FD" }, format!("{} rho {:.3}, CG {ncg} ({stop}), HVP {nhvp}, Delta {:.2e}", if ok { "accepted" } else { "rejected" }, rho, delta, nhvp = nhvp.get()), t0)
    }
}

/// generators of rigid rotations about x, y, z: d/dt of A R(t)' (as .ch_rotgen), column-major [ai, 3]
fn rotgen(a: &[f64], ai: usize) -> Vec<Vec<f64>> {
    let (ax, ay, az) = (&a[0..ai], &a[ai..2 * ai], &a[2 * ai..3 * ai]);
    let o = vec![0.0; ai];
    let neg = |v: &[f64]| v.iter().map(|x| -x).collect::<Vec<f64>>();
    let cat = |p: &[f64], q: &[f64], r: &[f64]| [p, q, r].concat();
    vec![cat(&o, &neg(az), ay), cat(az, &o, &neg(ax)), cat(&neg(ay), ax, &o)]
}
