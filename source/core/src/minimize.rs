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

/// kind of Sobolev weights (Chain_weights of MemRBC.CUDA): wf = (4 / (l^2 (l+1)^2))^p; "physical": 1 / (K_b
/// (l-1)l(l+1)(l+2)/R^4 + c mu l(l+1)/R^2 + c0), normalised to wf_1 = 1; "hessian": min(d) / d from the diagonal d
/// of the Hessian of the Lagrangian (Hutchinson probes), per row (l, m) or per degree l, floored at floor x median
#[derive(Clone, Debug, PartialEq)]
pub enum Weights {
    Power(f64),
    Physical { c: f64, c0: f64 },
    Hessian { nprobe: usize, per_l: bool, floor: f64, c0: Vec<f64> },
}

impl Weights {
    pub fn describe(&self) -> String {
        match self {
            Weights::Power(p) => format!("power-{p}"),
            Weights::Physical { c, c0 } => format!("physical (c = {c}, c0 = {c0})"),
            Weights::Hessian { nprobe, per_l, .. } => format!("Hessian-diagonal (per {}, {nprobe} probes)", if *per_l { "l" } else { "(l, m)" }),
        }
    }
    /// from a command-line / key name: power0, power1, power2 (or 0, 1, 2 ... as power), physical, hessian
    pub fn parse(s: &str) -> Option<Weights> {
        let t = s.trim().to_ascii_lowercase();
        if let Some(p) = t.strip_prefix("power") {
            return p.trim_start_matches(['-', '=', ' ']).parse::<f64>().ok().map(Weights::Power);
        }
        match t.as_str() {
            "physical" => Some(Weights::Physical { c: 1.0, c0: 1.0 }),
            "hessian" => Some(Weights::Hessian { nprobe: 32, per_l: false, floor: 1e-3, c0: Vec::new() }),
            "hessian-l" => Some(Weights::Hessian { nprobe: 32, per_l: true, floor: 1e-3, c0: Vec::new() }),
            _ => t.parse::<f64>().ok().map(Weights::Power),
        }
    }
}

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
                // the SEN reference is recomputed from ARef (ellipsoid of its l = 1 rows), as MemRBC.CUDA Chain_load()
                // does by default (ref_init = TRUE); a stored $ref that differs from it is reported
                let model = Model::new(basis, grid, s.model_par(), s.aref);
                let refnote = match &d.refs {
                    Some(r) if s.sen => {
                        // deviations relative to the scale of the metric (gi12 is often round-off zero: scaled by gi11, gi22)
                        let mx = |v: &[f64]| v.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
                        let gsc = mx(&r[0]).max(mx(&r[2]));
                        let dev1 = |stored: &[f64], f: &dyn Fn(&crate::geom::RefPt) -> f64, sc: f64| model.refs.iter().zip(stored).fold(0.0f64, |m, (p, x)| m.max((f(p) - x).abs())) / sc;
                        let dev = [dev1(&r[0], &|p| p.gi11, gsc), dev1(&r[1], &|p| p.gi12, gsc), dev1(&r[2], &|p| p.gi22, gsc), dev1(&r[3], &|p| p.da, mx(&r[3]))].into_iter().fold(0.0f64, f64::max);
                        if dev > 1e-8 { format!("recomputed from ARef (l = 1) as Chain_load(); the stored $ref differs by {dev:.1e} (rel.)") } else { "recomputed from ARef (l = 1), = stored".into() }
                    }
                    _ if !s.sen => "no (Ws = 0)".into(),
                    _ => "ARef (l = 1)".into(),
                };
                let info = format!(
                    "stored {} grid ({n} points), {} SEN reference, {} Sobolev weights",
                    d.kind,
                    refnote,
                    if d.wf.is_some() { "stored" } else { "power-1" }
                );
                Some(MinModel { model, wf, ai, info })
            }
            None => {
                let n = crate::geom::grid_n(s.l);
                let wf = basis.wf(1.0);
                let model = Model::new(basis, Grid::gls(n), s.model_par(), s.aref);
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
    /// gradient spectrum per spherical-harmonic degree l = 1 .. L (Ctrl+D): for the projected gradient on the Area /
    /// Volume tangent space, sqrt(sum over m and x, y, z of the squares) per l, (1) of the Sobolev gradient
    /// d = S (grad E - J^T lam) (the quantity of |Gp|: sum of squares over l = |Gp|^2) and (2) of the unweighted
    /// g - J^T lam (shows high-l content, e.g. quadrature noise, that S damps). Returns (sobolev, unweighted, |Gp|).
    pub fn gradient_spectrum(&self, a: &[f64], c0: f64) -> (Vec<f64>, Vec<f64>, f64) {
        let ev = self.model.evaluate(a, c0, true);
        let (d, _) = self.project(&ev.grad_e, &[&ev.grad_a, &ev.grad_v]);
        let lmax = self.model.basis.l.iter().copied().max().unwrap_or(0);
        let (mut sob, mut raw) = (vec![0.0; lmax + 1], vec![0.0; lmax + 1]);
        for (i, x) in d.iter().enumerate() {
            let r = i % self.ai;
            let l = self.model.basis.l[r];
            sob[l] += x * x;
            let g = x / self.s(i);
            raw[l] += g * g;
        }
        let gp = sob.iter().sum::<f64>().sqrt();
        (sob.iter().map(|x| x.sqrt()).collect(), raw.iter().map(|x| x.sqrt()).collect(), gp)
    }

    /// the same model (parameters, reference ARef, Sobolev weights) on another integration grid
    pub fn with_grid(&self, grid: Grid, info: String) -> MinModel {
        let model = Model::new(self.model.basis.clone(), grid, self.model.par.clone(), self.model.aref);
        MinModel { model, wf: self.wf.clone(), ai: self.ai, info }
    }

    /// the same model with other Sobolev weights wf (one per coefficient row), described by `desc`
    pub fn with_weights(&self, wf: Vec<f64>, desc: &str) -> MinModel {
        let head = self.info.rsplit_once(", ").map_or(self.info.as_str(), |x| x.0);
        MinModel { model: self.model.clone(), wf, ai: self.ai, info: format!("{head}, {desc} Sobolev weights") }
    }
    /// Sobolev weights of the given kind (Chain_weights of MemRBC.CUDA) for the members `members` = (coefficients,
    /// C0, Area target or area); for the Hessian kind `progress` reports per member and `stop` cancels
    pub fn compute_weights(&self, kind: &Weights, members: &[(Vec<f64>, f64, f64)], progress: &dyn Fn(&str), stop: &dyn Fn() -> bool) -> Result<Vec<f64>, String> {
        let l = &self.model.basis.l;
        let ai = self.ai;
        match kind {
            Weights::Power(p) => Ok(self.model.basis.wf(*p)),
            Weights::Physical { c, c0 } => {
                let a0 = members.iter().map(|m| m.2).sum::<f64>() / members.len().max(1) as f64;
                if !(a0 > 0.0) {
                    return Err("no area for the physical weights".into());
                }
                let r2 = a0 / (4.0 * std::f64::consts::PI);
                let par = &self.model.par;
                let w: Vec<f64> = l
                    .iter()
                    .map(|&l| {
                        let l = l as f64;
                        par.k_b * (l - 1.0) * l * (l + 1.0) * (l + 2.0) / (r2 * r2) + c * par.mu * l * (l + 1.0) / r2 + c0
                    })
                    .collect();
                let wmin = w.iter().copied().fold(f64::INFINITY, f64::min);
                Ok(w.iter().map(|x| wmin / x).collect())
            }
            Weights::Hessian { nprobe, per_l, floor, .. } => {
                // Hutchinson estimate of diag(H_L) of L = E - lam_A A - lam_V V (lam by least squares per member),
                // averaged over the members and over x, y, z per row
                let n = 3 * ai;
                let mut dsum = vec![0.0; n];
                let mut rng: u64 = 0x9E37_79B9_7F4A_7C15;
                let mut next = move || {
                    rng ^= rng << 13;
                    rng ^= rng >> 7;
                    rng ^= rng << 17;
                    rng
                };
                for (k, (a, c0, _)) in members.iter().enumerate() {
                    if stop() {
                        return Err("stopped".into());
                    }
                    progress(&format!("Hessian diagonal: member {} / {} ({} probes)", k + 1, members.len(), nprobe));
                    let ev = self.eval(a, *c0);
                    let j = [&ev.gq[0][..], &ev.gq[1][..]];
                    let mut gram = vec![vec![0.0; 2]; 2];
                    let mut rhs = vec![0.0; 2];
                    for p in 0..2 {
                        for q in 0..2 {
                            gram[p][q] = (0..n).map(|i| j[p][i] * j[q][i]).sum();
                        }
                        rhs[p] = (0..n).map(|i| j[p][i] * ev.ge[i]).sum();
                    }
                    let gi = pinv_sym(&gram);
                    let lam: Vec<f64> = (0..2).map(|p| (0..2).map(|q| gi[p][q] * rhs[q]).sum()).collect();
                    for _ in 0..*nprobe {
                        let v: Vec<f64> = (0..n).map(|_| if next() >> 63 == 0 { 1.0 } else { -1.0 }).collect();
                        let hv = self.model.lagrangian_hvp(a, &v, *c0, &lam);
                        for i in 0..n {
                            dsum[i] += v[i] * hv[i];
                        }
                    }
                }
                let scale = 1.0 / (members.len().max(1) * nprobe.max(&1)) as f64;
                let mut d: Vec<f64> = (0..ai).map(|r| (0..3).map(|b| dsum[b * ai + r]).sum::<f64>() * scale / 3.0).collect();
                if *per_l {
                    let lmax = l.iter().copied().max().unwrap_or(0);
                    let mut s = vec![0.0; lmax + 1];
                    let mut c = vec![0usize; lmax + 1];
                    for r in 0..ai {
                        s[l[r]] += d[r];
                        c[l[r]] += 1;
                    }
                    for r in 0..ai {
                        d[r] = s[l[r]] / c[l[r]] as f64;
                    }
                }
                let mut pos: Vec<f64> = d.iter().copied().filter(|x| *x > 0.0).collect();
                if pos.is_empty() {
                    return Err("the Hessian diagonal is not positive".into());
                }
                pos.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med = if pos.len() % 2 == 1 { pos[pos.len() / 2] } else { 0.5 * (pos[pos.len() / 2 - 1] + pos[pos.len() / 2]) };
                let d: Vec<f64> = d.iter().map(|x| x.max(floor * med)).collect();
                let dmin = d.iter().copied().fold(f64::INFINITY, f64::min);
                Ok(d.iter().map(|x| dmin / x).collect())
            }
        }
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
    /// gradients of Area and Volume (for tests and diagnostics)
    pub fn constraint_gradients(&self, a: &[f64], c0: f64) -> (Vec<f64>, Vec<f64>) {
        let ev = self.eval(a, c0);
        let [ga, gv, _] = ev.gq;
        (ga, gv)
    }
    /// Lagrange multipliers of Area and Volume at `a` (projection of the energy gradient in the Sobolev metric)
    pub fn constraint_multipliers(&self, a: &[f64], c0: f64) -> Vec<f64> {
        let ev = self.eval(a, c0);
        self.project(&ev.ge, &[&ev.gq[0], &ev.gq[1]]).1
    }
    /// |X|_W with W = 1 / wf
    pub fn nw(&self, x: &[f64]) -> f64 {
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

/// a low-eigenvalue mode of the constrained Hessian (Alt+N): eigenvalue mu of H_L v = mu W v on the tangent space
/// of the constraints (rigid rotations removed), W = S^-1 the Sobolev metric; v normalised to |v|_W = 1
#[derive(Clone, Debug)]
pub struct Mode {
    pub mu: f64,
    pub v: Vec<f64>,
    /// |H_L v - mu W v|_W* relative to |mu| + |H_L|, of the Ritz pair
    pub resid: f64,
}

/// eigenvalues (ascending) and eigenvectors (columns) of a small dense symmetric matrix (cyclic Jacobi)
pub(crate) fn sym_eig_dense(m: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = m.len();
    let mut a: Vec<Vec<f64>> = m.to_vec();
    let mut v = vec![vec![0.0; n]; n];
    for (i, r) in v.iter_mut().enumerate() {
        r[i] = 1.0;
    }
    for _ in 0..100 {
        let off: f64 = (0..n).flat_map(|p| (p + 1..n).map(move |q| (p, q))).map(|(p, q)| a[p][q] * a[p][q]).sum();
        let diag: f64 = (0..n).map(|p| a[p][p] * a[p][p]).sum::<f64>().max(1e-300);
        if off < 1e-28 * diag {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * c;
                for r in 0..n {
                    let (arp, arq) = (a[r][p], a[r][q]);
                    a[r][p] = c * arp - sn * arq;
                    a[r][q] = sn * arp + c * arq;
                }
                for r in 0..n {
                    let (apr, aqr) = (a[p][r], a[q][r]);
                    a[p][r] = c * apr - sn * aqr;
                    a[q][r] = sn * apr + c * aqr;
                }
                for r in v.iter_mut() {
                    let (vrp, vrq) = (r[p], r[q]);
                    r[p] = c * vrp - sn * vrq;
                    r[q] = sn * vrp + c * vrq;
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&x, &y| a[x][x].partial_cmp(&a[y][y]).unwrap_or(std::cmp::Ordering::Equal));
    let vals = idx.iter().map(|&i| a[i][i]).collect();
    let vecs = idx.iter().map(|&i| (0..n).map(|r| v[r][i]).collect()).collect();
    (vals, vecs)
}

/// the `k` lowest modes of H_L v = mu W v at the point `a` on the tangent space of the constraint gradients `jc`
/// (rigid rotations removed), Lagrangian multipliers `lam`; Lanczos in the W inner product (see
/// [Session::low_modes]), started from `start` (a previous mode, for tracking) or a smooth random vector
pub fn modes_at(mm: &MinModel, a: &[f64], c0: f64, jc: &[Vec<f64>], lam: &[f64], k: usize, msteps: usize, start: Option<&[f64]>, progress: &dyn Fn(usize, usize), stop: &dyn Fn() -> bool) -> Option<Vec<Mode>> {
    let a = a.to_vec();
    let n = a.len();
    let rot = rotgen(&a, mm.ai);
    let jt: Vec<Vec<f64>> = jc.iter().cloned().chain(rot.into_iter()).collect();
    let mj = jt.len();
    let mut g = vec![vec![0.0; mj]; mj];
    for p in 0..mj {
        for q in 0..mj {
            g[p][q] = (0..n).map(|i| jt[p][i] * mm.s(i) * jt[q][i]).sum();
        }
    }
    let gi = pinv_sym(&g);
    // r (a covector) -> S (r - J^T lam), the W-orthogonal tangent vector
    let proj = |r: &[f64]| -> Vec<f64> {
        let rhs: Vec<f64> = (0..mj).map(|p| (0..n).map(|i| jt[p][i] * r[i] * mm.s(i)).sum()).collect();
        let lam: Vec<f64> = (0..mj).map(|p| (0..mj).map(|q| gi[p][q] * rhs[q]).sum()).collect();
        (0..n).map(|i| mm.s(i) * (r[i] - (0..mj).map(|p| lam[p] * jt[p][i]).sum::<f64>())).collect()
    };
    // a vector x -> its W-orthogonal projection onto the tangent space
    let projv = |x: &[f64]| -> Vec<f64> { proj(&(0..n).map(|i| x[i] / mm.s(i)).collect::<Vec<f64>>()) };
    let lam = lam.to_vec();
    let op = |v: &[f64]| -> Vec<f64> { proj(&mm.model.lagrangian_hvp(&a, v, c0, &lam)) };
    let dim = n.saturating_sub(mj);
    let m = msteps.min(dim).max(1);
    // start: smooth random vector (low degrees weighted by S), projected
    let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    let x0: Vec<f64> = match start {
        Some(v) if v.len() == n => v.to_vec(),
        _ => (0..n).map(|i| rnd() * mm.s(i)).collect(),
    };
    let mut q = projv(&x0);
    let nq = mm.nw(&q);
    if !(nq > 0.0) {
        return Some(Vec::new());
    }
    q.iter_mut().for_each(|x| *x /= nq);
    let mut qs: Vec<Vec<f64>> = vec![q];
    let mut alpha: Vec<f64> = Vec::new();
    let mut beta: Vec<f64> = Vec::new();
    let mut b_last = 0.0;
    for it in 0..m {
        if stop() {
            return None;
        }
        progress(it + 1, m);
        let qj = qs[it].clone();
        let mut w = op(&qj);
        let aj = mm.wdot(&qj, &w);
        alpha.push(aj);
        // full re-orthogonalisation (twice) and back onto the tangent space
        for _ in 0..2 {
            for qi in &qs {
                let c = mm.wdot(qi, &w);
                w.iter_mut().zip(qi).for_each(|(x, y)| *x -= c * y);
            }
        }
        w = projv(&w);
        let b = mm.nw(&w);
        b_last = b;
        if it + 1 == m || !(b > 1e-12 * aj.abs().max(1e-300)) {
            break;
        }
        beta.push(b);
        qs.push(w.iter().map(|x| x / b).collect());
    }
    let kk = alpha.len();
    let mut t = vec![vec![0.0; kk]; kk];
    for i in 0..kk {
        t[i][i] = alpha[i];
        if i + 1 < kk {
            t[i][i + 1] = beta[i];
            t[i + 1][i] = beta[i];
        }
    }
    let (vals, vecs) = sym_eig_dense(&t);
    let hnorm = vals.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
    let mut out = Vec::new();
    for (mu, y) in vals.iter().zip(&vecs).take(k) {
        let mut v = vec![0.0; n];
        for (c, qi) in y.iter().zip(&qs) {
            v.iter_mut().zip(qi).for_each(|(x, z)| *x += c * z);
        }
        let nv = mm.nw(&v).max(1e-300);
        v.iter_mut().for_each(|x| *x /= nv);
        // Ritz residual from the last Lanczos coefficient: beta_m |y_m|
        let resid = b_last * y[kk - 1].abs() / (mu.abs() + hnorm);
        out.push(Mode { mu: *mu, v, resid });
    }
    Some(out)
}

impl Session {
    /// the `k` lowest modes of the Hessian of the Lagrangian L = E - lam . Q (exact Hessian-vector products) at the
    /// present coefficients, on the tangent space of the constraints (Area, Volume, and C when it is held) with the
    /// three rigid rotations removed, in the Sobolev metric W = S^-1: H_L v = mu W v. Lanczos with full
    /// re-orthogonalisation in the W inner product, `msteps` steps (each one Hessian-vector product); `progress`
    /// gets "k / m"; `stop` aborts (None)
    pub fn low_modes(&self, mm: &MinModel, k: usize, msteps: usize, progress: &dyn Fn(usize, usize), stop: &dyn Fn() -> bool) -> Option<Vec<Mode>> {
        let a = self.a.clone();
        let s0 = self.state(mm, &a);
        modes_at(mm, &a, self.c0, &s0.j, &s0.lam, k, msteps, None, progress, stop)
    }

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

    /// switch the C constraint on (C fixed at the present value) or off; the BB history and trust region start
    /// anew, Newton projects onto the constraints again, and a "Constraint" row marks the change in the trace.
    /// Returns false if nothing changed.
    pub fn set_fix_c(&mut self, mm: &MinModel, on: bool) -> bool {
        if on == self.target_c.is_some() {
            return false;
        }
        self.target_c = if on { Some(mm.model.evaluate(&self.a, self.c0, false).energy.curv) } else { None };
        self.reset_metric();
        self.newton_started = false;
        let info = match self.target_c {
            Some(c) => format!("C constraint on: C = {}", crate::rser::fmt_g(c)),
            None => "C constraint off".into(),
        };
        self.mark(mm, "Constraint", info);
        true
    }

    /// new constraint targets (Area, Volume; `c`: Some(Some(C)) C fixed at that value, Some(None) C constraint on at
    /// the present C, None: no C constraint); BB history and trust region start anew, Newton projects onto the new
    /// targets, a "Targets" row marks the change in the trace
    pub fn set_targets(&mut self, mm: &MinModel, av: [f64; 2], c: Option<Option<f64>>) {
        self.target = av;
        self.target_from_file = true;
        self.target_c = c.map(|x| x.unwrap_or_else(|| mm.model.evaluate(&self.a, self.c0, false).energy.curv));
        self.reset_metric();
        self.newton_started = false;
        let info = format!("targets A {} V {}{}", crate::rser::fmt_g(av[0]), crate::rser::fmt_g(av[1]), self.target_c.map(|c| format!(" C {}", crate::rser::fmt_g(c))).unwrap_or_default());
        self.mark(mm, "Targets", info);
    }

    /// mixed precision for the next steps: on (`--precision mixed`) while the last |Gp| is above the switch value
    pub fn use_f32(&self) -> bool {
        crate::geom::mixed_for(self.trace.last().map_or(f64::NAN, |r| r.gpn))
    }

    /// a marker row in the trace (e.g. "Reorient": the parameter sphere was rotated, Ctrl+U) with E, |Gp| and
    /// max|c| at the present coefficients
    pub fn mark(&mut self, mm: &MinModel, method: &'static str, info: String) -> TraceRow {
        self.record(mm, method, info, std::time::Instant::now())
    }

    fn record(&mut self, mm: &MinModel, method: &'static str, info: String, t0: std::time::Instant) -> TraceRow {
        let st = self.state(mm, &self.a.clone());
        let r = TraceRow { step: self.trace.len(), method, e_es: st.e / mm.model.par.es, gpn: st.gpn, cmax: st.cmax, info, seconds: t0.elapsed().as_secs_f64() };
        self.trace.push(r.clone());
        r
    }

    pub(crate) fn push_undo(&mut self) {
        self.undo.push((self.a.clone(), self.trace.len()));
        if self.undo.len() > 200 {
            self.undo.remove(0);
        }
    }

    /// undo the last step; returns false if there is none
    /// forget the BB step history and the trust radius (after the Sobolev weights changed)
    pub fn reset_metric(&mut self) {
        self.bb = BbState::default();
        self.delta = None;
    }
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
        // mixed precision: gradient and trial energy with float32 basis tables; constraints and the recorded state
        // in float64
        let f32 = self.use_f32();
        let (ev, an, e1) = crate::geom::with_f32(f32, || {
            let ev = mm.eval(&a, self.c0);
            let (d, _) = mm.project(&ev.ge, &ev.js(self.targets().len()));
            let an: Vec<f64> = a.iter().zip(&d).map(|(x, y)| x - st.del * y).collect();
            let e1 = mm.energy(&an, self.c0);
            (ev, an, e1)
        });
        let accepted = e1 <= ev.e;
        if accepted {
            a = an;
        }
        a = mm.consiter(a, self.c0, &self.targets(), st.ncons, 1e-7);
        self.a = a;
        let info = if accepted { format!("del {}", st.del) } else { "energy rose: step rejected".into() };
        self.record(mm, "PRSD", if f32 { format!("{info}, mixed precision") } else { info }, t0)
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
        // mixed precision: the BB steps with float32 basis tables, constraints and the recorded state in float64
        let f32 = self.use_f32();
        let _f32 = F32Guard::new(f32);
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
        drop(_f32);
        a = mm.consiter(a, self.c0, &self.targets(), st.ncons, 1e-7);
        self.a = a;
        self.record(mm, "PRSD_BB", format!("{moved_total} BB steps, alpha {:.3e}{}", alpha, if f32 { ", mixed precision" } else { "" }), t0)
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

#[cfg(test)]
mod weights_tests {
    use super::*;

    /// Hutchinson estimate of the Hessian diagonal against the exact diagonal (unit-vector products) on the
    /// L = 12 sample; run with `cargo test --release -p memrbcv-core weights -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn hessian_diagonal_estimate() {
        let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples/L12-stomatoflip.qs2");
        let doc = crate::Doc::from_path(&p).unwrap();
        let mm = doc.min_model().unwrap();
        let a = doc.coef(0).unwrap().to_vec();
        let c0 = doc.c0(0);
        let ai = mm.ai;
        let n = 3 * ai;
        let ev = mm.eval(&a, c0);
        let j = [&ev.gq[0][..], &ev.gq[1][..]];
        let mut gram = vec![vec![0.0; 2]; 2];
        let mut rhs = vec![0.0; 2];
        for p in 0..2 {
            for q in 0..2 {
                gram[p][q] = (0..n).map(|i| j[p][i] * j[q][i]).sum();
            }
            rhs[p] = (0..n).map(|i| j[p][i] * ev.ge[i]).sum();
        }
        let gi = pinv_sym(&gram);
        let lam: Vec<f64> = (0..2).map(|p| (0..2).map(|q| gi[p][q] * rhs[q]).sum()).collect();
        let mut dex = vec![0.0; n];
        for i in 0..n {
            let mut e = vec![0.0; n];
            e[i] = 1.0;
            dex[i] = mm.model.lagrangian_hvp(&a, &e, c0, &lam)[i];
        }
        let row: Vec<f64> = (0..ai).map(|r| (dex[r] + dex[ai + r] + dex[2 * ai + r]) / 3.0).collect();
        let members = vec![(a.clone(), c0, ev.q[0])];
        for np in [16usize, 32, 64] {
            let wf = mm.compute_weights(&Weights::Hessian { nprobe: np, per_l: false, floor: 1e-3, c0: vec![] }, &members, &|_| {}, &|| false).unwrap();
            // exact weights from the exact row diagonal (same floor rule)
            let mut pos: Vec<f64> = row.iter().copied().filter(|x| *x > 0.0).collect();
            pos.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let med = pos[pos.len() / 2];
            let d: Vec<f64> = row.iter().map(|x| x.max(1e-3 * med)).collect();
            let dmin = d.iter().copied().fold(f64::INFINITY, f64::min);
            let wex: Vec<f64> = d.iter().map(|x| dmin / x).collect();
            let lr: Vec<f64> = wf.iter().zip(&wex).map(|(a, b)| (a / b).ln().abs()).collect();
            let med_lr = {
                let mut v = lr.clone();
                v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                v[v.len() / 2]
            };
            println!("probes {np}: |log(wf / wf_exact)| median {:.3}, max {:.3}; exact wf {:.3e} .. 1", med_lr, lr.iter().copied().fold(0.0, f64::max), wex.iter().copied().fold(1.0, f64::min));
        }
    }
}

/// float32 basis tables on this thread while the guard lives (if `on` and mixed precision is enabled)
pub(crate) struct F32Guard(bool);
impl F32Guard {
    pub(crate) fn new(on: bool) -> F32Guard {
        F32Guard(crate::geom::set_f32(on && crate::geom::precision_mixed()))
    }
}
impl Drop for F32Guard {
    fn drop(&mut self) {
        crate::geom::set_f32(self.0);
    }
}
