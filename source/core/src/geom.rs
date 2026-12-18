//! Spherical harmonics basis (port of MemRBCV src/ylm.c), Gauss-Legendre x Simpson grid (grid_gls) with its
//! closed triangulation, and the shape model of MemRBCV R/energy.R: geometry, energy (Helfrich + ADE + SEN),
//! analytic gradients and projected gradient norms.

use std::f64::consts::PI;
use std::sync::Arc;

// ------------------------------------------------------------------------------------------------
// basis

#[inline]
fn tri(l: usize, m: usize) -> usize {
    l * (l + 1) / 2 + m
}

/// fully normalised P_lm(cos u), no Condon-Shortley phase
fn legendre_norm(l_max: usize, t: f64, s: f64, p: &mut [f64]) {
    p[0] = 1.0;
    if l_max < 1 {
        return;
    }
    p[tri(1, 1)] = 3f64.sqrt() * s;
    for m in 2..=l_max {
        p[tri(m, m)] = s * ((2.0 * m as f64 + 1.0) / (2.0 * m as f64)).sqrt() * p[tri(m - 1, m - 1)];
    }
    for m in 0..l_max {
        p[tri(m + 1, m)] = (2.0 * m as f64 + 3.0).sqrt() * t * p[tri(m, m)];
    }
    for m in 0..=l_max {
        for l in (m + 2)..=l_max {
            let lm = (l - m) as f64;
            let lp = (l + m) as f64;
            let lf = l as f64;
            let a = ((2.0 * lf - 1.0) * (2.0 * lf + 1.0) / (lm * lp)).sqrt();
            let b = ((2.0 * lf + 1.0) * (lp - 1.0) * (lm - 1.0) / (lm * lp * (2.0 * lf - 3.0))).sqrt();
            p[tri(l, m)] = a * t * p[tri(l - 1, m)] - b * p[tri(l - 2, m)];
        }
    }
}

/// d/du of the normalised Legendre table
fn dtheta(l_max: usize, q: &[f64], r: &mut [f64]) {
    for l in 0..=l_max {
        for m in 0..=l {
            let lf = l as f64;
            let mf = m as f64;
            let val = if m == 0 {
                if l >= 1 { -(0.5 * lf * (lf + 1.0)).sqrt() * q[tri(l, 1)] } else { 0.0 }
            } else {
                let c1 = ((lf + mf) * (lf - mf + 1.0)).sqrt() * if m == 1 { std::f64::consts::SQRT_2 } else { 1.0 };
                let c2 = if m < l { ((lf - mf) * (lf + mf + 1.0)).sqrt() } else { 0.0 };
                0.5 * (c1 * q[tri(l, m - 1)] - if m < l { c2 * q[tri(l, m + 1)] } else { 0.0 })
            };
            r[tri(l, m)] = val;
        }
    }
}

/// Real spherical harmonics basis without l = 0, MemRBC 0.7.0 convention (as Ylm_basis() in R, i.e. with the
/// sign flips of Ylm_u and Ylm_uv applied), optionally restricted to odd l (point symmetry).
#[derive(Clone, Debug)]
pub struct Basis {
    pub l_max: usize,
    pub pointsym: bool,
    /// full-basis column of each used column
    pub cols: Vec<usize>,
    pub l: Vec<usize>,
    pub ai: usize,
    nfull: usize,
}

/// workspace for evaluating the basis at one point
pub struct BasisWork {
    p: Vec<f64>,
    dp: Vec<f64>,
    ddp: Vec<f64>,
    ck: Vec<f64>,
    sk: Vec<f64>,
    full: Vec<f64>,
    /// 6 x ai: Y, Yu, Yv, Yuu, Yuv, Yvv (row-wise blocks)
    pub y: Vec<f64>,
}

impl Basis {
    pub fn new(l_max: usize, pointsym: bool) -> Basis {
        let mut cols = Vec::new();
        let mut l = Vec::new();
        for ll in 1..=l_max {
            if pointsym && ll % 2 == 0 {
                continue;
            }
            for k in -(ll as i64)..=(ll as i64) {
                cols.push(((ll * ll + ll) as i64 + k - 1) as usize);
                l.push(ll);
            }
        }
        let ai = cols.len();
        Basis { l_max, pointsym, cols, l, ai, nfull: (l_max + 1) * (l_max + 1) - 1 }
    }
    pub fn work(&self) -> BasisWork {
        let nt = (self.l_max + 1) * (self.l_max + 2) / 2;
        BasisWork {
            p: vec![0.0; nt],
            dp: vec![0.0; nt],
            ddp: vec![0.0; nt],
            ck: vec![0.0; self.l_max + 1],
            sk: vec![0.0; self.l_max + 1],
            full: vec![0.0; 6 * self.nfull],
            y: vec![0.0; 6 * self.ai],
        }
    }
    /// Sobolev weights wf = (4 / (l^2 (l+1)^2))^power
    pub fn wf(&self, power: f64) -> Vec<f64> {
        self.l.iter().map(|&l| (4.0 / ((l * l * (l + 1) * (l + 1)) as f64)).powf(power)).collect()
    }
    /// evaluate Y, Yu, Yv, Yuu, Yuv, Yvv at (u, v) into w.y (deriv: 0 = only Y, 2 = all)
    pub fn eval(&self, u: f64, v: f64, deriv: usize, w: &mut BasisWork) {
        let l_max = self.l_max;
        let (t, s) = (u.cos(), u.sin());
        legendre_norm(l_max, t, s, &mut w.p);
        if deriv >= 1 {
            dtheta(l_max, &w.p, &mut w.dp);
            dtheta(l_max, &w.dp, &mut w.ddp);
        }
        for k in 0..=l_max {
            w.ck[k] = (k as f64 * v).cos();
            w.sk[k] = (k as f64 * v).sin();
        }
        let sc = 1.0 / (4.0 * PI).sqrt();
        let nf = self.nfull;
        for l in 1..=l_max {
            if self.pointsym && l % 2 == 0 {
                continue;
            }
            for kk in -(l as i64)..=(l as i64) {
                let m = kk.unsigned_abs() as usize;
                let ph = if m % 2 == 1 { -sc } else { sc };
                let trig = if kk >= 0 { w.ck[m] } else { w.sk[m] };
                let mf = m as f64;
                let dtrig = if kk > 0 { -mf * w.sk[m] } else if kk < 0 { mf * w.ck[m] } else { 0.0 };
                let ddtrig = -mf * mf * trig;
                let idx = ((l * l + l) as i64 + kk - 1) as usize;
                let p = ph * w.p[tri(l, m)];
                w.full[idx] = p * trig;
                if deriv >= 1 {
                    let dp = ph * w.dp[tri(l, m)];
                    let ddp = ph * w.ddp[tri(l, m)];
                    w.full[nf + idx] = -(dp * trig); // Ylm_u = -Y_u (R wrapper)
                    w.full[2 * nf + idx] = p * dtrig;
                    w.full[3 * nf + idx] = ddp * trig;
                    w.full[4 * nf + idx] = -(dp * dtrig); // Ylm_uv = -Y_uv
                    w.full[5 * nf + idx] = p * ddtrig;
                }
            }
        }
        let nd = if deriv >= 1 { 6 } else { 1 };
        for d in 0..nd {
            for (j, &c) in self.cols.iter().enumerate() {
                w.y[d * self.ai + j] = w.full[d * nf + c];
            }
        }
    }
}

// ------------------------------------------------------------------------------------------------
// grid

#[derive(Clone, Debug)]
pub struct Grid {
    pub n: usize,
    pub nu: usize,
    pub nv: usize,
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub w: Vec<f64>,
    /// triangles (0-based, outward)
    pub faces: Vec<[u32; 3]>,
}

/// standard grid size for degree L (MemRBC.CUDA Grid_size): n = 5 (L + 1) + 2, even
pub fn grid_n(l: usize) -> usize {
    let mut n = 5 * (l + 1) + 2;
    if n % 2 == 1 {
        n += 1;
    }
    n
}

pub(crate) fn gauss_legendre(n: usize, a: f64, b: f64) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 0.0;
        for _ in 0..100 {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 0..n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j as f64 + 1.0) * z * p2 - j as f64 * p3) / (j as f64 + 1.0);
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    // ascending
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| x[i].partial_cmp(&x[j]).unwrap());
    let xs = idx.iter().map(|&i| (b - a) / 2.0 * x[i] + (a + b) / 2.0).collect();
    let ws = idx.iter().map(|&i| (b - a) / 2.0 * w[i]).collect();
    (xs, ws)
}

impl Grid {
    /// Gauss-Legendre (u) x Simpson (v) grid "GLS" / RGrid, as grid_gls(n) in MemRBCV
    /// Fibonacci grid as MemRBC.CUDA Grid_Fibonacci(n) (type "WGrid"): weights wp = 4 pi / n / sin(U) for the
    /// parametric integrands (no triangulation)
    pub fn fibonacci(n: usize) -> Grid {
        let ga = PI * (3.0 - 5f64.sqrt());
        let (mut u, mut v, mut w) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            let y = 1.0 - (i as f64 / (n - 1) as f64) * 2.0;
            let r = (1.0 - y * y).max(0.0).sqrt();
            let th = ga * i as f64;
            let x = [th.cos() * r, y, th.sin() * r];
            let nn = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let uu = (x[2] / nn).clamp(-1.0, 1.0).acos();
            u.push(uu);
            v.push(x[1].atan2(x[0]) + PI);
            w.push(4.0 * PI / n as f64 / uu.sin());
        }
        Grid { n: 0, nu: 0, nv: 0, u, v, w, faces: Vec::new() }
    }

    pub fn gls(n: usize) -> Grid {
        let n = if n % 2 == 1 { n + 1 } else { n }.max(4);
        let nu = n;
        let nv = n + 1;
        let (gx, gw) = gauss_legendre(nu, 0.0, PI);
        let n1 = n / 2;
        let mut wy = vec![0.0; nv];
        wy[0] = 1.0;
        wy[nv - 1] = 1.0;
        for k in 1..=n1 {
            wy[2 * k - 1] = 4.0;
        }
        for k in 1..n1 {
            wy[2 * k] = 2.0;
        }
        let h = (2.0 * PI / n1 as f64) / 6.0;
        for x in wy.iter_mut() {
            *x *= h;
        }
        let mut u = Vec::with_capacity(nu * nv);
        let mut v = Vec::with_capacity(nu * nv);
        let mut w = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            let vj = 2.0 * PI * j as f64 / (nv - 1) as f64;
            for i in 0..nu {
                u.push(gx[i]);
                v.push(vj);
                w.push(gw[i] * wy[j]);
            }
        }
        // triangulation (column nv-1 is the seam duplicate of column 0)
        let id = |i: usize, j: usize| -> u32 { (i + (j % (nv - 1)) * nu) as u32 };
        let mut f = Vec::new();
        for j in 0..nv - 1 {
            for i in 0..nu - 1 {
                f.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
                f.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
            }
        }
        for jc in 1..nv - 2 {
            f.push([id(0, 0), id(0, jc), id(0, jc + 1)]);
            f.push([id(nu - 1, 0), id(nu - 1, jc + 1), id(nu - 1, jc)]);
        }
        // outward orientation on the unit sphere
        let xs: Vec<[f64; 3]> = (0..u.len()).map(|k| [u[k].sin() * v[k].cos(), u[k].sin() * v[k].sin(), u[k].cos()]).collect();
        for t in f.iter_mut() {
            let (a, b, c) = (xs[t[0] as usize], xs[t[1] as usize], xs[t[2] as usize]);
            let nr = cross(sub(b, a), sub(c, a));
            let s = [a[0] + b[0] + c[0], a[1] + b[1] + c[1], a[2] + b[2] + c[2]];
            if dot(nr, s) < 0.0 {
                t.swap(1, 2);
            }
        }
        Grid { n, nu, nv, u, v, w, faces: f }
    }
    pub fn ndof(&self) -> usize {
        self.u.len()
    }
}

#[inline]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn mul(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

// ------------------------------------------------------------------------------------------------
// model

#[derive(Clone, Debug)]
pub struct Params {
    pub k_b: f64,
    pub k_ade: f64,
    pub ka: f64,
    pub mu: f64,
    pub a2: f64,
    pub a3: f64,
    pub a4: f64,
    pub b0: f64,
    pub b1: f64,
    pub b2: f64,
    pub es: f64,
    pub rho: f64,
}

impl Default for Params {
    fn default() -> Self {
        Params { k_b: 0.2, k_ade: 0.2, ka: 5.0, mu: 2.5, a2: 1.0, a3: -2.0, a4: 8.0, b0: 1.0, b1: 0.7, b2: 0.75, es: 20.5912037848254, rho: 50.0 }
    }
}

impl Params {
    pub const NAMES: [&'static str; 12] = ["K_b", "K_ADE", "Ka", "mu", "a2", "a3", "a4", "b0", "b1", "b2", "Es", "rho"];
    pub fn get_mut(&mut self, n: &str) -> Option<&mut f64> {
        Some(match n {
            "K_b" => &mut self.k_b,
            "K_ADE" => &mut self.k_ade,
            "Ka" => &mut self.ka,
            "mu" => &mut self.mu,
            "a2" => &mut self.a2,
            "a3" => &mut self.a3,
            "a4" => &mut self.a4,
            "b0" => &mut self.b0,
            "b1" => &mut self.b1,
            "b2" => &mut self.b2,
            "Es" => &mut self.es,
            "rho" => &mut self.rho,
            _ => return None,
        })
    }
    pub fn values(&self) -> [f64; 12] {
        [self.k_b, self.k_ade, self.ka, self.mu, self.a2, self.a3, self.a4, self.b0, self.b1, self.b2, self.es, self.rho]
    }
}

pub fn aref_standard() -> [[f64; 3]; 3] {
    // matrix(c(7.731, 0, 0, 0, 0, 7.731, 0, 5.076, 0), 3, 3): rows = l=1 coefficients, columns = x, y, z
    [[7.731, 0.0, 0.0], [0.0, 0.0, 5.076], [0.0, 7.731, 0.0]]
}

#[derive(Clone, Debug, Default)]
pub struct Energy {
    pub e: f64,
    pub e_es: f64,
    pub wb: f64,
    pub w_h: f64,
    pub w_ade: f64,
    pub ws: f64,
    pub area: f64,
    pub volume: f64,
    pub curv: f64,
    /// reduced volume 6 sqrt(pi) V / A^1.5
    pub v_red: f64,
}

#[derive(Clone, Debug, Default)]
pub struct GradNorms {
    pub gn: f64,
    pub gp: f64,
    pub gp_euclid: f64,
    pub lambda: [f64; 2],
}

/// evaluation of one shape on a grid
#[derive(Clone, Debug, Default)]
pub struct ShapeEval {
    pub x: Vec<[f32; 3]>,
    pub h: Vec<f32>,
    /// Gaussian curvature K = k1 k2 per point (k1 + k2 = h)
    pub kg: Vec<f32>,
    pub alpha: Vec<f32>,
    pub beta: Vec<f32>,
    pub energy: Energy,
    pub grad: Option<GradNorms>,
    /// analytic gradients [ai, 3] column-major (only with_grad): E, Area, Volume, Curv
    pub grad_e: Vec<f64>,
    pub grad_a: Vec<f64>,
    pub grad_v: Vec<f64>,
    pub grad_c: Vec<f64>,
}

/// SEN reference per grid point: gi11, gi12 (already x2 as in R: -2F/D), gi22, dA
#[derive(Clone, Debug)]
pub(crate) struct RefPt {
    pub(crate) gi11: f64,
    pub(crate) gi12: f64,
    pub(crate) gi22: f64,
    pub(crate) da: f64,
}

#[derive(Clone)]
pub struct Model {
    pub basis: Basis,
    pub grid: Grid,
    pub par: Params,
    pub aref: [[f64; 3]; 3],
    pub(crate) refs: Vec<RefPt>,
    /// basis values on the grid, computed once (shared by clones, which keep basis and grid)
    pub(crate) tables: Arc<Tables>,
}

// ------------------------------------------------------------------------------------------------
// basis tables and precision

/// cached basis values Y, Yu, Yv, Yuu, Yuv, Yvv at every grid point (point-major: 6 x ai per point), in float64
/// and, for mixed precision, in float32. Built at the second evaluation of a model (a single view, e.g. in the
/// Explorer preview, needs none) and only up to [TABLE_MAX_BYTES] each; otherwise the basis is evaluated on the fly.
#[derive(Default)]
pub(crate) struct Tables {
    calls: std::sync::atomic::AtomicUsize,
    t64: std::sync::OnceLock<Option<Arc<Vec<f64>>>>,
    t32: std::sync::OnceLock<Option<Arc<Vec<f32>>>>,
}

/// largest basis table kept per model and precision (bytes)
pub const TABLE_MAX_BYTES: usize = 1 << 30;

/// a basis table of one precision
pub(crate) enum Tab {
    None,
    D(Arc<Vec<f64>>),
    S(Arc<Vec<f32>>),
}

/// number type of a basis table
pub(crate) trait TabVal: Copy + Send + Sync + Default + std::ops::Mul<Output = Self> + std::ops::AddAssign + 'static {
    /// grid points summed in this type before they are added to the float64 sums
    const BLOCK: usize;
    fn f(self) -> f64;
    fn of(x: f64) -> Self;
}
impl TabVal for f64 {
    const BLOCK: usize = usize::MAX;
    #[inline(always)]
    fn f(self) -> f64 {
        self
    }
    #[inline(always)]
    fn of(x: f64) -> f64 {
        x
    }
}
impl TabVal for f32 {
    const BLOCK: usize = 32;
    #[inline(always)]
    fn f(self) -> f64 {
        self as f64
    }
    #[inline(always)]
    fn of(x: f64) -> f32 {
        x as f32
    }
}

/// sum of y[j] * a[j] in float64 with 8 independent partial sums (lets the compiler use SIMD; the order of the
/// additions is fixed, so results do not depend on the machine)
#[inline(always)]
pub(crate) fn dot_mixed<T: TabVal>(y: &[T], a: &[f64]) -> f64 {
    let n = y.len().min(a.len());
    let (y, a) = (&y[..n], &a[..n]);
    let mut acc = [0.0f64; 8];
    let n8 = n / 8 * 8;
    for (yc, ac) in y[..n8].chunks_exact(8).zip(a[..n8].chunks_exact(8)) {
        for u in 0..8 {
            acc[u] += yc[u].f() * ac[u];
        }
    }
    let mut s = ((acc[0] + acc[4]) + (acc[1] + acc[5])) + ((acc[2] + acc[6]) + (acc[3] + acc[7]));
    for j in n8..n {
        s += y[j].f() * a[j];
    }
    s
}

static MIXED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
/// |Gp| below which mixed precision switches to float64 (bits of an f64)
static MIXED_SWITCH: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0x3F50_624D_D2F1_A9FC); // 1e-3

/// mixed precision of the minimisers (`--precision mixed`, Ctrl+Shift+P): float32 basis tables with float64 sums
/// while |Gp| > `switch` (None: keep the present value)
pub fn set_precision_mixed(on: bool, switch: Option<f64>) {
    MIXED.store(on, std::sync::atomic::Ordering::Relaxed);
    if let Some(x) = switch {
        MIXED_SWITCH.store(x.to_bits(), std::sync::atomic::Ordering::Relaxed);
    }
}
pub fn precision_mixed() -> bool {
    MIXED.load(std::sync::atomic::Ordering::Relaxed)
}
pub fn mixed_switch() -> f64 {
    f64::from_bits(MIXED_SWITCH.load(std::sync::atomic::Ordering::Relaxed))
}
/// mixed precision is on and a state with projected gradient norm `gpn` is still far from convergence
pub fn mixed_for(gpn: f64) -> bool {
    // an unknown norm (NaN, e.g. before the first string iteration) counts as far from convergence
    precision_mixed() && !(gpn <= mixed_switch())
}

thread_local! {
    static USE_F32: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// run `f` with float32 basis tables in the evaluations on this thread if `on` (and mixed precision is enabled);
/// energies, areas, volumes and gradients are still summed and returned in float64
pub fn with_f32<R>(on: bool, f: impl FnOnce() -> R) -> R {
    let on = on && precision_mixed();
    let old = USE_F32.with(|s| s.replace(on));
    let r = f();
    USE_F32.with(|s| s.set(old));
    r
}
/// set the float32 flag of this thread; returns the previous value
pub(crate) fn set_f32(on: bool) -> bool {
    USE_F32.with(|s| s.replace(on))
}
/// float32 tables are used by the evaluations on this thread
pub fn f32_active() -> bool {
    USE_F32.with(|s| s.get())
}

/// the CPU has AVX2 (wider vectors for the sums over the basis; no FMA, so the results equal those without AVX2)
#[cfg(target_arch = "x86_64")]
pub(crate) fn has_avx2() -> bool {
    static AVX2: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *AVX2.get_or_init(|| std::is_x86_feature_detected!("avx2") && std::env::var_os("MEMRBCV_NO_AVX2").is_none())
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn points_avx2<T: TabVal>(m: &Model, lo: usize, hi: usize, tab: Option<&[T]>, a: &[f64], with_grad: bool) -> Part {
    m.points::<T>(lo, hi, tab, a, with_grad)
}

/// results of pass 1 over a range of grid points
struct Part {
    x: Vec<[f32; 3]>,
    h: Vec<f32>,
    kg: Vec<f32>,
    al: Vec<f32>,
    be: Vec<f32>,
    sums: [f64; 5], // area, volume, curv, h2bc, ws
    g: Vec<f64>,    // 5 quantities x [ai, 3]: A, V, C, H2, Ws
}

/// a float64 slice as &[T] when T is f64 (checked: panics otherwise, which cannot happen, as the float32 path always
/// has a table)
fn unsafe_cast<T: TabVal>(y: &[f64]) -> &[T] {
    assert!(std::any::TypeId::of::<T>() == std::any::TypeId::of::<f64>(), "float32 evaluation without a basis table");
    // SAFETY: T is f64 (checked above), so layout and alignment are identical
    unsafe { std::slice::from_raw_parts(y.as_ptr() as *const T, y.len()) }
}

/// coefficient matrix A [ai, 3] stored column-major as in R (A[k + c * ai])
pub type Coef<'a> = &'a [f64];

/// number of worker threads set with `--threads` (0: automatic)
static NTHREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// limit the worker threads of the energy / gradient evaluations (0: automatic, all logical CPUs up to 16)
pub fn set_nthreads(n: usize) {
    NTHREADS.store(n, std::sync::atomic::Ordering::Relaxed);
}

thread_local! {
    /// worker threads of the evaluations on this thread (0: global setting); set by callers that parallelise over
    /// shapes themselves
    static LOCAL_NT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// run `f` with serial evaluations on the current thread
pub fn serial<R>(f: impl FnOnce() -> R) -> R {
    with_threads(1, f)
}

/// run `f` with `k` worker threads per evaluation on the current thread
pub fn with_threads<R>(k: usize, f: impl FnOnce() -> R) -> R {
    let old = LOCAL_NT.with(|s| s.replace(k.max(1)));
    let r = f();
    LOCAL_NT.with(|s| s.set(old));
    r
}

/// worker threads used per evaluation
pub fn nthreads() -> usize {
    let l = LOCAL_NT.with(|s| s.get());
    if l > 0 {
        return l;
    }
    match NTHREADS.load(std::sync::atomic::Ordering::Relaxed) {
        0 => std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(16),
        n => n,
    }
}

/// all threads available to work that runs several evaluations side by side (--threads, else all logical CPUs,
/// without the limit of 16 of a single evaluation)
pub fn total_threads() -> usize {
    match NTHREADS.load(std::sync::atomic::Ordering::Relaxed) {
        0 => std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
        n => n,
    }
}

/// run `f(lo, hi)` over 0..n in parallel and return the results in index order. The range is cut into about 8
/// chunks per thread that the threads take as they become free, so a slower core (busy with other work, an
/// efficiency core, a lower clock) does not hold up the others; the result does not depend on the scheduling.
pub(crate) fn par_chunks<R: Send>(n: usize, f: impl Fn(usize, usize) -> R + Sync) -> Vec<R> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let nt = nthreads().min(n / 64 + 1).max(1);
    let nch = if nt == 1 { 1 } else { (nt * 8).min(n.div_ceil(64)).max(nt) };
    let chunk = n.div_ceil(nch).max(1);
    let nch = n.div_ceil(chunk).max(1);
    let next = AtomicUsize::new(0);
    let slots: Vec<std::sync::Mutex<Option<R>>> = (0..nch).map(|_| std::sync::Mutex::new(None)).collect();
    let work = || loop {
        let c = next.fetch_add(1, Ordering::Relaxed);
        if c >= nch {
            break;
        }
        let r = f(c * chunk, ((c + 1) * chunk).min(n));
        *slots[c].lock().unwrap() = Some(r);
    };
    if nt == 1 {
        work();
    } else {
        std::thread::scope(|sc| {
            for _ in 1..nt {
                sc.spawn(&work);
            }
            work();
        });
    }
    slots.into_iter().map(|m| m.into_inner().unwrap().unwrap()).collect()
}

impl Model {
    /// use the basis tables of `other` when basis and grid points are the same (the tables depend on nothing else)
    pub(crate) fn share_tables(&mut self, other: &Model) {
        if self.basis.l_max == other.basis.l_max && self.basis.pointsym == other.basis.pointsym && self.grid.u == other.grid.u && self.grid.v == other.grid.v {
            self.tables = other.tables.clone();
        }
    }

    pub fn new(basis: Basis, grid: Grid, par: Params, aref: [[f64; 3]; 3]) -> Model {
        let b1 = Basis::new(1, false);
        let mut w = b1.work();
        let refs = (0..grid.ndof())
            .map(|k| {
                b1.eval(grid.u[k], grid.v[k], 1, &mut w);
                let mut ru = [0.0; 3];
                let mut rv = [0.0; 3];
                for c in 0..3 {
                    for j in 0..3 {
                        ru[c] += w.y[3 + j] * aref[j][c];
                        rv[c] += w.y[6 + j] * aref[j][c];
                    }
                }
                let e = dot(ru, ru);
                let f = dot(ru, rv);
                let g = dot(rv, rv);
                let d = e * g - f * f;
                RefPt { gi11: g / d, gi12: -2.0 * f / d, gi22: e / d, da: d.sqrt() }
            })
            .collect();
        Model { basis, grid, par, aref, refs, tables: Arc::new(Tables::default()) }
    }

    /// as [Model::new] with a SEN reference given per grid point (gi11, gi12 = -2F/D, gi22, dA), e.g. stored in a
    /// MemRBC.CUDA chain
    pub fn with_refs(basis: Basis, grid: Grid, par: Params, aref: [[f64; 3]; 3], refs: &[Vec<f64>; 4]) -> Model {
        let mut m = Model::new(basis, grid, par, aref);
        for (k, r) in m.refs.iter_mut().enumerate() {
            *r = RefPt { gi11: refs[0][k], gi12: refs[1][k], gi22: refs[2][k], da: refs[3][k] };
        }
        m
    }

    /// the basis table to use: float32 if requested on this thread ([with_f32]), else float64; built at the second
    /// evaluation of this model (see [Tables])
    pub(crate) fn table(&self) -> Tab {
        let t = &self.tables;
        let calls = t.calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let (ai, nd) = (self.basis.ai, self.grid.ndof());
        let n = 6 * ai * nd;
        if f32_active() {
            if let Some(Some(x)) = t.t32.get().or_else(|| (n * 4 <= TABLE_MAX_BYTES).then(|| t.t32.get_or_init(|| Some(Arc::new(self.build_table::<f32>()))))) {
                if x.len() == n {
                    return Tab::S(x.clone());
                }
            }
        }
        if let Some(x) = t.t64.get() {
            return match x {
                Some(x) if x.len() == n => Tab::D(x.clone()),
                _ => Tab::None,
            };
        }
        if calls >= 1 && n * 8 <= TABLE_MAX_BYTES {
            if let Some(x) = t.t64.get_or_init(|| Some(Arc::new(self.build_table::<f64>()))) {
                return Tab::D(x.clone());
            }
        }
        Tab::None
    }

    fn build_table<T: TabVal>(&self) -> Vec<T> {
        let ai = self.basis.ai;
        let parts = par_chunks(self.grid.ndof(), |lo, hi| {
            let mut w = self.basis.work();
            let mut out = Vec::with_capacity(6 * ai * (hi - lo));
            for k in lo..hi {
                self.basis.eval(self.grid.u[k], self.grid.v[k], 2, &mut w);
                out.extend(w.y.iter().map(|&x| T::of(x)));
            }
            out
        });
        parts.concat()
    }

    /// energy, fields and (optionally) analytic gradients / gradient norms of one shape
    pub fn evaluate(&self, a: Coef, c0: f64, with_grad: bool) -> ShapeEval {
        let ai = self.basis.ai;
        assert_eq!(a.len(), 3 * ai);
        let nd = self.grid.ndof();
        let tab = self.table();
        let parts: Vec<Part> = par_chunks(nd, |lo, hi| match &tab {
            Tab::D(t) => self.points_any::<f64>(lo, hi, Some(&t[..]), a, with_grad),
            Tab::S(t) => self.points_any::<f32>(lo, hi, Some(&t[..]), a, with_grad),
            Tab::None => self.points_any::<f64>(lo, hi, None, a, with_grad),
        });
        self.finish(parts, a, c0, with_grad)
    }

    /// [Model::points] with AVX2 where the CPU has it (same operations in the same order: identical results)
    fn points_any<T: TabVal>(&self, lo: usize, hi: usize, tab: Option<&[T]>, a: &[f64], with_grad: bool) -> Part {
        #[cfg(target_arch = "x86_64")]
        if has_avx2() {
            // SAFETY: the CPU supports AVX2 (checked at run time)
            return unsafe { points_avx2::<T>(self, lo, hi, tab, a, with_grad) };
        }
        self.points::<T>(lo, hi, tab, a, with_grad)
    }

    /// pass 1 over the grid points lo..hi: geometry, fields, integrals, gradient pieces; basis values from the
    /// table `tab` (6 x ai per point) or evaluated here (float64 only)
    #[inline(always)]
    fn points<T: TabVal>(&self, lo: usize, hi: usize, tab: Option<&[T]>, a: &[f64], with_grad: bool) -> Part {
        let ai = self.basis.ai;
        let par = &self.par;
        let mut w = self.basis.work();
        let mut p = Part {
            x: Vec::with_capacity(hi.saturating_sub(lo)),
            h: Vec::with_capacity(hi.saturating_sub(lo)),
            al: Vec::with_capacity(hi.saturating_sub(lo)),
            be: Vec::with_capacity(hi.saturating_sub(lo)),
            kg: Vec::with_capacity(hi.saturating_sub(lo)),
            sums: [0.0; 5],
            g: if with_grad { vec![0.0; 5 * 3 * ai] } else { Vec::new() },
        };
        // gradient pieces of up to T::BLOCK points in T, then added to the float64 sums
        let mut gb: Vec<T> = if with_grad { vec![T::default(); 5 * 3 * ai] } else { Vec::new() };
        let mut inblock = 0usize;
        let flush = |gb: &mut Vec<T>, g: &mut Vec<f64>| {
            for (x, b) in g.iter_mut().zip(gb.iter_mut()) {
                *x += b.f();
                *b = T::default();
            }
        };
        for k in lo..hi {
                            let y: &[T] = match tab {
                                Some(t) => &t[k * 6 * ai..(k + 1) * 6 * ai],
                                None => {
                                    self.basis.eval(self.grid.u[k], self.grid.v[k], 2, &mut w);
                                    // T is f64 here (no float32 path without a table)
                                    unsafe_cast::<T>(&w.y)
                                }
                            };
                            let mut d = [[0.0f64; 3]; 6];
                            for (q, dq) in d.iter_mut().enumerate() {
                                let yq = &y[q * ai..(q + 1) * ai];
                                for c in 0..3 {
                                    dq[c] = dot_mixed(yq, &a[c * ai..(c + 1) * ai]);
                                }
                            }
                            let [x, xu, xv, xuu, xuv, xvv] = d;
                            let nr = cross(xu, xv);
                            let e = dot(xu, xu);
                            let ff = dot(xu, xv);
                            let g = dot(xv, xv);
                            let da = (e * g - ff * ff).sqrt();
                            let inn = 1.0 / da;
                            let n = mul(nr, inn);
                            let l2 = dot(xuu, n);
                            let m2 = dot(xuv, n);
                            let nn2 = dot(xvv, n);
                            let curv = -(e * nn2 + g * l2 - 2.0 * ff * m2) * inn;
                            let wk = self.grid.w[k];
                            p.sums[0] += wk * da;
                            p.sums[1] += wk * dot(x, nr) / 3.0;
                            p.sums[2] += wk * curv;
                            p.sums[3] += wk * curv * curv * inn;
                            let r = &self.refs[k];
                            let m = 0.5 * (r.gi11 * e + r.gi12 * ff + r.gi22 * g);
                            let al = da / r.da - 1.0;
                            let be = m / (al + 1.0) - 1.0;
                            p.sums[4] += wk * (0.5 * par.ka * (par.a2 * al * al + par.a3 * al.powi(3) + par.a4 * al.powi(4)) * r.da + par.mu * ((par.b0 + par.b1 * al) * be + par.b2 * be * be) * r.da);
                            p.x.push([x[0] as f32, x[1] as f32, x[2] as f32]);
                            p.h.push((curv * inn) as f32);
                            p.kg.push(((l2 * nn2 - m2 * m2) * inn * inn) as f32);
                            p.al.push(al as f32);
                            p.be.push(be as f32);
                            if with_grad {
                                let cau = mul(sub(mul(xu, g), mul(xv, ff)), inn);
                                let cav = mul(sub(mul(xv, e), mul(xu, ff)), inn);
                                let dsec = |xss: [f64; 3], s: f64| -> ([f64; 3], [f64; 3], [f64; 3]) {
                                    (
                                        sub(mul(cross(xv, xss), inn), mul(cau, s * inn)),
                                        sub(mul(cross(xss, xu), inn), mul(cav, s * inn)),
                                        mul(nr, inn),
                                    )
                                };
                                let dl = dsec(xuu, l2);
                                let dm = dsec(xuv, m2);
                                let dn = dsec(xvv, nn2);
                                let ku = sub(
                                    mul(add(add(mul(xu, 2.0 * nn2), mul(dn.0, e)), sub(sub(mul(dl.0, g), mul(xv, 2.0 * m2)), mul(dm.0, 2.0 * ff))), -inn),
                                    mul(cau, curv * inn),
                                );
                                let kv = sub(
                                    mul(add(add(mul(dn.1, e), mul(xv, 2.0 * l2)), sub(sub(mul(dl.1, g), mul(xu, 2.0 * m2)), mul(dm.1, 2.0 * ff))), -inn),
                                    mul(cav, curv * inn),
                                );
                                let kuu = mul(dl.2, -inn * g);
                                let kuv = mul(dm.2, 2.0 * inn * ff);
                                let kvv = mul(dn.2, -inn * e);
                                let aa = 2.0 * curv * inn;
                                let bb = curv * curv * inn * inn;
                                // SEN
                                let pa = (0.5 * par.ka * (2.0 * par.a2 * al + 3.0 * par.a3 * al * al + 4.0 * par.a4 * al.powi(3)) + par.mu * par.b1 * be) * r.da;
                                let pb = par.mu * (par.b0 + par.b1 * al + 2.0 * par.b2 * be) * r.da;
                                let cda = pa / r.da - pb * r.da * m * inn * inn;
                                let cm = pb * r.da * inn;
                                let mu_ = mul(add(mul(xu, r.gi11), mul(xv, 0.5 * r.gi12)), cm);
                                let mv_ = mul(add(mul(xv, r.gi22), mul(xu, 0.5 * r.gi12)), cm);
                                // coefficient vectors per basis type [Y, Yu, Yv, Yuu, Yuv, Yvv] for each quantity
                                let z = [0.0; 3];
                                let coefs: [[[f64; 3]; 6]; 5] = [
                                    [z, cau, cav, z, z, z],
                                    // exact derivative of the discrete Volume sum w (X . Xu x Xv) / 3 (the continuum identity
                                    // dV = int dX . N dA holds only up to the quadrature error; MemRBC.CUDA differentiates the sum)
                                    [mul(nr, 1.0 / 3.0), mul(cross(xv, x), 1.0 / 3.0), mul(cross(x, xu), 1.0 / 3.0), z, z, z],
                                    [z, ku, kv, kuu, kuv, kvv],
                                    [z, sub(mul(ku, aa), mul(cau, bb)), sub(mul(kv, aa), mul(cav, bb)), mul(kuu, aa), mul(kuv, aa), mul(kvv, aa)],
                                    [z, add(mul(cau, cda), mu_), add(mul(cav, cda), mv_), z, z, z],
                                ];
                                for (qi, cq) in coefs.iter().enumerate() {
                                    for (bt, cv) in cq.iter().enumerate() {
                                        if cv[0] == 0.0 && cv[1] == 0.0 && cv[2] == 0.0 {
                                            continue;
                                        }
                                        let yb = &y[bt * ai..(bt + 1) * ai];
                                        for c in 0..3 {
                                            let f = T::of(wk * cv[c]);
                                            let gq = &mut gb[(qi * 3 + c) * ai..(qi * 3 + c + 1) * ai];
                                            for (gj, &yj) in gq.iter_mut().zip(yb) {
                                                *gj += yj * f;
                                            }
                                        }
                                    }
                                }
                                inblock += 1;
                                if inblock >= T::BLOCK {
                                    flush(&mut gb, &mut p.g);
                                    inblock = 0;
                                }
                            }
        }
        if with_grad && inblock > 0 {
            flush(&mut gb, &mut p.g);
        }
        p
    }

    /// sums of the parts, energies and gradient norms
    fn finish(&self, parts: Vec<Part>, a: &[f64], c0: f64, with_grad: bool) -> ShapeEval {
        let ai = self.basis.ai;
        let par = &self.par;
        let _ = a;
        let mut ev = ShapeEval::default();
        let mut s = [0.0; 5];
        let mut g = if with_grad { vec![0.0; 15 * ai] } else { Vec::new() };
        for p in parts {
            ev.x.extend(p.x);
            ev.h.extend(p.h);
            ev.kg.extend(p.kg);
            ev.alpha.extend(p.al);
            ev.beta.extend(p.be);
            for i in 0..5 {
                s[i] += p.sums[i];
            }
            for (gi, pi) in g.iter_mut().zip(p.g.iter()) {
                *gi += pi;
            }
        }
        let (area, volume, curv, h2bc, ws) = (s[0], s[1], s[2], s[3], s[4]);
        let w_h = par.k_b / 2.0 * (h2bc - 2.0 * c0 * curv + c0 * c0 * area);
        let w_ade = par.k_ade * curv * curv / area;
        let wb = w_h + w_ade;
        ev.energy = Energy {
            e: wb + ws,
            e_es: (wb + ws) / par.es,
            wb,
            w_h,
            w_ade,
            ws,
            area,
            volume,
            curv,
            v_red: 6.0 * PI.sqrt() * volume / area.powf(1.5),
        };
        if with_grad {
            let n3 = 3 * ai;
            let ga = &g[0..n3];
            let gv = &g[n3..2 * n3];
            let gc = &g[2 * n3..3 * n3];
            let gh2 = &g[3 * n3..4 * n3];
            let gws = &g[4 * n3..5 * n3];
            let ge: Vec<f64> = (0..n3)
                .map(|i| {
                    par.k_b / 2.0 * (gh2[i] - 2.0 * c0 * gc[i] + c0 * c0 * ga[i]) + par.k_ade * (2.0 * curv * gc[i] / area - ga[i] * curv * curv / (area * area)) + gws[i]
                })
                .collect();
            let wf = self.basis.wf(1.0);
            let s_w: Vec<f64> = (0..n3).map(|i| wf[i % ai]).collect();
            let ones = vec![1.0; n3];
            let gn = ge.iter().map(|x| x * x).sum::<f64>().sqrt();
            let (gp, _) = project(&ge, &[ga, gv], &s_w);
            let (gpe, lam) = project(&ge, &[ga, gv], &ones);
            ev.grad = Some(GradNorms { gn, gp, gp_euclid: gpe, lambda: [lam[0], lam[1]] });
            ev.grad_a = ga.to_vec();
            ev.grad_v = gv.to_vec();
            ev.grad_c = gc.to_vec();
            ev.grad_e = ge;
        }
        ev
    }
}

/// norm of S g projected onto the tangent space of the constraints (Lagrange multipliers by pseudo-inverse)
fn project(g: &[f64], j: &[&[f64]], s: &[f64]) -> (f64, Vec<f64>) {
    let k = j.len();
    let mut gram = vec![vec![0.0; k]; k];
    let mut rhs = vec![0.0; k];
    for a in 0..k {
        for b in 0..k {
            gram[a][b] = (0..g.len()).map(|i| j[a][i] * s[i] * j[b][i]).sum();
        }
        rhs[a] = (0..g.len()).map(|i| j[a][i] * s[i] * g[i]).sum();
    }
    let gi = pinv_sym(&gram);
    let lam: Vec<f64> = (0..k).map(|a| (0..k).map(|b| gi[a][b] * rhs[b]).sum()).collect();
    let mut nrm = 0.0;
    for i in 0..g.len() {
        let mut d = s[i] * g[i];
        for a in 0..k {
            d -= lam[a] * s[i] * j[a][i];
        }
        nrm += d * d;
    }
    (nrm.sqrt(), lam)
}

/// Moore-Penrose inverse of a small symmetric matrix (Jacobi eigen decomposition)
pub fn pinv_sym(m: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = m.len();
    let mut a: Vec<Vec<f64>> = m.to_vec();
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-300 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for r in 0..n {
                    let (arp, arq) = (a[r][p], a[r][q]);
                    a[r][p] = c * arp - s * arq;
                    a[r][q] = s * arp + c * arq;
                }
                for r in 0..n {
                    let (apr, aqr) = (a[p][r], a[q][r]);
                    a[p][r] = c * apr - s * aqr;
                    a[q][r] = s * apr + c * aqr;
                }
                for r in 0..n {
                    let (vrp, vrq) = (v[r][p], v[r][q]);
                    v[r][p] = c * vrp - s * vrq;
                    v[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }
    let d: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    let dmax = d.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let tol = (f64::EPSILON).sqrt() * dmax;
    let mut out = vec![vec![0.0; n]; n];
    for k in 0..n {
        if d[k].abs() > tol && d[k].abs() > 0.0 {
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += v[i][k] * v[j][k] / d[k];
                }
            }
        }
    }
    out
}

/// area-weighted vertex normals
pub fn vertex_normals(x: &[[f32; 3]], faces: &[[u32; 3]]) -> Vec<[f32; 3]> {
    let mut nv = vec![[0.0f64; 3]; x.len()];
    for f in faces {
        let a = x[f[0] as usize].map(|v| v as f64);
        let b = x[f[1] as usize].map(|v| v as f64);
        let c = x[f[2] as usize].map(|v| v as f64);
        let n = cross(sub(b, a), sub(c, a));
        for &i in f {
            let t = &mut nv[i as usize];
            t[0] += n[0];
            t[1] += n[1];
            t[2] += n[2];
        }
    }
    nv.iter()
        .map(|n| {
            let l = dot(*n, *n).sqrt().max(1e-300);
            [(n[0] / l) as f32, (n[1] / l) as f32, (n[2] / l) as f32]
        })
        .collect()
}

/// triangulation of points on the unit sphere (parameters u = polar angle, v = azimuth, as in [Grid]): their convex
/// hull, which for points on a sphere is the spherical Delaunay triangulation (QuickHull). Faces are oriented
/// outward. Used for grids without a triangulation (Fibonacci). Errors if a point is not a hull vertex (duplicate
/// points).
pub fn sphere_triangulation(u: &[f64], v: &[f64]) -> Result<Vec<[u32; 3]>, String> {
    use std::collections::HashMap;
    let p: Vec<[f64; 3]> = u.iter().zip(v).map(|(&a, &b)| [a.sin() * b.cos(), a.sin() * b.sin(), a.cos()]).collect();
    let n = p.len();
    if n < 4 {
        return Err("fewer than 4 points".into());
    }
    let d2 = |a: [f64; 3], b: [f64; 3]| dot(sub(a, b), sub(a, b));
    // initial tetrahedron: 0, the farthest point, the farthest from that line, the farthest from that plane
    let i0 = 0;
    let i1 = (0..n).max_by(|&a, &b| d2(p[a], p[i0]).total_cmp(&d2(p[b], p[i0]))).unwrap();
    let dl = |k: usize| {
        let c = cross(sub(p[i1], p[i0]), sub(p[k], p[i0]));
        dot(c, c)
    };
    let i2 = (0..n).max_by(|&a, &b| dl(a).total_cmp(&dl(b))).unwrap();
    let nrm = cross(sub(p[i1], p[i0]), sub(p[i2], p[i0]));
    let i3 = (0..n).max_by(|&a, &b| dot(nrm, sub(p[a], p[i0])).abs().total_cmp(&dot(nrm, sub(p[b], p[i0])).abs())).unwrap();
    if dot(nrm, sub(p[i3], p[i0])).abs() < 1e-12 {
        return Err("points are coplanar".into());
    }
    let inner = [0, 1, 2].map(|c| (p[i0][c] + p[i1][c] + p[i2][c] + p[i3][c]) / 4.0);
    struct F {
        v: [u32; 3],
        n: [f64; 3],
        d: f64,
        alive: bool,
        out: Vec<u32>,
    }
    let mut faces: Vec<F> = Vec::new();
    let mut edges: HashMap<(u32, u32), usize> = HashMap::new();
    const EPS: f64 = 1e-13;
    let add = |faces: &mut Vec<F>, edges: &mut HashMap<(u32, u32), usize>, mut f: [u32; 3]| -> usize {
        let (a, b, c) = (p[f[0] as usize], p[f[1] as usize], p[f[2] as usize]);
        let mut nn = cross(sub(b, a), sub(c, a));
        if dot(nn, sub(inner, a)) > 0.0 {
            f.swap(1, 2);
            nn = [-nn[0], -nn[1], -nn[2]];
        }
        let l = dot(nn, nn).sqrt().max(1e-300);
        let nn = [nn[0] / l, nn[1] / l, nn[2] / l];
        let id = faces.len();
        for k in 0..3 {
            edges.insert((f[k], f[(k + 1) % 3]), id);
        }
        faces.push(F { v: f, n: nn, d: dot(nn, p[f[0] as usize]), alive: true, out: Vec::new() });
        id
    };
    let (a, b, c, d) = (i0 as u32, i1 as u32, i2 as u32, i3 as u32);
    let first: Vec<usize> = [[a, b, c], [a, b, d], [a, c, d], [b, c, d]].into_iter().map(|f| add(&mut faces, &mut edges, f)).collect();
    let dist = |f: &F, k: u32| dot(f.n, p[k as usize]) - f.d;
    for k in 0..n as u32 {
        if [a, b, c, d].contains(&k) {
            continue;
        }
        if let Some(&fi) = first.iter().find(|&&fi| dist(&faces[fi], k) > EPS) {
            faces[fi].out.push(k);
        }
    }
    let mut stack: Vec<usize> = first.clone();
    while let Some(fi) = stack.pop() {
        if !faces[fi].alive || faces[fi].out.is_empty() {
            continue;
        }
        let apex = *faces[fi].out.iter().max_by(|&&x, &&y| dist(&faces[fi], x).total_cmp(&dist(&faces[fi], y))).unwrap();
        // visible faces (connected region around fi) and their horizon
        let mut vis = vec![fi];
        let mut seen = std::collections::HashSet::from([fi]);
        let mut k = 0;
        while k < vis.len() {
            let f = vis[k];
            k += 1;
            let fv = faces[f].v;
            for e in 0..3 {
                if let Some(&g) = edges.get(&(fv[(e + 1) % 3], fv[e])) {
                    if faces[g].alive && !seen.contains(&g) && dist(&faces[g], apex) > EPS {
                        seen.insert(g);
                        vis.push(g);
                    }
                }
            }
        }
        let mut horizon = Vec::new();
        let mut orphans = Vec::new();
        for &f in &vis {
            let fv = faces[f].v;
            for e in 0..3 {
                let (x, y) = (fv[e], fv[(e + 1) % 3]);
                match edges.get(&(y, x)) {
                    Some(g) if seen.contains(g) => {}
                    _ => horizon.push((x, y)),
                }
            }
            faces[f].alive = false;
            orphans.extend(std::mem::take(&mut faces[f].out).into_iter().filter(|&q| q != apex));
        }
        for &f in &vis {
            let fv = faces[f].v;
            for e in 0..3 {
                if edges.get(&(fv[e], fv[(e + 1) % 3])) == Some(&f) {
                    edges.remove(&(fv[e], fv[(e + 1) % 3]));
                }
            }
        }
        let new: Vec<usize> = horizon
            .iter()
            .map(|&(x, y)| {
                // keep the orientation of the removed face: (x, y) runs counter-clockwise seen from outside
                let id = faces.len();
                let (pa, pb, pc) = (p[x as usize], p[y as usize], p[apex as usize]);
                let nn = cross(sub(pb, pa), sub(pc, pa));
                let l = dot(nn, nn).sqrt().max(1e-300);
                let nn = [nn[0] / l, nn[1] / l, nn[2] / l];
                for (s, t) in [(x, y), (y, apex), (apex, x)] {
                    edges.insert((s, t), id);
                }
                faces.push(F { v: [x, y, apex], n: nn, d: dot(nn, pa), alive: true, out: Vec::new() });
                id
            })
            .collect();
        for q in orphans {
            if let Some(&g) = new.iter().find(|&&g| dist(&faces[g], q) > EPS) {
                faces[g].out.push(q);
            }
        }
        stack.extend(new.iter().copied().filter(|&g| !faces[g].out.is_empty()));
    }
    let tri: Vec<[u32; 3]> = faces.iter().filter(|f| f.alive).map(|f| f.v).collect();
    let mut used = vec![false; n];
    for t in &tri {
        for &k in t {
            used[k as usize] = true;
        }
    }
    let missing = used.iter().filter(|&&x| !x).count();
    if missing > 0 {
        return Err(format!("{missing} of {n} grid points are not on the triangulated surface (duplicate points?)"));
    }
    if tri.len() != 2 * n - 4 {
        return Err(format!("triangulation has {} faces instead of {}", tri.len(), 2 * n - 4));
    }
    Ok(tri)
}
