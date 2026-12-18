//! String method for minimum energy paths (MEP) between two shapes at constant (or interpolated) C0, without a
//! reaction coordinate like C: the images are parametrised by their normalised arc length s in the Sobolev metric.
//!
//! One iteration (simplified string method, Weinan E, Ren, Vanden-Eijnden 2007, with perpendicular forces as in
//! NEB and a climbing image, Henkelman et al. 2000):
//! 1. align every image to its predecessor by the optimal rigid rotation (Horn's quaternion method, W-weighted),
//!    so rotations do not count as path length;
//! 2. tangents at the inner images (upwind / energy-weighted, Henkelman & Jonsson 2000);
//!    (the climbing image is moved along the path to the maximum of the parabola through it and its two
//!    neighbours, and relaxed perpendicular like the others)
//! 3. each inner image: one "S" block = `nbb` Barzilai-Borwein steps on the projected Sobolev gradient with its
//!    tangential component removed (non-monotone line search as PRSD_BB), the move per iteration limited to half
//!    the mean image spacing; a climbing image instead moves up along the tangent (tangential part reversed);
//!    the images are processed in parallel; a mild smoothing (weight 0.1 towards the neighbours' mean) follows;
//! 4. redistribute the images to equal arc length along the path (piecewise linear in the coefficients; the
//!    climbing image stays, the others are equally spaced on either side);
//! 5. restore Area and Volume of every inner image (constraint iteration); no C constraint.
//! The end images are not moved (only rotated).

use crate::minimize::MinModel;

/// temperature for energies in units of kT (kelvin; bits of an f64, set with --temperature)
static TEMP_K: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0x4072_A266_6666_6666); // 298.15 K

pub fn set_temperature(t: f64) {
    TEMP_K.store(t.to_bits(), std::sync::atomic::Ordering::Relaxed);
}

pub fn temperature() -> f64 {
    f64::from_bits(TEMP_K.load(std::sync::atomic::Ordering::Relaxed))
}

/// number of images inserted between the two ends by Ctrl+K (set with --string-images, default 34)
static STRING_IMAGES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(34);

pub fn set_string_images(n: usize) {
    STRING_IMAGES.store(n.max(1), std::sync::atomic::Ordering::Relaxed);
}

static STRING_PERP: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// the images descend perpendicular to the path (default) or along the full projected gradient (`--string-perp off`,
/// Alt+K; simplified string method of E, Ren, Vanden-Eijnden 2007, as MemRBC.CUDA StringTrans(ortho_proj = FALSE))
pub fn set_string_perp(on: bool) {
    STRING_PERP.store(on, std::sync::atomic::Ordering::Relaxed);
}

pub fn string_perp() -> bool {
    STRING_PERP.load(std::sync::atomic::Ordering::Relaxed)
}

static THREADS_PER_IMAGE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(6);

/// threads per image of the string iterations (--threads-per-image; default 6)
pub fn set_threads_per_image(k: usize) {
    THREADS_PER_IMAGE.store(k.max(1), std::sync::atomic::Ordering::Relaxed);
}

pub fn threads_per_image() -> usize {
    THREADS_PER_IMAGE.load(std::sync::atomic::Ordering::Relaxed).max(1)
}

/// (images computed side by side, threads per image) for `inner` inner images: each image gets at least
/// threads_per_image threads (as far as available), and as many images run side by side as total /
/// threads_per_image allows; with fewer images than that the spare threads go to the images (one evaluation uses
/// at most max(16, threads_per_image) threads)
pub fn parallel_layout(inner: usize) -> (usize, usize) {
    let total = crate::geom::total_threads().max(1);
    let k = threads_per_image();
    let tpi = k.min(total);
    let nimg = (total / tpi).max(1).min(inner.max(1));
    // e.g. 1 inner image on 32 threads: 1 x 16 threads; 8 images, 6 per image, 64 threads: 8 x 8
    let tpi = (total / nimg).max(tpi).min(k.max(16)).min(total);
    (nimg, tpi)
}

pub fn string_images() -> usize {
    STRING_IMAGES.load(std::sync::atomic::Ordering::Relaxed)
}

/// k_B T in aJ (k_B = 1.380649e-23 J/K)
pub fn kt_aj() -> f64 {
    1.380649e-5 * temperature()
}

/// result of a string run (stored as $StringTrans in saved files)
#[derive(Clone, Debug, Default)]
pub struct StringResult {
    /// normalised arc length of the images (0 .. 1)
    pub s: Vec<f64>,
    /// energy in aJ and E/Es
    pub e: Vec<f64>,
    pub e_es: Vec<f64>,
    /// integrated curvature C (for information; not a constraint)
    pub c: Vec<f64>,
    pub c0: Vec<f64>,
    /// |perpendicular projected Sobolev gradient| per image at the start of the last iteration (0 at the ends)
    pub gperp: Vec<f64>,
    /// path length in the W (Sobolev) metric
    pub length: f64,
    pub iterations: usize,
    /// climbing image (0-based), if active (with several: the highest)
    pub climb: Option<usize>,
    /// all climbing images (multi-climbing: every interior energy maximum)
    pub climbs: Vec<usize>,
    /// per iteration: [max |g_perp| of the inner images, max E, max |dE| (aJ), max displacement / mean spacing,
    /// |Gp| of the climbing image (NaN without)]
    pub history: Vec<[f64; 5]>,
    /// changes of the last iteration: max |E_j(new) - E_j(old)| over the non-climbing images (aJ), max |A_j(new) -
    /// A_j(old)|_W over them relative to the mean image spacing, and |Gp| (full projected gradient) of the climbing
    /// image (NaN without)
    pub de_max: f64,
    pub dx_rel: f64,
    pub g_climb: f64,
    /// RMS over the non-climbing inner images of the profile change (aJ), and the change of the barrier (aJ)
    pub de_rms: f64,
    pub d_barrier: f64,
    /// the convergence criterion holds (see [StringTol]); iterations in a row it has held
    pub converged: bool,
    pub stable: usize,
    /// inner images relaxed with mixed precision in the last iteration (`--precision mixed`; not saved)
    pub mixed_images: usize,
}

/// convergence criterion of a string: for `window` iterations in a row
/// * the barrier is stationary: |barrier(k) - barrier(k-1)| < `barrier_kt` kT,
/// * the energy profile is stationary: RMS over the non-climbing inner images of E_j(k) - E(k-1)(s_j) (the old
///   profile at the new arc length, so sliding along the path does not count) < `profile_kt` kT,
/// * with a climbing image: its projected gradient |Gp| (perpendicular and tangential) < `g` (saddle point).
/// The maxima over the images of the profile change and of the perpendicular displacement are reported, but not
/// required: single images in flat directions keep moving slightly without changing the path's energetics.
#[derive(Clone, Copy, Debug)]
pub struct StringTol {
    pub barrier_kt: f64,
    pub profile_kt: f64,
    pub g: f64,
    pub window: usize,
}

impl Default for StringTol {
    fn default() -> Self {
        StringTol { barrier_kt: 1e-3, profile_kt: 0.1, g: 1e-4, window: 5 }
    }
}

/// iterations at the start with smoothing (later the smoothing would bias the converged path)
pub const SMOOTH_ITERS: usize = 20;

/// state of a string between iterations
#[derive(Clone, Debug)]
pub struct StringRun {
    pub images: Vec<Vec<f64>>,
    pub c0: Vec<f64>,
    /// Area / Volume targets per image
    pub targets: Vec<[f64; 2]>,
    /// BB step length per image (carried between iterations)
    alpha: Vec<f64>,
    pub result: StringResult,
    /// Barzilai-Borwein steps per image and iteration (one "S")
    pub nbb: usize,
    /// iterations with smoothing still to come (a new string starts with SMOOTH_ITERS, a continued one with 0)
    pub smooth_left: usize,
    /// every interior maximum of the energy profile climbs (several saddles), not only the highest image
    pub multi_climb: bool,
}

static MULTI_CLIMB: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// default of [StringRun::multi_climb] for strings continued from the members (`--string-climb multi`)
pub fn set_multi_climb(on: bool) {
    MULTI_CLIMB.store(on, std::sync::atomic::Ordering::Relaxed);
}
pub fn multi_climb() -> bool {
    MULTI_CLIMB.load(std::sync::atomic::Ordering::Relaxed)
}

/// the climbing images of an energy profile: the highest inner image, or (multi) every inner image above both
/// neighbours, highest first
pub fn climbing_images(e: &[f64], multi: bool) -> Vec<usize> {
    let n = e.len();
    if n < 3 {
        return Vec::new();
    }
    let mut v: Vec<usize> = if multi { (1..n - 1).filter(|&j| e[j] > e[j - 1] && e[j] >= e[j + 1]).collect() } else { Vec::new() };
    if v.is_empty() {
        if let Some(j) = (1..n - 1).max_by(|&a, &b| e[a].partial_cmp(&e[b]).unwrap_or(std::cmp::Ordering::Equal)) {
            v.push(j);
        }
    }
    v.sort_by(|&a, &b| e[b].partial_cmp(&e[a]).unwrap_or(std::cmp::Ordering::Equal));
    v
}

/// eigen decomposition of a small symmetric matrix (Jacobi); returns (eigenvalues, eigenvectors as columns)
fn sym_eig(m: &[[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut a = *m;
    let mut v = [[0.0; 4]; 4];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..4 {
            for q in p + 1..4 {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..4 {
            for q in p + 1..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for r in 0..4 {
                    let (arp, arq) = (a[r][p], a[r][q]);
                    a[r][p] = c * arp - s * arq;
                    a[r][q] = s * arp + c * arq;
                }
                for r in 0..4 {
                    let (apr, aqr) = (a[p][r], a[q][r]);
                    a[p][r] = c * apr - s * aqr;
                    a[q][r] = s * apr + c * aqr;
                }
                for r in 0..4 {
                    let (vrp, vrq) = (v[r][p], v[r][q]);
                    v[r][p] = c * vrp - s * vrq;
                    v[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

/// rotation R (3 x 3) that maps the rows of `q` onto the rows of `p` best in the W metric (rows weighted with
/// 1 / wf): minimises |p - q R^T|_W (Horn 1987, unit quaternions)
pub fn best_rotation(mm: &MinModel, p: &[f64], q: &[f64]) -> [[f64; 3]; 3] {
    let ai = mm.ai;
    let mut s = [[0.0f64; 3]; 3]; // s[a][b] = sum_k w_k q_k,a p_k,b
    for k in 0..ai {
        let w = 1.0 / mm.wf[k];
        for a in 0..3 {
            for b in 0..3 {
                s[a][b] += w * q[a * ai + k] * p[b * ai + k];
            }
        }
    }
    let (xx, xy, xz, yx, yy, yz, zx, zy, zz) = (s[0][0], s[0][1], s[0][2], s[1][0], s[1][1], s[1][2], s[2][0], s[2][1], s[2][2]);
    let n = [
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
    ];
    let (ev, vec) = sym_eig(&n);
    let mut im = 0;
    for i in 1..4 {
        if ev[i] > ev[im] {
            im = i;
        }
    }
    let (q0, q1, q2, q3) = (vec[0][im], vec[1][im], vec[2][im], vec[3][im]);
    [
        [q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2.0 * (q1 * q2 - q0 * q3), 2.0 * (q1 * q3 + q0 * q2)],
        [2.0 * (q2 * q1 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2.0 * (q2 * q3 - q0 * q1)],
        [2.0 * (q3 * q1 - q0 * q2), 2.0 * (q3 * q2 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3],
    ]
}

/// coefficients rotated: every row r -> R r (the shape rotated by R; the energy does not change)
pub fn rotate(a: &[f64], r: &[[f64; 3]; 3], ai: usize) -> Vec<f64> {
    let mut out = vec![0.0; a.len()];
    for k in 0..ai {
        let x = [a[k], a[ai + k], a[2 * ai + k]];
        for c in 0..3 {
            out[c * ai + k] = r[c][0] * x[0] + r[c][1] * x[1] + r[c][2] * x[2];
        }
    }
    out
}

/// weight of the smoothing towards the mean of the neighbours per iteration
pub const SMOOTH: f64 = 0.1;

/// one "S" block on an image: `nbb` Barzilai-Borwein steps along the perpendicular (or, climbing, the tangentially
/// reversed) projected Sobolev gradient, the total move limited to `step_cap` (W norm), then Area / Volume restored;
/// returns (new coefficients, step length, |g_perp| at the start (Euclidean, as |Gp|))
#[allow(clippy::too_many_arguments)]
fn bb_block(mm: &MinModel, a0: &[f64], c0: f64, t: &[f64; 2], tau: &[f64], climb: bool, alpha0: f64, alpha_cap: f64, nbb: usize, step_cap: f64, f32: bool) -> (Vec<f64>, f64, f64) {
    let perp = string_perp();
    // mixed precision: the BB steps with float32 basis tables; the constraints (below) in float64
    let f32_guard = crate::minimize::F32Guard::new(f32);
    let mut a = a0.to_vec();
    let mut alpha = alpha0;
    let (mut a_prev, mut d_prev): (Option<Vec<f64>>, Option<Vec<f64>>) = (None, None);
    let mut ehist: Vec<f64> = Vec::new();
    let mut g0 = 0.0;
    let tt = mm.wdot(tau, tau).max(1e-300);
    for step in 0..nbb {
        let ev = mm.eval(&a, c0);
        let (d, _) = mm.project(&ev.ge, &ev.js(2));
        let ct = mm.wdot(&d, tau) / tt;
        let dperp: Vec<f64> = d.iter().zip(tau).map(|(x, y)| x - ct * y).collect();
        if step == 0 {
            g0 = dperp.iter().map(|x| x * x).sum::<f64>().sqrt();
        }
        // descent direction: the perpendicular part; climbing: the tangential part reversed (uphill along the path)
        // with --string-perp off (Alt+K) the full projected gradient (simplified string method: the reparametrisation
        // alone takes care of the motion along the path)
        let dir: Vec<f64> = if climb { dperp.iter().zip(tau).map(|(x, y)| x - ct * y).collect() } else if perp { dperp.clone() } else { d.clone() };
        if let (Some(ap), Some(dp)) = (&a_prev, &d_prev) {
            let sv: Vec<f64> = a.iter().zip(ap).map(|(x, y)| x - y).collect();
            let yv: Vec<f64> = dir.iter().zip(dp).map(|(x, y)| x - y).collect();
            let (ss, sy, yy) = (mm.wdot(&sv, &sv), mm.wdot(&sv, &yv), mm.wdot(&yv, &yv));
            if ss > 0.0 {
                let (bb1, bb2) = (ss / sy, sy / yy);
                alpha = if !(sy > 0.0) { 2.0 * alpha } else if bb2 / bb1 < 0.1 { bb2 } else { bb1 };
            }
            alpha = alpha.clamp(1e-6, 1e4);
        }
        if climb {
            alpha = alpha.min(alpha_cap);
            a_prev = Some(a.clone());
            a = a.iter().zip(&dir).map(|(x, y)| x - alpha * y).collect();
            d_prev = Some(dir);
            continue;
        }
        ehist.push(ev.e);
        if ehist.len() > 8 {
            ehist.remove(0);
        }
        let eref = ehist.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let dd = mm.wdot(&dir, &dir);
        let mut accepted = None;
        for _ in 0..12 {
            let at: Vec<f64> = a.iter().zip(&dir).map(|(x, y)| x - alpha * y).collect();
            if mm.energy(&at, c0) <= eref - 1e-4 * alpha * dd {
                accepted = Some(at);
                break;
            }
            alpha /= 2.0;
        }
        a_prev = Some(a.clone());
        d_prev = Some(dir);
        match accepted {
            Some(an) => a = an,
            None => break,
        }
    }
    drop(f32_guard);
    // limit the move of this iteration
    let dl: Vec<f64> = a.iter().zip(a0).map(|(x, y)| x - y).collect();
    let nd = mm.nw(&dl);
    if nd > step_cap && step_cap > 0.0 {
        let f = step_cap / nd;
        a = a0.iter().zip(&dl).map(|(x, y)| x + f * y).collect();
    }
    (mm.consiter(a, c0, t, 2, 1e-9), alpha, g0)
}

/// as [bb_block] without climbing, always on the part of the gradient perpendicular to `tau` (whatever Alt+K says)
fn bb_block_perp(mm: &MinModel, a0: &[f64], c0: f64, t: &[f64; 2], tau: &[f64], alpha0: f64, nbb: usize, step_cap: f64) -> (Vec<f64>, f64, f64) {
    let was = string_perp();
    if !was {
        set_string_perp(true);
    }
    let r = bb_block(mm, a0, c0, t, tau, false, alpha0, 1e4, nbb, step_cap, false);
    if !was {
        set_string_perp(false);
    }
    r
}

impl StringRun {
    /// a string from given images (ends included)
    pub fn new(images: Vec<Vec<f64>>, c0: Vec<f64>, targets: Vec<[f64; 2]>) -> StringRun {
        let n = images.len();
        StringRun { images, c0, targets, alpha: vec![1e-3; n], result: StringResult::default(), nbb: 10, smooth_left: 0, multi_climb: multi_climb() }
    }

    /// the BB step lengths per image (for carrying them over to a refined string)
    pub fn alphas(&self) -> &[f64] {
        &self.alpha
    }
    pub fn set_alphas(&mut self, a: Vec<f64>) {
        if a.len() == self.images.len() {
            self.alpha = a;
        }
    }

    /// a new string from two end shapes: `n_inner` images interpolated linearly in the coefficients after the
    /// second end has been rotated onto the first; C0 and targets interpolated as well
    pub fn from_ends(mm: &MinModel, a0: &[f64], a1: &[f64], c0: (f64, f64), t: ([f64; 2], [f64; 2]), n_inner: usize) -> StringRun {
        let r = best_rotation(mm, a0, a1);
        let a1r = rotate(a1, &r, mm.ai);
        let n = n_inner + 2;
        let mut images = Vec::with_capacity(n);
        let mut c0s = Vec::with_capacity(n);
        let mut ts = Vec::with_capacity(n);
        for j in 0..n {
            let f = j as f64 / (n - 1) as f64;
            images.push(a0.iter().zip(&a1r).map(|(x, y)| (1.0 - f) * x + f * y).collect());
            c0s.push((1.0 - f) * c0.0 + f * c0.1);
            ts.push([(1.0 - f) * t.0[0] + f * t.1[0], (1.0 - f) * t.0[1] + f * t.1[1]]);
        }
        let mut s = StringRun::new(images, c0s, ts);
        s.smooth_left = SMOOTH_ITERS;
        // bring the interpolated images onto Area / Volume
        for j in 1..n - 1 {
            s.images[j] = mm.consiter(s.images[j].clone(), s.c0[j], &s.targets[j], 6, 1e-10);
        }
        s
    }

    fn align(&mut self, mm: &MinModel) {
        for j in 1..self.images.len() {
            let r = best_rotation(mm, &self.images[j - 1], &self.images[j]);
            self.images[j] = rotate(&self.images[j], &r, mm.ai);
        }
    }

    /// cumulative arc length (W metric)
    fn arclen(&self, mm: &MinModel) -> Vec<f64> {
        let mut l = vec![0.0; self.images.len()];
        for j in 1..self.images.len() {
            let d: Vec<f64> = self.images[j].iter().zip(&self.images[j - 1]).map(|(x, y)| x - y).collect();
            l[j] = l[j - 1] + mm.nw(&d);
        }
        l
    }

    fn energies(&self, mm: &MinModel) -> Vec<crate::geom::Energy> {
        self.images.iter().zip(&self.c0).map(|(a, &c0)| mm.model.evaluate(a, c0, false).energy).collect()
    }

    /// upwind tangent at inner image j (Henkelman & Jonsson 2000), normalised in the W metric
    fn tangent(&self, mm: &MinModel, j: usize, e: &[f64]) -> Vec<f64> {
        let (am, a, ap) = (&self.images[j - 1], &self.images[j], &self.images[j + 1]);
        let tp: Vec<f64> = ap.iter().zip(a).map(|(x, y)| x - y).collect();
        let tm: Vec<f64> = a.iter().zip(am).map(|(x, y)| x - y).collect();
        let (em, e0, ep) = (e[j - 1], e[j], e[j + 1]);
        let t: Vec<f64> = if ep > e0 && e0 > em {
            tp
        } else if ep < e0 && e0 < em {
            tm
        } else {
            let (d1, d2) = ((ep - e0).abs(), (em - e0).abs());
            let (dmax, dmin) = (d1.max(d2), d1.min(d2));
            if ep > em {
                tp.iter().zip(&tm).map(|(p, m)| p * dmax + m * dmin).collect()
            } else {
                tp.iter().zip(&tm).map(|(p, m)| p * dmin + m * dmax).collect()
            }
        };
        let nt = mm.nw(&t).max(1e-300);
        t.iter().map(|x| x / nt).collect()
    }

    /// redistribute the images to equal arc length between the fixed images: the ends and the climbing images
    fn reparametrise(&mut self, mm: &MinModel, climbs: &[usize]) {
        let n = self.images.len();
        let l = self.arclen(mm);
        let total = l[n - 1];
        if !(total > 0.0) {
            return;
        }
        let mut fixed: Vec<usize> = climbs.iter().copied().filter(|&c| c > 0 && c < n - 1).collect();
        fixed.push(0);
        fixed.push(n - 1);
        fixed.sort_unstable();
        fixed.dedup();
        let target = |j: usize| -> f64 {
            let k = fixed.iter().position(|&f| f >= j).unwrap_or(fixed.len() - 1).max(1);
            let (fa, fb) = (fixed[k - 1], fixed[k]);
            l[fa] + (l[fb] - l[fa]) * (j - fa) as f64 / (fb - fa).max(1) as f64
        };
        let old = self.images.clone();
        for j in 1..n - 1 {
            if fixed.contains(&j) {
                continue;
            }
            let sj = target(j);
            let mut k = 1;
            while k < n - 1 && l[k] < sj {
                k += 1;
            }
            let seg = (l[k] - l[k - 1]).max(1e-300);
            let f = ((sj - l[k - 1]) / seg).clamp(0.0, 1.0);
            self.images[j] = old[k - 1].iter().zip(&old[k]).map(|(x, y)| (1.0 - f) * x + f * y).collect();
            self.c0[j] = (1.0 - f) * self.c0[k - 1] + f * self.c0[k];
        }
        for j in 1..n - 1 {
            self.images[j] = mm.consiter(self.images[j].clone(), self.c0[j], &self.targets[j], 3, 1e-10);
        }
    }

    /// one string iteration; `climbing`: let the highest inner image climb to the saddle
    pub fn iterate(&mut self, mm: &MinModel, climbing: bool, progress: &dyn Fn(&str)) {
        let n = self.images.len();
        self.align(mm);
        let en = self.energies(mm);
        let e: Vec<f64> = en.iter().map(|x| x.e).collect();
        let start = self.images.clone();
        let l0 = self.arclen(mm);
        let s_old: Vec<f64> = l0.iter().map(|x| x / l0[n - 1].max(1e-300)).collect();
        let smoothing = self.smooth_left > 0;
        self.smooth_left = self.smooth_left.saturating_sub(1);
        let climbs: Vec<usize> = if climbing { climbing_images(&e, self.multi_climb) } else { Vec::new() };
        let climb = climbs.first().copied();
        let mut gp = vec![0.0; n];
        let taus: Vec<Vec<f64>> = (1..n - 1).map(|j| self.tangent(mm, j, &e)).collect();
        // the climbing image never takes a longer step than the median of the others
        let mut al: Vec<f64> = self.alpha[1..n - 1].to_vec();
        al.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let cap = al.get(al.len() / 2).copied().unwrap_or(1e-3);
        // no image moves farther than half the mean image spacing per iteration (keeps the path smooth)
        let l = self.arclen(mm);
        let step_cap = 0.5 * l[n - 1] / (n - 1) as f64;
        let (pi, pt) = parallel_layout(n - 2);
        progress(&format!("string: iteration {} ({} images, {pi} at a time with {pt} thread(s) each)", self.result.iterations + 1, n - 2));
        // the inner images in parallel: total_threads / threads_per_image images at a time, each with
        // threads_per_image threads per evaluation (default 1: serial evaluations)
        let next = std::sync::atomic::AtomicUsize::new(1);
        let out: Vec<std::sync::Mutex<Option<(Vec<f64>, f64, f64)>>> = (0..n).map(|_| std::sync::Mutex::new(None)).collect();
        let (nt, tpi) = parallel_layout(n - 2);
        let (images, c0s, tg, alphas, nbb) = (&self.images, &self.c0, &self.targets, &self.alpha, self.nbb);
        // mixed precision per image while its |g_perp| of the last iteration is above the switch value
        let f32s: Vec<bool> = (0..n).map(|j| crate::geom::mixed_for(self.result.gperp.get(j).copied().unwrap_or(f64::NAN))).collect();
        self.result.mixed_images = f32s.iter().filter(|&&x| x).count();
        let work = || {
            crate::geom::with_threads(tpi, || loop {
                let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if j >= n - 1 {
                    break;
                }
                // the climbing image relaxes perpendicular like the others; its move along the path follows below
                let r = bb_block(mm, &images[j], c0s[j], &tg[j], &taus[j - 1], false, alphas[j], cap, nbb, step_cap, f32s[j]);
                *out[j].lock().unwrap() = Some(r);
            })
        };
        std::thread::scope(|sc| {
            for _ in 1..nt {
                sc.spawn(&work);
            }
            work();
        });
        for j in 1..n - 1 {
            if let Some((a, alpha, g0)) = out[j].lock().unwrap().take() {
                self.images[j] = a;
                self.alpha[j] = alpha;
                gp[j] = g0;
            }
        }
        // climbing image: to the maximum along the path of the parabola through it and its two neighbours
        // (energies over the W arc length), at most half a spacing per iteration
        for &c in &climbs {
            let ec: Vec<f64> = [c - 1, c, c + 1].iter().map(|&k| mm.model.evaluate(&self.images[k], self.c0[k], false).energy.e).collect();
            let dm: Vec<f64> = self.images[c].iter().zip(&self.images[c - 1]).map(|(a, b)| a - b).collect();
            let dp: Vec<f64> = self.images[c + 1].iter().zip(&self.images[c]).map(|(a, b)| a - b).collect();
            let (hm, hp) = (mm.nw(&dm), mm.nw(&dp));
            if hm > 0.0 && hp > 0.0 {
                // E(x) through x = -hm, 0, hp
                let (y0, y1, y2) = (ec[0], ec[1], ec[2]);
                let b1 = (y1 - y0) / hm;
                let b2 = (y2 - y1) / hp;
                let a = (b2 - b1) / (hm + hp); // second divided difference (= E''/2)
                let slope = b1 + a * hm; // E'(0)
                if a < 0.0 {
                    let x = (-slope / (2.0 * a)).clamp(-0.5 * hm, 0.5 * hp);
                    let t = &taus[c - 1];
                    let tn = mm.nw(t).max(1e-300);
                    self.images[c] = self.images[c].iter().zip(t).map(|(v, w)| v + x * w / tn).collect();
                    self.images[c] = mm.consiter(self.images[c].clone(), self.c0[c], &self.targets[c], 2, 1e-10);
                }
            }
        }
        // mild smoothing of the path (not the climbing image)
        let old = self.images.clone();
        for j in 1..n - 1 {
            if climbs.contains(&j) || !smoothing {
                continue;
            }
            for i in 0..old[j].len() {
                self.images[j][i] += SMOOTH * (0.5 * (old[j - 1][i] + old[j + 1][i]) - old[j][i]);
            }
        }
        self.align(mm);
        self.reparametrise(mm, &climbs);
        self.result.iterations += 1;
        self.result.climb = climb;
        self.result.climbs = climbs.clone();
        self.update_result(mm, gp);
        // changes of this iteration (convergence), insensitive to the sliding of the images along the path:
        // dE: the new energies against the old profile E(s) at the new arc lengths;
        // dX: the displacement perpendicular to the old tangent, relative to the mean image spacing
        let l = self.arclen(mm);
        let spacing = (l[n - 1] / (n - 1) as f64).max(1e-300);
        let e_old_at = |sv: f64| -> f64 {
            let mut k = 1;
            while k < n - 1 && s_old[k] < sv {
                k += 1;
            }
            let f = ((sv - s_old[k - 1]) / (s_old[k] - s_old[k - 1]).max(1e-300)).clamp(0.0, 1.0);
            (1.0 - f) * e[k - 1] + f * e[k]
        };
        let (mut de, mut dx, mut ss, mut cnt) = (0.0f64, 0.0f64, 0.0f64, 0usize);
        for j in 1..n - 1 {
            if climbs.contains(&j) {
                continue;
            }
            let dej = (self.result.e[j] - e_old_at(self.result.s[j])).abs();
            de = de.max(dej);
            ss += dej * dej;
            cnt += 1;
            let d: Vec<f64> = self.images[j].iter().zip(&start[j]).map(|(a, b)| a - b).collect();
            let t = &taus[j - 1];
            let c = mm.wdot(&d, t) / mm.wdot(t, t).max(1e-300);
            let dp: Vec<f64> = d.iter().zip(t).map(|(a, b)| a - c * b).collect();
            dx = dx.max(mm.nw(&dp) / spacing);
        }
        // |Gp| of the climbing images: the largest
        let gc = if climbs.is_empty() {
            f64::NAN
        } else {
            climbs
                .iter()
                .map(|&c| {
                    let ev = mm.eval(&self.images[c], self.c0[c]);
                    let (d, _) = mm.project(&ev.ge, &ev.js(2));
                    d.iter().map(|x| x * x).sum::<f64>().sqrt()
                })
                .fold(0.0, f64::max)
        };
        let barrier = |v: &[f64]| v.iter().copied().fold(f64::NEG_INFINITY, f64::max) - v[0].max(v[n - 1]);
        let db = (barrier(&self.result.e) - barrier(&e)).abs();
        let r = &mut self.result;
        r.de_max = de;
        r.dx_rel = dx;
        r.g_climb = gc;
        r.de_rms = (ss / cnt.max(1) as f64).sqrt();
        r.d_barrier = db;
        if let Some(h) = r.history.last_mut() {
            h[2] = de;
            h[3] = dx;
            h[4] = gc;
        }
    }

    /// does the convergence criterion hold for this iteration (`climbing`: the saddle criterion too)
    pub fn criterion(&self, tol: &StringTol, climbing: bool) -> bool {
        let r = &self.result;
        let kt = kt_aj();
        r.iterations > 0 && r.d_barrier < tol.barrier_kt * kt && r.de_rms < tol.profile_kt * kt && (!climbing || (r.g_climb.is_finite() && r.g_climb < tol.g))
    }

    /// energies, arc length, curvature of the current images
    pub fn update_result(&mut self, mm: &MinModel, gperp: Vec<f64>) {
        let en = self.energies(mm);
        let l = self.arclen(mm);
        let total = l.last().copied().unwrap_or(0.0).max(1e-300);
        let r = &mut self.result;
        r.s = l.iter().map(|x| x / total).collect();
        r.e = en.iter().map(|x| x.e).collect();
        r.e_es = en.iter().map(|x| x.e / mm.model.par.es).collect();
        r.c = en.iter().map(|x| x.curv).collect();
        r.c0 = self.c0.clone();
        if gperp.len() == self.images.len() {
            r.gperp = gperp;
        }
        r.length = total;
        let gmax = r.gperp.iter().copied().fold(0.0, f64::max);
        let emax = r.e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        r.history.push([gmax, emax, f64::NAN, f64::NAN, f64::NAN]);
    }
}

/// midpoints of the natural cubic spline through the points `y[i]` (vectors) at the parameters `t[i]` (strictly
/// increasing): the value at (t[i] + t[i+1]) / 2 for every interval; two points give the mean
pub fn spline_midpoints(t: &[f64], y: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = t.len();
    let m = y.first().map_or(0, |v| v.len());
    let h: Vec<f64> = (0..n.saturating_sub(1)).map(|i| t[i + 1] - t[i]).collect();
    // second derivatives M (natural: M_0 = M_{n-1} = 0) from the tridiagonal system, all components at once
    let mut mm = vec![vec![0.0; m]; n];
    if n >= 3 && h.iter().all(|x| *x > 0.0) {
        let k = n - 2;
        let mut diag: Vec<f64> = (0..k).map(|i| 2.0 * (h[i] + h[i + 1])).collect();
        let mut rhs: Vec<Vec<f64>> = (0..k).map(|i| (0..m).map(|c| 6.0 * ((y[i + 2][c] - y[i + 1][c]) / h[i + 1] - (y[i + 1][c] - y[i][c]) / h[i])).collect()).collect();
        for i in 1..k {
            let w = h[i] / diag[i - 1];
            diag[i] -= w * h[i];
            let (prev, cur) = rhs.split_at_mut(i);
            for c in 0..m {
                cur[0][c] -= w * prev[i - 1][c];
            }
        }
        for i in (0..k).rev() {
            for c in 0..m {
                let up = if i + 1 < k { h[i + 1] * mm[i + 2][c] } else { 0.0 };
                mm[i + 1][c] = (rhs[i][c] - up) / diag[i];
            }
        }
    }
    (0..n.saturating_sub(1))
        .map(|i| (0..m).map(|c| 0.5 * (y[i][c] + y[i + 1][c]) - (mm[i][c] + mm[i + 1][c]) * h[i] * h[i] / 16.0).collect())
        .collect()
}


#[cfg(test)]
mod spline_tests {
    use super::spline_midpoints;

    #[test]
    fn midpoints() {
        // straight line: the means
        let t = [0.0, 0.7, 1.5, 3.0];
        let y: Vec<Vec<f64>> = t.iter().map(|&x| vec![2.0 * x + 1.0, -x]).collect();
        for (i, m) in spline_midpoints(&t, &y).iter().enumerate() {
            let x = 0.5 * (t[i] + t[i + 1]);
            assert!((m[0] - (2.0 * x + 1.0)).abs() < 1e-12 && (m[1] + x).abs() < 1e-12);
        }
        // smooth curve, uneven parameters: much closer than the linear means
        let t: Vec<f64> = (0..12).map(|i| (i as f64 * 0.31) + 0.02 * (i as f64).powi(2)).collect();
        let y: Vec<Vec<f64>> = t.iter().map(|&x| vec![x.sin()]).collect();
        let m = spline_midpoints(&t, &y);
        let (mut es, mut el) = (0.0f64, 0.0f64);
        for i in 1..t.len() - 2 {
            let x = 0.5 * (t[i] + t[i + 1]);
            es = es.max((m[i][0] - x.sin()).abs());
            el = el.max((0.5 * (y[i][0] + y[i + 1][0]) - x.sin()).abs());
        }
        println!("inner intervals: spline error {es:.2e}, linear error {el:.2e}");
        assert!(es < 0.05 * el);
        // two points: the mean
        assert_eq!(spline_midpoints(&[0.0, 1.0], &[vec![1.0], vec![3.0]]), vec![vec![2.0]]);
    }
}

// ------------------------------------------------------------------------------------------------
// saddle search along a mode (Alt+Shift+N, --mode-string)

/// settings of a saddle search along a mode
#[derive(Clone, Copy, Debug)]
pub struct SearchOpts {
    /// largest move per iteration, relative to |a0|_W
    pub step_rel: f64,
    /// |Gp| at which the saddle counts as found
    pub g_saddle: f64,
    /// iterations of the climb (each: a mode update and `nbb` dimer BB steps)
    pub max_climb: usize,
    pub nbb: usize,
    /// Lanczos steps of each mode update
    pub lanczos: usize,
    /// S blocks (10 PRSD_BB steps each) of the descent into the next minimum, then Newton steps
    pub max_descent: usize,
    pub newton: usize,
}

impl Default for SearchOpts {
    fn default() -> Self {
        SearchOpts { step_rel: 0.01, g_saddle: 1e-5, max_climb: 600, nbb: 5, lanczos: 30, max_descent: 300, newton: 8 }
    }
}

/// result of a saddle search in one direction
#[derive(Clone, Debug, Default)]
pub struct SearchResult {
    /// +1 / -1: direction along the mode
    pub sign: f64,
    /// points of the climb (first: the start next to the minimum, last: the saddle)
    pub climb: Vec<Vec<f64>>,
    pub saddle: Vec<f64>,
    /// eigenvalue of the followed mode at the saddle (< 0) and |Gp| there
    pub mu: f64,
    pub g_saddle: f64,
    pub saddle_found: bool,
    /// points of the descent (first: next to the saddle, last: the minimum)
    pub descent: Vec<Vec<f64>>,
    pub minimum: Vec<f64>,
    pub g_min: f64,
    pub min_found: bool,
    /// the descent ended in the start minimum again
    pub fell_back: bool,
    /// energies (aJ) of start, saddle, minimum
    pub e: [f64; 3],
    pub iterations: usize,
}

/// from the minimum `a0` (C0 `c0`, Area / Volume targets `t`) along the mode `v0` (direction `sign`) up to the
/// saddle by min-mode following: each iteration re-identifies the followed mode (a few Lanczos steps started from
/// the previous one, the Ritz vector of largest overlap) and takes dimer steps on the projected gradient with its
/// component along the mode reversed (uphill along the mode, downhill in all other directions), at most `step_rel`
/// |a0|_W per iteration. The saddle: |Gp| < g_saddle with a negative eigenvalue along the mode. Then a step
/// past it and PRSD_BB / Newton steps down into the next minimum.
/// a point of a running search for live plots: [|x - a0|_W, E (aJ), mu along the mode, phase] with phase 0: climb
/// (mu > 0), 1: converging (mu < 0), 2: the saddle, 3: descent, 4: the minimum
pub type SearchObs<'a> = &'a dyn Fn([f64; 4]);

pub fn mode_search(mm: &MinModel, a0: &[f64], c0: f64, t: [f64; 2], v0: &[f64], sign: f64, o: &SearchOpts, progress: &dyn Fn(&str), stop: &dyn Fn() -> bool, obs: SearchObs) -> SearchResult {
    let mut r = SearchResult { sign, ..Default::default() };
    let dist = |x: &[f64]| -> f64 { mm.nw(&x.iter().zip(a0).map(|(p, q)| p - q).collect::<Vec<f64>>()) };
    let h = o.step_rel * mm.nw(a0);
    let gp_of = |x: &[f64]| -> (f64, Vec<Vec<f64>>, Vec<f64>, f64, Vec<f64>) {
        let ev = mm.eval(x, c0);
        let js = ev.js(2);
        let (d, lam) = mm.project(&ev.ge, &js);
        let jc: Vec<Vec<f64>> = js.iter().map(|j| j.to_vec()).collect();
        (d.iter().map(|x| x * x).sum::<f64>().sqrt(), jc, lam, ev.e, d)
    };
    r.e[0] = mm.energy(a0, c0);
    let nv = mm.nw(v0).max(1e-300);
    let mut v: Vec<f64> = v0.iter().map(|x| sign * x / nv).collect();
    let mut x: Vec<f64> = a0.iter().zip(&v).map(|(a, b)| a + 2.0 * h * b).collect();
    x = mm.consiter(x, c0, &t, 4, 1e-10);
    r.climb.push(a0.to_vec());
    r.climb.push(x.clone());
    let mut alpha = 1e-3;
    let mut mu = f64::NAN;
    let mut gp = f64::NAN;
    for it in 0..o.max_climb {
        if stop() {
            break;
        }
        r.iterations = it + 1;
        let (g, jc, lam, e, dvec) = gp_of(&x);
        gp = g;
        // the followed mode at x
        // (all Ritz pairs of the Krylov space; the one closest to the previous mode, if clearly so)
        let mut ov = f64::NAN;
        if let Some(ms) = crate::minimize::modes_at(mm, &x, c0, &jc, &lam, o.lanczos, o.lanczos, Some(&v), &|_, _| {}, &|| false) {
            if let Some(best) = ms.iter().max_by(|p, q| mm.wdot(&p.v, &v).abs().partial_cmp(&mm.wdot(&q.v, &v).abs()).unwrap_or(std::cmp::Ordering::Equal)) {
                ov = mm.wdot(&best.v, &v);
                if ov.abs() > 0.7 {
                    let sgn = if ov < 0.0 { -1.0 } else { 1.0 };
                    v = best.v.iter().map(|y| sgn * y).collect();
                    mu = best.mu;
                } else {
                    // no clear successor: keep the direction, its Rayleigh quotient as the curvature
                    let hv = mm.model.lagrangian_hvp(&x, &v, c0, &lam);
                    mu = v.iter().zip(&hv).map(|(a, b)| a * b).sum::<f64>() / mm.wdot(&v, &v).max(1e-300);
                }
            }
        }
        progress(&format!("saddle search {}: iteration {}, E {:.6} aJ, |Gp| {:.2e}, mu {:.3e}, overlap {:.3}", if sign > 0.0 { "+" } else { "-" }, it + 1, e, gp, mu, ov.abs()));
        if mu < 0.0 && gp < o.g_saddle {
            r.saddle_found = true;
            obs([dist(&x), e, mu, 2.0]);
            break;
        }
        obs([dist(&x), e, mu, if mu < 0.0 { 1.0 } else { 0.0 }]);
        // dimer steps: uphill along v, downhill perpendicular
        if mu > 0.0 {
            // positive curvature along the mode (activation, as ART nouveau): a fixed step uphill along the tracked
            // mode, then descent perpendicular to it with line search (the energy rises in a controlled way and the
            // mode keeps its identity)
            x = x.iter().zip(&v).map(|(a, b)| a + h * b).collect();
            x = mm.consiter(x, c0, &t, 2, 1e-10);
            let (xn, al, _) = bb_block_perp(mm, &x, c0, &t, &v, alpha, o.nbb, h);
            x = xn;
            alpha = al;
        } else {
            // negative curvature: a Newton step along the mode onto the maximum (g.v / mu), then descent steps
            // perpendicular to it with line search (eigenvector following)
            let gv = mm.wdot(&dvec, &v);
            let sv = (-gv / mu).clamp(-h, h);
            x = x.iter().zip(&v).map(|(a, b)| a + sv * b).collect();
            x = mm.consiter(x, c0, &t, 2, 1e-10);
            let (xn, al, _) = bb_block_perp(mm, &x, c0, &t, &v, alpha, o.nbb, h);
            x = xn;
            alpha = al;
        }
        if it % 4 == 3 {
            r.climb.push(x.clone());
        }
        // runaway: far away from the start or no shape any more
        let dist: Vec<f64> = x.iter().zip(a0).map(|(p, q)| p - q).collect();
        if !(mm.nw(&dist) < 2.0 * mm.nw(a0)) || !x.iter().all(|y| y.is_finite()) {
            break;
        }
    }
    r.climb.push(x.clone());
    r.saddle = x.clone();
    r.mu = mu;
    r.g_saddle = gp;
    r.e[1] = mm.energy(&x, c0);
    if !r.saddle_found {
        r.minimum = x;
        return r;
    }
    // past the saddle and down into the next minimum
    let mut y: Vec<f64> = x.iter().zip(&v).map(|(a, b)| a + 3.0 * h * b).collect();
    y = mm.consiter(y, c0, &t, 4, 1e-10);
    let mut ses = crate::minimize::Session::new(mm, y, c0, Some(t), false);
    r.descent.push(x.clone());
    r.descent.push(ses.a.clone());
    for b in 0..o.max_descent {
        if stop() || ses.converged() {
            break;
        }
        ses.prsd_bb(mm, &|_| {});
        let row = ses.trace.last().cloned();
        obs([dist(&ses.a), mm.energy(&ses.a, c0), f64::NAN, 3.0]);
        if let Some(row) = row {
            progress(&format!("descent {}: block {}, E/Es {:.8}, |Gp| {:.2e}", if sign > 0.0 { "+" } else { "-" }, b + 1, row.e_es, row.gpn));
            if row.gpn < 1e-3 {
                // close to the minimum: Newton
                break;
            }
        }
        r.descent.push(ses.a.clone());
    }
    for _ in 0..o.newton {
        if stop() || ses.converged() {
            break;
        }
        ses.newton_exact(mm, &|_| {});
    }
    r.descent.push(ses.a.clone());
    r.minimum = ses.a.clone();
    r.g_min = ses.trace.last().map_or(f64::NAN, |x| x.gpn);
    obs([dist(&r.minimum), mm.energy(&r.minimum, c0), f64::NAN, 4.0]);
    r.min_found = r.g_min < 1e-5;
    r.e[2] = mm.energy(&r.minimum, c0);
    let back: Vec<f64> = r.minimum.iter().zip(a0).map(|(p, q)| p - q).collect();
    let rot = best_rotation(mm, a0, &r.minimum);
    let mr = rotate(&r.minimum, &rot, mm.ai);
    let back_r: Vec<f64> = mr.iter().zip(a0).map(|(p, q)| p - q).collect();
    r.fell_back = mm.nw(&back).min(mm.nw(&back_r)) < 0.02 * mm.nw(a0);
    r
}

/// a path through the given points resampled to `n` points equally spaced in the W arc length (each point
/// rotated onto its predecessor first); the ends are kept
pub fn resample_path(mm: &MinModel, pts: &[Vec<f64>], n: usize) -> Vec<Vec<f64>> {
    if pts.len() < 2 || n < 2 {
        return pts.to_vec();
    }
    let mut p: Vec<Vec<f64>> = vec![pts[0].clone()];
    for q in &pts[1..] {
        let r = best_rotation(mm, p.last().unwrap(), q);
        p.push(rotate(q, &r, mm.ai));
    }
    let mut l = vec![0.0; p.len()];
    for k in 1..p.len() {
        let d: Vec<f64> = p[k].iter().zip(&p[k - 1]).map(|(a, b)| a - b).collect();
        l[k] = l[k - 1] + mm.nw(&d);
    }
    let total = l[p.len() - 1].max(1e-300);
    (0..n)
        .map(|j| {
            let sj = total * j as f64 / (n - 1) as f64;
            let mut k = 1;
            while k < p.len() - 1 && l[k] < sj {
                k += 1;
            }
            let f = ((sj - l[k - 1]) / (l[k] - l[k - 1]).max(1e-300)).clamp(0.0, 1.0);
            p[k - 1].iter().zip(&p[k]).map(|(a, b)| (1.0 - f) * a + f * b).collect()
        })
        .collect()
}

/// W arc length of a path (each point rotated onto its predecessor)
pub fn path_length(mm: &MinModel, pts: &[Vec<f64>]) -> f64 {
    let mut l = 0.0;
    for k in 1..pts.len() {
        let r = best_rotation(mm, &pts[k - 1], &pts[k]);
        let q = rotate(&pts[k], &r, mm.ai);
        let d: Vec<f64> = q.iter().zip(&pts[k - 1]).map(|(a, b)| a - b).collect();
        l += mm.nw(&d);
    }
    l
}
