//! Spicule count from local extrema of the mean curvature H on a triangulated grid mesh
//! (port of Chain_spicules() in MemRBC.CUDA R/Spicules.R, extended).
//!
//! A spicule tip is a strict local maximum of `sign * H` over its `ring`-neighbourhood on the mesh with
//! `sign * H >= h_crit` (H = k1 + k2, sum of the principal curvatures). With `both` (default) the local minima
//! with `-sign * H >= h_crit` are counted as well (negative-curvature spicules: inward tips / dimples). A tip must
//! also be nearly umbilic: anisotropy |k1 - k2| / |k1 + k2| = sqrt(H^2 - 4K) / |H| <= `umbilic` (K = k1 k2 the
//! Gaussian curvature; 0 or less: no such test). This drops ridges and rims (one large principal curvature)
//! that are local extrema of H but no caps. Maxima closer than `merge` (Euclidean, length unit of the shape) to
//! a higher tip of the same polarity are merged into it. Polarity P = |mean unit vector from the centroid to the
//! tips| (all tips).

#[derive(Clone, Copy, Debug)]
pub struct SpiculeSettings {
    pub h_crit: f64,
    pub ring: usize,
    pub merge: f64,
    pub sign: f64,
    /// count the tips of both signs of H
    pub both: bool,
    /// largest anisotropy |k1 - k2| / |k1 + k2| at a tip (<= 0: not tested)
    pub umbilic: f64,
}

static DEFAULTS: std::sync::Mutex<(bool, f64)> = std::sync::Mutex::new((true, 0.3));

/// defaults of `both` and `umbilic` for new documents (command line)
pub fn set_defaults(both: bool, umbilic: f64) {
    *DEFAULTS.lock().unwrap() = (both, umbilic);
}

/// present defaults (both, umbilic)
pub fn defaults() -> (bool, f64) {
    *DEFAULTS.lock().unwrap()
}

impl Default for SpiculeSettings {
    fn default() -> Self {
        let (both, umbilic) = *DEFAULTS.lock().unwrap();
        SpiculeSettings { h_crit: 2.0, ring: 2, merge: 0.5, sign: 1.0, both, umbilic }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Spicules {
    /// number of spicules (both signs)
    pub n: usize,
    /// tips with sign * H > 0 / < 0
    pub n_pos: usize,
    pub n_neg: usize,
    /// range of H over the positive tips (NaN if none)
    pub h_tip_min: f64,
    pub h_tip_max: f64,
    /// range of H over the negative tips (NaN if none)
    pub h_neg_min: f64,
    pub h_neg_max: f64,
    /// largest local maximum of sign * H below h_crit (margin of the threshold, in H); NaN if none
    pub h_next: f64,
    /// lowest local minimum of sign * H above -h_crit (with `both`); NaN if none
    pub h_next_neg: f64,
    /// polarity (0: evenly spread, towards 1: all on one side); NaN without tips
    pub polarity: f64,
    /// tip positions
    pub tips: Vec<[f32; 3]>,
    /// +1 / -1 per tip (sign of sign * H)
    pub tips_sign: Vec<i8>,
    /// anisotropy |k1 - k2| / |k1 + k2| per tip (NaN without K)
    pub tips_aniso: Vec<f32>,
    /// tip parameters (u = polar angle, v = azimuth) when the mesh vertices have them
    pub tips_uv: Vec<[f64; 2]>,
    /// (H, alpha, beta) at the tips when the strain fields are given (for the scatter plot)
    pub tips_hab: Vec<[f32; 3]>,
    /// all local extrema counted (maxima of sign * H, and minima with `both`)
    pub n_maxima: usize,
    /// extrema beyond h_crit not counted because they are not umbilic enough
    pub n_aniso: usize,
    /// settings used
    pub both: bool,
    pub umbilic: f64,
    /// mesh used: "stored grid ..." or "GLS display mesh"
    pub mesh: String,
}

/// vertex neighbours (edges of the triangulation)
pub fn neighbours(n: usize, faces: &[[u32; 3]]) -> Vec<Vec<u32>> {
    let mut nb: Vec<Vec<u32>> = vec![Vec::new(); n];
    for f in faces {
        for (a, b) in [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])] {
            if (a as usize) < n && (b as usize) < n && a != b {
                nb[a as usize].push(b);
                nb[b as usize].push(a);
            }
        }
    }
    for l in nb.iter_mut() {
        l.sort_unstable();
        l.dedup();
    }
    nb
}

/// `uv`: (u, v) of the mesh vertices, to report the tip parameters
pub fn count(hfield: &[f32], x: &[[f32; 3]], nb: &[Vec<u32>], st: &SpiculeSettings, mesh: &str, uv: Option<(&[f64], &[f64])>) -> Spicules {
    count_k(hfield, None, x, nb, st, mesh, uv, None)
}

/// as [count]; `ab`: alpha and beta per mesh point, to report (H, alpha, beta) at the tips
pub fn count_ab(hfield: &[f32], x: &[[f32; 3]], nb: &[Vec<u32>], st: &SpiculeSettings, mesh: &str, uv: Option<(&[f64], &[f64])>, ab: Option<(&[f32], &[f32])>) -> Spicules {
    count_k(hfield, None, x, nb, st, mesh, uv, ab)
}

/// strict local maxima of h over the ring-neighbourhood, highest first
fn local_maxima(h: &[f64], nb: &[Vec<u32>], ring: usize) -> Vec<usize> {
    let n = h.len();
    let mut d = h.to_vec();
    for _ in 0..ring {
        let prev = d.clone();
        for i in 0..n {
            for &k in &nb[i] {
                let v = prev[k as usize];
                if v > d[i] {
                    d[i] = v;
                }
            }
        }
    }
    let mut maxima: Vec<usize> = (0..n)
        .filter(|&i| {
            if nb[i].is_empty() || !h[i].is_finite() {
                return false;
            }
            let m1 = nb[i].iter().map(|&k| h[k as usize]).fold(f64::NEG_INFINITY, f64::max);
            h[i] >= d[i] && h[i] > m1 && m1.is_finite()
        })
        .collect();
    maxima.sort_by(|&a, &b| h[b].partial_cmp(&h[a]).unwrap_or(std::cmp::Ordering::Equal));
    maxima
}

/// anisotropy |k1 - k2| / |k1 + k2| = sqrt(max(0, H^2 - 4K)) / |H|
pub fn anisotropy(h: f64, k: f64) -> f64 {
    (h * h - 4.0 * k).max(0.0).sqrt() / h.abs().max(1e-300)
}

/// as [count_ab], with the Gaussian curvature `kfield` for the umbilic test (None: not tested)
#[allow(clippy::too_many_arguments)]
pub fn count_k(hfield: &[f32], kfield: Option<&[f32]>, x: &[[f32; 3]], nb: &[Vec<u32>], st: &SpiculeSettings, mesh: &str, uv: Option<(&[f64], &[f64])>, ab: Option<(&[f32], &[f32])>) -> Spicules {
    let n = hfield.len().min(x.len()).min(nb.len());
    let kf = kfield.filter(|k| k.len() >= n);
    let aniso = |i: usize| kf.map_or(f64::NAN, |k| anisotropy(hfield[i] as f64, k[i] as f64));
    let mut tips: Vec<(usize, i8)> = Vec::new();
    let mut n_maxima = 0;
    let mut n_aniso = 0;
    let mut h_next = f64::NAN;
    let mut h_next_neg = f64::NAN;
    let signs: &[f64] = if st.both { &[1.0, -1.0] } else { &[1.0] };
    for &pol in signs {
        let h: Vec<f64> = (0..n).map(|i| pol * st.sign * hfield[i] as f64).collect();
        let maxima = local_maxima(&h, &nb[..n], st.ring);
        n_maxima += maxima.len();
        let first = tips.len();
        // connected regions of h >= h_crit on the mesh: one spicule each (its highest umbilic extremum is the tip)
        let mut comp = vec![usize::MAX; n];
        let mut nc = 0;
        for s0 in 0..n {
            if comp[s0] != usize::MAX || !(h[s0] >= st.h_crit) {
                continue;
            }
            let mut stack = vec![s0];
            comp[s0] = nc;
            while let Some(i) = stack.pop() {
                for &k in &nb[i] {
                    let k = k as usize;
                    if k < n && comp[k] == usize::MAX && h[k] >= st.h_crit {
                        comp[k] = nc;
                        stack.push(k);
                    }
                }
            }
            nc += 1;
        }
        let mut comp_used = vec![false; nc];
        for &m in maxima.iter().filter(|&&m| h[m] >= st.h_crit) {
            if comp_used[comp[m]] {
                // a second extremum on a spicule already counted
                continue;
            }
            if st.umbilic > 0.0 && kf.is_some() && !(aniso(m) <= st.umbilic) {
                n_aniso += 1;
                continue;
            }
            let p = x[m];
            let far = tips[first..].iter().all(|&(t, _)| {
                let q = x[t];
                let dd = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)) as f64;
                dd.sqrt() > st.merge
            });
            if (st.merge <= 0.0 || far) && !comp_used[comp[m]] {
                comp_used[comp[m]] = true;
                tips.push((m, if pol > 0.0 { 1 } else { -1 }));
            }
        }
        let below = maxima.iter().map(|&m| h[m]).filter(|&v| v < st.h_crit).fold(f64::NEG_INFINITY, f64::max);
        let v = if below.is_finite() { pol * st.sign * below } else { f64::NAN };
        if pol > 0.0 {
            h_next = v;
        } else {
            h_next_neg = v;
        }
    }
    // polarity
    let mut c = [0.0f64; 3];
    for p in &x[..n] {
        for k in 0..3 {
            c[k] += p[k] as f64 / n.max(1) as f64;
        }
    }
    let mut m = [0.0f64; 3];
    for &(t, _) in &tips {
        let u = [x[t][0] as f64 - c[0], x[t][1] as f64 - c[1], x[t][2] as f64 - c[2]];
        let l = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt().max(1e-300);
        for k in 0..3 {
            m[k] += u[k] / l / tips.len() as f64;
        }
    }
    let range = |sg: i8| {
        let v: Vec<f64> = tips.iter().filter(|t| t.1 == sg).map(|&(t, _)| hfield[t] as f64).collect();
        if v.is_empty() {
            (f64::NAN, f64::NAN)
        } else {
            (v.iter().copied().fold(f64::INFINITY, f64::min), v.iter().copied().fold(f64::NEG_INFINITY, f64::max))
        }
    };
    let (pmin, pmax) = range(1);
    let (nmin, nmax) = range(-1);
    Spicules {
        n: tips.len(),
        n_pos: tips.iter().filter(|t| t.1 > 0).count(),
        n_neg: tips.iter().filter(|t| t.1 < 0).count(),
        h_tip_min: pmin,
        h_tip_max: pmax,
        h_neg_min: nmin,
        h_neg_max: nmax,
        h_next,
        h_next_neg,
        polarity: if tips.is_empty() { f64::NAN } else { (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() },
        tips: tips.iter().map(|&(t, _)| x[t]).collect(),
        tips_sign: tips.iter().map(|&(_, s)| s).collect(),
        tips_aniso: tips.iter().map(|&(t, _)| aniso(t) as f32).collect(),
        tips_hab: match ab {
            Some((a, b)) if a.len() >= n && b.len() >= n => tips.iter().map(|&(t, _)| [hfield[t], a[t], b[t]]).collect(),
            _ => Vec::new(),
        },
        tips_uv: match uv {
            Some((u, v)) if u.len() >= n && v.len() >= n => tips.iter().map(|&(t, _)| [u[t], v[t]]).collect(),
            _ => Vec::new(),
        },
        n_maxima,
        n_aniso,
        both: st.both,
        umbilic: st.umbilic,
        mesh: mesh.to_string(),
    }
}

/// unit vector of the parameter point (u = polar angle, v = azimuth)
pub fn uv_dir(p: [f64; 2]) -> [f64; 3] {
    let (su, cu) = p[0].sin_cos();
    let (sv, cv) = p[1].sin_cos();
    [su * cv, su * sv, cu]
}

/// parameter point of a unit vector
pub fn dir_uv(d: [f64; 3]) -> [f64; 2] {
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-300);
    [(d[2] / r).clamp(-1.0, 1.0).acos(), d[1].atan2(d[0])]
}

/// angle between two parameter points on the unit sphere
pub fn uv_angle(a: [f64; 2], b: [f64; 2]) -> f64 {
    let (p, q) = (uv_dir(a), uv_dir(b));
    let c = p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let x = [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]];
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().atan2(c)
}

/// default largest parameter-sphere angle (rad) a tip may move between two snapshots and stay on its track
pub const TRACK_CUTOFF: f64 = 0.35;

/// link the tips of successive snapshots (minimisation steps or chain frames) into tracks: closest pairs first,
/// each tip at most once, pairs farther apart than `cutoff` (rad on the parameter sphere) are not linked. A tip
/// without a predecessor starts a track, a track without a successor ends. Returns the tracks with >= 2 points.
pub fn tracks(snaps: &[Vec<[f64; 2]>], cutoff: f64) -> Vec<Vec<[f64; 2]>> {
    let mut all: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut active: Vec<usize> = Vec::new();
    for snap in snaps {
        let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
        for (ai, &t) in active.iter().enumerate() {
            let last = *all[t].last().unwrap();
            for (k, &p) in snap.iter().enumerate() {
                let d = uv_angle(last, p);
                if d <= cutoff {
                    pairs.push((d, ai, k));
                }
            }
        }
        pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let mut used_a = vec![false; active.len()];
        let mut next: Vec<Option<usize>> = vec![None; snap.len()];
        for (_, ai, k) in pairs {
            if !used_a[ai] && next[k].is_none() {
                used_a[ai] = true;
                next[k] = Some(active[ai]);
            }
        }
        let mut new_active = Vec::with_capacity(snap.len());
        for (k, &p) in snap.iter().enumerate() {
            let t = match next[k] {
                Some(t) => t,
                None => {
                    all.push(Vec::new());
                    all.len() - 1
                }
            };
            all[t].push(p);
            new_active.push(t);
        }
        active = new_active;
    }
    all.into_iter().filter(|t| t.len() >= 2).collect()
}

/// points along a track on the parameter sphere, great-circle segments subdivided to steps <= `max_step` rad
pub fn densify(track: &[[f64; 2]], max_step: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for w in track.windows(2) {
        let (p, q) = (uv_dir(w[0]), uv_dir(w[1]));
        let ang = uv_angle(w[0], w[1]);
        let m = ((ang / max_step).ceil() as usize).max(1);
        let s = ang.sin();
        for i in 0..m {
            let t = i as f64 / m as f64;
            let d = if s < 1e-9 {
                [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]), p[2] + t * (q[2] - p[2])]
            } else {
                let (fa, fb) = (((1.0 - t) * ang).sin() / s, (t * ang).sin() / s);
                [fa * p[0] + fb * q[0], fa * p[1] + fb * q[1], fa * p[2] + fb * q[2]]
            };
            out.push(dir_uv(d));
        }
    }
    if let Some(l) = track.last() {
        out.push(*l);
    }
    out
}
