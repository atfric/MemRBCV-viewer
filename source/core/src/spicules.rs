//! Spicule count from local maxima of the mean curvature H on a triangulated grid mesh
//! (port of Chain_spicules() in MemRBC.CUDA R/Spicules.R, same defaults and definitions).
//!
//! A spicule tip is a strict local maximum of `sign * H` over its `ring`-neighbourhood on the mesh with
//! `sign * H >= h_crit`; maxima closer than `merge` (Euclidean, length unit of the shape) to a higher tip
//! are merged into it. Polarity P = |mean unit vector from the centroid to the tips|.

#[derive(Clone, Copy, Debug)]
pub struct SpiculeSettings {
    pub h_crit: f64,
    pub ring: usize,
    pub merge: f64,
    pub sign: f64,
}

impl Default for SpiculeSettings {
    fn default() -> Self {
        SpiculeSettings { h_crit: 2.0, ring: 2, merge: 0.5, sign: 1.0 }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Spicules {
    /// number of spicules
    pub n: usize,
    pub h_tip_min: f64,
    pub h_tip_max: f64,
    /// largest local maximum below h_crit (margin of the threshold); NaN if none
    pub h_next: f64,
    /// polarity (0: evenly spread, towards 1: all on one side); NaN without tips
    pub polarity: f64,
    /// tip positions
    pub tips: Vec<[f32; 3]>,
    /// all local maxima (count)
    pub n_maxima: usize,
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

pub fn count(hfield: &[f32], x: &[[f32; 3]], nb: &[Vec<u32>], st: &SpiculeSettings, mesh: &str) -> Spicules {
    let n = hfield.len().min(x.len()).min(nb.len());
    let h: Vec<f64> = (0..n).map(|i| st.sign * hfield[i] as f64).collect();
    // max over the closed ring-neighbourhood
    let mut d = h.clone();
    for _ in 0..st.ring {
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
    let mut tips: Vec<usize> = Vec::new();
    for &m in maxima.iter().filter(|&&m| h[m] >= st.h_crit) {
        let p = x[m];
        let far = tips.iter().all(|&t| {
            let q = x[t];
            let dd = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)) as f64;
            dd.sqrt() > st.merge
        });
        if st.merge <= 0.0 || far {
            tips.push(m);
        }
    }
    let below = maxima.iter().map(|&m| h[m]).filter(|&v| v < st.h_crit).fold(f64::NEG_INFINITY, f64::max);
    // polarity
    let mut c = [0.0f64; 3];
    for p in &x[..n] {
        for k in 0..3 {
            c[k] += p[k] as f64 / n.max(1) as f64;
        }
    }
    let mut m = [0.0f64; 3];
    for &t in &tips {
        let u = [x[t][0] as f64 - c[0], x[t][1] as f64 - c[1], x[t][2] as f64 - c[2]];
        let l = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt().max(1e-300);
        for k in 0..3 {
            m[k] += u[k] / l / tips.len() as f64;
        }
    }
    let ht: Vec<f64> = tips.iter().map(|&t| hfield[t] as f64).collect();
    Spicules {
        n: tips.len(),
        h_tip_min: ht.iter().copied().fold(f64::INFINITY, f64::min),
        h_tip_max: ht.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        h_next: if below.is_finite() { st.sign * below } else { f64::NAN },
        polarity: if tips.is_empty() { f64::NAN } else { (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() },
        tips: tips.iter().map(|&t| x[t]).collect(),
        n_maxima: maxima.len(),
        mesh: mesh.to_string(),
    }
}
