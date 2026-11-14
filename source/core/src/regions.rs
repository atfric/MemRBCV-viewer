//! Estimate of the spiculated and non-spiculated surface area of a shape from the local data (H, alpha, beta).
//!
//! Method: an area-weighted two-component Gaussian mixture (full covariances, EM) on the standardised points
//! (H, alpha, beta) of the display mesh. The component with the larger mean H is the spiculated one. Each point
//! gets the posterior probability p of belonging to it:
//! * p >= 0.75: spiculated (red)
//! * p <= 0.25: non-spiculated (green)
//! * otherwise: transition (yellow)
//!
//! Area fractions are the sums of the vertex areas per class; the "soft" spiculated fraction is sum p dA / A.
//! A shape without spicule tips (count 0) is non-spiculated as a whole.

/// classes: 0 non-spiculated, 1 transition, 2 spiculated
#[derive(Clone, Debug, Default)]
pub struct Regions {
    /// posterior probability of the spiculated component per point
    pub p: Vec<f32>,
    pub class: Vec<u8>,
    /// area fractions (non-spiculated, transition, spiculated)
    pub frac: [f64; 3],
    /// sum p dA / A
    pub soft: f64,
    /// mean (H, alpha, beta) of the two components (non-spiculated, spiculated), unstandardised
    pub means: [[f64; 3]; 2],
    /// false: no spicules, everything non-spiculated
    pub fitted: bool,
    /// method details for the info line
    pub info: String,
}

pub const P_HI: f64 = 0.75;
pub const P_LO: f64 = 0.25;

fn inv3(m: &[[f64; 3]; 3]) -> Option<([[f64; 3]; 3], f64)> {
    let d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if !(d > 1e-300) {
        return None;
    }
    let c = |a: usize, b: usize, cc: usize, dd: usize| m[a][b] * m[cc][dd] - m[a][dd] * m[cc][b];
    let inv = [
        [c(1, 1, 2, 2) / d, -c(0, 1, 2, 2) / d, c(0, 1, 1, 2) / d],
        [-c(1, 0, 2, 2) / d, c(0, 0, 2, 2) / d, -c(0, 0, 1, 2) / d],
        [c(1, 0, 2, 1) / d, -c(0, 0, 2, 1) / d, c(0, 0, 1, 1) / d],
    ];
    Some((inv, d))
}

/// classify the points with data (H, alpha, beta) and area weights `w`; `n_tips` = spicule count of the shape
pub fn classify(h: &[f32], a: &[f32], b: &[f32], w: &[f64], n_tips: usize) -> Regions {
    let n = h.len().min(a.len()).min(b.len()).min(w.len());
    let wt: f64 = w[..n].iter().filter(|x| x.is_finite()).sum::<f64>().max(1e-300);
    let mut r = Regions { p: vec![0.0; n], class: vec![0; n], frac: [1.0, 0.0, 0.0], soft: 0.0, means: [[0.0; 3]; 2], fitted: false, info: String::new() };
    if n < 10 || n_tips == 0 {
        return r;
    }
    // standardised features
    let raw: Vec<[f64; 3]> = (0..n).map(|i| [h[i] as f64, a[i] as f64, b[i] as f64]).collect();
    let mut mu = [0.0; 3];
    for i in 0..n {
        for k in 0..3 {
            mu[k] += w[i] * raw[i][k] / wt;
        }
    }
    let mut sd = [0.0; 3];
    for i in 0..n {
        for k in 0..3 {
            sd[k] += w[i] * (raw[i][k] - mu[k]).powi(2) / wt;
        }
    }
    let sd = sd.map(|v| v.sqrt().max(1e-12));
    let x: Vec<[f64; 3]> = raw.iter().map(|p| [0, 1, 2].map(|k| (p[k] - mu[k]) / sd[k])).collect();
    // start: spiculated = the upper 20 % of the area by H
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| x[i][0].partial_cmp(&x[j][0]).unwrap_or(std::cmp::Ordering::Equal));
    let mut resp = vec![0.0f64; n];
    let mut acc = 0.0;
    for &i in idx.iter().rev() {
        resp[i] = 1.0;
        acc += w[i];
        if acc >= 0.2 * wt {
            break;
        }
    }
    let mut ll_old = f64::NEG_INFINITY;
    let mut m = [[0.0; 3]; 2];
    for _ in 0..200 {
        // M step
        let mut pi = [0.0; 2];
        let mut cov = [[[0.0; 3]; 3]; 2];
        m = [[0.0; 3]; 2];
        for i in 0..n {
            let g = [1.0 - resp[i], resp[i]];
            for c in 0..2 {
                pi[c] += w[i] * g[c];
                for k in 0..3 {
                    m[c][k] += w[i] * g[c] * x[i][k];
                }
            }
        }
        if pi[0] < 1e-9 * wt || pi[1] < 1e-9 * wt {
            break;
        }
        for c in 0..2 {
            for k in 0..3 {
                m[c][k] /= pi[c];
            }
        }
        for i in 0..n {
            let g = [1.0 - resp[i], resp[i]];
            for c in 0..2 {
                let d = [0, 1, 2].map(|k| x[i][k] - m[c][k]);
                for p in 0..3 {
                    for q in 0..3 {
                        cov[c][p][q] += w[i] * g[c] * d[p] * d[q];
                    }
                }
            }
        }
        let mut icov = [[[0.0; 3]; 3]; 2];
        let mut lnorm = [0.0; 2];
        let mut ok = true;
        for c in 0..2 {
            for p in 0..3 {
                for q in 0..3 {
                    cov[c][p][q] /= pi[c];
                }
                cov[c][p][p] += 1e-6;
            }
            match inv3(&cov[c]) {
                Some((iv, det)) => {
                    icov[c] = iv;
                    lnorm[c] = (pi[c] / wt).ln() - 0.5 * det.ln();
                }
                None => ok = false,
            }
        }
        if !ok {
            break;
        }
        // E step
        let mut ll = 0.0;
        for i in 0..n {
            let mut lp = [0.0; 2];
            for c in 0..2 {
                let d = [0, 1, 2].map(|k| x[i][k] - m[c][k]);
                let mut q = 0.0;
                for p in 0..3 {
                    for s in 0..3 {
                        q += d[p] * icov[c][p][s] * d[s];
                    }
                }
                lp[c] = lnorm[c] - 0.5 * q;
            }
            let mx = lp[0].max(lp[1]);
            let (e0, e1) = ((lp[0] - mx).exp(), (lp[1] - mx).exp());
            resp[i] = e1 / (e0 + e1);
            ll += w[i] * (mx + (e0 + e1).ln());
        }
        if (ll - ll_old).abs() <= 1e-10 * ll.abs().max(1.0) {
            break;
        }
        ll_old = ll;
    }
    // the spiculated component is the one with the larger mean H
    let spic = if m[1][0] >= m[0][0] { 1 } else { 0 };
    for c in 0..2 {
        for k in 0..3 {
            r.means[if c == spic { 1 } else { 0 }][k] = mu[k] + sd[k] * m[c][k];
        }
    }
    let mut fr = [0.0; 3];
    let mut soft = 0.0;
    for i in 0..n {
        let p = if spic == 1 { resp[i] } else { 1.0 - resp[i] };
        r.p[i] = p as f32;
        let c = if p >= P_HI { 2 } else if p <= P_LO { 0 } else { 1 };
        r.class[i] = c;
        fr[c as usize] += w[i];
        soft += w[i] * p;
    }
    r.frac = fr.map(|v| v / wt);
    r.soft = soft / wt;
    r.fitted = true;
    r
}

/// colour of a class: green non-spiculated, yellow transition, red spiculated
pub fn class_color(c: u8) -> [f32; 3] {
    match c {
        2 => [0.85, 0.12, 0.10],
        1 => [0.95, 0.85, 0.15],
        _ => [0.15, 0.70, 0.25],
    }
}

/// vertex areas of a triangle mesh (a third of the adjacent triangle areas)
pub fn vertex_areas(x: &[[f32; 3]], faces: &[[u32; 3]]) -> Vec<f64> {
    let mut a = vec![0.0; x.len()];
    for f in faces {
        let (i, j, k) = (f[0] as usize, f[1] as usize, f[2] as usize);
        if i >= x.len() || j >= x.len() || k >= x.len() {
            continue;
        }
        let u = [0, 1, 2].map(|c| (x[j][c] - x[i][c]) as f64);
        let v = [0, 1, 2].map(|c| (x[k][c] - x[i][c]) as f64);
        let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let t = 0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt() / 3.0;
        a[i] += t;
        a[j] += t;
        a[k] += t;
    }
    a
}

/// Tip-based regions (Ctrl+R): spicules whose tips are closer than `LINK` times the typical tip distance (median
/// nearest-neighbour Euclidean distance) are linked; the surface around and between linked tips is spiculated, the
/// surface between tips farther apart is not.
///
/// For a surface point p (as a direction from the centroid of the shape; this removes the depth of the valleys
/// between spicules) with nearest tip i and second nearest tip k at angles th_i <= th_k:
/// * between linked tips: i, k linked and th_i + th_k <= `BETWEEN` x angle(i, k): spiculated;
///   up to `BETWEEN_T` x angle(i, k): transition
/// * around a single tip: th_i <= rho (half the typical nearest-neighbour angle of the tips): spiculated;
///   up to 1.25 rho: transition
/// * otherwise non-spiculated
pub const LINK: f64 = 1.5;
pub const BETWEEN: f64 = 1.3;
pub const BETWEEN_T: f64 = 1.5;

pub fn classify_tips(x: &[[f32; 3]], w: &[f64], tips: &[[f32; 3]]) -> Regions {
    let n = x.len().min(w.len());
    let wt: f64 = w[..n].iter().sum::<f64>().max(1e-300);
    let mut r = Regions { p: vec![0.0; n], class: vec![0; n], frac: [1.0, 0.0, 0.0], soft: 0.0, means: [[0.0; 3]; 2], fitted: false, info: String::new() };
    let nt = tips.len();
    if n == 0 || nt == 0 {
        r.info = "no spicules".into();
        return r;
    }
    // centroid (area-weighted) and directions
    let mut c = [0.0f64; 3];
    for i in 0..n {
        for k in 0..3 {
            c[k] += w[i] * x[i][k] as f64 / wt;
        }
    }
    let dir = |p: &[f32; 3]| {
        let v = [p[0] as f64 - c[0], p[1] as f64 - c[1], p[2] as f64 - c[2]];
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(1e-300);
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let ang = |a: &[f64; 3], b: &[f64; 3]| (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).clamp(-1.0, 1.0).acos();
    let td: Vec<[f64; 3]> = tips.iter().map(dir).collect();
    let dist = |i: usize, j: usize| ((0..3).map(|k| (tips[i][k] - tips[j][k]) as f64).map(|v| v * v).sum::<f64>()).sqrt();
    // typical tip distance and angle: medians of the nearest-neighbour values
    let median = |mut v: Vec<f64>| {
        v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
    };
    let (dtyp, atyp) = if nt >= 2 {
        let nn_d: Vec<f64> = (0..nt).map(|i| (0..nt).filter(|&j| j != i).map(|j| dist(i, j)).fold(f64::INFINITY, f64::min)).collect();
        let nn_a: Vec<f64> = (0..nt).map(|i| (0..nt).filter(|&j| j != i).map(|j| ang(&td[i], &td[j])).fold(f64::INFINITY, f64::min)).collect();
        (median(nn_d), median(nn_a))
    } else {
        (f64::NAN, 1.0)
    };
    let linked = |i: usize, j: usize| nt >= 2 && dist(i, j) <= LINK * dtyp;
    let rho = 0.5 * atyp;
    // links and clusters (for the info line)
    let mut nlinks = 0;
    let mut comp: Vec<usize> = (0..nt).collect();
    fn root(c: &mut [usize], i: usize) -> usize {
        let mut i = i;
        while c[i] != i {
            c[i] = c[c[i]];
            i = c[i];
        }
        i
    }
    for i in 0..nt {
        for j in i + 1..nt {
            if linked(i, j) {
                nlinks += 1;
                let (a, b) = (root(&mut comp, i), root(&mut comp, j));
                comp[a] = b;
            }
        }
    }
    let nclusters = (0..nt).filter(|&i| root(&mut comp, i) == i).count();
    let mut fr = [0.0; 3];
    for p in 0..n {
        let d = dir(&x[p]);
        let mut a: Vec<(f64, usize)> = (0..nt).map(|i| (ang(&d, &td[i]), i)).collect();
        a.sort_by(|u, v| u.0.partial_cmp(&v.0).unwrap_or(std::cmp::Ordering::Equal));
        let (ti, i) = a[0];
        let mut cls = if ti <= rho { 2 } else if ti <= 1.25 * rho { 1 } else { 0 };
        if cls < 2 && nt >= 2 {
            // between linked tips: the nearest tip and any linked tip close by
            for &(tk, k) in a.iter().skip(1).take(5) {
                if !linked(i, k) {
                    continue;
                }
                let aik = ang(&td[i], &td[k]).max(1e-12);
                let q = (ti + tk) / aik;
                if q <= BETWEEN {
                    cls = 2;
                    break;
                } else if q <= BETWEEN_T {
                    cls = cls.max(1);
                }
            }
        }
        r.class[p] = cls;
        r.p[p] = [0.0, 0.5, 1.0][cls as usize];
        fr[cls as usize] += w[p];
    }
    r.frac = fr.map(|v| v / wt);
    r.soft = r.frac[2] + 0.5 * r.frac[1];
    r.fitted = true;
    r.info = format!("{nt} tips, typical tip distance {:.3}, {nlinks} links (<= {LINK} x), {nclusters} cluster(s)", dtyp);
    r
}
