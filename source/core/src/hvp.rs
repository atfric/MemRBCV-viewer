//! Exact Hessian-vector products of the Lagrangian L = E - sum_k lam_k Q_k (Q = Area, Volume[, C]) by
//! forward-mode differentiation: the analytic gradient of L is evaluated once with dual numbers
//! A + eps V, whose eps-part is H V (as R's double autograd in MemRBC.CUDA Newton_Chain, without finite
//! difference error). The gradient formulas are those of `Model::evaluate` (geom.rs), written for a generic
//! number type.

use crate::geom::{dot_mixed, Model, Tab};
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub};

pub trait Num: Copy + Send + Sync + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> + AddAssign {
    fn c(x: f64) -> Self;
    fn sqrt(self) -> Self;
    /// multiply by a plain number
    fn s(self, x: f64) -> Self;
    /// number of float64 parts (1 for f64, 2 for a dual number), for the vectorised sums over the basis
    const NP: usize;
    fn part(self, i: usize) -> f64;
    fn from_parts(p: &[f64]) -> Self;
}

impl Num for f64 {
    fn c(x: f64) -> f64 {
        x
    }
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    fn s(self, x: f64) -> f64 {
        self * x
    }
    const NP: usize = 1;
    fn part(self, _i: usize) -> f64 {
        self
    }
    fn from_parts(p: &[f64]) -> f64 {
        p[0]
    }
}

/// dual number v + d eps (eps^2 = 0)
#[derive(Clone, Copy, Debug, Default)]
pub struct Dual {
    pub v: f64,
    pub d: f64,
}

impl Add for Dual {
    type Output = Dual;
    fn add(self, o: Dual) -> Dual {
        Dual { v: self.v + o.v, d: self.d + o.d }
    }
}
impl Sub for Dual {
    type Output = Dual;
    fn sub(self, o: Dual) -> Dual {
        Dual { v: self.v - o.v, d: self.d - o.d }
    }
}
impl Mul for Dual {
    type Output = Dual;
    fn mul(self, o: Dual) -> Dual {
        Dual { v: self.v * o.v, d: self.d * o.v + self.v * o.d }
    }
}
impl Div for Dual {
    type Output = Dual;
    fn div(self, o: Dual) -> Dual {
        let q = self.v / o.v;
        Dual { v: q, d: (self.d - q * o.d) / o.v }
    }
}
impl Neg for Dual {
    type Output = Dual;
    fn neg(self) -> Dual {
        Dual { v: -self.v, d: -self.d }
    }
}
impl AddAssign for Dual {
    fn add_assign(&mut self, o: Dual) {
        self.v += o.v;
        self.d += o.d;
    }
}
impl Num for Dual {
    fn c(x: f64) -> Dual {
        Dual { v: x, d: 0.0 }
    }
    fn sqrt(self) -> Dual {
        let r = self.v.sqrt();
        Dual { v: r, d: self.d / (2.0 * r) }
    }
    fn s(self, x: f64) -> Dual {
        Dual { v: self.v * x, d: self.d * x }
    }
    const NP: usize = 2;
    fn part(self, i: usize) -> f64 {
        if i == 0 {
            self.v
        } else {
            self.d
        }
    }
    fn from_parts(p: &[f64]) -> Dual {
        Dual { v: p[0], d: p[1] }
    }
}

type V3<T> = [T; 3];

#[inline]
fn add<T: Num>(a: V3<T>, b: V3<T>) -> V3<T> {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn sub<T: Num>(a: V3<T>, b: V3<T>) -> V3<T> {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn mul<T: Num>(a: V3<T>, s: T) -> V3<T> {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
fn dot<T: Num>(a: V3<T>, b: V3<T>) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross<T: Num>(a: V3<T>, b: V3<T>) -> V3<T> {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

impl Model {
    /// gradient of L = E - sum_k lam_k Q_k (Q = Area, Volume, C; lam.len() = 2 or 3) for a generic number type
    pub fn lagrangian_gradient<T: Num>(&self, a: &[T], c0: f64, lam: &[f64]) -> Vec<T> {
        let ai = self.basis.ai;
        assert_eq!(a.len(), 3 * ai);
        let nd = self.grid.ndof();
        let par = &self.par;
        let zero = T::c(0.0);
        // per thread: sums (area, curv) and 5 gradient pieces x [ai, 3]: A, V, C, H2, Ws
        let tab = self.table();
        // the coefficients split into float64 parts (value, derivative), so the sums over the basis vectorise
        let np = T::NP;
        let ap: Vec<Vec<f64>> = (0..np).map(|i| a.iter().map(|x| x.part(i)).collect()).collect();
        let n15 = 5 * 3 * ai;
        let parts: Vec<([T; 2], Vec<f64>)> = crate::geom::par_chunks(nd, |lo, hi| self.grad_points_any::<T>(lo, hi, &tab, &ap, c0));
        let mut sums = [zero; 2];
        let mut gs = vec![0.0f64; np * n15];
        for (s, gp) in parts {
            sums[0] += s[0];
            sums[1] += s[1];
            for (x, y) in gs.iter_mut().zip(gp) {
                *x += y;
            }
        }
        let g: Vec<T> = (0..n15).map(|k| T::from_parts(&[gs[k], if np > 1 { gs[n15 + k] } else { 0.0 }][..np])).collect();
        let (area, curv) = (sums[0], sums[1]);
        let n3 = 3 * ai;
        let ade1 = (curv / area).s(2.0 * par.k_ade);
        let ade2 = (curv * curv / (area * area)).s(par.k_ade);
        (0..n3)
            .map(|i| {
                let (ga, gv, gc, gh2, gws) = (g[i], g[n3 + i], g[2 * n3 + i], g[3 * n3 + i], g[4 * n3 + i]);
                let ge = (gh2 - gc.s(2.0 * c0) + ga.s(c0 * c0)).s(par.k_b / 2.0) + ade1 * gc - ade2 * ga + gws;
                let mut gl = ge - ga.s(lam[0]) - gv.s(lam[1]);
                if lam.len() > 2 {
                    gl = gl - gc.s(lam[2]);
                }
                gl
            })
            .collect()
    }

    /// pass over the grid points lo..hi of [Model::lagrangian_gradient] (with AVX2 where the CPU has it)
    fn grad_points_any<T: Num>(&self, lo: usize, hi: usize, tab: &Tab, ap: &[Vec<f64>], c0: f64) -> ([T; 2], Vec<f64>) {
        #[cfg(target_arch = "x86_64")]
        if crate::geom::has_avx2() {
            // SAFETY: the CPU supports AVX2 (checked at run time)
            return unsafe { grad_points_avx2::<T>(self, lo, hi, tab, ap, c0) };
        }
        self.grad_points::<T>(lo, hi, tab, ap, c0)
    }

    #[inline(always)]
    fn grad_points<T: Num>(&self, lo: usize, hi: usize, tab: &Tab, ap: &[Vec<f64>], _c0: f64) -> ([T; 2], Vec<f64>) {
        let ai = self.basis.ai;
        let par = &self.par;
        let zero = T::c(0.0);
        let np = T::NP;
        let n15 = 5 * 3 * ai;
                        let mut w = self.basis.work();
                        let mut sums = [zero; 2];
                        // gradient pieces per part: [part][5 quantities x 3 x ai]
                        let mut g = vec![0.0f64; np * n15];
                        for k in lo..hi {
                            // basis values: float64 table, float32 table (mixed precision) converted, or evaluated
                            let y: &[f64] = match &tab {
                                Tab::D(t) => &t[k * 6 * ai..(k + 1) * 6 * ai],
                                Tab::S(t) => {
                                    for (d, s) in w.y.iter_mut().zip(&t[k * 6 * ai..(k + 1) * 6 * ai]) {
                                        *d = *s as f64;
                                    }
                                    &w.y
                                }
                                Tab::None => {
                                    self.basis.eval(self.grid.u[k], self.grid.v[k], 2, &mut w);
                                    &w.y
                                }
                            };
                            let mut d = [[zero; 3]; 6];
                            for (q, dq) in d.iter_mut().enumerate() {
                                let yq = &y[q * ai..(q + 1) * ai];
                                for c in 0..3 {
                                    let mut pp = [0.0f64; 2];
                                    for (i, api) in ap.iter().enumerate() {
                                        pp[i] = dot_mixed(yq, &api[c * ai..(c + 1) * ai]);
                                    }
                                    dq[c] = T::from_parts(&pp[..np]);
                                }
                            }
                            let [x, xu, xv, xuu, xuv, xvv] = d;
                            let nr = cross(xu, xv);
                            let e = dot(xu, xu);
                            let ff = dot(xu, xv);
                            let g_ = dot(xv, xv);
                            let da = (e * g_ - ff * ff).sqrt();
                            let inn = T::c(1.0) / da;
                            let n = mul(nr, inn);
                            let l2 = dot(xuu, n);
                            let m2 = dot(xuv, n);
                            let nn2 = dot(xvv, n);
                            let curv = -(e * nn2 + g_ * l2 - (ff * m2).s(2.0)) * inn;
                            let wk = self.grid.w[k];
                            sums[0] += da.s(wk);
                            sums[1] += curv.s(wk);
                            let r = &self.refs[k];
                            let m = (e.s(r.gi11) + ff.s(r.gi12) + g_.s(r.gi22)).s(0.5);
                            let al = da.s(1.0 / r.da) - T::c(1.0);
                            let be = m / (al + T::c(1.0)) - T::c(1.0);
                            let cau = mul(sub(mul(xu, g_), mul(xv, ff)), inn);
                            let cav = mul(sub(mul(xv, e), mul(xu, ff)), inn);
                            let dsec = |xss: V3<T>, s: T| -> (V3<T>, V3<T>, V3<T>) { (sub(mul(cross(xv, xss), inn), mul(cau, s * inn)), sub(mul(cross(xss, xu), inn), mul(cav, s * inn)), mul(nr, inn)) };
                            let dl = dsec(xuu, l2);
                            let dm = dsec(xuv, m2);
                            let dn = dsec(xvv, nn2);
                            let two = T::c(2.0);
                            let ku = sub(mul(add(add(mul(xu, two * nn2), mul(dn.0, e)), sub(sub(mul(dl.0, g_), mul(xv, two * m2)), mul(dm.0, two * ff))), -inn), mul(cau, curv * inn));
                            let kv = sub(mul(add(add(mul(dn.1, e), mul(xv, two * l2)), sub(sub(mul(dl.1, g_), mul(xu, two * m2)), mul(dm.1, two * ff))), -inn), mul(cav, curv * inn));
                            let kuu = mul(dl.2, -inn * g_);
                            let kuv = mul(dm.2, two * inn * ff);
                            let kvv = mul(dn.2, -inn * e);
                            let aa = two * curv * inn;
                            let bb = curv * curv * inn * inn;
                            let pa = ((al.s(2.0 * par.a2) + (al * al).s(3.0 * par.a3) + (al * al * al).s(4.0 * par.a4)).s(0.5 * par.ka) + be.s(par.mu * par.b1)).s(r.da);
                            let pb = (T::c(par.b0) + al.s(par.b1) + be.s(2.0 * par.b2)).s(par.mu * r.da);
                            let cda = pa.s(1.0 / r.da) - (pb * m * inn * inn).s(r.da);
                            let cm = (pb * inn).s(r.da);
                            let mu_ = mul(add(mul(xu, T::c(r.gi11)), mul(xv, T::c(0.5 * r.gi12))), cm);
                            let mv_ = mul(add(mul(xv, T::c(r.gi22)), mul(xu, T::c(0.5 * r.gi12))), cm);
                            let third = T::c(1.0 / 3.0);
                            let z = [zero; 3];
                            let coefs: [[V3<T>; 6]; 5] = [
                                [z, cau, cav, z, z, z],
                                [mul(nr, third), mul(cross(xv, x), third), mul(cross(x, xu), third), z, z, z],
                                [z, ku, kv, kuu, kuv, kvv],
                                [z, sub(mul(ku, aa), mul(cau, bb)), sub(mul(kv, aa), mul(cav, bb)), mul(kuu, aa), mul(kuv, aa), mul(kvv, aa)],
                                [z, add(mul(cau, cda), mu_), add(mul(cav, cda), mv_), z, z, z],
                            ];
                            for (qi, cq) in coefs.iter().enumerate() {
                                for (bt, cv) in cq.iter().enumerate() {
                                    if (qi == 0 || qi == 4) && (bt == 0 || bt > 2) || (qi == 1 && bt > 2) || (qi >= 2 && bt == 0) {
                                        continue;
                                    }
                                    let yb = &y[bt * ai..(bt + 1) * ai];
                                    for c in 0..3 {
                                        let f = cv[c].s(wk);
                                        for i in 0..np {
                                            let fi = f.part(i);
                                            let o = i * n15 + (qi * 3 + c) * ai;
                                            for (gj, &yj) in g[o..o + ai].iter_mut().zip(yb) {
                                                *gj += yj * fi;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        (sums, g)
    }

    /// exact Hessian-vector product H_L v of the Lagrangian at a (forward mode, one dual evaluation)
    pub fn lagrangian_hvp(&self, a: &[f64], v: &[f64], c0: f64, lam: &[f64]) -> Vec<f64> {
        let ad: Vec<Dual> = a.iter().zip(v).map(|(&x, &d)| Dual { v: x, d }).collect();
        self.lagrangian_gradient(&ad, c0, lam).iter().map(|x| x.d).collect()
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn grad_points_avx2<T: Num>(m: &Model, lo: usize, hi: usize, tab: &Tab, ap: &[Vec<f64>], c0: f64) -> ([T; 2], Vec<f64>) {
    m.grad_points::<T>(lo, hi, tab, ap, c0)
}
