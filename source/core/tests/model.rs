use memrbcv_core::geom::*;
use std::f64::consts::PI;

#[test]
fn basis_orthonormal() {
    let l = 6;
    let b = Basis::new(l, false);
    let g = Grid::gls(grid_n(l));
    let mut w = b.work();
    let ai = b.ai;
    let mut m = vec![0.0; ai * ai];
    for k in 0..g.ndof() {
        b.eval(g.u[k], g.v[k], 0, &mut w);
        let f = g.w[k] * g.u[k].sin();
        for i in 0..ai { for j in 0..ai { m[i * ai + j] += f * w.y[i] * w.y[j]; } }
    }
    for i in 0..ai { for j in 0..ai {
        let e = if i == j { 1.0 } else { 0.0 };
        assert!((m[i * ai + j] - e).abs() < 1e-10, "({i},{j}) = {}", m[i * ai + j]);
    } }
}

/// coefficients of a sphere of radius r (projection onto the l = 1 basis)
fn sphere(l: usize, r: f64) -> Vec<f64> {
    let b = Basis::new(l, false);
    let g = Grid::gls(grid_n(l));
    let mut w = b.work();
    let ai = b.ai;
    let mut a = vec![0.0; 3 * ai];
    for k in 0..g.ndof() {
        b.eval(g.u[k], g.v[k], 0, &mut w);
        let (u, v) = (g.u[k], g.v[k]);
        let x = [r * u.sin() * v.sin(), r * u.sin() * v.cos(), r * u.cos()]; // MemRBC orientation (as ARef_standard)
        let f = g.w[k] * u.sin();
        for c in 0..3 { for j in 0..ai { a[c * ai + j] += f * w.y[j] * x[c]; } }
    }
    a
}

#[test]
fn sphere_energy() {
    let l = 4; let r = 3.0;
    let a = sphere(l, r);
    let m = Model::new(Basis::new(l, false), Grid::gls(grid_n(l)), Params::default(), aref_standard());
    let ev = m.evaluate(&a, 0.0, true);
    let e = &ev.energy;
    assert!((e.area - 4.0 * PI * r * r).abs() < 1e-8, "area {}", e.area);
    assert!((e.volume - 4.0 / 3.0 * PI * r.powi(3)).abs() < 1e-8, "vol {}", e.volume);
    assert!((e.curv - 8.0 * PI * r).abs() < 1e-8, "C {}", e.curv);
    assert!((e.w_h - 8.0 * PI * 0.2).abs() < 1e-8, "W_H {}", e.w_h);
    assert!((e.w_ade - 16.0 * PI * 0.2).abs() < 1e-8, "W_ADE {}", e.w_ade);
    assert!((e.v_red - 1.0).abs() < 1e-9);
    for h in &ev.h { assert!(((*h as f64).abs() - 2.0 / r).abs() < 1e-5, "H {h}"); }
}

#[test]
fn reference_has_no_sen_energy() {
    let l = 5;
    let mut a = vec![0.0; 3 * Basis::new(l, false).ai];
    let ai = a.len() / 3;
    let r = aref_standard();
    for i in 0..3 { for c in 0..3 { a[c * ai + i] = r[i][c]; } }
    let m = Model::new(Basis::new(l, false), Grid::gls(grid_n(l)), Params::default(), aref_standard());
    let ev = m.evaluate(&a, 0.0, false);
    assert!(ev.energy.ws.abs() < 1e-10, "Ws {}", ev.energy.ws);
}

fn lcg(s: &mut u64) -> f64 { *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((*s >> 11) as f64 / (1u64 << 53) as f64) - 0.5 }

#[test]
fn gradient_vs_finite_differences() {
    for &(l, ps) in &[(5usize, false), (5, true)] {
        let b = Basis::new(l, ps);
        let ai = b.ai;
        let m = Model::new(b.clone(), Grid::gls(grid_n(l)), Params::default(), aref_standard());
        let mut a = vec![0.0; 3 * ai];
        let r = aref_standard();
        for i in 0..3 { for c in 0..3 { a[c * ai + i] = r[i][c]; } }
        let mut s = 1u64;
        for j in 3..ai { for c in 0..3 { a[c * ai + j] = 0.6 * lcg(&mut s) / (b.l[j] * b.l[j]) as f64; } }
        let c0 = 1.3;
        let ev = m.evaluate(&a, c0, true);
        let idx = [(0usize, 0usize), (4, 1), (ai - 2, 2), (ai / 2, 0)];
        for &(i, c) in &idx {
            let d = 1e-5;
            let mut ap = a.clone(); ap[c * ai + i] += d;
            let mut am = a.clone(); am[c * ai + i] -= d;
            let ep = m.evaluate(&ap, c0, false).energy; let em = m.evaluate(&am, c0, false).energy;
            let checks = [(ev.grad_e[c * ai + i], (ep.e - em.e) / (2.0 * d), "E"), (ev.grad_a[c * ai + i], (ep.area - em.area) / (2.0 * d), "A"), (ev.grad_v[c * ai + i], (ep.volume - em.volume) / (2.0 * d), "V"), (ev.grad_c[c * ai + i], (ep.curv - em.curv) / (2.0 * d), "C")];
            for (an, fd, q) in checks { assert!((an - fd).abs() < 1e-5 * an.abs().max(1.0), "L={l} ps={ps} {q}[{i},{c}]: analytic {an} fd {fd}"); }
        }
        let g = ev.grad.unwrap();
        assert!(g.gp <= g.gn * 10.0 && g.gp_euclid <= g.gn + 1e-12);
    }
}

#[test]
fn derivative_signs() {
    let b = Basis::new(3, false);
    let mut w = b.work();
    let (u, v, d) = (0.7, 1.1, 1e-6);
    b.eval(u + d, v, 0, &mut w); let yp: Vec<f64> = w.y[..b.ai].to_vec();
    b.eval(u - d, v, 0, &mut w); let ym: Vec<f64> = w.y[..b.ai].to_vec();
    b.eval(u, v, 2, &mut w);
    for j in 0..b.ai { println!("col {j}: Ylm_u {:.6} fd {:.6}", w.y[b.ai + j], (yp[j] - ym[j]) / (2.0 * d)); }
}

#[test]
fn exact_hvp_vs_finite_differences() {
    use memrbcv_core::geom::*;
    let l = 6;
    let b = Basis::new(l, false);
    let ai = b.ai;
    let m = Model::new(b.clone(), Grid::gls(grid_n(l)), Params::default(), aref_standard());
    let mut a = vec![0.0; 3 * ai];
    let r = aref_standard();
    for i in 0..3 { for c in 0..3 { a[c * ai + i] = r[i][c]; } }
    let mut s = 7u64;
    let mut rnd = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((s >> 11) as f64 / (1u64 << 53) as f64) - 0.5 };
    for j in 3..ai { for c in 0..3 { a[c * ai + j] = 0.5 * rnd() / (b.l[j] * b.l[j]) as f64; } }
    let v: Vec<f64> = (0..3 * ai).map(|_| rnd()).collect();
    let lam = [0.13, -0.09, 0.02];
    let c0 = 1.1;
    // value part of the dual evaluation = analytic gradient of L
    let ev = m.evaluate(&a, c0, true);
    let g = m.lagrangian_gradient(&a, c0, &lam);
    for i in 0..3 * ai {
        let gl = ev.grad_e[i] - lam[0] * ev.grad_a[i] - lam[1] * ev.grad_v[i] - lam[2] * ev.grad_c[i];
        assert!((g[i] - gl).abs() < 1e-10 * gl.abs().max(1.0), "gradient {i}: {} vs {}", g[i], gl);
    }
    let hv = m.lagrangian_hvp(&a, &v, c0, &lam);
    let h = 1e-5;
    let ap: Vec<f64> = a.iter().zip(&v).map(|(x, y)| x + h * y).collect();
    let am: Vec<f64> = a.iter().zip(&v).map(|(x, y)| x - h * y).collect();
    let (gp, gm) = (m.lagrangian_gradient(&ap, c0, &lam), m.lagrangian_gradient(&am, c0, &lam));
    let scale = hv.iter().fold(0.0f64, |x, y| x.max(y.abs()));
    for i in 0..3 * ai {
        let fd = (gp[i] - gm[i]) / (2.0 * h);
        assert!((hv[i] - fd).abs() < 1e-6 * scale, "HVP {i}: exact {} fd {}", hv[i], fd);
    }
}
