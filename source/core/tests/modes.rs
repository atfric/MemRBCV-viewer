//! low-eigenvalue modes of the constrained Hessian (Alt+N)
use memrbcv_core::Doc;

#[test]
fn lowest_modes_of_a_minimum() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let t0 = std::time::Instant::now();
    let modes = d.low_modes(0, 8, 80, &|_, _| {}, &|| false).unwrap();
    println!("{} modes in {:.1} s", modes.len(), t0.elapsed().as_secs_f64());
    let mm = d.min_model().unwrap();
    let a = d.coef(0).unwrap();
    let ev = mm.evaluate_norms(&a, d.c0(0));
    let _ = ev;
    for (k, m) in modes.iter().enumerate() {
        // Rayleigh quotient with a fresh Hessian-vector product: v^T H_L v / |v|_W^2 (= mu, as v is W-normalised
        // and tangent)
        let s = d.session(0).unwrap();
        let lam = {
            let g = s.lock().unwrap();
            let _ = &g;
            mm.constraint_multipliers(&a, d.c0(0))
        };
        let hv = mm.model.lagrangian_hvp(&a, &m.v, d.c0(0), &lam);
        let rq: f64 = m.v.iter().zip(&hv).map(|(x, y)| x * y).sum();
        // tangent: dA . v and dV . v vanish
        let (ga, gv) = mm.constraint_gradients(&a, d.c0(0));
        let ta: f64 = ga.iter().zip(&m.v).map(|(x, y)| x * y).sum::<f64>() / ga.iter().map(|x| x * x).sum::<f64>().sqrt();
        let tv: f64 = gv.iter().zip(&m.v).map(|(x, y)| x * y).sum::<f64>() / gv.iter().map(|x| x * x).sum::<f64>().sqrt();
        println!("mode {}: mu {:.6e}  Rayleigh {:.6e}  resid {:.1e}  dA.v {:.1e}  dV.v {:.1e}", k + 1, m.mu, rq, m.resid, ta, tv);
        assert!((rq - m.mu).abs() <= 1e-3 * m.mu.abs().max(1e-6) + 1e-8, "Rayleigh {rq} vs mu {}", m.mu);
        assert!(ta.abs() < 1e-6 && tv.abs() < 1e-6);
    }
    assert!(modes.len() == 8);
    assert!(modes.windows(2).all(|w| w[0].mu <= w[1].mu));
    // a converged minimum: no negative mode beyond round-off
    assert!(modes[0].mu > -1e-6 * modes[7].mu.abs(), "negative mode {}", modes[0].mu);
}
