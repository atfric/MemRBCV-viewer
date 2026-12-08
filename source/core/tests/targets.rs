// constraint targets of a member (parameter dialog, Alt+PageUp / PageDown): A, V and a C target; minimisation
// reaches them; saved in $target and read back
use memrbcv_core::Doc;

#[test]
fn targets_and_c_target() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let t0 = d.target(0).unwrap();
    let e0 = d.view(0).unwrap().energy.clone();
    assert!(!d.fix_c(0));
    // a session first: it must take the new targets over
    let mm = d.min_model().unwrap();
    d.session(0).unwrap();
    let tnew = [t0[0] + 0.5, t0[1] - 0.5];
    let cnew = e0.curv + 0.3;
    let d2 = d.with_targets(0, tnew, Some(cnew)).unwrap();
    assert!(d2.fix_c(0) && !d2.fix_c(1));
    let s = d2.session(0).unwrap();
    {
        let g = s.lock().unwrap();
        assert_eq!(g.target, tnew);
        assert_eq!(g.target_c, Some(cnew));
        assert_eq!(g.trace.last().unwrap().method, "Targets");
    }
    for _ in 0..12 {
        s.lock().unwrap().newton_exact(&mm, &|_: &str| {});
    }
    let a = s.lock().unwrap().a.clone();
    let en = mm.evaluate_norms(&a, d2.c0(0)).0;
    println!("targets A {:.4} V {:.4} C {:.4}: reached A {:.8} V {:.8} C {:.8}, E {:.6} -> {:.6}", tnew[0], tnew[1], cnew, en.area, en.volume, en.curv, e0.e, en.e);
    assert!((en.area - tnew[0]).abs() < 1e-7 && (en.volume - tnew[1]).abs() < 1e-7 && (en.curv - cnew).abs() < 1e-7);
    d2.set_coef(0, Some(a));
    // saved: $target holds the new Area / Volume (this file has no Curv row: the C target is not stored)
    let out = std::env::temp_dir().join("memrbcv-targets-test.qs2");
    d2.save_object(&out).unwrap();
    let d3 = Doc::from_path(&out).unwrap();
    assert_eq!(d3.target(0), Some(tnew));
    assert_eq!(d3.target(1), d.target(1));
    let _ = std::fs::remove_file(&out);
}

#[test]
fn c0_from_the_c_multiplier() {
    // a shape held at C* by the C constraint; C0' = C0 + lambda_C / K_b; without the C constraint at C0' the
    // minimum lies at C* again (to first order)
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let (_, ce0, gp0, lc0) = d.c0_estimate(0).unwrap();
    println!("minimum with A, V only: lambda_C {lc0:.3e}, estimate {ce0:.6} (C0 {}), |Gp| {gp0:.1e}", d.c0(0));
    assert!((ce0 - d.c0(0)).abs() < 1e-6);
    let c_star = d.view(0).unwrap().energy.curv + 0.2;
    let d2 = d.with_targets(0, d.target(0).unwrap(), Some(c_star)).unwrap();
    let s = d2.session(0).unwrap();
    for _ in 0..12 {
        s.lock().unwrap().newton_exact(&mm, &|_: &str| {});
    }
    let a = s.lock().unwrap().a.clone();
    d2.set_coef(0, Some(a));
    let (l0, ce, gp, lc) = d2.c0_estimate(0).unwrap();
    let kb = d2.set.as_ref().unwrap().par.k_b;
    println!("lambda_C(0) = {l0:.9e}, lambda_C(C0) + K_b C0 = {:.9e}", lc + kb * d2.c0(0));
    assert!((l0 - (lc + kb * d2.c0(0))).abs() <= 1e-8 * (1.0 + l0.abs()));
    assert!((ce - (d2.c0(0) + lc / kb)).abs() <= 1e-9 * (1.0 + ce.abs()));
    println!("held at C* = {c_star:.6}: lambda_C {lc:.6e}, C0 estimate {ce:.6} (C0 {}), |Gp| {gp:.1e}", d2.c0(0));
    assert!(gp < 1e-6);
    // C0 set to the estimate, C target removed: the same stationary point (the equations coincide)
    let d3 = d2.with_targets(0, d2.target(0).unwrap(), None).unwrap();
    d3.set_c0(0, ce).unwrap();
    let s3 = d3.session(0).unwrap();
    assert!(s3.lock().unwrap().target_c.is_none());
    for _ in 0..12 {
        s3.lock().unwrap().newton_exact(&mm, &|_: &str| {});
    }
    let a3 = s3.lock().unwrap().a.clone();
    let en = mm.evaluate_norms(&a3, ce).0;
    println!("C0 = {ce:.6} without C constraint: C {:.6} (C* {c_star:.6}), |Gp| {:.1e}", en.curv, s3.lock().unwrap().trace.last().unwrap().gpn);
    assert!((en.curv - c_star).abs() < 1e-6);
}
