//! parameter fit at a fixed shape (Alt+F)
use memrbcv_core::Doc;

#[test]
fn recovers_the_parameters_of_a_minimum() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let s = d.set.as_ref().unwrap();
    let truth = (d.c0(0), s.par.k_ade, s.par.ka, s.par.mu);
    // the same shape with wrong parameters
    let coefs = Doc::ref_coefs(&s.aref);
    // K_ADE as it is (C0 and K_ADE are not separable at a fixed shape), C0, Ka, mu wrong
    let wrong = d.with_params([s.par.k_b, s.par.k_ade, 3.0, 4.0], coefs).unwrap();
    wrong.set_c0(0, 0.0).unwrap();
    let f = wrong.fit_parameters(0).unwrap();
    println!("{}", f.table());
    let b = &f.rows[f.best];
    println!("truth C0 {} K_ADE {} Ka {} mu {}", truth.0, truth.1, truth.2, truth.3);
    assert_eq!(b.free, vec!["C0", "Ka", "mu"]);
    assert!((b.c0 - truth.0).abs() < 1e-4, "C0 {}", b.c0);
    assert!((b.moduli[1] - truth.1).abs() < 1e-4 && (b.moduli[2] - truth.2).abs() < 1e-3 && (b.moduli[3] - truth.3).abs() < 1e-3, "{:?}", b.moduli);
    assert!(b.gp < 1e-6 * f.gp_now);
}

#[test]
fn only_the_effective_c0_is_determined() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let s = d.set.as_ref().unwrap();
    let coefs = Doc::ref_coefs(&s.aref);
    let f0 = d.fit_parameters(0).unwrap();
    // another K_ADE: the fitted C0 differs, C0_eff is the same, the residual vanishes as well
    let other = d.with_params([s.par.k_b, 0.5, s.par.ka, s.par.mu], coefs).unwrap();
    let f1 = other.fit_parameters(0).unwrap();
    let pick = |f: &memrbcv_core::ParamFit| f.rows.iter().find(|r| r.free == vec!["C0"]).cloned().unwrap();
    let (r0, r1) = (pick(&f0), pick(&f1));
    println!("K_ADE 0.2: C0 {} C0_eff {} |Gp| {:.1e}; K_ADE 0.5: C0 {} C0_eff {} |Gp| {:.1e}", r0.c0, r0.c0_eff, r0.gp, r1.c0, r1.c0_eff, r1.gp);
    assert!((r0.c0_eff - r1.c0_eff).abs() < 1e-6);
    assert!((r0.c0 - r1.c0).abs() > 0.1);
    assert!(r1.gp < 1e-8);
}
