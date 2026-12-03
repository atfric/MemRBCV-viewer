// parameter dialog (Alt+E): new moduli and a z-stretched reference; energies recomputed; saved $par and $ref read back
use memrbcv_core::Doc;

#[test]
fn moduli_and_reference_scale() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let s = d.set.as_ref().unwrap();
    let (par0, aref0) = (s.par.clone(), s.aref);
    let e0 = d.view(0).unwrap().energy.clone();
    // only K_b: W_H scales with K_b, Ws unchanged
    let c0 = Doc::ref_coefs(&aref0);
    let d1 = d.with_params([par0.k_b * 1.5, par0.k_ade, par0.ka, par0.mu], c0).unwrap();
    let e1 = d1.view(0).unwrap().energy.clone();
    println!("K_b x 1.5: W_H {:.6} -> {:.6}, W_ADE {:.6} -> {:.6}, Ws {:.6} -> {:.6}", e0.w_h, e1.w_h, e0.w_ade, e1.w_ade, e0.ws, e1.ws);
    assert!((e1.w_h / e0.w_h - 1.5).abs() < 1e-12 && (e1.ws - e0.ws).abs() < 1e-12 && (e1.w_ade - e0.w_ade).abs() < 1e-12);
    // reference stretched along z: Ws changes, the bending energy not
    // absolute coefficients: z to 1.1 times its value, x and y kept
    let d2 = d1.with_params([par0.k_b * 1.5, par0.k_ade, par0.ka * 2.0, par0.mu * 0.5], [c0[0], c0[1], 1.1 * c0[2]]).unwrap();
    let s2 = d2.set.as_ref().unwrap();
    println!("ARef coefficients (x, y, z) {:?} -> {:?}", c0, Doc::ref_coefs(&s2.aref));
    for r in 0..3 {
        assert!((s2.aref[r][2] - 1.1 * aref0[r][2]).abs() < 1e-12 && (s2.aref[r][0] - aref0[r][0]).abs() < 1e-12);
    }
    // x, y, z set absolutely to the standard values: ARef equals ARef_standard() for this axis-parallel reference
    let std = memrbcv_core::geom::aref_standard();
    let d4 = d2.with_params([par0.k_b, par0.k_ade, par0.ka, par0.mu], Doc::ref_coefs(&std)).unwrap();
    let s4 = d4.set.as_ref().unwrap();
    println!("to the standard: ARef {:?}", s4.aref);
    assert_eq!(Doc::ref_coefs(&s4.aref).map(|x| (x * 1e9).round()), Doc::ref_coefs(&std).map(|x| (x * 1e9).round()));
    let e2 = d2.view(0).unwrap().energy.clone();
    println!("ref z x 1.1, Ka x 2, mu x 0.5: Ws {:.6} -> {:.6}, E {:.6} -> {:.6}", e1.ws, e2.ws, e1.e, e2.e);
    assert!((e2.w_h - e1.w_h).abs() < 1e-12 && (e2.ws - e1.ws).abs() > 1e-3);
    // saved and read back: $par and $ref, and the same energies (the reference is recomputed from ARef on loading)
    let out = std::env::temp_dir().join("memrbcv-params-test.qs2");
    d2.save_object(&out).unwrap();
    let d3 = Doc::from_path(&out).unwrap();
    let s3 = d3.set.as_ref().unwrap();
    assert_eq!([s3.par.k_b, s3.par.k_ade, s3.par.ka, s3.par.mu], [par0.k_b * 1.5, par0.k_ade, par0.ka * 2.0, par0.mu * 0.5]);
    assert_eq!(s3.aref, s2.aref);
    let e3 = d3.view(0).unwrap().energy.clone();
    println!("reloaded: E {:.12} (in the session {:.12})", e3.e, e2.e);
    assert!((e3.e - e2.e).abs() < 1e-9 * e2.e.abs());
    let _ = std::fs::remove_file(&out);
}
