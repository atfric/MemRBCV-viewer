//! inversion of a member in a sphere (Alt+I, --invert)
use memrbcv_core::Doc;

#[test]
fn st26_inside_out() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("memRBC_St26-L28-Fibonacci19182_conformal_conformal-viewer2-snapshot.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a0 = d.coef(0).unwrap();
    let c0 = d.c0(0);
    // Willmore part: W_H at C0 = 0 (K_b / 2 int H^2), invariant under inversion up to the projection
    let w0 = mm.energy_only(&a0, 0.0);
    let atarget = d.target(0).map_or(w0.area, |t| t[0]);
    let info = d.invert_member(0, None).unwrap();
    let (c, r, av, vred, vol) = (info.centre, info.r, info.before, info.v_red, info.volume);
    let a1 = d.coef(0).unwrap();
    let w1 = mm.energy_only(&a1, 0.0);
    println!("centre {c:?} r {r}: A {} -> {}, v -> {vred}, V {vol}; W_H(C0=0) {} -> {}", av[0], w1.area, w0.w_h, w1.w_h);
    assert!((w1.area - atarget).abs() < 1e-6 * atarget);
    assert!(vol > 0.0 && vred > 0.0 && vred < 1.0);
    assert_eq!(d.c0(0), -c0);
    assert!((w1.w_h / w0.w_h - 1.0).abs() < 0.25, "Willmore energy {} -> {}", w0.w_h, w1.w_h);
    // the session can undo it
    let s = d.session(0).unwrap();
    for r in &s.lock().unwrap().trace {
        println!("trace {} {} E/Es {} gpn {} {}", r.step, r.method, r.e_es, r.gpn, r.info);
        assert!(r.gpn.is_finite() && r.e_es.is_finite());
    }
    assert!(s.lock().unwrap().undo());
    assert_eq!(s.lock().unwrap().a, a0.to_vec());
}

#[test]
fn twice_inverted_is_the_identity() {
    // the second Alt+I applies the exact inverse map of the recorded first one: the original shape (up to the
    // projection onto degree L), also after saving and reloading
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a0 = d.coef(0).unwrap().to_vec();
    let c0 = d.c0(0);
    let i1 = d.invert_member(0, None).unwrap();
    assert!(!i1.back && d.inversion_of(0).is_some());
    let a1 = d.coef(0).unwrap().to_vec();
    // save and reload: the record travels with the file
    let tmp = std::env::temp_dir().join("memrbcv-invert-twice.qs2");
    d.save_object(&tmp).unwrap();
    let d2 = Doc::from_path(&tmp).unwrap();
    assert!(d2.inversion_of(0).is_some());
    assert_eq!(d2.coef(0).unwrap().to_vec(), a1);
    let i2 = d2.invert_member(0, None).unwrap();
    assert!(i2.back && d2.inversion_of(0).is_none());
    let a2 = d2.coef(0).unwrap().to_vec();
    assert_eq!(d2.c0(0), c0);
    let dn: f64 = a2.iter().zip(&a0).map(|(x, y)| (x - y) * (x - y)).sum::<f64>().sqrt();
    let n0: f64 = a0.iter().map(|x| x * x).sum::<f64>().sqrt();
    let (e0, e2) = (mm.energy_only(&a0, c0), mm.energy_only(&a2, c0));
    println!("|a2 - a0| / |a0| = {:.2e}; E {} -> {}, A {} -> {}, V {} -> {}", dn / n0, e0.e, e2.e, e0.area, e2.area, e0.volume, e2.volume);
    assert!(dn / n0 < 1e-12, "twice inverted differs by {}", dn / n0);
    assert!((e2.area / e0.area - 1.0).abs() < 1e-3 && (e2.volume / e0.volume - 1.0).abs() < 1e-3);
    let _ = std::fs::remove_file(&tmp);
}

#[test]
fn back_inversion_of_a_changed_shape_is_the_inverse_map() {
    // a changed shape: the exact inverse map; without the Moebius re-centring it returns the shape up to the
    // projection onto degree L
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        return;
    }
    std::env::set_var("MEMRBCV_NO_MOEBIUS", "1");
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a0 = d.coef(0).unwrap().to_vec();
    let c0 = d.c0(0);
    d.invert_member_ex(0, None, false).unwrap();
    let mut a1 = d.coef(0).unwrap().to_vec();
    a1[5] += 1e-12;
    d.set_coef(0, Some(a1));
    let i2 = d.invert_member(0, None).unwrap();
    std::env::remove_var("MEMRBCV_NO_MOEBIUS");
    assert!(i2.back);
    let a2 = d.coef(0).unwrap().to_vec();
    let (e0, e2) = (mm.energy_only(&a0, c0), mm.energy_only(&a2, c0));
    println!("inverse map: A {} -> {}, V {} -> {}", e0.area, e2.area, e0.volume, e2.volume);
    assert!((e2.area / e0.area - 1.0).abs() < 0.02 && (e2.volume / e0.volume - 1.0).abs() < 0.02);
}
