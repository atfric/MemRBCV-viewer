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
