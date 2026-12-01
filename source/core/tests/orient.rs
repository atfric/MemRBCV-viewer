// shapes with negative volume (inward normal) are mirrored in z on loading, so that V and C are positive
use memrbcv_core::Doc;

#[test]
fn negative_volume_is_mirrored_on_loading() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    assert!(d.orient_note.is_none());
    let n = d.n_shapes();
    let v0: Vec<_> = (0..n).map(|j| d.view(j).unwrap().energy.clone()).collect();
    // write a copy with members 2 and 4 mirrored in z (negative volume)
    for j in [1usize, 3] {
        let mut a = d.coef(j).unwrap();
        let k = a.len() / 3;
        a[2 * k..].iter_mut().for_each(|x| *x = -*x);
        d.set_coef(j, Some(a));
    }
    assert!(d.view(1).unwrap().energy.volume < 0.0 && d.view(1).unwrap().energy.curv < 0.0);
    let out = std::env::temp_dir().join("memrbcv-orient-test.qs2");
    d.save_object(&out).unwrap();
    // loading it again: mirrored back, V, C and E as before
    let d2 = Doc::from_path(&out).unwrap();
    let note = d2.orient_note.clone().expect("note about mirrored shapes");
    assert!(note.starts_with("2 of"), "{note}");
    for j in 0..n {
        let e = d2.view(j).unwrap().energy.clone();
        assert!(e.volume > 0.0 && e.curv > 0.0 && e.area > 0.0);
        assert!((e.volume - v0[j].volume).abs() < 1e-9 * v0[j].volume);
        assert!((e.curv - v0[j].curv).abs() < 1e-9 * v0[j].curv.abs());
        assert!((e.e - v0[j].e).abs() < 1e-9 * v0[j].e.abs(), "member {}: E {} vs {}", j + 1, e.e, v0[j].e);
    }
    assert!(d2.is_edited(1) && d2.is_edited(3) && !d2.is_edited(0));
    let _ = std::fs::remove_file(&out);
}
