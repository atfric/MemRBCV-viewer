// Alt+Up / Alt+Down: C0 of a member changes, monotonic chains stay monotonic, saving writes $C0
use memrbcv_core::Doc;

#[test]
fn set_c0_keeps_chain_monotonic() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let n = d.n_shapes();
    let c: Vec<f64> = (0..n).map(|j| d.c0(j)).collect();
    println!("C0 {:?}", c);
    let e0 = d.view(3).unwrap().energy.e;
    // inside the neighbours: allowed, energy changes
    d.set_c0(3, 1.35).unwrap();
    assert_eq!(d.c0(3), 1.35);
    let e1 = d.view(3).unwrap().energy.e;
    println!("member 4: C0 1.3 -> 1.35, E {e0:.6} -> {e1:.6}");
    assert!((e1 - e0).abs() > 1e-6);
    // beyond a neighbour: refused, unchanged
    let r = d.set_c0(3, 1.55);
    println!("{:?}", r);
    assert!(r.is_err() && d.c0(3) == 1.35);
    // equal to a neighbour: allowed (non-strict monotonic)
    d.set_c0(3, 1.4).unwrap();
    // ends: the first member may go lower, not above the second
    d.set_c0(0, 0.5).unwrap();
    assert!(d.set_c0(0, 1.2).is_err());
    // the last member may go higher
    d.set_c0(n - 1, 2.0).unwrap();
    // saved and loaded again: the new C0
    let out = std::env::temp_dir().join("memrbcv-c0-test.qs2");
    d.save_object(&out).unwrap();
    let d2 = Doc::from_path(&out).unwrap();
    let c2: Vec<f64> = (0..n).map(|j| d2.c0(j)).collect();
    println!("saved C0 {:?}", c2);
    assert_eq!(c2[0], 0.5);
    assert_eq!(c2[3], 1.4);
    assert_eq!(c2[n - 1], 2.0);
    let _ = std::fs::remove_file(&out);
}
