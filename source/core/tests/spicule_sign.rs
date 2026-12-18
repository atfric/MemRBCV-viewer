//! spicules of both signs of H and the umbilic test
use memrbcv_core::spicules::{anisotropy, count_k, neighbours, SpiculeSettings};
use memrbcv_core::Doc;

#[test]
fn anisotropy_of_sphere_cylinder_saddle() {
    // sphere radius 2: k1 = k2 = 1/2; cylinder: 1/R, 0; saddle: 1, -1/2
    assert!(anisotropy(1.0, 0.25).abs() < 1e-12);
    assert!((anisotropy(0.5, 0.0) - 1.0).abs() < 1e-12);
    assert!((anisotropy(0.5, -0.5) - 3.0).abs() < 1e-12);
    assert!(anisotropy(-1.0, 0.25).abs() < 1e-12);
}

#[test]
fn both_signs_and_umbilic() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("S90f-C017-38spikes-MALA.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let v = d.view(0).unwrap();
    let nb = neighbours(v.x.len(), d.faces());
    let base = SpiculeSettings { h_crit: 2.0, ring: 2, merge: 0.5, sign: 1.0, both: false, umbilic: 0.0 };
    let pos = count_k(&v.h, Some(&v.kg), &v.x, &nb, &base, "t", None, None);
    // umbilic test keeps all outward tips (caps: k1 ~ k2) and drops the saddle-like minima between them
    let both = count_k(&v.h, Some(&v.kg), &v.x, &nb, &SpiculeSettings { both: true, umbilic: 0.3, ..base }, "t", None, None);
    let raw = count_k(&v.h, Some(&v.kg), &v.x, &nb, &SpiculeSettings { both: true, ..base }, "t", None, None);
    println!("pos {} | both+umbilic {} (+{} -{}, {} dropped) | both raw {} (-{})", pos.n, both.n, both.n_pos, both.n_neg, both.n_aniso, raw.n, raw.n_neg);
    assert!(pos.n >= 30);
    assert_eq!(both.n_pos, pos.n);
    assert!(both.n_neg < raw.n_neg);
    assert!(both.tips_aniso.iter().all(|a| *a <= 0.3));
    // the mirrored field: the same tips counted as negative ones
    let hm: Vec<f32> = v.h.iter().map(|x| -x).collect();
    let mir = count_k(&hm, Some(&v.kg), &v.x, &nb, &SpiculeSettings { both: true, umbilic: 0.3, ..base }, "t", None, None);
    assert_eq!((mir.n_pos, mir.n_neg), (both.n_neg, both.n_pos));
}

#[test]
fn stomatocyte_with_eight_inward_spicules() {
    // 8 negative-curvature spicules pointing into the cavity; each is one connected region H <= -2 (a second
    // minimum on the same finger is not counted), the positive extrema (rims, necks) are not umbilic
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("memRBC_St26-L28-Fibonacci19182_conformal_conformal-viewer2-snapshot.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let sp = d.spicules(0).unwrap();
    println!("{}", memrbcv_core::spicule_line(&sp));
    assert_eq!((sp.n_pos, sp.n_neg), (0, 8));
    assert!(sp.tips_aniso.iter().all(|a| *a <= 0.1));
}
