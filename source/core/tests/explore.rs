//! exploration inventory (--explore): shape keys, matching, save / load
use memrbcv_core::explore::{shape_distance, shape_key, Inventory, Minimum};
use memrbcv_core::{string, Doc};

#[test]
fn ids_matching_and_round_trip() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a = d.coef(0).unwrap().to_vec();
    let b = d.coef(1).unwrap().to_vec();
    // a rotated and a mirrored copy of member 1
    let (c, s) = (0.6f64.cos(), 0.6f64.sin());
    let (c2, s2) = (1.1f64.cos(), 1.1f64.sin());
    let rz = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let rx = [[1.0, 0.0, 0.0], [0.0, c2, -s2], [0.0, s2, c2]];
    let ar = string::rotate(&string::rotate(&a, &rz, mm.ai), &rx, mm.ai);
    let mut am = ar.clone();
    for x in am.iter_mut().take(mm.ai) {
        *x = -*x;
    }
    let (k0, kr, km, kb) = (shape_key(&a, mm.ai), shape_key(&ar, mm.ai), shape_key(&am, mm.ai), shape_key(&b, mm.ai));
    println!("keys: {k0} rotated {kr} mirrored {km} other {kb}");
    assert_eq!(k0, kr);
    assert_eq!(k0, km);
    let na = mm.nw(&a);
    let (dr, _) = shape_distance(&mm, &a, &ar);
    let (dm, mir) = shape_distance(&mm, &a, &am);
    let (db, _) = shape_distance(&mm, &a, &b);
    println!("distances / |a|_W: rotated {:.1e}, mirrored {:.1e} ({mir}), other member {:.1e}", dr / na, dm / na, db / na);
    assert!(dr / na < 1e-6 && dm / na < 1e-6 && mir);
    let e = mm.energy_only(&a, d.c0(0)).e;
    let eb = mm.energy_only(&b, d.c0(1)).e;
    let dir = std::env::temp_dir().join("memrbcv-explore-test");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let m = Minimum { serial: 1, id: format!("M-test-{k0}"), a: a.clone(), e, area: 140.0, volume: 100.0, curv: 80.0, v_red: 0.64, nsp: 0, mu: [1e-3, 2e-3], gp: 1e-14, depth: 0, via_saddle: 0, is_min: true };
    let inv = Inventory { dir: dir.clone(), setting: "test".into(), minima: vec![m], saddles: Vec::new(), tasks: Vec::new() };
    assert_eq!(inv.find_minimum(&mm, &ar, e, 1e-3), Some(1));
    assert_eq!(inv.find_minimum(&mm, &am, e, 1e-3), Some(1));
    // member 2 (the flipped stomatocyte, energy 3e-4 aJ higher): a different minimum
    assert_eq!(inv.find_minimum(&mm, &b, eb, 1e-3), None);
    inv.save(string::kt_aj(), 20.0).unwrap();
    let back = Inventory::load(&dir, "test").unwrap();
    assert_eq!(back.minima.len(), 1);
    assert_eq!(back.minima[0].a, a);
    assert_eq!(back.minima[0].id, inv.minima[0].id);
    let _ = std::fs::remove_dir_all(&dir);
}
