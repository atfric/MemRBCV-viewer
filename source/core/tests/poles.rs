// re-parametrisation by a rotation of the parameter sphere (Ctrl+U mode): exact, keeps the surface, changes Ws;
// the opposite rotation restores the coefficients
use memrbcv_core::{param_rotation, Doc};

#[test]
fn reparametrisation_steps() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let a0 = d.coef(0).unwrap();
    let e0 = d.view(0).unwrap().energy.clone();
    // 8 steps of +5 degrees about the parameter y-axis (40 degrees), as the arrow keys do
    for _ in 0..8 {
        d.rotate_param(&[0], &param_rotation(1, 5.0), "test");
    }
    let e1 = d.view(0).unwrap().energy.clone();
    println!("40 deg about y: A {:.9} V {:.9} C {:.9} Wb {:.9} | Ws {:.6} -> {:.6}", e1.area, e1.volume, e1.curv, e1.wb, e0.ws, e1.ws);
    // the surface is the same: A, V, C, Wb to the quadrature accuracy of the stored Fibonacci grid
    for (x, y) in [(e1.area, e0.area), (e1.volume, e0.volume), (e1.curv, e0.curv), (e1.wb, e0.wb)] {
        assert!((x - y).abs() < 1e-4 * y.abs(), "{x} vs {y}");
    }
    assert!((e1.ws - e0.ws).abs() > 1e-2, "Ws must change with the parametrisation");
    // on the Gauss-Legendre grid (Ctrl+G) to round-off
    let g0 = {
        let dd = Doc::from_path(&p).unwrap();
        dd.toggle_grid().unwrap();
        dd.view(0).unwrap().energy.clone()
    };
    d.toggle_grid().unwrap();
    let g1 = d.view(0).unwrap().energy.clone();
    let rel = [(g1.area, g0.area), (g1.volume, g0.volume), (g1.curv, g0.curv), (g1.wb, g0.wb)].map(|(x, y)| (x - y).abs() / y.abs());
    println!("GLS grid: rel. differences A V C Wb {:?}", rel);
    assert!(rel.iter().all(|r| *r < 1e-7));
    d.toggle_grid().unwrap();
    // back: 8 steps of -5 degrees restore the coefficients
    for _ in 0..8 {
        d.rotate_param(&[0], &param_rotation(1, -5.0), "test");
    }
    let a2 = d.coef(0).unwrap();
    let err = a0.iter().zip(&a2).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    let ws2 = d.view(0).unwrap().energy.ws;
    println!("back: max |coef diff| {err:.2e}, Ws {ws2:.9} (file {:.9})", e0.ws);
    assert!(err < 1e-10);
}
