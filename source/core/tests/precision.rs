// mixed precision (--precision mixed): float32 basis tables with float64 sums. Accuracy of single evaluations,
// the |Gp| floor of float32 tables at a converged shape, and S minimisation in mixed precision vs float64.
use memrbcv_core::geom::*;
use memrbcv_core::minimize::Session;
use memrbcv_core::Doc;

// the precision setting is global: the tests run one after the other
static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

fn sample(name: &str) -> Option<std::path::PathBuf> {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join(name);
    if p.exists() {
        Some(p)
    } else {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        None
    }
}

fn rel(x: &[f64], y: &[f64]) -> f64 {
    let n: f64 = y.iter().map(|v| v * v).sum::<f64>().sqrt();
    x.iter().zip(y).map(|(p, q)| (p - q) * (p - q)).sum::<f64>().sqrt() / n
}

#[test]
fn tables_and_mixed_accuracy() {
    let _l = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    for (l, ps) in [(12usize, false), (9, true)] {
        let b = Basis::new(l, ps);
        let ai = b.ai;
        let aref = aref_standard();
        let m = Model::new(b, Grid::fibonacci(grid_n(l) * grid_n(l) / 2 + 1), Params::default(), aref);
        let mut a = vec![0.0; 3 * ai];
        for c in 0..3 {
            for j in 0..3 {
                a[c * ai + j] = aref[j][c];
            }
            for j in 3..ai {
                a[c * ai + j] = 0.01 * (((j * 7 + c * 13) % 11) as f64 - 5.0) / (1.0 + j as f64).sqrt();
            }
        }
        // first call: basis evaluated on the fly; second: cached float64 table -> the same to round-off
        let e1 = m.evaluate(&a, 1.0, true);
        let e2 = m.evaluate(&a, 1.0, true);
        assert!((e1.energy.e - e2.energy.e).abs() <= 1e-14 * e1.energy.e.abs());
        assert!(rel(&e2.grad_e, &e1.grad_e) < 1e-14);
        set_precision_mixed(true, None);
        let e3 = with_f32(true, || m.evaluate(&a, 1.0, true));
        set_precision_mixed(false, None);
        let re = (e3.energy.e - e1.energy.e).abs() / e1.energy.e;
        let rg = rel(&e3.grad_e, &e1.grad_e);
        println!("L = {l}{}: mixed vs float64: E rel {re:.1e}, A rel {:.1e}, V rel {:.1e}, grad rel {rg:.1e}", if ps { " (pointsym)" } else { "" }, (e3.energy.area - e1.energy.area).abs() / e1.energy.area, (e3.energy.volume - e1.energy.volume).abs() / e1.energy.volume);
        assert!(re < 1e-8 && rg < 1e-6);
    }
}

#[test]
fn mixed_minimisation() {
    let _l = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let Some(p) = sample("L12-stomatoflip.qs2") else { return };
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a0 = d.coef(0).unwrap().to_vec();
    let c0 = d.c0(0);
    // a perturbed start (high-l noise), the same for both runs
    let a_start: Vec<f64> = a0.iter().enumerate().map(|(i, x)| x + 2e-3 * ((i * 37 % 17) as f64 - 8.0) / 8.0 * if i % mm.ai > 8 { 1.0 } else { 0.0 }).collect();
    let run = |mixed: bool| {
        set_precision_mixed(mixed, Some(1e-3));
        let mut s = Session::new(&mm, a_start.clone(), c0, None, false);
        let t0 = std::time::Instant::now();
        let (mut n32, mut n) = (0, 0);
        while n < 400 {
            let r = s.prsd_bb(&mm, &|_: &str| {});
            n += 1;
            if r.info.contains("mixed") {
                n32 += 1;
            }
            if r.gpn < 1e-5 {
                break;
            }
        }
        // then Newton (always float64) to the end
        for _ in 0..30 {
            if s.trace.last().unwrap().gpn < 1e-9 {
                break;
            }
            s.newton_exact(&mm, &|_: &str| {});
        }
        set_precision_mixed(false, None);
        let last = s.trace.last().unwrap().clone();
        (s.a.clone(), last.e_es * mm.model.par.es, last.gpn, n, n32, t0.elapsed().as_secs_f64())
    };
    let (a64, e64, g64, n64, _, t64) = run(false);
    let (a32, e32, g32, n32, k32, t32) = run(true);
    println!("float64: {n64} S blocks, E {e64:.12} aJ, |Gp| {g64:.2e}, {t64:.2} s");
    println!("mixed:   {n32} S blocks ({k32} in float32), E {e32:.12} aJ, |Gp| {g32:.2e}, {t32:.2} s");
    let da = rel(&a32, &a64);
    println!("final coefficients differ by {da:.1e} (rel.), E by {:.1e} aJ", (e32 - e64).abs());
    assert!(k32 > 0, "no float32 steps");
    assert!(g32 < 1e-8 && g64 < 1e-8);
    assert!((e32 - e64).abs() < 1e-9 * e64.abs());
    // |Gp| at the converged shape computed with float32 tables: the floor of mixed precision
    set_precision_mixed(true, None);
    let floor = with_f32(true, || mm.evaluate_norms(&a64, c0).1.gp);
    set_precision_mixed(false, None);
    let exact = mm.evaluate_norms(&a64, c0).1.gp;
    println!("|Gp| at the converged shape: float64 {exact:.2e}, with float32 tables {floor:.2e} (switch to float64 at 1e-3)");
    assert!(floor < 1e-5, "float32 floor {floor} too close to the switch value");
}
