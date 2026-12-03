// Langevin / MALA core on an anisotropic Gaussian, where the exact answer is known: MALA samples it without bias
// even at a large step; ULA has the O(dt) bias of the Euler scheme
use memrbcv_core::langevin::{step, Precond, Rng, State, Target};

struct Gauss {
    var: Vec<f64>,
}
impl Target for Gauss {
    type Info = ();
    fn eval(&self, x: &[f64]) -> (f64, Vec<f64>, ()) {
        // W / kT with kT = 1: sum x^2 / (2 var)
        let w = x.iter().zip(&self.var).map(|(a, v)| a * a / (2.0 * v)).sum();
        (w, x.iter().zip(&self.var).map(|(a, v)| a / v).collect(), ())
    }
}

fn run(mala: bool, dt: f64, s: &[f64], n: usize) -> (Vec<f64>, Vec<f64>, f64) {
    let t = Gauss { var: vec![1.0, 0.25, 0.01, 4.0] };
    let mut st = State::new(&t, vec![0.0; 4]);
    let pc = Precond::diagonal(s.to_vec());
    let mut rng = Rng::new(7);
    let (mut m1, mut m2, mut acc) = (vec![0.0; 4], vec![0.0; 4], 0usize);
    for k in 0..n + 1000 {
        let (a, _) = step(&t, &mut st, &pc, dt, 1.0, mala, &mut rng);
        if k >= 1000 {
            acc += a as usize;
            for i in 0..4 {
                m1[i] += st.x[i];
                m2[i] += st.x[i] * st.x[i];
            }
        }
    }
    let nn = n as f64;
    (m1.iter().map(|v| v / nn).collect(), m2.iter().zip(&m1).map(|(q, p)| q / nn - (p / nn).powi(2)).collect(), acc as f64 / nn)
}

#[test]
fn rng_moments() {
    let mut r = Rng::new(1);
    let n = 400_000;
    let (mut s1, mut s2, mut s4, mut u) = (0.0, 0.0, 0.0, 0.0);
    for _ in 0..n {
        let x = r.normal();
        s1 += x;
        s2 += x * x;
        s4 += x.powi(4);
        u += r.uniform();
    }
    let nn = n as f64;
    println!("normal: mean {:.4} var {:.4} kurtosis {:.3}; uniform mean {:.4}", s1 / nn, s2 / nn, s4 / nn, u / nn);
    assert!((s1 / nn).abs() < 0.01 && (s2 / nn - 1.0).abs() < 0.01 && (s4 / nn - 3.0).abs() < 0.05 && (u / nn - 0.5).abs() < 0.003);
}

#[test]
fn mala_is_exact_ula_is_biased() {
    let var = [1.0, 0.25, 0.01, 4.0];
    // preconditioning with S = var (ideal) and with S = 1 (poor)
    for (sname, s) in [("S = var", var.to_vec()), ("S = 1", vec![1.0; 4])] {
        for (mala, dt) in [(true, 0.8), (false, 0.2)] {
            let (m, v, acc) = run(mala, if sname == "S = 1" { dt * 0.01 } else { dt }, &s, 400_000);
            let rel: Vec<f64> = v.iter().zip(&var).map(|(a, b)| a / b).collect();
            println!("{sname}, {} dt {}: acceptance {acc:.3}, mean {:?}, var / exact {:?}", if mala { "MALA" } else { "ULA " }, if sname == "S = 1" { dt * 0.01 } else { dt }, m.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>(), rel.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>());
            if mala {
                for (i, r) in rel.iter().enumerate() {
                    // statistical error of the variance with autocorrelation: a few per cent at most
                    assert!((r - 1.0).abs() < if sname == "S = 1" && i == 3 { 0.25 } else { 0.06 }, "{sname} MALA var ratio {r}");
                }
            } else if sname == "S = var" {
                // ULA with S = var, dt = 0.2: the Euler scheme's variance is var / (1 - dt / 2) = 1.111 var
                for r in &rel {
                    assert!((r - 1.0 / 0.9).abs() < 0.04, "ULA bias {r}");
                }
            }
        }
    }
}

#[test]
fn preconditioner_with_reduced_directions() {
    // M = S^(1/2) (I - (1 - c) q q^T) S^(1/2): noise covariance M, inverse in the quadratic form, MALA exact
    let s = vec![1.0, 0.5, 2.0, 0.25];
    let q = vec![vec![0.5, 0.5, 0.5, 0.5]];
    let pc = Precond { s: s.clone(), q, c: vec![0.01] };
    let mut rng = Rng::new(3);
    let n = 200_000;
    let mut cov = [[0.0f64; 4]; 4];
    for _ in 0..n {
        let mut xi: Vec<f64> = (0..4).map(|_| rng.normal()).collect();
        pc.noise(&mut xi);
        for i in 0..4 {
            for j in 0..4 {
                cov[i][j] += xi[i] * xi[j] / n as f64;
            }
        }
    }
    for j in 0..4 {
        let mut e = vec![0.0; 4];
        e[j] = 1.0;
        let mcol = pc.apply(&e);
        for i in 0..4 {
            assert!((cov[i][j] - mcol[i]).abs() < 0.01, "cov {i} {j}: {} vs {}", cov[i][j], mcol[i]);
        }
        // r^T M^-1 r with r = M e_j gives e_j^T M e_j
        assert!((pc.inv_quad(&mcol) - mcol[j]).abs() < 1e-12 * mcol[j].abs().max(1.0));
    }
    // MALA on the Gaussian with this mobility: still exact
    let t = Gauss { var: vec![1.0, 0.25, 0.01, 4.0] };
    let mut st = State::new(&t, vec![0.0; 4]);
    let (mut m2, nn) = (vec![0.0; 4], 400_000);
    for _ in 0..nn {
        step(&t, &mut st, &pc, 0.005, 1.0, true, &mut rng);
        for i in 0..4 {
            m2[i] += st.x[i] * st.x[i] / nn as f64;
        }
    }
    println!("MALA with the reduced mobility: var / exact {:?}", m2.iter().zip(&t.var).map(|(a, b)| a / b).collect::<Vec<_>>());
    for (a, b) in m2.iter().zip(&t.var) {
        assert!((a / b - 1.0).abs() < 0.1);
    }
}


#[test]
fn run_save_reload() {
    // a short MALA run on a chain: saved with $Langevin and the snapshots appended to $LCh, readable as snapshots
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = memrbcv_core::Doc::from_path(&p).unwrap();
    let n = d.n_shapes();
    let set = memrbcv_core::langevin::Settings { snap_every: 20, burnin: Some(10), ..Default::default() };
    let r = d.run_langevin(40, set, 10, &|_| {}, &|| false).unwrap();
    assert_eq!(r.step, 40);
    assert_eq!(r.snapshots.len(), 2);
    assert!(r.members.iter().all(|m| m.samples.len() == 30));
    let out = std::env::temp_dir().join("memrbcv-langevin-test.qs2");
    d.save_object(&out).unwrap();
    let d2 = memrbcv_core::Doc::from_path(&out).unwrap();
    assert_eq!(d2.n_shapes(), n);
    assert_eq!(d2.n_la(), 2 * n);
    // the members moved; the last snapshot equals the saved members
    for j in 0..n {
        let a = d2.coef(j).unwrap();
        let b = d2.coef(n + n + j).unwrap();
        assert!(a.iter().zip(&b).all(|(x, y)| x == y));
    }
    println!("{} / {}: {}", d2.shape_label(n), d2.n_la(), d2.shape_label(2 * n + 1));
    // a second run appends to $LCh
    let set = memrbcv_core::langevin::Settings { snap_every: 10, burnin: Some(0), ..Default::default() };
    d2.run_langevin(10, set, 10, &|_| {}, &|| false).unwrap();
    d2.save_object(&out).unwrap();
    let d3 = memrbcv_core::Doc::from_path(&out).unwrap();
    assert_eq!(d3.n_la(), 3 * n);
    let _ = std::fs::remove_file(&out);
}
