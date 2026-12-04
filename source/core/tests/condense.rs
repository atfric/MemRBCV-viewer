// condensing a long trajectory for the GIF: frames of significant shape change, rigid rotations not counted
use memrbcv_core::langevin::{Settings, Snapshot};
use memrbcv_core::Doc;

fn sample() -> Option<std::path::PathBuf> {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if p.exists() {
        Some(p)
    } else {
        eprintln!("skipped: sample {} not found", p.display());
        None
    }
}

#[test]
fn rotations_do_not_count() {
    let Some(p) = sample() else { return };
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let n = d.n_shapes();
    let base: Vec<Vec<f64>> = (0..n).map(|j| d.coef(j).unwrap()).collect();
    // 30 snapshots: member 1 rigidly rotated by 0, 6, 12, ... degrees about an oblique axis
    let snaps: Vec<Snapshot> = (0..30)
        .map(|k| {
            let t = (6.0 * k as f64).to_radians();
            let (c, s) = (t.cos(), t.sin());
            let u = [1.0 / 3f64.sqrt(); 3];
            let mut r = [[0.0; 3]; 3];
            for i in 0..3 {
                for jj in 0..3 {
                    let cross = match (i, jj) {
                        (0, 1) => -u[2],
                        (0, 2) => u[1],
                        (1, 0) => u[2],
                        (1, 2) => -u[0],
                        (2, 0) => -u[1],
                        (2, 1) => u[0],
                        _ => 0.0,
                    };
                    r[i][jj] = (if i == jj { c } else { 0.0 }) + (1.0 - c) * u[i] * u[jj] + s * cross;
                }
            }
            let mut phi = base.clone();
            phi[0] = memrbcv_core::string::rotate(&base[0], &r, mm.ai);
            Snapshot { step: k + 1, phi, c0: (0..n).map(|j| d.c0(j)).collect(), w: vec![0.0; n], kt: 0.004 }
        })
        .collect();
    let d2 = d.with_snapshots(&snaps).unwrap();
    let tr: Vec<usize> = d2.trajectory(0).into_iter().map(|x| x.0).collect();
    assert_eq!(tr.len(), 30);
    let (kept, th) = d2.condense_trajectory(&tr, 10);
    println!("rotated copies: {} -> {} frames (threshold {th:.2e})", tr.len(), kept.len());
    assert_eq!(kept, vec![tr[0], tr[29]]);
}

#[test]
fn langevin_trajectory_condensed() {
    let Some(p) = sample() else { return };
    let d = Doc::from_path(&p).unwrap();
    let set = Settings { snap_every: 1, burnin: Some(20), seed: 5, ..Default::default() };
    let r = d.run_langevin(400, set, 50, &|_| {}, &|| false).unwrap();
    let d2 = d.with_snapshots(&r.snapshots).unwrap();
    let tr: Vec<usize> = d2.trajectory(2).into_iter().map(|x| x.0).collect();
    assert_eq!(tr.len(), 400);
    let t0 = std::time::Instant::now();
    let (kept, th) = d2.condense_trajectory(&tr, 50);
    println!("Langevin member 3: {} -> {} frames, threshold {th:.3e}, {:.2} s", tr.len(), kept.len(), t0.elapsed().as_secs_f64());
    assert!(kept.len() <= 50 && kept.len() >= 45);
    assert_eq!(kept[0], tr[0]);
    assert_eq!(*kept.last().unwrap(), tr[399]);
    assert!(kept.windows(2).all(|w| w[0] < w[1]));
    // more frames where the shape changes faster: the early relaxation gets denser frames than the end
    let pos: Vec<usize> = kept.iter().map(|k| tr.iter().position(|x| x == k).unwrap()).collect();
    let early = pos.iter().filter(|&&i| i < 100).count();
    let late = pos.iter().filter(|&&i| i >= 300).count();
    println!("kept in steps 1-100: {early}, in 301-400: {late}");
}
