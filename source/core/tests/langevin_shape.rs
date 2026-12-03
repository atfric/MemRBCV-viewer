// MALA on a shape: equipartition at a minimum. Near the minimum of the penalty energy W every quadratic degree of
// freedom holds kT/2, so <W> - W_min = (d/2) kT with d = 3 Ai - 3 (the 3 rigid rotations leave W unchanged).
// W_min from the constrained minimum: W_min = E* - (lambda_A^2 + lambda_V^2) / (4 rho).
// Long (minutes): cargo test --release --test langevin_shape -- --ignored --nocapture
use memrbcv_core::langevin::{Run, Settings};
use memrbcv_core::Doc;

#[test]
#[ignore]
fn equipartition_at_a_minimum() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("L12-stomatoflip.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let a = d.coef(0).unwrap();
    let c0 = d.c0(0);
    let (en, gn) = mm.evaluate_norms(&a, c0);
    let rho = 50.0;
    let kt = memrbcv_core::string::kt_aj();
    let wmin = en.e - (gn.lambda[0].powi(2) + gn.lambda[1].powi(2)) / (4.0 * rho);
    let dof = 3 * mm.ai - 3;
    let steps: usize = std::env::var("STEPS").ok().and_then(|s| s.parse().ok()).unwrap_or(20000);
    println!("E* = {:.9} aJ, |Gp| = {:.1e}, lambda = {:?}, W_min = {:.9}; d = {dof}: expected <W> - W_min = {:.3} kT", en.e, gn.gp, gn.lambda, wmin, dof as f64 / 2.0);
    let ula_dt: f64 = std::env::var("ULA_DT").ok().and_then(|s| s.parse().ok()).unwrap_or(1e-4);
    let modes: Vec<bool> = match std::env::var("MODE").as_deref() { Ok("mala") => vec![true], Ok("ula") => vec![false], _ => vec![true, false] };
    for mala in modes {
        let set = Settings { mala, burnin: Some(steps / 4), dt: if mala { 0.0 } else { ula_dt }, snap_every: 0, ..Default::default() };
        let t0 = std::time::Instant::now();
        let mut run = Run::new(&mm, vec![a.clone()], vec![c0], vec![[en.area, en.volume]], steps, set, kt, rho, None);
        while run.step < run.steps {
            let k = run.next_block(1000);
            run.advance(&mm, k);
        }
        let s = &run.members[0].samples;
        let half = s.len() / 2;
        let mw = |v: &[[f64; 6]]| v.iter().map(|r| r[4]).sum::<f64>() / v.len() as f64;
        let (w1, w2) = (mw(&s[..half]), mw(&s[half..]));
        println!(
            "{}: dt {:.3e}, acceptance {:.3}: <W> - W_min = {:.2} kT (first half of the samples) / {:.2} kT (second half), expected {:.1}; {:.0} s",
            if mala { "MALA" } else { "ULA " },
            run.members[0].dt,
            run.acc_rate()[0],
            (w1 - wmin) / kt,
            (w2 - wmin) / kt,
            dof as f64 / 2.0,
            t0.elapsed().as_secs_f64()
        );
    }
}
