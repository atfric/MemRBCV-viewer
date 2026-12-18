//! saddle search along a mode (Alt+Shift+N, --mode-string)
use memrbcv_core::{string, Doc};

#[test]
fn saddle_and_minimum_along_the_unstable_mode() {
    // image 3 of a short L12 string lies next to the saddle: along its lowest (negative) mode the search converges
    // to the saddle (one negative eigenvalue, |Gp| small) and the descent ends in one of the two minima of the
    // string's ends
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("sf-string-2.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let j = 2;
    let modes = d.low_modes(j, 4, 60, &|_, _| {}, &|| false).unwrap();
    assert!(modes[0].mu < 0.0, "image 3 should be on the barrier: mu {}", modes[0].mu);
    let a0 = d.coef(j).unwrap().to_vec();
    let e = mm.energy_only(&a0, d.c0(j));
    let r = string::mode_search(&mm, &a0, d.c0(j), [e.area, e.volume], &modes[0].v, 1.0, &string::SearchOpts::default(), &|_| {}, &|| false, &|_| {});
    let e_ends = [mm.energy_only(&d.coef(0).unwrap(), d.c0(0)).e, mm.energy_only(&d.coef(5).unwrap(), d.c0(5)).e];
    println!("saddle {} mu {:.3e} |Gp| {:.1e} ({} it), E {:?}; minimum {} |Gp| {:.1e}; ends {:?}", r.saddle_found, r.mu, r.g_saddle, r.iterations, r.e, r.min_found, r.g_min, e_ends);
    assert!(r.saddle_found && r.mu < 0.0 && r.g_saddle < 1e-5);
    assert!(r.min_found && !r.fell_back);
    assert!(e_ends.iter().any(|&x| (x - r.e[2]).abs() < 1e-4), "the minimum {} is none of the ends {e_ends:?}", r.e[2]);
    assert!(r.e[1] > r.e[2]);
}
