// C constraint toggle (Alt+C, --fix-c): auto / on / off, applied to existing sessions with a "Constraint" trace row
use memrbcv_core::{c_mode, set_c_mode, CMode, Doc};

#[test]
fn c_constraint_modes() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = Doc::from_path(&p).unwrap();
    let mm = d.min_model().unwrap();
    let j = 3;
    // chain.qs2: C0 1.0 .. 1.6 (not equal) -> automatic mode: no C constraint
    assert_eq!(c_mode(), CMode::Auto);
    assert!(!d.fix_c(j));
    // on: a new session keeps C
    set_c_mode(CMode::On);
    assert!(d.fix_c(j) && d.fix_c(0));
    let s = d.session(j).unwrap();
    let c_start = mm.evaluate_norms(&s.lock().unwrap().a, d.c0(j)).0.curv;
    for _ in 0..5 {
        s.lock().unwrap().prsd_bb(&mm, &|_: &str| {});
    }
    let (c_on, tc) = {
        let g = s.lock().unwrap();
        (mm.evaluate_norms(&g.a, d.c0(j)).0.curv, g.target_c)
    };
    println!("on:  C {c_start:.10} -> {c_on:.10} (target {tc:?})");
    assert!(tc.is_some() && (c_on - c_start).abs() < 1e-6 * c_start.abs());
    // off: the existing session drops the constraint, marked in the trace; C moves
    set_c_mode(CMode::Off);
    assert_eq!(d.apply_c_mode(), vec![j]);
    {
        let g = s.lock().unwrap();
        assert!(g.target_c.is_none());
        let r = g.trace.last().unwrap();
        assert_eq!(r.method, "Constraint");
        println!("trace row: {} {} |Gp| {:.3e}", r.method, r.info, r.gpn);
    }
    for _ in 0..5 {
        s.lock().unwrap().prsd_bb(&mm, &|_: &str| {});
    }
    let c_off = mm.evaluate_norms(&s.lock().unwrap().a, d.c0(j)).0.curv;
    println!("off: C {c_on:.10} -> {c_off:.10}");
    assert!((c_off - c_on).abs() > 1e-4);
    // back to on: C fixed at the new present value; nothing changes when the mode does not change the member
    set_c_mode(CMode::On);
    assert_eq!(d.apply_c_mode(), vec![j]);
    assert!(d.apply_c_mode().is_empty());
    let tc2 = s.lock().unwrap().target_c.unwrap();
    assert!((tc2 - c_off).abs() < 1e-12 * c_off.abs());
    set_c_mode(CMode::Auto);
    assert_eq!(d.apply_c_mode(), vec![j]);
}
