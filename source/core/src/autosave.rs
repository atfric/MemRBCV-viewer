//! Snapshot saving after every few hours of computation (default 3 h): the computing time of minimisation steps,
//! string iterations and Langevin runs is summed (time in which at least one computation runs); when it reaches the
//! interval, the next safe point of the running computation writes the whole object to `<file>-snapshot.qs2`
//! (overwritten each time) and the count starts again. `--snapshot-hours H` sets the interval (0: off).

use std::path::PathBuf;
use std::sync::Mutex;
use std::time::Instant;

struct State {
    /// interval in seconds of computation (0: off)
    interval: f64,
    /// computation seconds since the last snapshot, up to `since`
    acc: f64,
    /// number of running computations, and since when at least one runs
    busy: usize,
    since: Option<Instant>,
    /// the file of the object (the snapshot is written next to it)
    base: Option<PathBuf>,
    /// description of the last snapshot
    last: Option<String>,
    /// computation seconds of this process (not reset by snapshots), up to `tot_since`
    tot: f64,
    tot_since: Option<Instant>,
}

static S: Mutex<State> = Mutex::new(State { interval: 3.0 * 3600.0, acc: 0.0, busy: 0, since: None, base: None, last: None, tot: 0.0, tot_since: None });

fn st() -> std::sync::MutexGuard<'static, State> {
    S.lock().unwrap_or_else(|e| e.into_inner())
}

/// interval in hours of computation (0: no snapshots)
pub fn set_interval_hours(h: f64) {
    st().interval = (h.max(0.0)) * 3600.0;
}
pub fn interval_hours() -> f64 {
    st().interval / 3600.0
}

/// the file the snapshots belong to (`<stem>-snapshot.<ext>` next to it)
pub fn set_base(p: Option<PathBuf>) {
    st().base = p;
}
pub fn base() -> Option<PathBuf> {
    st().base.clone()
}

/// a running computation (counts time while it lives)
pub struct Work(());
impl Work {
    pub fn new() -> Work {
        let mut s = st();
        if s.busy == 0 {
            s.since = Some(Instant::now());
            s.tot_since = Some(Instant::now());
        }
        s.busy += 1;
        Work(())
    }
}
impl Drop for Work {
    fn drop(&mut self) {
        let mut s = st();
        s.busy = s.busy.saturating_sub(1);
        if s.busy == 0 {
            if let Some(t) = s.since.take() {
                s.acc += t.elapsed().as_secs_f64();
            }
            if let Some(t) = s.tot_since.take() {
                s.tot += t.elapsed().as_secs_f64();
            }
        }
    }
}

fn computed(s: &State) -> f64 {
    s.acc + s.since.map_or(0.0, |t| t.elapsed().as_secs_f64())
}

/// computation seconds of this process: time in which at least one minimisation, string or Langevin run was
/// working (idle time not counted); the base of the total computation time (TCT) of a document
pub fn process_seconds() -> f64 {
    let s = st();
    s.tot + s.tot_since.map_or(0.0, |t| t.elapsed().as_secs_f64())
}

/// a snapshot is due (interval reached and the file known)
pub fn due() -> bool {
    let s = st();
    s.interval > 0.0 && s.base.is_some() && computed(&s) >= s.interval
}

/// minutes of computation until the next snapshot (None: off or no file)
pub fn minutes_left() -> Option<f64> {
    let s = st();
    (s.interval > 0.0 && s.base.is_some()).then(|| ((s.interval - computed(&s)) / 60.0).max(0.0))
}

/// a snapshot was written: the count starts again
pub fn saved(desc: String) {
    let mut s = st();
    s.acc = 0.0;
    if s.busy > 0 {
        s.since = Some(Instant::now());
    }
    s.last = Some(desc);
}

/// description of the last snapshot of this session
pub fn last() -> Option<String> {
    st().last.clone()
}

/// countdown text for status lines: "next snapshot in 172 min" (empty when off)
pub fn countdown() -> String {
    match minutes_left() {
        Some(m) => format!("next snapshot in {:.0} min", m.ceil()),
        None => String::new(),
    }
}
