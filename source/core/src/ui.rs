//! Platform-independent viewer UI: state, input handling, background computations, and drawing of the 3D view,
//! chain / trace plots and text overlays into an [Image] (text with embedded DejaVu fonts via fontdue).
//! The window layers (Win32: winview.rs, X11: linview.rs) only translate input events, show the image and provide
//! clipboard, file dialog and title.

use std::time::Instant;
use crate::render::Image;
use crate::{Doc, Field};
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

pub const QUANTITIES: [&str; 6] = ["E/Es", "Wb", "Ws", "C", "v", "Nsp"];
pub const DEFAULT_PHI: f64 = -60.0;
/// interval of the chain animation (Shift+Space)
pub const PLAY_MS: u64 = 120;

// ------------------------------------------------------------------------------------------------
// module busy counter (the Windows preview DLL may only be unloaded when nothing runs)

/// number of live views, COM objects and background threads that use this module's code
pub static BUSY: AtomicUsize = AtomicUsize::new(0);

pub struct BusyGuard;
impl BusyGuard {
    pub fn new() -> BusyGuard {
        BUSY.fetch_add(1, Ordering::SeqCst);
        BusyGuard
    }
}
impl Default for BusyGuard {
    fn default() -> Self {
        BusyGuard::new()
    }
}
impl Drop for BusyGuard {
    fn drop(&mut self) {
        BUSY.fetch_sub(1, Ordering::SeqCst);
    }
}
pub fn busy() -> usize {
    BUSY.load(Ordering::SeqCst)
}

// ------------------------------------------------------------------------------------------------
// events

/// notifications from background threads to the window (delivered on the UI thread via [View::notify])
/// the E-over-steps history of a $Langevin stored in the file (Shift+J shows it)
fn lang_hist_of(doc: &Option<Arc<Doc>>) -> Option<LangHist> {
    let r = doc.as_ref()?.set.as_ref().ok()?.langevin_rec.clone()?;
    let rows = r.e.first().map_or(0, |e| e.len());
    // at most about 4000 points per member for the plot
    let stride = (rows / 4000).max(1);
    let idx: Vec<usize> = (0..rows).step_by(stride).collect();
    Some(LangHist {
        step: idx.iter().map(|&i| (r.burnin + (i + 1) as f64 * r.sample_every).round() as usize).collect(),
        e: r.e.iter().map(|v| idx.iter().map(|&i| v[i]).collect()).collect(),
        acc: r.acc.clone(),
        dt: r.dt.clone(),
        steps: r.steps.round().max(1.0) as usize,
        burnin: r.burnin.round() as usize,
        mala: r.mala,
        done: true,
    })
}

/// history of a Langevin run for the plot: per block the step and every member's E
#[derive(Clone, Debug, Default)]
pub struct LangHist {
    pub step: Vec<usize>,
    pub e: Vec<Vec<f64>>,
    pub acc: Vec<f64>,
    pub dt: Vec<f64>,
    pub steps: usize,
    pub burnin: usize,
    pub mala: bool,
    pub done: bool,
}

#[derive(Clone, Copy, Debug)]
pub enum Notify {
    Grad(usize),
    Prefetch(usize),
    Status,
    /// one step of a repeated minimisation finished (coefficients updated)
    MinStep(usize),
    MinDone(usize),
}

impl Notify {
    pub fn encode(self) -> (usize, usize) {
        match self {
            Notify::Grad(j) => (1, j),
            Notify::Prefetch(j) => (2, j),
            Notify::Status => (3, 0),
            Notify::MinDone(j) => (4, j),
            Notify::MinStep(j) => (5, j),
        }
    }
    pub fn decode(k: usize, j: usize) -> Notify {
        match k {
            1 => Notify::Grad(j),
            2 => Notify::Prefetch(j),
            4 => Notify::MinDone(j),
            5 => Notify::MinStep(j),
            _ => Notify::Status,
        }
    }
}

pub type Notifier = Arc<dyn Fn(Notify) + Send + Sync>;

/// colour of the tip traces (Ctrl+T)
pub const TIPTRACE_COLOR: [f32; 3] = [1.0, 0.36, 0.72];

/// a string run started from the command line (--string, --string-continue, --string-hsteps) that a window can show
/// while it runs: Ctrl+O in the terminal or --show opens it
pub struct LiveRun {
    /// the current document (a refinement level replaces it)
    pub doc: Mutex<Arc<Doc>>,
    pub result: Arc<Mutex<Option<crate::string::StringResult>>>,
    pub status: Arc<Mutex<Option<String>>>,
    /// set by Esc in the window: the run stops after the current iteration
    pub cancel: Arc<AtomicBool>,
    /// the open window's notifier (None: no window)
    pub notifier: Mutex<Option<Notifier>>,
    pub done: AtomicBool,
}

impl LiveRun {
    pub fn new(doc: Arc<Doc>) -> Arc<LiveRun> {
        Arc::new(LiveRun { doc: Mutex::new(doc), result: Arc::new(Mutex::new(None)), status: Arc::new(Mutex::new(None)), cancel: Arc::new(AtomicBool::new(false)), notifier: Mutex::new(None), done: AtomicBool::new(false) })
    }
    fn notify(&self, n: Notify) {
        let f = self.notifier.lock().unwrap().clone();
        if let Some(f) = f {
            f(n);
        }
    }
    /// after every string iteration
    pub fn publish(&self, r: &crate::string::StringResult, status: String) {
        *self.result.lock().unwrap() = Some(r.clone());
        *self.status.lock().unwrap() = Some(status);
        self.notify(Notify::Status);
    }
    /// a new document (refinement level)
    pub fn set_doc(&self, d: Arc<Doc>, status: String) {
        *self.doc.lock().unwrap() = d;
        *self.status.lock().unwrap() = Some(status);
        self.notify(Notify::Status);
    }
    /// end of the run
    pub fn finish(&self, msg: String) {
        self.done.store(true, Ordering::Relaxed);
        *self.status.lock().unwrap() = Some(msg);
        self.notify(Notify::MinDone(usize::MAX));
    }
    pub fn stopped(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

static LIVE: Mutex<Option<Arc<LiveRun>>> = Mutex::new(None);

/// register (or clear) the command-line string run a window shows
pub fn set_live(l: Option<Arc<LiveRun>>) {
    *LIVE.lock().unwrap() = l;
}

pub fn live() -> Option<Arc<LiveRun>> {
    LIVE.lock().unwrap().clone()
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Key {
    Left,
    Right,
    Up,
    Down,
    PageUp,
    PageDown,
    Home,
    End,
    Space,
    Delete,
    Plus,
    Minus,
    Escape,
    Enter,
    Backspace,
    Tab,
    /// letter or digit (upper case), '.' for the decimal point (also the decimal comma)
    Char(char),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Mods {
    pub shift: bool,
    pub ctrl: bool,
    pub alt: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Button {
    Left,
    Middle,
    Right,
}

/// what the window layer has to do after an event
#[derive(Default, Debug)]
pub struct Resp {
    pub redraw: bool,
    pub close: bool,
    pub open_dialog: bool,
    pub copy: Option<String>,
    pub title: bool,
}

impl Resp {
    fn redraw() -> Resp {
        Resp { redraw: true, ..Default::default() }
    }
    fn none() -> Resp {
        Resp::default()
    }
}

// ------------------------------------------------------------------------------------------------
// state

/// one computed mode for the display (Alt+N)
pub struct ModeShow {
    pub mu: f64,
    pub resid: f64,
    /// displacement at the display-mesh vertices, scaled to a largest displacement of 1
    pub dx: Vec<[f32; 3]>,
    /// vertex colours: normal component of the displacement (red outward, blue inward)
    pub cols: Vec<[f32; 3]>,
    /// share of the normal component in the squared displacement (0: tangential / material, 1: pure shape change)
    pub normal_frac: f64,
    /// the mode in coefficient space (W-normalised)
    pub v: Vec<f64>,
}

/// live data of a mode string (Alt+Shift+N) for the plot panel
#[derive(Default)]
pub struct ModeLive {
    /// points of the two searches: [distance, E (aJ), mu, phase] (see string::SearchObs)
    pub minus: Vec<[f64; 4]>,
    pub plus: Vec<[f64; 4]>,
    /// the string stage: (arc length, E/Es, climbing images, iterations)
    pub string: Option<(Vec<f64>, Vec<f64>, Vec<usize>, usize)>,
}

/// Alt+N: low-eigenvalue modes of the current member
pub struct ModeState {
    pub member: usize,
    /// None while computing; Some(Err) on failure
    pub result: Arc<Mutex<Option<Result<Vec<ModeShow>, String>>>>,
    pub progress: Arc<Mutex<String>>,
    pub cancel: Arc<AtomicBool>,
    pub idx: usize,
    pub phase: f64,
    pub arrows: bool,
    /// Alt+Shift+N: the mode string being computed (mode number, result)
    pub job: Option<(usize, Arc<Mutex<Option<Result<(Doc, String), String>>>>)>,
    pub live: Arc<Mutex<ModeLive>>,
}

pub struct View {
    pub doc: Option<Arc<Doc>>,
    pub error: Option<String>,
    pub path: Option<PathBuf>,
    pub shape: usize,
    pub field: Field,
    pub theta: f64,
    pub phi: f64,
    zoom: f64,
    pan: (f64, f64),
    pub show_info: bool,
    /// keyboard help overlay (Alt+H) and its scroll offset in pixels
    show_help: bool,
    /// parameter dialog (Alt+E)
    param_edit: Option<ParamEdit>,
    help_scroll: i32,
    playing: bool,
    drag: Option<(i32, i32, bool)>,
    radius: f32,
    pub bg: Option<[f32; 3]>,
    pub top_level: bool,
    pending: Vec<usize>,
    init_theta: f64,
    init_phi: f64,
    /// current view rotation (trackball; starts at view_matrix(theta, phi))
    pub rot: [[f64; 3]; 3],
    pub show_profile: bool,
    pub quantity: usize,
    profile: Option<(i32, i32, i32, i32)>,
    profile_x: Vec<i32>,
    scrub: bool,
    prefetch: Option<Arc<AtomicBool>>,
    _busy: BusyGuard,
    /// cross-section plane: screen depth as a fraction of the shape radius (+1 in front, -1 behind), None = off
    pub section: Option<f64>,
    /// last selected main shape (chain member); shape >= n shows a $LA snapshot
    pub main: usize,
    pub show_tips: bool,
    /// Space: show the chain energy plot instead of the minimisation |Gp| plot
    prefer_profile: bool,
    /// width of the plot panel as a fraction of the window (Ctrl+Left / Ctrl+Right move the boundary)
    pub plot_frac: f32,
    /// Alt+Z: pole-to-pole axis of the parametrisation, 1.2 times the z-range of the shape long
    pub show_axis: bool,
    /// member being minimised and start of its current step (for the running time counter)
    min_job: Option<usize>,
    step_t0: Instant,
    /// string (Ctrl+K): last result shown in the plot panel, and the copy handed over by the running string
    string_cache: Option<crate::string::StringResult>,
    string_live: Arc<Mutex<Option<crate::string::StringResult>>>,
    /// Langevin / MALA: settings (Alt+J: MALA <-> ULA), live history of the run (Ctrl+J), plot on / off (Shift+J)
    lang_set: crate::langevin::Settings,
    lang_hist: Arc<Mutex<Option<LangHist>>>,
    show_langevin: bool,
    /// Ctrl+L / Ctrl+M over a recorded trajectory: the member (the frames are its snapshots)
    traj_member: Option<usize>,
    /// x axis of the plot panel (Shift+X): 0 C0 (member number when C0 is constant), 1 arc length s, 2 C
    pub xaxis: u8,
    /// Ctrl+N: energies in the plot panel without the C0 terms −K_b C0 C + 1/2 K_b C0² A of the Helfrich energy
    pub minus_c0sq: bool,
    /// Ctrl+B: baseline energy plot of a string (C0 terms removed, then a linear baseline over the arc length that
    /// brings the right end to the left end's value)
    pub baseline: bool,
    /// Ctrl+L / Ctrl+Shift+L: dry run of the GIF sweep (members to show, position, state to restore)
    dry: Option<(Vec<usize>, usize, (usize, usize, bool))>,
    /// message of the GIF writer thread
    gif_done: Arc<Mutex<Option<String>>>,
    /// Ctrl+P: 3D scatter plot of (H, alpha, beta) of all chain members, coloured by C0, instead of the shape
    pub scatter: bool,
    /// spiculated (red) / transition (yellow) / non-spiculated (green) areas of the current shape:
    /// 0 off, 1 Gaussian mixture on (H, alpha, beta) (Ctrl+S), 2 linked spicule tips (Ctrl+R)
    pub region_mode: u8,
    /// scatter data: (key, normalised points, C0 per point, axis ranges, C0 range, members included)
    scatter_cache: Option<(u64, Arc<Vec<[f32; 3]>>, Arc<Vec<f32>>, [(f32, f32); 3], (f32, f32), usize)>,
    /// member of every point of the scatter cache
    scatter_member: Arc<Vec<u32>>,
    /// a GIF sweep or its dry run is shown: the scatter plot shows only the current member (axes of all)
    sweeping: bool,
    /// Del pressed once: member waiting for the confirming second Del
    pending_delete: Option<usize>,
    /// spicule tracks drawn on the surface (Q on, q off); over the minimisation steps of the current shape, or
    /// over the chain frames (Alt+Q switches)
    pub show_tracks: bool,
    pub tracks_frames: bool,
    /// Ctrl+T: spicule tips traced across the members in pink, from the member of lowest C0 up to the current one
    pub show_tip_trace: bool,
    /// Ctrl+F: the SEN reference shape is shown instead of the current member
    pub show_ref: bool,
    /// Ctrl+U: rotation mode of the parameter sphere (arrows / PgUp / PgDn: 5 degree steps); net rotation
    pub uv_mode: bool,
    uv_net: [[f64; 3]; 3],
    /// Ctrl+D: the plot panel shows the gradient spectrum per degree l of the current member
    pub show_spectrum: bool,
    /// Alt+N: mode display of the current member
    modes: Option<ModeState>,
    /// Alt+F: the last parameter fit (Alt+Shift+F applies its best row)
    last_fit: Option<crate::ParamFit>,
    /// (key, sobolev, unweighted, |Gp|) of the spectrum shown
    spectrum_cache: Option<(u64, Vec<f64>, Vec<f64>, f64)>,
    /// (key, number of traces, members used, surface polylines)
    tiptrace_cache: Option<(u64, usize, usize, Arc<Vec<Vec<[f32; 3]>>>)>,
    tiptrace_want: usize,
    /// (key, number of tracks, snapshots, surface polylines)
    tracks_cache: Option<(u64, usize, usize, Arc<Vec<Vec<[f32; 3]>>>)>,
    /// spicule tip parameters per minimisation step of the current shape (copied with the trace)
    tips_cache: Vec<Option<Vec<[f64; 2]>>>,
    /// trace and tips copied by the minimisation thread after each step (the session is locked again at once
    /// for the next step, so the window would miss it)
    min_live: Arc<Mutex<Option<(usize, Vec<crate::minimize::TraceRow>, Vec<Option<Vec<[f64; 2]>>>)>>>,
    min_status: Arc<Mutex<Option<String>>>,
    min_busy: bool,
    /// repeat count typed as digits before s / S / n (e.g. "9S": 9 x PRSD_BB)
    repeat: Option<u32>,
    /// the current key came with a typed count
    rep_given: bool,
    /// that count
    rep_last: u32,
    /// stop a repeated minimisation after the current step (Esc)
    min_cancel: Arc<AtomicBool>,
    /// a string run of the command line shown in this window (Ctrl+O in the terminal, --show)
    live: Option<Arc<LiveRun>>,
    trace_cache: Option<(usize, Vec<crate::minimize::TraceRow>)>,
    message: Option<String>,
    px_per_unit: f64,
    notifier: Option<Notifier>,
    last_size: (usize, usize),
}

impl Drop for View {
    fn drop(&mut self) {
        if let Some(c) = &self.prefetch {
            c.store(true, Ordering::Relaxed);
        }
    }
}

fn quantity(e: &crate::geom::Energy, q: usize) -> f64 {
    match q {
        0 => e.e_es,
        1 => e.wb,
        2 => e.ws,
        3 => e.curv,
        _ => e.v_red,
    }
}

impl View {
    pub fn new(doc: Result<Arc<Doc>, String>, field: Field, shape: usize, theta: f64, phi: f64, path: Option<PathBuf>, top_level: bool) -> View {
        // snapshots after every few hours of computation go next to the file of the window
        if top_level && path.is_some() {
            crate::autosave::set_base(path.clone());
        }
        let (doc, error) = match doc {
            Ok(d) => (Some(d), None),
            Err(e) => (None, Some(e)),
        };
        let lang_hist0 = lang_hist_of(&doc);
        // a stored string without its images: say so at opening
        let string_note = doc.as_ref().and_then(|d| d.set.as_ref().ok()).and_then(|s| s.info.notes.iter().find(|n| n.starts_with("$StringTrans: a string of")).cloned());
        // at load only: the total computation time recorded in the file (shown until the next message)
        let tct_note = doc.as_ref().filter(|d| d.set.is_ok()).map(|d| format!("TCT {} (total computation time recorded in the file)", fmt_hms(d.tct())));
        let string_note = match (string_note, tct_note) {
            (Some(a), Some(b)) => Some(format!("{b}; {a}")),
            (a, b) => a.or(b),
        };
        let n = doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0);
        View {
            doc,
            error,
            path,
            shape: shape.min(n.saturating_sub(1)),
            field,
            theta,
            phi,
            zoom: 1.0,
            pan: (0.0, 0.0),
            show_info: true,
            show_help: false,
            param_edit: None,
            help_scroll: 0,
            playing: false,
            drag: None,
            radius: 0.0,
            bg: None,
            top_level,
            pending: Vec::new(),
            init_theta: theta,
            init_phi: phi,
            rot: crate::render::view_matrix(theta, phi),
            show_profile: true,
            quantity: 0,
            profile: None,
            profile_x: Vec::new(),
            scrub: false,
            prefetch: None,
            _busy: BusyGuard::new(),
            section: None,
            main: shape.min(n.saturating_sub(1)),
            show_tips: true,
            prefer_profile: false,
            plot_frac: 0.38,
            show_axis: false,
            min_job: None,
            step_t0: Instant::now(),
            scatter: false,
            xaxis: 0,
            minus_c0sq: false,
            baseline: false,
            dry: None,
            gif_done: Arc::new(Mutex::new(None)),
            string_cache: None,
            string_live: Arc::new(Mutex::new(None)),
            lang_set: Default::default(),
            lang_hist: Arc::new(Mutex::new(lang_hist0)),
            show_langevin: false,
            traj_member: None,
            region_mode: 0,
            scatter_cache: None,
            scatter_member: Arc::new(Vec::new()),
            sweeping: false,
            pending_delete: None,
            show_tracks: false,
            tracks_frames: false,
            show_tip_trace: false,
            show_ref: false,
            uv_mode: false,
            uv_net: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            show_spectrum: false,
            modes: None,
            last_fit: None,
            spectrum_cache: None,
            tiptrace_cache: None,
            tiptrace_want: 0,
            tracks_cache: None,
            tips_cache: Vec::new(),
            min_live: Arc::new(Mutex::new(None)),
            min_status: Arc::new(Mutex::new(None)),
            min_busy: false,
            repeat: None,
            rep_given: false,
            rep_last: 1,
            min_cancel: Arc::new(AtomicBool::new(false)),
            trace_cache: None,
            message: string_note,
            px_per_unit: 1.0,
            notifier: None,
            live: None,
            last_size: (800, 600),
        }
    }

    /// set the notifier (posts background notifications to the UI thread) and start the background work
    pub fn start(&mut self, notifier: Notifier) {
        self.notifier = Some(notifier.clone());
        // a string run of the command line: show it live
        if let Some(l) = live().filter(|l| !l.done.load(Ordering::Relaxed)) {
            let d = l.doc.lock().unwrap().clone();
            self.swap_doc(d);
            self.string_live = l.result.clone();
            self.min_status = l.status.clone();
            self.min_cancel = l.cancel.clone();
            self.min_busy = true;
            self.min_job = None;
            self.prefer_profile = true;
            self.show_profile = true;
            if let Some(r) = l.result.lock().unwrap().clone() {
                self.string_cache = Some(r);
            }
            self.message = Some("string run of the command line \u{2013} Esc stops after the current iteration; closing the window lets the run continue in the terminal".into());
            *l.notifier.lock().unwrap() = Some(notifier);
            self.live = Some(l);
        }
        self.refresh_trace();
        self.ensure_grad();
        self.start_prefetch();
    }

    pub fn n(&self) -> usize {
        self.doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0)
    }
    pub fn playing(&self) -> bool {
        self.playing || self.dry.is_some() || self.modes_ready()
    }

    fn modes_ready(&self) -> bool {
        self.modes.as_ref().map_or(false, |m| matches!(m.result.lock().unwrap().as_ref(), Some(Ok(v)) if !v.is_empty()))
    }

    /// number of modes computed for Alt+N
    pub const N_MODES: usize = 12;

    /// Alt+N: start / stop the mode display of the current member (Alt+Shift+N while on: arrows on / off)
    fn toggle_modes(&mut self, shift: bool) -> Resp {
        if shift && self.modes_ready() {
            return self.start_mode_string();
        }
        if let Some(ms) = self.modes.as_mut() {
            ms.cancel.store(true, Ordering::Relaxed);
            self.modes = None;
            self.message = Some("mode display off".into());
            return Resp::redraw();
        }
        let Some(d) = self.doc.clone() else { return Resp::none() };
        let j = self.shape;
        if j >= d.n_shapes() || self.min_busy {
            self.message = Some(if self.min_busy { "stop the minimisation first (Esc)".into() } else { "modes belong to the chain members".into() });
            return Resp::redraw();
        }
        let result: Arc<Mutex<Option<Result<Vec<ModeShow>, String>>>> = Arc::new(Mutex::new(None));
        let progress = Arc::new(Mutex::new("modes: starting".to_string()));
        let cancel = Arc::new(AtomicBool::new(false));
        let (r2, p2, c2) = (result.clone(), progress.clone(), cancel.clone());
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        let label = d.shape_label(j);
        let (wlab, cfix) = (d.weights_label(), d.fix_c(j));
        let label2 = label.clone();
        std::thread::spawn(move || {
            let label = label2;
            let _guard = guard;
            let _work = crate::autosave::Work::new();
            let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let nf2 = nf.clone();
                let modes = d.low_modes(j, Self::N_MODES, 90, &|k, m| {
                    *p2.lock().unwrap() = format!("modes: Lanczos {k} / {m} (Hessian-vector products)");
                    if k % 5 == 0 {
                        if let Some(f) = &nf2 {
                            f(Notify::Status);
                        }
                    }
                }, &|| c2.load(Ordering::Relaxed))?;
                let v0 = d.view(j).ok_or("no geometry")?;
                let mut out = Vec::new();
                for m in modes {
                    let dx = d.mode_field(&m.v).ok_or("no display model")?;
                    let mx = dx.iter().map(|p| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()).fold(0.0f32, f32::max).max(1e-30);
                    let dx: Vec<[f32; 3]> = dx.iter().map(|p| [p[0] / mx, p[1] / mx, p[2] / mx]).collect();
                    let dnmax = dx.iter().zip(&v0.normals).map(|(p, nn)| (p[0] * nn[0] + p[1] * nn[1] + p[2] * nn[2]).abs()).fold(0.0f32, f32::max).max(1e-30);
                    let cols = dx.iter().zip(&v0.normals).map(|(p, nn)| {
                        let t = ((p[0] * nn[0] + p[1] * nn[1] + p[2] * nn[2]) / dnmax).clamp(-1.0, 1.0);
                        // diverging: blue (inward) - white - red (outward)
                        if t >= 0.0 { [0.92 + 0.06 * t, 0.92 - 0.70 * t, 0.92 - 0.75 * t] } else { [0.92 + 0.72 * t, 0.92 + 0.55 * t, 0.92 + 0.02 * t] }
                    }).collect();
                    let (mut sn, mut st) = (0.0f64, 0.0f64);
                    for (p, nn) in dx.iter().zip(&v0.normals) {
                        let dn = (p[0] * nn[0] + p[1] * nn[1] + p[2] * nn[2]) as f64;
                        sn += dn * dn;
                        st += (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) as f64;
                    }
                    out.push(ModeShow { mu: m.mu, resid: m.resid, dx, cols, normal_frac: sn / st.max(1e-300), v: m.v.clone() });
                }
                Ok::<Vec<ModeShow>, String>(out)
            }));
            let r = match res {
                Ok(r) => r,
                Err(_) => Err("mode computation failed".to_string()),
            };
            match &r {
                Ok(v) => {
                    println!("{label}: the {} lowest modes of the constrained Hessian (H_L v = mu W v, weights {}; A, V{} fixed, rotations removed)", v.len(), wlab, if cfix { ", C" } else { "" });
                    println!("  mode          mu   normal %   residual");
                    for (k, m) in v.iter().enumerate() {
                        println!("  {:>4}  {:>12.5e}   {:>7.1}    {:.1e}", k + 1, m.mu, 100.0 * m.normal_frac, m.resid);
                    }
                }
                Err(e) => println!("{label}: modes not computed: {e}"),
            }
            *r2.lock().unwrap() = Some(r);
            if let Some(f) = &nf {
                f(Notify::Status);
            }
        });
        self.modes = Some(ModeState { member: j, result, progress, cancel, idx: 0, phase: 0.0, arrows: true, job: None, live: Arc::new(Mutex::new(ModeLive::default())) });
        self.message = Some(format!("{label}: computing the {} lowest modes of the constrained Hessian \u{2026} (Alt+N: stop)", Self::N_MODES));
        Resp::redraw()
    }

    /// Alt+F: fit C0, Ka, mu (K_ADE, or C0_eff) so that the present shape of the member is closest to an
    /// equilibrium (Doc::fit_parameters; table on the terminal). Alt+Shift+F: apply the best row of the last fit
    /// (moduli for the whole chain, C0 for the member); then N relaxes and Alt+N checks the stability.
    fn fit_params(&mut self, apply: bool) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("stop the minimisation first (Esc)".into());
            return Resp::redraw();
        }
        let j = self.shape;
        if apply {
            let Some(f) = self.last_fit.clone().filter(|f| f.member == j) else {
                self.message = Some("Alt+F first (a fit of this member)".into());
                return Resp::redraw();
            };
            let r = &f.rows[f.best];
            let s = d.set.as_ref().ok();
            let coefs = s.map(|s| Doc::ref_coefs(&s.aref)).unwrap_or([0.0; 3]);
            let nd = match d.with_params(r.moduli, coefs) {
                Ok(nd) => Arc::new(nd),
                Err(e) if e == "nothing changed" => d.clone(),
                Err(e) => {
                    self.message = Some(format!("not applied: {e}"));
                    return Resp::redraw();
                }
            };
            let note = nd.set_c0(j, r.c0).map(|n| n).unwrap_or_else(|e| format!(" (C0 not set: {e})"));
            if !Arc::ptr_eq(&nd, &d) {
                let (sh, mn) = (self.shape, self.main);
                self.swap_doc(nd);
                self.shape = sh;
                self.main = mn;
            }
            self.message = Some(format!(
                "{EXPERIMENTAL} applied the fit ({} free): C0 {}, K_ADE {}, Ka {}, mu {} (C0_eff {}){note} \u{2013} N relaxes, Alt+N shows the stability",
                r.free.join(","),
                crate::rser::fmt_g((r.c0 * 1e6).round() / 1e6),
                crate::rser::fmt_g((r.moduli[1] * 1e6).round() / 1e6),
                crate::rser::fmt_g((r.moduli[2] * 1e6).round() / 1e6),
                crate::rser::fmt_g((r.moduli[3] * 1e6).round() / 1e6),
                crate::rser::fmt_g((r.c0_eff * 1e6).round() / 1e6)
            ));
            println!("{}", self.message.as_deref().unwrap_or(""));
            self.refresh_trace();
            self.ensure_grad();
            return Resp { redraw: true, title: true, ..Default::default() };
        }
        match d.fit_parameters(j) {
            Ok(f) => {
                println!("{}: {}", d.shape_label(j), f.table());
                let r = &f.rows[f.best];
                self.message = Some(format!(
                    "{EXPERIMENTAL} fit ({} free): C0 {}, Ka {}, mu {} at K_ADE {} (C0_eff {}): |Gp| {:.2e} (now {:.2e}) \u{2013} table on the terminal; Alt+Shift+F applies",
                    r.free.join(","),
                    crate::rser::fmt_g((r.c0 * 1e5).round() / 1e5),
                    crate::rser::fmt_g((r.moduli[2] * 1e5).round() / 1e5),
                    crate::rser::fmt_g((r.moduli[3] * 1e5).round() / 1e5),
                    crate::rser::fmt_g(r.moduli[1]),
                    crate::rser::fmt_g((r.c0_eff * 1e5).round() / 1e5),
                    r.gp,
                    f.gp_now
                ));
                self.last_fit = Some(f);
            }
            Err(e) => self.message = Some(format!("{EXPERIMENTAL} no fit: {e}")),
        }
        Resp::redraw()
    }

    /// number of images of a mode string besides the start member (Alt+Shift+N, typed count: other number)
    pub const MODE_STRING_IMAGES: usize = 62;

    /// Alt+Shift+N in the mode display: saddles and minima along the selected mode in both directions and the string
    /// through them (Doc::mode_string), in the background; saved as <file>-mode-N-string.qs2 and opened
    fn start_mode_string(&mut self) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        let Some(ms) = self.modes.as_mut() else { return Resp::none() };
        if ms.job.is_some() {
            return Resp::none();
        }
        let v = match ms.result.lock().unwrap().as_ref() {
            Some(Ok(list)) => list.get(ms.idx).map(|m| m.v.clone()),
            _ => None,
        };
        let Some(v) = v else { return Resp::none() };
        let (j, k) = (ms.member, ms.idx + 1);
        let nimg = if self.rep_given { (self.rep_last as usize).max(8) } else { Self::MODE_STRING_IMAGES };
        let res: Arc<Mutex<Option<Result<(Doc, String), String>>>> = Arc::new(Mutex::new(None));
        let (r2, p2, c2) = (res.clone(), ms.progress.clone(), ms.cancel.clone());
        *ms.live.lock().unwrap() = ModeLive::default();
        let (l1, l2) = (ms.live.clone(), ms.live.clone());
        ms.job = Some((k, res));
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let _work = crate::autosave::Work::new();
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let nf2 = nf.clone();
                let tick = std::sync::atomic::AtomicUsize::new(0);
                d.mode_string(j, &v, k, nimg, 50, &crate::string::SearchOpts::default(), &|m| {
                    *p2.lock().unwrap() = m.to_string();
                    if tick.fetch_add(1, Ordering::Relaxed) % 10 == 0 {
                        if let Some(f) = &nf2 {
                            f(Notify::Status);
                        }
                    }
                }, &|| c2.load(Ordering::Relaxed), &|side, p| {
                    let mut g = l1.lock().unwrap();
                    if side < 0 { g.minus.push(p) } else { g.plus.push(p) }
                }, &|r| {
                    l2.lock().unwrap().string = Some((r.s.clone(), r.e_es.clone(), r.climbs.clone(), r.iterations));
                })
            }))
            .unwrap_or_else(|_| Err("the mode string failed".into()));
            *r2.lock().unwrap() = Some(r);
            if let Some(f) = &nf {
                f(Notify::Status);
            }
        });
        println!("{EXPERIMENTAL} mode {k}: searching the saddles and minima in both directions, then the string with {nimg} images \u{2026} (Alt+N: stop)");
        self.message = None;
        Resp::redraw()
    }

    /// a finished mode string: saved next to the file and opened
    fn finish_mode_string(&mut self) -> Option<Resp> {
        let (k, res) = self.modes.as_ref()?.job.clone()?;
        let r = res.lock().unwrap().take()?;
        self.modes = None;
        match r {
            Ok((nd, rep)) => {
                println!("{rep}");
                let base = self.path.clone().unwrap_or_else(|| PathBuf::from(&nd.name));
                let out = crate::mode_string_path(&base, k, nd.object_ext());
                let saved = match nd.save_object(&out) {
                    Ok(_) => format!("saved {}", out.display()),
                    Err(e) => format!("not saved: {e}"),
                };
                println!("{saved}");
                self.swap_doc(Arc::new(nd));
                self.shape = 0;
                self.main = 0;
                self.show_profile = true;
                self.message = Some(format!("{EXPERIMENTAL} mode string: {} \u{2013} {saved}", rep.replace('\n', " ")));
                self.refresh_trace();
            }
            Err(e) => {
                println!("mode string: {e}");
                self.message = Some(format!("{EXPERIMENTAL} mode string: {e}"));
            }
        }
        Some(Resp { redraw: true, title: true, ..Default::default() })
    }

    /// the present frame of the mode display: (displacement, colours, sin(phase), arrows)
    fn mode_frame(&self) -> Option<(Vec<[f32; 3]>, Vec<[f32; 3]>, f32, bool)> {
        let ms = self.modes.as_ref()?;
        // during a mode string the plot panel shows the energy profile instead
        if ms.member != self.shape || self.sweeping || ms.job.is_some() {
            return None;
        }
        let r = ms.result.lock().unwrap();
        let v = r.as_ref()?.as_ref().ok()?;
        let m = v.get(ms.idx)?;
        Some((m.dx.clone(), m.cols.clone(), ms.phase.sin() as f32, ms.arrows))
    }

    /// the info line of the mode display
    fn mode_line(&self) -> Option<String> {
        let ms = self.modes.as_ref()?;
        let r = ms.result.lock().unwrap();
        Some(match r.as_ref() {
            None => ms.progress.lock().unwrap().clone(),
            Some(Err(e)) => format!("modes: {e}"),
            Some(Ok(v)) if v.is_empty() => "modes: none (no free directions)".into(),
            Some(Ok(_)) if ms.job.is_some() => {
                // short (the energy profile is in the plot panel): the phase of the two sides or of the string
                let p = ms.progress.lock().unwrap().clone();
                let short = |t: &str| -> String {
                    let t = t.trim();
                    // without the leading "mode N:" / "mode N string:"
                    let t = if t.starts_with("mode ") { t.split_once(": ").map_or(t, |x| x.1) } else { t };
                    let head: String = t.split(", |Gp|").next().unwrap_or(t).split(" (").next().unwrap_or(t).chars().take(48).collect();
                    head.replace("saddle search ", "")
                };
                let parts: Vec<String> = p.split(" |   ").map(short).collect();
                format!("{EXPERIMENTAL} mode string: {} (Alt+N: stop)", parts.join("  |  "))
            }
            Some(Ok(v)) => {
                let m = &v[ms.idx.min(v.len() - 1)];
                format!("mode {} / {}: \u{3bc} = {:.4e}, normal part {:.0} %{} (H_L v = \u{3bc} W v; A, V{} fixed, rotations removed) \u{b7} \u{2191}\u{2193} mode \u{b7} Alt+Shift+N string along it \u{b7} Alt+A arrows \u{b7} Alt+N off", ms.idx + 1, v.len(), m.mu, 100.0 * m.normal_frac, if m.resid > 1e-2 { format!(", rough (residual {:.0e})", m.resid) } else { String::new() }, if self.doc.as_ref().map_or(false, |d| d.fix_c(ms.member)) { ", C" } else { "" })
            }
        })
    }
    fn reset_view(&mut self) {
        self.theta = self.init_theta;
        self.phi = self.init_phi;
        self.rot = crate::render::view_matrix(self.theta, self.phi);
        self.zoom = 1.0;
        self.pan = (0.0, 0.0);
    }

    /// window title
    pub fn title(&self) -> String {
        let name = self.doc.as_ref().map(|d| d.name.clone()).or_else(|| self.path.as_ref().map(|p| p.display().to_string())).unwrap_or_default();
        let lab = self.doc.as_ref().map(|d| d.shape_label(self.shape)).unwrap_or_default();
        if self.n() > 1 || self.shape >= self.n() {
            format!("MemRBCV \u{2013} {name} \u{2013} {lab}")
        } else if name.is_empty() {
            "MemRBCV viewer".to_string()
        } else {
            format!("MemRBCV \u{2013} {name}")
        }
    }

    /// open another file in this view
    pub fn open_path(&mut self, p: PathBuf) -> Resp {
        let doc = Doc::from_path(&p).map(Arc::new);
        if let Ok(d) = &doc {
            println!("\n{}", d.info_text());
        }
        let mut v = View::new(doc, self.field, 0, self.init_theta, self.init_phi, Some(p), self.top_level);
        v.bg = self.bg;
        v.show_profile = self.show_profile;
        v.plot_frac = self.plot_frac;
        v.quantity = self.quantity;
        let nf = self.notifier.clone();
        *self = v; // dropping the old state cancels its prefetch
        if let Some(f) = nf {
            self.start(f);
        }
        Resp { redraw: true, title: true, ..Default::default() }
    }

    // ---- background work ----------------------------------------------------------------------------

    /// compute all members of a chain in the background (energy plot)
    fn start_prefetch(&mut self) {
        let Some(doc) = self.doc.clone() else { return };
        if doc.n_shapes() < 2 || self.prefetch.is_some() {
            return;
        }
        let cancel = Arc::new(AtomicBool::new(false));
        self.prefetch = Some(cancel.clone());
        let start = self.shape;
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let n = doc.n_shapes();
            for k in 0..n {
                if cancel.load(Ordering::Relaxed) {
                    return;
                }
                let j = (start + k) % n;
                if doc.cached_view(j).is_none() {
                    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        doc.view(j);
                        doc.spicules(j);
                    }));
                    if let Some(f) = &nf {
                        f(Notify::Prefetch(j));
                    }
                }
            }
        });
    }

    fn ensure_grad(&mut self) {
        let Some(doc) = self.doc.clone() else { return };
        let j = self.shape;
        // not for the frames of a GIF / dry run over a trajectory (one background job per frame, each holding the
        // gradient and spicule data of a snapshot)
        if self.sweeping && self.traj_member.is_some() && j >= doc.n_shapes() {
            return;
        }
        if doc.n_shapes() == 0 || (doc.cached_grad(j).is_some() && doc.cached_spicules(j).is_some()) || self.pending.contains(&j) {
            return;
        }
        self.pending.push(j);
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.spicules(j)));
            if let Some(f) = &nf {
                f(Notify::Prefetch(j));
            }
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.grad(j)));
            if let Some(f) = &nf {
                f(Notify::Grad(j));
            }
        });
    }

    /// copy the minimisation trace of the current shape for drawing
    fn refresh_trace(&mut self) {
        let Some(doc) = &self.doc else {
            self.trace_cache = None;
            return;
        };
        if !doc.has_session(self.shape) {
            self.trace_cache = None;
            self.tips_cache.clear();
            return;
        }
        if let Some(ses) = doc.session(self.shape) {
            match ses.try_lock() {
                Ok(g) => {
                    self.trace_cache = Some((self.shape, g.trace.clone()));
                    self.tips_cache = g.tips.clone();
                }
                // a step is running on this shape: keep the last copy (the monitor stays visible)
                Err(_) => {
                    if self.trace_cache.as_ref().map_or(true, |t| t.0 != self.shape) {
                        self.trace_cache = None;
                        self.tips_cache.clear();
                    }
                }
            }
        }
    }

    /// background notification arrived on the UI thread
    pub fn notify(&mut self, n: Notify) -> Resp {
        match n {
            Notify::Status => {
                if let Some(m) = self.gif_done.lock().unwrap().take() {
                    println!("{m}");
                    self.message = Some(m);
                }
                // a live string run of the command line refined its members: show the new document
                if let Some(l) = self.live.clone() {
                    let d = l.doc.lock().unwrap().clone();
                    if !self.doc.as_ref().map_or(false, |x| Arc::ptr_eq(x, &d)) {
                        self.swap_doc(d);
                    }
                }
                if let Some(r) = self.string_live.lock().unwrap().take() {
                    self.string_cache = Some(r);
                }
                Resp { redraw: true, title: self.live.is_some(), ..Default::default() }
            }
            Notify::MinStep(j) => {
                self.step_t0 = Instant::now();
                if let Some((jj, tr, tips)) = self.min_live.lock().unwrap().take() {
                    if jj == self.shape && j == jj {
                        self.trace_cache = Some((jj, tr));
                        self.tips_cache = tips;
                    }
                }
                Resp::redraw()
            }
            Notify::MinDone(j) => {
                if j == usize::MAX {
                    if let Some(l) = self.live.take() {
                        let d = l.doc.lock().unwrap().clone();
                        if !self.doc.as_ref().map_or(false, |x| Arc::ptr_eq(x, &d)) {
                            self.swap_doc(d);
                        }
                    }
                }
                self.min_busy = false;
                self.min_job = None;
                if j == usize::MAX - 2 {
                    // end of a Langevin run: the members moved; its snapshots become trajectory shapes (Shift+Left /
                    // Right, Ctrl+L / Ctrl+M); recompute views, keep the plot
                    self.message = self.min_status.lock().unwrap().take();
                    if let Some(d) = self.doc.clone() {
                        let run = d.langevin.lock().unwrap().clone();
                        if let Some(run) = run.filter(|r| !r.snapshots.is_empty()) {
                            if let Ok(nd) = d.with_snapshots(&run.snapshots) {
                                let (sh, mn) = (self.shape, self.main);
                                self.swap_doc(Arc::new(nd));
                                self.shape = sh;
                                self.main = mn;
                            }
                        }
                    }
                    if let Some(c) = self.prefetch.take() {
                        c.store(true, Ordering::Relaxed);
                    }
                    self.pending.clear();
                    self.start_prefetch();
                    self.ensure_grad();
                    return Resp { redraw: true, title: true, ..Default::default() };
                }
                if j == usize::MAX - 1 {
                    // new Sobolev weights: gradient norms are recomputed
                    self.message = self.min_status.lock().unwrap().take();
                    self.pending.clear();
                    self.ensure_grad();
                    self.refresh_trace();
                    return Resp { redraw: true, title: true, ..Default::default() };
                }
                if j == usize::MAX {
                    // end of a string run: keep the last profile, recompute the members for the plots
                    if let Some(r) = self.string_live.lock().unwrap().take() {
                        self.string_cache = Some(r);
                    }
                    let msg = self.min_status.lock().unwrap().take();
                    self.message = msg.or_else(|| self.string_cache.as_ref().map(|r| format!("string {} after {} iterations \u{2013} V saves it ($StringTrans replaced)", if r.converged { "converged" } else { "stopped (not converged)" }, r.iterations)));
                    if let Some(c) = self.prefetch.take() {
                        c.store(true, Ordering::Relaxed);
                    }
                    self.start_prefetch();
                }
                *self.min_status.lock().unwrap() = None;
                self.refresh_trace();
                self.ensure_grad();
                Resp { redraw: true, title: true, ..Default::default() }
            }
            Notify::Prefetch(j) => Resp { redraw: self.show_profile || self.show_tip_trace || j == self.shape, ..Default::default() },
            Notify::Grad(j) => {
                self.pending.retain(|&x| x != j);
                Resp { redraw: j == self.shape, ..Default::default() }
            }
        }
    }

    /// animation step (call every [PLAY_MS] while [View::playing])
    pub fn tick(&mut self) -> Resp {
        if let Some(r) = self.finish_mode_string() {
            return r;
        }
        if self.modes_ready() && !self.playing && self.dry.is_none() {
            if self.message.as_deref().map_or(false, |m| m.contains("lowest modes of the constrained Hessian")) {
                self.message = None;
            }
            if let Some(ms) = self.modes.as_mut() {
                // one oscillation in 1.8 s
                ms.phase = (ms.phase + 2.0 * std::f64::consts::PI * PLAY_MS as f64 / 1800.0) % (2.0 * std::f64::consts::PI);
            }
            return Resp::redraw();
        }
        if let Some((seq, k, saved)) = self.dry.take() {
            // a trajectory frame shown: its computed data dropped again (long trajectories at high L)
            if let (Some(d), true) = (self.doc.clone(), self.traj_member.is_some()) {
                let prev = self.shape;
                if prev >= d.n_shapes() && !d.is_edited(prev) {
                    d.set_coef(prev, None);
                }
            }
            if k + 1 < seq.len() {
                self.shape = seq[k + 1];
                self.main = self.shape;
                self.dry = Some((seq, k + 1, saved));
            } else {
                self.end_dry(saved, seq.len());
            }
            return Resp { redraw: true, title: true, ..Default::default() };
        }
        if self.playing {
            self.set_shape(self.main as isize + 1)
        } else {
            Resp::none()
        }
    }

    // ---- actions ------------------------------------------------------------------------------------

    fn set_shape(&mut self, j: isize) -> Resp {
        // the mode display belongs to one member
        if let Some(ms) = self.modes.take() {
            ms.cancel.store(true, Ordering::Relaxed);
        }
        let n = self.n() as isize;
        if n == 0 {
            return Resp::none();
        }
        self.shape = j.rem_euclid(n) as usize;
        self.main = self.shape;
        self.refresh_trace();
        self.ensure_grad();
        Resp { redraw: true, title: true, ..Default::default() }
    }

    fn step_la(&mut self, d: isize) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        let (n, m) = (doc.n_shapes() as isize, doc.n_la() as isize);
        if m == 0 {
            return Resp::none();
        }
        let cur = self.shape as isize - n;
        let k = if cur >= 0 { (cur + d).rem_euclid(m) } else if d > 0 { 0 } else { m - 1 };
        self.shape = (n + k) as usize;
        self.refresh_trace();
        self.ensure_grad();
        Resp { redraw: true, title: true, ..Default::default() }
    }

    fn profile_select(&mut self, x: i32) -> Resp {
        if self.profile.is_none() || self.profile_x.len() < 2 {
            return Resp::none();
        }
        let j = (0..self.profile_x.len()).min_by_key(|&j| (self.profile_x[j] - x).abs()).unwrap_or(0);
        if j != self.shape {
            self.set_shape(j as isize)
        } else {
            Resp::none()
        }
    }

    /// one minimisation step on the current shape in the background:
    /// 's' PRSD step, 'S' PRSD_BB (10 steps), 'n' Newton (finite-difference Hessian), 'N' Newton (exact Hessian)
    fn run_min(&mut self, kind: char, count: u32) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        if doc.min_model().is_none() {
            return Resp::none();
        }
        let j = self.shape;
        let count = count.max(1);
        // create the session (start point of the trace) here, so the |Gp| monitor shows from the first step on
        let Some(ses0) = doc.session(j) else { return Resp::none() };
        // spicule tips of the start point (for the tracks)
        if let Some(sp) = doc.spicules(j) {
            if let Ok(mut g) = ses0.lock() {
                if g.tips.is_empty() {
                    g.tips.push(Some(sp.tips_uv.clone()));
                }
            }
        }
        self.refresh_trace();
        self.prefer_profile = false;
        self.min_busy = true;
        self.min_job = Some(j);
        self.step_t0 = Instant::now();
        self.message = None;
        self.min_cancel.store(false, Ordering::Relaxed);
        let name = match kind {
            's' => "PRSD step",
            'S' => "PRSD_BB 10 steps",
            'N' => "Newton (exact HVP)",
            _ => "Newton (FD)",
        };
        *self.min_status.lock().unwrap() = Some(if count > 1 { format!("{name} 1 / {count} ...") } else { format!("{name} ...") });
        let status = self.min_status.clone();
        let cancel = self.min_cancel.clone();
        let live = self.min_live.clone();
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let _work = crate::autosave::Work::new();
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let mm_arc = doc.min_model()?;
                let mm = &*mm_arc;
                let ses = doc.session(j)?;
                for k in 1..=count {
                    if k > 1 && cancel.load(Ordering::Relaxed) {
                        println!("{}: stopped after {} of {count} steps", doc.shape_label(j), k - 1);
                        break;
                    }
                    // repeated steps stop at the |Gp| criterion (a single step is always done)
                    if count > 1 && ses.lock().unwrap().converged() {
                        println!("{}: |Gp| below {:.1e} after {} of {count} steps: stopped", doc.shape_label(j), crate::minimize::gp_tol(), k - 1);
                        *status.lock().unwrap() = Some(format!("converged (|Gp| < {:.1e})", crate::minimize::gp_tol()));
                        break;
                    }
                    let tag = if count > 1 { format!(" [{k} / {count}]") } else { String::new() };
                    let progress = |t: &str| {
                        *status.lock().unwrap() = Some(format!("{t}{tag}"));
                        if let Some(f) = &nf {
                            f(Notify::Status);
                        }
                    };
                    // the session is locked per step only, so the window can show the trace in between
                    let row = {
                        let mut g = ses.lock().unwrap();
                        let row = match kind {
                            's' => g.prsd_step(mm, &progress),
                            'S' => g.prsd_bb(mm, &progress),
                            'N' => g.newton_exact(mm, &progress),
                            _ => g.newton_fd(mm, &progress),
                        };
                        doc.set_coef(j, Some(g.a.clone()));
                        row
                    };
                    // spicule tips after the step (for the tracks), computed outside the session lock
                    {
                        let sp = doc.spicules(j);
                        let mut g = ses.lock().unwrap();
                        let k = g.trace.len();
                        g.tips.resize(k, None);
                        if let Some(sp) = sp {
                            g.tips[k - 1] = Some(sp.tips_uv.clone());
                        }
                        // hand the trace to the window (|Gp| monitor and tracks updated every step)
                        *live.lock().unwrap() = Some((j, g.trace.clone(), g.tips.clone()));
                    }
                    println!("{} {:<10} step {:>3}  E/Es {:.10}  |Gp| {:.4e}  max|c| {:.2e}  {:.1}s  {}{tag}", doc.shape_label(j), row.method, row.step, row.e_es, row.gpn, row.cmax, row.seconds, row.info);
                    if let Some(f) = &nf {
                        f(Notify::MinStep(j));
                    }
                    // snapshot after every few hours of computation (the session is not locked here)
                    if let Some(m) = doc.autosave_if_due() {
                        *status.lock().unwrap() = Some(m);
                    }
                }
                Some(())
            }));
            if r.is_err() {
                *status.lock().unwrap() = Some("minimisation step failed (internal error)".into());
            }
            if let Some(f) = &nf {
                f(Notify::MinDone(j));
            }
        });
        Resp::redraw()
    }

    fn min_undo(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy || !doc.has_session(self.shape) {
            return Resp::none();
        }
        if let Some(ses) = doc.session(self.shape) {
            let mut g = ses.lock().unwrap();
            if g.undo() {
                doc.set_coef(self.shape, Some(g.a.clone()));
                println!("{}: undo -> step {}", doc.shape_label(self.shape), g.trace.len().saturating_sub(1));
            } else {
                self.message = Some("nothing to undo".into());
            }
        }
        self.refresh_trace();
        self.ensure_grad();
        Resp::redraw()
    }

    /// write the whole object (as in the file, with the edited coefficients) next to the file
    fn save_object(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        let base = doc.tagged_path(&self.path.clone().unwrap_or_else(|| PathBuf::from(&doc.name)));
        let out = crate::modified_path(&base, doc.object_ext());
        let wnew = doc.weights_new.lock().unwrap().as_ref().map(|w| w.describe());
        // the quicklook PNG in the file shows the current member
        doc.ql_member.store(self.shape.min(doc.n_shapes().saturating_sub(1)), Ordering::Relaxed);
        self.message = Some(match doc.save_object(&out) {
            Ok(0) if !doc.restructured() && doc.ref_new => format!("saved {} (standard SEN reference in $ref; no shape was minimised)", out.display()),
            Ok(0) if !doc.restructured() && wnew.is_some() => format!("saved {} (new {} Sobolev weights; no shape was minimised)", out.display(), wnew.unwrap_or_default()),
            Ok(0) if !doc.restructured() => format!("saved {} (unchanged: no shape was minimised)", out.display()),
            Ok(k) if doc.restructured() => format!(
                "saved {} ({} members: {} inserted, {} removed, {k} with new coefficients{})",
                out.display(),
                doc.n_shapes(),
                doc.n_inserted(),
                doc.n_removed(),
                if doc.is_converted() { "" } else { "; stored per-member results such as $Newton refer to the old chain" }
            ),
            Ok(k) => format!("saved {} ({k} shape(s) with new coefficients)", out.display()),
            Err(e) => format!("not saved: {e}"),
        });
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp::redraw()
    }

    /// A: add a member after the last one, a: before the first one (C0 extrapolated, coefficients of the boundary
    /// member)
    fn extend_frame(&mut self, at_end: bool, dc0: Option<f64>) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        match doc.extend_chain_by(at_end, dc0) {
            Ok(nd) => {
                if let Some(c) = self.prefetch.take() {
                    c.store(true, Ordering::Relaxed);
                }
                let nd = Arc::new(nd);
                let n = nd.n_shapes();
                let pos = if at_end { n - 1 } else { 0 };
                let c0 = nd.c0(pos);
                self.doc = Some(nd);
                self.pending.clear();
                self.trace_cache = None;
                self.tips_cache.clear();
                self.tracks_cache = None;
                self.playing = false;
                let r = self.set_shape(pos as isize);
                self.start_prefetch();
                self.message = Some(format!(
                    "added member {} / {n} {} (C0 = {}, coefficients of the {} member): minimise it, V saves",
                    pos + 1,
                    if at_end { "after the last" } else { "before the first" },
                    crate::rser::fmt_g(c0),
                    if at_end { "last" } else { "first" }
                ));
                println!("{}", self.message.as_deref().unwrap_or(""));
                Resp { redraw: true, title: true, ..r }
            }
            Err(e) => {
                self.message = Some(format!("cannot add a member: {e}"));
                Resp::redraw()
            }
        }
    }

    /// Shift+I: insert a member between the current one and the next (C0 and coefficients: means of the two)
    fn insert_frame(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        let j = self.shape;
        match doc.insert_after(j) {
            Ok(nd) => {
                if let Some(c) = self.prefetch.take() {
                    c.store(true, Ordering::Relaxed);
                }
                let nd = Arc::new(nd);
                let c0 = nd.c0(j + 1);
                let n = nd.n_shapes();
                self.doc = Some(nd);
                self.pending.clear();
                self.trace_cache = None;
                self.tips_cache.clear();
                self.tracks_cache = None;
                self.playing = false;
                let r = self.set_shape(j as isize + 1);
                self.start_prefetch();
                self.message = Some(format!(
                    "inserted member {} / {n} (C0 = {}, mean of {} and {}): minimise it, V saves",
                    j + 2,
                    crate::rser::fmt_g(c0),
                    j + 1,
                    j + 3
                ));
                println!("{}", self.message.as_deref().unwrap_or(""));
                Resp { redraw: true, title: true, ..r }
            }
            Err(e) => {
                self.message = Some(format!("cannot insert: {e}"));
                Resp::redraw()
            }
        }
    }

    /// (H, alpha, beta) of every display-mesh point of all main members whose geometry is computed, normalised to
    /// [-1, 1] per axis, with the C0 of each point (cached until the set of computed members changes)
    fn scatter_data(&mut self, d: &Doc) -> (Arc<Vec<[f32; 3]>>, Arc<Vec<f32>>, [(f32, f32); 3], (f32, f32), usize) {
        use std::hash::{Hash, Hasher};
        let n = d.n_shapes();
        let views: Vec<(usize, Arc<crate::ShapeView>)> = (0..n).filter_map(|j| d.cached_view(j).map(|v| (j, v))).collect();
        let mut hs = std::collections::hash_map::DefaultHasher::new();
        (d as *const Doc as usize, n).hash(&mut hs);
        for (j, v) in &views {
            (*j, Arc::as_ptr(v) as usize).hash(&mut hs);
        }
        let key = hs.finish();
        if let Some(c) = self.scatter_cache.as_ref().filter(|c| c.0 == key) {
            return (c.1.clone(), c.2.clone(), c.3, c.4, c.5);
        }
        let mut rng = [(f32::INFINITY, f32::NEG_INFINITY); 3];
        let mut crng = (f32::INFINITY, f32::NEG_INFINITY);
        for (j, v) in &views {
            let c0 = d.c0(*j) as f32;
            crng = (crng.0.min(c0), crng.1.max(c0));
            for i in 0..v.h.len().min(v.alpha.len()).min(v.beta.len()) {
                for (k, x) in [v.h[i], v.alpha[i], v.beta[i]].into_iter().enumerate() {
                    if x.is_finite() {
                        rng[k] = (rng[k].0.min(x), rng[k].1.max(x));
                    }
                }
            }
        }
        for r in rng.iter_mut() {
            if !(r.1 > r.0) {
                *r = (r.0.min(0.0) - 0.5, r.1.max(0.0) + 0.5);
            }
        }
        let mut pts = Vec::new();
        let mut cs = Vec::new();
        let mut mem = Vec::new();
        for (j, v) in &views {
            let c0 = d.c0(*j) as f32;
            for i in 0..v.h.len().min(v.alpha.len()).min(v.beta.len()) {
                let p = [v.h[i], v.alpha[i], v.beta[i]];
                if p.iter().all(|x| x.is_finite()) {
                    pts.push([0, 1, 2].map(|k| 2.0 * (p[k] - rng[k].0) / (rng[k].1 - rng[k].0) - 1.0));
                    cs.push(c0);
                    mem.push(*j as u32);
                }
            }
        }
        // C0 the same for all members (e.g. a string at constant C0): colour by member number instead
        if !(crng.1 - crng.0 > 1e-9 * crng.1.abs().max(1.0)) {
            cs = mem.iter().map(|&j| (j + 1) as f32).collect();
            crng = (1.0, n.max(2) as f32);
        }
        self.scatter_member = Arc::new(mem);
        let r = (Arc::new(pts), Arc::new(cs), rng, crng, views.len());
        self.scatter_cache = Some((key, r.0.clone(), r.1.clone(), r.2, r.3, r.4));
        r
    }

    /// Ctrl+P: 3D scatter plot of (H, alpha, beta) over all members, coloured by C0, rotated / zoomed like the shape
    fn render_scatter(&mut self, d: &Doc, w: usize, h: usize, fh: i32) -> Image {
        // Ctrl+S: only the current shape, coloured by area class
        let reg = self.cur_regions(d).zip(d.view(self.shape));
        let (pts, cs, rng, crng, nm) = match &reg {
            Some((rg, v)) => {
                let n = v.h.len().min(rg.class.len());
                let mut rng = [(f32::INFINITY, f32::NEG_INFINITY); 3];
                for i in 0..n {
                    for (k, x) in [v.h[i], v.alpha[i], v.beta[i]].into_iter().enumerate() {
                        rng[k] = (rng[k].0.min(x), rng[k].1.max(x));
                    }
                }
                for r in rng.iter_mut() {
                    if !(r.1 > r.0) {
                        *r = (r.0 - 0.5, r.1 + 0.5);
                    }
                }
                let pts: Vec<[f32; 3]> = (0..n).map(|i| { let p = [v.h[i], v.alpha[i], v.beta[i]]; [0, 1, 2].map(|k| 2.0 * (p[k] - rng[k].0) / (rng[k].1 - rng[k].0) - 1.0) }).collect();
                let cs: Vec<f32> = rg.class[..n].iter().map(|&c| c as f32).collect();
                (Arc::new(pts), Arc::new(cs), rng, (0.0, 2.0), 1)
            }
            None => self.scatter_data(d),
        };
        let mut g = Image::new(w, h, [1.0; 3]);
        match self.bg {
            Some(c) => g.px.fill(crate::render::rgb(c)),
            None => g.fill_gradient([0.97, 0.97, 0.98], [0.84, 0.86, 0.89]),
        }
        let dark = self.bg.map(|c| luminance(c) < 0.45).unwrap_or(false);
        let fg: u32 = if dark { 0xF0F0F0 } else { 0x202020 };
        let gridc: u32 = if dark { 0x707078 } else { 0x9090A0 };
        let ssize = (fh - 3).max(11) as f32;
        let r = self.rot;
        let bar_w = 60.0;
        let sc = ((w as f64 - bar_w).min(h as f64) * 0.30 * self.zoom).max(1.0);
        let (cx, cy) = ((w as f64 - bar_w) * 0.5 + self.pan.0, h as f64 * 0.5 + self.pan.1);
        let proj = |p: [f64; 3]| -> (f64, f64, f64) {
            (
                cx + sc * (r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2]),
                cy - sc * (r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2]),
                r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
            )
        };
        // bounding box
        let corner = |m: usize| [if m & 1 != 0 { 1.0 } else { -1.0 }, if m & 2 != 0 { 1.0 } else { -1.0 }, if m & 4 != 0 { 1.0 } else { -1.0 }];
        for a in 0..8usize {
            for bit in [1usize, 2, 4] {
                if a & bit == 0 {
                    let (p, q) = (proj(corner(a)), proj(corner(a | bit)));
                    line(&mut g, p.0 as i32, p.1 as i32, q.0 as i32, q.1 as i32, gridc, false);
                }
            }
        }
        // points with a z-buffer, 2 x 2 px
        let mut zb = vec![f32::NEG_INFINITY; w * h];
        let (c0a, c0b) = crng;
        // during a GIF sweep (and its dry run) only the current member, on the axes of all members
        let only: Option<(u32, Arc<Vec<u32>>)> = if self.sweeping && reg.is_none() { Some((self.shape as u32, self.scatter_member.clone())) } else { None };
        for (i, (p, &c)) in pts.iter().zip(cs.iter()).enumerate() {
            if let Some((cur, mem)) = &only {
                if mem.get(i) != Some(cur) {
                    continue;
                }
            }
            let (x, y, z) = proj([p[0] as f64, p[1] as f64, p[2] as f64]);
            let col = if reg.is_some() {
                crate::render::rgb(crate::regions::class_color(c as u8))
            } else {
                let t = if c0b > c0a { (c - c0a) / (c0b - c0a) } else { 0.5 };
                crate::render::rgb(crate::render::palette(t))
            };
            // single-member sweep: darker, bigger dots so pale palette colours stay visible
            let col = if only.is_some() {
                let f = |v: u32| ((v & 0xff) * 3 / 5) & 0xff;
                (col & 0xff00_0000) | (f(col >> 16) << 16) | (f(col >> 8) << 8) | f(col)
            } else {
                col
            };
            let (ix, iy) = (x as i64, y as i64);
            const SMALL: [(i64, i64); 4] = [(0, 0), (1, 0), (0, 1), (1, 1)];
            const BIG: [(i64, i64); 9] = [(-1, -1), (0, -1), (1, -1), (-1, 0), (0, 0), (1, 0), (-1, 1), (0, 1), (1, 1)];
            let dots: &[(i64, i64)] = if only.is_some() { &BIG } else { &SMALL };
            for &(dx, dy) in dots {
                let (xx, yy) = (ix + dx, iy + dy);
                if xx >= 0 && yy >= 0 && (xx as usize) < w && (yy as usize) < h {
                    let k = yy as usize * w + xx as usize;
                    if z as f32 > zb[k] {
                        zb[k] = z as f32;
                        g.px[k] = col;
                    }
                }
            }
        }
        // spicule tips (T): bigger black dots on top
        if self.show_tips {
            for j in 0..d.n_shapes() {
                if (reg.is_some() || self.sweeping) && j != self.shape {
                    continue;
                }
                let Some(sp) = d.cached_spicules(j) else { continue };
                for t in &sp.tips_hab {
                    let p = [0, 1, 2].map(|k| 2.0 * ((t[k] - rng[k].0) / (rng[k].1 - rng[k].0)) as f64 - 1.0);
                    let (x, y, _) = proj(p);
                    disc(&mut g, x as i32, y as i32, 4, 0xFFFFFF);
                    disc(&mut g, x as i32, y as i32, 3, 0x000000);
                }
            }
        }
        // axis labels at the three edges from the corner (-1, -1, -1), with their ranges
        let names = ["H", "\u{3b1}", "\u{3b2}"];
        for k in 0..3 {
            let mut e = [-1.0; 3];
            e[k] = 1.0;
            let p0 = proj([-1.0; 3]);
            let p1 = proj(e);
            let mut mid = [-1.0; 3];
            mid[k] = 1.15;
            let pm = proj(mid);
            text(&mut g, pm.0 as i32, pm.1 as i32 - fh / 2, names[k], fh as f32, FontKind::Bold, fg, Align::Center);
            text(&mut g, p1.0 as i32 + 4, p1.1 as i32 + 2, &crate::rser::fmt_g(rng[k].1 as f64), ssize, FontKind::Normal, fg, Align::Left);
            if k == 0 {
                // minima of H / alpha / beta at the common corner, kept inside the image
                let lab = format!("min {} / {} / {}", crate::rser::fmt_g(rng[0].0 as f64), crate::rser::fmt_g(rng[1].0 as f64), crate::rser::fmt_g(rng[2].0 as f64));
                let x = (p0.0 as i32 - 4).max(text_width(&lab, ssize, FontKind::Normal) + 6);
                text(&mut g, x, p0.1 as i32 + 2, &lab, ssize, FontKind::Normal, fg, Align::Right);
            }
        }
        if let Some((rg, _)) = &reg {
            // legend: the three classes with their area fractions
            let x0 = w as i32 - 200;
            let mut y = h as i32 - 5 * (fh + 6) - 2 * fh - 40;
            text(&mut g, x0, y - fh - 6, if self.region_mode == 2 { "area (Ctrl+R, tips)" } else { "area (Ctrl+S, H \u{3b1} \u{3b2})" }, fh as f32, FontKind::Bold, fg, Align::Left);
            for (c, lab) in [(2u8, "spiculated"), (1, "transition"), (0, "non-spiculated")] {
                disc(&mut g, x0 + 6, y + fh / 2, 6, crate::render::rgb(crate::regions::class_color(c)));
                text(&mut g, x0 + 18, y, &format!("{lab} {:.1} %", 100.0 * rg.frac[c as usize]), ssize, FontKind::Normal, fg, Align::Left);
                y += fh + 6;
            }
            text(&mut g, x0, y + 4, &format!("soft estimate {:.1} %", 100.0 * rg.soft), ssize, FontKind::Normal, fg, Align::Left);
            let msg = format!("(H, \u{3b1}, \u{3b2}) of {} ({} points)  \u{b7}  {}: all members  \u{b7}  Ctrl+P: shape", d.shape_label(self.shape), pts.len(), if self.region_mode == 2 { "Ctrl+R" } else { "Ctrl+S" });
            text(&mut g, 10, h as i32 - fh - 26, &msg, ssize, FontKind::Normal, fg, Align::Left);
            let _ = (crng, nm);
            return g;
        }
        // C0 colour bar
        let bw = 14i32;
        let x0 = w as i32 - 44;
        let (y0, y1) = (h as i32 / 5, h as i32 - h as i32 / 5);
        for y in y0..=y1 {
            let t = (y1 - y) as f32 / (y1 - y0).max(1) as f32;
            let c = crate::render::rgb(crate::render::palette(t));
            for x in x0..x0 + bw {
                put(&mut g, x, y, c);
            }
        }
        frame(&mut g, x0 - 1, y0 - 1, x0 + bw, y1 + 1, gridc, 1);
        let by_member = {
            let (lo, hi) = (0..d.n_shapes()).map(|j| d.c0(j)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v), b.max(v)));
            !(hi - lo > 1e-9 * hi.abs().max(1.0))
        };
        text(&mut g, x0 + bw / 2, y0 - 2 * fh - 4, if by_member { "member" } else { "C0" }, fh as f32, FontKind::Bold, fg, Align::Center);
        text(&mut g, x0 - 4, y0 - fh / 2, &crate::rser::fmt_g(c0b as f64), ssize, FontKind::Normal, fg, Align::Right);
        text(&mut g, x0 - 4, y1 - fh / 2, &crate::rser::fmt_g(c0a as f64), ssize, FontKind::Normal, fg, Align::Right);
        let msg = if self.sweeping { format!("(H, \u{3b1}, \u{3b2}) of {} (C0 = {}); axes and colours of all members", d.shape_label(self.shape), crate::rser::fmt_g(d.c0(self.shape))) } else if nm < d.n_shapes() { format!("(H, \u{3b1}, \u{3b2}) of {nm} of {} members (computing ...)  \u{b7}  Ctrl+P: shape", d.n_shapes()) } else { format!("(H, \u{3b1}, \u{3b2}) of all {nm} members, {} points  \u{b7}  Ctrl+P: shape", pts.len()) };
        text(&mut g, 10, h as i32 - fh - 26, &msg, ssize, FontKind::Normal, fg, Align::Left);
        g
    }

    /// Del: remove the current chain member (asks for a second Del first); saved files then lack it
    fn delete_member(&mut self, pending: Option<usize>) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        let j = self.shape;
        let n = doc.n_shapes();
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        if j >= n {
            self.message = Some("Del removes chain members, not $LA snapshots".into());
            return Resp::redraw();
        }
        if n < 2 {
            self.message = Some("the last remaining member cannot be removed".into());
            return Resp::redraw();
        }
        if pending != Some(j) {
            self.pending_delete = Some(j);
            self.message = Some(format!("press Del again to remove member {} / {n} (C0 = {}); any other key cancels", j + 1, crate::rser::fmt_g(doc.c0(j))));
            return Resp::redraw();
        }
        let keep: Vec<usize> = (0..n).filter(|&k| k != j).collect();
        match doc.keep(&keep, "") {
            Ok(nd) => {
                if let Some(c) = self.prefetch.take() {
                    c.store(true, Ordering::Relaxed);
                }
                let c0 = doc.c0(j);
                self.doc = Some(Arc::new(nd));
                self.pending.clear();
                self.trace_cache = None;
                self.tips_cache.clear();
                self.tracks_cache = None;
                self.playing = false;
                let r = self.set_shape(j.min(n - 2) as isize);
                self.start_prefetch();
                self.message = Some(format!("removed member {} (C0 = {}); {} members left \u{2013} V saves the shorter chain", j + 1, crate::rser::fmt_g(c0), n - 1));
                println!("{}", self.message.as_deref().unwrap_or(""));
                Resp { redraw: true, title: true, ..r }
            }
            Err(e) => {
                self.message = Some(format!("cannot remove: {e}"));
                Resp::redraw()
            }
        }
    }

    /// Ctrl+0 … Ctrl+4: recompute the Sobolev weights (in the background; the Hessian kind takes nprobe
    /// Hessian-vector products per member)
    fn run_weights(&mut self, kind: crate::minimize::Weights) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        self.min_busy = true;
        self.min_job = None;
        self.min_cancel.store(false, Ordering::Relaxed);
        self.message = Some(format!("Sobolev weights: computing {} ... (Esc: stop)", kind.describe()));
        *self.min_status.lock().unwrap() = Some("Sobolev weights ...".into());
        let status = self.min_status.clone();
        let cancel = self.min_cancel.clone();
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let t0 = std::time::Instant::now();
            let progress = |t: &str| {
                *status.lock().unwrap() = Some(format!("{t}, {:.0} s", t0.elapsed().as_secs_f64()));
                if let Some(f) = &nf {
                    f(Notify::Status);
                }
            };
            let stop = || cancel.load(Ordering::Relaxed);
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.recompute_weights(&kind, &progress, &stop)));
            let msg = match r {
                Ok(Ok(m)) => format!("{m} ({:.1} s); |Gp| recomputed \u{2013} V saves them in $basis", t0.elapsed().as_secs_f64()),
                Ok(Err(e)) => format!("Sobolev weights: {e}"),
                Err(_) => "Sobolev weights: internal error".into(),
            };
            println!("{}: {msg}", doc.name);
            *status.lock().unwrap() = Some(msg);
            if let Some(f) = &nf {
                f(Notify::MinDone(usize::MAX - 1));
            }
        });
        Resp::redraw()
    }

    /// Ctrl+K (new string from the first and the last member, 34 images) / Ctrl+Shift+K (continue): `iters` string
    /// iterations in the background; the energy profile over the arc length is shown and updated per iteration
    /// Ctrl+J: Langevin / MALA run of `steps` steps on all main members in the background (Esc stops); the members
    /// move live, the plot panel shows E over the steps of the current member
    fn run_langevin(&mut self, steps: usize) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        if doc.n_shapes() == 0 || doc.min_model().is_none() {
            return Resp::none();
        }
        if self.shape >= doc.n_shapes() {
            self.shape = 0;
            self.main = 0;
        }
        self.min_busy = true;
        self.min_job = None;
        self.min_cancel.store(false, Ordering::Relaxed);
        self.show_langevin = true;
        self.show_profile = true;
        let mut set = self.lang_set.clone();
        // about 100 snapshots per run: the trajectory for Ctrl+L / Ctrl+M and $LCh
        set.snap_every = (steps / 100).max(1);
        set.seed = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos() as u64).unwrap_or(1);
        let n = doc.n_shapes();
        *self.lang_hist.lock().unwrap() = Some(LangHist { e: vec![Vec::new(); n], steps, mala: set.mala, ..Default::default() });
        self.message = Some(format!("Langevin ({}): {steps} steps on {n} member(s) at kT = {:.6} aJ (Esc: stop; V saves $Langevin and the snapshots in $LCh)", if set.mala { "MALA" } else { "ULA" }, crate::string::kt_aj()));
        *self.min_status.lock().unwrap() = Some("Langevin: starting ...".into());
        let status = self.min_status.clone();
        let cancel = self.min_cancel.clone();
        let hist = self.lang_hist.clone();
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let t0 = std::time::Instant::now();
            let after = |r: &crate::langevin::Run| {
                if let Some(h) = hist.lock().unwrap().as_mut() {
                    h.step.push(r.step);
                    for (j, m) in r.members.iter().enumerate() {
                        if let Some(v) = h.e.get_mut(j) {
                            v.push(m.state.info[3]);
                        }
                    }
                    h.acc = r.acc_rate();
                    h.dt = r.members.iter().map(|m| m.dt).collect();
                    h.burnin = r.burnin;
                }
                let acc = r.acc_rate();
                let am = acc.iter().sum::<f64>() / acc.len().max(1) as f64;
                *status.lock().unwrap() = Some(format!("Langevin step {} / {}{}  mean acceptance {:.2}  {:.0} s", r.step, r.steps, if r.step <= r.burnin { " (burn-in)" } else { "" }, am, t0.elapsed().as_secs_f64()));
                if let Some(f) = &nf {
                    f(Notify::Status);
                }
            };
            let stop = || cancel.load(Ordering::Relaxed);
            let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.run_langevin(steps, set, 20, &after, &stop)));
            if let Some(h) = hist.lock().unwrap().as_mut() {
                h.done = true;
            }
            *status.lock().unwrap() = Some(match res {
                Ok(Ok(r)) => {
                    let acc = r.acc_rate();
                    let am = acc.iter().sum::<f64>() / acc.len().max(1) as f64;
                    let msg = format!(
                        "Langevin {} after {} of {} steps: mean acceptance {:.2}, {} snapshot(s) for $LCh \u{2013} V saves $Langevin and $LCh; Shift+J plot",
                        if r.step < r.steps { "stopped" } else { "done" },
                        r.step,
                        r.steps,
                        am,
                        r.snapshots.len()
                    );
                    println!("{}: {msg}", doc.name);
                    msg
                }
                Ok(Err(e)) => format!("Langevin: {e}"),
                Err(_) => "Langevin: internal error".into(),
            });
            if let Some(f) = &nf {
                f(Notify::MinDone(usize::MAX - 2));
            }
        });
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// label of a trajectory snapshot in GIF frames: method and position in the member's trajectory, e.g.
    /// "Langevin (MALA) snapshot 117 / 221"
    fn traj_label(&self, d: &Doc) -> Option<String> {
        let tr = d.trajectory(self.shape);
        let k = tr.iter().position(|x| x.0 == self.shape)?;
        let lab = d.shape_label(self.shape);
        // the app recorded with the snapshot ("... (Langevin step 17)"); Langevin with MALA / ULA from the run
        let app = lab.split_once(" (").and_then(|x| x.1.split_once(" step").map(|y| y.0.to_string())).unwrap_or_default();
        let mala = self.lang_hist.lock().unwrap().as_ref().map(|h| h.mala);
        let what = match (app.as_str(), mala) {
            ("Langevin", Some(true)) | ("", Some(true)) => "Langevin (MALA)".to_string(),
            ("Langevin", Some(false)) | ("", Some(false)) => "Langevin (ULA)".to_string(),
            ("", None) => "trajectory".to_string(),
            (a, _) => a.to_string(),
        };
        let step = tr[k].1;
        Some(format!("{what} snapshot {} / {}  \u{b7}  step {}", k + 1, tr.len(), crate::rser::fmt_g(step)))
    }

    /// status lights of the info panel: (label, colour). Red: a setting that changes what is computed, or not
    /// converged; green: default / converged; grey: not known yet.
    fn status_lights(&self, d: &Doc) -> Vec<(String, u32)> {
        const RED: u32 = 0xD03020;
        const GREEN: u32 = 0x30A040;
        const GREY: u32 = 0x9A9AA0;
        const YELLOW: u32 = 0xE0B000;
        let j = self.shape;
        let main = j < d.n_shapes();
        let mut l = Vec::new();
        if main {
            // converged: |Gp| of the minimisation (with the C constraint if it is on) below --gp-tol
            let gp = d.session_gpn(j).or_else(|| if d.fix_c(j) { None } else { d.cached_grad(j).map(|g| g.gp) });
            l.push(match gp {
                Some(g) if g < crate::minimize::gp_tol() => ("converged".to_string(), GREEN),
                Some(g) => (format!("|Gp| {g:.0e}"), RED),
                None => ("convergence ?".to_string(), GREY),
            });
            // Alt+C: on red, off green, auto yellow (with "(on)" when it holds C for this member)
            l.push(match crate::c_mode() {
                crate::CMode::On => ("C constraint on".to_string(), RED),
                crate::CMode::Off => ("C constraint off".to_string(), GREEN),
                crate::CMode::Auto => ((if d.fix_c(j) { "C constraint auto (on)" } else { "C constraint auto" }).to_string(), YELLOW),
            });
        }
        // Sobolev weights (Ctrl+0 … Ctrl+4 numbering): green for the standard power-1 weights
        let w = d.weights_label();
        l.push((format!("weights {w}"), if w == "1" { GREEN } else { RED }));
        l.push(("ortho string".to_string(), if crate::string::string_perp() { RED } else { GREEN }));
        l.push(((if crate::geom::precision_mixed() { "mixed precision" } else { "float64" }).to_string(), if crate::geom::precision_mixed() { RED } else { GREEN }));
        l.push(((if d.grid_alt() { "other grid" } else { "stored grid" }).to_string(), if d.grid_alt() { RED } else { GREEN }));
        l.push(((if self.lang_set.mala { "MALA" } else { "ULA" }).to_string(), if self.lang_set.mala { GREEN } else { RED }));
        l
    }

    /// plot panel of a Langevin run: E (aJ) of the current member over the steps (burn-in shaded), the mean and
    /// mean +- sd after the burn-in, acceptance and step dt
    fn draw_langevin(&mut self, g: &mut Image, d: &Doc, r: (i32, i32, i32, i32), fh: i32, dark: bool) {
        let Some(h) = self.lang_hist.lock().unwrap().clone() else { return };
        // a trajectory snapshot: its member, and a marker at its step
        let mark = if self.shape >= d.n_shapes() { d.trajectory(self.shape).into_iter().find(|x| x.0 == self.shape).map(|x| x.1) } else { None };
        let j = d.member_of(self.shape).unwrap_or(self.shape).min(h.e.len().saturating_sub(1));
        let Some(e) = h.e.get(j) else { return };
        let (rx, ry, rw, rh) = r;
        let (fg, grid, line_c, accent) = if dark { (0xF0F0F0u32, 0x404048u32, 0x90C0FFu32, 0xFF7050u32) } else { (0x202020u32, 0xD8D8DCu32, 0x305090u32, 0xD03020u32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        } else {
            frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
        }
        let title = if h.e.len() > 1 { format!("Langevin ({}) member {}: E over the steps", if h.mala { "MALA" } else { "ULA" }, j + 1) } else { format!("Langevin ({}): E over the steps", if h.mala { "MALA" } else { "ULA" }) };
        text(g, rx + 14, ry + 8, &title, fsize, FontKind::Normal, fg, Align::Left);
        let info = format!(
            "step {} / {}{}  \u{b7}  acceptance {}  \u{b7}  dt {}  \u{b7}  Shift+J off",
            h.step.last().copied().unwrap_or(0),
            h.steps,
            if h.done { "" } else { " (running)" },
            h.acc.get(j).map_or("?".into(), |a| format!("{a:.2}")),
            h.dt.get(j).map_or("?".into(), |d| format!("{d:.2e}"))
        );
        text(g, rx + 14, ry + 8 + fh + 4, &info, ssize, FontKind::Normal, if dark { 0xB0B0B0 } else { 0x606060 }, Align::Left);
        let x0 = rx + 78;
        let x1 = rx + rw - 22;
        let y0 = ry + 3 * fh + 36;
        let y1 = ry + rh - (2 * fh + 16);
        if x1 - x0 < 40 || y1 - y0 < 30 || e.len() < 2 {
            return;
        }
        let (mut lo, mut hi) = e.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        if !(hi > lo) {
            lo -= 1e-6;
            hi += 1e-6;
        }
        let pad = 0.05 * (hi - lo);
        let (lo, hi) = (lo - pad, hi + pad);
        let smax = h.steps.max(1) as f64;
        let px = |s: usize| x0 + ((x1 - x0) as f64 * s as f64 / smax).round() as i32;
        let py = |v: f64| y1 - ((y1 - y0) as f64 * (v - lo) / (hi - lo)).round() as i32;
        if h.burnin > 0 {
            blend_rect(g, x0, y0, px(h.burnin.min(h.steps)), y1, if dark { 0x303038 } else { 0xE8E8EE }, 1.0);
        }
        for k in 0..=4 {
            let v = lo + (hi - lo) * k as f64 / 4.0;
            let y = py(v);
            for x in x0..=x1 {
                put(g, x, y, grid);
            }
            text(g, x0 - 6, y - fh / 2 + 1, &crate::rser::fmt_sig(v, 6), ssize, FontKind::Normal, fg, Align::Right);
        }
        for k in 0..=4 {
            let s = h.steps * k / 4;
            text(g, px(s), y1 + 4, &format!("{s}"), ssize, FontKind::Normal, fg, Align::Center);
        }
        text(g, (x0 + x1) / 2, y1 + fh + 6, "step  (E in aJ; shaded: burn-in)", ssize, FontKind::Normal, fg, Align::Center);
        let mut last: Option<(i32, i32)> = None;
        for (k, &v) in e.iter().enumerate() {
            let (x, y) = (px(h.step.get(k).copied().unwrap_or(0)), py(v));
            if let Some((xa, ya)) = last {
                line(g, xa, ya, x, y, line_c, true);
            }
            last = Some((x, y));
        }
        if let Some(st) = mark.filter(|s| *s >= 0.0 && *s <= h.steps as f64) {
            let x = px(st.round() as usize);
            for y in y0..=y1 {
                put(g, x, y, accent);
                put(g, x + 1, y, accent);
            }
            text(g, x + 4, y0 + 2, &format!("step {}", st), ssize, FontKind::Normal, accent, Align::Left);
        }
        let post: Vec<f64> = e.iter().zip(&h.step).filter(|(_, &s)| s > h.burnin).map(|(v, _)| *v).collect();
        if post.len() >= 2 {
            let mu = post.iter().sum::<f64>() / post.len() as f64;
            let sd = (post.iter().map(|v| (v - mu).powi(2)).sum::<f64>() / (post.len() - 1) as f64).sqrt();
            for (v, dash) in [(mu, false), (mu - sd, true), (mu + sd, true)] {
                let y = py(v);
                let mut x = px(h.burnin);
                while x <= x1 {
                    for xx in x..(x + if dash { 4 } else { 8 }).min(x1 + 1) {
                        put(g, xx, y, accent);
                    }
                    x += 8;
                }
            }
            text(g, x1, py(mu) - fh - 2, &format!("<E> = {} \u{b1} {} (after burn-in)", crate::rser::fmt_sig(mu, 8), crate::rser::fmt_sig(sd, 3)), ssize, FontKind::Normal, accent, Align::Right);
        }
    }

    /// Alt+E: open the parameter dialog with the present moduli and reference coefficients
    fn open_params(&mut self) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        let Ok(s) = &d.set else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        let p = &s.par;
        let c = Doc::ref_coefs(&s.aref);
        let j = if self.shape < d.n_shapes() { self.shape } else { d.member_of(self.shape).unwrap_or(0) };
        let (av, cc) = Self::present_avc(&d, j);
        let t = d.target(j).unwrap_or(av);
        let [a, b, cz, dd, e, f, g2] = [p.k_b, p.k_ade, p.ka, p.mu, c[0], c[1], c[2]].map(|x| crate::rser::fmt_g(x));
        let ct = d.c_target(j).map(|x| crate::rser::fmt_g(x)).unwrap_or_default();
        let _ = cc;
        let c0est = d.c0_estimate(j);
        if let Some((l0, ce, gp, lc)) = c0est {
            println!("{}: C0 estimate from the C multiplier at C0 = 0: lambda_C(0) / K_b = {} / {} = {}  (lambda_C at C0 = {}: {}; |Gp| with A, V, C = {:.2e})", d.shape_label(j), crate::rser::fmt_g(l0), crate::rser::fmt_g(s.par.k_b), crate::rser::fmt_g(ce), crate::rser::fmt_g(d.c0(j)), crate::rser::fmt_g(lc), gp);
        }
        self.param_edit = Some(ParamEdit { vals: [a, b, cz, dd, e, f, g2, crate::rser::fmt_g(t[0]), crate::rser::fmt_g(t[1]), ct, crate::rser::fmt_g(d.c0(j))], sel: 0, fresh: true, err: None, hits: Vec::new(), member: j, c0est });
        Resp::redraw()
    }

    /// the standard value of field i < 7 (MemRBC defaults: Params::default(), ARef_standard())
    pub(crate) fn param_standard(i: usize) -> f64 {
        let p = crate::geom::Params::default();
        let c = Doc::ref_coefs(&crate::geom::aref_standard());
        [p.k_b, p.k_ade, p.ka, p.mu, c[0], c[1], c[2]][i.min(6)]
    }

    /// present Area, Volume and C of member j
    fn present_avc(d: &Doc, j: usize) -> ([f64; 2], f64) {
        match d.view(j) {
            Some(v) => ([v.energy.area, v.energy.volume], v.energy.curv),
            None => ([f64::NAN, f64::NAN], f64::NAN),
        }
    }

    /// Alt+PageUp / Alt+PageDown: the C target of the current member changed by `step` (from the present C if none
    /// is set); its C constraint is on at that value (a running session continues with it)
    fn step_c_target(&mut self, step: f64) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("stop the minimisation first (Esc), then change the C target".into());
            return Resp::redraw();
        }
        let j = self.shape;
        if j >= d.n_shapes() {
            return Resp::none();
        }
        let (av, cc) = Self::present_avc(&d, j);
        let old = d.c_target(j).unwrap_or(cc);
        let new = ((old + step) * 1e6).round() / 1e6;
        let t = d.target(j).unwrap_or(av);
        match d.with_targets(j, t, Some(new)) {
            Ok(nd) => {
                let (sh, mn) = (self.shape, self.main);
                self.swap_doc(Arc::new(nd));
                self.shape = sh;
                self.main = mn;
                self.message = Some(format!(
                    "{}: C target {} \u{2192} {} (present C {}){} \u{2013} minimise (s, S, N) to reach it; V saves $target",
                    d.shape_label(j),
                    crate::rser::fmt_g(old),
                    crate::rser::fmt_g(new),
                    crate::rser::fmt_g(cc),
                    if crate::c_mode() == crate::CMode::Off { "; Alt+C is off: the C constraint is not used" } else { "" }
                ));
                self.refresh_trace();
            }
            Err(e) => self.message = Some(format!("C target not changed: {e}")),
        }
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// Alt+I: the current member turned inside out by an inversion in a sphere about the centre of its largest
    /// inscribed ball (Doc::invert_member); C0 -> -C0, Area / Volume targets = the values before, no C target
    fn invert_member(&mut self, balanced: bool) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("stop the minimisation first (Esc), then invert".into());
            return Resp::redraw();
        }
        let j = self.shape;
        if j >= d.n_shapes() {
            return Resp::none();
        }
        match d.invert_member_ex(j, None, balanced) {
            Ok(info) => {
                let (c, r, av, vred) = (info.centre, info.r, info.targets, info.v_red);
                let f = |x: f64| crate::rser::fmt_g((x * 1e4).round() / 1e4);
                let mut msg = if info.back {
                    format!(
                        "{}: inverted back (the recorded inversion about ({}, {}, {}), r = {}, undone): C0 \u{2192} {}, reduced volume {}; targets A {}, V {}",
                        d.shape_label(j), f(c[0]), f(c[1]), f(c[2]), f(r), crate::rser::fmt_g(d.c0(j)), f(vred), crate::rser::fmt_g(av[0]), crate::rser::fmt_g(av[1])
                    )
                } else {
                    format!(
                        "{}: inverted about ({}, {}, {}), r = {} ({}): C0 \u{2192} {}, reduced volume now {}; targets A {}, V {} \u{2013} minimise (s, S, N) to relax; Alt+I again inverts back, Ctrl+Z restores the shape",
                        d.shape_label(j), f(c[0]), f(c[1]), f(c[2]), f(r), if balanced { "least distortion; Alt+Shift+I: largest inscribed ball" } else { "largest inscribed ball" }, crate::rser::fmt_g(d.c0(j)), f(vred), crate::rser::fmt_g(av[0]), crate::rser::fmt_g(av[1])
                    )
                };
                match d.with_targets(j, av, None) {
                    Ok(nd) => {
                        let (sh, mn) = (self.shape, self.main);
                        self.swap_doc(Arc::new(nd));
                        self.shape = sh;
                        self.main = mn;
                    }
                    Err(e) if e == "nothing changed" => {}
                    Err(e) => msg += &format!(" (targets not set: {e})"),
                }
                self.message = Some(msg);
                self.refresh_trace();
                self.ensure_grad();
            }
            Err(e) => self.message = Some(format!("not inverted: {e}")),
        }
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// keys while the parameter dialog is open (it takes all keys)
    fn param_key(&mut self, k: Key) -> Resp {
        let Some(pe) = self.param_edit.as_mut() else { return Resp::none() };
        let nf = pe.vals.len();
        match k {
            Key::Escape => return self.param_action(PAct::Cancel),
            Key::Enter => return self.param_action(PAct::Apply),
            Key::Up => {
                pe.sel = (pe.sel + nf - 1) % nf;
                pe.fresh = true;
            }
            Key::Down | Key::Tab => {
                pe.sel = (pe.sel + 1) % nf;
                pe.fresh = true;
            }
            Key::Backspace => {
                pe.vals[pe.sel].pop();
                pe.fresh = false;
            }
            Key::Delete => {
                pe.vals[pe.sel].clear();
                pe.fresh = false;
            }
            // S: the selected field to its standard value
            Key::Char('S') => {
                let i = pe.sel;
                return self.param_action(PAct::Std(i));
            }
            Key::Char(c) if c.is_ascii_digit() || c == '.' || c == 'E' => {
                if pe.fresh {
                    pe.vals[pe.sel].clear();
                }
                pe.vals[pe.sel].push(if c == 'E' { 'e' } else { c });
                pe.fresh = false;
            }
            Key::Minus | Key::Plus => {
                if pe.fresh {
                    pe.vals[pe.sel].clear();
                }
                pe.vals[pe.sel].push(if k == Key::Minus { '-' } else { '+' });
                pe.fresh = false;
            }
            _ => {}
        }
        Resp::redraw()
    }

    /// a click into the parameter dialog: fields, "standard" buttons, all standard, apply, cancel
    fn param_click(&mut self, x: i32, y: i32) -> Resp {
        let Some(pe) = self.param_edit.as_ref() else { return Resp::none() };
        let hit = pe.hits.iter().find(|h| x >= h.0 && x < h.2 && y >= h.1 && y < h.3).map(|h| h.4);
        match hit {
            Some(a) => self.param_action(a),
            None => Resp::none(),
        }
    }

    fn param_action(&mut self, a: PAct) -> Resp {
        let Some(pe) = self.param_edit.as_mut() else { return Resp::none() };
        match a {
            PAct::Field(i) => {
                pe.sel = i;
                pe.fresh = true;
            }
            PAct::Std(10) => {
                if let Some((_, ce, _, _)) = pe.c0est {
                    pe.vals[10] = crate::rser::fmt_g((ce * 1e6).round() / 1e6);
                    pe.sel = 10;
                    pe.fresh = true;
                    pe.err = None;
                }
            }
            PAct::Std(i) if i >= 7 => {
                let Some(d) = self.doc.clone() else { return Resp::none() };
                let (av, cc) = Self::present_avc(&d, pe.member);
                pe.vals[i] = crate::rser::fmt_g([av[0], av[1], cc][i - 7]);
                pe.sel = i;
                pe.fresh = true;
                pe.err = None;
            }
            PAct::Std(i) => {
                pe.vals[i] = crate::rser::fmt_g(Self::param_standard(i));
                pe.sel = i;
                pe.fresh = true;
                pe.err = None;
            }
            PAct::AllStd => {
                for i in 0..7 {
                    pe.vals[i] = crate::rser::fmt_g(Self::param_standard(i));
                }
                pe.fresh = true;
                pe.err = None;
            }
            PAct::Cancel => {
                self.param_edit = None;
                self.message = Some("parameters unchanged".into());
            }
            PAct::Apply => {
                let mut v = [0.0f64; 11];
                for (i, t) in pe.vals.iter().enumerate() {
                    if i == 9 && t.trim().is_empty() {
                        v[i] = f64::NAN;
                        continue;
                    }
                    match t.trim().parse::<f64>() {
                        Ok(x) if x.is_finite() => v[i] = x,
                        _ => {
                            pe.err = Some(format!("{}: \"{}\" is not a number", PARAM_FIELDS[i].0, t));
                            pe.sel = i;
                            return Resp::redraw();
                        }
                    }
                }
                let Some(d) = self.doc.clone() else { return Resp::none() };
                let j = pe.member;
                // the targets first (they do not change the energies), then the parameters
                let (av, _) = Self::present_avc(&d, j);
                let tnew = [v[7], v[8]];
                let cnew = if v[9].is_nan() { None } else { Some(v[9]) };
                let tchanged = d.target(j).unwrap_or(av) != tnew || d.c_target(j) != cnew;
                let (d, tmsg) = if tchanged && j < d.n_shapes() {
                    match d.with_targets(j, tnew, cnew) {
                        Ok(nd) => (Arc::new(nd), format!("targets of member {}: A {} V {}{}", j + 1, crate::rser::fmt_g(tnew[0]), crate::rser::fmt_g(tnew[1]), cnew.map(|c| format!(" C {}", crate::rser::fmt_g(c))).unwrap_or_else(|| ", no C target".into()))),
                        Err(e) if e == "nothing changed" => (d, String::new()),
                        Err(e) => {
                            pe.err = Some(e);
                            return Resp::redraw();
                        }
                    }
                } else {
                    (d, String::new())
                };
                // C0 of the member (in place, monotonic check of the chain), then the parameters
                let mut tmsg = tmsg;
                if j < d.n_shapes() && v[10] != d.c0(j) {
                    let old = d.c0(j);
                    match d.set_c0(j, v[10]) {
                        Ok(note) => {
                            let t = format!("C0 {} \u{2192} {}{note}", crate::rser::fmt_g(old), crate::rser::fmt_g(v[10]));
                            tmsg = if tmsg.is_empty() { t } else { format!("{tmsg}; {t}") };
                        }
                        Err(e) => {
                            pe.err = Some(format!("C0: {e}"));
                            pe.sel = 10;
                            return Resp::redraw();
                        }
                    }
                }
                let pres = d.with_params([v[0], v[1], v[2], v[3]], [v[4], v[5], v[6]]);
                if let (Err(e), false) = (&pres, tmsg.is_empty()) {
                    if e == "nothing changed" {
                        let (sh, mn) = (self.shape, self.main);
                        self.swap_doc(d);
                        self.shape = sh;
                        self.main = mn;
                        self.param_edit = None;
                        self.message = Some(format!("{tmsg} \u{2013} V saves it"));
                        println!("{}", self.message.as_deref().unwrap_or(""));
                        self.refresh_trace();
                        return Resp { redraw: true, title: true, ..Default::default() };
                    }
                }
                match pres {
                    Ok(nd) => {
                        let refch = nd.ref_new && !d.ref_new || Doc::ref_coefs(&nd.set.as_ref().unwrap().aref) != d.set.as_ref().map(|s| Doc::ref_coefs(&s.aref)).unwrap_or_default();
                        let (sh, mn) = (self.shape, self.main);
                        self.swap_doc(Arc::new(nd));
                        self.shape = sh;
                        self.main = mn;
                        self.param_edit = None;
                        self.ref_cache_clear();
                        let note = self.doc.as_ref().and_then(|d| d.set.as_ref().ok().and_then(|s| s.info.notes.last().cloned())).unwrap_or_default();
                        self.message = Some(format!("{note}{} \u{2013} energies recomputed; V saves $par{}{}", if tmsg.is_empty() { String::new() } else { format!("; {tmsg}") }, if refch { " and $ref" } else { "" }, if tmsg.is_empty() { "" } else { " and $target" }));
                        println!("{}", self.message.as_deref().unwrap_or(""));
                        self.start_prefetch();
                        self.ensure_grad();
                        self.refresh_trace();
                        return Resp { redraw: true, title: true, ..Default::default() };
                    }
                    Err(e) if e == "nothing changed" => {
                        self.param_edit = None;
                        self.message = Some("parameters unchanged".into());
                    }
                    Err(e) => pe.err = Some(e),
                }
            }
        }
        Resp::redraw()
    }

    fn ref_cache_clear(&mut self) {
        self.scatter_cache = None;
        self.spectrum_cache = None;
    }

    fn run_string(&mut self, new: bool, iters: usize) -> Resp {
        self.run_string_mode(if new { 1 } else { 0 }, iters)
    }

    /// Ctrl+H: one level of the hierarchical string: a new member between every two neighbours (spline midpoints),
    /// then `k` string iterations; k is the typed count and required (e.g. 50 Ctrl+H)
    fn run_hstep(&mut self, k: Option<usize>) -> Resp {
        match k {
            Some(k) if k > 0 => self.run_string_mode(2, k),
            _ => {
                self.message = Some("Ctrl+H: type the number of string iterations first, e.g. 50 Ctrl+H (one level: a new member between every two members, then 50 iterations)".into());
                Resp::redraw()
            }
        }
    }

    /// Shift+Ctrl+F: a chain without SEN reference ($ref NULL, Ws = 0 as in MemRBC.CUDA) gets the standard one;
    /// the current member stays selected
    fn insert_reference(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        match doc.with_standard_ref() {
            Ok(d) => {
                let (sh, mn) = (self.shape, self.main);
                self.swap_doc(Arc::new(d));
                self.shape = sh;
                self.main = mn;
                self.message = Some("standard SEN reference inserted (ellipsoid of ARef_standard(), Lref = 1): energies now include Ws \u{2013} V saves it in $ref".into());
                self.start_prefetch();
                self.ensure_grad();
            }
            Err(e) => self.message = Some(format!("SEN reference: {e}")),
        }
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// one step of the Ctrl+U rotation mode: the parameter sphere of the current member (or all members) is rotated
    /// by `deg` about the parameter axis `axis`; the message gives the net rotation and Ws / E
    fn uv_step(&mut self, axis: usize, deg: f64, all: bool) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        if self.shape >= d.n_shapes() && all {
            return Resp::none();
        }
        let r = crate::param_rotation(axis, deg);
        let ws0 = d.view(self.shape).map(|v| v.energy.ws);
        let which: Vec<usize> = if all { (0..d.n_shapes()).collect() } else { vec![self.shape] };
        d.rotate_param(&which, &r, &format!("parameter rotation {:+.0}\u{b0} about {}", deg, ["x", "y", "z"][axis]));
        // net rotation of this mode (rotations act as X'(p) = X(R p): the new one is applied after the earlier ones)
        let n = self.uv_net;
        let mut net = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                net[i][j] = (0..3).map(|k| n[i][k] * r[k][j]).sum();
            }
        }
        self.uv_net = net;
        let tr = (net[0][0] + net[1][1] + net[2][2] - 1.0) / 2.0;
        let ang = tr.clamp(-1.0, 1.0).acos().to_degrees();
        let ax = [net[2][1] - net[1][2], net[0][2] - net[2][0], net[1][0] - net[0][1]];
        let an = (ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]).sqrt().max(1e-300);
        let v = d.view(self.shape);
        self.trace_cache = None;
        self.tracks_cache = None;
        self.tiptrace_cache = None;
        self.scatter_cache = None;
        self.pending.clear();
        self.start_prefetch();
        self.ensure_grad();
        self.refresh_trace();
        self.message = Some(format!(
            "rotation mode: {} {}{:+.0}\u{b0} about the parameter {} axis; net {:.1}\u{b0} about ({:.2}, {:.2}, {:.2}); Ws {} \u{2192} {} aJ, E {} aJ   (Esc: off)",
            if all { format!("all {} members", which.len()) } else { d.shape_label(self.shape) },
            "",
            deg,
            ["x", "y", "z"][axis],
            ang,
            ax[0] / an,
            ax[1] / an,
            ax[2] / an,
            ws0.map_or("?".into(), |x| format!("{x:.6}")),
            v.as_ref().map_or("?".into(), |v| format!("{:.6}", v.energy.ws)),
            v.as_ref().map_or("?".into(), |v| format!("{:.9}", v.energy.e))
        ));
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// show another document (a new or refined string): caches reset, first member selected
    fn swap_doc(&mut self, d: Arc<Doc>) {
        if let Some(c) = self.prefetch.take() {
            c.store(true, Ordering::Relaxed);
        }
        self.doc = Some(d.clone());
        self.pending.clear();
        self.trace_cache = None;
        self.tips_cache.clear();
        self.tracks_cache = None;
        self.scatter_cache = None;
        self.playing = false;
        // never wait for a running string (its state is outside the document while it iterates)
        self.string_cache = d.string_run.try_lock().ok().and_then(|g| g.as_ref().map(|r| r.result.clone()));
        self.shape = 0;
        self.main = 0;
    }

    /// mode 0: continue the string, 1: new string from the end members, 2: refine (Ctrl+H), then `iters` iterations
    fn run_string_mode(&mut self, mode: u8, iters: usize) -> Resp {
        let new = mode != 0;
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        let n0 = doc.n_shapes();
        let doc = if new {
            match if mode == 2 { doc.refine_string() } else { doc.new_string(crate::string::string_images()) } {
                Ok(d) => {
                    let d = Arc::new(d);
                    self.swap_doc(d.clone());
                    d
                }
                Err(e) => {
                    self.message = Some(format!("cannot {}: {e}", if mode == 2 { "refine the string" } else { "set up a string" }));
                    return Resp::redraw();
                }
            }
        } else {
            doc
        };
        self.prefer_profile = true;
        self.show_profile = true;
        self.min_busy = true;
        self.min_job = None;
        self.min_cancel.store(false, Ordering::Relaxed);
        self.message = Some(format!(
            "{}string: {iters} iterations on {} images (Esc: stop after the current iteration)",
            if mode == 2 { format!("refined: {n0} \u{2192} {} members (spline midpoints); ", doc.n_shapes()) } else { String::new() },
            doc.n_shapes()
        ));
        *self.min_status.lock().unwrap() = Some("string: starting ...".into());
        let status = self.min_status.clone();
        let cancel = self.min_cancel.clone();
        let live = self.string_live.clone();
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let t0 = std::time::Instant::now();
            let progress = |t: &str| {
                *status.lock().unwrap() = Some(format!("{t}, {:.0} s", t0.elapsed().as_secs_f64()));
                if let Some(f) = &nf {
                    f(Notify::Status);
                }
            };
            let after = |r: &crate::string::StringResult| {
                let emax = r.e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let gmax = r.gperp.iter().copied().fold(0.0, f64::max);
                let barrier = emax - r.e[0].max(*r.e.last().unwrap_or(&r.e[0]));
                println!(
                    "{}: string iteration {}  max E {:.6} aJ  barrier {:.6} aJ = {:.2} kT  max|g_perp| {:.3e}  dB {:.1e} kT  dE rms {:.1e} kT{}{}",
                    doc.name,
                    r.iterations,
                    emax,
                    barrier,
                    barrier / crate::string::kt_aj(),
                    gmax,
                    r.d_barrier / crate::string::kt_aj(),
                    r.de_rms / crate::string::kt_aj(),
                    r.climb.map(|c| format!("  climbing image {} |Gp| {:.2e}", c + 1, r.g_climb)).unwrap_or_default(),
                    if r.converged { "  CONVERGED" } else { "" }
                );
                *live.lock().unwrap() = Some(r.clone());
                if let Some(f) = &nf {
                    f(Notify::Status);
                }
            };
            let stop = || cancel.load(Ordering::Relaxed);
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.run_string(iters, None, &crate::string::StringTol::default(), &progress, &after, &stop)));
            *status.lock().unwrap() = match r {
                Ok(Ok(_)) => None,
                Ok(Err(e)) => Some(format!("string: {e}")),
                Err(_) => Some("string: internal error".into()),
            };
            if let Some(f) = &nf {
                f(Notify::MinDone(usize::MAX));
            }
        });
        Resp { redraw: true, title: true, ..Default::default() }
    }

    /// the C0 terms of the Helfrich energy of member j, −K_b C0 C + 1/2 K_b C0² A (aJ), with A and C of the
    /// member (A: its Area target before the area is computed; C: `c` if given, e.g. from a string result)
    fn c0_terms(d: &Doc, j: usize, c: Option<f64>) -> f64 {
        let Ok(s) = &d.set else { return 0.0 };
        let v = d.cached_view(j);
        let a = v.as_ref().map(|v| v.energy.area).or_else(|| s.targets.get(j).copied().flatten().map(|t| t[0])).unwrap_or(140.0);
        let curv = c.filter(|c| c.is_finite()).or_else(|| v.map(|v| v.energy.curv)).unwrap_or(0.0);
        d.c0_terms(j, a, curv)
    }

    /// x values of the members for the plot panel (NaN where not known yet), the axis label and whether the values
    /// are member numbers
    fn axis_values(&self, d: &Doc, n: usize, sr: Option<&crate::string::StringResult>) -> (Vec<f64>, &'static str, bool) {
        let member = || ((1..=n).map(|j| j as f64).collect::<Vec<f64>>(), "member (C0 constant)", true);
        match self.xaxis {
            1 => match sr.filter(|r| r.s.len() == n).map(|r| r.s.clone()).or_else(|| d.member_arclength()) {
                Some(s) => (s, "normalised arc length s", false),
                None => member(),
            },
            2 => {
                let c: Vec<f64> = (0..n).map(|j| d.cached_view(j).map(|v| v.energy.curv).or_else(|| sr.and_then(|r| r.c.get(j).copied())).unwrap_or(f64::NAN)).collect();
                (c, "integrated curvature C", false)
            }
            _ => {
                let c0: Vec<f64> = (0..n).map(|j| d.c0(j)).collect();
                let (lo, hi) = c0.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
                if hi - lo > 1e-12 * hi.abs().max(1.0) { (c0, "C0", false) } else { member() }
            }
        }
    }

    /// Ctrl+B: position of each member between the two ends along the current x axis (0 .. 1), for the linear
    /// baseline; the member fraction where the x values are not usable (constant C0, unknown C)
    fn baseline_fracs(&self, d: &Doc, n: usize, sr: Option<&crate::string::StringResult>) -> Vec<f64> {
        let (x, _, member) = self.axis_values(d, n, sr);
        let fr = |j: usize| j as f64 / (n - 1).max(1) as f64;
        let ok = !member && n >= 2 && x[0].is_finite() && x[n - 1].is_finite() && (x[n - 1] - x[0]).abs() > 1e-12 * x[0].abs().max(1.0);
        (0..n).map(|j| if ok && x[j].is_finite() { (x[j] - x[0]) / (x[n - 1] - x[0]) } else { fr(j) }).collect()
    }

    /// energy profile of the string over the normalised arc length (instead of the chain plot over C0)
    fn draw_string_profile(&mut self, g: &mut Image, d: &Doc, r: &crate::string::StringResult, rect: (i32, i32, i32, i32), fh: i32, dark: bool) {
        let n = r.e.len();
        let (rx, ry, rw, rh) = rect;
        let (fg, grid, line_c, accent) = if dark { (0xF0F0F0u32, 0x404048u32, 0x90C0FFu32, 0xFF7050u32) } else { (0x202020u32, 0xD8D8DCu32, 0x305090u32, 0xD03020u32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        let x0 = rx + 80;
        let x1 = rx + rw - 52;
        let y0 = ry + 3 * fh + 40;
        let y1 = ry + rh - (3 * fh + 14);
        if x1 - x0 < 40 || y1 - y0 < 30 || n < 2 {
            return;
        }
        self.profile = Some((x0, y0, x1, y1));
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        }
        let (mut lo, mut hi) = r.e.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        if !(hi - lo > 1e-12) {
            lo -= 0.5;
            hi += 0.5;
        }
        let pad = 0.06 * (hi - lo);
        let (lo, hi) = (lo - pad, hi + pad);
        // x axis (Shift+X): arc length s, C0 or C
        let mode = self.xaxis;
        let (xv, xlabel, ints) = if mode == 1 { (r.s.clone(), "normalised arc length s", false) } else { self.axis_values(d, n, Some(r)) };
        let (xlo, xhi) = xv.iter().filter(|v| v.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        let (xlo, xhi) = if xhi > xlo { (xlo, xhi) } else { (xlo - 0.5, xlo + 0.5) };
        let u: Vec<f64> = xv.iter().map(|&v| (v - xlo) / (xhi - xlo)).collect();
        let px = |s: f64| x0 + ((x1 - x0) as f64 * s.clamp(0.0, 1.0)).round() as i32;
        let py = |v: f64| y1 - ((y1 - y0) as f64 * (v - lo) / (hi - lo)).round() as i32;
        for k in 0..=4 {
            let v = lo + (hi - lo) * k as f64 / 4.0;
            let y = py(v);
            for x in x0..=x1 {
                put(g, x, y, grid);
            }
            text(g, x0 - 6, y - fh / 2 + 1, &crate::rser::fmt_g((v * 1e4).round() / 1e4), ssize, FontKind::Normal, fg, Align::Right);
        }
        for k in 0..=4 {
            let x = px(k as f64 / 4.0);
            let t = xlo + (xhi - xlo) * k as f64 / 4.0;
            let l = if ints { format!("{}", t.round() as i64) } else { crate::rser::fmt_g((t * 1e4).round() / 1e4) };
            text(g, x, y1 + 6, &l, ssize, FontKind::Normal, fg, Align::Center);
        }
        text(g, (x0 + x1) / 2, y1 + fh + 10, &format!("{xlabel}  (Shift+X: axis)"), ssize, FontKind::Normal, fg, Align::Center);
        self.profile_x = u.iter().map(|&s| if s.is_finite() { px(s) } else { -10000 }).collect();
        let mut last: Option<(i32, i32)> = None;
        for j in 0..n {
            if !u[j].is_finite() {
                last = None;
                continue;
            }
            let p = (px(u[j]), py(r.e[j]));
            if let Some(q) = last {
                line(g, q.0, q.1, p.0, p.1, line_c, true);
            }
            last = Some(p);
        }
        for j in 0..n {
            if !u[j].is_finite() {
                continue;
            }
            let p = (px(u[j]), py(r.e[j]));
            let c = if r.climb == Some(j) { 0xE08000 } else { line_c };
            disc(g, p.0, p.1, if r.climb == Some(j) { 5 } else { 3 }, c);
        }
        if self.shape < n && u[self.shape].is_finite() {
            let p = (px(u[self.shape]), py(r.e[self.shape]));
            disc(g, p.0, p.1, 6, accent);
            let mut y = y0;
            while y < y1 {
                put(g, p.0, y, accent);
                y += 3;
            }
        }
        let emax = r.e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let jm = r.e.iter().position(|&v| v == emax).unwrap_or(0);
        let barrier = emax - r.e[0].max(r.e[n - 1]);
        let gmax = r.gperp.iter().copied().fold(0.0, f64::max);
        text(g, rx + 14, ry + 8, &format!("string: {} (aJ), {} images, iteration {}{}", if self.baseline { "baseline energy (no clear physical interpretation)" } else if self.minus_c0sq { "E without C0 terms" } else { "E" }, n, r.iterations, if r.converged { ", converged" } else { "" }), fsize, FontKind::Normal, fg, Align::Left);
        let kt = crate::string::kt_aj();
        if r.iterations > 0 && r.d_barrier.is_finite() {
            text(
                g,
                rx + 14,
                ry + rh - fh - 8,
                &format!("per iteration: barrier {:.1e} kT, profile {:.1e} kT rms{}", r.d_barrier / kt, r.de_rms / kt, if r.g_climb.is_finite() { format!(", |Gp| climbing {:.1e}", r.g_climb) } else { String::new() }),
                ssize,
                FontKind::Normal,
                if dark { 0xB0B0B0 } else { 0x606060 },
                Align::Left,
            );
        }
        text(g, rx + 14, ry + 8 + fh + 5, &format!("barrier {:.6} aJ = {:.2} kT (T = {} K) at image {} (s = {:.3}){}  \u{b7}  max|g\u{22a5}| {:.2e}  \u{b7}  Ctrl+Shift+K: continue", barrier, barrier / kt, crate::rser::fmt_g(crate::string::temperature()), jm + 1, r.s[jm], if r.climb.is_some() { ", climbing (orange)" } else { "" }, gmax), ssize, FontKind::Normal, fg, Align::Left);
        // right axis: energy above the lower end in kT
        let e_ref = r.e[0].min(r.e[n - 1]);
        for k in 0..=4 {
            let v = lo + (hi - lo) * k as f64 / 4.0;
            text(g, x1 + 4, py(v) - fh / 2 + 1, &format!("{:.1}", (v - e_ref) / kt), ssize, FontKind::Normal, fg, Align::Left);
        }
        text(g, x1 + 4, y0 - fh - 6, "kT", ssize, FontKind::Normal, fg, Align::Left);
        if self.shape < n {
            text(g, rx + 14, ry + 8 + 2 * (fh + 5), &format!("image {} : s = {:.3}  E = {} aJ  C = {:.4}", self.shape + 1, r.s[self.shape], crate::rser::fmt_sig(r.e[self.shape], 12), r.c[self.shape]), fsize, FontKind::Normal, accent, Align::Left);
        }
    }

    /// members of a forward and backward sweep over the chain: 1 .. N, then N-1 .. 2 (the GIF loops back to 1)
    fn sweep(n: usize) -> Vec<usize> {
        if n < 2 {
            return Vec::new();
        }
        (0..n).chain((1..n - 1).rev()).collect()
    }

    /// file name of the GIF: <file>[-tag]-sweep[-plot].gif (-2, -3, ... if it exists)
    fn gif_path(&self, d: &Doc, with_plot: bool) -> PathBuf {
        let base = d.tagged_path(&self.path.clone().unwrap_or_else(|| PathBuf::from(&d.name)));
        let stem = base.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "chain".into());
        let suffix = match self.traj_member {
            Some(m) => format!("langevin-member{}{}", m + 1, if with_plot { "-plot" } else { "" }),
            None => (if with_plot { "sweep-plot" } else { "sweep" }).to_string(),
        };
        let mut out = base.with_file_name(format!("{stem}-{suffix}.gif"));
        let mut k = 2;
        while out.exists() {
            out = base.with_file_name(format!("{stem}-{suffix}-{k}.gif"));
            k += 1;
        }
        out
    }

    /// Ctrl+L (3D only) / Ctrl+Shift+L (3D and plot): show the sweep of the GIF in the window, frame by frame at
    /// the GIF's speed, without writing anything; Esc stops
    /// frames of Ctrl+L / Ctrl+M: the recorded trajectory of the current member (Langevin snapshots, $LCh) when
    /// the Langevin plot is shown or a trajectory snapshot is selected; otherwise the sweep over the members
    fn frame_seq(&mut self, d: &Doc, maxf: usize) -> (Vec<usize>, Option<usize>) {
        // also a single member (no member sweep possible) with a recorded trajectory
        if self.show_langevin || self.shape >= d.n_shapes() || d.n_shapes() < 2 {
            let tr = d.trajectory(self.shape);
            if tr.len() >= 2 {
                let all: Vec<usize> = tr.iter().map(|x| x.0).collect();
                // long trajectories: condensed to frames of significant shape change
                if all.len() > maxf {
                    let (kept, th) = d.condense_trajectory(&all, maxf);
                    println!("trajectory condensed: {} \u{2192} {} frames (shape change between frames \u{2265} {:.3e} in the W metric, rigid rotations removed; a typed count sets the number, e.g. 300 Ctrl+M)", all.len(), kept.len(), th);
                    self.message = Some(format!("{} \u{2192} {} frames (shape change \u{2265} {:.3})", all.len(), kept.len(), th));
                    return (kept, d.member_of(self.shape));
                }
                return (all, d.member_of(self.shape));
            }
        }
        (Self::sweep(d.n_shapes()), None)
    }

    fn start_dry(&mut self, with_plot: bool, maxf: usize) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        let (seq, traj) = self.frame_seq(&d, maxf);
        if seq.is_empty() || self.min_busy {
            self.message = Some(if self.min_busy { "a minimisation step is still running".into() } else { "a sweep needs a chain of at least 2 members, or a recorded trajectory (Langevin)".into() });
            return Resp::redraw();
        }
        self.traj_member = traj;
        let saved = (self.shape, self.main, self.show_profile);
        self.playing = false;
        if traj.is_none() {
            self.message = None;
        }
        if !with_plot {
            self.show_profile = false;
        }
        println!("dry run of the GIF {}: {} frames ({} ms each){} \u{2013} Ctrl+{}M writes {}", if traj.is_some() { "trajectory" } else { "sweep" }, seq.len(), PLAY_MS, if with_plot { ", with the plot" } else { ", 3D only" }, if with_plot { "Shift+" } else { "" }, self.gif_path(&d, with_plot).display());
        self.shape = seq[0];
        self.main = self.shape;
        self.sweeping = true;
        self.dry = Some((seq, 0, saved));
        Resp { redraw: true, title: true, ..Default::default() }
    }

    fn end_dry(&mut self, saved: (usize, usize, bool), frames: usize) {
        self.sweeping = false;
        self.traj_member = None;
        self.shape = saved.0;
        self.main = saved.1;
        self.show_profile = saved.2;
        self.message = Some(format!("dry run done ({frames} frames) \u{2013} Ctrl+M writes the GIF (3D), Ctrl+Shift+M with the plot"));
    }

    /// Ctrl+M (3D only) / Ctrl+Shift+M (3D and plot): an animated GIF of the forward and backward sweep over the
    /// chain, rendered as the window shows it now (size, rotation, colouring, info panel, scatter plot, ...);
    /// the frames are encoded in the background
    fn make_gif(&mut self, with_plot: bool, maxf: usize) -> Resp {
        let Some(d) = self.doc.clone() else { return Resp::none() };
        let n = d.n_shapes();
        let (seq, traj) = self.frame_seq(&d, maxf);
        if seq.is_empty() || self.min_busy {
            self.message = Some(if self.min_busy { "a minimisation step is still running".into() } else { "a sweep needs a chain of at least 2 members, or a recorded trajectory (Langevin)".into() });
            return Resp::redraw();
        }
        self.traj_member = traj;
        let out = self.gif_path(&d, with_plot);
        // the members first (the plot shows every member); the frames are computed batch by batch below
        let prepare = |todo: &[usize]| {
            let next = std::sync::atomic::AtomicUsize::new(0);
            let nt = crate::geom::total_threads().max(1).min(todo.len().max(1));
            let work = || {
                crate::geom::serial(|| loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&j) = todo.get(i) else { break };
                    d.view(j);
                })
            };
            std::thread::scope(|sc| {
                for _ in 1..nt {
                    sc.spawn(&work);
                }
                work();
            });
        };
        prepare(&(0..n).collect::<Vec<usize>>());
        let saved = (self.shape, self.main, self.show_profile, self.message.take(), self.playing);
        self.playing = false;
        if !with_plot {
            self.show_profile = false;
        }
        let (w, h) = (self.last_size.0.max(64), self.last_size.1.max(64));
        let mut frames: Vec<Vec<u32>> = Vec::with_capacity(seq.len());
        self.sweeping = true;
        // frames in batches: computed side by side, rendered, and the computed data of trajectory snapshots dropped
        // again (a long trajectory at high L would otherwise keep every frame's mesh in memory)
        let batch = 2 * crate::geom::total_threads().max(1);
        for part in seq.chunks(batch) {
            prepare(part);
            for &j in part {
                self.shape = j;
                self.main = j;
                frames.push(self.paint(w, h).px);
            }
            if traj.is_some() {
                for &j in part {
                    if j >= n && !d.is_edited(j) {
                        d.set_coef(j, None);
                    }
                }
            }
        }
        self.sweeping = false;
        self.traj_member = None;
        self.shape = saved.0;
        self.main = saved.1;
        self.show_profile = saved.2;
        self.playing = saved.4;
        self.message = Some(format!("writing {} ({} frames, {w} x {h}) ...", out.display(), frames.len()));
        println!("{}", self.message.as_deref().unwrap_or(""));
        let done = self.gif_done.clone();
        let nf = self.notifier.clone();
        let guard = BusyGuard::new();
        std::thread::spawn(move || {
            let _guard = guard;
            let nfr = frames.len();
            let r = write_gif(&out, frames, w, h, (PLAY_MS / 10) as u16);
            *done.lock().unwrap() = Some(match r {
                Ok(bytes) => format!("saved {} ({} frames, {:.1} MB)", out.display(), nfr, bytes as f64 / 1e6),
                Err(e) => format!("cannot write {}: {e}", out.display()),
            });
            if let Some(f) = &nf {
                f(Notify::Status);
            }
        });
        Resp::redraw()
    }

    /// the area estimate shown (Ctrl+S / Ctrl+R) for the current shape
    fn cur_regions(&self, d: &Doc) -> Option<Arc<crate::regions::Regions>> {
        match self.region_mode {
            1 => d.regions(self.shape),
            2 => d.regions_tips(self.shape),
            _ => None,
        }
    }

    /// Ctrl+S (mode 1) / Ctrl+R (mode 2): show / hide the area estimate; switching between the two methods
    fn toggle_regions(&mut self, mode: u8) -> Resp {
        self.region_mode = if self.region_mode == mode { 0 } else { mode };
        if let Some(d) = self.doc.clone() {
            if let Some(r) = self.cur_regions(&d) {
                println!("{}: {}", d.shape_label(self.shape), regions_line(&r, self.region_mode));
                if !r.info.is_empty() && self.region_mode == 2 {
                    println!("  {}", r.info);
                }
            }
        }
        Resp::redraw()
    }

    /// W: write the current member alone as a one-member chain (with its recorded tracks and minimisation
    /// history) to `<file>-member-<k>.qs2`
    fn save_member(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        if self.min_busy {
            self.message = Some("a minimisation step is still running".into());
            return Resp::redraw();
        }
        let base = self.path.clone().unwrap_or_else(|| PathBuf::from(&doc.name));
        self.message = Some(match doc.save_member(self.shape, &base) {
            Ok(out) => format!("saved member {} / {} as {}", self.shape + 1, doc.n_shapes(), out.display()),
            Err(e) => format!("not saved: {e}"),
        });
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp::redraw()
    }

    /// write the current coefficients of the shape as .rds (matrix [K, 3], attribute C0) next to the file
    fn export_coef(&mut self) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        let Some(a) = doc.coef(self.shape) else { return Resp::none() };
        let base = self.path.clone().unwrap_or_else(|| PathBuf::from(&doc.name));
        let stem = base.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
        let k = self.trace_cache.as_ref().map(|t| t.1.len().saturating_sub(1)).unwrap_or(0);
        let out = base.with_file_name(format!("{stem}_shape{}_step{k}.rds", self.shape + 1));
        let comment = format!("MemRBCV viewer: {} of {}, {} minimisation steps", doc.shape_label(self.shape), doc.name, k);
        self.message = Some(match crate::rser::write_coef_rds(&out, &a, a.len() / 3, doc.c0(self.shape), &comment) {
            Ok(_) => format!("saved {}", out.display()),
            Err(e) => format!("cannot save {}: {e}", out.display()),
        });
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp::redraw()
    }

    /// write the current shape as a Wavefront .obj mesh: `<file>_shape<k>_fib.obj` (Fibonacci grid) or `_gls.obj`
    fn save_obj(&mut self, fib: bool) -> Resp {
        let Some(doc) = self.doc.clone() else { return Resp::none() };
        let base = self.path.clone().unwrap_or_else(|| PathBuf::from(&doc.name));
        let stem = base.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
        let out = base.with_file_name(format!("{stem}_shape{}_{}.obj", self.shape + 1, if fib { "fib" } else { "gls" }));
        self.message = Some(match doc.obj_mesh(self.shape, fib) {
            Ok((text, desc)) => match std::fs::write(&out, text) {
                Ok(_) => format!("saved {} ({desc})", out.display()),
                Err(e) => format!("cannot save {}: {e}", out.display()),
            },
            Err(e) => format!("no .obj: {e}"),
        });
        println!("{}", self.message.as_deref().unwrap_or(""));
        Resp::redraw()
    }

    fn save_png(&mut self) -> Resp {
        let (Some(doc), Some(p)) = (self.doc.clone(), self.path.clone()) else { return Resp::none() };
        let (w, h) = (self.last_size.0.max(64), self.last_size.1.max(64));
        let r = self.radius as f64;
        if let Some((img, _)) = doc.render_ex(self.shape, self.field, w, h, self.rot, self.zoom, self.pan, self.bg, Some(self.radius), true, self.section.map(|f| f * r), &[]) {
            let out = p.with_file_name(format!("{}_shape{}.png", p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default(), self.shape + 1));
            self.message = Some(match std::fs::write(&out, crate::render::png_bytes(&img)) {
                Ok(_) => format!("saved {}", out.display()),
                Err(e) => format!("cannot save {}: {e}", out.display()),
            });
            println!("{}", self.message.as_deref().unwrap_or(""));
        }
        Resp::redraw()
    }

    /// object information, current shape row and structure (clipboard)
    pub fn full_info(&self) -> String {
        match &self.doc {
            Some(d) => {
                let mut t = d.info_text();
                if d.n_shapes() > 0 {
                    t += "\n";
                    t += &Doc::table_header();
                    t += "\n";
                    if let Some(r) = d.table_row(self.shape, false) {
                        t += &r;
                        t += "\n";
                    }
                }
                t += "\nStructure:\n";
                t += d.structure_depth(3);
                t
            }
            None => self.error.clone().unwrap_or_default(),
        }
    }

    // ---- input ----------------------------------------------------------------------------------------

    pub fn mouse_down(&mut self, b: Button, x: i32, y: i32, m: Mods) -> Resp {
        // the parameter dialog (Alt+E) takes the clicks while open
        if self.param_edit.is_some() {
            return if b == Button::Left { self.param_click(x, y) } else { Resp::none() };
        }
        if b == Button::Left {
            if let Some((px0, py0, px1, py1)) = self.profile {
                if y >= py0 - 20 && y <= py1 + 20 && x >= px0 - 20 && x <= px1 + 20 {
                    self.scrub = true;
                    return self.profile_select(x);
                }
            }
        }
        let pan = b != Button::Left || m.shift;
        self.drag = Some((x, y, pan));
        Resp::none()
    }

    pub fn mouse_up(&mut self) -> Resp {
        self.drag = None;
        self.scrub = false;
        Resp::none()
    }

    pub fn double_click(&mut self) -> Resp {
        self.reset_view();
        Resp::redraw()
    }

    /// mouse moved; `left`, `middle`: buttons held
    pub fn mouse_move(&mut self, x: i32, y: i32, left: bool, middle: bool) -> Resp {
        if self.scrub {
            return self.profile_select(x);
        }
        let Some((x0, y0, pan)) = self.drag else { return Resp::none() };
        let (dx, dy) = ((x - x0) as f64, (y - y0) as f64);
        self.drag = Some((x, y, pan));
        if left && middle {
            // left + middle button: shift the cross-section plane in screen depth (drag up = deeper);
            // starts in front of the shape
            let r = (self.radius as f64).max(1e-9);
            let f = self.section.unwrap_or(1.05) + dy / (self.px_per_unit * r).max(1e-9);
            self.section = Some(f.clamp(-1.1, 1.1));
            return Resp::redraw();
        }
        if pan {
            self.pan.0 += dx;
            self.pan.1 += dy;
        } else {
            // trackball: horizontal drag about the screen y axis, vertical drag about the screen x axis
            self.rot = crate::render::rotate_screen(&self.rot, 1, dx * 0.5);
            self.rot = crate::render::rotate_screen(&self.rot, 0, dy * 0.5);
        }
        Resp::redraw()
    }

    /// wheel in notches (+1 = away from the user)
    pub fn wheel(&mut self, d: f64) -> Resp {
        if self.show_help {
            self.help_scroll = (self.help_scroll - (d * 60.0) as i32).max(0);
            return Resp::redraw();
        }
        self.zoom = (self.zoom * 1.12f64.powf(d)).clamp(0.05, 40.0);
        Resp::redraw()
    }

    pub fn key(&mut self, k: Key, m: Mods) -> Resp {
        // parameter dialog (Alt+E): takes all keys while open
        if self.param_edit.is_some() {
            return self.param_key(k);
        }
        // keyboard help (Alt+H): Alt+H / Esc close it, arrows and PgUp / PgDn / Home scroll; other keys act as usual
        if k == Key::Char('H') && m.alt && !m.ctrl {
            self.show_help = !self.show_help;
            self.help_scroll = 0;
            return Resp::redraw();
        }
        // mode display (Alt+N): Up / Down switch through the modes (ordered by eigenvalue)
        if !m.alt && !m.ctrl && matches!(k, Key::Up | Key::Down) && self.modes_ready() {
            if let Some(ms) = self.modes.as_mut() {
                let n = ms.result.lock().unwrap().as_ref().and_then(|r| r.as_ref().ok().map(|v| v.len())).unwrap_or(1);
                ms.idx = if k == Key::Down { (ms.idx + 1).min(n - 1) } else { ms.idx.saturating_sub(1) };
                ms.phase = 0.5 * std::f64::consts::PI;
            }
            return Resp::redraw();
        }
        if self.show_help {
            let step = (self.last_size.1 as i32 / 2).max(60);
            match k {
                Key::Escape => {
                    self.show_help = false;
                    return Resp::redraw();
                }
                Key::Down => self.help_scroll += 40,
                Key::Up => self.help_scroll -= 40,
                Key::PageDown | Key::Space => self.help_scroll += step,
                Key::PageUp => self.help_scroll -= step,
                Key::Home => self.help_scroll = 0,
                Key::End => self.help_scroll = i32::MAX / 2,
                _ => {
                    self.show_help = false;
                    return self.key(k, m);
                }
            }
            self.help_scroll = self.help_scroll.max(0);
            return Resp::redraw();
        }
        // repeat count: digits typed before s / S / n
        if let Key::Char(c) = k {
            if let Some(d) = c.to_digit(10).filter(|_| !m.ctrl) {
                let r = (self.repeat.unwrap_or(0) * 10 + d).min(9999);
                self.repeat = if r == 0 { None } else { Some(r) };
                return Resp::redraw();
            }
        }
        if let Key::Escape = k {
            if self.uv_mode {
                self.uv_mode = false;
                self.message = Some("rotation mode off (Ctrl+U on again)".into());
                return Resp::redraw();
            }
            if let Some((seq, _, saved)) = self.dry.take() {
                self.end_dry(saved, seq.len());
                return Resp { redraw: true, title: true, ..Default::default() };
            }
            if self.min_busy {
                self.min_cancel.store(true, Ordering::Relaxed);
                self.message = Some("stopping after the current step ...".into());
                return Resp::redraw();
            }
            if self.repeat.take().is_some() {
                return Resp::redraw();
            }
        }
        // Del must be pressed twice in a row
        let pd = self.pending_delete.take();
        if k == Key::Delete {
            return self.delete_member(pd);
        }
        if pd.is_some() {
            self.message = None;
        }
        let rep = self.repeat.take();
        self.rep_given = rep.is_some();
        let count = rep.unwrap_or(1);
        self.rep_last = count;
        let had_rep = rep.is_some();
        let r = self.key_inner(k, m, count);
        if had_rep { Resp { redraw: true, ..r } } else { r }
    }

    fn key_inner(&mut self, k: Key, m: Mods, count: u32) -> Resp {
        // Ctrl+U rotation mode: arrows / PgUp / PgDn rotate the parameter sphere in 5 degree steps (Shift: all members)
        if self.uv_mode && !m.ctrl && !m.alt {
            let step = match k {
                Key::Up => Some((1, 5.0)),
                Key::Down => Some((1, -5.0)),
                Key::Right => Some((2, 5.0)),
                Key::Left => Some((2, -5.0)),
                Key::PageUp => Some((0, 5.0)),
                Key::PageDown => Some((0, -5.0)),
                _ => None,
            };
            if let Some((axis, deg)) = step {
                return self.uv_step(axis, deg, m.shift);
            }
        }
        match k {
            // move the boundary between the 3D view and the plot panel
            Key::Left if m.ctrl => {
                self.plot_frac = (self.plot_frac + 0.04).min(0.8);
                self.show_profile = true;
                Resp::redraw()
            }
            Key::Right if m.ctrl => {
                self.plot_frac = (self.plot_frac - 0.04).max(0.12);
                Resp::redraw()
            }
            Key::Left if m.shift => self.step_la(-1),
            Key::Right if m.shift => self.step_la(1),
            // Alt+PageUp / Alt+PageDown: C target of the member +- 0.1 (Shift +- 0.01); the C constraint is on for it
            Key::PageUp | Key::PageDown if m.alt => {
                let step = if m.shift { 0.01 } else { 0.1 } * count as f64 * if k == Key::PageUp { 1.0 } else { -1.0 };
                self.step_c_target(step)
            }
            Key::Left | Key::PageUp => self.set_shape(self.main as isize - if self.shape >= self.n() { 0 } else { 1 }),
            Key::Right | Key::PageDown => self.set_shape(self.main as isize + if self.shape >= self.n() { 0 } else { 1 }),
            Key::Home => self.set_shape(0),
            Key::End => self.set_shape(self.n() as isize - 1),
            // Alt+Up / Alt+Down: C0 of the active member +- 0.1 (Shift: 0.01); a typed count multiplies the step
            Key::Up | Key::Down if m.alt => {
                let Some(d) = self.doc.clone() else { return Resp::none() };
                if self.min_busy {
                    self.message = Some("a minimisation step is still running".into());
                    return Resp::redraw();
                }
                let step = if m.shift { 0.01 } else { 0.1 } * count as f64 * if k == Key::Up { 1.0 } else { -1.0 };
                let j = self.shape;
                let old = d.c0(j);
                // round to the step grid (avoids 0.30000000000000004)
                let new = ((old + step) * 1e6).round() / 1e6;
                self.message = Some(match d.set_c0(j, new) {
                    Ok(note) => format!("{}: C0 {} \u{2192} {}{note} \u{2013} V saves it", d.shape_label(j), crate::rser::fmt_g(old), crate::rser::fmt_g(new)),
                    Err(e) => format!("C0 not changed: {e}"),
                });
                println!("{}", self.message.as_deref().unwrap_or(""));
                self.pending.clear();
                self.scatter_cache = None;
                self.start_prefetch();
                self.ensure_grad();
                self.refresh_trace();
                Resp { redraw: true, title: true, ..Default::default() }
            }
            Key::Up => {
                self.rot = crate::render::rotate_screen(&self.rot, 0, 5.0);
                Resp::redraw()
            }
            Key::Down => {
                self.rot = crate::render::rotate_screen(&self.rot, 0, -5.0);
                Resp::redraw()
            }
            Key::Space if !m.shift => {
                // toggle between the minimisation |Gp| plot and the chain energy plot
                self.prefer_profile = !self.prefer_profile;
                self.show_profile = true;
                Resp::redraw()
            }
            Key::Delete => Resp::none(),
            Key::Space => {
                if self.n() > 1 {
                    self.playing = !self.playing;
                }
                Resp::redraw()
            }
            Key::Plus => self.wheel(1.0),
            Key::Minus => self.wheel(-1.0),
            // Esc does not close the window (Ctrl+Q does)
            Key::Escape | Key::Enter | Key::Backspace | Key::Tab => Resp::none(),
            Key::Char(c) => match c {
                // Shift+Ctrl+F: insert the standard SEN reference into a chain without one
                'F' if m.alt && !m.ctrl => self.fit_params(m.shift),
                'F' if m.ctrl && m.shift => self.insert_reference(),
                // Ctrl+G: energies and minimisation on the other grid (Fibonacci <-> Gauss-Legendre)
                'G' if m.ctrl => {
                    let Some(d) = self.doc.clone() else { return Resp::none() };
                    if self.min_busy {
                        self.message = Some("a minimisation step is still running".into());
                        return Resp::redraw();
                    }
                    self.message = Some(match d.toggle_grid() {
                        Ok(info) => format!("energy grid: {} \u{2013} energies and |Gp| recomputed; the file keeps its own grid", info.split(", ").next().unwrap_or("")),
                        Err(e) => format!("grid: {e}"),
                    });
                    println!("{}", self.message.as_deref().unwrap_or(""));
                    self.pending.clear();
                    self.trace_cache = None;
                    self.start_prefetch();
                    self.ensure_grad();
                    Resp { redraw: true, title: true, ..Default::default() }
                }
                // Ctrl+D: gradient spectrum per degree l in the plot panel
                'D' if m.ctrl => {
                    self.show_spectrum = !self.show_spectrum;
                    // the numbers to the terminal (for comparisons of grids / steps)
                    if self.show_spectrum {
                        if let Some(d) = self.doc.clone() {
                            if let Some((sob, raw, gp)) = d.gradient_spectrum(self.shape) {
                                let grid = d.min_model().map(|m| m.info.split(", ").next().unwrap_or("").to_string()).unwrap_or_default();
                                println!("{}: gradient spectrum, |Gp| = {:.6e} ({grid})\n    l   Sobolev       unweighted", d.shape_label(self.shape), gp);
                                for l in 1..sob.len() {
                                    println!("{:>5}   {:<12.4e}  {:.4e}", l, sob[l], raw[l]);
                                }
                            }
                        }
                    }
                    Resp::redraw()
                }
                // Ctrl+F: show the SEN reference shape instead of the member
                'F' if m.ctrl => {
                    self.show_ref = !self.show_ref;
                    Resp::redraw()
                }
                'F' => {
                    self.field = self.field.next();
                    Resp::redraw()
                }
                'I' if m.alt => self.invert_member(!m.shift),
                'N' if m.alt => self.toggle_modes(m.shift),
                'A' if m.alt && self.modes.is_some() => {
                    if let Some(ms) = self.modes.as_mut() {
                        ms.arrows = !ms.arrows;
                    }
                    Resp::redraw()
                }
                'I' if m.shift => self.insert_frame(),
                'A' if !m.ctrl => self.extend_frame(m.shift, None),
                // Ctrl+Shift+A / Ctrl+A: copy of the last / first member with C0 + / - 0.05
                'A' => self.extend_frame(m.shift, Some(0.05)),
                'I' => {
                    self.show_info = !self.show_info;
                    Resp::redraw()
                }
                // Alt+C: C constraint of the minimisation: auto -> off -> on -> auto
                'C' if m.alt => {
                    let mode = crate::c_mode().next();
                    crate::set_c_mode(mode);
                    let changed = self.doc.as_ref().map(|d| d.apply_c_mode()).unwrap_or_default();
                    let cur = self.doc.as_ref().map_or(false, |d| d.fix_c(self.shape));
                    self.message = Some(format!(
                        "C constraint {}: {}; member {}: {}{}",
                        mode.name(),
                        match mode {
                            crate::CMode::Auto => "inner members of a chain with equal C0 (not strings)",
                            crate::CMode::On => "every member being minimised keeps its present C",
                            crate::CMode::Off => "Area and Volume only",
                        },
                        self.shape + 1,
                        if cur { "Area, Volume, C" } else { "Area, Volume" },
                        if changed.is_empty() { String::new() } else { format!(" (sessions changed: {})", changed.iter().map(|j| (j + 1).to_string()).collect::<Vec<_>>().join(", ")) }
                    ));
                    println!("{}", self.message.as_deref().unwrap_or(""));
                    self.refresh_trace();
                    Resp::redraw()
                }
                // Langevin / MALA: Ctrl+J run (count = steps, default 1000), Alt+J MALA <-> ULA, Shift+J plot on / off
                'J' if m.ctrl => self.run_langevin(if self.rep_given { count as usize } else { 1000 }),
                'J' if m.alt => {
                    self.lang_set.mala = !self.lang_set.mala;
                    self.message = Some(if self.lang_set.mala {
                        "Langevin: MALA (Metropolis test, exact sampling; default)   Ctrl+J runs, Alt+J: unadjusted".into()
                    } else {
                        "Langevin: unadjusted (ULA, every step taken; O(dt) bias)   Ctrl+J runs, Alt+J: MALA".into()
                    });
                    println!("{}", self.message.as_deref().unwrap_or(""));
                    Resp::redraw()
                }
                'J' if m.shift => {
                    self.show_langevin = !self.show_langevin && self.lang_hist.lock().unwrap().is_some();
                    if self.show_langevin {
                        self.show_profile = true;
                    }
                    Resp::redraw()
                }
                // Alt+P: mixed precision of the minimisers (float32 basis tables, float64 sums) on / off
                'P' if m.alt => {
                    let on = !crate::geom::precision_mixed();
                    crate::geom::set_precision_mixed(on, None);
                    self.message = Some(precision_line());
                    println!("{}", self.message.as_deref().unwrap_or(""));
                    Resp::redraw()
                }
                'P' if m.ctrl => {
                    self.scatter = !self.scatter;
                    Resp::redraw()
                }
                'P' if self.n() > 1 || self.trace_cache.is_some() => {
                    self.show_profile = !self.show_profile;
                    Resp::redraw()
                }
                'Q' if m.ctrl && self.top_level => Resp { close: true, ..Default::default() },
                'Q' if m.alt => {
                    self.tracks_frames = !self.tracks_frames;
                    self.show_tracks = true;
                    Resp::redraw()
                }
                'Q' => {
                    self.show_tracks = m.shift;
                    Resp::redraw()
                }
                'T' if m.ctrl => {
                    self.show_tip_trace = !self.show_tip_trace;
                    self.message = Some(if self.show_tip_trace { "tip traces (Ctrl+T): spicule tips linked across the members, from the lowest C0 up to the current member, in pink".into() } else { "tip traces off".into() });
                    Resp::redraw()
                }
                'T' => {
                    self.show_tips = !self.show_tips;
                    Resp::redraw()
                }
                'Z' if m.alt => {
                    self.show_axis = !self.show_axis;
                    Resp::redraw()
                }
                'Z' if m.ctrl => self.min_undo(),
                'E' if m.ctrl => self.export_coef(),
                'E' if m.alt => self.open_params(),
                'S' if m.ctrl && m.shift => self.save_png(),
                'S' if m.ctrl => self.toggle_regions(1),
                // Ctrl+K: new string from the end members; Ctrl+Shift+K: continue the string (count: iterations)
                // Ctrl+0 … Ctrl+4: Sobolev weights de novo (power 0, power 1, Hessian diagonal (Shift: per degree l),
                // physical, power 2)
                '0' if m.ctrl => self.run_weights(crate::minimize::Weights::Power(0.0)),
                '1' if m.ctrl => self.run_weights(crate::minimize::Weights::Power(1.0)),
                '2' if m.ctrl => self.run_weights(crate::minimize::Weights::Hessian { nprobe: 32, per_l: m.shift, floor: 1e-3, c0: Vec::new() }),
                '3' if m.ctrl => self.run_weights(crate::minimize::Weights::Physical { c: 1.0, c0: 1.0 }),
                '4' if m.ctrl => self.run_weights(crate::minimize::Weights::Power(2.0)),
                // Ctrl+H: hierarchical string, one level (typed count: iterations, required)
                'H' if m.ctrl => self.run_hstep(if self.rep_given { Some(count as usize) } else { None }),
                // Alt+K: string images along the full gradient instead of perpendicular to the path (and back)
                'K' if m.alt => {
                    let on = !crate::string::string_perp();
                    crate::string::set_string_perp(on);
                    self.message = Some(if on {
                        "string: images move perpendicular to the path (default; Alt+K: full gradient)".into()
                    } else {
                        "string: images move along the full projected gradient (simplified string method; the reparametrisation takes over the motion along the path); Alt+K: perpendicular again".into()
                    });
                    println!("{}", self.message.as_deref().unwrap_or(""));
                    Resp::redraw()
                }
                'K' if m.ctrl => self.run_string(!m.shift, if self.rep_given { count as usize } else { 200 }),
                'R' if m.ctrl => self.toggle_regions(2),
                'V' => self.save_object(),
                'W' if !m.ctrl => self.save_member(),
                'S' => self.run_min(if m.shift { 'S' } else { 's' }, count),
                // a typed count: the number of frames of a trajectory (default 200, see Doc::condense_trajectory)
                'M' if m.ctrl => self.make_gif(m.shift, if self.rep_given { count as usize } else { GIF_FRAMES }),
                'L' if m.ctrl => self.start_dry(m.shift, if self.rep_given { count as usize } else { GIF_FRAMES }),
                'N' if m.ctrl => {
                    self.minus_c0sq = !self.minus_c0sq;
                    Resp::redraw()
                }
                'B' if m.ctrl => {
                    self.baseline = !self.baseline;
                    self.message = Some(if self.baseline {
                        "baseline energy plot (Ctrl+B)".into()
                    } else {
                        "baseline energy plot off".into()
                    });
                    Resp::redraw()
                }
                'N' => self.run_min(if m.shift { 'N' } else { 'n' }, count),
                // Ctrl+U: rotation mode for the parameter sphere (reference poles vs shape), arrows / PgUp / PgDn
                'U' if m.ctrl => {
                    self.uv_mode = !self.uv_mode;
                    if self.uv_mode {
                        self.show_axis = true;
                        self.uv_net = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                        self.message = Some("rotation mode (Ctrl+U): \u{2191}\u{2193} about the parameter y-axis, \u{2190}\u{2192} about z, PgUp/PgDn about x, 5\u{b0} per press; Shift: all members; the reference stays; Esc / Ctrl+U: off".into());
                    } else {
                        self.message = Some("rotation mode off".into());
                    }
                    Resp::redraw()
                }
                'X' if m.shift => {
                    self.xaxis = (self.xaxis + 1) % 3;
                    Resp::redraw()
                }
                'X' => {
                    self.section = if self.section.is_some() { None } else { Some(0.0) };
                    Resp::redraw()
                }
                'E' => {
                    self.quantity = (self.quantity + 1) % QUANTITIES.len();
                    Resp::redraw()
                }
                'R' => {
                    self.reset_view();
                    Resp::redraw()
                }
                'C' => Resp { copy: Some(self.full_info()), ..Default::default() },
                // Alt+O: surface as .obj on a Fibonacci grid, Alt+Shift+O on the Gauss-Legendre grid
                'O' if m.alt => self.save_obj(!m.shift),
                'O' if self.top_level => Resp { open_dialog: true, ..Default::default() },
                _ => Resp::none(),
            },
        }
    }

    // ---- drawing ----------------------------------------------------------------------------------------

    /// draw the view into a w x h image
    pub fn paint(&mut self, w: usize, h: usize) -> Image {
        let (w, h) = (w.max(1), h.max(1));
        self.last_size = (w, h);
        let (wi, hi) = (w as i32, h as i32);
        let mut g = Image::new(w, h, [1.0; 3]);
        let dark = self.bg.map(|c| luminance(c) < 0.45).unwrap_or(false);
        let fg: u32 = if dark { 0xF0F0F0 } else { 0x202020 };
        let panel = if dark { 0x202020u32 } else { 0xFFFFFFu32 };
        let small = wi < 420 || hi < 320;
        let fh = if small { 13 } else { 15 };
        let fsize = fh as f32;
        let ssize = (fh - 3).max(11) as f32;

        let doc = self.doc.clone();
        let n = doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0);
        let has_trace = self.trace_cache.as_ref().map_or(false, |t| t.0 == self.shape && (t.1.len() > 1 || self.min_busy)) && !(self.prefer_profile && n > 1);
        // energy / trace plot next to the 3D view (wide windows) or below it (narrow, tall ones);
        // the |Gp| monitor is always shown while a minimisation runs
        let mode_job = self.modes.as_ref().map_or(false, |m| m.job.is_some());
        let plot_rect: Option<(i32, i32, i32, i32)> = if mode_job || self.show_spectrum || (self.show_langevin && self.show_profile) || ((self.show_profile || (self.min_busy && has_trace)) && (n > 1 || has_trace)) {
            if wi >= 520 && hi >= 220 {
                let pw = ((wi as f32 * self.plot_frac) as i32).clamp(160.min(wi - 160), (wi - 160).max(160));
                Some((wi - pw, 0, pw, hi))
            } else if hi >= 320 {
                let ph = ((hi as f32 * 0.36) as i32).clamp(150, 300);
                Some((0, hi - ph, wi, ph))
            } else {
                None
            }
        } else {
            None
        };
        let (vw, vh) = match plot_rect {
            Some((px, 0, _, _)) => (px, hi),
            Some((_, py, _, _)) => (wi, py),
            None => (wi, hi),
        };
        let bgc = self.bg.unwrap_or([0.96, 0.96, 0.97]);
        let rendered = doc.as_ref().and_then(|d| {
            if d.n_shapes() == 0 {
                return None;
            }
            if self.scatter {
                return Some((self.render_scatter(d, vw.max(1) as usize, vh.max(1) as usize, fh), None));
            }
            let v = d.view(self.shape)?;
            self.radius = self.radius.max(v.radius);
            // keep the shape clear of the info panel
            let (zoom, pan) = if self.show_info && vh > 260 {
                let est = (if vw < 560 { 6 } else { 9 }) as f64 * (fh + 3) as f64;
                (self.zoom * 0.9, (self.pan.0, self.pan.1 + 0.35 * est))
            } else {
                (self.zoom, self.pan)
            };
            let marks: Vec<[f32; 3]> = if self.show_tips { d.cached_spicules(self.shape).map(|sp| sp.tips.clone()).unwrap_or_default() } else { Vec::new() };
            let r = self.radius as f64;
            let usable = (vw.min(vh) as f64) * if vw > 200 { 0.42 } else { 0.46 };
            self.px_per_unit = usable / r.max(1e-9) * zoom;
            let mut lines: Vec<Vec<[f32; 3]>> = if self.show_tracks { self.track_lines(d).as_ref().clone() } else { Vec::new() };
            let mut line_cols: Vec<[f32; 3]> = vec![[0.05, 0.75, 0.15]; lines.len()];
            if self.show_tip_trace {
                let tt = self.tiptrace_lines(d);
                line_cols.extend(std::iter::repeat(TIPTRACE_COLOR).take(tt.len()));
                lines.extend(tt.iter().cloned());
            }
            let axis = if self.show_axis { d.pole_axis(self.shape, 1.2) } else { None };
            let axis2 = if self.show_axis { d.ref_axis(self.shape, 1.2) } else { None };
            let vcols: Option<Vec<[f32; 3]>> = self.cur_regions(d).map(|rg| rg.class.iter().map(|&c| crate::regions::class_color(c)).collect());
            if self.show_ref {
                // Ctrl+F: the SEN reference shape, same scale and view as the members
                d.render_lines(crate::REF_SHAPE, self.field, vw as usize, vh as usize, self.rot, zoom, pan, self.bg, Some(self.radius), true, self.section.map(|f| f * r), &[], &[], &[], None, None, None)
            } else if let Some((dx, cols, s, arrows)) = self.mode_frame() {
                // Alt+N: the member oscillating along the mode; colour = normal displacement, arrows = displacement
                let amp = 0.12 * self.radius;
                let v0 = d.view(self.shape);
                let mut arr: Vec<Vec<[f32; 3]>> = Vec::new();
                if let (true, Some(v0)) = (arrows, v0.as_ref()) {
                    let step = (v0.x.len() / 260).max(1);
                    for i in (0..v0.x.len()).step_by(step) {
                        let p = [v0.x[i][0] + s * amp * dx[i][0], v0.x[i][1] + s * amp * dx[i][1], v0.x[i][2] + s * amp * dx[i][2]];
                        let u = dx[i];
                        let l = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
                        if l < 0.08 {
                            continue;
                        }
                        let len = 0.25 * self.radius * l;
                        let t = [p[0] + len * u[0] / l, p[1] + len * u[1] / l, p[2] + len * u[2] / l];
                        // head: two short strokes back from the tip, in the plane of the arrow and the normal
                        let nn = v0.normals[i];
                        let mut w = [u[1] * nn[2] - u[2] * nn[1], u[2] * nn[0] - u[0] * nn[2], u[0] * nn[1] - u[1] * nn[0]];
                        let lw = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
                        if lw < 1e-6 {
                            w = [nn[1], -nn[0], 0.0];
                        }
                        let lw = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt().max(1e-12);
                        let hb = [t[0] - 0.3 * len * u[0] / l, t[1] - 0.3 * len * u[1] / l, t[2] - 0.3 * len * u[2] / l];
                        let h1 = [hb[0] + 0.15 * len * w[0] / lw, hb[1] + 0.15 * len * w[1] / lw, hb[2] + 0.15 * len * w[2] / lw];
                        let h2 = [hb[0] - 0.15 * len * w[0] / lw, hb[1] - 0.15 * len * w[1] / lw, hb[2] - 0.15 * len * w[2] / lw];
                        arr.push(vec![p, t]);
                        arr.push(vec![h1, t, h2]);
                    }
                }
                let ac = vec![[0.05f32, 0.45, 0.10]; arr.len()];
                d.render_deformed(self.shape, &dx, s * amp, vw as usize, vh as usize, self.rot, zoom, pan, self.bg, Some(self.radius * 1.15), &arr, &ac, Some(&cols)).map(|img| (img, None))
            } else {
                d.render_lines(self.shape, self.field, vw as usize, vh as usize, self.rot, zoom, pan, self.bg, Some(self.radius), true, self.section.map(|f| f * r), &marks, &lines, &line_cols, axis, axis2, vcols.as_deref())
            }
        });
        if let Some((px, py, pw, ph)) = plot_rect {
            let c = crate::render::rgb(if dark { [0.12, 0.12, 0.13] } else { [0.995, 0.995, 0.995] });
            g.rect(px as i64, py as i64, (px + pw) as i64, (py + ph) as i64, c);
        }
        match &rendered {
            Some((img, zl)) => {
                for y in 0..(vh as usize).min(img.h) {
                    let n = img.w.min(vw as usize);
                    g.px[y * w..y * w + n].copy_from_slice(&img.px[y * img.w..y * img.w + n]);
                }
                if let Some((a, b)) = zl {
                    // colour bar labels (geometry as render::colorbar)
                    let margin = (vw as usize / 30).max(10) as i32;
                    let bw = (vw as usize / 40).clamp(8, 18) as i32;
                    let x0 = vw - margin - bw;
                    let (y0, y1) = (vh / 5, vh - vh / 5);
                    text(&mut g, x0 - 4, y0 - fh / 2, &crate::rser::fmt_g(*b as f64), fsize, FontKind::Normal, fg, Align::Right);
                    text(&mut g, x0 - 4, y1 - fh / 2, &crate::rser::fmt_g(*a as f64), fsize, FontKind::Normal, fg, Align::Right);
                    let lab = match self.field {
                        Field::H => "H",
                        Field::Alpha => "\u{3b1}",
                        Field::Beta => "\u{3b2}",
                        Field::None => "",
                    };
                    text(&mut g, x0, y0 - 2 * fh - 2, lab, fsize, FontKind::Normal, fg, Align::Left);
                }
            }
            None => g.rect(0, 0, vw as i64, vh as i64, crate::render::rgb(bgc)),
        }
        self.profile = None;
        if let (Some(r), Some(d)) = (plot_rect, &doc) {
            if mode_job {
                self.draw_mode_live(&mut g, d, r, fh, dark);
            } else if self.show_spectrum {
                self.draw_spectrum(&mut g, d, r, fh, dark);
            } else if self.show_langevin && self.lang_hist.lock().unwrap().is_some() {
                self.draw_langevin(&mut g, d, r, fh, dark);
            } else if has_trace {
                self.draw_trace(&mut g, d, r, fh, dark);
            } else {
                self.draw_profile(&mut g, d, r, fh, dark);
            }
        }

        // info panel
        let mut lines: Vec<String> = Vec::new();
        let mut mono: Vec<String> = Vec::new();
        match (&doc, &self.error) {
            (Some(d), _) => {
                if self.show_info {
                    lines.push(d.name.clone());
                    match &d.set {
                        Ok(set) => {
                            lines.push(format!("{}  \u{2013}  L = {}{}, N = {}", set.info.class, set.l, if set.pointsym { " (point-sym.)" } else { "" }, set.n));
                            if wi < 560 {
                                if let Some(v) = d.view(self.shape) {
                                    let e = &v.energy;
                                    lines.push(format!("{}   C0 = {}", d.shape_label(self.shape), crate::rser::fmt_g(set.c0[self.shape])));
                                    lines.push(format!("E = {} aJ", crate::rser::fmt_sig(e.e, 15)));
                                    lines.push(format!("v = {}", crate::rser::fmt_g(e.v_red)));
                                    if let Some(gn) = d.cached_grad(self.shape) {
                                        lines.push(format!("|Gp| = {}", crate::rser::fmt_g(gn.gp)));
                                    }
                                    if let Some(sp) = d.cached_spicules(self.shape) {
                                        lines.push(format!("spicules: {}", sp.n));
                                    }
                                }
                            } else {
                                if self.show_ref {
                                    lines.extend(ref_lines(d));
                                } else {
                                    lines.extend(d.shape_lines(self.shape));
                                }
                                lines.push(format!("colour: {}", self.field.label()));
                                if self.show_tracks {
                                    lines.push(self.tracks_line());
                                }
                                if self.show_tip_trace {
                                    lines.push(self.tiptrace_line());
                                }
                                if let Some(ml) = self.mode_line() {
                                    lines.push(ml);
                                }
                                if crate::geom::precision_mixed() {
                                    lines.push(precision_line());
                                }
                                if let Some(rg) = self.cur_regions(d) {
                                    lines.push(regions_line(&rg, self.region_mode));
                                    if self.region_mode == 2 && !rg.info.is_empty() {
                                        lines.push(format!("  {}", rg.info));
                                    }
                                }
                                if self.show_axis {
                                    if let Some((p, q)) = d.poles(self.shape) {
                                        let dv = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
                                        let l = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt().max(1e-300);
                                        lines.push(format!("pole axis (magenta, Alt+Z): pole distance {:.6}, direction ({:.6}, {:.6}, {:.6}); drawn 1.2 x z-range", l, dv[0] / l, dv[1] / l, dv[2] / l));
                                        if let Some(e) = d.ref_axis_dir() {
                                            let c = ((dv[0] * e[0] + dv[1] * e[1] + dv[2] * e[2]) / l).abs().clamp(0.0, 1.0);
                                            lines.push(format!("reference symmetry axis (green): direction ({:.4}, {:.4}, {:.4}), angle to the pole axis {:.2}\u{b0}", e[0], e[1], e[2], c.acos().to_degrees()));
                                        }
                                    }
                                }
                                if set.n_la > 0 {
                                    lines.push(format!("Shift+\u{2190}\u{2192}: {} snapshots ($LA / $LCh / Langevin runs)", set.n_la));
                                }
                                match (crate::c_mode(), d.fix_c(self.shape)) {
                                    (crate::CMode::Auto, true) => lines.push("minimisation constraints: Area, Volume and C (inner frame, equal C0)   Alt+C".into()),
                                    (crate::CMode::On, _) => lines.push("minimisation constraints: Area, Volume and C (Alt+C: on)".into()),
                                    (crate::CMode::Off, _) => lines.push("minimisation constraints: Area and Volume (Alt+C: C constraint off)".into()),
                                    _ => {}
                                }
                                if let Some(ct) = d.c_target(self.shape) {
                                    let t = d.target(self.shape).map(|t| format!("A {} V {} ", crate::rser::fmt_g(t[0]), crate::rser::fmt_g(t[1]))).unwrap_or_default();
                                    lines.push(format!("targets: {t}C {}   (Alt+PageUp / PageDown: C \u{b1} 0.1, with Shift \u{b1} 0.01; Alt+E)", crate::rser::fmt_g(ct)));
                                }
                                if let Some((_, tr)) = self.trace_cache.as_ref().filter(|t| t.0 == self.shape) {
                                    if let Some(r) = tr.last() {
                                        lines.push(format!("min. step {} ({}): E = {} aJ  |Gp| {:.3e}  max|c| {:.1e}", r.step, r.method, crate::rser::fmt_sig(r.e_es * set.par.es, 15), r.gpn, r.cmax));
                                    }
                                }
                            }
                            if let Some(t) = self.min_status.lock().unwrap().clone() {
                                lines.push(format!("running: {t}   (Esc: stop)"));
                            }
                            if let Some(r) = self.repeat {
                                lines.push(format!("repeat {r} \u{d7}  \u{2013} press s, S or n (Esc: clear)"));
                            }
                            if let Some(m) = &self.message {
                                lines.push(m.clone());
                            }
                            if let Some(f) = self.section {
                                lines.push(format!("cross-section at depth {:+.2} R   (left+middle drag, X: off)", f));
                            }
                        }
                        Err(e) => {
                            lines.push(format!("no MemRBC shape: {e}"));
                            lines.push(d.format.clone());
                            mono.extend(d.structure_depth(2).lines().take(40).map(|l| l.to_string()));
                        }
                    }
                } else if d.n_shapes() > 1 || self.shape >= d.n_shapes() {
                    lines.push(d.shape_label(self.shape));
                }
            }
            (None, Some(e)) => {
                lines.push("MemRBCV viewer".into());
                for l in e.lines() {
                    lines.push(l.to_string());
                }
            }
            _ => {}
        }
        // GIF / dry run over a trajectory: the snapshot as "Langevin (MALA) snapshot k / K" instead of its label
        // ($LCh[[i]] member j (app step s)); no snapshot-browsing hint
        if let (Some(d), true) = (&doc, self.sweeping && self.traj_member.is_some() && self.shape >= n) {
            if let Some(tl) = self.traj_label(d) {
                // the counter as the (bold) head line, the file name below it; the snapshot label, the browsing hint,
                // the gradient norms (not computed for frames) and the minimisation time left out
                let lab = d.shape_label(self.shape);
                for l in lines.iter_mut() {
                    if l.contains(&lab) {
                        *l = l.replace(&lab, "").trim().to_string();
                    }
                }
                lines.retain(|l| !l.is_empty() && !l.starts_with("Shift+\u{2190}\u{2192}:") && !l.starts_with("|G") && !l.starts_with("TEMT"));
                if !lines.is_empty() {
                    lines.insert(0, tl);
                }
            }
        }
        // status lights of the info panel (red: a setting that changes the computation / not converged; green: as
        // by default / converged; grey: not known yet)
        let lights: Vec<(String, u32)> = match &doc {
            Some(d) if self.show_info && d.set.is_ok() && !(self.sweeping && self.traj_member.is_some()) && !lines.is_empty() => self.status_lights(d),
            _ => Vec::new(),
        };
        let ldot = (fh as f32 * 0.32).round() as i32;
        let lights_w: i32 = lights.iter().map(|(l, _)| 2 * ldot + 6 + text_width(l, ssize, FontKind::Normal) + 14).sum();
        if !lines.is_empty() || !mono.is_empty() {
            let lh = fh + 4;
            let mut tw = lights_w;
            for (i, l) in lines.iter().enumerate() {
                tw = tw.max(text_width(l, fsize, if i == 0 { FontKind::Bold } else { FontKind::Normal }));
            }
            for l in &mono {
                tw = tw.max(text_width(l, fsize - 1.0, FontKind::Mono));
            }
            // the panel stays left of the plot panel
            if let Some((px0, _, _, _)) = plot_rect {
                if px0 > 200 {
                    tw = tw.min(px0 - 30);
                }
            }
            let th = lh * (lines.len() + mono.len() + !lights.is_empty() as usize) as i32;
            if rendered.is_some() {
                blend_rect(&mut g, 6, 6, 6 + tw + 16, 6 + th + 10, panel, 0.72);
            }
            let mut y = 11;
            for (i, l) in lines.iter().enumerate() {
                let lc = if l.starts_with(EXPERIMENTAL) { experimental_color(dark) } else { fg };
                text(&mut g, 14, y, l, fsize, if i == 0 { FontKind::Bold } else { FontKind::Normal }, lc, Align::Left);
                y += lh;
                // the status lights below the head line
                if i == 0 && !lights.is_empty() {
                    let mut x = 14;
                    let cy = y + fh / 2;
                    for (lab, col) in &lights {
                        for dy in -ldot..=ldot {
                            for dx in -ldot..=ldot {
                                if dx * dx + dy * dy <= ldot * ldot {
                                    put(&mut g, x + ldot + dx, cy + dy, *col);
                                }
                            }
                        }
                        x += 2 * ldot + 6;
                        text(&mut g, x, y + 2, lab, ssize, FontKind::Normal, fg, Align::Left);
                        x += text_width(lab, ssize, FontKind::Normal) + 14;
                    }
                    y += lh;
                }
            }
            for l in &mono {
                text(&mut g, 14, y, l, fsize - 1.0, FontKind::Mono, fg, Align::Left);
                y += lh;
            }
        }
        if rendered.is_some() && hi > 200 && self.show_info {
            let chain = n > 1;
            let long = if chain {
                "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} \u{2190}\u{2192}: member \u{b7} E: quantity \u{b7} P: plot \u{b7} Space: |Gp| / energy plot \u{b7} Shift+Space: play \u{b7} Del: delete member \u{b7} Ctrl+\u{2190}\u{2192}: plot width \u{b7} F: colour \u{b7} L+M drag / X: section \u{b7} T: tips \u{b7} [N]s/S/n/N: minimise \u{b7} V: save \u{b7} I: info \u{b7} C: copy \u{b7} Alt+H: all keys"
            } else {
                "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} F: colour \u{b7} L+M drag / X: section \u{b7} T: tips \u{b7} [N]s/S/n/N: minimise \u{b7} V: save \u{b7} I: info \u{b7} C: copy \u{b7} Alt+H: all keys"
            };
            let short = if chain {
                "drag \u{b7} wheel \u{b7} \u{2190}\u{2192} member \u{b7} E quantity \u{b7} P plot \u{b7} F colour \u{b7} X section \u{b7} s/S/n minimise \u{b7} Alt+H keys"
            } else {
                "drag \u{b7} wheel \u{b7} F colour \u{b7} X section \u{b7} s/S/n minimise \u{b7} Alt+H keys"
            };
            let hint = if text_width(long, ssize, FontKind::Normal) + 20 > vw { short } else { long };
            text(&mut g, 10, vh - fh - 4, hint, ssize, FontKind::Normal, if dark { 0xA0A0A0 } else { 0x707070 }, Align::Left);
        }
        // countdown to the next snapshot while a computation runs (and the last snapshot)
        if self.min_busy && self.top_level {
            if let Some(m) = crate::autosave::minutes_left() {
                let t = format!("next snapshot in {:.0} min of computation", m.ceil());
                let col = if dark { 0xA0A0A0 } else { 0x707070 };
                let x = if plot_rect.map_or(false, |r| r.0 > 0) { plot_rect.unwrap().0 - 10 } else { wi - 10 };
                text(&mut g, x, hi - 2 * fh - 10, &t, ssize, FontKind::Normal, col, Align::Right);
                if let Some(l) = crate::autosave::last() {
                    let short = l.rsplit_once('(').map(|x| format!("last snapshot ({}", x.1)).unwrap_or(l);
                    text(&mut g, x, hi - 3 * fh - 14, &short, ssize, FontKind::Normal, col, Align::Right);
                }
            }
        }
        if let Some(mut pe) = self.param_edit.take() {
            draw_params(&mut g, &mut pe, self.doc.as_deref(), dark, small);
            self.param_edit = Some(pe);
        }
        if self.show_help {
            self.help_scroll = draw_help(&mut g, self.help_scroll, dark, small);
        }
        self.ensure_grad();
        g
    }

    fn draw_profile(&mut self, g: &mut Image, d: &Doc, r: (i32, i32, i32, i32), fh: i32, dark: bool) {
        let n = d.n_shapes();
        // a string: this session's run, else the $StringTrans of the file (with the members' current energies)
        if let Some(mut sr) = self.string_cache.clone().filter(|sr| sr.e.len() == n).or_else(|| d.stored_string()) {
            let es = d.set.as_ref().map(|s| s.par.es).unwrap_or(1.0);
            if self.minus_c0sq || self.baseline {
                for j in 0..n {
                    let t = Self::c0_terms(d, j, sr.c.get(j).copied());
                    sr.e[j] -= t;
                    if j < sr.e_es.len() {
                        sr.e_es[j] -= t / es;
                    }
                }
            }
            if self.baseline && n >= 2 {
                // linear baseline along the current x axis (Shift+X: C0, s, C) from the left end to the right end
                let de = sr.e[n - 1] - sr.e[0];
                let f = self.baseline_fracs(d, n, Some(&sr));
                for j in 0..n {
                    let s = f[j];
                    sr.e[j] -= s * de;
                    if j < sr.e_es.len() {
                        sr.e_es[j] -= s * de / es;
                    }
                }
            }
            self.draw_string_profile(g, d, &sr, r, fh, dark);
            return;
        }
        let (rx, ry, rw, rh) = r;
        let (fg, grid, line_c, accent) = if dark { (0xF0F0F0u32, 0x404048u32, 0x90C0FFu32, 0xFF7050u32) } else { (0x202020u32, 0xD8D8DCu32, 0x305090u32, 0xD03020u32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        // compact layout (no help line, no axis title) in short panels
        let compact = rh < 300;
        let x0 = rx + 72;
        let x1 = rx + rw - 22;
        let y0 = ry + if compact { 2 * (fh + 5) + 16 } else { 3 * fh + 40 };
        let y1 = ry + rh - if compact { fh + 14 } else { 3 * fh + 14 };
        if x1 - x0 < 40 || y1 - y0 < 30 || n < 2 {
            return;
        }
        self.profile = Some((x0, y0, x1, y1));
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        } else {
            frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
        }
        let q = self.quantity;
        let es = d.set.as_ref().map(|s| s.par.es).unwrap_or(1.0);
        let base = self.baseline && (q == 0 || q == 1);
        let minus = (self.minus_c0sq || base) && (q == 0 || q == 1);
        let mut vals: Vec<Option<f64>> = (0..n)
            .map(|j| {
                if q == 5 {
                    d.cached_spicules(j).map(|sp| sp.n as f64)
                } else {
                    d.cached_view(j).map(|v| {
                        let x = quantity(&v.energy, q);
                        // Ctrl+N: without the C0 terms −K_b C0 C + 1/2 K_b C0² A (E/Es: divided by Es)
                        if minus { x - d.c0_terms(j, v.energy.area, v.energy.curv) / if q == 0 { es } else { 1.0 } } else { x }
                    })
                }
            })
            .collect();
        // Ctrl+B: both ends to the left end's value, linear along the current x axis (once both ends are known)
        if base && n >= 2 {
            if let (Some(a), Some(b)) = (vals[0], vals[n - 1]) {
                let f = self.baseline_fracs(d, n, None);
                for j in 0..n {
                    if let Some(v) = vals[j].as_mut() {
                        *v -= f[j] * (b - a);
                    }
                }
            }
        }
        let fin: Vec<f64> = vals.iter().flatten().copied().filter(|v| v.is_finite()).collect();
        let (mut lo, mut hi) = fin.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        if !lo.is_finite() {
            lo = 0.0;
            hi = 1.0;
        }
        if hi - lo < 1e-12 * hi.abs().max(1.0) {
            lo -= 0.5 * lo.abs().max(1e-6);
            hi += 0.5 * hi.abs().max(1e-6);
        }
        let pad = 0.06 * (hi - lo);
        let (lo, hi) = (lo - pad, hi + pad);
        // horizontal grid lines: integer values for the spicule count, otherwise 5 evenly spaced levels
        let levels: Vec<f64> = if q == 5 {
            let raw = (hi - lo) / 12.0;
            let mut step = 1.0;
            for k in 0.. {
                let st = [1.0, 2.0, 5.0][k % 3] * 10f64.powi((k / 3) as i32);
                if st >= raw {
                    step = st;
                    break;
                }
            }
            let first = (lo / step).ceil() * step;
            (0..).map(|k| first + k as f64 * step).take_while(|&v| v <= hi).collect()
        } else {
            let nl = if compact { 2 } else { 4 };
            (0..=nl).map(|k| hi - (hi - lo) * k as f64 / nl as f64).collect()
        };
        // x axis (Shift+X): C0 (member number when C0 is constant), arc length s, or C
        let c0: Vec<f64> = d.set.as_ref().map(|st| st.c0.iter().take(n).copied().collect()).unwrap_or_default();
        let (xs, xlabel, ints) = self.axis_values(d, n, None);
        let mono = !ints;
        let (xlo, xhi) = xs.iter().filter(|v| v.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        let (xlo, xhi) = if xhi > xlo { (xlo, xhi) } else { (xlo - 0.5, xlo + 0.5) };
        let xpos = |t: f64| x0 + ((x1 - x0) as f64 * (t - xlo) / (xhi - xlo)).round() as i32;
        self.profile_x = xs.iter().map(|&t| if t.is_finite() { xpos(t) } else { -10000 }).collect();
        let pxs = self.profile_x.clone();
        let py = |v: f64| y1 - ((y1 - y0) as f64 * (v - lo) / (hi - lo)).round() as i32;
        for &v in &levels {
            let y = py(v);
            for x in x0..=x1 {
                put(g, x, y, grid);
            }
        }
        let mut last: Option<(i32, i32)> = None;
        for (j, v) in vals.iter().enumerate() {
            match v {
                Some(v) if v.is_finite() && xs[j].is_finite() => {
                    let p = (pxs[j], py(*v));
                    if let Some(qq) = last {
                        line(g, qq.0, qq.1, p.0, p.1, line_c, true);
                    }
                    dot(g, p.0, p.1, 2, line_c);
                    last = Some(p);
                }
                _ => last = None,
            }
        }
        let cur_m = self.main.min(n - 1);
        let xc = pxs[cur_m];
        for y in y0..=y1 {
            if (y / 3) % 2 == 0 {
                put(g, xc, y, accent);
            }
        }
        if let Some(Some(v)) = vals.get(cur_m) {
            disc(g, xc, py(*v), 4, accent);
        }
        let comp = d.n_computed();
        let qname = match q {
            0 => "energy E/Es",
            1 => "bending energy Wb (aJ)",
            2 => "SEN energy Ws (aJ)",
            3 => "integrated curvature C",
            4 => "reduced volume v",
            _ => "number of spicules",
        };
        let title = format!("{qname}{} along the chain{}", if base { " baseline (no clear physical interpretation)" } else if minus { " without C0 terms" } else { "" }, if comp < n { format!("  ({comp} / {n})") } else { String::new() });
        text(g, rx + 14, ry + 8, &title, fsize, FontKind::Normal, fg, Align::Left);
        if !compact {
            text(g, rx + 14, ry + 8 + fh + 5, "click / drag: member \u{b7} E: quantity \u{b7} P: hide", ssize, FontKind::Normal, fg, Align::Left);
        }
        let cur = match vals.get(cur_m) {
            Some(Some(v)) => format!("member {}{}:  {} = {}", cur_m + 1, if c0.len() == n { format!(" (C0 {})", crate::rser::fmt_g(c0[cur_m])) } else { String::new() }, QUANTITIES[q], crate::rser::fmt_g(*v)),
            _ => format!("member {}", cur_m + 1),
        };
        text(g, rx + 14, ry + 8 + if compact { fh + 5 } else { 2 * (fh + 5) }, &cur, fsize, FontKind::Normal, accent, Align::Left);
        for &v in &levels {
            let y = py(v);
            let l = if q == 5 { format!("{}", v.round() as i64) } else { crate::rser::fmt_g(v) };
            for x in x0 - 4..x0 {
                put(g, x, y, fg);
            }
            text(g, x0 - 8, y - fh / 2 + 1, &l, ssize, FontKind::Normal, fg, Align::Right);
        }
        for k in 0..=4 {
            let t = xlo + (xhi - xlo) * k as f64 / 4.0;
            let x = xpos(t);
            for y in y1..y1 + 4 {
                put(g, x, y, fg);
            }
            let l = if mono { crate::rser::fmt_g((t * 1e4).round() / 1e4) } else { format!("{}", t.round() as i64) };
            text(g, x, y1 + 6, &l, ssize, FontKind::Normal, fg, Align::Center);
        }
        if !compact {
            text(g, (x0 + x1) / 2, y1 + fh + 10, &format!("{xlabel}  (Shift+X: axis)"), ssize, FontKind::Normal, fg, Align::Center);
        }
    }

    /// spicule tip snapshots for the tracks: per minimisation step of the current shape, or per chain frame
    fn track_snaps(&self, d: &Doc) -> Vec<Vec<[f64; 2]>> {
        if self.tracks_frames {
            (0..d.n_shapes()).filter_map(|k| d.cached_spicules(k).map(|sp| sp.tips_uv.clone())).collect()
        } else {
            // recorded in the file ($spicule_tracks), then this session's steps
            let cur: Vec<Vec<[f64; 2]>> = if self.trace_cache.as_ref().map_or(false, |t| t.0 == self.shape) { self.tips_cache.iter().flatten().cloned().collect() } else { Vec::new() };
            d.tips_history(self.shape, &cur)
        }
    }

    /// spicule tracks as polylines on the current surface (cached)
    fn track_lines(&mut self, d: &Doc) -> Arc<Vec<Vec<[f32; 3]>>> {
        use std::hash::{Hash, Hasher};
        let snaps = self.track_snaps(d);
        let mut hs = std::collections::hash_map::DefaultHasher::new();
        (self.shape, self.tracks_frames, d.is_edited(self.shape)).hash(&mut hs);
        for s in &snaps {
            s.len().hash(&mut hs);
            for p in s {
                p[0].to_bits().hash(&mut hs);
                p[1].to_bits().hash(&mut hs);
            }
        }
        if let Some(c) = d.coef(self.shape) {
            for x in c.iter().take(8) {
                x.to_bits().hash(&mut hs);
            }
        }
        let key = hs.finish();
        if let Some(c) = self.tracks_cache.as_ref().filter(|c| c.0 == key) {
            return c.3.clone();
        }
        let tr = crate::spicules::tracks(&snaps, crate::spicules::TRACK_CUTOFF);
        let pts = Arc::new(d.track_points(self.shape, &tr));
        self.tracks_cache = Some((key, tr.len(), snaps.len(), pts.clone()));
        pts
    }

    /// Ctrl+T: the members from the lowest C0 up to the current one (ordered by C0, ties by member number)
    fn tiptrace_members(&self, d: &Doc) -> Vec<usize> {
        let n = d.n_shapes();
        if self.shape >= n {
            return Vec::new();
        }
        let mut ord: Vec<usize> = (0..n).collect();
        ord.sort_by(|&a, &b| d.c0(a).partial_cmp(&d.c0(b)).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(&b)));
        let pos = ord.iter().position(|&j| j == self.shape).unwrap_or(0);
        ord.truncate(pos + 1);
        ord
    }

    /// Ctrl+T: spicule tips linked across the members (from the lowest C0 up to the current member) as polylines on
    /// the current surface (cached); the tips are those of each member's own surface parametrisation
    fn tiptrace_lines(&mut self, d: &Doc) -> Arc<Vec<Vec<[f32; 3]>>> {
        use std::hash::{Hash, Hasher};
        let mem = self.tiptrace_members(d);
        self.tiptrace_want = mem.len();
        // in the window the spicules of the background prefetch (members not ready yet are left out and come in
        // later); for GIF frames and the dry run all of them, computed if needed
        let snaps: Vec<Vec<[f64; 2]>> = mem.iter().filter_map(|&k| if self.sweeping { d.spicules(k) } else { d.cached_spicules(k) }.map(|sp| sp.tips_uv.clone())).collect();
        let mut hs = std::collections::hash_map::DefaultHasher::new();
        (self.shape, d.is_edited(self.shape)).hash(&mut hs);
        for s in &snaps {
            s.len().hash(&mut hs);
            for p in s {
                p[0].to_bits().hash(&mut hs);
                p[1].to_bits().hash(&mut hs);
            }
        }
        if let Some(c) = d.coef(self.shape) {
            for x in c.iter().take(8) {
                x.to_bits().hash(&mut hs);
            }
        }
        let key = hs.finish();
        if let Some(c) = self.tiptrace_cache.as_ref().filter(|c| c.0 == key) {
            return c.3.clone();
        }
        let tr = crate::spicules::tracks(&snaps, crate::spicules::TRACK_CUTOFF);
        let pts = Arc::new(d.track_points(self.shape, &tr));
        self.tiptrace_cache = Some((key, tr.len(), snaps.len(), pts.clone()));
        pts
    }

    fn tiptrace_line(&self) -> String {
        match &self.tiptrace_cache {
            Some((_, nt, ns, _)) => format!("tip traces (pink): {nt} over {ns} member(s) from the lowest C0{}   Ctrl+T off", if *ns < self.tiptrace_want { format!(" ({ns} of {} ready)", self.tiptrace_want) } else { String::new() }),
            None => "tip traces (pink): from the lowest C0   Ctrl+T off".into(),
        }
    }

    fn tracks_line(&self) -> String {
        let src = if self.tracks_frames { "chain frames" } else { "minimisation steps" };
        match &self.tracks_cache {
            Some((_, nt, ns, _)) => format!("spicule tracks (green): {nt} over {ns} {src}   q off \u{b7} Alt+Q {}", if self.tracks_frames { "steps" } else { "frames" }),
            None => format!("spicule tracks (green): {src}"),
        }
    }

    /// Ctrl+D: the projected gradient of the current member per spherical-harmonic degree l (log scale): Sobolev
    /// gradient (the parts of |Gp|) and unweighted gradient (high-l content, e.g. quadrature noise of the grid)
    /// plot panel during a mode string (Alt+Shift+N): the energy of the two saddle searches over the distance from
    /// the start member (- side to the left), the current points and the saddles marked; then the string profile
    /// E/Es(s) with its climbing images (the saddles) marked
    fn draw_mode_live(&mut self, g: &mut Image, d: &Doc, r: (i32, i32, i32, i32), fh: i32, dark: bool) {
        let Some(ms) = self.modes.as_ref() else { return };
        let k = ms.job.as_ref().map_or(0, |j| j.0);
        let live = ms.live.lock().unwrap();
        let es = d.set.as_ref().map(|s| s.par.es).unwrap_or(1.0);
        let (rx, ry, rw, rh) = r;
        let (fg, grid) = if dark { (0xF0F0F0u32, 0x404048u32) } else { (0x202020u32, 0xD8D8DCu32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        let (cm, cp, red, orange, green, grey) = (0x3060C0u32, 0x209050u32, 0xD02020u32, 0xE08000u32, 0x10A040u32, 0x909098u32);
        let x0 = rx + 82;
        let x1 = rx + rw - 22;
        let y0 = ry + 3 * fh + 40;
        let y1 = ry + rh - (3 * fh + 14);
        if x1 - x0 < 40 || y1 - y0 < 30 {
            return;
        }
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        } else {
            frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
        }
        // points (x, y, kind): kind 0 search -, 1 search +, 2 string
        let mut pts: Vec<(f64, f64)> = Vec::new();
        let string = live.string.clone();
        let title;
        let xlab;
        if let Some((s, e, _, it)) = &string {
            pts.extend(s.iter().zip(e).map(|(&a, &b)| (a, b)));
            title = format!("mode {k} string: iteration {it}, E/Es along the path");
            xlab = "normalised arc length s".to_string();
        } else {
            pts.push((0.0, d.view(ms.member).map_or(f64::NAN, |v| v.energy.e) / es));
            pts.extend(live.minus.iter().map(|p| (-p[0], p[1] / es)));
            pts.extend(live.plus.iter().map(|p| (p[0], p[1] / es)));
            title = format!("mode {k}: saddle searches in both directions");
            xlab = "\u{2212} side  \u{2190}  distance |x \u{2212} x\u{2080}|_W  \u{2192}  + side".to_string();
        }
        let fin: Vec<&(f64, f64)> = pts.iter().filter(|p| p.0.is_finite() && p.1.is_finite()).collect();
        text(g, rx + 14, ry + 8, &title, fsize, FontKind::Normal, fg, Align::Left);
        if fin.len() < 2 {
            text(g, rx + 14, ry + 8 + fh + 5, "waiting for the first points \u{2026}", ssize, FontKind::Normal, fg, Align::Left);
            return;
        }
        let (xa, xb) = fin.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.0), b.max(p.0)));
        let (ya, yb) = fin.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.1), b.max(p.1)));
        let (xa, xb) = if xb > xa { (xa, xb) } else { (xa - 1.0, xb + 1.0) };
        let pad = ((yb - ya) * 0.08).max(1e-9);
        let (ya, yb) = (ya - pad, yb + pad);
        let px = |x: f64| x0 + ((x1 - x0) as f64 * (x - xa) / (xb - xa)).round() as i32;
        let py = |y: f64| y1 - ((y1 - y0) as f64 * (y - ya) / (yb - ya)).round() as i32;
        for i in 0..=4 {
            let y = ya + (yb - ya) * i as f64 / 4.0;
            let yy = py(y);
            for x in x0..=x1 {
                put(g, x, yy, grid);
            }
            text(g, x0 - 6, yy - fh / 2 + 1, &format!("{:.5}", y), ssize, FontKind::Normal, fg, Align::Right);
        }
        text(g, x0, y1 + 6, &crate::rser::fmt_g((xa * 1000.0).round() / 1000.0), ssize, FontKind::Normal, fg, Align::Center);
        text(g, x1, y1 + 6, &crate::rser::fmt_g((xb * 1000.0).round() / 1000.0), ssize, FontKind::Normal, fg, Align::Center);
        text(g, (x0 + x1) / 2, y1 + fh + 10, &xlab, ssize, FontKind::Normal, fg, Align::Center);
        if let Some((s, e, climbs, _)) = &string {
            let lc = if dark { 0x909090 } else { 0x606068 };
            for w in 1..s.len() {
                line(g, px(s[w - 1]), py(e[w - 1]), px(s[w]), py(e[w]), lc, false);
            }
            for (i, (&a, &b)) in s.iter().zip(e).enumerate() {
                let c = if climbs.contains(&i) { red } else { cm };
                disc(g, px(a), py(b), if climbs.contains(&i) { 5 } else { 3 }, c);
                if climbs.contains(&i) {
                    text(g, px(a) + 7, py(b) - fh - 2, &format!("saddle {:.6}", b), ssize, FontKind::Normal, red, Align::Left);
                }
            }
            text(g, rx + 14, ry + 8 + fh + 5, &format!("{} images; red: climbing images (saddles)", s.len()), ssize, FontKind::Normal, fg, Align::Left);
            return;
        }
        // the two searches; the start member at 0
        let e0 = pts[0].1;
        for (side, col, v) in [(-1.0f64, cm, &live.minus), (1.0, cp, &live.plus)] {
            let mut last = (px(0.0), py(e0));
            for p in v.iter() {
                let q = (px(side * p[0]), py(p[1] / es));
                let c = match p[3] as i32 {
                    3 | 4 => grey,
                    _ => col,
                };
                line(g, last.0, last.1, q.0, q.1, c, false);
                last = q;
            }
            // saddles found, the minimum, the current point
            for p in v.iter() {
                let q = (px(side * p[0]), py(p[1] / es));
                match p[3] as i32 {
                    2 => {
                        disc(g, q.0, q.1, 6, red);
                        text(g, q.0 + 8, q.1 - fh - 2, &format!("saddle {:.6}", p[1] / es), ssize, FontKind::Normal, red, Align::Left);
                    }
                    4 => {
                        disc(g, q.0, q.1, 5, green);
                        text(g, q.0 + 8, q.1 + 2, &format!("minimum {:.6}", p[1] / es), ssize, FontKind::Normal, green, Align::Left);
                    }
                    _ => {}
                }
            }
            if let Some(p) = v.last() {
                let q = (px(side * p[0]), py(p[1] / es));
                let (c, lab) = match p[3] as i32 {
                    0 => (col, format!("climbing, \u{3bc} {:.2e}", p[2])),
                    1 => (orange, format!("near the saddle, \u{3bc} {:.2e}", p[2])),
                    3 => (grey, "descending".to_string()),
                    _ => (0, String::new()),
                };
                if !lab.is_empty() {
                    disc(g, q.0, q.1, 4, c);
                    text(g, q.0 + if side < 0.0 { -8 } else { 8 }, q.1 + 4, &lab, ssize, FontKind::Normal, c, if side < 0.0 { Align::Right } else { Align::Left });
                }
            }
        }
        disc(g, px(0.0), py(e0), 4, fg);
        text(g, rx + 14, ry + 8 + fh + 5, "blue: \u{2212} side, green: + side; red: saddle, orange: \u{3bc} < 0, grey: descent", ssize, FontKind::Normal, fg, Align::Left);
    }

    fn draw_spectrum(&mut self, g: &mut Image, d: &Doc, r: (i32, i32, i32, i32), fh: i32, dark: bool) {
        use std::hash::{Hash, Hasher};
        let j = self.shape;
        let Some(a) = d.coef(j) else { return };
        let mut hs = std::collections::hash_map::DefaultHasher::new();
        (j, d.grid_alt(), d.weights_info()).hash(&mut hs);
        d.c0(j).to_bits().hash(&mut hs);
        for x in &a {
            x.to_bits().hash(&mut hs);
        }
        let key = hs.finish();
        if self.spectrum_cache.as_ref().map_or(true, |c| c.0 != key) {
            if let Some((s, w, gp)) = d.gradient_spectrum(j) {
                self.spectrum_cache = Some((key, s, w, gp));
            }
        }
        let Some((_, sob, raw, gp)) = self.spectrum_cache.clone() else { return };
        let (rx, ry, rw, rh) = r;
        let (fg, grid) = if dark { (0xF0F0F0u32, 0x404048u32) } else { (0x202020u32, 0xD8D8DCu32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        let (cs, cw) = (if dark { 0x90C0FFu32 } else { 0x3060C0u32 }, 0xD07010u32);
        let x0 = rx + 72;
        let x1 = rx + rw - 22;
        let y0 = ry + 3 * fh + 40;
        let y1 = ry + rh - (3 * fh + 14);
        if x1 - x0 < 40 || y1 - y0 < 30 || sob.len() < 2 {
            return;
        }
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        } else {
            frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
        }
        let lmax = sob.len() - 1;
        let lg = |v: f64| v.max(1e-300).log10();
        let vals: Vec<f64> = sob.iter().chain(raw.iter()).skip(1).filter(|v| **v > 0.0).map(|&v| lg(v)).collect();
        let (mut lo, mut hi) = vals.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        if !lo.is_finite() {
            lo = -16.0;
            hi = 0.0;
        }
        lo = lo.floor().max(-18.0);
        hi = hi.ceil().max(lo + 1.0);
        let px = |l: usize| x0 + ((x1 - x0) as f64 * (l as f64 - 1.0) / (lmax as f64 - 1.0).max(1.0)).round() as i32;
        let py = |v: f64| y1 - ((y1 - y0) as f64 * (v.clamp(lo, hi) - lo) / (hi - lo)).round() as i32;
        let step = ((hi - lo) / 8.0).ceil().max(1.0);
        let mut e = lo;
        while e <= hi + 1e-9 {
            let y = py(e);
            for x in x0..=x1 {
                put(g, x, y, grid);
            }
            text(g, x0 - 6, y - fh / 2 + 1, &format!("1e{}", e as i64), ssize, FontKind::Normal, fg, Align::Right);
            e += step;
        }
        let lstep = ((lmax as f64) / 10.0).ceil().max(1.0) as usize;
        let mut l = 1;
        while l <= lmax {
            text(g, px(l), y1 + 4, &format!("{l}"), ssize, FontKind::Normal, fg, Align::Center);
            l += lstep;
        }
        text(g, (x0 + x1) / 2, y1 + fh + 8, "degree l", ssize, FontKind::Normal, fg, Align::Center);
        for (series, col) in [(&raw, cw), (&sob, cs)] {
            let mut last: Option<(i32, i32)> = None;
            for l in 1..=lmax {
                let (x, y) = (px(l), py(lg(series[l])));
                if let Some((xa, ya)) = last {
                    line(g, xa, ya, x, y, col, true);
                }
                for (dx, dy) in [(-1, -1), (0, -1), (1, -1), (-1, 0), (0, 0), (1, 0), (-1, 1), (0, 1), (1, 1)] {
                    put(g, x + dx, y + dy, col);
                }
                last = Some((x, y));
            }
        }
        text(g, rx + 14, ry + 8, &format!("projected gradient per degree l, member {}   |Gp| = {:.3e}", j + 1, gp), fsize, FontKind::Normal, fg, Align::Left);
        text(g, rx + 14, ry + 8 + fh + 4, "blue: Sobolev (parts of |Gp|)  \u{b7}  orange: unweighted (grid / high-l content)", ssize, FontKind::Normal, fg, Align::Left);
        text(g, rx + 14, ry + 8 + 2 * fh + 8, &format!("{}  \u{b7}  Ctrl+D off \u{b7} Ctrl+G grid", d.min_model().map(|m| m.info.split(", ").next().unwrap_or("").to_string()).unwrap_or_default()), ssize, FontKind::Normal, if dark { 0xB0B0B0 } else { 0x606060 }, Align::Left);
    }

    /// minimisation trace of the current shape: log10 |Gp| per step (points coloured by method)
    fn draw_trace(&mut self, g: &mut Image, d: &Doc, r: (i32, i32, i32, i32), fh: i32, dark: bool) {
        let Some((_, tr0)) = self.trace_cache.clone() else { return };
        // earlier sessions recorded in the file, then this one
        let tr = d.trace_history(self.shape, &tr0, &self.tips_cache);
        if tr.is_empty() {
            return;
        }
        let (rx, ry, rw, rh) = r;
        let (fg, grid) = if dark { (0xF0F0F0u32, 0x404048u32) } else { (0x202020u32, 0xD8D8DCu32) };
        let (fsize, ssize) = (fh as f32, (fh - 3).max(11) as f32);
        let col = |m: &str| -> u32 {
            match m {
                "PRSD" => 0x3060C0,
                "PRSD_BB" => 0x209050,
                "Newton-FD" => 0xD03020,
                "Newton-HVP" => 0x8030B0,
                _ => 0x808080,
            }
        };
        // compact layout (no help line, no axis title) in short panels
        let compact = rh < 300;
        let x0 = rx + 72;
        let x1 = rx + rw - 22;
        let y0 = ry + if compact { 2 * (fh + 5) + 16 } else { 3 * fh + 40 };
        let y1 = ry + rh - if compact { fh + 14 } else { 3 * fh + 14 };
        if x1 - x0 < 40 || y1 - y0 < 30 {
            return;
        }
        if rx > 0 {
            frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
        } else {
            frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
        }
        let lg: Vec<f64> = tr.iter().map(|t| t.gpn.max(1e-300).log10()).collect();
        let (mut lo, mut hi) = lg.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        lo = lo.floor();
        hi = hi.ceil().max(lo + 1.0);
        let n = tr.len();
        let px = |k: usize| x0 + ((x1 - x0) as f64 * k as f64 / (n - 1).max(1) as f64).round() as i32;
        let py = |v: f64| y1 - ((y1 - y0) as f64 * (v - lo) / (hi - lo)).round() as i32;
        let step = ((hi - lo) / 8.0).ceil().max(1.0);
        let mut e = lo;
        while e <= hi + 1e-9 {
            let y = py(e);
            for x in x0..=x1 {
                put(g, x, y, grid);
            }
            text(g, x0 - 6, y - fh / 2 + 1, &format!("1e{}", e as i64), ssize, FontKind::Normal, fg, Align::Right);
            e += step;
        }
        // restarts (a new session continues an earlier one): dashed vertical line
        for k in 1..n {
            if tr[k].session != tr[k - 1].session {
                let x = px(k - 1);
                let mut y = y0;
                while y < y1 {
                    for yy in y..(y + 4).min(y1) {
                        put(g, x, yy, if dark { 0x8090A0 } else { 0x7080A0 });
                    }
                    y += 8;
                }
                text(g, x + 3, y0 + 2, "restart", ssize, FontKind::Normal, if dark { 0x8090A0 } else { 0x7080A0 }, Align::Left);
            }
        }
        // re-orientations of the parameter sphere (Ctrl+U, green), C0 changes (Alt+Up/Down, orange) and switches
        // of the C constraint (Alt+C, violet): dashed vertical lines; consecutive ones labelled once
        for (mname, label, col) in [("Reorient", "reorient", if dark { 0x40C060u32 } else { 0x209040u32 }), ("C0", "C0", 0xD07010u32), ("Constraint", "C fix", if dark { 0xB080E0u32 } else { 0x8040C0u32 }), ("Invert", "invert", 0xC02060u32)] {
            for k in 1..n {
                if tr[k].method == mname {
                    let x = px(k);
                    let mut y = y0;
                    while y < y1 {
                        for yy in y..(y + 4).min(y1) {
                            put(g, x, yy, col);
                        }
                        y += 8;
                    }
                    if k + 1 >= n || tr[k + 1].method != mname {
                        let row = match mname {
                            "C0" => 2,
                            "Constraint" => 3,
                            "Invert" => 4,
                            _ => 1,
                        };
                        text(g, x + 3, y0 + row * (fh + 2) + 2, label, ssize, FontKind::Normal, col, Align::Left);
                    }
                }
            }
        }
        // spicule count: label at the first known value, orange tick and new count where it changes
        let orange = 0xD07010u32;
        let mut prev: Option<usize> = None;
        let mut last_label: Option<i32> = None;
        for (k, t) in tr.iter().enumerate() {
            let Some(c) = t.nsp else { continue };
            if prev != Some(c) {
                let x = px(k);
                for yy in y1 - 14..=y1 {
                    put(g, x, yy, orange);
                    put(g, x + 1, yy, orange);
                }
                if prev.is_some() {
                    let mut y = y0;
                    while y < y1 - 14 {
                        put(g, x, y, orange);
                        y += 3;
                    }
                }
                if last_label.map_or(true, |l| x - l > 34) {
                    text(g, x + 3, y1 - 16 - fh, &format!("{c} sp"), ssize, FontKind::Normal, orange, Align::Left);
                    last_label = Some(x);
                }
                prev = Some(c);
            }
        }
        let mut last: Option<(i32, i32)> = None;
        for (k, t) in tr.iter().enumerate() {
            let p = (px(k), py(lg[k]));
            if let Some(q) = last {
                line(g, q.0, q.1, p.0, p.1, if dark { 0x909090 } else { 0xA0A0A0 }, false);
            }
            disc(g, p.0, p.1, 3, col(t.method));
            last = Some(p);
        }
        text(g, rx + 14, ry + 8, "minimisation: |Gp| per step", fsize, FontKind::Normal, fg, Align::Left);
        if !compact {
            text(g, rx + 14, ry + 8 + fh + 5, "s PRSD (blue) \u{b7} S BB (green) \u{b7} n Newton FD (red) \u{b7} N exact (violet) \u{b7} Ctrl+Z undo \u{b7} V save", ssize, FontKind::Normal, fg, Align::Left);
        }
        if let Some(t) = tr.last() {
            let first = &tr[0];
            text(g, rx + 14, ry + 8 + if compact { fh + 5 } else { 2 * (fh + 5) }, &format!("step {} (run {}): E/Es {:.10} ({:+.3e})", n - 1, t.session, t.e_es, t.e_es - first.e_es), fsize, FontKind::Normal, 0xD03020, Align::Left);
        }
        if self.min_busy && !compact {
            if let Some(st) = self.min_status.lock().unwrap().clone() {
                text(g, rx + 14, ry + rh - fh - 8, &format!("running: {st}  (Esc: stop)"), ssize, FontKind::Normal, 0xC07010, Align::Left);
            }
        }
        text(g, x0, y1 + 6, "0", ssize, FontKind::Normal, fg, Align::Center);
        text(g, x1, y1 + 6, &format!("{}", n - 1), ssize, FontKind::Normal, fg, Align::Center);
        if !compact {
            text(g, (x0 + x1) / 2, y1 + fh + 10, "step", ssize, FontKind::Normal, fg, Align::Center);
        }
    }
}

/// the quicklook stored in saved files ($quicklook_png): 400 x 400 pixels, member j in three views (oblique, side,
/// top) coloured by the mean curvature H, and a panel with its numbers (L, C0, A, V, v, C, E, E/Es, |Gp|,
/// spicules, the recorded $LCh snapshots, $StringTrans images, TCT)
pub fn quicklook_image(doc: &Doc, j: usize) -> Option<Image> {
    let (w, h) = (400usize, 400usize);
    let (pw, ph) = (w / 2, h / 2);
    let mut g = Image::new(w, h, [1.0, 1.0, 1.0]);
    let views = [(0.0, DEFAULT_PHI, "oblique"), (0.0, -90.0, "side"), (0.0, 0.0, "top")];
    let fg = 0x202020u32;
    for (k, (th, ph_deg, lab)) in views.iter().enumerate() {
        let (img, _) = doc.render_ex(j, Field::H, pw, ph, crate::render::view_matrix(*th, *ph_deg), 1.0, (0.0, 0.0), Some([1.0, 1.0, 1.0]), None, false, None, &[])?;
        let (ox, oy) = ((k % 2) * pw, (k / 2) * ph);
        for y in 0..ph.min(img.h) {
            for x in 0..pw.min(img.w) {
                g.px[(oy + y) * w + ox + x] = img.px[y * img.w + x];
            }
        }
        text(&mut g, ox as i32 + 6, oy as i32 + 4, lab, 12.0, FontKind::Normal, fg, Align::Left);
    }
    // frames between the panels
    for i in 0..w {
        g.px[ph * w + i] = 0x00C8C8CC;
    }
    for y in 0..h {
        g.px[y * w + pw] = 0x00C8C8CC;
    }
    let s = doc.set.as_ref().ok()?;
    let v = doc.view(j)?;
    let e = &v.energy;
    let n = doc.n_shapes();
    let mut lines: Vec<String> = vec![
        if doc.name.chars().count() > 23 { doc.name.chars().take(22).collect::<String>() + "\u{2026}" } else { doc.name.clone() },
        format!("{} / {}, L = {}{}", if j < n { "member ".to_string() + &(j + 1).to_string() } else { doc.shape_label(j) }, n, s.l, if s.pointsym { " (p.s.)" } else { "" }),
        format!("C0 = {}", crate::rser::fmt_g(doc.c0(j))),
        format!("A = {}  V = {}", crate::rser::fmt_g((e.area * 1e4).round() / 1e4), crate::rser::fmt_g((e.volume * 1e4).round() / 1e4)),
        format!("v = {:.6}   C = {}", e.v_red, crate::rser::fmt_g((e.curv * 1e4).round() / 1e4)),
        format!("E = {} aJ", crate::rser::fmt_sig(e.e, 10)),
        format!("E/Es = {:.8}", e.e / s.par.es),
    ];
    if let Some(gn) = doc.cached_grad(j) {
        lines.push(format!("|Gp| = {:.3e}", gn.gp));
    }
    if let Some(sp) = doc.cached_spicules(j) {
        lines.push(format!("spicules: {}", sp.n));
    }
    let hf = v.field(Field::H).map(crate::render::zlim);
    if let Some((a, b)) = hf {
        lines.push(format!("H: {:.3} .. {:.3} (1-99 %)", a, b));
    }
    if s.n_la > 0 {
        lines.push(format!("$LCh / $LA: {} snapshots", s.n_la));
    }
    if let Some(st) = s.string_trans.as_ref() {
        lines.push(format!("$StringTrans: {} images", st.e.len()));
    }
    lines.push(format!("TCT {}", fmt_hms(doc.tct())));
    lines.push(format!("MemRBCV {}", crate::utc_now().chars().take(16).collect::<String>()));
    let mut y = ph as i32 + 8;
    for (i, l) in lines.iter().enumerate() {
        text(&mut g, pw as i32 + 8, y, l, if i == 0 { 12.0 } else { 11.5 }, if i == 0 { FontKind::Bold } else { FontKind::Normal }, fg, Align::Left);
        y += 15;
    }
    Some(g)
}

/// the quicklook as PNG bytes
pub fn quicklook_png(doc: &Doc, j: usize) -> Option<Vec<u8>> {
    quicklook_image(doc, j).map(|img| crate::render::png_bytes(&img))
}

/// thumbnail image (shape 0, white background)
pub fn thumbnail_image(doc: &Doc, size: u32) -> Option<Image> {
    let n = size.clamp(16, 2048) as usize;
    doc.render_ex(0, Field::H, n, n, crate::render::view_matrix(0.0, DEFAULT_PHI), 1.08, (0.0, 0.0), Some([1.0, 1.0, 1.0]), None, false, None, &[]).map(|x| x.0)
}

// ------------------------------------------------------------------------------------------------
// pixel helpers

fn luminance(c: [f32; 3]) -> f32 {
    0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]
}

#[inline]
fn put(g: &mut Image, x: i32, y: i32, c: u32) {
    if x >= 0 && y >= 0 && (x as usize) < g.w && (y as usize) < g.h {
        g.px[y as usize * g.w + x as usize] = c;
    }
}

fn frame(g: &mut Image, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, t: i32) {
    for k in 0..t {
        for x in x0..=x1 {
            put(g, x, y0 + k, c);
            put(g, x, y1 - k, c);
        }
        for y in y0..=y1 {
            put(g, x0 + k, y, c);
            put(g, x1 - k, y, c);
        }
    }
}

fn dot(g: &mut Image, x: i32, y: i32, r: i32, c: u32) {
    for dy in -r..=r {
        for dx in -r..=r {
            put(g, x + dx, y + dy, c);
        }
    }
}

fn disc(g: &mut Image, x: i32, y: i32, r: i32, c: u32) {
    for dy in -r..=r {
        for dx in -r..=r {
            if dx * dx + dy * dy <= r * r + 1 {
                put(g, x + dx, y + dy, c);
            }
        }
    }
}

fn line(g: &mut Image, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, thick: bool) {
    let (dx, dy) = ((x1 - x0).abs(), -(y1 - y0).abs());
    let (sx, sy) = (if x0 < x1 { 1 } else { -1 }, if y0 < y1 { 1 } else { -1 });
    let (mut x, mut y, mut err) = (x0, y0, dx + dy);
    loop {
        put(g, x, y, c);
        if thick {
            put(g, x, y + 1, c);
            put(g, x + 1, y, c);
        }
        if x == x1 && y == y1 {
            break;
        }
        let e2 = 2 * err;
        if e2 >= dy {
            err += dy;
            x += sx;
        }
        if e2 <= dx {
            err += dx;
            y += sy;
        }
    }
}

fn blend_rect(g: &mut Image, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, a: f32) {
    let (cr, cg, cb) = (((c >> 16) & 255) as f32, ((c >> 8) & 255) as f32, (c & 255) as f32);
    for y in y0.max(0)..y1.min(g.h as i32) {
        for x in x0.max(0)..x1.min(g.w as i32) {
            let p = &mut g.px[y as usize * g.w + x as usize];
            let v = *p;
            let (r, gg, b) = (((v >> 16) & 255) as f32, ((v >> 8) & 255) as f32, (v & 255) as f32);
            let m = |o: f32, n: f32| (o * (1.0 - a) + n * a) as u32;
            *p = (m(r, cr) << 16) | (m(gg, cg) << 8) | m(b, cb);
        }
    }
}

// ------------------------------------------------------------------------------------------------
// text (DejaVu fonts embedded; Bitstream Vera / DejaVu licence in fonts/LICENSE-DejaVu.txt)

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum FontKind {
    Normal,
    Bold,
    Mono,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Align {
    Left,
    Center,
    Right,
}

struct Fonts {
    f: [fontdue::Font; 3],
}

fn fonts() -> &'static Fonts {
    static F: OnceLock<Fonts> = OnceLock::new();
    F.get_or_init(|| {
        let load = |b: &[u8]| fontdue::Font::from_bytes(b, fontdue::FontSettings::default()).expect("embedded font");
        Fonts {
            f: [
                load(include_bytes!("../fonts/DejaVuSans.ttf")),
                load(include_bytes!("../fonts/DejaVuSans-Bold.ttf")),
                load(include_bytes!("../fonts/DejaVuSansMono.ttf")),
            ],
        }
    })
}

type GlyphKey = (char, u32, u8);
type Glyph = (fontdue::Metrics, Vec<u8>);

fn glyph_cache() -> &'static Mutex<HashMap<GlyphKey, Arc<Glyph>>> {
    static C: OnceLock<Mutex<HashMap<GlyphKey, Arc<Glyph>>>> = OnceLock::new();
    C.get_or_init(|| Mutex::new(HashMap::new()))
}

fn glyph(c: char, size: f32, kind: FontKind) -> Arc<Glyph> {
    let key = (c, (size * 4.0) as u32, kind as u8);
    if let Some(g) = glyph_cache().lock().unwrap().get(&key) {
        return g.clone();
    }
    let g = Arc::new(fonts().f[kind as usize].rasterize(c, size));
    let mut cache = glyph_cache().lock().unwrap();
    if cache.len() > 20000 {
        cache.clear();
    }
    cache.insert(key, g.clone());
    g
}

/// width of a text in pixels
pub fn text_width(s: &str, size: f32, kind: FontKind) -> i32 {
    s.chars().map(|c| glyph(c, size, kind).0.advance_width).sum::<f32>().round() as i32
}

/// draw text; (x, y) = anchor at the top of the text line
pub fn text(g: &mut Image, x: i32, y: i32, s: &str, size: f32, kind: FontKind, color: u32, align: Align) -> i32 {
    let wdt = text_width(s, size, kind);
    let mut pen = match align {
        Align::Left => x as f32,
        Align::Center => x as f32 - wdt as f32 / 2.0,
        Align::Right => (x - wdt) as f32,
    };
    let ascent = fonts().f[kind as usize].horizontal_line_metrics(size).map(|m| m.ascent).unwrap_or(size * 0.8);
    let base = y as f32 + ascent;
    let (cr, cg, cb) = (((color >> 16) & 255) as f32, ((color >> 8) & 255) as f32, (color & 255) as f32);
    for c in s.chars() {
        let gl = glyph(c, size, kind);
        let (m, bmp) = (&gl.0, &gl.1);
        let gx = (pen + m.xmin as f32).round() as i32;
        let gy = (base - m.ymin as f32 - m.height as f32).round() as i32;
        for row in 0..m.height {
            let yy = gy + row as i32;
            if yy < 0 || yy as usize >= g.h {
                continue;
            }
            for col in 0..m.width {
                let a = bmp[row * m.width + col] as f32 / 255.0;
                if a <= 0.0 {
                    continue;
                }
                let xx = gx + col as i32;
                if xx < 0 || xx as usize >= g.w {
                    continue;
                }
                let p = &mut g.px[yy as usize * g.w + xx as usize];
                let v = *p;
                let (r, gg, b) = (((v >> 16) & 255) as f32, ((v >> 8) & 255) as f32, (v & 255) as f32);
                let mix = |o: f32, n: f32| (o * (1.0 - a) + n * a).round().clamp(0.0, 255.0) as u32;
                *p = (mix(r, cr) << 16) | (mix(gg, cg) << 8) | mix(b, cb);
            }
        }
        pen += m.advance_width;
    }
    wdt
}

/// seconds as "12.3 s", "4 min 05 s" or "2 h 03 min 04 s"
pub fn fmt_hms(t: f64) -> String {
    let t = t.max(0.0) + 0.0; // no "-0.0"
    if t < 60.0 {
        return format!("{t:.1} s");
    }
    let s = t.round() as u64;
    if s < 3600 {
        format!("{} min {:02} s", s / 60, s % 60)
    } else {
        format!("{} h {:02} min {:02} s", s / 3600, (s % 3600) / 60, s % 60)
    }
}

/// one line with the area estimate of [crate::regions::Regions] (mode 1: Ctrl+S, 2: Ctrl+R)
pub fn regions_line(r: &crate::regions::Regions, mode: u8) -> String {
    let key = if mode == 2 { "Ctrl+R, tips" } else { "Ctrl+S, H \u{3b1} \u{3b2}" };
    if !r.fitted {
        return format!("areas ({key}): no spicules \u{2013} non-spiculated 100 %");
    }
    format!(
        "areas ({key}): spiculated {:.1} % (red) \u{b7} transition {:.1} % (yellow) \u{b7} non-spiculated {:.1} % (green) \u{b7} soft {:.1} %",
        100.0 * r.frac[2],
        100.0 * r.frac[1],
        100.0 * r.frac[0],
        100.0 * r.soft
    )
}

/// animated GIF (looping) of frames 0xRRGGBB, `delay` in 1/100 s; colour quantisation of the frames in parallel;
/// returns the file size
pub fn write_gif(out: &std::path::Path, frames: Vec<Vec<u32>>, w: usize, h: usize, delay: u16) -> std::io::Result<u64> {
    let (wu, hu) = (w.min(65535) as u16, h.min(65535) as u16);
    let nt = crate::geom::nthreads().max(1);
    let file = std::fs::File::create(out)?;
    let mut enc = gif::Encoder::new(std::io::BufWriter::new(file), wu, hu, &[]).map_err(std::io::Error::other)?;
    enc.set_repeat(gif::Repeat::Infinite).map_err(std::io::Error::other)?;
    // in batches of 2 x threads: quantised side by side, written in order, the source frames freed as they go
    let mut src: Vec<Option<Vec<u32>>> = frames.into_iter().map(Some).collect();
    let total = src.len();
    let mut start = 0;
    while start < total {
        let end = (start + 2 * nt).min(total);
        let slots: Vec<Mutex<Option<Vec<u32>>>> = src[start..end].iter_mut().map(|f| Mutex::new(f.take())).collect();
        let done: Vec<Mutex<Option<gif::Frame<'static>>>> = (start..end).map(|_| Mutex::new(None)).collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let work = || loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= slots.len() {
                break;
            }
            let Some(px) = slots[i].lock().unwrap().take() else { continue };
            let mut rgba: Vec<u8> = Vec::with_capacity(w * h * 4);
            for &p in &px {
                rgba.extend_from_slice(&[(p >> 16) as u8, (p >> 8) as u8, p as u8, 255]);
            }
            drop(px);
            let mut f = gif::Frame::from_rgba_speed(wu, hu, &mut rgba, 10);
            f.delay = delay;
            *done[i].lock().unwrap() = Some(f);
        };
        std::thread::scope(|sc| {
            for _ in 1..nt {
                sc.spawn(&work);
            }
            work();
        });
        for f in done {
            if let Some(fr) = f.into_inner().unwrap() {
                enc.write_frame(&fr).map_err(std::io::Error::other)?;
            }
        }
        start = end;
    }
    drop(enc);
    Ok(std::fs::metadata(out)?.len())
}

/// info lines of the SEN reference shape (Ctrl+F)
fn ref_lines(d: &Doc) -> Vec<String> {
    let mut l = vec!["SEN reference shape (Ctrl+F: back to the members)".to_string()];
    if let Ok(s) = &d.set {
        let a = s.aref;
        // semi-axes of the ellipsoid: lengths of the columns of the l = 1 coefficient block (Y_1m normalisation)
        let ax: Vec<f64> = (0..3).map(|c| (0..3).map(|r| a[r][c] * a[r][c]).sum::<f64>().sqrt() * 0.488602511902919).collect();
        l.push(format!("ellipsoid of the l = 1 rows of ARef, semi-axes {:.4} {:.4} {:.4} (x, y, z)", ax[0], ax[1], ax[2]));
        if let Some(v) = d.reference_view() {
            l.push(format!("A_ref = {:.4}   V_ref = {:.4}", v.energy.area, v.energy.volume));
        }
        l.push(if s.sen { format!("used for Ws: {}", d.min_model().map(|m| m.info.clone()).unwrap_or_default()) } else { "not used: the object has no $ref (Ws = 0); Shift+Ctrl+F inserts the standard one".into() });
    }
    l
}

/// state of the mixed-precision option, for the info panel and messages
pub fn precision_line() -> String {
    if crate::geom::precision_mixed() {
        format!("precision: mixed \u{2013} s, S and string steps with float32 basis tables while |Gp| > {:.0e}, then float64; sums, constraints and saved values float64   Alt+P off", crate::geom::mixed_switch())
    } else {
        "precision: float64 (Alt+P: mixed)".into()
    }
}

/// the keyboard help of Alt+H: sections of (keys, action)
pub const HELP_KEYS: &[(&str, &[(&str, &str)])] = &[
    (
        "View",
        &[
            ("left drag", "rotate"),
            ("right drag, Shift+drag", "pan"),
            ("wheel, + / \u{2212}", "zoom"),
            ("double click, R", "reset the view"),
            ("\u{2191} \u{2193}", "elevation"),
            ("F", "colour: H \u{2192} \u{3b1} \u{2192} \u{3b2} \u{2192} none"),
            ("I", "info overlay"),
            ("X, left+middle drag", "cross-section"),
            ("T", "spicule tip markers"),
            ("Q / Alt+Q", "spicule tracks / steps \u{2194} frames"),
            ("Ctrl+T", "tip traces (pink)"),
            ("Alt+Z", "pole axis + reference axis"),
            ("Ctrl+F", "SEN reference shape"),
            ("Ctrl+S / Ctrl+R", "spiculated areas: mixture / tips"),
            ("Ctrl+P", "(H, \u{3b1}, \u{3b2}) scatter plot"),
            ("Alt+H", "this help"),
        ],
    ),
    (
        "Chain and plots",
        &[
            ("\u{2190} \u{2192}, PgUp PgDn", "previous / next member"),
            ("Home / End", "first / last member"),
            ("Shift+\u{2190} \u{2192}", "$LA snapshots"),
            ("click / drag in the plot", "jump to a member"),
            ("E", "quantity: E/Es, Wb, Ws, C, v, Nsp"),
            ("P", "energy plot on / off"),
            ("Space", "|Gp| plot \u{2194} energy plot"),
            ("Shift+Space", "play the chain"),
            ("Shift+X", "x axis: C0 \u{2192} s \u{2192} C"),
            ("Ctrl+N", "energies without the C0 terms"),
            ("Ctrl+B", "baseline plot"),
            ("Ctrl+D", "gradient spectrum per degree l"),
            ("Ctrl+\u{2190} \u{2192}", "plot width"),
        ],
    ),
    (
        "Minimisation",
        &[
            ("s", "PRSD step"),
            ("S", "PRSD_BB (10 BB steps)"),
            ("n / N", "Newton: FD Hessian / exact H\u{b7}v"),
            ("digits, then s S n N", "repeat count, e.g. 9S"),
            ("Esc", "stop after this step / clear count"),
            ("Ctrl+Z", "undo the last step"),
            ("Ctrl+0 / 1 / 4", "Sobolev weights: power 0 / 1 / 2"),
            ("Ctrl+2 / Ctrl+Shift+2", "Hessian weights per (l, m) / per l"),
            ("Ctrl+3", "physical weights"),
            ("Alt+E", "moduli, reference, A / V / C targets, C0 + estimate"),
            ("Alt+N", "lowest modes of the constrained Hessian, animated; \u{2191}\u{2193} next mode, Alt+A arrows"),
            ("Alt+I (+Shift)", "invert the member in a sphere (inside out), C0 \u{2192} \u{2212}C0 (Shift: about the largest inscribed ball)"),
            ("Alt+PgUp / PgDn (+Shift)", "C target \u{b1} 0.1 (\u{b1} 0.01)"),
            ("Ctrl+G", "grid: Fibonacci \u{2194} Gauss\u{2013}Legendre"),
            ("Alt+C", "C constraint: auto \u{2192} off \u{2192} on"),
            ("Alt+P", "mixed precision on / off"),
            ("Alt+\u{2191} \u{2193} (+Shift)", "C0 \u{b1} 0.1 (\u{b1} 0.01)"),
            ("Ctrl+U", "rotate parameter sphere (arrows)"),
        ],
    ),
    (
        "Langevin / MALA",
        &[
            ("Ctrl+J", "run (count = steps, default 1000)"),
            ("Alt+J", "MALA \u{2194} unadjusted Langevin"),
            ("Shift+J", "E-over-steps plot on / off"),
            ("Ctrl+L / Ctrl+M", "with the plot on: trajectory of the member"),
            ("count Ctrl+L / M", "frames of a trajectory (default 200)"),
        ],
    ),
    (
        "Members",
        &[
            ("Shift+I", "insert after the current member"),
            ("A / a", "add after the last / before the first"),
            ("Ctrl+Shift+A / Ctrl+A", "copy last / first with C0 \u{b1} 0.05"),
            ("Del Del", "remove the current member"),
            ("Shift+Ctrl+F", "insert the standard SEN reference"),
        ],
    ),
    (
        "String",
        &[
            ("Ctrl+K", "new string (count = iterations)"),
            ("Ctrl+Shift+K", "continue the string"),
            ("k Ctrl+H", "refine N \u{2192} 2N\u{2212}1, then k iterations"),
            ("Alt+K", "perpendicular \u{2194} full gradient"),
        ],
    ),
    (
        "Files and export",
        &[
            ("O", "open a file (window)"),
            ("V", "save the object (.qs2)"),
            ("W", "save the current member"),
            ("Ctrl+E", "coefficients as .rds"),
            ("Ctrl+Shift+S", "PNG"),
            ("Alt+O / Alt+Shift+O", ".obj: Fibonacci / Gauss\u{2013}Legendre"),
            ("Ctrl+M / Ctrl+Shift+M", "GIF: 3D / with plot (members, or trajectory)"),
            ("Ctrl+L / Ctrl+Shift+L", "GIF dry run"),
            ("C", "copy the info to the clipboard"),
            ("Ctrl+Q", "quit"),
        ],
    ),
    (
        "Experimental (results not validated)",
        &[
            ("Alt+Shift+N", "EXPERIMENTAL: (mode display) saddles, minima along the mode, string"),
            ("Alt+F (+Shift)", "EXPERIMENTAL: fit C0, Ka, mu to make the shape an equilibrium (Shift: apply the fit)"),
            ("--explore DIR", "EXPERIMENTAL (command line): recursive search of minima and saddles along the modes"),
            ("--mode-string, --fit-params", "EXPERIMENTAL (command line): Alt+Shift+N / Alt+F without window"),
        ],
    ),
];

/// prefix of the info lines, messages and help entries of experimental tools (drawn in red)
pub const EXPERIMENTAL: &str = "EXPERIMENTAL";

/// red for experimental entries
fn experimental_color(dark: bool) -> u32 {
    if dark {
        0xFF6A6A
    } else {
        0xC81E1E
    }
}

/// draw the keyboard help over the whole image: sections in columns (as many as fit), scrolled by `scroll` pixels;
/// returns the scroll offset clamped to the content
fn draw_help(g: &mut Image, scroll: i32, dark: bool, small: bool) -> i32 {
    let (w, h) = (g.w as i32, g.h as i32);
    let (fg, dim, accent, bg) = if dark { (0xF0F0F0u32, 0xA0A0A8u32, 0x90C0FFu32, 0x18181Cu32) } else { (0x202020u32, 0x606068u32, 0x305090u32, 0xFFFFFFu32) };
    blend_rect(g, 0, 0, w, h, bg, 1.0);
    let fh = if small { 13 } else { 15 };
    let (fs, hs) = (fh as f32, (fh + 2) as f32);
    let lh = fh + 5;
    let margin = 16;
    let gap = 28;
    let sec_lines: Vec<i32> = HELP_KEYS.iter().map(|(_, it)| it.len() as i32 + 2).collect();
    // sections in order to k columns, balanced by lines
    let split = |k: usize| -> Vec<Vec<usize>> {
        let total: i32 = sec_lines.iter().sum();
        let per = (total + k as i32 - 1) / k as i32;
        let mut cols: Vec<Vec<usize>> = vec![Vec::new(); k];
        let (mut c, mut used) = (0usize, 0i32);
        for (i, &n) in sec_lines.iter().enumerate() {
            if used > 0 && used + n / 2 > per && c + 1 < k {
                c += 1;
                used = 0;
            }
            cols[c].push(i);
            used += n;
        }
        cols.retain(|c| !c.is_empty());
        cols
    };
    // width of the keys and action columns of a set of sections
    let widths = |secs: &[usize]| -> (i32, i32) {
        let it = || secs.iter().flat_map(|&i| HELP_KEYS[i].1.iter());
        (it().map(|(k, _)| text_width(k, fs, FontKind::Bold)).max().unwrap_or(0), it().map(|(_, a)| text_width(a, fs, FontKind::Normal)).max().unwrap_or(0).max(text_width(HELP_KEYS[secs[0]].0, hs, FontKind::Bold)))
    };
    // as many columns (up to 3) as fit the width
    let (cols, cw) = (1..=3)
        .rev()
        .map(|k| {
            let cols = split(k);
            let cw: Vec<(i32, i32)> = cols.iter().map(|c| widths(c)).collect();
            (cols, cw)
        })
        .find(|(_, cw)| cw.iter().map(|(a, b)| a + 14 + b).sum::<i32>() + gap * (cw.len() as i32 - 1) <= w - 2 * margin)
        .unwrap_or_else(|| {
            let cols = split(1);
            let cw = vec![widths(&cols[0])];
            (cols, cw)
        });
    let content_h = cols.iter().map(|cs| cs.iter().map(|&i| sec_lines[i]).sum::<i32>()).max().unwrap_or(0) * lh;
    // title line; the hint goes to its right, or below it in narrow windows
    let tw = text_width("Keyboard shortcuts", hs, FontKind::Bold);
    let hint_of = |scrolls: bool| format!("Alt+H or Esc: close{}", if scrolls { "  \u{b7}  \u{2191} \u{2193} PgUp PgDn wheel: scroll  \u{b7}  other keys close it and act" } else { "  \u{b7}  other keys close it and act" });
    let hsz = (fh - 2) as f32;
    let wide = w - 2 * margin - tw - 20 >= text_width(&hint_of(true), hsz, FontKind::Normal);
    let top = margin + lh + 10 + if wide { 0 } else { lh };
    let view_h = h - top - margin;
    let scroll = scroll.clamp(0, (content_h - view_h).max(0));
    let total_w = cw.iter().map(|(a, b)| a + 14 + b).sum::<i32>() + gap * (cw.len() as i32 - 1);
    let mut x = ((w - total_w) / 2).max(margin);
    for (cs, &(kw, aw)) in cols.iter().zip(&cw) {
        let mut y = top - scroll;
        for &i in cs {
            let (title, items) = HELP_KEYS[i];
            if y >= top - 2 && y + lh <= h {
                text(g, x, y, title, hs, FontKind::Bold, if title.starts_with("Experimental") { experimental_color(dark) } else { accent }, Align::Left);
            }
            y += lh + 3;
            for (k, a) in items.iter() {
                if y >= top - 2 && y + lh <= h {
                    let c = if a.starts_with(EXPERIMENTAL) { experimental_color(dark) } else { fg };
                    text(g, x + kw, y, k, fs, FontKind::Bold, c, Align::Right);
                    text(g, x + kw + 14, y, a, fs, FontKind::Normal, c, Align::Left);
                }
                y += lh;
            }
            y += lh - 3;
        }
        x += kw + 14 + aw + gap;
    }
    // title bar over the scrolled content
    blend_rect(g, 0, 0, w, top - 4, bg, 1.0);
    text(g, margin, margin - 4, "Keyboard shortcuts", hs, FontKind::Bold, fg, Align::Left);
    let hint = hint_of(content_h > view_h);
    if wide {
        text(g, w - margin, margin - 2, &hint, hsz, FontKind::Normal, dim, Align::Right);
    } else {
        text(g, margin, margin - 4 + lh + 2, &hint, hsz, FontKind::Normal, dim, Align::Left);
    }
    scroll
}

/// frames of a trajectory GIF / dry run (Ctrl+M / Ctrl+L) unless a count is typed
pub const GIF_FRAMES: usize = 200;

/// fields of the parameter dialog (Alt+E): name, description
const PARAM_FIELDS: [(&str, &str); 11] = [
    ("K_b", "bending modulus (aJ)"),
    ("K_ADE", "area-difference elasticity (aJ)"),
    ("Ka", "area-stretch modulus of the SEN (aJ/\u{b5}m\u{b2})"),
    ("mu", "shear modulus of the SEN (aJ/\u{b5}m\u{b2})"),
    ("ref x", "x coefficient of ARef (l = 1)"),
    ("ref y", "y coefficient of ARef (l = 1)"),
    ("ref z", "z coefficient of ARef (l = 1)"),
    ("A target", "Area constraint target"),
    ("V target", "Volume constraint target"),
    ("C target", "C constraint target (empty: none, C follows Alt+C)"),
    ("C0", "spontaneous curvature of the member"),
];

/// actions of the parameter dialog (keys and mouse)
#[derive(Clone, Copy, Debug)]
enum PAct {
    Field(usize),
    Std(usize),
    AllStd,
    Apply,
    Cancel,
}

/// state of the parameter dialog: the texts of the fields, the selected field, whether typing replaces the text,
/// an error, and the clickable rectangles of the last drawing
#[derive(Clone, Debug)]
pub struct ParamEdit {
    vals: [String; 11],
    sel: usize,
    fresh: bool,
    err: Option<String>,
    hits: Vec<(i32, i32, i32, i32, PAct)>,
    /// the member whose targets are edited
    member: usize,
    /// (lam_C, C0 estimate, |Gp| with A, V, C) of the member at opening
    c0est: Option<(f64, f64, f64, f64)>,
}

/// a button: frame and centred label; returns its rectangle
fn button(g: &mut Image, x: i32, y: i32, label: &str, size: f32, fg: u32, bg: u32, border: u32) -> (i32, i32, i32, i32) {
    let w = text_width(label, size, FontKind::Normal) + 16;
    let h = size as i32 + 10;
    blend_rect(g, x, y, x + w, y + h, bg, 1.0);
    frame(g, x, y, x + w - 1, y + h - 1, border, 1);
    text(g, x + w / 2, y + 4, label, size, FontKind::Normal, fg, Align::Center);
    (x, y, x + w, y + h)
}

/// the parameter dialog (Alt+E) over the window; records the clickable areas in `pe.hits`
fn draw_params(g: &mut Image, pe: &mut ParamEdit, d: Option<&Doc>, dark: bool, small: bool) {
    let (w, h) = (g.w as i32, g.h as i32);
    let (fg, dim, accent, bg, field_bg, sel_bg, btn_bg) = if dark { (0xF0F0F0u32, 0xA0A0A8u32, 0x90C0FFu32, 0x202024u32, 0x303036u32, 0x2A4060u32, 0x34343C) } else { (0x202020u32, 0x606068u32, 0x305090u32, 0xFFFFFFu32, 0xF0F0F4u32, 0xDCE6F8u32, 0xEAEAF0) };
    let fh = if small { 13 } else { 15 };
    let (fs, hs, ss) = (fh as f32, (fh + 2) as f32, (fh - 2) as f32);
    let lh = fh + 14;
    let sen = d.and_then(|d| d.set.as_ref().ok()).map_or(false, |s| s.sen);
    let nf = PARAM_FIELDS.len() as i32;
    let bw = (w - 32).min(880).max(240);
    let bh = (nf + 6) * lh + 20;
    let (x0, y0) = ((w - bw) / 2, ((h - bh) / 2).max(8));
    pe.hits.clear();
    blend_rect(g, 0, 0, w, h, if dark { 0x000000 } else { 0x808080 }, 0.35);
    blend_rect(g, x0, y0, x0 + bw, y0 + bh, bg, 1.0);
    frame(g, x0, y0, x0 + bw - 1, y0 + bh - 1, accent, 1);
    text(g, x0 + 16, y0 + 12, "Elastic parameters and SEN reference", hs, FontKind::Bold, fg, Align::Left);
    let kw = 84;
    let fw = 130;
    for (i, (name, desc)) in PARAM_FIELDS.iter().enumerate() {
        let y = y0 + 12 + lh + 8 + i as i32 * lh + if i >= 10 { 24 } else if i >= 7 { 16 } else if i >= 4 { 8 } else { 0 };
        text(g, x0 + 16 + kw, y + 4, name, fs, FontKind::Bold, fg, Align::Right);
        let fx = x0 + 16 + kw + 12;
        blend_rect(g, fx, y, fx + fw, y + lh - 6, if i == pe.sel { sel_bg } else { field_bg }, 1.0);
        if i == pe.sel {
            frame(g, fx, y, fx + fw - 1, y + lh - 7, accent, 1);
        }
        pe.hits.push((fx, y, fx + fw, y + lh - 6, PAct::Field(i)));
        let t = &pe.vals[i];
        text(g, fx + 6, y + 4, t, fs, FontKind::Mono, fg, Align::Left);
        if i == pe.sel {
            let cx = fx + 6 + text_width(t, fs, FontKind::Mono) + 1;
            for yy in y + 3..y + lh - 9 {
                put(g, cx, yy, fg);
            }
        }
        let r = button(g, fx + fw + 8, y - 1, if i == 10 { "estimate" } else if i >= 7 { "present" } else { "standard" }, ss, fg, btn_bg, if dark { 0x606068 } else { 0xA0A0A8 });
        pe.hits.push((r.0, r.1, r.2, r.3, PAct::Std(i)));
        let mut dsc = if i == 10 {
            match pe.c0est {
                Some((l0, ce, gp, lc)) => format!("\u{3bb}_C(C0=0) / K_b = {}  (\u{3bb}_C(0) {:.4e}, \u{3bb}_C(C0) {:.1e}, |Gp| {:.1e}{})", crate::rser::fmt_g((ce * 1e6).round() / 1e6), l0, lc, gp, if gp > 1e-3 { ": not stationary, rough" } else { "" }),
                None => "C0 of the member (no estimate: no minimisation model)".into(),
            }
        } else if i >= 7 {
            let (av, cc) = d.map(|d| View::present_avc(d, pe.member)).unwrap_or(([f64::NAN; 2], f64::NAN));
            format!("{desc}, member {}  (present {})", pe.member + 1, crate::rser::fmt_g([av[0], av[1], cc][i - 7]))
        } else {
            format!("{desc}  (standard {})", crate::rser::fmt_g(View::param_standard(i)))
        };
        if (4..7).contains(&i) {
            dsc = match t.trim().parse::<f64>() {
                Ok(v) if sen => format!("{desc}: semi-axis {:.4} \u{b5}m  (standard {})", v * 0.488602511902919, crate::rser::fmt_g(View::param_standard(i))),
                _ if !sen => "no SEN reference (Shift+Ctrl+F inserts one)".into(),
                _ => desc.to_string(),
            };
        }
        text(g, r.2 + 10, y + 4, &dsc, ss, FontKind::Normal, dim, Align::Left);
    }
    let yb = y0 + 12 + lh + 8 + nf * lh + 30;
    if let Some(e) = &pe.err {
        text(g, x0 + 16, yb, e, fs, FontKind::Normal, 0xD03020, Align::Left);
    }
    let by = yb + lh;
    let border = if dark { 0x606068 } else { 0xA0A0A8 };
    let r = button(g, x0 + 16, by, "all standard", ss, fg, btn_bg, border);
    pe.hits.push((r.0, r.1, r.2, r.3, PAct::AllStd));
    let r2 = button(g, x0 + bw - 16 - 120, by, "Cancel (Esc)", ss, fg, btn_bg, border);
    pe.hits.push((r2.0, r2.1, r2.2, r2.3, PAct::Cancel));
    let r3 = button(g, r2.0 - 12 - 120, by, "Apply (Enter)", ss, fg, sel_bg, accent);
    pe.hits.push((r3.0, r3.1, r3.2, r3.3, PAct::Apply));
    text(g, x0 + 16, by + lh + 4, "\u{2191} \u{2193} Tab: field \u{b7} digits . - E: number \u{b7} Backspace, Del \u{b7} S: standard / present / estimate for the selected field", ss, FontKind::Normal, dim, Align::Left);
    text(g, x0 + 16, by + 2 * lh - 2, "Enter / Apply: energies and the SEN reference (from the new ARef) recomputed \u{b7} Esc / Cancel: unchanged", ss, FontKind::Normal, dim, Align::Left);
}
