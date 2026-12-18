//! memrbcv-core: read MemRBC shape objects (MemRBC 0.7.0 / MemRBC4 / MemRBC.CUDA) from .qs2 / .rds / .RData
//! files without R, evaluate geometry and energy as the R package MemRBCV, and render them in software.

pub mod geom;
pub mod qdata;
pub mod render;
pub mod rser;
pub mod shapes;
pub mod spicules;
pub mod minimize;
pub mod hvp;
pub mod rwrite;
pub mod regions;
pub mod string;
pub mod langevin;
pub mod autosave;
pub mod explore;
#[cfg(windows)]
pub mod winview;
#[cfg(any(target_os = "linux", target_os = "macos"))]
pub mod linview;
pub mod ui;

use geom::{Basis, GradNorms, Grid, Model, ShapeEval};
use render::{Image, RenderOpts};
use shapes::ShapeSet;
use std::sync::{Arc, OnceLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Field {
    H,
    Alpha,
    Beta,
    None,
}

impl Field {
    pub fn next(self) -> Field {
        match self {
            Field::H => Field::Alpha,
            Field::Alpha => Field::Beta,
            Field::Beta => Field::None,
            Field::None => Field::H,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Field::H => "mean curvature H",
            Field::Alpha => "SEN area dilation \u{3b1}",
            Field::Beta => "SEN shear \u{3b2}",
            Field::None => "no colouring",
        }
    }
    pub fn parse(s: &str) -> Option<Field> {
        Some(match s.to_ascii_lowercase().as_str() {
            "h" | "curv" | "curvature" => Field::H,
            "alpha" | "a" => Field::Alpha,
            "beta" | "b" => Field::Beta,
            "none" | "grey" | "gray" => Field::None,
            _ => return None,
        })
    }
}

/// geometry of one shape prepared for display
pub struct ShapeView {
    pub x: Vec<[f32; 3]>,
    pub normals: Vec<[f32; 3]>,
    pub h: Vec<f32>,
    /// Gaussian curvature per vertex
    pub kg: Vec<f32>,
    pub alpha: Vec<f32>,
    pub beta: Vec<f32>,
    pub radius: f32,
    /// bounding box centre
    pub center: [f32; 3],
    pub energy: geom::Energy,
}

impl ShapeView {
    pub fn field(&self, f: Field) -> Option<&[f32]> {
        match f {
            Field::H => Some(&self.h),
            Field::Alpha => Some(&self.alpha),
            Field::Beta => Some(&self.beta),
            Field::None => None,
        }
    }
}

/// C constraint mode of the minimisation (Alt+C, `--fix-c auto|on|off`)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CMode {
    /// inner members of a chain with equal C0 (not strings)
    Auto,
    /// every member being minimised
    On,
    /// never
    Off,
}

static C_MODE: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(0);

pub fn set_c_mode(m: CMode) {
    C_MODE.store(
        match m {
            CMode::Auto => 0,
            CMode::On => 1,
            CMode::Off => 2,
        },
        std::sync::atomic::Ordering::Relaxed,
    );
}

pub fn c_mode() -> CMode {
    match C_MODE.load(std::sync::atomic::Ordering::Relaxed) {
        1 => CMode::On,
        2 => CMode::Off,
        _ => CMode::Auto,
    }
}

impl CMode {
    pub fn parse(s: &str) -> Option<CMode> {
        match s {
            "auto" => Some(CMode::Auto),
            "on" => Some(CMode::On),
            "off" => Some(CMode::Off),
            _ => None,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            CMode::Auto => "auto",
            CMode::On => "on",
            CMode::Off => "off",
        }
    }
    /// Alt+C cycles auto -> off -> on -> auto
    pub fn next(self) -> CMode {
        match self {
            CMode::Auto => CMode::Off,
            CMode::Off => CMode::On,
            CMode::On => CMode::Auto,
        }
    }
}

pub struct Doc {
    pub name: String,
    pub format: String,
    pub obj_name: Option<String>,
    pub other_names: Vec<String>,
    pub structure: String,
    structures: Vec<String>,
    pub set: Result<ShapeSet, String>,
    model: Option<Model>,
    disp: Option<Model>,
    /// per shape: (possibly edited) coefficients and lazily computed results; replaced as a whole on edits
    entries: Vec<std::sync::RwLock<Arc<Entry>>>,
    /// model on the stored grid of the object (spicule count), with the mesh neighbours
    sp_model: Option<(Model, Vec<Vec<u32>>)>,
    sp_disp_nb: OnceLock<Vec<Vec<u32>>>,
    pub sp_settings: spicules::SpiculeSettings,
    /// minimisation model (None inside: not yet built); replaced when the Sobolev weights are recomputed
    min_model: std::sync::RwLock<Option<Option<Arc<minimize::MinModel>>>>,
    /// Sobolev weights recomputed in the viewer (written to $basis on saving)
    pub weights_new: std::sync::Mutex<Option<minimize::Weights>>,
    /// the object's $basis list in the payload (to write new Sobolev weights)
    basis_span: Option<TopSpan>,
    /// the object's $StringTrans list in the payload (to add fields MemRBC.CUDA needs to strings of older viewers)
    st_span: Option<TopSpan>,
    /// shapes mirrored in z on loading because their volume was negative
    pub orient_note: Option<String>,
    /// Shift+Ctrl+F inserted the standard SEN reference (written to $ref on saving)
    pub ref_new: bool,
    /// elastic moduli changed in the parameter dialog (Alt+E): written into $par on saving
    pub par_new: bool,
    /// constraint targets edited in the viewer: written into $target on saving
    pub targets_new: bool,
    /// payload offsets of the $par elements (name, offset of the double)
    par_off: Vec<(String, usize)>,
    /// the reference shape as a surface (Ctrl+F)
    ref_view: OnceLock<Arc<ShapeView>>,
    /// Ctrl+G: energies and minimisation on the other kind of grid (Fibonacci <-> Gauss-Legendre)
    grid_alt: std::sync::atomic::AtomicBool,
    /// the file's R serialization stream and container (to write the object back), and per shape the byte offset of
    /// its coefficient vector in it with the index of the first element
    source: Option<rser::Source>,
    shape_off: Vec<Option<(usize, usize)>>,
    /// MemChain: byte offsets of the per-member data in the payload, to write inserted members back
    chain_off: Option<ChainOff>,
    /// recorded inversions per member (Alt+I; InvRec vectors), saved as $inversion
    inversions: std::sync::Mutex<std::collections::HashMap<usize, Vec<f64>>>,
    /// total computation time (s) recorded in the file ($TCT, else the summed minimisation times), and the process
    /// computation time (autosave::process_seconds) when the file was loaded: TCT = tct_file + process - tct_start
    tct_file: f64,
    tct_start: f64,
    /// the member drawn in the quicklook PNG of a saved file (the window sets its current member)
    pub ql_member: std::sync::atomic::AtomicUsize,
    /// per main shape: its column in the file (None: inserted in the viewer)
    main_src: Vec<Option<usize>>,
    /// number of main shapes in the file
    n_file: usize,
    /// part of the names of saved files describing a selection of members (e.g. "keep-C0_10_11")
    pub save_tag: Option<String>,
    /// third constraint on C for the inner members of chains with equal C0 (switched off for strings)
    pub c_constraint: bool,
    /// string (minimum energy path) of the members, set up with Ctrl+K / --string; saved as $StringTrans
    pub string_run: std::sync::Mutex<Option<string::StringRun>>,
    /// the $StringTrans of the file is outdated (a new string was set up): replaced on saving (NULL without result)
    pub replace_stringtrans: bool,
    /// last Langevin / MALA run of this session (saved as $Langevin)
    pub langevin: std::sync::Mutex<Option<Arc<langevin::Run>>>,
    /// snapshots of this session's Langevin runs (appended to $LCh on saving)
    pub lch_new: std::sync::Mutex<Vec<langevin::Snapshot>>,
    /// where the object's top-level list sits in the payload (to add / replace $spicule_tracks)
    top: Option<TopSpan>,
    /// interactive minimisation per shape (state, undo, trace)
    pub sessions: std::sync::Mutex<std::collections::HashMap<usize, Arc<std::sync::Mutex<minimize::Session>>>>,
}

/// the object's top-level list in the payload
#[derive(Clone, Debug)]
struct TopSpan {
    list: rser::ListSpan,
    /// names attribute: (offset of the length field, end), number of names
    names: (usize, usize),
    n_names: usize,
    /// names of the list elements (to find an existing $spicule_tracks / $min_trace)
    elem_names: Vec<String>,
    /// symbol `dim`: (reference index, stream offset after its definition)
    dim_sym: Option<(usize, usize)>,
    /// symbol `names`: (reference index, stream offset after its definition)
    names_sym: Option<(usize, usize)>,
    /// all symbols of the stream: (name, reference index, stream offset after the first definition)
    syms: Vec<(String, usize, usize)>,
}

/// byte offsets (data start) in the payload of the per-member vectors of a MemChain
#[derive(Clone, Debug)]
struct ChainOff {
    n_file: usize,
    phi: usize,
    phi_dim: Option<usize>,
    c0: Option<usize>,
    target: Option<usize>,
    target_dim: Option<usize>,
    target_rows: (usize, usize, usize),
    target_curv: Option<usize>,
    /// C0 / target present but not as plain vectors in the file (e.g. compact ALTREP), or with names
    blocked: Option<String>,
}

#[derive(Default)]
struct Entry {
    /// edited coefficients (None: as in the file)
    coef: Option<Arc<Vec<f64>>>,
    view: OnceLock<Arc<ShapeView>>,
    grad: OnceLock<GradNorms>,
    spic: OnceLock<Arc<spicules::Spicules>>,
    reg: OnceLock<Arc<regions::Regions>>,
    reg_tips: OnceLock<Arc<regions::Regions>>,
    /// C0 changed in the viewer (a string moves its images along the path, with C0 interpolated); None: as in the file
    c0: Option<f64>,
}

/// shape index for [Doc::render_lines] that draws the SEN reference shape (Ctrl+F)
pub const REF_SHAPE: usize = usize::MAX;

/// `<stem>-mode-<k>-string.<ext>` next to `p` (`...-string2`, ... if it exists)
pub fn mode_string_path(p: &std::path::Path, k: usize, ext: &str) -> std::path::PathBuf {
    let stem = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
    for i in 1.. {
        let name = if i == 1 { format!("{stem}-mode-{k}-string.{ext}") } else { format!("{stem}-mode-{k}-string{i}.{ext}") };
        let q = p.with_file_name(name);
        if !q.exists() {
            return q;
        }
    }
    unreachable!()
}

/// `<stem>-viewer.<ext>` next to `p` (`-viewer2`, `-viewer3`, ... if it exists)
pub fn modified_path(p: &std::path::Path, ext: &str) -> std::path::PathBuf {
    let stem = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
    let ext = format!(".{ext}");
    for k in 1.. {
        let name = if k == 1 { format!("{stem}-viewer{ext}") } else { format!("{stem}-viewer{k}{ext}") };
        let q = p.with_file_name(name);
        if !q.exists() {
            return q;
        }
    }
    unreachable!()
}

/// one-line spicule summary
pub fn spicule_line(sp: &spicules::Spicules) -> String {
    let r2 = |x: f64| rser::fmt_g((x * 100.0).round() / 100.0);
    let umb = if sp.umbilic > 0.0 && sp.n_aniso > 0 { format!(", {} not umbilic", sp.n_aniso) } else { String::new() };
    if sp.n == 0 {
        let neg = if sp.both { format!(", lowest minimum {}", if sp.h_next_neg.is_finite() { rser::fmt_g(sp.h_next_neg) } else { "-".into() }) } else { String::new() };
        return format!("spicules: 0   (highest maximum H = {}{neg}{umb})", if sp.h_next.is_finite() { rser::fmt_g(sp.h_next) } else { "-".into() });
    }
    let mut s = if sp.both { format!("spicules: {} (+{} / \u{2212}{})", sp.n, sp.n_pos, sp.n_neg) } else { format!("spicules: {}", sp.n) };
    if sp.n_pos > 0 {
        s += &format!("   H+ {} .. {}", r2(sp.h_tip_min), r2(sp.h_tip_max));
    }
    if sp.n_neg > 0 {
        s += &format!("   H\u{2212} {} .. {}", r2(sp.h_neg_min), r2(sp.h_neg_max));
    }
    s += &format!(", next {}   P = {}{umb}", if sp.h_next.is_finite() { r2(sp.h_next) } else { "-".into() }, rser::fmt_g((sp.polarity * 1000.0).round() / 1000.0));
    s
}

/// minimum GLS n of the display mesh
pub const DISPLAY_MIN_N: usize = 48;

impl Doc {
    pub fn from_bytes(bytes: &[u8], name: &str) -> Result<Doc, String> {
        let name = name.rsplit(['\\', '/']).next().unwrap_or(name);
        let loaded = rser::load_bytes(bytes)?;
        let structures: Vec<String> = (1..=5)
            .map(|d| {
                let mut s = String::new();
                rser::describe(&loaded.obj, d, 40, "", &mut s);
                s
            })
            .collect();
        let structure = structures[1].clone();
        let set = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| shapes::shapes_from_object(&loaded.obj, loaded.obj_name.clone())))
            .unwrap_or_else(|_| Err("internal error while extracting shapes".into()));
        let (model, disp) = match &set {
            Ok(s) => {
                let basis = Basis::new(s.l, s.pointsym);
                let n = geom::grid_n(s.l);
                let m = Model::new(basis.clone(), Grid::gls(n), s.model_par(), s.aref);
                let d = if n < DISPLAY_MIN_N { Some(Model::new(basis, Grid::gls(DISPLAY_MIN_N), s.model_par(), s.aref)) } else { None };
                (Some(m), d)
            }
            Err(_) => (None, None),
        };
        let nsh = set.as_ref().map(|s| s.n + s.n_la).unwrap_or(0);
        let mut source = loaded.source;
        // payload offsets of the $par moduli (MemChain), for writing changed values back
        let par_off: Vec<(String, usize)> = match (&set, &source) {
            (Ok(s), Some(src)) => s.par_nodes.iter().filter_map(|(nm, node)| src.reals.get(node).map(|o| (nm.clone(), *o))).collect(),
            _ => Vec::new(),
        };
        let shape_off: Vec<Option<(usize, usize)>> = match (&set, &source) {
            (Ok(s), Some(src)) => s.src_nodes.iter().map(|x| x.and_then(|(node, base)| src.reals.get(&node).map(|off| (*off, base)))).collect(),
            _ => vec![None; nsh],
        };
        let chain_off = match (&set, &source) {
            (Ok(s), Some(src)) => s.chain_nodes.as_ref().and_then(|cn| {
                let off = |a: Option<usize>| a.and_then(|a| src.reals.get(&a).copied());
                let phi = src.reals.get(&cn.phi).copied()?;
                let mut blocked = None;
                if cn.named {
                    blocked = Some("$C0 or $target carry names".to_string());
                }
                if cn.c0.is_some() && off(cn.c0).is_none() {
                    blocked = Some("$C0 is not stored as a plain vector".into());
                }
                if cn.target.is_some() && (off(cn.target).is_none() || off(cn.target_dim).is_none()) {
                    blocked = Some("$target is not stored as a plain matrix".into());
                }
                if off(cn.phi_dim).is_none() {
                    blocked = Some("$phi has no plain dim attribute".into());
                }
                Some(ChainOff { n_file: s.n, phi, phi_dim: off(cn.phi_dim), c0: off(cn.c0), target: off(cn.target), target_dim: off(cn.target_dim), target_rows: cn.target_rows, target_curv: cn.target_curv, blocked })
            }),
            _ => None,
        };
        let main_src: Vec<Option<usize>> = (0..set.as_ref().map(|s| s.n).unwrap_or(0)).map(Some).collect();
        let top = source.as_ref().and_then(|src| {
            let obj = &loaded.obj;
            let list = src.layout.lists.get(&(std::rc::Rc::as_ptr(obj) as usize))?.clone();
            let nm = obj.attr("names")?;
            let names = *src.layout.strs.get(&(std::rc::Rc::as_ptr(nm) as usize))?;
            let nms = obj.names();
            Some(TopSpan { list, names, n_names: nms.len(), elem_names: nms.clone(), dim_sym: src.layout.syms.get("dim").copied(), names_sym: src.layout.syms.get("names").copied(), syms: src.layout.syms.iter().map(|(k, v)| (k.clone(), v.0, v.1)).collect() })
        });
        // $basis of a MemChain (new Sobolev weights are written there)
        let basis_span = match (&set, source.as_ref()) {
            (Ok(st), Some(src)) if st.conv.is_none() => loaded.obj.get_exact("basis").and_then(|b| {
                let list = src.layout.lists.get(&(std::rc::Rc::as_ptr(&b) as usize))?.clone();
                let nm = b.attr("names")?;
                let names = *src.layout.strs.get(&(std::rc::Rc::as_ptr(nm) as usize))?;
                let nms = b.names();
                Some(TopSpan { list, names, n_names: nms.len(), elem_names: nms.clone(), dim_sym: src.layout.syms.get("dim").copied(), names_sym: src.layout.syms.get("names").copied(), syms: src.layout.syms.iter().map(|(k, v)| (k.clone(), v.0, v.1)).collect() })
            }),
            _ => None,
        };
        // $StringTrans of a MemChain
        let st_span = match (&set, source.as_ref()) {
            (Ok(st), Some(src)) if st.conv.is_none() => loaded.obj.get_exact("StringTrans").filter(|b| b.is_list()).and_then(|b| {
                let list = src.layout.lists.get(&(std::rc::Rc::as_ptr(&b) as usize))?.clone();
                let nm = b.attr("names")?;
                let names = *src.layout.strs.get(&(std::rc::Rc::as_ptr(nm) as usize))?;
                let nms = b.names();
                Some(TopSpan { list, names, n_names: nms.len(), elem_names: nms.clone(), dim_sym: src.layout.syms.get("dim").copied(), names_sym: src.layout.syms.get("names").copied(), syms: src.layout.syms.iter().map(|(k, v)| (k.clone(), v.0, v.1)).collect() })
            }),
            _ => None,
        };
        if let Some(src) = source.as_mut() {
            src.reals = std::collections::HashMap::new();
            src.layout = rser::Layout::default();
        }
        let sp_model = match &set {
            Ok(s) => s.sp_grid.as_ref().map(|g| {
                let n = g.u.len();
                let grid = Grid { n: 0, nu: 0, nv: 0, u: g.u.clone(), v: g.v.clone(), w: vec![0.0; n], faces: g.faces.clone() };
                let nb = spicules::neighbours(n, &g.faces);
                (Model::new(Basis::new(s.l, s.pointsym), grid, s.model_par(), s.aref), nb)
            }),
            Err(_) => None,
        };
        let no_string = set.as_ref().map_or(true, |s| s.string_trans.is_none());
        // a string saved before 2026-11-20 kept the initial C0 interpolation in $C0, while its images had moved
        // along the path with C0: take C0 from $StringTrans when it differs
        let c0_fix: Vec<Option<f64>> = match &set {
            Ok(s) => match s.string_trans.as_ref().map(|st| &st.c0) {
                Some(c) if c.len() == s.n && c.iter().zip(&s.c0).any(|(a, b)| (a - b).abs() > 1e-12 * a.abs().max(1.0)) => c.iter().map(|&x| Some(x)).collect(),
                _ => Vec::new(),
            },
            Err(_) => Vec::new(),
        };
        let invs0: std::collections::HashMap<usize, Vec<f64>> = set.as_ref().map(|s| s.inversions.iter().enumerate().filter_map(|(j, v)| v.clone().map(|v| (j, v))).collect()).unwrap_or_default();
        let mut d = Doc {
            name: name.to_string(),
            format: loaded.format,
            obj_name: loaded.obj_name,
            other_names: loaded.other_names,
            structure,
            structures,
            set,
            model,
            disp,
            entries: (0..nsh).map(|j| std::sync::RwLock::new(Arc::new(Entry { c0: c0_fix.get(j).copied().flatten(), ..Default::default() }))).collect(),
            sp_model,
            sp_disp_nb: OnceLock::new(),
            min_model: std::sync::RwLock::new(None),
            weights_new: std::sync::Mutex::new(None),
            basis_span,
            st_span,
            source,
            shape_off,
            chain_off,
            inversions: std::sync::Mutex::new(invs0),
            tct_file: 0.0,
            tct_start: autosave::process_seconds(),
            ql_member: std::sync::atomic::AtomicUsize::new(0),
            n_file: main_src.len(),
            main_src,
            save_tag: None,
            // a string ($StringTrans with one entry per member) keeps the C constraint off
            c_constraint: no_string,
            string_run: std::sync::Mutex::new(None),
            replace_stringtrans: false,
            langevin: std::sync::Mutex::new(None),
            lch_new: std::sync::Mutex::new(Vec::new()),
            top,
            sessions: std::sync::Mutex::new(std::collections::HashMap::new()),
            sp_settings: spicules::SpiculeSettings::default(),
            orient_note: None,
            ref_new: false,
            par_new: false,
            targets_new: false,
            par_off,
            ref_view: OnceLock::new(),
            grid_alt: std::sync::atomic::AtomicBool::new(false),
        };
        // TCT of earlier sessions: $TCT, else (files written before 2026-12-12) the summed minimisation times
        d.tct_file = match d.set.as_ref().ok().and_then(|s| s.tct) {
            Some(t) => t,
            None => (0..d.n_shapes()).map(|k| d.stored_seconds(k)).filter(|x| x.is_finite()).sum(),
        };
        d.fix_orientation();
        Ok(d)
    }

    /// shapes with negative volume (inward normal: V and C = ∫2H dA negative, the area is positive by definition)
    /// are mirrored in z (z coefficients negated), which turns V and C positive and gives the MemRBC orientation
    /// (outward normal, the sign convention of H and C0). Volume sign on a coarse GLS grid; the mirrored shapes
    /// count as edited, so saving writes them.
    fn fix_orientation(&mut self) {
        let Ok(s) = &self.set else { return };
        let (k, nsh) = (s.k, s.n + s.n_la);
        let basis = Basis::new(s.l, s.pointsym);
        if basis.ai != k {
            return;
        }
        let model = Model::new(basis, Grid::gls(geom::grid_n(s.l).min(40)), s.par.clone(), s.aref);
        let mut flipped = Vec::new();
        for j in 0..nsh {
            let Some(a) = self.coef(j) else { continue };
            if model.evaluate(&a, self.c0(j), false).energy.volume < 0.0 {
                let mut b = a;
                b[2 * k..3 * k].iter_mut().for_each(|x| *x = -*x);
                self.set_coef(j, Some(b));
                flipped.push(j);
            }
        }
        if !flipped.is_empty() {
            let list: Vec<String> = flipped.iter().map(|&j| self.shape_label(j)).collect();
            let msg = format!(
                "{} of {} shape(s) had negative volume (inward normal) and were mirrored in z, so that V and C are positive: {}{}",
                flipped.len(),
                nsh,
                list.iter().take(12).cloned().collect::<Vec<_>>().join(", "),
                if list.len() > 12 { ", ..." } else { "" }
            );
            eprintln!("{}: {msg}", self.name);
            self.orient_note = Some(msg);
        }
    }

    pub fn from_path(p: &std::path::Path) -> Result<Doc, String> {
        let b = std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))?;
        Doc::from_bytes(&b, &p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default())
    }

    /// str()-like structure of the R object, depth 1..5
    pub fn structure_depth(&self, d: usize) -> &str {
        &self.structures[d.clamp(1, 5) - 1]
    }

    /// number of main shapes (chain members); $LA snapshots come after them (indices n_shapes() ..)
    pub fn n_shapes(&self) -> usize {
        self.set.as_ref().map(|s| s.n).unwrap_or(0)
    }

    /// number of $LA coefficient snapshots
    pub fn n_la(&self) -> usize {
        self.set.as_ref().map(|s| s.n_la).unwrap_or(0)
    }

    /// label of shape j (main member or $LA snapshot)
    pub fn shape_label(&self, j: usize) -> String {
        let n = self.n_shapes();
        match &self.set {
            Ok(s) if j >= n && j - n < s.n_la => format!("{}  (snapshot {} / {})", s.la_label[j - n], j - n + 1, s.n_la),
            _ => format!("shape {} / {}", j + 1, n),
        }
    }

    fn display_model(&self) -> Option<&Model> {
        self.disp.as_ref().or(self.model.as_ref())
    }

    pub fn faces(&self) -> &[[u32; 3]] {
        self.display_model().map(|m| m.grid.faces.as_slice()).unwrap_or(&[])
    }

    pub fn energy_grid(&self) -> Option<(usize, usize)> {
        self.model.as_ref().map(|m| (m.grid.n, m.grid.ndof()))
    }

    fn entry(&self, j: usize) -> Option<Arc<Entry>> {
        self.entries.get(j).map(|e| e.read().unwrap().clone())
    }

    /// current coefficients of shape j ([K, 3] column-major; edited by the minimisation or as in the file)
    pub fn coef(&self, j: usize) -> Option<Vec<f64>> {
        let e = self.entry(j)?;
        match &e.coef {
            Some(c) => Some(c.as_ref().clone()),
            None => self.set.as_ref().ok().filter(|s| j < s.n + s.n_la).map(|s| s.coef(j).to_vec()),
        }
    }

    fn coef_in(&self, e: &Entry, j: usize) -> Option<Arc<Vec<f64>>> {
        match &e.coef {
            Some(c) => Some(c.clone()),
            None => self.set.as_ref().ok().filter(|s| j < s.n + s.n_la).map(|s| Arc::new(s.coef(j).to_vec())),
        }
    }

    pub fn c0(&self, j: usize) -> f64 {
        if let Some(c) = self.entry(j).and_then(|e| e.c0) {
            return c;
        }
        self.set.as_ref().ok().and_then(|s| s.c0.get(j).copied()).unwrap_or(0.0)
    }

    /// C0 of member j differs from the file
    fn c0_changed(&self, j: usize) -> bool {
        self.entry(j).and_then(|e| e.c0).map_or(false, |c| Some(c) != self.set.as_ref().ok().and_then(|s| s.c0.get(j).copied()))
    }

    /// replace coefficients and C0 of shape j (drops the cached results of that shape)
    pub fn set_member(&self, j: usize, c: Vec<f64>, c0: f64) {
        if let Some(e) = self.entries.get(j) {
            *e.write().unwrap() = Arc::new(Entry { coef: Some(Arc::new(c)), c0: Some(c0), ..Default::default() });
        }
    }

    /// replace the coefficients of shape j (drops the cached results of that shape)
    pub fn set_coef(&self, j: usize, c: Option<Vec<f64>>) {
        if let Some(e) = self.entries.get(j) {
            let c0 = e.read().unwrap().c0;
            *e.write().unwrap() = Arc::new(Entry { coef: c.map(Arc::new), c0, ..Default::default() });
        }
    }

    pub fn is_edited(&self, j: usize) -> bool {
        self.entry(j).map_or(false, |e| e.coef.is_some())
    }

    /// display geometry and energy of shape j, if already computed
    pub fn cached_view(&self, j: usize) -> Option<Arc<ShapeView>> {
        self.entry(j)?.view.get().cloned()
    }

    /// display geometry and energy of shape j (computed once; concurrent callers wait for the same result)
    pub fn view(&self, j: usize) -> Option<Arc<ShapeView>> {
        let e = self.entry(j)?;
        let m = self.model.as_ref()?;
        let a = self.coef_in(&e, j)?;
        Some(e.view.get_or_init(|| {
            let mut v = self.compute_view(m, &a, self.c0(j));
            // energies on the stored grid of the object (as R computes them) when it has one
            if let Some(mm) = self.min_model().filter(|mm| mm.is_stored() || self.grid_alt()) {
                if let Some(vm) = Arc::get_mut(&mut v) {
                    vm.energy = mm.energy_only(&a, self.c0(j));
                }
            }
            v
        })
        .clone())
    }

    fn compute_view(&self, m: &Model, a: &[f64], c0: f64) -> Arc<ShapeView> {
        let ev: ShapeEval = m.evaluate(a, c0, false);
        let energy = ev.energy.clone();
        let ev = match &self.disp {
            Some(d) => d.evaluate(a, c0, false),
            None => ev,
        };
        let faces = self.faces();
        let mut normals = geom::vertex_normals(&ev.x, faces);
        // outward normals (the MemRBC parametrisation may be oriented either way); needed to tell the inner
        // side of the surface in cross-sections
        let (mut c, mut s) = ([0.0f64; 3], 0.0f64);
        for p in &ev.x {
            for k in 0..3 {
                c[k] += p[k] as f64 / ev.x.len().max(1) as f64;
            }
        }
        for (p, nn) in ev.x.iter().zip(&normals) {
            s += (0..3).map(|k| (p[k] as f64 - c[k]) * nn[k] as f64).sum::<f64>();
        }
        if s < 0.0 {
            for nn in normals.iter_mut() {
                *nn = [-nn[0], -nn[1], -nn[2]];
            }
        }
        let mut lo = [f32::INFINITY; 3];
        let mut hi = [f32::NEG_INFINITY; 3];
        for p in &ev.x {
            for c in 0..3 {
                lo[c] = lo[c].min(p[c]);
                hi[c] = hi[c].max(p[c]);
            }
        }
        let center = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let radius = ev.x.iter().map(|p| ((p[0] - center[0]).powi(2) + (p[1] - center[1]).powi(2) + (p[2] - center[2]).powi(2)).sqrt()).fold(0.0f32, f32::max);
        Arc::new(ShapeView { x: ev.x, normals, h: ev.h, kg: ev.kg, alpha: ev.alpha, beta: ev.beta, radius, center, energy })
    }

    pub fn cached_grad(&self, j: usize) -> Option<GradNorms> {
        self.entry(j)?.grad.get().cloned()
    }

    /// gradient norms of shape j (computed once; analytic gradient on the standard GLS grid)
    pub fn grad(&self, j: usize) -> Option<GradNorms> {
        let e = self.entry(j)?;
        let m = self.model.as_ref()?;
        let a = self.coef_in(&e, j)?;
        Some(
            e.grad
                .get_or_init(|| match self.min_model().filter(|mm| mm.is_stored() || self.grid_alt()) {
                    Some(mm) => mm.evaluate_norms(&a, self.c0(j)).1,
                    None => m.evaluate(&a, self.c0(j), true).grad.unwrap_or_default(),
                })
                .clone(),
        )
    }

    /// spiculated / transition / non-spiculated areas of shape j on the display mesh (computed once per shape)
    pub fn regions(&self, j: usize) -> Option<Arc<regions::Regions>> {
        let e = self.entry(j)?;
        if let Some(r) = e.reg.get() {
            return Some(r.clone());
        }
        let v = self.view(j)?;
        let nt = self.spicules(j).map(|s| s.n).unwrap_or(0);
        let w = regions::vertex_areas(&v.x, self.faces());
        Some(e.reg.get_or_init(|| Arc::new(regions::classify(&v.h, &v.alpha, &v.beta, &w, nt))).clone())
    }

    /// spiculated areas of shape j by linked spicule tips (Ctrl+R), on the display mesh (computed once per shape)
    pub fn regions_tips(&self, j: usize) -> Option<Arc<regions::Regions>> {
        let e = self.entry(j)?;
        if let Some(r) = e.reg_tips.get() {
            return Some(r.clone());
        }
        let v = self.view(j)?;
        let tips = self.spicules(j).map(|s| s.tips.clone()).unwrap_or_default();
        let w = regions::vertex_areas(&v.x, self.faces());
        Some(e.reg_tips.get_or_init(|| Arc::new(regions::classify_tips(&v.x, &w, &tips))).clone())
    }

    pub fn cached_spicules(&self, j: usize) -> Option<Arc<spicules::Spicules>> {
        self.entry(j)?.spic.get().cloned()
    }

    /// spicules of shape j (computed once): local maxima of H on the stored grid mesh of the object
    /// (as MemRBC.CUDA Chain_spicules), or on the GLS display mesh when the object has no triangulated grid
    pub fn spicules(&self, j: usize) -> Option<Arc<spicules::Spicules>> {
        let e = self.entry(j)?;
        let s = self.set.as_ref().ok()?;
        let a = self.coef_in(&e, j)?;
        Some(
            e.spic
                .get_or_init(|| {
                    let st = &self.sp_settings;
                    match &self.sp_model {
                        Some((m, nb)) => {
                            let ev = m.evaluate(&a, self.c0(j), false);
                            let kind = s.sp_grid.as_ref().map(|g| g.kind.clone()).unwrap_or_default();
                            Arc::new(spicules::count_k(&ev.h, Some(&ev.kg), &ev.x, nb, st, &format!("stored {kind} mesh, {} points", ev.x.len()), Some((&m.grid.u, &m.grid.v)), Some((&ev.alpha, &ev.beta))))
                        }
                        None => match self.view(j) {
                            Some(v) => {
                                let nb = self.sp_disp_nb.get_or_init(|| spicules::neighbours(v.x.len(), self.faces()));
                                let dm = self.disp.as_ref().or(self.model.as_ref());
                                Arc::new(spicules::count_k(&v.h, Some(&v.kg), &v.x, nb, st, "GLS display mesh", dm.map(|d| (&d.grid.u[..], &d.grid.v[..])), Some((&v.alpha, &v.beta))))
                            }
                            None => Arc::new(spicules::Spicules::default()),
                        },
                    }
                })
                .clone(),
        )
    }

    /// Write the whole object as in the file, with the current (edited) coefficients patched into its R serialization
    /// stream, in the original container (qs2, rds, RData; bzip2 is written as gzip). Returns the number of shapes
    /// written with changed coefficients.
    pub fn save_object(&self, path: &std::path::Path) -> Result<usize, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.conv.is_some() {
            // a MemRBC 0.7.0 object read as a chain: written as a new MemChain
            let (w, count) = self.memchain_object(s)?;
            let bytes = rser::Source::qs2_bytes(&rwrite::serialize(&w), None);
            std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))?;
            return Ok(count);
        }
        let src = self.source.as_ref().ok_or("this format (qdata) cannot be written back; use Ctrl+E for the coefficients")?;
        let mut payload = src.payload.clone();
        let mut count = 0;
        let restructured = self.restructured();
        for j in 0..s.n + s.n_la {
            // a chain with inserted members gets all main members written below
            if !self.is_edited(j) || (restructured && j < s.n) {
                continue;
            }
            let (off, base) = self.shape_off.get(j).copied().flatten().ok_or_else(|| format!("the coefficients of {} cannot be located in the file", self.shape_label(j)))?;
            let a = self.coef(j).ok_or("no coefficients")?;
            let k = s.k;
            for b in 0..3 {
                for r in 0..k {
                    let elem = base + b * s.k_orig + r + if s.l0 { 1 } else { 0 };
                    if off + 8 * (elem + 1) > payload.len() {
                        return Err("coefficient position outside the file data".into());
                    }
                    rser::Source::put_f64(&mut payload, off, elem, a[b * k + r], src.xdr);
                }
            }
            count += 1;
        }
        // C0 changed in the viewer (strings): overwrite the $C0 values in place (same length)
        if !restructured && (0..s.n).any(|j| self.c0_changed(j)) {
            if let Some(off) = self.chain_off.as_ref().and_then(|c| c.c0) {
                let len = {
                    let b: [u8; 4] = payload.get(off - 4..off).ok_or("bad C0 offset")?.try_into().unwrap();
                    if src.xdr { i32::from_be_bytes(b) } else { i32::from_le_bytes(b) }
                };
                if len as usize == s.n {
                    for j in 0..s.n {
                        rser::Source::put_f64(&mut payload, off, j, self.c0(j), src.xdr);
                    }
                }
            }
        }
        // (start, end, replacement) in the original payload; applied last first so earlier offsets stay valid
        let mut splices: Vec<(usize, usize, Vec<u8>)> = Vec::new();
        if restructured {
            count += self.write_chain(&mut payload, s, src.xdr, &mut splices)?;
        }
        self.write_tracks(&mut payload, s, src.xdr, &mut splices)?;
        self.write_weights(&mut payload, src.xdr, &mut splices)?;
        self.upgrade_stringtrans(&mut payload, src.xdr, &mut splices)?;
        self.write_ref(&mut payload, src.xdr, &mut splices)?;
        self.write_par(&mut payload, src.xdr)?;
        self.write_targets(&mut payload, src.xdr, &mut splices)?;
        splices.sort_by(|a, b| b.0.cmp(&a.0));
        for (a, b, r) in splices {
            payload.splice(a..b, r);
        }
        // qs2 for qs2 and rds input (one object); RData (several objects) keeps its format
        let bytes = match &src.container {
            rser::Container::Qs2(h) => rser::Source::qs2_bytes(&payload, Some(h)),
            rser::Container::Rds(_) => rser::Source::qs2_bytes(&payload, None),
            rser::Container::RData(_) => src.encode(&payload)?,
        };
        std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(count)
    }

    /// spicule tips recorded in the file ($spicule_tracks) for main member j, per snapshot
    pub fn stored_tips(&self, j: usize) -> Vec<Vec<[f64; 2]>> {
        self.set.as_ref().ok().and_then(|s| s.tips_hist.get(j).cloned()).unwrap_or_default()
    }

    /// recorded spicule tips of main member j: from the file, then the snapshots of this session's minimisation
    /// (its start point is skipped when it equals the last stored snapshot)
    pub fn tips_history(&self, j: usize, session: &[Vec<[f64; 2]>]) -> Vec<Vec<[f64; 2]>> {
        let mut h = self.stored_tips(j);
        let skip = matches!((h.last(), session.first()), (Some(a), Some(b)) if a == b);
        h.extend(session.iter().skip(skip as usize).cloned());
        h
    }

    /// minimisation trace of main member j recorded in the file ($min_trace)
    pub fn stored_trace(&self, j: usize) -> Vec<shapes::HistRow> {
        self.set.as_ref().ok().and_then(|s| s.min_hist.get(j).cloned()).unwrap_or_default()
    }

    /// whole minimisation trace of main member j: the sessions recorded in the file, then this session's rows
    /// (`trace` with the tips recorded per row; its start row is left out when earlier sessions exist, it is
    /// their last point)
    pub fn trace_history(&self, j: usize, trace: &[minimize::TraceRow], tips: &[Option<Vec<[f64; 2]>>]) -> Vec<shapes::HistRow> {
        let mut h = self.stored_trace(j);
        let ses = h.last().map_or(1, |r| r.session + 1);
        let skip = !h.is_empty();
        for (i, r) in trace.iter().enumerate() {
            if i == 0 && skip {
                // the start point of a continued run: keep its spicule count if the last stored row has none
                if let (Some(l), Some(Some(t))) = (h.last_mut(), tips.first()) {
                    if l.nsp.is_none() {
                        l.nsp = Some(t.len());
                    }
                }
                continue;
            }
            h.push(shapes::HistRow { session: ses, step: r.step, method: r.method, e_es: r.e_es, gpn: r.gpn, cmax: r.cmax, nsp: tips.get(i).and_then(|t| t.as_ref().map(|v| v.len())), seconds: r.seconds });
        }
        h
    }

    /// computing time of the minimisation steps of main member j recorded in the file (all earlier sessions)
    pub fn stored_seconds(&self, j: usize) -> f64 {
        match self.set.as_ref().ok().and_then(|s| s.min_time.get(j).copied().flatten()) {
            Some(t) => t,
            None => self.stored_trace(j).iter().map(|r| r.seconds).filter(|x| x.is_finite()).sum(),
        }
    }

    /// total computation time (TCT, seconds): the time recorded in the file plus the computing time since it was
    /// loaded (minimisation, string and Langevin runs; idle time not counted)
    pub fn tct(&self) -> f64 {
        self.tct_file + (autosave::process_seconds() - self.tct_start).max(0.0)
    }

    /// computing time of this session's steps of member j (None while a step holds the session)
    pub fn session_seconds(&self, j: usize) -> Option<f64> {
        let ses = self.sessions.lock().unwrap().get(&j).cloned();
        match ses {
            Some(s) => s.try_lock().ok().map(|g| g.trace.iter().skip(1).map(|r| r.seconds).sum::<f64>() + g.undone_seconds),
            None => Some(0.0),
        }
    }

    /// total elapsed minimisation time of member j: earlier sessions (file) and this one, including undone steps
    pub fn total_seconds(&self, j: usize) -> f64 {
        (self.stored_seconds(j) + self.session_seconds(j).unwrap_or(0.0)).max(0.0) + 0.0
    }

    fn session_trace(&self, j: usize) -> (Vec<minimize::TraceRow>, Vec<Option<Vec<[f64; 2]>>>) {
        let ses = self.sessions.lock().unwrap().get(&j).cloned();
        match ses {
            Some(s) => s.lock().map(|g| (g.trace.clone(), g.tips.clone())).unwrap_or_default(),
            None => (Vec::new(), Vec::new()),
        }
    }

    /// add or replace the list elements $spicule_tracks (recorded tips) and $min_trace (recorded minimisation
    /// steps) of every main member. $spicule_tracks: NULL or a numeric matrix [m, 3] (snapshot, u, v; one row
    /// per tip; u = v = NA for a snapshot without tips). $min_trace: NULL or a matrix [r, 7] (see shapes). Only a
    /// back-reference to the symbol `dim` is written, so the reference table of the stream is unchanged.
    /// per main member: the recorded spicule tracks as matrix data [m, 3] (column-major; empty: none) and the
    /// minimisation history [r, 7]
    fn track_matrices(&self, s: &shapes::ShapeSet) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let mut tracks: Vec<Vec<f64>> = Vec::with_capacity(s.n);
        let mut traces: Vec<Vec<f64>> = Vec::with_capacity(s.n);
        for j in 0..s.n {
            let (tr, tips) = self.session_trace(j);
            let flat: Vec<Vec<[f64; 2]>> = tips.iter().flatten().cloned().collect();
            let h = self.tips_history(j, &flat);
            let mut rows: Vec<[f64; 3]> = Vec::new();
            for (k, snap) in h.iter().enumerate() {
                if snap.is_empty() {
                    rows.push([k as f64, f64::NAN, f64::NAN]);
                }
                for p in snap {
                    rows.push([k as f64, p[0], p[1]]);
                }
            }
            tracks.push((0..3).flat_map(|c| rows.iter().map(move |r| r[c])).collect());
            let th = self.trace_history(j, &tr, &tips);
            let rows: Vec<[f64; 8]> = th.iter().map(|r| [r.session as f64, r.step as f64, shapes::method_code(r.method), r.e_es, r.gpn, r.cmax, r.nsp.map_or(f64::NAN, |x| x as f64), r.seconds]).collect();
            traces.push((0..8).flat_map(|c| rows.iter().map(move |r| r[c])).collect());
        }
        (tracks, traces)
    }

    fn write_tracks(&self, payload: &mut [u8], s: &shapes::ShapeSet, xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        let Some(top) = &self.top else { return Ok(()) };
        let (tracks, traces) = self.track_matrices(s);
        let tot: Vec<f64> = (0..s.n).map(|j| self.total_seconds(j)).collect();
        let times: Vec<Vec<f64>> = if tot.iter().any(|&t| t > 0.0) { tot.iter().map(|&t| vec![t]).collect() } else { vec![Vec::new(); s.n] };
        // ncol 0: a plain numeric vector with one value per member
        // usize::MAX: the string result ($StringTrans)
        let st_data: Vec<Vec<f64>> = if self.string_result().is_some() || self.replace_stringtrans { vec![vec![1.0]] } else { Vec::new() };
        let tct = vec![vec![self.tct()]];
        // the quicklook PNG ($quicklook_png, raw), bytes as numbers here
        let ql: Vec<Vec<f64>> = match ui::quicklook_png(self, self.ql_member.load(std::sync::atomic::Ordering::Relaxed).min(s.n.saturating_sub(1))) {
            Some(p) => vec![p.into_iter().map(|b| b as f64).collect()],
            None => Vec::new(),
        };
        let invs: Vec<Vec<f64>> = {
            let m = self.inversions.lock().unwrap();
            (0..s.n).map(|j| m.get(&j).cloned().unwrap_or_default()).collect()
        };
        let elems = [(shapes::TRACKS_NAME, tracks, 3usize), (shapes::TRACE_NAME, traces, 8usize), (shapes::TIME_NAME, times, 0usize), (shapes::TCT_NAME, tct, 0usize), (shapes::INV_NAME, invs, 1usize), ("quicklook_png", ql, usize::MAX - 1), ("StringTrans", st_data, usize::MAX)];
        let wi = |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let wf = |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let rd_i = |p: &[u8], off: usize| -> Result<i32, String> {
            let x: [u8; 4] = p.get(off..off + 4).ok_or("offset outside the file data")?.try_into().unwrap();
            Ok(if xdr { i32::from_be_bytes(x) } else { i32::from_le_bytes(x) })
        };
        let mut new_names: Vec<&str> = Vec::new();
        let mut appended: Vec<u8> = Vec::new();
        for (name, data, ncol) in elems {
            let idx = top.elem_names.iter().position(|x| x == name);
            if data.iter().all(|d| d.is_empty()) && idx.is_none() {
                continue;
            }
            // $StringTrans is only written for a string run of this session (or erased for a new string)
            if ncol == usize::MAX && data.is_empty() {
                continue;
            }
            // insertion point / replaced element; `dim` must be defined before it
            let at = match idx {
                Some(i) => top.list.elems.get(i).map(|e| e.0).ok_or("bad list layout")?,
                None => top.list.end,
            };
            let dim = top.dim_sym.filter(|d| d.1 <= at).map(|d| d.0);
            // symbols first defined inside the element to be replaced: later parts of the stream refer to them by
            // index, so a new $StringTrans defines them again, in the same order, in its first element R_symbols
            // (a pairlist with these tags and NULL values)
            let kept: Vec<(String, usize)> = match idx {
                Some(i) if ncol == usize::MAX && top.list.elems[i].2 != 0 => {
                    let e = top.list.elems[i];
                    let mut v: Vec<(String, usize, usize)> = top.syms.iter().filter(|x| x.2 > e.0 && x.2 <= e.1).cloned().collect();
                    v.sort_by_key(|x| x.1);
                    v.into_iter().map(|x| (x.0, x.1)).collect()
                }
                _ => Vec::new(),
            };
            let mut b = Vec::new();
            if ncol == usize::MAX {
                let names = top.names_sym.filter(|d| d.1 <= at || kept.iter().any(|k| k.0 == "names")).map(|d| d.0);
                match (self.string_result(), names) {
                    (Some(r), Some(ni)) => b = string_bytes(&r, xdr, ni, &kept),
                    (None, Some(ni)) if !kept.is_empty() => b = string_bytes(&string::StringResult::default(), xdr, ni, &kept),
                    _ => wi(&mut b, 254), // erased (NULL)
                }
            } else if ncol == usize::MAX - 1 {
                // a raw vector (RAWSXP)
                let bytes: Vec<u8> = data.first().map(|d| d.iter().map(|&x| x as u8).collect()).unwrap_or_default();
                wi(&mut b, 24);
                wi(&mut b, bytes.len() as i32);
                b.extend_from_slice(&bytes);
            } else if ncol == 0 {
                // one value per entry: per member ($min_time) or a single one ($TCT)
                wi(&mut b, 14);
                wi(&mut b, data.len() as i32);
                for d in &data {
                    wf(&mut b, d.first().copied().unwrap_or(0.0));
                }
            } else {
            wi(&mut b, 19);
            wi(&mut b, s.n as i32);
            for d in &data {
                if d.is_empty() {
                    wi(&mut b, 254);
                    continue;
                }
                wi(&mut b, 14 | if dim.is_some() { 1 << 9 } else { 0 });
                wi(&mut b, d.len() as i32);
                for &v in d {
                    wf(&mut b, v);
                }
                if let Some(di) = dim {
                    wi(&mut b, 2 | (1 << 10));
                    if di < (1 << 23) {
                        wi(&mut b, ((di << 8) | 255) as i32);
                    } else {
                        wi(&mut b, 255);
                        wi(&mut b, di as i32);
                    }
                    wi(&mut b, 13);
                    wi(&mut b, 2);
                    wi(&mut b, (d.len() / ncol) as i32);
                    wi(&mut b, ncol as i32);
                    wi(&mut b, 254);
                }
            }
            }
            match idx {
                Some(i) => {
                    let e = top.list.elems[i];
                    // an element that defines R symbols can only be replaced by one that defines them again (above)
                    if e.2 != 0 && kept.len() != e.2 {
                        return Err(format!("the stored ${name} cannot be replaced (it defines {} R references{})", e.2, if kept.is_empty() { String::new() } else { format!(", {} of them symbols", kept.len()) }));
                    }
                    splices.push((e.0, e.1, b));
                }
                None => {
                    appended.extend(b);
                    new_names.push(name);
                }
            }
        }
        // Langevin / MALA: $Langevin (replaced) and the new snapshots, appended to $LCh. They refer to the symbols
        // `names` and `dim` defined earlier in the stream.
        let known = |at: usize| -> std::collections::HashMap<String, usize> {
            let mut m = std::collections::HashMap::new();
            if let Some(d) = top.names_sym.filter(|d| d.1 <= at) {
                m.insert("names".to_string(), d.0);
            }
            if let Some(d) = top.dim_sym.filter(|d| d.1 <= at) {
                m.insert("dim".to_string(), d.0);
            }
            m
        };
        let cannot = |what: &str| format!("{what} cannot be written into this file (the R symbols names / dim are not defined before it)");
        if let Some(w) = self.langevin_w() {
            match top.elem_names.iter().position(|x| x == "Langevin") {
                Some(i) => {
                    let e = top.list.elems[i];
                    if e.2 != 0 {
                        return Err("the stored $Langevin cannot be replaced (it defines R symbols)".into());
                    }
                    splices.push((e.0, e.1, rwrite::item_bytes(&w, xdr, &known(e.0)).ok_or_else(|| cannot("$Langevin"))?));
                }
                None => {
                    appended.extend(rwrite::item_bytes(&w, xdr, &known(top.list.end)).ok_or_else(|| cannot("$Langevin"))?);
                    new_names.push("Langevin");
                }
            }
        }
        let lch = self.lch_w();
        if !lch.is_empty() {
            let idx = top.elem_names.iter().position(|x| x == "LCh");
            let existing = idx.map(|i| top.list.elems[i]).filter(|e| rd_i(payload, e.0).map_or(false, |f| f & 255 == 19));
            match (idx, existing) {
                (Some(_), Some(e)) => {
                    // append to the list: new length in its header, the new entries after the old ones
                    let flags = rd_i(payload, e.0)?;
                    if flags & (1 << 9) != 0 {
                        return Err("$LCh has attributes; the Langevin snapshots cannot be appended".into());
                    }
                    let len = rd_i(payload, e.0 + 4)?;
                    let mut b = Vec::new();
                    for w in &lch {
                        b.extend(rwrite::item_bytes(w, xdr, &known(e.1)).ok_or_else(|| cannot("$LCh"))?);
                    }
                    let mut h = Vec::new();
                    wi(&mut h, flags);
                    wi(&mut h, len + lch.len() as i32);
                    splices.push((e.0, e.0 + 8, h));
                    splices.push((e.1, e.1, b));
                }
                (Some(i), None) => {
                    // $LCh NULL: replaced by the list
                    let e = top.list.elems[i];
                    splices.push((e.0, e.1, rwrite::item_bytes(&rwrite::W::list(lch), xdr, &known(e.0)).ok_or_else(|| cannot("$LCh"))?));
                }
                (None, _) => {
                    appended.extend(rwrite::item_bytes(&rwrite::W::list(lch), xdr, &known(top.list.end)).ok_or_else(|| cannot("$LCh"))?);
                    new_names.push("LCh");
                }
            }
        }
        if !new_names.is_empty() {
            // more list elements and names
            let nl = top.list.elems.len();
            if rd_i(payload, top.list.len_off)? != nl as i32 || rd_i(payload, top.names.0)? != top.n_names as i32 || top.n_names != nl {
                return Err("unexpected list layout in the file".into());
            }
            let mut l = Vec::new();
            wi(&mut l, (nl + new_names.len()) as i32);
            payload[top.list.len_off..top.list.len_off + 4].copy_from_slice(&l);
            payload[top.names.0..top.names.0 + 4].copy_from_slice(&l);
            splices.push((top.list.end, top.list.end, appended));
            let mut c = Vec::new();
            for name in new_names {
                wi(&mut c, 9 | (1 << 18)); // CHARSXP, ASCII
                wi(&mut c, name.len() as i32);
                c.extend_from_slice(name.as_bytes());
            }
            splices.push((top.names.1, top.names.1, c));
        }
        Ok(())
    }

    /// whether the energies include the shear-elastic network (false: MemChain without $ref, Ws = 0 as in R)
    pub fn has_sen(&self) -> bool {
        self.set.as_ref().map_or(true, |s| s.sen)
    }

    /// Shift+Ctrl+F: a MemChain without SEN reference gets the standard one (ellipsoid of the l = 1 rows of
    /// ARef_standard(), Lref = 1, as MemRBC.CUDA Chain_Ref()); energies are recomputed with Ws, and saving writes
    /// $ref. Returns the new document.
    pub fn with_standard_ref(&self) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.sen {
            return Err("the object has a SEN reference already".into());
        }
        if self.top.is_none() {
            return Err("the reference cannot be written into this file".into());
        }
        let mut ns = s.clone();
        ns.sen = true;
        ns.aref = geom::aref_standard();
        ns.assumed.retain(|a| !a.starts_with("no SEN reference"));
        ns.info.notes.push("standard SEN reference inserted (Shift+Ctrl+F): ellipsoid of ARef_standard(), Lref = 1".into());
        let entries: Vec<std::sync::RwLock<Arc<Entry>>> = self
            .entries
            .iter()
            .map(|e| {
                let o = e.read().unwrap().clone();
                std::sync::RwLock::new(Arc::new(Entry { coef: o.coef.clone(), c0: o.c0, ..Default::default() }))
            })
            .collect();
        let mut d = self.rebuilt(ns, entries, self.shape_off.clone(), self.main_src.clone(), std::collections::HashMap::new());
        let s2 = d.set.as_ref().unwrap();
        let basis = Basis::new(s2.l, s2.pointsym);
        let n = geom::grid_n(s2.l);
        d.model = Some(Model::new(basis.clone(), Grid::gls(n), s2.model_par(), s2.aref));
        d.disp = if n < DISPLAY_MIN_N { Some(Model::new(basis, Grid::gls(DISPLAY_MIN_N), s2.model_par(), s2.aref)) } else { None };
        *d.min_model.write().unwrap() = None;
        d.ref_new = true;
        Ok(d)
    }

    /// the reference coefficients per axis: the length of each column (x, y, z) of ARef, i.e. of the l = 1
    /// coefficients of that coordinate (for an axis-parallel ellipsoid the one non-zero coefficient); semi-axis =
    /// coefficient x sqrt(3 / (4 pi)) = 0.4886 x coefficient
    pub fn ref_coefs(aref: &[[f64; 3]; 3]) -> [f64; 3] {
        [0, 1, 2].map(|c| (0..3).map(|r| aref[r][c] * aref[r][c]).sum::<f64>().sqrt())
    }

    /// the document with other elastic moduli [K_b, K_ADE, Ka, mu] and other reference coefficients [x, y, z]
    /// (absolute: each column of ARef rescaled to this length, its direction kept; a zero column takes the direction
    /// of ARef_standard()); the SEN reference is recomputed from ARef, all energies are recomputed. Grid, Sobolev
    /// weights and the minimisation sessions stay; each session gets a "Params" row (the energies jump there).
    /// Saving writes $par and (if the reference changed) $ref.
    pub fn with_params(&self, moduli: [f64; 4], coefs: [f64; 3]) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if moduli.iter().any(|x| !x.is_finite() || *x < 0.0) {
            return Err("the moduli must be finite and >= 0".into());
        }
        if coefs.iter().any(|x| !(x.is_finite() && *x > 0.0)) {
            return Err("the reference coefficients must be > 0".into());
        }
        let old_c = Self::ref_coefs(&s.aref);
        let zchange = old_c.iter().zip(&coefs).any(|(a, b)| (a - b).abs() > 1e-12 * a.abs().max(1.0));
        if zchange && !s.sen {
            return Err("no SEN reference to change (Shift+Ctrl+F inserts the standard one)".into());
        }
        let old = [s.par.k_b, s.par.k_ade, s.par.ka, s.par.mu];
        let pchange = old.iter().zip(&moduli).any(|(a, b)| a != b);
        if !pchange && !zchange {
            return Err("nothing changed".into());
        }
        let mut ns = s.clone();
        ns.par.k_b = moduli[0];
        ns.par.k_ade = moduli[1];
        ns.par.ka = moduli[2];
        ns.par.mu = moduli[3];
        if zchange {
            let std = geom::aref_standard();
            let std_c = Self::ref_coefs(&std);
            for c in 0..3 {
                if old_c[c] > 0.0 {
                    let f = coefs[c] / old_c[c];
                    for r in 0..3 {
                        ns.aref[r][c] *= f;
                    }
                } else {
                    for r in 0..3 {
                        ns.aref[r][c] = std[r][c] * coefs[c] / std_c[c];
                    }
                }
            }
        }
        let mut what = Vec::new();
        for (i, nm) in ["K_b", "K_ADE", "Ka", "mu"].iter().enumerate() {
            if old[i] != moduli[i] {
                what.push(format!("{nm} {} \u{2192} {}", rser::fmt_g(old[i]), rser::fmt_g(moduli[i])));
            }
        }
        if zchange {
            let nc = Self::ref_coefs(&ns.aref);
            what.push(format!("reference coefficients (x, y, z) {} {} {} \u{2192} {} {} {}", rser::fmt_g(old_c[0]), rser::fmt_g(old_c[1]), rser::fmt_g(old_c[2]), rser::fmt_g(nc[0]), rser::fmt_g(nc[1]), rser::fmt_g(nc[2])));
        }
        let what = what.join(", ");
        ns.info.notes.push(format!("parameters changed (Alt+E): {what}"));
        let entries: Vec<std::sync::RwLock<Arc<Entry>>> = self
            .entries
            .iter()
            .map(|e| {
                let o = e.read().unwrap().clone();
                std::sync::RwLock::new(Arc::new(Entry { coef: o.coef.clone(), c0: o.c0, ..Default::default() }))
            })
            .collect();
        let sessions = self.sessions.lock().unwrap().clone();
        let old_mm = self.min_model();
        let mut d = self.rebuilt(ns, entries, self.shape_off.clone(), self.main_src.clone(), sessions);
        let s2 = d.set.as_ref().unwrap();
        let basis = Basis::new(s2.l, s2.pointsym);
        let n = geom::grid_n(s2.l);
        d.model = Some(Model::new(basis.clone(), Grid::gls(n), s2.model_par(), s2.aref));
        d.disp = if n < DISPLAY_MIN_N { Some(Model::new(basis, Grid::gls(DISPLAY_MIN_N), s2.model_par(), s2.aref)) } else { None };
        // the same grid (also the other one of Ctrl+G) and Sobolev weights with the new parameters and reference
        let mm = old_mm.map(|o| {
            Arc::new(minimize::MinModel { model: Model::new(o.model.basis.clone(), o.model.grid.clone(), s2.model_par(), s2.aref), wf: o.wf.clone(), ai: o.ai, info: o.info.clone() })
        });
        *d.min_model.write().unwrap() = mm.clone().map(Some);
        d.grid_alt.store(self.grid_alt(), std::sync::atomic::Ordering::Relaxed);
        *d.string_run.lock().unwrap() = self.string_run.lock().unwrap().take();
        d.ref_new = self.ref_new || zchange;
        d.par_new = self.par_new || pchange;
        if let Some(mm) = &mm {
            for ses in d.sessions.lock().unwrap().values() {
                let mut g = ses.lock().unwrap();
                g.reset_metric();
                g.mark(mm, "Params", what.clone());
            }
        }
        Ok(d)
    }

    /// file name of the snapshot: `<stem>-snapshot.<qs2 / RData>` next to `base`
    pub fn snapshot_path(&self, base: &std::path::Path) -> std::path::PathBuf {
        let stem = base.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "object".into());
        base.with_file_name(format!("{stem}-snapshot.{}", self.object_ext()))
    }

    /// at a safe point of a computation: if a snapshot is due (see autosave), the whole object is written to
    /// `<file>-snapshot.qs2`; returns the message
    pub fn autosave_if_due(&self) -> Option<String> {
        if !autosave::due() {
            return None;
        }
        let base = autosave::base()?;
        let out = self.snapshot_path(&base);
        let h = autosave::interval_hours();
        let msg = match self.save_object(&out) {
            Ok(_) => format!("snapshot after {} h of computation: saved {} ({})", rser::fmt_g(h), out.display(), utc_now()),
            Err(e) => format!("snapshot after {} h of computation: cannot save {}: {e}", rser::fmt_g(h), out.display()),
        };
        println!("{msg}");
        autosave::saved(msg.clone());
        Some(msg)
    }

    /// C0 estimate from the Lagrange multiplier of the C constraint for member j at its present coefficients:
    /// with L = E - lam_A A - lam_V V - lam_C C stationary, changing C0 by dC0 adds -K_b dC0 grad C to grad E
    /// (Helfrich term -K_b C0 C; its 1/2 K_b C0^2 A part goes into lam_A), so the shape is stationary without the
    /// C constraint at C0' = C0 + lam_C / K_b. The multipliers come from the projection onto the Area / Volume / C
    /// tangent space in the Sobolev metric; they are exact at a constrained stationary point (|Gp| -> 0), which
    /// is also returned. The estimate itself is computed from the multiplier evaluated at C0 = 0 (same shape):
    /// C0_est = lam_C(0) / K_b. Algebraically lam_C(0) = lam_C(C0) + K_b C0, so this equals C0 + lam_C(C0) / K_b.
    /// Returns (lam_C at C0 = 0, C0 estimate, |Gp| with A, V, C at the member's C0, lam_C at the member's C0).
    pub fn c0_estimate(&self, j: usize) -> Option<(f64, f64, f64, f64)> {
        let s = self.set.as_ref().ok()?;
        if j >= s.n || s.par.k_b == 0.0 {
            return None;
        }
        let mm = self.min_model()?;
        let a = self.coef(j)?;
        let c0 = self.c0(j);
        let ev = mm.eval(&a, c0);
        let (d, lam) = mm.project(&ev.ge, &ev.js(3));
        let gp = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let lc = *lam.get(2)?;
        let ev0 = mm.eval(&a, 0.0);
        let (_, lam0) = mm.project(&ev0.ge, &ev0.js(3));
        let lc0 = *lam0.get(2)?;
        Some((lc0, lc0 / s.par.k_b, gp, lc))
    }

    /// C target of member j set in the viewer (None: not set)
    pub fn c_target(&self, j: usize) -> Option<f64> {
        self.set.as_ref().ok().and_then(|s| s.ctargets.get(j).copied().flatten())
    }

    /// Area / Volume target of shape j (from $target or set in the viewer; None: the present values are kept)
    pub fn target(&self, j: usize) -> Option<[f64; 2]> {
        self.set.as_ref().ok().and_then(|s| s.targets.get(j).copied().flatten())
    }

    /// the document with the constraint targets of member j set: Area and Volume (`av`), and the C target (`c`;
    /// Some: the C constraint is on for this member at that value, unless Alt+C is "off"; None: no C target). A
    /// minimisation session of the member continues with them (a "Targets" row in its trace). Energies are not
    /// recomputed (they do not depend on the targets). Saving writes them into $target (C only if it has a Curv row).
    pub fn with_targets(&self, j: usize, av: [f64; 2], c: Option<f64>) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if j >= s.n {
            return Err("targets belong to the main members (not to snapshots)".into());
        }
        if !(av[0] > 0.0 && av[1] > 0.0 && av.iter().all(|x| x.is_finite())) || c.map_or(false, |x| !x.is_finite()) {
            return Err("the targets must be finite, Area and Volume > 0".into());
        }
        let old_av = s.targets[j];
        let old_c = s.ctargets[j];
        if old_av == Some(av) && old_c == c {
            return Err("nothing changed".into());
        }
        let mut ns = s.clone();
        ns.targets[j] = Some(av);
        ns.ctargets[j] = c;
        let entries: Vec<std::sync::RwLock<Arc<Entry>>> = self.entries.iter().map(|e| std::sync::RwLock::new(e.read().unwrap().clone())).collect();
        let sessions = self.sessions.lock().unwrap().clone();
        let mm = self.min_model();
        let d = self.rebuilt(ns, entries, self.shape_off.clone(), self.main_src.clone(), sessions);
        *d.min_model.write().unwrap() = mm.clone().map(Some);
        d.grid_alt.store(self.grid_alt(), std::sync::atomic::Ordering::Relaxed);
        *d.string_run.lock().unwrap() = self.string_run.lock().unwrap().take();
        *d.langevin.lock().unwrap() = self.langevin.lock().unwrap().clone();
        let mut d = d;
        d.targets_new = true;
        if let (Some(mm), Some(ses)) = (&mm, d.sessions.lock().unwrap().get(&j).cloned()) {
            let fc = d.fix_c(j);
            let mut g = ses.lock().unwrap();
            g.set_targets(mm, av, if fc { Some(c) } else { None });
        }
        Ok(d)
    }

    /// $target: the edited targets of the members written in place (not for a chain with inserted / removed members,
    /// which write_chain writes as a whole)
    fn write_targets(&self, payload: &mut [u8], xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        if !self.targets_new || self.restructured() {
            return Ok(());
        }
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        // in place when $target is a plain stored double matrix; otherwise (missing, integer, ALTREP-wrapped as R
        // may write it, ...) the element is written anew
        let in_place = self.chain_off.as_ref().and_then(|co| co.target.map(|off| (co, off)));
        let force = std::env::var("MEMRBCV_REWRITE_TARGET").is_ok();
        let Some((co, off)) = in_place.filter(|_| !force) else {
            return self.write_target_element(payload, xdr, splices);
        };
        let (rows, ia, iv) = co.target_rows;
        for j in 0..s.n.min(co.n_file) {
            if let Some(t) = s.targets[j] {
                rser::Source::put_f64(payload, off, j * rows + ia, t[0], xdr);
                rser::Source::put_f64(payload, off, j * rows + iv, t[1], xdr);
            }
            if let (Some(ic), Some(c)) = (co.target_curv, s.ctargets[j]) {
                rser::Source::put_f64(payload, off, j * rows + ic, c, xdr);
            }
        }
        Ok(())
    }

    /// $target written as a new element: a double matrix [Area, Volume (, Curv) x members] with dimnames, replacing
    /// the stored $target (whatever its storage) or appended. Members without a target get their present values;
    /// the Curv row only when every member has a C target. The R symbols `dim` / `dimnames` are referenced when
    /// defined before, or defined here when the replaced element defined them.
    fn write_target_element(&self, payload: &mut [u8], xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let top = self.top.as_ref().ok_or("the targets cannot be written into this file (unknown list layout)")?;
        let n = s.n;
        let mm = self.min_model();
        let present = |j: usize| -> [f64; 3] {
            match (self.coef(j), mm.as_deref()) {
                (Some(a), Some(mm)) => {
                    let e = mm.energy_only(&a, self.c0(j));
                    [e.area, e.volume, e.curv]
                }
                _ => [f64::NAN; 3],
            }
        };
        let with_c = (0..n).all(|j| s.ctargets.get(j).copied().flatten().is_some());
        let rn: Vec<&str> = if with_c { vec!["Area", "Volume", "Curv"] } else { vec!["Area", "Volume"] };
        let rows = rn.len();
        let mut vals = Vec::with_capacity(rows * n);
        for j in 0..n {
            let p = present(j);
            let t = s.targets.get(j).copied().flatten().unwrap_or([p[0], p[1]]);
            vals.push(t[0]);
            vals.push(t[1]);
            if with_c {
                vals.push(s.ctargets[j].unwrap_or(p[2]));
            }
        }
        if vals.iter().any(|x| !x.is_finite()) {
            return Err("the targets cannot be written (no present Area / Volume)".into());
        }
        let wi = move |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let wf = move |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let chars = move |b: &mut Vec<u8>, t: &str| {
            wi(b, 9 | (1 << 18));
            wi(b, t.len() as i32);
            b.extend_from_slice(t.as_bytes());
        };
        // position of the element (start, end) or the end of the list (append)
        let pos = top.elem_names.iter().position(|x| x == "target").and_then(|i| top.list.elems.get(i).copied());
        let (start, end) = pos.map_or((top.list.end, top.list.end), |e| (e.0, e.1));
        // symbols first defined inside the replaced element must be exactly those defined here, in this order
        let mut inside: Vec<(usize, String)> = top.syms.iter().filter(|x| x.2 > start && x.2 <= end).map(|x| (x.2, x.0.clone())).collect();
        inside.sort();
        let inside: Vec<String> = inside.into_iter().map(|x| x.1).collect();
        let mut defined: Vec<String> = Vec::new();
        let mut sym = |b: &mut Vec<u8>, name: &str| -> Result<(), String> {
            match top.syms.iter().find(|x| x.0 == name) {
                Some(x) if x.2 <= start => {
                    if x.1 < (1 << 23) {
                        wi(b, ((x.1 << 8) | 255) as i32);
                    } else {
                        wi(b, 255);
                        wi(b, x.1 as i32);
                    }
                    Ok(())
                }
                Some(x) if x.2 <= end && pos.is_some() => {
                    wi(b, 1);
                    chars(b, name);
                    defined.push(name.to_string());
                    Ok(())
                }
                // appended, the symbol not in the file and none first defined after the list: defined here (it gets
                // the next reference index, nothing later refers to an index above it)
                None if pos.is_none() && top.syms.iter().all(|x| x.2 <= start) => {
                    wi(b, 1);
                    chars(b, name);
                    Ok(())
                }
                _ => Err(format!("the targets cannot be written into this file (R symbol `{name}` not defined before $target)")),
            }
        };
        let mut b = Vec::new();
        wi(&mut b, 14 | (1 << 9));
        wi(&mut b, vals.len() as i32);
        for &x in &vals {
            wf(&mut b, x);
        }
        wi(&mut b, 2 | (1 << 10));
        sym(&mut b, "dim")?;
        wi(&mut b, 13);
        wi(&mut b, 2);
        wi(&mut b, rows as i32);
        wi(&mut b, n as i32);
        wi(&mut b, 2 | (1 << 10));
        sym(&mut b, "dimnames")?;
        wi(&mut b, 19);
        wi(&mut b, 2);
        wi(&mut b, 16);
        wi(&mut b, rows as i32);
        for r in &rn {
            chars(&mut b, r);
        }
        wi(&mut b, 254);
        wi(&mut b, 254);
        if defined != inside {
            return Err(format!("the targets cannot be written into this file ($target defines the R symbols {inside:?})"));
        }
        match pos {
            Some(_) => {
                splices.push((start, end, b));
                Ok(())
            }
            None => {
                let elems: Vec<(&str, Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)> = vec![("target", Box::new(move |_| Some(b.clone())))];
                set_list_elems(payload, top, xdr, elems, splices)
            }
        }
    }

    /// $par: the changed moduli written in place (the elements must be stored doubles)
    fn write_par(&self, payload: &mut [u8], xdr: bool) -> Result<(), String> {
        if !self.par_new {
            return Ok(());
        }
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        for (nm, v) in [("K_b", s.par.k_b), ("K_ADE", s.par.k_ade), ("Ka", s.par.ka), ("mu", s.par.mu)] {
            let off = self.par_off.iter().find(|x| x.0 == nm).map(|x| x.1).ok_or_else(|| format!("$par${nm} cannot be written (not a stored double in this file)"))?;
            rser::Source::put_f64(payload, off, 0, v, xdr);
        }
        Ok(())
    }

    /// $ref of the standard reference (after Shift+Ctrl+F): gi11, gi12 (= -2F/D), gi22, dA on the stored grid,
    /// ARef [3 x 3], Lref = 1, source, as MemRBC.CUDA Chain_Ref() stores it; replaces $ref = NULL or is appended
    fn write_ref(&self, payload: &mut [u8], xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        if !self.ref_new {
            return Ok(());
        }
        let top = self.top.as_ref().ok_or("the reference cannot be written into this file")?;
        // on the file's own grid (also when Ctrl+G computes on the other one)
        let mm = self.set.as_ref().ok().and_then(minimize::MinModel::from_set).ok_or("no minimisation model")?;
        if !mm.is_stored() {
            return Err("the reference needs the stored grid of the chain".into());
        }
        let r = &mm.model.refs;
        let aref = mm.model.aref;
        let wi = move |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let wf = move |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let reals = move |v: &[f64], attr: Option<Vec<u8>>| {
            let mut b = Vec::new();
            wi(&mut b, 14 | if attr.is_some() { 1 << 9 } else { 0 });
            wi(&mut b, v.len() as i32);
            for &x in v {
                wf(&mut b, x);
            }
            if let Some(a) = attr {
                b.extend(a);
            }
            b
        };
        let refsym = move |b: &mut Vec<u8>, i: usize| {
            if i < (1 << 23) {
                wi(b, ((i << 8) | 255) as i32);
            } else {
                wi(b, 255);
                wi(b, i as i32);
            }
        };
        let names_ref = top.names_sym.map(|d| d.0);
        let dim_ref = top.dim_sym.map(|d| d.0);
        let at = top.elem_names.iter().position(|x| x == "ref").and_then(|i| top.list.elems.get(i).map(|e| e.0)).unwrap_or(top.list.end);
        if top.dim_sym.map_or(true, |d| d.1 > at) || top.names_sym.map_or(true, |d| d.1 > at) {
            return Err("the reference cannot be written into this file (R symbols dim / names not defined before $ref)".into());
        }
        let (dim_ref, names_ref) = (dim_ref.unwrap(), names_ref.unwrap());
        let gi11: Vec<f64> = r.iter().map(|p| p.gi11).collect();
        let gi12: Vec<f64> = r.iter().map(|p| p.gi12).collect();
        let gi22: Vec<f64> = r.iter().map(|p| p.gi22).collect();
        let da: Vec<f64> = r.iter().map(|p| p.da).collect();
        // ARef column-major [3 x 3] (rows l = 1, m = -1, 0, 1; columns X, Y, Z) with dim
        let av: Vec<f64> = (0..3).flat_map(|c| (0..3).map(move |row| aref[row][c])).collect();
        let mut dim = Vec::new();
        wi(&mut dim, 2 | (1 << 10));
        refsym(&mut dim, dim_ref);
        wi(&mut dim, 13);
        wi(&mut dim, 2);
        wi(&mut dim, 3);
        wi(&mut dim, 3);
        wi(&mut dim, 254);
        let src = "ellipsoid (l = 1 of ARef)";
        let mut sb = Vec::new();
        wi(&mut sb, 16);
        wi(&mut sb, 1);
        wi(&mut sb, 9 | (1 << 18));
        wi(&mut sb, src.len() as i32);
        sb.extend_from_slice(src.as_bytes());
        let items: Vec<(&str, Vec<u8>)> = vec![
            ("gi11", reals(&gi11, None)),
            ("gi12", reals(&gi12, None)),
            ("gi22", reals(&gi22, None)),
            ("dA", reals(&da, None)),
            ("ARef", reals(&av, Some(dim))),
            ("Lref", reals(&[1.0], None)),
            ("source", sb),
        ];
        let mut b = Vec::new();
        wi(&mut b, 19 | (1 << 9));
        wi(&mut b, items.len() as i32);
        for (_, v) in &items {
            b.extend_from_slice(v);
        }
        wi(&mut b, 2 | (1 << 10));
        refsym(&mut b, names_ref);
        wi(&mut b, 16);
        wi(&mut b, items.len() as i32);
        for (nm, _) in &items {
            wi(&mut b, 9 | (1 << 18));
            wi(&mut b, nm.len() as i32);
            b.extend_from_slice(nm.as_bytes());
        }
        wi(&mut b, 254);
        let elems: Vec<(&str, Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)> = vec![("ref", Box::new(move |_| Some(b.clone())))];
        set_list_elems(payload, top, xdr, elems, splices)
    }

    /// a $StringTrans written by a viewer before 2026-11-23 (no $E_unit, E already in aJ) and not replaced in this
    /// session: the fields MemRBC.CUDA expects are added (E_unit = "aJ", x0, GN, c0_mode, ortho_proj); without
    /// E_unit, R's Chain_load() would take E for E/Es and multiply it by Es
    fn upgrade_stringtrans(&self, payload: &mut [u8], xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        let Some(span) = &self.st_span else { return Ok(()) };
        if self.string_result().is_some() || self.replace_stringtrans {
            return Ok(()); // written anew by write_tracks
        }
        let Ok(s) = &self.set else { return Ok(()) };
        let Some(st) = s.string_trans.as_ref() else { return Ok(()) };
        if span.elem_names.iter().any(|x| x == "E_unit") || !st.method.starts_with("MemRBCV viewer") {
            return Ok(());
        }
        let wi = move |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let wf = move |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let na = f64::from_bits(0x7FF0_0000_0000_07A2);
        let reals = move |v: &[f64]| {
            let mut b = Vec::new();
            wi(&mut b, 14);
            wi(&mut b, v.len() as i32);
            for &x in v {
                wf(&mut b, if x.is_nan() { na } else { x });
            }
            b
        };
        let strsxp = move |t: &str| {
            let mut b = Vec::new();
            wi(&mut b, 16);
            wi(&mut b, 1);
            wi(&mut b, 9 | (1 << 18));
            wi(&mut b, t.len() as i32);
            b.extend_from_slice(t.as_bytes());
            b
        };
        let mut lgl = Vec::new();
        wi(&mut lgl, 10);
        wi(&mut lgl, 1);
        wi(&mut lgl, 1);
        let n = st.x.len();
        let x0: Vec<f64> = (0..n).map(|j| j as f64 / (n.max(2) - 1) as f64).collect();
        let mut items: Vec<(&str, Vec<u8>)> = vec![("E_unit", strsxp("aJ")), ("c0_mode", strsxp("arc")), ("ortho_proj", lgl)];
        if !span.elem_names.iter().any(|x| x == "x0") {
            items.push(("x0", reals(&x0)));
        }
        if !span.elem_names.iter().any(|x| x == "GN") {
            items.push(("GN", reals(&st.gperp)));
        }
        let elems: Vec<(&str, Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)> = items.into_iter().map(|(k, b)| (k, Box::new(move |_| Some(b.clone())) as Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)).collect();
        set_list_elems(payload, span, xdr, elems, splices)
    }

    /// new Sobolev weights (recomputed in the viewer) into $basis: $wf, $weights_power (p, or NA) and
    /// $weights_type (a list as Chain_weights of MemRBC.CUDA writes it); elements are replaced or appended
    fn write_weights(&self, payload: &mut [u8], xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
        let Some(kind) = self.weights_new.lock().unwrap().clone() else { return Ok(()) };
        // objects without a $basis list (e.g. MemRBC): the weights are used in this session only
        let Some(span) = &self.basis_span else { return Ok(()) };
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let wi = move |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let wf = move |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
        let reals = |v: &[f64]| {
            let mut b = Vec::new();
            wi(&mut b, 14);
            wi(&mut b, v.len() as i32);
            for &x in v {
                wf(&mut b, x);
            }
            b
        };
        let strsxp = |t: &str| {
            let mut b = Vec::new();
            wi(&mut b, 16);
            wi(&mut b, 1);
            wi(&mut b, 9 | (1 << 18));
            wi(&mut b, t.len() as i32);
            b.extend_from_slice(t.as_bytes());
            b
        };
        let power = match &kind {
            minimize::Weights::Power(p) => reals(&[*p]),
            _ => {
                let mut b = Vec::new();
                wi(&mut b, 10);
                wi(&mut b, 1);
                wi(&mut b, i32::MIN);
                b
            }
        };
        let items: Vec<(&str, Vec<u8>)> = match &kind {
            minimize::Weights::Power(p) => vec![("type", strsxp("power")), ("power", reals(&[*p]))],
            minimize::Weights::Physical { c, c0 } => vec![("type", strsxp("physical")), ("c", reals(&[*c])), ("c0", reals(&[*c0]))],
            minimize::Weights::Hessian { nprobe, per_l, floor, c0 } => vec![
                ("type", strsxp("hessian")),
                ("per", strsxp(if *per_l { "l" } else { "lm" })),
                ("nprobe", reals(&[*nprobe as f64])),
                ("floor", reals(&[*floor])),
                ("C0", reals(c0)),
            ],
        };
        // named list; the `names` symbol by reference, or defined here when the replaced element defined it
        let wtype = move |names: NamesSym| -> Option<Vec<u8>> {
            let mut b = Vec::new();
            wi(&mut b, 19 | (1 << 9));
            wi(&mut b, items.len() as i32);
            for (_, v) in &items {
                b.extend_from_slice(v);
            }
            wi(&mut b, 2 | (1 << 10));
            match names {
                NamesSym::Ref(i) if i < (1 << 23) => wi(&mut b, ((i << 8) | 255) as i32),
                NamesSym::Ref(i) => {
                    wi(&mut b, 255);
                    wi(&mut b, i as i32);
                }
                NamesSym::Define => {
                    wi(&mut b, 1);
                    wi(&mut b, 9 | (1 << 18));
                    wi(&mut b, 5);
                    b.extend_from_slice(b"names");
                }
                NamesSym::Unavailable => return None,
            }
            wi(&mut b, 16);
            wi(&mut b, items.len() as i32);
            for (nm, _) in &items {
                wi(&mut b, 9 | (1 << 18));
                wi(&mut b, nm.len() as i32);
                b.extend_from_slice(nm.as_bytes());
            }
            wi(&mut b, 254);
            Some(b)
        };
        let wfb = reals(&mm.wf);
        let elems: Vec<(&str, Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)> = vec![
            ("wf", Box::new(move |_| Some(wfb.clone()))),
            ("weights_power", Box::new(move |_| Some(power.clone()))),
            ("weights_type", Box::new(wtype)),
        ];
        set_list_elems(payload, span, xdr, elems, splices)
    }

    /// the string stored in the file ($StringTrans, one entry per member), as a result to show; the energies are
    /// those of the members as they are now (computed on the stored grid when the views are ready, else from the
    /// file)
    pub fn stored_string(&self) -> Option<string::StringResult> {
        let s = self.set.as_ref().ok()?;
        let st = s.string_trans.as_ref()?;
        let n = s.n;
        if st.x.len() != n || self.restructured() {
            return None;
        }
        let es = s.par.es;
        let e: Vec<f64> = (0..n).map(|j| self.cached_view(j).map(|v| v.energy.e).unwrap_or_else(|| st.e.get(j).copied().unwrap_or(f64::NAN))).collect();
        if e.iter().any(|x| !x.is_finite()) {
            return None;
        }
        Some(string::StringResult {
            s: st.x.clone(),
            e_es: e.iter().map(|x| x / es).collect(),
            e,
            c: st.c.clone(),
            c0: (0..n).map(|j| self.c0(j)).collect(),
            gperp: st.gperp.clone(),
            length: st.length,
            iterations: st.iterations,
            climb: st.climb,
            converged: st.converged,
            de_max: f64::NAN,
            dx_rel: f64::NAN,
            g_climb: f64::NAN,
            de_rms: f64::NAN,
            d_barrier: f64::NAN,
            ..Default::default()
        })
    }

    /// normalised arc length of the main members along the chain in the Sobolev (W) metric, each member rotated
    /// onto its predecessor first (as in the string method)
    pub fn member_arclength(&self) -> Option<Vec<f64>> {
        let mm_arc = self.min_model()?;
        let mm = &*mm_arc;
        let n = self.n_shapes();
        if n < 2 {
            return None;
        }
        let mut prev = self.coef(0)?;
        let mut l = vec![0.0; n];
        for j in 1..n {
            let a = self.coef(j)?;
            let r = string::best_rotation(mm, &prev, &a);
            let ar = string::rotate(&a, &r, mm.ai);
            let d: Vec<f64> = ar.iter().zip(&prev).map(|(x, y)| x - y).collect();
            l[j] = l[j - 1] + mm.nw(&d);
            prev = ar;
        }
        let t = l[n - 1].max(1e-300);
        Some(l.iter().map(|x| x / t).collect())
    }

    /// result of the string set up with Ctrl+K / --string, if it has run
    pub fn string_result(&self) -> Option<string::StringResult> {
        self.string_run.lock().unwrap().as_ref().map(|r| r.result.clone()).filter(|r| r.iterations > 0)
    }

    /// a new chain for a string (minimum energy path): the first and the last member as fixed ends and `n_inner`
    /// images interpolated linearly between them (after the last one has been rotated onto the first); no C
    /// constraint; the $StringTrans of the file is replaced on saving
    pub fn new_string(&self, n_inner: usize) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err("a string needs a MemChain or MemRBC 0.7.0 object".into());
        }
        if s.n < 2 {
            return Err("a string needs two end shapes (at least 2 members)".into());
        }
        if let Some(b) = self.chain_off.as_ref().and_then(|c| c.blocked.clone()) {
            return Err(format!("the chain cannot be written back with new members: {b}"));
        }
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let n = s.n;
        let (a0, a1) = (self.coef(0).ok_or("no coefficients")?, self.coef(n - 1).ok_or("no coefficients")?);
        let t0 = s.targets[0].unwrap_or_else(|| { let e = mm.energy_only(&a0, self.c0(0)); [e.area, e.volume] });
        let t1 = s.targets[n - 1].unwrap_or_else(|| { let e = mm.energy_only(&a1, self.c0(n - 1)); [e.area, e.volume] });
        let run = string::StringRun::from_ends(mm, &a0, &a1, (self.c0(0), self.c0(n - 1)), (t0, t1), n_inner);
        let mut d = self.keep(&[0, n - 1], "")?;
        for j in 1..=n_inner {
            let nd = d.with_member(j, run.images[j].clone(), run.c0[j], Some(run.targets[j]));
            d = nd;
        }
        d.set_coef(n_inner + 1, Some(run.images[n_inner + 1].clone()));
        d.c_constraint = false;
        d.replace_stringtrans = true;
        let mut run = run;
        run.update_result(mm, vec![0.0; n_inner + 2]);
        run.result.iterations = 0;
        run.result.history.clear();
        *d.string_run.lock().unwrap() = Some(run);
        Ok(d)
    }

    /// hierarchical refinement of a string (Ctrl+H, --string-hsteps): a new member between every two neighbouring
    /// members, at the parameter midpoint of the natural cubic spline through the members over their arc length in
    /// the W metric (each member rotated onto its predecessor first). Coefficients and C0 are spline-interpolated,
    /// the Area / Volume targets are the means of the neighbours, and the new members are put back onto them.
    /// N members become 2N - 1; the BB step lengths of a running string are carried over.
    pub fn refine_string(&self) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err("a string needs a MemChain or MemRBC 0.7.0 object".into());
        }
        let n = s.n;
        if n < 2 {
            return Err("a string needs at least 2 members".into());
        }
        if let Some(b) = self.chain_off.as_ref().and_then(|c| c.blocked.clone()) {
            return Err(format!("the chain cannot be written back with new members: {b}"));
        }
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        // members rotated onto their predecessors, arc length in the W metric
        let mut img: Vec<Vec<f64>> = Vec::with_capacity(n);
        let mut t = vec![0.0; n];
        for j in 0..n {
            let a = self.coef(j).ok_or("no coefficients")?;
            let a = match img.last() {
                Some(p) => string::rotate(&a, &string::best_rotation(mm, p, &a), mm.ai),
                None => a.to_vec(),
            };
            if j > 0 {
                let d: Vec<f64> = a.iter().zip(&img[j - 1]).map(|(x, y)| x - y).collect();
                t[j] = t[j - 1] + mm.nw(&d);
                if !(t[j] > t[j - 1]) {
                    return Err(format!("members {} and {} coincide", j, j + 1));
                }
            }
            img.push(a);
        }
        // spline through coefficients and C0 together
        let y: Vec<Vec<f64>> = (0..n).map(|j| img[j].iter().copied().chain(std::iter::once(self.c0(j))).collect()).collect();
        let mids = string::spline_midpoints(&t, &y);
        let tg: Vec<[f64; 2]> = (0..n).map(|j| s.targets[j].unwrap_or_else(|| { let e = mm.energy_only(&img[j], self.c0(j)); [e.area, e.volume] })).collect();
        let mut new: Vec<(Vec<f64>, f64, [f64; 2])> = Vec::with_capacity(n - 1);
        for (i, m) in mids.into_iter().enumerate() {
            let c0 = m[m.len() - 1];
            let target = [0.5 * (tg[i][0] + tg[i + 1][0]), 0.5 * (tg[i][1] + tg[i + 1][1])];
            let a = mm.consiter(m[..m.len() - 1].to_vec(), c0, &target, 5, 1e-11);
            new.push((a, c0, target));
        }
        // insert from the back so that the positions before stay valid
        let mut d: Option<Doc> = None;
        for i in (0..n - 1).rev() {
            let (a, c0, target) = new[i].clone();
            let nd = match &d {
                Some(x) => x.with_member(i + 1, a, c0, Some(target)),
                None => self.with_member(i + 1, a, c0, Some(target)),
            };
            d = Some(nd);
        }
        let mut d = d.unwrap();
        // the old members in the aligned frame (rotations do not change the energy)
        for j in 1..n {
            d.set_coef(2 * j, Some(img[j].clone()));
        }
        d.c_constraint = false;
        d.replace_stringtrans = true;
        let images: Vec<Vec<f64>> = (0..2 * n - 1).map(|j| d.coef(j).unwrap_or_default()).collect();
        let c0s: Vec<f64> = (0..2 * n - 1).map(|j| d.c0(j)).collect();
        let targets: Vec<[f64; 2]> = (0..2 * n - 1).map(|j| if j % 2 == 0 { tg[j / 2] } else { new[j / 2].2 }).collect();
        let mut run = string::StringRun::new(images, c0s, targets);
        if let Some(old) = self.string_run.lock().unwrap().as_ref().filter(|r| r.images.len() == n) {
            let oa = old.alphas();
            run.set_alphas((0..2 * n - 1).map(|j| if j % 2 == 0 { oa[j / 2] } else { (oa[j / 2] * oa[j / 2 + 1]).sqrt() }).collect());
            run.result.iterations = old.result.iterations;
            run.result.history = old.result.history.clone();
        } else if let Some(st) = s.string_trans.as_ref() {
            run.result.iterations = st.iterations;
        }
        run.update_result(mm, vec![0.0; 2 * n - 1]);
        *d.string_run.lock().unwrap() = Some(run);
        Ok(d)
    }

    /// run at most `iters` string iterations on the members, until the convergence criterion `tol` holds;
    /// climbing image: `climb` Some(true) always, Some(false) never, None (auto): without until the path is
    /// stationary (or half the iterations are used), then with it until the saddle has converged too; the
    /// members' coefficients are updated after every iteration; `stop` ends early
    pub fn run_string(&self, iters: usize, climb: Option<bool>, tol: &string::StringTol, progress: &dyn Fn(&str), after: &dyn Fn(&string::StringResult), stop: &dyn Fn() -> bool) -> Result<string::StringResult, String> {
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let _work = autosave::Work::new();
        // the run state is taken out of the document while iterating, so that the window (which reads the
        // document) is never blocked by the lock during a long run; it is put back at the end
        let taken = self.string_run.lock().unwrap().take();
        let mut g = taken;
        if g.is_none() {
            // continue on the current members
            let s = self.set.as_ref().map_err(|e| e.clone())?;
            let n = s.n;
            let images: Vec<Vec<f64>> = (0..n).map(|j| self.coef(j).unwrap_or_default()).collect();
            let targets: Vec<[f64; 2]> = (0..n).map(|j| s.targets[j].unwrap_or_else(|| { let e = mm.energy_only(&images[j], self.c0(j)); [e.area, e.volume] })).collect();
            g = Some(string::StringRun::new(images, (0..n).map(|j| self.c0(j)).collect(), targets));
        }
        let run = g.as_mut().unwrap();
        run.result.converged = false;
        run.result.stable = 0;
        let mut climbing = climb.unwrap_or(false);
        for k in 0..iters {
            if stop() {
                break;
            }
            run.iterate(mm, climbing, progress);
            if run.criterion(tol, climbing) {
                run.result.stable += 1;
            } else {
                run.result.stable = 0;
            }
            let stable = run.result.stable >= tol.window;
            if climb.is_none() && !climbing && (stable || (k + 1 >= iters / 2 && iters >= 4)) {
                // auto: the path is stationary (or half the budget used): now the climbing image
                climbing = true;
                run.result.stable = 0;
            } else if stable {
                run.result.converged = true;
            }
            for (j, a) in run.images.iter().enumerate() {
                self.set_member(j, a.clone(), run.c0[j]);
            }
            after(&run.result);
            if autosave::due() {
                // the run state back into the document for the snapshot ($StringTrans)
                *self.string_run.lock().unwrap() = Some(run.clone());
                self.autosave_if_due();
                self.string_run.lock().unwrap().take();
            }
            if run.result.converged {
                break;
            }
        }
        let r = run.result.clone();
        *self.string_run.lock().unwrap() = g;
        Ok(r)
    }

    /// Langevin / MALA run of `steps` steps on all main members (each an independent chain, see langevin.rs); the
    /// members follow the run (live), and the run is kept for saving ($Langevin, snapshots appended to $LCh). The
    /// step dt continues from an earlier run of this session unless given. `after` is called after every block of
    /// at most `block` steps.
    pub fn run_langevin(&self, steps: usize, settings: langevin::Settings, block: usize, after: &dyn Fn(&langevin::Run), stop: &dyn Fn() -> bool) -> Result<Arc<langevin::Run>, String> {
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let n = s.n;
        if n == 0 || steps == 0 {
            return Err("nothing to run".into());
        }
        let x: Vec<Vec<f64>> = (0..n).map(|j| self.coef(j).ok_or("no coefficients")).collect::<Result<_, _>>()?;
        let c0: Vec<f64> = (0..n).map(|j| self.c0(j)).collect();
        let targets: Vec<[f64; 2]> = (0..n).map(|j| s.targets[j].unwrap_or_else(|| { let e = mm.energy_only(&x[j], c0[j]); [e.area, e.volume] })).collect();
        let rho = settings.rho.unwrap_or(s.par.rho);
        let dt_prev = self.langevin.lock().unwrap().as_ref().filter(|r| r.members.len() == n).map(|r| r.members.iter().map(|m| m.dt).collect());
        let _work = autosave::Work::new();
        let mut run = langevin::Run::new(mm, x, c0, targets, steps, settings, string::kt_aj(), rho, dt_prev);
        while run.step < run.steps && !stop() {
            let k = run.next_block(block);
            run.advance(mm, k);
            for (j, m) in run.members.iter().enumerate() {
                self.set_coef(j, Some(m.state.x.clone()));
            }
            after(&run);
            if autosave::due() {
                // the run so far as $Langevin, its snapshots so far in $LCh
                let prev = self.langevin.lock().unwrap().replace(Arc::new(run.clone()));
                let n0 = self.lch_new.lock().unwrap().len();
                self.lch_new.lock().unwrap().extend(run.snapshots.iter().cloned());
                self.autosave_if_due();
                self.lch_new.lock().unwrap().truncate(n0);
                *self.langevin.lock().unwrap() = prev;
            }
        }
        // a stopped run: its snapshots so far, the samples recorded so far
        self.lch_new.lock().unwrap().extend(run.snapshots.iter().cloned());
        let r = Arc::new(run);
        *self.langevin.lock().unwrap() = Some(r.clone());
        Ok(r)
    }

    /// the trajectory snapshots of member j (or of the member a snapshot j belongs to) in the order they were
    /// recorded: (shape index, step)
    pub fn trajectory(&self, j: usize) -> Vec<(usize, f64)> {
        let Ok(s) = &self.set else { return Vec::new() };
        let member = if j < s.n { Some(j) } else { s.la_member.get(j - s.n).copied().flatten().map(|m| m.0) };
        let Some(m) = member else { return Vec::new() };
        s.la_member.iter().enumerate().filter_map(|(i, x)| x.filter(|x| x.0 == m).map(|x| (s.n + i, x.1))).collect()
    }

    /// the member a shape belongs to: itself for main members, the recorded member for trajectory snapshots
    pub fn member_of(&self, j: usize) -> Option<usize> {
        let s = self.set.as_ref().ok()?;
        if j < s.n {
            Some(j)
        } else {
            s.la_member.get(j - s.n).copied().flatten().map(|m| m.0)
        }
    }

    /// the document with the snapshots of a Langevin run of this session added as trajectory snapshots (shown with
    /// Shift+Left/Right, animated with Ctrl+L / Ctrl+M); they are saved through $LCh, not as edited shapes
    pub fn with_snapshots(&self, snaps: &[langevin::Snapshot]) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if snaps.is_empty() {
            return Err("no snapshots".into());
        }
        let mut ns = s.clone();
        let mut entries: Vec<std::sync::RwLock<Arc<Entry>>> = self.entries.iter().map(|e| std::sync::RwLock::new(e.read().unwrap().clone())).collect();
        let mut shape_off = self.shape_off.clone();
        let k = s.k;
        for sn in snaps {
            for (col, a) in sn.phi.iter().enumerate() {
                if a.len() != 3 * k {
                    continue;
                }
                ns.phi.extend_from_slice(a);
                ns.c0.push(sn.c0.get(col).copied().unwrap_or(s.c0[0]));
                ns.la_label.push(format!("Langevin step {} (this session) member {}", sn.step, col + 1));
                ns.la_member.push(Some((col, sn.step as f64)));
                ns.targets.push(None);
                ns.ctargets.push(None);
                ns.src_nodes.push(None);
                ns.n_la += 1;
                entries.push(std::sync::RwLock::new(Arc::new(Entry::default())));
                shape_off.push(None);
            }
        }
        let sessions = self.sessions.lock().unwrap().clone();
        let d = self.rebuilt(ns, entries, shape_off, self.main_src.clone(), sessions);
        d.grid_alt.store(self.grid_alt(), std::sync::atomic::Ordering::Relaxed);
        *d.string_run.lock().unwrap() = self.string_run.lock().unwrap().take();
        *d.langevin.lock().unwrap() = self.langevin.lock().unwrap().clone();
        *d.lch_new.lock().unwrap() = self.lch_new.lock().unwrap().clone();
        Ok(d)
    }

    /// a trajectory (shape indices in recorded order) condensed to at most `max` frames by significant shape
    /// change: walking along the trajectory, a frame is kept when its distance to the last kept frame reaches a
    /// threshold; the distance is that of the coefficients in the Sobolev metric (|x|_W, W = 1/wf, as the string
    /// arc length) after the optimal rigid rotation onto the last kept frame, so rotational diffusion does not count.
    /// The threshold is chosen (bisection) so that as many frames as possible, at most `max`, are kept; first and last
    /// frame always. Returns the kept frames and the threshold.
    pub fn condense_trajectory(&self, frames: &[usize], max: usize) -> (Vec<usize>, f64) {
        let max = max.max(2);
        if frames.len() <= max {
            return (frames.to_vec(), 0.0);
        }
        let Some(mm) = self.min_model() else { return (frames.to_vec(), 0.0) };
        let co: Vec<Vec<f64>> = frames.iter().map(|&j| self.coef(j).unwrap_or_default()).collect();
        if co.iter().any(|c| c.len() != 3 * mm.ai) {
            return (frames.to_vec(), 0.0);
        }
        let dist = |a: &[f64], b: &[f64]| -> f64 {
            let r = string::best_rotation(&mm, a, b);
            let rb = string::rotate(b, &r, mm.ai);
            let d: Vec<f64> = rb.iter().zip(a).map(|(x, y)| x - y).collect();
            mm.nw(&d)
        };
        let pick = |th: f64| -> Vec<usize> {
            let mut kept = vec![0usize];
            let mut last = 0usize;
            for i in 1..co.len() - 1 {
                if dist(&co[last], &co[i]) >= th {
                    kept.push(i);
                    last = i;
                }
            }
            kept.push(co.len() - 1);
            kept
        };
        // changes below round-off (relative 1e-9, e.g. pure rotations) never count
        let floor = 1e-9 * mm.nw(&co[0]).max(1e-300);
        let at_floor = pick(floor);
        if at_floor.len() <= max {
            return (at_floor.into_iter().map(|i| frames[i]).collect(), floor);
        }
        // upper bound of the threshold: the largest distance from the first frame
        let mut hi = co.iter().map(|c| dist(&co[0], c)).fold(0.0f64, f64::max).max(floor);
        let mut lo = floor;
        let mut best = pick(hi);
        let mut best_th = hi;
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let k = pick(mid);
            if k.len() <= max {
                hi = mid;
                if k.len() >= best.len() {
                    best = k;
                    best_th = mid;
                }
            } else {
                lo = mid;
            }
            if best.len() == max {
                break;
            }
        }
        (best.into_iter().map(|i| frames[i]).collect(), best_th)
    }

    /// $Langevin of the last run, laid out as $MMC of MemRBC.CUDA: sample (matrices [step, member] of Area, Volume,
    /// Curv, E, W, accepted), acc_rate, kT, steps, dt, par
    pub fn langevin_w(&self) -> Option<rwrite::W> {
        use rwrite::W;
        let r = self.langevin.lock().unwrap().clone()?;
        let n = r.members.len();
        let rows = r.members.iter().map(|m| m.samples.len()).min().unwrap_or(0);
        let col = |c: usize| -> Vec<f64> { (0..n).flat_map(|j| r.members[j].samples[..rows].iter().map(move |x| x[c])).collect() };
        let acc: Vec<i32> = (0..n).flat_map(|j| r.members[j].samples[..rows].iter().map(|x| (x[5] > 0.5) as i32)).collect();
        let sample = W::named(vec![
            ("Area", W::real(col(0)).dim(rows, n)),
            ("Volume", W::real(col(1)).dim(rows, n)),
            ("Curv", W::real(col(2)).dim(rows, n)),
            ("E", W::real(col(3)).dim(rows, n)),
            ("W", W::real(col(4)).dim(rows, n)),
            ("accepted", W::new(rwrite::V::Lgl(acc)).dim(rows, n)),
        ]);
        let set = &r.settings;
        Some(W::named(vec![
            ("sample", sample),
            ("acc_rate", W::real(r.acc_rate())),
            ("kT", W::real(vec![r.kt; n])),
            ("steps", W::real1(r.step as f64)),
            ("dt", W::real(r.members.iter().map(|m| m.dt).collect())),
            (
                "par",
                W::named(vec![
                    ("method", W::str1(if set.mala { "MALA" } else { "ULA" })),
                    ("dt0", W::real1(r.dt0)),
                    ("burnin", W::real1(r.burnin as f64)),
                    ("adapt", W::lgl1(Some(set.adapt && set.mala))),
                    ("target_acc", W::real1(set.target_acc)),
                    ("rho", W::real1(r.rho)),
                    ("seed", W::real1(set.seed as f64)),
                    ("sample_every", W::real1(set.sample_every as f64)),
                    ("LChfreq", W::real1(set.snap_every as f64)),
                    ("weights", W::str1(&r.weights)),
                    // mobility along the Area / Volume penalty normals relative to the Sobolev weights (per member, the
                    // smaller of the two; 1: plain Sobolev weights)
                    ("constraint_mobility", W::real(r.members.iter().map(|m| m.precond.c.iter().copied().fold(1.0, f64::min)).collect())),
                    ("precision", W::str1(if geom::precision_mixed() { "mixed" } else { "double" })),
                    ("program", W::str1("MemRBCV viewer: overdamped Langevin dynamics in the Sobolev metric, penalty energy E + rho ((A - A_t)^2 + (V - V_t)^2)")),
                ]),
            ),
        ]))
    }

    /// the new $LCh entries (snapshots of this session's Langevin runs) as MemRBC.CUDA's .lch_add() writes them:
    /// list(phi [3 Ai x N], C0, app = "Langevin", step, time, info = list(kT, W))
    pub fn lch_w(&self) -> Vec<rwrite::W> {
        use rwrite::W;
        let Ok(s) = &self.set else { return Vec::new() };
        let (k, ko, off) = (s.k, s.k_orig, if s.l0 { 1 } else { 0 });
        let time = utc_now();
        self.lch_new
            .lock()
            .unwrap()
            .iter()
            .map(|sn| {
                let n = sn.phi.len();
                let mut phi = vec![0.0; 3 * ko * n];
                for (j, a) in sn.phi.iter().enumerate() {
                    for b in 0..3 {
                        for r in 0..k {
                            phi[j * 3 * ko + b * ko + r + off] = a[b * k + r];
                        }
                    }
                }
                W::named(vec![
                    ("phi", W::real(phi).dim(3 * ko, n)),
                    ("C0", W::real(sn.c0.clone())),
                    ("app", W::str1("Langevin")),
                    ("step", W::real1(sn.step as f64)),
                    ("time", W::str1(&time)),
                    ("info", W::named(vec![("kT", W::real(vec![sn.kt; n])), ("W", W::real(sn.w.clone()))])),
                ])
            })
            .collect()
    }

    /// a MemRBC 0.7.0 object (read as a chain) as a MemChain object, as MemRBC.CUDA Chain_from_MemRBC() builds it
    /// (stored grid with its triangulation, basis without the Ylm matrices, SEN reference from the l = 1 rows of
    /// ARef, targets of $bas$Target, Sobolev weights as used), with all current members, $LA snapshots, recorded
    /// spicule tracks and minimisation history. Returns it with the number of members changed in the viewer.
    fn memchain_object(&self, s: &shapes::ShapeSet) -> Result<(rwrite::W, usize), String> {
        use rwrite::W;
        let conv = s.conv.as_ref().ok_or("not a converted object")?;
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let (n, k) = (s.n, s.k);
        let mut phi = Vec::with_capacity(3 * k * n);
        let mut changed = 0;
        for j in 0..n {
            phi.extend(self.coef(j).ok_or("no coefficients")?);
            if self.is_edited(j) {
                changed += 1;
            }
        }
        let gv = |nm: &str| conv.grid.iter().find(|x| x.0 == nm).map(|x| x.1.clone());
        let (u, v) = (gv("U").ok_or("grid without U")?, gv("V").ok_or("grid without V")?);
        let np = u.len();
        let mut x = vec![0.0; 3 * np];
        for i in 0..np {
            x[i] = u[i].sin() * v[i].cos();
            x[np + i] = u[i].sin() * v[i].sin();
            x[2 * np + i] = u[i].cos();
        }
        let mut grid: Vec<(&str, W)> = vec![("type", W::str1(&conv.grid_type)), ("U", W::real(u)), ("V", W::real(v)), ("ndof", W::int1(np as i32))];
        for nm in ["w", "wp", "nu", "nv", "wx", "wy"] {
            if let Some(val) = gv(nm) {
                grid.push((nm, W::real(val)));
            }
        }
        grid.push(("X", W::real(x).dim(np, 3)));
        let faces: Vec<i32> = conv.faces.iter().flat_map(|f| f.iter().map(|&i| i as i32 + 1)).collect();
        grid.push(("faces", W::int(faces).dim(3, conv.faces.len())));
        let grid = W::named(grid).class(&["MemChainGrid"]);
        // basis (the Ylm matrices are not stored; MemRBC.CUDA recomputes them)
        let b = &mm.model.basis;
        let mut ls = Vec::new();
        let mut ms = Vec::new();
        for l in 1..=b.l_max as i32 {
            if b.pointsym && l % 2 == 0 {
                continue;
            }
            for m in -l..=l {
                ls.push(l);
                ms.push(m);
            }
        }
        let gtk: Vec<f64> = ls.iter().map(|&l| (l * l * (l + 1) * (l + 1)) as f64).collect();
        let basis = W::named(vec![
            ("L", W::int1(b.l_max as i32)),
            ("Ai", W::int1(b.ai as i32)),
            ("l", W::int(ls)),
            ("m", W::int(ms)),
            ("G.tk", W::real(gtk)),
            ("wf", W::real(mm.wf.clone())),
            ("weights_power", match self.weights_new.lock().unwrap().as_ref() {
                Some(minimize::Weights::Power(p)) => W::real1(*p),
                _ => W::lgl1(None),
            }),
            ("pointsym", W::lgl1(Some(b.pointsym))),
        ]);
        let basis = match self.weights_new.lock().unwrap().clone() {
            Some(minimize::Weights::Power(p)) => basis.with_elem("weights_type", W::named(vec![("type", W::str1("power")), ("power", W::real1(p))])),
            Some(minimize::Weights::Physical { c, c0 }) => basis.with_elem("weights_type", W::named(vec![("type", W::str1("physical")), ("c", W::real1(c)), ("c0", W::real1(c0))])),
            Some(minimize::Weights::Hessian { nprobe, per_l, floor, c0 }) => basis.with_elem(
                "weights_type",
                W::named(vec![("type", W::str1("hessian")), ("per", W::str1(if per_l { "l" } else { "lm" })), ("nprobe", W::real1(nprobe as f64)), ("floor", W::real1(floor)), ("C0", W::real(c0))]),
            ),
            None => basis,
        };
        // SEN reference on the grid (gi12 already x2, as R stores it)
        let r = &mm.model.refs;
        let aref: Vec<f64> = (0..3).flat_map(|c| (0..3).map(move |row| s.aref[row][c])).collect();
        let reference = W::named(vec![
            ("gi11", W::real(r.iter().map(|p| p.gi11).collect())),
            ("gi12", W::real(r.iter().map(|p| p.gi12).collect())),
            ("gi22", W::real(r.iter().map(|p| p.gi22).collect())),
            ("dA", W::real(r.iter().map(|p| p.da).collect())),
            ("ARef", W::real(aref).dim(3, 3)),
            ("Lref", W::real1(1.0)),
            ("source", W::str1("ellipsoid (l = 1 of ARef)")),
        ]);
        let mut target = Vec::with_capacity(2 * n);
        for j in 0..n {
            let t = s.targets[j].or(s.targets.iter().flatten().next().copied()).unwrap_or([140.0, 100.0]);
            target.extend_from_slice(&t);
        }
        let target = W::real(target).dim(2, n).with("dimnames", W::list(vec![W::strs(&["Area", "Volume"]), W::null()]));
        let p = &s.par;
        let par = W::named(vec![
            ("K_b", W::real1(p.k_b)),
            ("K_ADE", W::real1(p.k_ade)),
            ("Ka", W::real1(p.ka)),
            ("mu", W::real1(p.mu)),
            ("a2", W::real1(p.a2)),
            ("a3", W::real1(p.a3)),
            ("a4", W::real1(p.a4)),
            ("b0", W::real1(p.b0)),
            ("b1", W::real1(p.b1)),
            ("b2", W::real1(p.b2)),
            ("Es", W::real1(p.es)),
            ("rho", W::real1(p.rho)),
        ]);
        let note = format!(
            "converted from MemRBC 0.7.0 object{} by the MemRBCV viewer; L = {} , grid {}",
            if conv.string { " ($StringTrans string)" } else { "" },
            s.l,
            conv.grid_type
        );
        let mut items: Vec<(&str, W)> = vec![
            ("phi", W::real(phi).dim(3 * k, n)),
            ("C0", W::real((0..n).map(|j| self.c0(j)).collect())),
            ("grid", grid),
            ("basis", basis),
            ("ref", reference),
            ("target", target),
            ("par", par),
            ("device", W::str1("cpu")),
            ("dtype", W::str1("float64")),
            ("history", W::list(vec![W::str1(&note)])),
            ("proc_time", W::real1(0.0)),
        ];
        if s.n_la > 0 {
            let la: Vec<W> = (n..n + s.n_la).filter_map(|j| self.coef(j).map(|a| W::real(a).dim(k, 3).with("C0", W::real1(self.c0(j))))).collect();
            items.push(("LA", W::list(la)));
        }
        let (tracks, traces) = self.track_matrices(s);
        let mat = |d: Vec<Vec<f64>>, nc: usize| W::list(d.into_iter().map(|x| if x.is_empty() { W::null() } else { let m = x.len() / nc; W::real(x).dim(m, nc) }).collect());
        if tracks.iter().any(|t| !t.is_empty()) {
            items.push((shapes::TRACKS_NAME, mat(tracks, 3)));
        }
        if traces.iter().any(|t| !t.is_empty()) {
            items.push((shapes::TRACE_NAME, mat(traces, 8)));
            items.push((shapes::TIME_NAME, W::real((0..n).map(|j| self.total_seconds(j)).collect())));
        }
        items.push((shapes::TCT_NAME, W::real(vec![self.tct()])));
        if let Some(p) = ui::quicklook_png(self, self.ql_member.load(std::sync::atomic::Ordering::Relaxed).min(n.saturating_sub(1))) {
            items.push(("quicklook_png", W::new(rwrite::V::Raw(p))));
        }
        if let Some(r) = self.string_result() {
            items.push((
                "StringTrans",
                W::named(vec![
                    ("x", W::real(r.s.clone())),
                    ("x0", W::real((0..r.e.len()).map(|j| j as f64 / (r.e.len().max(2) - 1) as f64).collect())),
                    ("GN", W::real(r.gperp.clone())),
                    ("GN_perp", W::real(r.gperp.clone())),
                    ("E", W::real(r.e.clone())),
                    ("E_Es", W::real(r.e_es.clone())),
                    ("E_unit", W::str1("aJ")),
                    ("C", W::real(r.c.clone())),
                    ("C0", W::real(r.c0.clone())),
                    ("PLength", W::real1(r.length)),
                    ("c0_mode", W::str1("arc")),
                    ("ortho_proj", W::lgl1(Some(string::string_perp()))),
                    ("iterations", W::real1(r.iterations as f64)),
                    ("climbing_image", W::real1(r.climb.map_or(rwrite::na_real(), |c| (c + 1) as f64))),
                    ("climbing_images", W::real(r.climbs.iter().map(|&c| (c + 1) as f64).collect())),
                    ("history_GN_perp_max", W::real(r.history.iter().map(|h| h[0]).collect())),
                    ("history_E_max", W::real(r.history.iter().map(|h| h[1]).collect())),
                    ("history_dE_max", W::real(r.history.iter().map(|h| h[2]).collect())),
                    ("history_dX_rel", W::real(r.history.iter().map(|h| h[3]).collect())),
                    ("history_G_climb", W::real(r.history.iter().map(|h| h[4]).collect())),
                    ("converged", W::lgl1(Some(r.converged))),
                    ("method", W::str1(STRING_METHOD)),
                ]),
            ));
        }
        if let Some(w) = self.langevin_w() {
            items.push(("Langevin", w));
        }
        let lch = self.lch_w();
        if !lch.is_empty() {
            items.push(("LCh", W::list(lch)));
        }
        Ok((W::named(items).class(&["MemChain"]), changed))
    }

    /// a new document with the main members of `other` appended after the last member (coefficients, C0, targets,
    /// recorded tracks and history); grid, parameters and reference stay those of this document. `tag` (e.g. the
    /// other file's name) is added to the names of saved files.
    pub fn append_from(&self, other: &Doc, tag: &str) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let o = other.set.as_ref().map_err(|e| format!("{}: {e}", other.name))?;
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err(format!("{}: joining needs a MemChain or MemRBC 0.7.0 object as the first file", self.name));
        }
        if (o.l, o.pointsym, o.k) != (s.l, s.pointsym, s.k) {
            return Err(format!("{}: L = {}{} does not match L = {}{} of {}", other.name, o.l, if o.pointsym { " (point-sym.)" } else { "" }, s.l, if s.pointsym { " (point-sym.)" } else { "" }, self.name));
        }
        if let Some(b) = self.chain_off.as_ref().and_then(|c| c.blocked.clone()) {
            return Err(format!("the chain cannot be written back with a new member: {b}"));
        }
        let mut d: Option<Doc> = None;
        for j in 0..o.n {
            let cur = d.as_ref().unwrap_or(self);
            let pos = cur.n_shapes();
            let mut nd = cur.with_member(pos, other.coef(j).ok_or("no coefficients")?, other.c0(j), o.targets[j].or(s.targets.first().copied().flatten()));
            if let Ok(ns) = nd.set.as_mut() {
                ns.tips_hist[pos] = o.tips_hist.get(j).cloned().unwrap_or_default();
                ns.min_hist[pos] = o.min_hist.get(j).cloned().unwrap_or_default();
                ns.min_time[pos] = Some(other.total_seconds(j));
            }
            d = Some(nd);
        }
        let mut d = d.ok_or_else(|| format!("{}: no members", other.name))?;
        if !tag.is_empty() {
            d.save_tag = Some(match &self.save_tag {
                Some(t) => format!("{t}-{tag}"),
                None => tag.to_string(),
            });
        }
        Ok(d)
    }

    /// a MemRBC 0.7.0 object read as a chain (saved as a new MemChain)
    pub fn is_converted(&self) -> bool {
        self.set.as_ref().map_or(false, |s| s.conv.is_some())
    }

    /// number of chain members inserted in the viewer (not in the file)
    pub fn n_inserted(&self) -> usize {
        self.main_src.iter().filter(|x| x.is_none()).count()
    }

    /// whether member j was inserted in the viewer
    pub fn is_inserted(&self, j: usize) -> bool {
        self.main_src.get(j).map_or(false, |x| x.is_none())
    }

    /// can a member be inserted after main shape j (MemChain, a following member, writable layout)
    pub fn can_insert_after(&self, j: usize) -> Result<(), String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err("inserting frames needs a MemChain object".into());
        }
        if j + 1 >= s.n {
            return Err(if j >= s.n { "select a chain member (not a $LA snapshot)".into() } else { "the last member has no following member: select one before it".into() });
        }
        if let Some(b) = self.chain_off.as_ref().and_then(|c| c.blocked.clone()) {
            return Err(format!("the chain cannot be written back with a new member: {b}"));
        }
        Ok(())
    }

    /// a new document with a member inserted between main shapes j and j + 1: C0 and coefficients are the means of
    /// the two (current, possibly minimised) neighbours; constraint targets the means of theirs. Cached results,
    /// edits and minimisation sessions of the other members are kept.
    pub fn insert_after(&self, j: usize) -> Result<Doc, String> {
        self.can_insert_after(j)?;
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let (a0, a1) = (self.coef(j).ok_or("no coefficients")?, self.coef(j + 1).ok_or("no coefficients")?);
        let mean: Vec<f64> = a0.iter().zip(&a1).map(|(x, y)| 0.5 * (x + y)).collect();
        let t = match (s.targets[j], s.targets[j + 1]) {
            (Some(p), Some(q)) => Some([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]),
            _ => None,
        };
        Ok(self.with_member(j + 1, mean, 0.5 * (self.c0(j) + self.c0(j + 1)), t))
    }

    /// a new document with a member added after the last one (`at_end`) or before the first one: C0 extrapolated
    /// linearly from the two boundary members (2 C0(last) - C0(last-1), or 2 C0(1) - C0(2)); coefficients and
    /// constraint targets taken over from the boundary member
    pub fn extend_chain(&self, at_end: bool) -> Result<Doc, String> {
        self.extend_chain_by(at_end, None)
    }

    /// as [Doc::extend_chain]; with `dc0` the new C0 is that of the boundary member plus `dc0` (after the last) or
    /// minus `dc0` (before the first) instead of the linear extrapolation (works for one member, too)
    pub fn extend_chain_by(&self, at_end: bool, dc0: Option<f64>) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err("adding frames needs a MemChain object".into());
        }
        if s.n < 2 && dc0.is_none() {
            return Err("C0 can only be extrapolated from at least 2 members".into());
        }
        if let Some(b) = self.chain_off.as_ref().and_then(|c| c.blocked.clone()) {
            return Err(format!("the chain cannot be written back with a new member: {b}"));
        }
        let n = s.n;
        let (b, pos) = if at_end { (n - 1, n) } else { (0, 0) };
        let c0 = match dc0 {
            Some(d) => self.c0(b) + if at_end { d } else { -d },
            None => 2.0 * self.c0(b) - self.c0(if at_end { n - 2 } else { 1 }),
        };
        let a = self.coef(b).ok_or("no coefficients")?;
        Ok(self.with_member(pos, a, c0, s.targets[b]))
    }

    /// a new document with a member (coefficients `a`, `c0`, targets) inserted at main position `pos`
    fn with_member(&self, pos: usize, a: Vec<f64>, c0: f64, t: Option<[f64; 2]>) -> Doc {
        let s = self.set.as_ref().unwrap();
        let mut ns = s.clone();
        let at = pos * 3 * s.k;
        ns.phi.splice(at..at, a.iter().copied());
        ns.c0.insert(pos, c0);
        ns.targets.insert(pos, t);
        ns.ctargets.insert(pos, None);
        ns.src_nodes.insert(pos, None);
        ns.tips_hist.insert(pos, Vec::new());
        ns.min_hist.insert(pos, Vec::new());
        ns.min_time.insert(pos, None);
        ns.n += 1;
        let mut entries: Vec<std::sync::RwLock<Arc<Entry>>> = self.entries.iter().map(|e| std::sync::RwLock::new(e.read().unwrap().clone())).collect();
        entries.insert(pos, std::sync::RwLock::new(Arc::new(Entry { coef: Some(Arc::new(a)), ..Default::default() })));
        let mut shape_off = self.shape_off.clone();
        shape_off.insert(pos, None);
        let mut main_src = self.main_src.clone();
        main_src.insert(pos, None);
        let sessions: std::collections::HashMap<usize, _> = self.sessions.lock().unwrap().iter().map(|(&k, v)| (if k >= pos { k + 1 } else { k }, v.clone())).collect();
        self.rebuilt(ns, entries, shape_off, main_src, sessions)
    }

    /// write main member j alone as a one-member chain (current coefficients, recorded spicule tracks and
    /// minimisation history; $LA and everything else as in the file) to `<file>[-<tag>]-member-<j+1>.<ext>` next to
    /// `base` (`-2`, `-3`, ... if the name exists). Returns the path written.
    pub fn save_member(&self, j: usize, base: &std::path::Path) -> Result<std::path::PathBuf, String> {
        if j >= self.n_shapes() {
            return Err("select a chain member (not a $LA snapshot)".into());
        }
        if !self.can_save_object() {
            return Err("this format (qdata) cannot be written back".into());
        }
        let d = self.keep(&[j], "member")?;
        let b = self.tagged_path(base);
        let stem = b.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
        let ext = self.object_ext();
        let mut out = b.with_file_name(format!("{stem}-member-{}.{ext}", j + 1));
        let mut k = 2;
        while out.exists() {
            out = b.with_file_name(format!("{stem}-member-{}-{k}.{ext}", j + 1));
            k += 1;
        }
        d.save_object(&out)?;
        Ok(out)
    }

    /// whether the members differ from the file's (inserted, removed or reordered)
    pub fn restructured(&self) -> bool {
        self.main_src.len() != self.n_file || self.main_src.iter().enumerate().any(|(i, x)| *x != Some(i))
    }

    /// number of chain members of the file not kept
    pub fn n_removed(&self) -> usize {
        self.n_file.saturating_sub(self.main_src.iter().filter(|x| x.is_some()).count())
    }

    /// a new document with only the main members `keep` (0-based, ascending); $LA snapshots stay. Edits, cached
    /// results and minimisation sessions of the kept members are carried over.
    pub fn keep(&self, keep: &[usize], tag: &str) -> Result<Doc, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let n = s.n;
        let mut keep: Vec<usize> = keep.iter().copied().filter(|&j| j < n).collect();
        keep.sort_unstable();
        keep.dedup();
        if keep.is_empty() {
            return Err("no member selected".into());
        }
        let all: Vec<usize> = keep.iter().copied().chain(n..n + s.n_la).collect();
        let mut ns = s.clone();
        let k3 = 3 * s.k;
        ns.phi = all.iter().flat_map(|&j| s.phi[j * k3..(j + 1) * k3].iter().copied()).collect();
        ns.c0 = all.iter().map(|&j| self.c0(j)).collect();
        ns.targets = all.iter().map(|&j| s.targets[j]).collect();
        ns.ctargets = all.iter().map(|&j| s.ctargets[j]).collect();
        ns.src_nodes = all.iter().map(|&j| s.src_nodes[j]).collect();
        ns.tips_hist = keep.iter().map(|&j| s.tips_hist.get(j).cloned().unwrap_or_default()).collect();
        ns.min_hist = keep.iter().map(|&j| s.min_hist.get(j).cloned().unwrap_or_default()).collect();
        ns.min_time = keep.iter().map(|&j| s.min_time.get(j).copied().flatten()).collect();
        ns.n = keep.len();
        let entries = all.iter().map(|&j| std::sync::RwLock::new(self.entries[j].read().unwrap().clone())).collect();
        let shape_off = all.iter().map(|&j| self.shape_off[j]).collect();
        let main_src = keep.iter().map(|&j| self.main_src[j]).collect();
        let sessions = self.sessions.lock().unwrap().iter().filter_map(|(&k, v)| all.iter().position(|&j| j == k).map(|p| (p, v.clone()))).collect();
        let mut d = self.rebuilt(ns, entries, shape_off, main_src, sessions);
        if !tag.is_empty() {
            d.save_tag = Some(match &self.save_tag {
                Some(t) => format!("{t}-{tag}"),
                None => tag.to_string(),
            });
        }
        Ok(d)
    }

    fn rebuilt(&self, ns: shapes::ShapeSet, entries: Vec<std::sync::RwLock<Arc<Entry>>>, shape_off: Vec<Option<(usize, usize)>>, main_src: Vec<Option<usize>>, sessions: std::collections::HashMap<usize, Arc<std::sync::Mutex<minimize::Session>>>) -> Doc {
        let invs_keep = if ns.n == self.n_shapes() { self.inversions.lock().unwrap().clone() } else { Default::default() };
        let min_model = std::sync::RwLock::new(self.min_model.read().unwrap().clone());
        let weights_new = std::sync::Mutex::new(self.weights_new.lock().unwrap().clone());
        let sp_disp_nb = OnceLock::new();
        if let Some(m) = self.sp_disp_nb.get() {
            let _ = sp_disp_nb.set(m.clone());
        }
        Doc {
            name: self.name.clone(),
            format: self.format.clone(),
            obj_name: self.obj_name.clone(),
            other_names: self.other_names.clone(),
            structure: self.structure.clone(),
            structures: self.structures.clone(),
            set: Ok(ns),
            model: self.model.clone(),
            disp: self.disp.clone(),
            entries,
            sp_model: self.sp_model.clone(),
            sp_disp_nb,
            sp_settings: self.sp_settings,
            min_model,
            weights_new,
            basis_span: self.basis_span.clone(),
            st_span: self.st_span.clone(),
            orient_note: self.orient_note.clone(),
            ref_new: self.ref_new,
            par_new: self.par_new,
            targets_new: self.targets_new,
            par_off: self.par_off.clone(),
            ref_view: OnceLock::new(),
            grid_alt: std::sync::atomic::AtomicBool::new(false),
            source: self.source.clone(),
            shape_off,
            chain_off: self.chain_off.clone(),
            inversions: std::sync::Mutex::new(invs_keep),
            tct_file: self.tct_file,
            tct_start: self.tct_start,
            ql_member: std::sync::atomic::AtomicUsize::new(self.ql_member.load(std::sync::atomic::Ordering::Relaxed)),
            main_src,
            n_file: self.n_file,
            save_tag: self.save_tag.clone(),
            c_constraint: self.c_constraint,
            string_run: std::sync::Mutex::new(None),
            replace_stringtrans: self.replace_stringtrans,
            langevin: std::sync::Mutex::new(None),
            lch_new: std::sync::Mutex::new(self.lch_new.lock().unwrap().clone()),
            top: self.top.clone(),
            sessions: std::sync::Mutex::new(sessions),
        }
    }

    /// `p` with the selection tag added to the file stem (for the names of saved files)
    pub fn tagged_path(&self, p: &std::path::Path) -> std::path::PathBuf {
        match &self.save_tag {
            Some(t) => {
                let stem = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
                let ext = p.extension().map(|x| format!(".{}", x.to_string_lossy())).unwrap_or_default();
                p.with_file_name(format!("{stem}-{t}{ext}"))
            }
            None => p.to_path_buf(),
        }
    }

    /// write the main members of a chain with inserted / removed members into the payload: $phi gets N columns, $C0 and
    /// $target (if present) N entries / columns; the vectors grow in place in the serialization stream, all other
    /// data stay as in the file. Returns the number of members with coefficients other than in the file.
    fn write_chain(&self, payload: &mut Vec<u8>, s: &shapes::ShapeSet, xdr: bool, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<usize, String> {
        let co = self.chain_off.as_ref().ok_or("the chain layout of this file is unknown")?;
        if let Some(b) = &co.blocked {
            return Err(format!("the chain cannot be written back with a new member: {b}"));
        }
        let rd_i = |p: &[u8], off: usize| -> Result<i32, String> {
            let b: [u8; 4] = p.get(off..off + 4).ok_or("offset outside the file data")?.try_into().unwrap();
            Ok(if xdr { i32::from_be_bytes(b) } else { i32::from_le_bytes(b) })
        };
        let rd_f = |p: &[u8], off: usize| -> Result<f64, String> {
            let b: [u8; 8] = p.get(off..off + 8).ok_or("offset outside the file data")?.try_into().unwrap();
            Ok(if xdr { f64::from_be_bytes(b) } else { f64::from_le_bytes(b) })
        };
        let wi = |v: i32| if xdr { v.to_be_bytes() } else { v.to_le_bytes() };
        let wf = |v: f64| if xdr { v.to_be_bytes() } else { v.to_le_bytes() };
        let (n, nf, k) = (s.n, co.n_file, s.k);
        if s.l0 || s.k_orig != k {
            return Err("unexpected coefficient layout".into());
        }
        let vec_bytes = |p: &[u8], len_check: usize, off: usize, vals: &[f64]| -> Result<(usize, usize, Vec<u8>), String> {
            let old = rd_i(p, off - 4)?;
            if old != len_check as i32 {
                return Err(format!("unexpected vector length {old} in the file (expected {len_check})"));
            }
            let mut b = Vec::with_capacity(4 + 8 * vals.len());
            b.extend_from_slice(&wi(vals.len() as i32));
            for &v in vals {
                b.extend_from_slice(&wf(v));
            }
            Ok((off - 4, off + 8 * len_check, b))
        };
        // $phi [3K, N]
        let mut phi = Vec::with_capacity(3 * k * n);
        let mut changed = 0;
        for j in 0..n {
            phi.extend(self.coef(j).ok_or("no coefficients")?);
            if self.is_edited(j) {
                changed += 1;
            }
        }
        splices.push(vec_bytes(payload, 3 * k * nf, co.phi, &phi)?);
        let set_dim = |p: &mut Vec<u8>, off: usize, d0: usize, d1_old: usize| -> Result<(), String> {
            if rd_i(p, off - 4)? != 2 || rd_i(p, off)? != d0 as i32 || rd_i(p, off + 4)? != d1_old as i32 {
                return Err("unexpected dim attribute in the file".into());
            }
            p[off + 4..off + 8].copy_from_slice(&wi(n as i32));
            Ok(())
        };
        // $C0 (a scalar or another length is left alone)
        if let Some(off) = co.c0 {
            if rd_i(payload, off - 4)? == nf as i32 {
                let c0s: Vec<f64> = (0..n).map(|j| self.c0(j)).collect();
                splices.push(vec_bytes(payload, nf, off, &c0s)?);
            }
        }
        // $target [rows, N]: inserted members get the means stored in targets (Area, Volume), other rows from the
        // previous member that is in the file
        if let (Some(off), Some(doff)) = (co.target, co.target_dim) {
            let (rows, ia, iv) = co.target_rows;
            let mut old = Vec::with_capacity(rows * nf);
            for i in 0..rows * nf {
                old.push(rd_f(payload, off + 8 * i)?);
            }
            let mut t = Vec::with_capacity(rows * n);
            let mut prev = 0usize;
            for j in 0..n {
                match self.main_src[j] {
                    Some(c) => {
                        prev = c;
                        let mut col = old[c * rows..(c + 1) * rows].to_vec();
                        // targets edited in the viewer (Alt+E, Alt+PageUp / PageDown)
                        if self.targets_new {
                            if let Some(tv) = s.targets[j] {
                                col[ia] = tv[0];
                                col[iv] = tv[1];
                            }
                            if let (Some(ic), Some(c)) = (co.target_curv, s.ctargets[j]) {
                                col[ic] = c;
                            }
                        }
                        t.extend(col);
                    }
                    None => {
                        let mut col = old[prev * rows..(prev + 1) * rows].to_vec();
                        if let Some(tv) = s.targets[j] {
                            col[ia] = tv[0];
                            col[iv] = tv[1];
                        }
                        if let (Some(ic), Some(c)) = (co.target_curv, s.ctargets[j]) {
                            col[ic] = c;
                        }
                        t.extend(col);
                    }
                }
            }
            set_dim(payload, doff, rows, nf)?;
            splices.push(vec_bytes(payload, rows * nf, off, &t)?);
        }
        if let Some(doff) = co.phi_dim {
            set_dim(payload, doff, 3 * k, nf)?;
        }
        Ok(changed)
    }

    /// file extension that [Doc::save_object] writes: "qs2", or "RData" for save() files
    pub fn object_ext(&self) -> &'static str {
        if self.set.as_ref().map_or(false, |s| s.conv.is_some()) {
            return "qs2";
        }
        match self.source.as_ref().map(|s| &s.container) {
            Some(rser::Container::RData(_)) => "RData",
            _ => "qs2",
        }
    }

    pub fn can_save_object(&self) -> bool {
        self.source.is_some() || self.set.as_ref().map_or(false, |s| s.conv.is_some())
    }

    /// minimisation model: stored grid, weights, SEN reference and Sobolev weights of the object when present
    /// (as MemRBC.CUDA uses them), else the standard GLS grid
    pub fn min_model(&self) -> Option<Arc<minimize::MinModel>> {
        if let Some(m) = self.min_model.read().unwrap().as_ref() {
            return m.clone();
        }
        let mut w = self.min_model.write().unwrap();
        w.get_or_insert_with(|| self.set.as_ref().ok().and_then(minimize::MinModel::from_set).map(|mut mm| {
            // the spicule model on the same stored grid: share its basis tables (~6 x 8 bytes x coefficients x points,
            // 0.8 GB at L = 28 on 19182 points) instead of building a second copy
            if let Some((sm, _)) = &self.sp_model {
                mm.model.share_tables(sm);
            }
            Arc::new(mm)
        })).clone()
    }

    /// members for the Sobolev weights: (coefficients, C0, Area target or area) of the main members
    fn weight_members(&self) -> Vec<(Vec<f64>, f64, f64)> {
        let Ok(s) = &self.set else { return Vec::new() };
        (0..s.n)
            .filter_map(|j| {
                let a = self.coef(j)?;
                let area = s.targets.get(j).copied().flatten().map(|t| t[0]).or_else(|| self.cached_view(j).map(|v| v.energy.area)).or_else(|| self.min_model().map(|mm| mm.energy_only(&a, self.c0(j)).area))?;
                Some((a.to_vec(), self.c0(j), area))
            })
            .collect()
    }

    /// recompute the Sobolev weights de novo (power p, physical, or from the Hessian diagonal at the current
    /// members and C0); the minimisation model, the gradient norms and the steps' BB / trust-region state follow
    /// them. Returns a short report.
    pub fn recompute_weights(&self, kind: &minimize::Weights, progress: &dyn Fn(&str), stop: &dyn Fn() -> bool) -> Result<String, String> {
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let members = self.weight_members();
        if members.is_empty() {
            return Err("no members".into());
        }
        let wf = mm.compute_weights(kind, &members, progress, stop)?;
        if wf.len() != mm.ai || wf.iter().any(|x| !(x.is_finite() && *x > 0.0)) {
            return Err("the weights are not positive".into());
        }
        let mut kind = kind.clone();
        if let minimize::Weights::Hessian { c0, .. } = &mut kind {
            *c0 = members.iter().map(|m| m.1).collect();
        }
        let desc = kind.describe();
        let nm = Arc::new(mm.with_weights(wf.clone(), &desc));
        *self.min_model.write().unwrap() = Some(Some(nm));
        *self.weights_new.lock().unwrap() = Some(kind.clone());
        // gradient norms depend on the metric; minimisation sessions restart their step-length history
        for e in &self.entries {
            let mut g = e.write().unwrap();
            let o = g.clone();
            *g = Arc::new(Entry { coef: o.coef.clone(), view: o.view.clone(), grad: OnceLock::new(), spic: o.spic.clone(), reg: o.reg.clone(), reg_tips: o.reg_tips.clone(), c0: o.c0 });
        }
        for ses in self.sessions.lock().unwrap().values() {
            ses.lock().unwrap().reset_metric();
        }
        let (lo, hi) = wf.iter().fold((f64::INFINITY, 0.0f64), |(a, b), &x| (a.min(x), b.max(x)));
        Ok(format!("Sobolev weights: {desc} from {} member(s), wf {:.3e} .. {:.3e}", members.len(), lo, hi))
    }

    /// whether recomputed Sobolev weights are written on saving (MemChain $basis, or a converted 0.7.0 object)
    pub fn weights_saveable(&self) -> bool {
        self.basis_span.is_some() || self.set.as_ref().map_or(false, |s| s.conv.is_some())
    }

    /// gradient spectrum of shape j per degree l (Ctrl+D), on the minimisation model in use: (Sobolev projected,
    /// unweighted projected, |Gp|), index = l
    pub fn gradient_spectrum(&self, j: usize) -> Option<(Vec<f64>, Vec<f64>, f64)> {
        let mm = self.min_model()?;
        let a = self.coef(j)?;
        Some(mm.gradient_spectrum(&a, self.c0(j)))
    }

    /// coefficients of shape j re-parametrised by the rotation R of the parameter sphere: X'(p) = X(R p), by exact
    /// projection onto the (orthonormal) spherical harmonics (Gauss-Legendre in cos u, uniform in v: exact for the
    /// band-limited integrand of degree 2L). The surface and A, V, C, Wb are unchanged; Ws changes (the reference
    /// sits at fixed parameter points)
    pub fn reparametrised(&self, j: usize, r: &[[f64; 3]; 3]) -> Option<Vec<f64>> {
        let s = self.set.as_ref().ok()?;
        let m = self.model.as_ref()?;
        let a = self.coef(j)?;
        let ai = m.basis.ai;
        let mut w = m.basis.work();
        let nx = s.l + 4;
        let nv = 2 * s.l + 4;
        let (xs, wx) = geom::gauss_legendre(nx, -1.0, 1.0);
        let mut out = vec![0.0; 3 * ai];
        let mut yp = vec![0.0; ai];
        for (ix, &x) in xs.iter().enumerate() {
            let u = x.clamp(-1.0, 1.0).acos();
            for iv in 0..nv {
                let v = 2.0 * std::f64::consts::PI * iv as f64 / nv as f64;
                let p = [u.sin() * v.cos(), u.sin() * v.sin(), u.cos()];
                let q = [0, 1, 2].map(|i| r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2]);
                let (uq, vq) = (q[2].clamp(-1.0, 1.0).acos(), q[1].atan2(q[0]));
                m.basis.eval(u, v, 0, &mut w);
                yp.copy_from_slice(&w.y[..ai]);
                m.basis.eval(uq, vq, 0, &mut w);
                let wt = wx[ix] * 2.0 * std::f64::consts::PI / nv as f64;
                for c in 0..3 {
                    let xq: f64 = (0..ai).map(|k| a[c * ai + k] * w.y[k]).sum();
                    for k in 0..ai {
                        out[c * ai + k] += wt * xq * yp[k];
                    }
                }
            }
        }
        Some(out)
    }

    /// Alt+Up / Alt+Down: new C0 for main member j. In a chain whose C0 are monotonic (non-decreasing or
    /// non-increasing) a value that would break this is refused. Cached results are recomputed; a minimisation
    /// session of the member continues with the new C0 (marked "C0" in its trace), a running string uses it too.
    /// Saving writes $C0. Returns a note (warning if the chain was not monotonic before).
    pub fn set_c0(&self, j: usize, c0: f64) -> Result<String, String> {
        self.set_c0_ex(j, c0, true)
    }

    /// as [Doc::set_c0]; `check`: refuse a C0 that makes a monotonic chain non-monotonic
    pub fn set_c0_ex(&self, j: usize, c0: f64, check: bool) -> Result<String, String> {
        let n = self.n_shapes();
        if j >= n {
            return Err("select a chain member (not a $LA snapshot)".into());
        }
        if !c0.is_finite() {
            return Err("C0 must be a number".into());
        }
        let old: Vec<f64> = (0..n).map(|k| self.c0(k)).collect();
        let mut new = old.clone();
        new[j] = c0;
        let eps = 1e-12;
        let mono = |v: &[f64]| v.windows(2).all(|w| w[1] >= w[0] - eps) || v.windows(2).all(|w| w[1] <= w[0] + eps);
        let mut note = String::new();
        if check && mono(&old) && !mono(&new) {
            let lo = if j > 0 { format!("member {}: {}", j, rser::fmt_g(old[j - 1])) } else { "-".into() };
            let hi = if j + 1 < n { format!("member {}: {}", j + 2, rser::fmt_g(old[j + 1])) } else { "-".into() };
            return Err(format!("C0 = {} would make the chain non-monotonic (neighbours {lo}, {hi})", rser::fmt_g(c0)));
        }
        if !mono(&old) {
            note = " (note: the C0 of this chain were not monotonic before)".into();
        }
        if let Some(e) = self.entries.get(j) {
            let o = e.read().unwrap().clone();
            *e.write().unwrap() = Arc::new(Entry { coef: o.coef.clone(), c0: Some(c0), ..Default::default() });
        }
        if let (Some(sess), Some(mm)) = (self.sessions.lock().unwrap().get(&j).cloned(), self.min_model()) {
            let mut g = sess.lock().unwrap();
            g.c0 = c0;
            g.reset_metric();
            g.mark(&mm, "C0", format!("C0 {} -> {}", rser::fmt_g(old[j]), rser::fmt_g(c0)));
        }
        if let Some(r) = self.string_run.lock().unwrap().as_mut() {
            if let Some(x) = r.c0.get_mut(j) {
                *x = c0;
            }
        }
        Ok(note)
    }

    /// Ctrl+U mode: re-parametrise the shapes `which` by the rotation R of the parameter sphere (X'(p) = X(R p)); the
    /// SEN reference stays at its parameter points, so Ws changes while the surface (A, V, C, Wb) does not.
    /// Minimisation sessions (undo cleared) and a running string follow; the shapes count as edited.
    pub fn rotate_param(&self, which: &[usize], r: &[[f64; 3]; 3], label: &str) {
        // every rotated member gets a session, so that the rotation is marked in its trace ("Reorient" row: dashed
        // line in the |Gp| plot, saved in $min_trace)
        for &j in which {
            if j < self.n_shapes() {
                let _ = self.session(j);
            }
        }
        let mm = self.min_model();
        let ses = self.sessions.lock().unwrap();
        let mut run = self.string_run.lock().unwrap();
        for &j in which {
            let Some(b) = self.reparametrised(j, r) else { continue };
            self.set_coef(j, Some(b.clone()));
            if let Some(sess) = ses.get(&j) {
                let mut g = sess.lock().unwrap();
                g.a = b.clone();
                g.undo.clear();
                g.reset_metric();
                if let Some(mm) = mm.as_deref() {
                    g.mark(mm, "Reorient", label.to_string());
                }
            }
            if let Some(rr) = run.as_mut() {
                if let Some(im) = rr.images.get_mut(j) {
                    *im = b;
                }
            }
        }
    }

    /// points of member j on a Gauss-Legendre (u) x uniform (v) grid fine enough to project shapes that are not
    /// band-limited (2L + 8 by 4L + 8): (parameter points, quadrature weights for dOmega, X, unit normal Xu x Xv)
    fn param_samples(&self, a: &[f64]) -> Option<(Vec<(f64, f64)>, Vec<f64>, Vec<[f64; 3]>, Vec<[f64; 3]>)> {
        self.param_samples_da(a).map(|(uv, wt, x, nr, _)| (uv, wt, x, nr))
    }

    /// as param_samples, also the area element per sample (|Xu x Xv| du dv)
    fn param_samples_da(&self, a: &[f64]) -> Option<(Vec<(f64, f64)>, Vec<f64>, Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<f64>)> {
        let m = self.model.as_ref()?;
        let ai = m.basis.ai;
        let l = m.basis.l_max;
        let (nx, nv) = (2 * l + 8, 4 * l + 8);
        let (xs, wx) = geom::gauss_legendre(nx, -1.0, 1.0);
        let mut w = m.basis.work();
        let (mut uv, mut wt, mut x, mut nr, mut da) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (ix, &t) in xs.iter().enumerate() {
            let u = t.clamp(-1.0, 1.0).acos();
            for iv in 0..nv {
                let v = 2.0 * std::f64::consts::PI * iv as f64 / nv as f64;
                m.basis.eval(u, v, 1, &mut w);
                let mut d = [[0.0f64; 3]; 3];
                for (q, dq) in d.iter_mut().enumerate() {
                    for c in 0..3 {
                        dq[c] = (0..ai).map(|k| a[c * ai + k] * w.y[q * ai + k]).sum();
                    }
                }
                let n = [d[1][1] * d[2][2] - d[1][2] * d[2][1], d[1][2] * d[2][0] - d[1][0] * d[2][2], d[1][0] * d[2][1] - d[1][1] * d[2][0]];
                let ln = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1e-300);
                uv.push((u, v));
                wt.push(wx[ix] * 2.0 * std::f64::consts::PI / nv as f64);
                x.push(d[0]);
                nr.push([n[0] / ln, n[1] / ln, n[2] / ln]);
                da.push(wx[ix] * 2.0 * std::f64::consts::PI / nv as f64 / u.sin().max(1e-12) * ln);
            }
        }
        Some((uv, wt, x, nr, da))
    }

    /// centre and radius of the largest ball inside member j (shrinking-ball estimate of the medial axis on the
    /// sample points): the default centre of the inversion, deep inside the cell body
    pub fn inscribed_ball(&self, j: usize) -> Option<([f64; 3], f64)> {
        self.inversion_centre(j, false)
    }

    /// centre for the inversion of member j: `balanced` = false: centre of the largest inscribed ball; true: of the
    /// inscribed balls (medial points) with radius >= 1/4 of the largest, the centre c that minimises the
    /// area-weighted variance of log |X - c| over the membrane (the inversion rescales lengths by r^2 / |X - c|^2,
    /// so this keeps the image least distorted). Returns (centre, radius of its inscribed ball).
    pub fn inversion_centre(&self, j: usize, balanced: bool) -> Option<([f64; 3], f64)> {
        let a = self.coef(j)?;
        let (_, _, x, nr, da) = self.param_samples_da(&a)?;
        // outward normals: Xu x Xv points outward when the signed volume is positive
        let vol: f64 = x.iter().zip(&nr).map(|(p, n)| p[0] * n[0] + p[1] * n[1] + p[2] * n[2]).sum();
        let sg = if vol >= 0.0 { 1.0 } else { -1.0 };
        let ball = |i: usize| {
            let n = nr[i].map(|c| sg * c);
            let mut r = f64::INFINITY;
            for (k, q) in x.iter().enumerate() {
                if k == i {
                    continue;
                }
                let d = [x[i][0] - q[0], x[i][1] - q[1], x[i][2] - q[2]];
                let dn = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
                if dn > 1e-12 {
                    r = r.min((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / (2.0 * dn));
                }
            }
            r
        };
        let best: Vec<f64> = geom::par_chunks(x.len(), |lo, hi| (lo..hi).map(ball).collect::<Vec<f64>>()).concat();
        let (i, r) = best.iter().enumerate().filter(|(_, r)| r.is_finite()).fold((usize::MAX, 0.0), |acc, (i, &r)| if r > acc.1 { (i, r) } else { acc });
        if i == usize::MAX {
            return None;
        }
        let centre = |i: usize| {
            let n = nr[i].map(|c| sg * c);
            [x[i][0] - best[i] * n[0], x[i][1] - best[i] * n[1], x[i][2] - best[i] * n[2]]
        };
        if !balanced {
            return Some((centre(i), r));
        }
        // candidates: medial points with a ball of at least r_max / 4 (every 4th sample is enough)
        let cand: Vec<usize> = (0..x.len()).filter(|&k| k % 4 == 0 && best[k].is_finite() && best[k] >= 0.25 * r).collect();
        let atot: f64 = da.iter().sum();
        let spread = |c: [f64; 3]| {
            let (mut m1, mut m2) = (0.0, 0.0);
            for (p, &w) in x.iter().zip(&da) {
                let l = 0.5 * ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).max(1e-300).ln();
                m1 += w * l;
                m2 += w * l * l;
            }
            m2 / atot - (m1 / atot).powi(2)
        };
        let sc: Vec<(f64, usize)> = geom::par_chunks(cand.len(), |lo, hi| cand[lo..hi].iter().map(|&k| (spread(centre(k)), k)).collect::<Vec<_>>()).concat();
        let (_, k) = sc.into_iter().filter(|(v, _)| v.is_finite()).fold((f64::INFINITY, i), |acc, (v, k)| if v < acc.0 { (v, k) } else { acc });
        Some((centre(k), best[k]))
    }

    /// Alt+I / --invert: member j inverted in a sphere about `centre` (default: [Doc::inversion_centre], balanced), X' = c + r^2 M (X - c) / |X - c|^2 at the same parameter points (M: mirror x -> -x when needed to keep
    /// the outward orientation; the inversion itself reverses it). The former outside becomes the inside: inward
    /// fingers become outward spikes. Umbilic points stay umbilic, k1 - k2 is scaled by |X - c|^2 / r^2, the
    /// Willmore energy is unchanged. The image is projected onto the spherical harmonics (l >= 1: translation
    /// dropped), scaled to the original area, and C0 -> -C0. A session of the member gets an "Invert" row (Ctrl+Z
    /// restores the shape; C0 is set back with Alt+E). Returns (centre, radius, A, V before, reduced volume after).
    pub fn invert_member(&self, j: usize, centre: Option<[f64; 3]>) -> Result<InvertInfo, String> {
        self.invert_member_ex(j, centre, true)
    }

    /// as [Doc::invert_member]; without a centre: `balanced` (default) or the largest inscribed ball
    pub fn invert_member_ex(&self, j: usize, centre: Option<[f64; 3]>, balanced: bool) -> Result<InvertInfo, String> {
        if j >= self.n_shapes() {
            return Err("select a chain member (not a snapshot)".into());
        }
        let m = self.model.as_ref().ok_or("no model")?;
        let mm = self.min_model().ok_or("no minimisation model")?;
        let a = self.coef(j).ok_or("no coefficients")?;
        let c0 = self.c0(j);
        let e0 = mm.energy_only(&a, c0);
        let ai = m.basis.ai;
        let mut w = m.basis.work();
        let dir = |u: f64, v: f64| [u.sin() * v.cos(), u.sin() * v.sin(), u.cos()];
        let inv = |c: [f64; 3], r: f64, p: [f64; 3]| {
            let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            let q = r * r / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            [c[0] + q * d[0], c[1] + q * d[1], c[2] + q * d[2]]
        };
        // an inverted member: the exact inverse map of its recorded inversion (the second inversion is the
        // identity, up to the projection onto degree L)
        let rec = self.inversions.lock().unwrap().get(&j).cloned();
        if let (Some(rec), None) = (rec, centre) {
            let r = InvRec::from_vec(&rec).ok_or("bad inversion record")?;
            // unchanged since the inversion: the coefficients before it (exactly the identity)
            let fp = coef_fingerprint(&a);
            if r.a0.len() == a.len() && fp == r.fp {
                let b = r.a0.clone();
                let e2 = mm.energy_only(&b, -c0);
                self.set_c0_ex(j, -c0, false)?;
                self.apply_inverted(j, &mm, b, "inverted back (unchanged since the inversion: the coefficients before it)".into());
                self.inversions.lock().unwrap().remove(&j);
                return Ok(InvertInfo { centre: r.c, r: r.r, before: [e0.area, e0.volume], targets: r.av0, v_red: e2.v_red, volume: e2.volume, back: true });
            }
            let (uv, wt, _, _) = self.param_samples(&a).ok_or("no model")?;
            let mut b = vec![0.0; 3 * ai];
            let mut yp = vec![0.0; ai];
            for (&(u, v), &wk) in uv.iter().zip(&wt) {
                // material point p carried the image at q = T(p)
                let q = lorentz_apply(&r.l, dir(u, v));
                let (uq, vq) = (q[2].clamp(-1.0, 1.0).acos(), q[1].atan2(q[0]));
                m.basis.eval(u, v, 0, &mut w);
                yp.copy_from_slice(&w.y[..ai]);
                m.basis.eval(uq, vq, 0, &mut w);
                let y: [f64; 3] = [0, 1, 2].map(|cc| (0..ai).map(|k| a[cc * ai + k] * w.y[k]).sum::<f64>());
                // F^-1(y) = I(M y / s + t)
                let z = [r.mirror * y[0] / r.s + r.t[0], y[1] / r.s + r.t[1], y[2] / r.s + r.t[2]];
                let x = inv(r.c, r.r, z);
                for cc in 0..3 {
                    for k in 0..ai {
                        b[cc * ai + k] += wk * x[cc] * yp[k];
                    }
                }
            }
            let e2 = mm.energy_only(&b, -c0);
            if !(e2.area > 0.0 && e2.volume > 0.0) {
                return Err("the inverted-back shape is not a valid surface".into());
            }
            self.set_c0_ex(j, -c0, false)?;
            self.apply_inverted(j, &mm, b, format!("inverted back about ({}, {}, {}), r {}", rser::fmt_g(r.c[0]), rser::fmt_g(r.c[1]), rser::fmt_g(r.c[2]), rser::fmt_g(r.r)));
            self.inversions.lock().unwrap().remove(&j);
            return Ok(InvertInfo { centre: r.c, r: r.r, before: [e0.area, e0.volume], targets: r.av0, v_red: e2.v_red, volume: e2.volume, back: true });
        }
        let (c, r) = match centre {
            Some(c) => {
                let (_, _, x, _) = self.param_samples(&a).ok_or("no model")?;
                let r = x.iter().map(|p| ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt()).fold(f64::INFINITY, f64::min);
                (c, r)
            }
            None => self.inversion_centre(j, balanced).ok_or("no inscribed ball found")?,
        };
        if !(r > 1e-9) {
            return Err("the centre lies on the surface".into());
        }
        let (uv, wt, x, _) = self.param_samples(&a).ok_or("no model")?;
        let ys: Vec<[f64; 3]> = x.iter().map(|&p| inv(c, r, p)).collect();
        // the l = 0 part (a translation) is not in the basis: t, the mean over the parameter sphere
        let wsum: f64 = wt.iter().sum();
        let t: [f64; 3] = [0, 1, 2].map(|cc| ys.iter().zip(&wt).map(|(y, &wk)| wk * y[cc]).sum::<f64>() / wsum);
        let mut b = vec![0.0; 3 * ai];
        for ((&(u, v), &wk), y) in uv.iter().zip(&wt).zip(&ys) {
            m.basis.eval(u, v, 0, &mut w);
            for cc in 0..3 {
                for k in 0..ai {
                    b[cc * ai + k] += wk * y[cc] * w.y[k];
                }
            }
        }
        let mut mirror = 1.0;
        let mut e1 = mm.energy_only(&b, -c0);
        if e1.volume < 0.0 {
            for k in 0..ai {
                b[k] = -b[k];
            }
            mirror = -1.0;
            e1 = mm.energy_only(&b, -c0);
        }
        if !(e1.area > 0.0 && e1.volume > 0.0) {
            return Err("the inverted shape is not a valid surface (centre too close to the membrane?)".into());
        }
        // Moebius re-centring of the parameter sphere (keeps a conformal parametrisation conformal): the material
        // points are spread evenly again after the inversion piled the area onto few of them
        let mut l = LORENTZ_ID;
        if let Some((bb, ll)) = self.moebius_balanced_l(&b).filter(|_| std::env::var("MEMRBCV_NO_MOEBIUS").is_err()) {
            b = bb;
            l = ll;
        }
        let area0 = self.target(j).map_or(e0.area, |t| t[0]);
        let sc = (area0 / mm.energy_only(&b, -c0).area).sqrt();
        b.iter_mut().for_each(|x| *x *= sc);
        let e2 = mm.energy_only(&b, -c0);
        let av0 = self.target(j).unwrap_or([e0.area, e0.volume]);
        self.set_c0_ex(j, -c0, false)?;
        self.apply_inverted(j, &mm, b, format!("inverted about ({}, {}, {}), r {}", rser::fmt_g(c[0]), rser::fmt_g(c[1]), rser::fmt_g(c[2]), rser::fmt_g(r)));
        let rec = InvRec { c, r, s: sc, t, mirror, l, av0, fp: coef_fingerprint(&self.coef(j).map(|x| x.to_vec()).unwrap_or_default()), a0: a.to_vec() };
        self.inversions.lock().unwrap().insert(j, rec.to_vec());
        Ok(InvertInfo { centre: c, r, before: [e0.area, e0.volume], targets: [area0, av0[1]], v_red: e2.v_red, volume: e2.volume, back: false })
    }

    /// the coefficients of an inversion into member j, its session (undo, a trace row) and a running string
    fn apply_inverted(&self, j: usize, mm: &minimize::MinModel, b: Vec<f64>, info: String) {
        let _ = self.session(j);
        if let Some(sess) = self.sessions.lock().unwrap().get(&j).cloned() {
            let mut g = sess.lock().unwrap();
            g.push_undo();
            g.a = b.clone();
            g.reset_metric();
            g.mark(mm, "Invert", info);
        }
        self.set_coef(j, Some(b.clone()));
        if let Some(rr) = self.string_run.lock().unwrap().as_mut() {
            if let Some(im) = rr.images.get_mut(j) {
                *im = b;
            }
        }
    }

    /// Alt+Shift+N / --mode-string: from member j (a minimum) along the mode `v` (number `mode_no`, 1-based) in both
    /// directions up to the saddles and down into the next minima (string::mode_search, the two directions in
    /// parallel), then a new string document min- .. saddle- .. member j .. saddle+ .. min+ with `n_images` images
    /// besides member j, distributed over the two sides (and within each side over climb and descent) in proportion
    /// to their W arc length (at least 4 per part); a side without a saddle ends where the search stopped, one
    /// without a new minimum at its saddle. The string is then relaxed with `iters` iterations, every interior
    /// energy maximum climbing (multi-climbing: both saddles exact). Returns the document and a report.
    /// `obs(side, point)`: the points of the two searches as they run (side -1 / +1, see [string::SearchObs]);
    /// `obs_string`: the string after each iteration
    #[allow(clippy::too_many_arguments)]
    pub fn mode_string(&self, j: usize, v: &[f64], mode_no: usize, n_images: usize, iters: usize, opts: &string::SearchOpts, progress: &(dyn Fn(&str) + Sync), stop: &(dyn Fn() -> bool + Sync), obs: &(dyn Fn(i32, [f64; 4]) + Sync), obs_string: &(dyn Fn(&string::StringResult) + Sync)) -> Result<(Doc, String), String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if j >= s.n {
            return Err("select a chain member".into());
        }
        if s.chain_nodes.is_none() && s.conv.is_none() {
            return Err("a string needs a MemChain or MemRBC 0.7.0 object".into());
        }
        let mm_arc = self.min_model().ok_or("no minimisation model")?;
        let mm = &*mm_arc;
        let a0 = self.coef(j).ok_or("no coefficients")?.to_vec();
        let c0 = self.c0(j);
        let e0 = mm.energy_only(&a0, c0);
        let t = self.target(j).unwrap_or([e0.area, e0.volume]);
        let side_text = std::sync::Mutex::new(["".to_string(), "".to_string()]);
        let show = |k: usize, m: &str| {
            let mut g = side_text.lock().unwrap();
            g[k] = m.to_string();
            progress(&format!("mode {mode_no}: {}   |   {}", g[0], g[1]));
        };
        let (rp, rm) = std::thread::scope(|sc| {
            let hp = sc.spawn(|| geom::with_threads((geom::nthreads() / 2).max(1), || string::mode_search(mm, &a0, c0, t, v, 1.0, opts, &|m| show(0, m), stop, &|p| obs(1, p))));
            let rm = geom::with_threads((geom::nthreads() / 2).max(1), || string::mode_search(mm, &a0, c0, t, v, -1.0, opts, &|m| show(1, m), stop, &|p| obs(-1, p)));
            (hp.join().unwrap(), rm)
        });
        if stop() {
            return Err("stopped".into());
        }
        let es = mm.model.par.es;
        let mut rep = format!("{}: mode {mode_no} string (C0 {}, E/Es {:.8})", self.shape_label(j), rser::fmt_g(c0), e0.e / es);
        let mut parts: Vec<(Vec<Vec<f64>>, Vec<Vec<f64>>)> = Vec::new();
        for r in [&rm, &rp] {
            let dir = if r.sign > 0.0 { "+" } else { "-" };
            let mut climb = r.climb.clone();
            let mut descent: Vec<Vec<f64>> = Vec::new();
            if r.saddle_found {
                rep += &format!("\n  {dir}: saddle E/Es {:.8} (barrier {:.6} aJ = {:.2} kT), mu {:.3e}, |Gp| {:.1e}, {} iterations", r.e[1] / es, r.e[1] - e0.e, (r.e[1] - e0.e) / string::kt_aj(), r.mu, r.g_saddle, r.iterations);
                if r.min_found && !r.fell_back {
                    descent = r.descent.clone();
                    rep += &format!("; minimum E/Es {:.8} (dE {:+.6} aJ), |Gp| {:.1e}", r.e[2] / es, r.e[2] - e0.e, r.g_min);
                } else if r.fell_back {
                    rep += "; the descent fell back into the start minimum (side ends at the saddle)";
                } else {
                    rep += &format!("; no minimum reached (|Gp| {:.1e}; side ends at the saddle)", r.g_min);
                }
            } else {
                rep += &format!("\n  {dir}: no saddle within {} iterations (E/Es {:.8}, mu {:.3e}); side ends there", r.iterations, r.e[1] / es, r.mu);
                climb.push(r.saddle.clone());
            }
            if climb.len() < 2 {
                climb.push(r.saddle.clone());
            }
            parts.push((climb, descent));
        }
        // images per part in proportion to the arc lengths
        let lens: Vec<[f64; 2]> = parts.iter().map(|(c, d)| [string::path_length(mm, c), if d.len() > 1 { string::path_length(mm, d) } else { 0.0 }]).collect();
        let total: f64 = lens.iter().map(|l| l[0] + l[1]).sum::<f64>().max(1e-300);
        let nparts = lens.iter().map(|l| (l[0] > 0.0) as usize + (l[1] > 0.0) as usize).sum::<usize>().max(1);
        let free = n_images.saturating_sub(4 * nparts);
        let mut counts: Vec<[usize; 2]> = lens.iter().map(|l| [if l[0] > 0.0 { 4 + (free as f64 * l[0] / total).round() as usize } else { 0 }, if l[1] > 0.0 { 4 + (free as f64 * l[1] / total).round() as usize } else { 0 }]).collect();
        // exact total
        let mut sum: isize = counts.iter().map(|c| (c[0] + c[1]) as isize).sum();
        while sum != n_images as isize {
            let (k, i) = (0..2).flat_map(|k| (0..2).map(move |i| (k, i))).filter(|&(k, i)| counts[k][i] > 0).max_by(|a, b| lens[a.0][a.1].partial_cmp(&lens[b.0][b.1]).unwrap()).unwrap();
            if sum < n_images as isize {
                counts[k][i] += 1;
                sum += 1;
            } else if counts[k][i] > 2 {
                counts[k][i] -= 1;
                sum -= 1;
            } else {
                break;
            }
        }
        // side point lists from the start member outwards (start excluded)
        let side = |k: usize| -> Vec<Vec<f64>> {
            let (c, d) = &parts[k];
            let mut out: Vec<Vec<f64>> = Vec::new();
            if counts[k][0] > 0 {
                out.extend(string::resample_path(mm, c, counts[k][0] + 1).into_iter().skip(1));
            }
            if counts[k][1] > 0 && d.len() > 1 {
                out.extend(string::resample_path(mm, d, counts[k][1] + 1).into_iter().skip(1));
            }
            out
        };
        let (minus, plus) = (side(0), side(1));
        let mut images: Vec<Vec<f64>> = minus.into_iter().rev().collect();
        let centre = images.len();
        images.push(a0.clone());
        images.extend(plus);
        for im in images.iter_mut() {
            *im = mm.consiter(im.clone(), c0, &t, 3, 1e-10);
        }
        rep += &format!("\n  {} images: {} on the - side, the start member at {}, {} on the + side", images.len(), centre, centre + 1, images.len() - centre - 1);
        // the new document: the start member, the others inserted around it
        let mut d = self.keep(&[j], &format!("mode-{mode_no}-string"))?;
        d.set_coef(0, Some(images[0].clone()));
        for (k, im) in images.iter().enumerate().skip(1) {
            d = d.with_member(k, im.clone(), c0, Some(t));
        }
        d.c_constraint = false;
        d.replace_stringtrans = true;
        let n = images.len();
        let mut run = string::StringRun::new(images, vec![c0; n], vec![t; n]);
        run.multi_climb = true;
        run.update_result(mm, vec![0.0; n]);
        run.result.iterations = 0;
        run.result.history.clear();
        *d.string_run.lock().unwrap() = Some(run);
        if iters > 0 {
            let tol = string::StringTol::default();
            if let Some(run) = d.string_run.lock().unwrap().as_ref() {
                obs_string(&run.result);
            }
            let r = d.run_string(iters, Some(true), &tol, &|m| progress(&format!("mode {mode_no} string: {m}")), &|r| obs_string(r), stop)?;
            let maxima: Vec<String> = r.climbs.iter().map(|&c| format!("image {} E/Es {:.8}", c + 1, r.e_es[c])).collect();
            rep += &format!("\n  string: {} iterations (multi-climbing), climbing images: {}, |Gp| of the climbing images {:.1e}{}", r.iterations, maxima.join(", "), r.g_climb, if r.converged { ", converged" } else { "" });
        }
        Ok((d, rep))
    }

    /// Alt+F / --fit-params: the parameters that make member j (its present shape) closest to an equilibrium. At a
    /// fixed shape the energy gradient is linear in x = (K_b C0, K_ADE, Ka, mu) with K_b fixed (the energy scale):
    /// grad E = K_b g_bend + x0 g_C0 + x1 g_ADE + x2 g_stretch + x3 g_shear (each g from an evaluation with only
    /// that modulus set; the C0^2 term is a multiple of grad A and falls into its multiplier). Projected onto the
    /// tangent space of Area and Volume in the Sobolev metric, the squared W norm is minimised (linear least
    /// squares) over every subset of the four (the others at their present values). Rows with negative moduli are
    /// marked infeasible; the best feasible row has the smallest |Gp|. Correlations of the four from their Gram
    /// matrix (|corr| near 1: hardly separable). C0 and K_ADE are never free together: at a fixed shape their
    /// projected gradients are both along grad C (W_ADE = K_ADE C^2 / A), so only the effective spontaneous
    /// curvature C0_eff = C0 - 2 (K_ADE / K_b) C / A is determined; it is reported with every row.
    pub fn fit_parameters(&self, j: usize) -> Result<ParamFit, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        if j >= s.n {
            return Err("select a chain member".into());
        }
        let mm = self.min_model().ok_or("no minimisation model")?;
        let a = self.coef(j).ok_or("no coefficients")?.to_vec();
        let par = mm.model.par.clone();
        let c0 = self.c0(j);
        let grad = |f: &dyn Fn(&mut geom::Params), c: f64| -> Vec<f64> {
            let mut m2 = mm.model.clone();
            let mut p = par.clone();
            p.k_b = 0.0;
            p.k_ade = 0.0;
            p.ka = 0.0;
            p.mu = 0.0;
            f(&mut p);
            m2.par = p;
            m2.evaluate(&a, c, true).grad_e
        };
        let g_b = grad(&|p| p.k_b = 1.0, 0.0);
        let g_bc: Vec<f64> = grad(&|p| p.k_b = 1.0, 1.0);
        let g_c0: Vec<f64> = g_bc.iter().zip(&g_b).map(|(x, y)| x - y).collect();
        let g_ade = grad(&|p| p.k_ade = 1.0, 0.0);
        let g_ka = grad(&|p| p.ka = 1.0, 0.0);
        let g_mu = grad(&|p| p.mu = 1.0, 0.0);
        let (ga, gv) = mm.constraint_gradients(&a, c0);
        let proj = |g: &[f64]| mm.project(g, &[&ga, &gv]).0;
        let pb: Vec<f64> = proj(&g_b).iter().map(|x| par.k_b * x).collect();
        let pg: Vec<Vec<f64>> = [&g_c0, &g_ade, &g_ka, &g_mu].iter().map(|g| proj(g)).collect();
        let x_now = [par.k_b * c0, par.k_ade, par.ka, par.mu];
        let gram: Vec<Vec<f64>> = (0..4).map(|p| (0..4).map(|q| mm.wdot(&pg[p], &pg[q])).collect()).collect();
        let names = ["C0", "K_ADE", "Ka", "mu"];
        let mut rows = Vec::new();
        let en = mm.energy_only(&a, c0);
        let ca = en.curv / en.area;
        for mask in 0u32..16 {
            // C0 and K_ADE are not separable (see above)
            if mask & 3 == 3 {
                continue;
            }
            let free: Vec<usize> = (0..4).filter(|&i| mask & (1 << i) != 0).collect();
            // r = P(K_b g_b + sum over the fixed x_i g_i)
            let mut r = pb.clone();
            for i in (0..4).filter(|i| !free.contains(i)) {
                r.iter_mut().zip(&pg[i]).for_each(|(a, b)| *a += x_now[i] * b);
            }
            let mut x = x_now;
            if !free.is_empty() {
                let gm: Vec<Vec<f64>> = free.iter().map(|&p| free.iter().map(|&q| gram[p][q]).collect()).collect();
                let rhs: Vec<f64> = free.iter().map(|&p| -mm.wdot(&pg[p], &r)).collect();
                let gi = geom::pinv_sym(&gm);
                for (k, &p) in free.iter().enumerate() {
                    x[p] = (0..free.len()).map(|l| gi[k][l] * rhs[l]).sum();
                }
            }
            let mut res = pb.clone();
            for i in 0..4 {
                res.iter_mut().zip(&pg[i]).for_each(|(a, b)| *a += x[i] * b);
            }
            let gp = res.iter().map(|v| v * v).sum::<f64>().sqrt();
            let feasible = x[1] >= 0.0 && x[2] >= 0.0 && x[3] >= 0.0 && x.iter().all(|v| v.is_finite());
            rows.push(FitRow { free: free.iter().map(|&i| names[i]).collect(), c0: x[0] / par.k_b, c0_eff: x[0] / par.k_b - 2.0 * x[1] / par.k_b * ca, moduli: [par.k_b, x[1], x[2], x[3]], gp, feasible });
        }
        let gp_now = rows[0].gp;
        // smallest |Gp| among the feasible rows; of equally good ones (C0 or K_ADE free: the same C0_eff) the one
        // that fits C0 at the present K_ADE, then the one with fewer free parameters
        let gmin = rows.iter().filter(|r| r.feasible).map(|r| r.gp).fold(f64::INFINITY, f64::min);
        // ties: equal within 1e-9 of the scale of the bending gradient (round-off at an exact equilibrium)
        let scale = pb.iter().map(|v| v * v).sum::<f64>().sqrt();
        let tie = |r: &FitRow| r.feasible && r.gp <= gmin * (1.0 + 1e-6) + 1e-9 * scale;
        let key = |r: &FitRow| (!r.free.contains(&"C0") as usize, r.free.len());
        let best = (0..rows.len()).filter(|&i| tie(&rows[i])).min_by_key(|&i| key(&rows[i])).unwrap_or(0);
        let mut corr = Vec::new();
        for p in 0..4 {
            for q in p + 1..4 {
                let c = gram[p][q] / (gram[p][p] * gram[q][q]).sqrt().max(1e-300);
                corr.push((names[p], names[q], c));
            }
        }
        Ok(ParamFit { member: j, rows, best, gp_now, corr })
    }

    /// the recorded inversion of member j (Alt+I inverts it back), if any
    pub fn inversion_of(&self, j: usize) -> Option<InvRec> {
        self.inversions.lock().unwrap().get(&j).and_then(|v| InvRec::from_vec(v))
    }

    /// coefficients of the same surface re-parametrised by a Moebius transformation T of the parameter sphere (a
    /// composition of hyperbolic translations, kept as one 4 x 4 Lorentz matrix L acting on (1, p)) such that the
    /// area-weighted centroid of the parameter points is 0: X'(q) = X(T^-1(q)). Conformal maps stay conformal; the
    /// area is spread more evenly over the parameter sphere. None: no model or already balanced.
    pub fn moebius_balanced_l(&self, a: &[f64]) -> Option<(Vec<f64>, [[f64; 4]; 4])> {
        let m = self.model.as_ref()?;
        let (uv, wt, _, _, da) = self.param_samples_da(a)?;
        let dir = |u: f64, v: f64| [u.sin() * v.cos(), u.sin() * v.sin(), u.cos()];
        let mut p: Vec<[f64; 3]> = uv.iter().map(|&(u, v)| dir(u, v)).collect();
        let atot: f64 = da.iter().sum();
        let mut l = LORENTZ_ID;
        let mut moved = false;
        for _ in 0..200 {
            let mut c = [0.0; 3];
            for (q, &w) in p.iter().zip(&da) {
                for k in 0..3 {
                    c[k] += w * q[k] / atot;
                }
            }
            let nc = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
            if nc < 1e-7 {
                break;
            }
            // damped step (the centroid moves less than c under T_c)
            let bst = boost_of_ball_point(c.map(|t| t * 0.9));
            for q in p.iter_mut() {
                *q = lorentz_apply(&bst, *q);
            }
            l = mat4_mul(&bst, &l);
            moved = true;
        }
        if !moved {
            return None;
        }
        let linv = lorentz_inverse(&l);
        let ai = m.basis.ai;
        let mut w = m.basis.work();
        let mut out = vec![0.0; 3 * ai];
        let mut yq = vec![0.0; ai];
        for (&(u, v), &wk) in uv.iter().zip(&wt) {
            let x = lorentz_apply(&linv, dir(u, v));
            let (up, vp) = (x[2].clamp(-1.0, 1.0).acos(), x[1].atan2(x[0]));
            m.basis.eval(u, v, 0, &mut w);
            yq.copy_from_slice(&w.y[..ai]);
            m.basis.eval(up, vp, 0, &mut w);
            for cc in 0..3 {
                let xp: f64 = (0..ai).map(|k| a[cc * ai + k] * w.y[k]).sum();
                for k in 0..ai {
                    out[cc * ai + k] += wk * xp * yq[k];
                }
            }
        }
        Some((out, l))
    }

    /// as [Doc::moebius_balanced_l], the coefficients only
    pub fn moebius_balanced(&self, a: &[f64]) -> Option<Vec<f64>> {
        self.moebius_balanced_l(a).map(|x| x.0)
    }

    /// whether Ctrl+G switched to the other grid
    pub fn grid_alt(&self) -> bool {
        self.grid_alt.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Ctrl+G: energies, gradients and all minimisation steps on the other kind of grid: a stored Fibonacci grid
    /// (WGrid) <-> the Gauss-Legendre grid of MemRBC.CUDA Grid_for_L(L, "RGrid"); a stored or default Gauss-Legendre
    /// grid <-> the Fibonacci grid Grid_for_L(L, "WGrid") (same size rule, Grid_size(L)). Parameters, reference
    /// and Sobolev weights stay; cached energies and gradient norms are recomputed, BB / trust-region state reset.
    /// The file keeps its grid. Returns a description.
    pub fn toggle_grid(&self) -> Result<String, String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let cur = self.min_model().ok_or("no minimisation model")?;
        let base = minimize::MinModel::from_set(s).ok_or("no minimisation model")?;
        let alt = !self.grid_alt();
        let n = geom::grid_n(s.l);
        let stored_fib = s.min_data.as_ref().map_or(false, |d| d.kind == "WGrid");
        let wdesc = self.weights_info();
        let mut mm = if alt {
            let nd = n * (n + 1);
            if stored_fib {
                base.with_grid(Grid::gls(n), format!("Gauss-Legendre grid n = {n} ({nd} points, as Grid_for_L(L, \"RGrid\"); Ctrl+G back to the stored Fibonacci grid), ARef (l = 1) SEN reference, x"))
            } else {
                base.with_grid(Grid::fibonacci(nd), format!("Fibonacci grid ({nd} points, as Grid_for_L(L, \"WGrid\"); Ctrl+G back), ARef (l = 1) SEN reference, x"))
            }
        } else {
            base
        };
        // keep the Sobolev weights in use (also recomputed ones)
        mm = mm.with_weights(cur.wf.clone(), wdesc.trim_end_matches(" Sobolev weights"));
        let info = mm.info.clone();
        *self.min_model.write().unwrap() = Some(Some(Arc::new(mm)));
        self.grid_alt.store(alt, std::sync::atomic::Ordering::Relaxed);
        for e in &self.entries {
            let mut g = e.write().unwrap();
            let o = g.clone();
            *g = Arc::new(Entry { coef: o.coef.clone(), view: OnceLock::new(), grad: OnceLock::new(), spic: o.spic.clone(), reg: o.reg.clone(), reg_tips: o.reg_tips.clone(), c0: o.c0 });
        }
        for ses in self.sessions.lock().unwrap().values() {
            ses.lock().unwrap().reset_metric();
        }
        Ok(info)
    }

    /// the surface of shape j as a Wavefront .obj mesh on a Fibonacci grid (`fib`, as Grid_for_L(L, "WGrid"),
    /// triangulated as the spherical Delaunay triangulation of the grid points) or on the Gauss-Legendre grid
    /// (Grid_for_L(L, "RGrid"), with its own triangulation). A stored grid of that kind is used as it is; otherwise
    /// the standard size n = 5 (L + 1) + 2 (n (n + 1) points). Vertices in the units of the coefficients, normals per
    /// vertex, faces counter-clockwise seen from outside. Returns the text and a short description.
    pub fn obj_mesh(&self, j: usize, fib: bool) -> Result<(String, String), String> {
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let a = self.coef(j).ok_or("no coefficients for this shape")?;
        let mm = self.min_model().ok_or("no shape model")?;
        let n = geom::grid_n(s.l);
        let stored = s.min_data.as_ref().filter(|d| (d.kind == "WGrid") == fib && d.u.len() >= 4);
        let (grid, gdesc) = match stored {
            Some(d) => (Grid { n: 0, nu: 0, nv: 0, u: d.u.clone(), v: d.v.clone(), w: d.w.clone(), faces: Vec::new() }, format!("stored {} grid", d.kind)),
            None if fib => (Grid::fibonacci(n * (n + 1)), "Fibonacci grid (as Grid_for_L(L, \"WGrid\"))".to_string()),
            None => (Grid::gls(n), format!("Gauss-Legendre grid n = {n} (as Grid_for_L(L, \"RGrid\"))")),
        };
        let faces = if fib || grid.faces.is_empty() { geom::sphere_triangulation(&grid.u, &grid.v)? } else { grid.faces.clone() };
        let model = geom::Model::new(mm.model.basis.clone(), grid, mm.model.par.clone(), mm.model.aref);
        let ev = model.evaluate(&a, self.c0(j), false);
        // only the vertices the faces use (the Gauss-Legendre grid repeats its seam column), renumbered from 1
        let mut idx = vec![0u32; ev.x.len()];
        let mut verts = Vec::new();
        for f in &faces {
            for &k in f {
                if idx[k as usize] == 0 {
                    verts.push(k as usize);
                    idx[k as usize] = verts.len() as u32;
                }
            }
        }
        let x: Vec<[f32; 3]> = verts.iter().map(|&k| ev.x[k]).collect();
        let mut tri: Vec<[u32; 3]> = faces.iter().map(|f| f.map(|k| idx[k as usize] - 1)).collect();
        // outward: positive enclosed volume
        let vol: f64 = tri.iter().map(|t| {
            let (p, q, r) = (x[t[0] as usize].map(f64::from), x[t[1] as usize].map(f64::from), x[t[2] as usize].map(f64::from));
            geom::dot(p, geom::cross(q, r)) / 6.0
        }).sum();
        if vol < 0.0 {
            for t in tri.iter_mut() {
                t.swap(1, 2);
            }
        }
        let nrm = geom::vertex_normals(&x, &tri);
        let desc = format!("{}, {} vertices, {} triangles, {gdesc}", self.shape_label(j), x.len(), tri.len());
        let mut o = String::with_capacity(64 * x.len() + 32 * tri.len());
        use std::fmt::Write;
        let _ = writeln!(o, "# MemRBCV viewer: {} of {}", self.shape_label(j), self.name);
        let _ = writeln!(o, "# L = {}, C0 = {}, {gdesc}", s.l, rser::fmt_g(self.c0(j)));
        let _ = writeln!(o, "# {} vertices, {} triangles; enclosed volume of the mesh {:.6} (shape: {:.6})", x.len(), tri.len(), vol.abs(), ev.energy.volume);
        let _ = writeln!(o, "o shape_{}", j + 1);
        for p in &x {
            let _ = writeln!(o, "v {} {} {}", p[0], p[1], p[2]);
        }
        for q in &nrm {
            let _ = writeln!(o, "vn {} {} {}", q[0], q[1], q[2]);
        }
        for t in &tri {
            let (a1, b1, c1) = (t[0] + 1, t[1] + 1, t[2] + 1);
            let _ = writeln!(o, "f {a1}//{a1} {b1}//{b1} {c1}//{c1}");
        }
        Ok((o, desc))
    }

    /// description of the Sobolev weights in use
    pub fn weights_info(&self) -> String {
        self.min_model().map(|mm| mm.info.rsplit_once(", ").map_or(String::new(), |x| x.1.to_string())).unwrap_or_default()
    }

    /// minimisation session of shape j (created on first use)
    pub fn session(&self, j: usize) -> Option<Arc<std::sync::Mutex<minimize::Session>>> {
        let mm_arc = self.min_model()?;
        let mm = &*mm_arc;
        let a = self.coef(j)?;
        let mut ss = self.sessions.lock().unwrap();
        if let Some(s) = ss.get(&j) {
            return Some(s.clone());
        }
        let target = self.set.as_ref().ok().and_then(|s| s.targets.get(j).copied().flatten());
        let mut ses = minimize::Session::new(mm, a, self.c0(j), target, self.fix_c(j));
        if let (Some(c), true) = (self.c_target(j), ses.target_c.is_some()) {
            ses.target_c = Some(c);
        }
        let s = Arc::new(std::sync::Mutex::new(ses));
        ss.insert(j, s.clone());
        Some(s)
    }

    /// third constraint on the integrated curvature C, fixed at its current value. Automatic (default, [CMode::Auto]):
    /// for the inner frames 2 .. N-1 of a chain whose members all have the same C0 (a path between two shapes at
    /// fixed C0), not for strings; [CMode::On]: for every member being minimised; [CMode::Off]: never (Alt+C,
    /// `--fix-c`)
    pub fn fix_c(&self, j: usize) -> bool {
        match c_mode() {
            CMode::On => return self.coef(j).is_some(),
            CMode::Off => return false,
            CMode::Auto => {}
        }
        // a C target set in the viewer switches the constraint on for this member
        if self.c_target(j).is_some() {
            return true;
        }
        if !self.c_constraint {
            return false;
        }
        let Ok(s) = &self.set else { return false };
        let n = s.n;
        if n < 3 || j == 0 || j >= n - 1 {
            return false;
        }
        let c: Vec<f64> = (0..n).map(|k| self.c0(k)).collect();
        c.iter().all(|&x| (x - c[0]).abs() <= 1e-12 * c[0].abs().max(1.0))
    }

    /// after a change of [c_mode]: the existing minimisation sessions take or drop the C constraint (C fixed at
    /// the member's present value; "Constraint" row in the trace). Returns the members that changed.
    pub fn apply_c_mode(&self) -> Vec<usize> {
        let Some(mm) = self.min_model() else { return Vec::new() };
        let ss: Vec<(usize, Arc<std::sync::Mutex<minimize::Session>>)> = self.sessions.lock().unwrap().iter().map(|(&k, v)| (k, v.clone())).collect();
        let mut changed = Vec::new();
        for (j, s) in ss {
            let want = self.fix_c(j);
            let mut g = s.lock().unwrap();
            if g.set_fix_c(&mm, want) {
                changed.push(j);
                // switched on: at the member's C target, if one is set
                if let (true, Some(c)) = (want, self.c_target(j)) {
                    g.target_c = Some(c);
                }
            }
        }
        changed.sort_unstable();
        changed
    }

    /// |Gp| of the last row of member j's minimisation session (None: no session or it is busy)
    pub fn session_gpn(&self, j: usize) -> Option<f64> {
        let ses = self.sessions.lock().unwrap().get(&j).cloned()?;
        let g = ses.try_lock().ok()?;
        g.trace.last().map(|r| r.gpn).filter(|x| x.is_finite())
    }

    pub fn has_session(&self, j: usize) -> bool {
        self.sessions.lock().unwrap().contains_key(&j)
    }

    /// number of shapes whose geometry / energy is computed
    pub fn n_computed(&self) -> usize {
        self.entries.iter().filter(|e| e.read().unwrap().view.get().is_some()).count()
    }

    /// largest radius over all shapes (consistent zoom while stepping through a chain); evaluates all shapes
    pub fn max_radius(&self) -> f32 {
        (0..self.n_shapes()).filter_map(|j| self.view(j)).map(|v| v.radius).fold(0.0, f32::max)
    }

    /// object information (without the per-shape table)
    pub fn info_text(&self) -> String {
        let mut o = String::new();
        let mut line = |k: &str, v: String| o.push_str(&format!("{k:<12}: {v}\n"));
        line("File", self.name.clone());
        line("Format", self.format.clone());
        if let Some(n) = &self.obj_name {
            let others = if self.other_names.is_empty() { String::new() } else { format!(" (also in file: {})", self.other_names.join(", ")) };
            line("Object name", format!("{n}{others}"));
        }
        match &self.set {
            Err(e) => {
                line("Shapes", format!("none -- {e}"));
            }
            Ok(s) => {
                line("Class", s.info.class.clone());
                line("Shapes", format!("N = {}, L = {}{}, {} coefficient rows per coordinate", s.n, s.l, if s.pointsym { " (point-symmetric, odd l only)" } else { "" }, s.k));
                let (cmin, cmax) = s.c0.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
                line("C0", if cmin == cmax { rser::fmt_g(cmin) } else { format!("{} .. {} (per shape)", rser::fmt_g(cmin), rser::fmt_g(cmax)) });
                let pv = s.par.values();
                line("Parameters", geom::Params::NAMES.iter().zip(pv.iter()).map(|(n, v)| format!("{n}={}", rser::fmt_g(*v))).collect::<Vec<_>>().join(" "));
                line("SEN ref l=1", s.aref.iter().map(|r| format!("[{}]", r.iter().map(|x| rser::fmt_g(*x)).collect::<Vec<_>>().join(" "))).collect::<Vec<_>>().join(" "));
                if !s.assumed.is_empty() {
                    line("Assumed", s.assumed.join("; "));
                }
                if let Some(g) = &s.info.grid_stored {
                    line("Stored grid", g.clone());
                }
                match self.min_model().filter(|mm| mm.is_stored()) {
                    Some(mm) => line("Energy grid", format!("{} (as in R); display mesh GLS", mm.info)),
                    None => {
                        if let Some((n, nd)) = self.energy_grid() {
                            line("Energy grid", format!("GLS (RGrid) n = {n}, {nd} points{}", if n < DISPLAY_MIN_N { format!("; display mesh n = {DISPLAY_MIN_N}") } else { String::new() }));
                        }
                    }
                }
                if !s.info.results.is_empty() {
                    line("Results", s.info.results.join(", "));
                }
                for n in &s.info.notes {
                    line("Note", n.clone());
                }
                if let Some(n) = &self.orient_note {
                    line("Orientation", n.clone());
                }
                for h in &s.info.history {
                    line("History", h.clone());
                }
                line("TCT", format!("{} (total computation time recorded in the file{})", crate::ui::fmt_hms(self.tct_file), if s.tct.is_none() { ", from the minimisation times" } else { "" }));
            }
        }
        o
    }

    /// the C0 terms of the Helfrich energy K_b/2 (∫(2H)² dA − 2 C0 C + C0² A): −K_b C0 C + 1/2 K_b C0² A (aJ),
    /// for member j with area `area` and C = ∫2H dA `curv`
    pub fn c0_terms(&self, j: usize, area: f64, curv: f64) -> f64 {
        let kb = self.set.as_ref().map(|s| s.par.k_b).unwrap_or(0.0);
        let c0 = self.c0(j);
        0.5 * kb * c0 * c0 * area - kb * c0 * curv
    }

    /// energy without the C0 terms of the Helfrich energy: E + K_b C0 C − 1/2 K_b C0² A (aJ)
    pub fn e_wo_c0(&self, j: usize, e: f64, area: f64, curv: f64) -> f64 {
        e - self.c0_terms(j, area, curv)
    }

    pub fn table_header() -> String {
        format!(
            "{:>6} {:>8} {:>10} {:>10} {:>7} {:>10} {:>10} {:>10} {:>8} {:>9} {:>9} {:>9} {:>9} {:>10} {:>10} {:>10} {:>5} {:>8} {:>8} {:>8} {:>6} {}",
            "member", "C0", "Area", "Volume", "v", "C", "E_aJ", "E_wo_C0", "E/Es", "Wb", "W_H", "W_ADE", "Ws", "|G|", "|Gp|", "|Gp|eucl", "Nsp", "H_tipmin", "H_tipmax", "H_next", "P", Self::REGION_HEAD
        )
    }

    /// names of the area columns: spiculated / transition / non-spiculated area in % of the shape's area, by the
    /// (H, alpha, beta) mixture (Ctrl+S, suffix S) and by the linked spicule tips (Ctrl+R, suffix R)
    pub const REGION_COLS: [&'static str; 6] = ["spic_S_pct", "trans_S_pct", "nonsp_S_pct", "spic_R_pct", "trans_R_pct", "nonsp_R_pct"];
    pub const REGION_HEAD: &'static str = " spic_S_pct trans_S_pct nonsp_S_pct  spic_R_pct trans_R_pct nonsp_R_pct";

    /// area fractions of shape j in %: [spiculated, transition, non-spiculated] by Ctrl+S, then by Ctrl+R
    pub fn region_pcts(&self, j: usize) -> [f64; 6] {
        let f = |r: Option<Arc<regions::Regions>>| r.map_or([f64::NAN; 3], |r| [100.0 * r.frac[2], 100.0 * r.frac[1], 100.0 * r.frac[0]]);
        let (a, b) = (f(self.regions(j)), f(self.regions_tips(j)));
        [a[0], a[1], a[2], b[0], b[1], b[2]]
    }

    /// the area columns of shape j for the terminal tables (aligned with [Doc::REGION_HEAD])
    pub fn region_cells(&self, j: usize) -> String {
        self.region_pcts(j).iter().enumerate().map(|(k, x)| format!("{}{:>11}", if k == 3 { "  " } else { " " }, if x.is_finite() { format!("{x:.2}") } else { "NA".into() })).collect()
    }

    /// the area columns of shape j for CSV files (leading comma)
    pub fn region_csv(&self, j: usize) -> String {
        self.region_pcts(j).iter().map(|x| if x.is_finite() { format!(",{x:.4}") } else { ",NA".into() }).collect()
    }

    pub fn table_row(&self, j: usize, with_grad: bool) -> Option<String> {
        let v = self.view(j)?;
        let e = &v.energy;
        let c0 = self.c0(j);
        let g = if with_grad { self.grad(j) } else { self.cached_grad(j) };
        let gs = |x: Option<f64>| x.map(|x| format!("{:>10.4e}", x)).unwrap_or_else(|| format!("{:>10}", "-"));
        let sp = self.spicules(j);
        let f8 = |x: f64| if x.is_finite() { format!("{:>8.3}", x) } else { format!("{:>8}", "NA") };
        let spc = match &sp {
            Some(s) => format!("{:>5} {} {} {} {}", s.n, f8(s.h_tip_min), f8(s.h_tip_max), f8(s.h_next), if s.polarity.is_finite() { format!("{:>6.3}", s.polarity) } else { format!("{:>6}", "NA") }),
            None => format!("{:>5} {:>8} {:>8} {:>8} {:>6}", "NA", "NA", "NA", "NA", "NA"),
        };
        let spc = format!("{spc}{}", self.region_cells(j));
        Some(format!(
            "{:>6} {:>8.4} {:>10.4} {:>10.4} {:>7.4} {:>10.4} {:>10.5} {:>10.5} {:>8.5} {:>9.4} {:>9.4} {:>9.4} {:>9.4} {} {} {} {}",
            j + 1,
            c0,
            e.area,
            e.volume,
            e.v_red,
            e.curv,
            e.e,
            self.e_wo_c0(j, e.e, e.area, e.curv),
            e.e_es,
            e.wb,
            e.w_h,
            e.w_ade,
            e.ws,
            gs(g.as_ref().map(|g| g.gn)),
            gs(g.as_ref().map(|g| g.gp)),
            gs(g.as_ref().map(|g| g.gp_euclid)),
            spc
        ))
    }

    /// short per-shape lines for an overlay
    pub fn shape_lines(&self, j: usize) -> Vec<String> {
        let mut out = Vec::new();
        if let Some(v) = self.view(j) {
            let e = &v.energy;
            let c0 = self.c0(j);
            out.push(format!("{}   C0 = {}", self.shape_label(j), rser::fmt_g(c0)));
            out.push(format!("E = {} aJ", rser::fmt_sig(e.e, 15)));
            out.push(format!("Wb = {}  (W_H {}, W_ADE {})   Ws = {}", rser::fmt_g(e.wb), rser::fmt_g(e.w_h), rser::fmt_g(e.w_ade), rser::fmt_g(e.ws)));
            out.push(format!("A = {}   V = {}   v = {}   C = {}", rser::fmt_g(e.area), rser::fmt_g(e.volume), rser::fmt_g(e.v_red), rser::fmt_g(e.curv)));
            match self.cached_grad(j) {
                Some(g) => out.push(format!("|G| = {}   |Gp| = {}   |Gp|eucl = {}", rser::fmt_g(g.gn), rser::fmt_g(g.gp), rser::fmt_g(g.gp_euclid))),
                None => out.push("|Gp| ...".into()),
            }
            if let Some(sp) = self.cached_spicules(j) {
                out.push(spicule_line(&sp));
            }
        }
        out
    }

    /// render shape j into an image (with a colour bar when a field is shown); returns the image and the zlim
    pub fn render(&self, j: usize, field: Field, w: usize, h: usize, theta: f64, phi: f64, zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>) -> Option<(Image, Option<(f32, f32)>)> {
        self.render_ex(j, field, w, h, render::view_matrix(theta, phi), zoom, pan, bg, radius, true, None, &[])
    }

    /// as [Doc::render], optionally without the colour bar (thumbnails)
    pub fn render_ex(&self, j: usize, field: Field, w: usize, h: usize, rot: [[f64; 3]; 3], zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>, with_bar: bool, clip: Option<f64>, marks: &[[f32; 3]]) -> Option<(Image, Option<(f32, f32)>)> {
        self.render_lines(j, field, w, h, rot, zoom, pan, bg, radius, with_bar, clip, marks, &[], &[], None, None, None)
    }

    /// surface points of shape j at the parameter points of each track (great-circle segments subdivided, so the
    /// lines follow the surface)
    pub fn track_points(&self, j: usize, tracks: &[Vec<[f64; 2]>]) -> Vec<Vec<[f32; 3]>> {
        let (Some(m), Some(a)) = (self.model.as_ref(), self.coef(j)) else { return Vec::new() };
        let ai = m.basis.ai;
        let mut w = m.basis.work();
        tracks
            .iter()
            .map(|t| {
                spicules::densify(t, 0.01)
                    .into_iter()
                    .map(|p| {
                        m.basis.eval(p[0], p[1], 0, &mut w);
                        let y = &w.y[..ai];
                        let mut x = [0.0f32; 3];
                        for c in 0..3 {
                            x[c] = a[c * ai..(c + 1) * ai].iter().zip(y).map(|(p, q)| p * q).sum::<f64>() as f32;
                        }
                        x
                    })
                    .collect()
            })
            .collect()
    }

    /// the poles X(u = 0) and X(u = pi) of the parametrisation of shape j
    pub fn poles(&self, j: usize) -> Option<([f64; 3], [f64; 3])> {
        let (m, a) = (self.model.as_ref()?, self.coef(j)?);
        let ai = m.basis.ai;
        let mut w = m.basis.work();
        let mut at = |u: f64| {
            m.basis.eval(u, 0.0, 0, &mut w);
            let mut x = [0.0f64; 3];
            for c in 0..3 {
                x[c] = a[c * ai..(c + 1) * ai].iter().zip(&w.y[..ai]).map(|(p, q)| p * q).sum();
            }
            x
        };
        Some((at(0.0), at(std::f64::consts::PI)))
    }

    /// the pole-to-pole axis of shape j: along the direction from X(u = 0) to X(u = pi), centred at the middle of the
    /// two poles, with the length `frac` times the z-range of the displayed shape
    pub fn pole_axis(&self, j: usize, frac: f64) -> Option<[[f32; 3]; 2]> {
        let (p, q) = self.poles(j)?;
        let v = self.view(j)?;
        let (zlo, zhi) = v.x.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), x| (a.min(x[2]), b.max(x[2])));
        let len = frac * (zhi - zlo) as f64;
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let dl = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-300);
        let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])];
        let h = 0.5 * len / dl;
        Some([[0, 1, 2].map(|k| (m[k] - h * d[k]) as f32), [0, 1, 2].map(|k| (m[k] + h * d[k]) as f32)])
    }

    /// direction (unit) of the rotational symmetry axis of the SEN reference ellipsoid in space: the semi-axis of
    /// the l = 1 rows of ARef whose length differs most from the other two (z for ARef_standard())
    pub fn ref_axis_dir(&self) -> Option<[f64; 3]> {
        let s = self.set.as_ref().ok()?;
        let m = self.model.as_ref()?;
        if m.basis.ai < 3 || m.basis.l.iter().take(3).any(|&l| l != 1) {
            return None;
        }
        // X_ref(p) = G p with G = ARef^T T, T[col][i] = Y_col(e_i) (no assumption on the m ordering)
        let mut w = m.basis.work();
        let mut tm = [[0.0f64; 3]; 3];
        for (i, (u, v)) in [(std::f64::consts::FRAC_PI_2, 0.0), (std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2), (0.0, 0.0)].iter().enumerate() {
            m.basis.eval(*u, *v, 0, &mut w);
            for col in 0..3 {
                tm[col][i] = w.y[col];
            }
        }
        let mut g = [[0.0f64; 3]; 3];
        for r in 0..3 {
            for i in 0..3 {
                g[r][i] = (0..3).map(|col| s.aref[col][r] * tm[col][i]).sum();
            }
        }
        let mut ggt = [[0.0f64; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                ggt[r][c] = (0..3).map(|i| g[r][i] * g[c][i]).sum();
            }
        }
        Some(distinct_axis(&ggt))
    }

    /// the reference symmetry axis drawn through the centre of shape j, as long as its pole axis (green, with Alt+Z)
    pub fn ref_axis(&self, j: usize, frac: f64) -> Option<[[f32; 3]; 2]> {
        let e = self.ref_axis_dir()?;
        let v = self.view(j)?;
        let (zlo, zhi) = v.x.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), x| (a.min(x[2]), b.max(x[2])));
        let h = 0.5 * frac * (zhi - zlo) as f64;
        let c = v.center.map(|x| x as f64);
        Some([[0, 1, 2].map(|k| (c[k] - h * e[k]) as f32), [0, 1, 2].map(|k| (c[k] + h * e[k]) as f32)])
    }

    /// as [Doc::render_ex], with polylines (spicule tracks) drawn on the surface
    /// the SEN reference shape as a surface: the l = 1 rows of ARef (the ellipsoid MemRBC.CUDA Chain_Ref() uses),
    /// computed once
    pub fn reference_view(&self) -> Option<Arc<ShapeView>> {
        let s = self.set.as_ref().ok()?;
        let m = self.model.as_ref()?;
        if let Some(v) = self.ref_view.get() {
            return Some(v.clone());
        }
        let k = s.k;
        if k < 3 || m.basis.l.iter().take(3).any(|&l| l != 1) {
            return None;
        }
        let mut a = vec![0.0; 3 * k];
        for c in 0..3 {
            for r in 0..3 {
                a[c * k + r] = s.aref[r][c];
            }
        }
        Some(self.ref_view.get_or_init(|| self.compute_view(m, &a, 0.0)).clone())
    }

    pub fn render_lines(&self, j: usize, field: Field, w: usize, h: usize, rot: [[f64; 3]; 3], zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>, with_bar: bool, clip: Option<f64>, marks: &[[f32; 3]], lines: &[Vec<[f32; 3]>], line_colors: &[[f32; 3]], axis: Option<[[f32; 3]; 2]>, axis2: Option<[[f32; 3]; 2]>, vcols: Option<&[[f32; 3]]>) -> Option<(Image, Option<(f32, f32)>)> {
        let v = if j == REF_SHAPE { self.reference_view()? } else { self.view(j)? };
        self.render_view(&v, j, field, w, h, rot, zoom, pan, bg, radius, with_bar, clip, marks, lines, line_colors, axis, axis2, vcols)
    }

    /// the active Sobolev weights as the number of their key Ctrl+0 … Ctrl+4 (0 power-0, 1 power-1, 2 Hessian
    /// diagonal, 3 physical, 4 power-2), recognised also for the weights stored in the file; "stored" otherwise
    pub fn weights_label(&self) -> String {
        if let Some(w) = self.weights_new.lock().unwrap().as_ref() {
            return match w {
                minimize::Weights::Power(p) if *p == 0.0 => "0".into(),
                minimize::Weights::Power(p) if *p == 1.0 => "1".into(),
                minimize::Weights::Power(p) if *p == 2.0 => "4".into(),
                minimize::Weights::Power(p) => format!("power-{p}"),
                minimize::Weights::Hessian { per_l, .. } => if *per_l { "2 (per l)".into() } else { "2".into() },
                minimize::Weights::Physical { .. } => "3".into(),
            };
        }
        let Some(mm) = self.min_model() else { return "-".into() };
        for (p, lab) in [(1.0, "1"), (0.0, "0"), (2.0, "4")] {
            let w = mm.model.basis.wf(p);
            if w.len() == mm.wf.len() && w.iter().zip(&mm.wf).all(|(a, b)| (a - b).abs() <= 1e-9 * a.abs().max(1e-300)) {
                return lab.into();
            }
        }
        "stored".into()
    }

    /// the `k` lowest modes of the constrained Hessian of member j (see [minimize::Session::low_modes])
    pub fn low_modes(&self, j: usize, k: usize, msteps: usize, progress: &dyn Fn(usize, usize), stop: &dyn Fn() -> bool) -> Result<Vec<minimize::Mode>, String> {
        let mm = self.min_model().ok_or("no minimisation model")?;
        let ses = self.session(j).ok_or("no coefficients for this member")?;
        let g = ses.lock().map_err(|_| "the member is busy")?;
        g.low_modes(&mm, k, msteps, progress, stop).ok_or_else(|| "stopped".to_string())
    }

    /// displacement field of the coefficient vector `v` at the display-mesh vertices (X is linear in the coefficients)
    pub fn mode_field(&self, v: &[f64]) -> Option<Vec<[f32; 3]>> {
        let m = self.disp.as_ref().or(self.model.as_ref())?;
        Some(m.evaluate(v, 0.0, false).x)
    }

    /// member j drawn with its display-mesh vertices moved by `s` times the field `dx` (normals recomputed)
    pub fn render_deformed(&self, j: usize, dx: &[[f32; 3]], s: f32, w: usize, h: usize, rot: [[f64; 3]; 3], zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>, lines: &[Vec<[f32; 3]>], line_colors: &[[f32; 3]], vcols: Option<&[[f32; 3]]>) -> Option<Image> {
        let v0 = self.view(j)?;
        if dx.len() != v0.x.len() {
            return None;
        }
        let x: Vec<[f32; 3]> = v0.x.iter().zip(dx).map(|(p, d)| [p[0] + s * d[0], p[1] + s * d[1], p[2] + s * d[2]]).collect();
        let mut normals = geom::vertex_normals(&x, self.faces());
        // the orientation of the undeformed normals
        let dot: f64 = normals.iter().zip(&v0.normals).map(|(a, b)| (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) as f64).sum();
        if dot < 0.0 {
            normals.iter_mut().for_each(|nn| *nn = [-nn[0], -nn[1], -nn[2]]);
        }
        let v = ShapeView { x, normals, h: v0.h.clone(), kg: Vec::new(), alpha: Vec::new(), beta: Vec::new(), radius: v0.radius, center: v0.center, energy: v0.energy.clone() };
        self.render_view(&v, j, Field::H, w, h, rot, zoom, pan, bg, radius, false, None, &[], lines, line_colors, None, None, vcols).map(|x| x.0)
    }

    #[allow(clippy::too_many_arguments)]
    fn render_view(&self, v: &ShapeView, j: usize, field: Field, w: usize, h: usize, rot: [[f64; 3]; 3], zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>, with_bar: bool, clip: Option<f64>, marks: &[[f32; 3]], lines: &[Vec<[f32; 3]>], line_colors: &[[f32; 3]], axis: Option<[[f32; 3]; 2]>, axis2: Option<[[f32; 3]; 2]>, vcols: Option<&[[f32; 3]]>) -> Option<(Image, Option<(f32, f32)>)> {
        let mut img = Image::new(w, h, [1.0; 3]);
        match bg {
            Some(c) => img.px.fill(render::rgb(c)),
            None => img.fill_gradient([0.97, 0.97, 0.98], [0.84, 0.86, 0.89]),
        }
        let f = v.field(field);
        let zl = f.map(render::zlim);
        let cols: Vec<[f32; 3]> = match (vcols.filter(|c| c.len() == v.x.len()), f, zl) {
            (Some(c), _, _) => c.to_vec(),
            (None, Some(f), Some((a, b))) => f.iter().map(|&x| render::palette((x - a) / (b - a))).collect(),
            _ => vec![[0.80, 0.80, 0.80]; v.x.len()],
        };
        let r = radius.unwrap_or(v.radius).max(1e-6) as f64;
        let bar = with_bar && zl.is_some() && w > 200;
        let usable = (w.min(h) as f64) * if bar { 0.42 } else { 0.46 };
        let opts = RenderOpts { r: rot, center: v.center.map(|c| c as f64), scale: usable / r * zoom, cx: pan.0 - if bar { w as f64 * 0.03 } else { 0.0 }, cy: pan.1, clip, markers: marks.to_vec(), marker_neg: match self.cached_spicules(j) { Some(sp) if j != REF_SHAPE && sp.tips == marks => sp.tips_sign.iter().map(|&s| s < 0).collect(), _ => Vec::new() }, lines: lines.to_vec(), line_colors: line_colors.to_vec(), axis, axis2, ..Default::default() };
        render::render(&mut img, &v.x, &v.normals, &cols, self.faces(), &opts);
        if vcols.is_some() {
            return Some((img, None));
        }
        if bar {
            render::colorbar(&mut img, (w / 30).max(10));
        }
        Some((img, zl))
    }
}

/// $StringTrans of a string result as an R list (names via a back-reference to the symbol `names`)
fn string_bytes(r: &string::StringResult, xdr: bool, names_ref: usize, kept: &[(String, usize)]) -> Vec<u8> {
    let mut b = Vec::new();
    let wi = |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
    let wf = |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
    let na = f64::from_bits(0x7FF0_0000_0000_07A2);
    // fields as MemRBC.CUDA StringTrans() writes them (x, x0, GN, GN_perp, E in aJ with E_unit = "aJ", E_Es, C,
    // C0, PLength, c0_mode, ortho_proj), then those of the viewer
    enum It {
        R(Vec<f64>),
        L(bool),
        S(&'static str),
    }
    let n = r.e.len();
    let x0: Vec<f64> = (0..n).map(|j| j as f64 / (n.max(2) - 1) as f64).collect();
    let items: Vec<(&str, It)> = vec![
        ("x", It::R(r.s.clone())),
        ("x0", It::R(x0)),
        ("GN", It::R(r.gperp.clone())),
        ("GN_perp", It::R(r.gperp.clone())),
        ("E", It::R(r.e.clone())),
        ("E_Es", It::R(r.e_es.clone())),
        ("E_unit", It::S("aJ")),
        ("C", It::R(r.c.clone())),
        ("C0", It::R(r.c0.clone())),
        ("PLength", It::R(vec![r.length])),
        ("c0_mode", It::S("arc")),
        ("ortho_proj", It::L(string::string_perp())),
        ("iterations", It::R(vec![r.iterations as f64])),
        ("climbing_image", It::R(vec![r.climb.map_or(na, |c| (c + 1) as f64)])),
        ("climbing_images", It::R(r.climbs.iter().map(|&c| (c + 1) as f64).collect())),
        ("history_GN_perp_max", It::R(r.history.iter().map(|h| h[0]).collect())),
        ("history_E_max", It::R(r.history.iter().map(|h| h[1]).collect())),
        ("history_dE_max", It::R(r.history.iter().map(|h| h[2]).collect())),
        ("history_dX_rel", It::R(r.history.iter().map(|h| h[3]).collect())),
        ("history_G_climb", It::R(r.history.iter().map(|h| h[4]).collect())),
        ("converged", It::L(r.converged)),
        ("method", It::S(STRING_METHOD)),
    ];
    // without a result (an erased string whose element defined symbols): only R_symbols
    let items: Vec<(&str, It)> = if r.e.is_empty() { Vec::new() } else { items };
    let carrier = !kept.is_empty();
    wi(&mut b, 19 | (1 << 9));
    wi(&mut b, (items.len() + carrier as usize) as i32);
    if carrier {
        // R_symbols: pairlist(tag = NULL, ...) defining the symbols of the replaced element in their original order
        for (nm, _) in kept {
            wi(&mut b, 2 | (1 << 10));
            wi(&mut b, 1);
            wi(&mut b, 9 | if nm.is_ascii() { 1 << 18 } else { 1 << 15 });
            wi(&mut b, nm.len() as i32);
            b.extend_from_slice(nm.as_bytes());
            wi(&mut b, 254);
        }
        wi(&mut b, 254);
    }
    for (_, v) in &items {
        match v {
            It::R(v) => {
                wi(&mut b, 14);
                wi(&mut b, v.len() as i32);
                for &x in v {
                    wf(&mut b, if x.is_nan() { na } else { x });
                }
            }
            It::L(t) => {
                wi(&mut b, 10);
                wi(&mut b, 1);
                wi(&mut b, *t as i32);
            }
            It::S(t) => {
                wi(&mut b, 16);
                wi(&mut b, 1);
                wi(&mut b, 9 | (1 << 18));
                wi(&mut b, t.len() as i32);
                b.extend_from_slice(t.as_bytes());
            }
        }
    }
    // attributes: names
    wi(&mut b, 2 | (1 << 10));
    wi(&mut b, ((names_ref << 8) | 255) as i32);
    wi(&mut b, 16);
    wi(&mut b, (items.len() + carrier as usize) as i32);
    for nm in carrier.then_some("R_symbols").into_iter().chain(items.iter().map(|x| x.0)) {
        wi(&mut b, 9 | (1 << 18));
        wi(&mut b, nm.len() as i32);
        b.extend_from_slice(nm.as_bytes());
    }
    wi(&mut b, 254);
    b
}

/// $StringTrans$method of strings computed in the viewer
const STRING_METHOD: &str = "MemRBCV viewer: simplified string method (Sobolev metric 1/wf for the arc length x, perpendicular PRSD_BB steps, climbing image)";

/// how a written named list refers to the R symbol `names`
#[derive(Clone, Copy)]
enum NamesSym {
    /// reference to its earlier definition (reference index)
    Ref(usize),
    /// defined here (the replaced element defined it)
    Define,
    /// not usable at this position
    Unavailable,
}

/// replace (or append) elements of a named list in the payload; each element is built for the way it can refer to
/// the symbol `names` (None: not written). The reference table of the stream must stay as it is: a replaced element
/// may only define the symbol `names` (then the new one defines it at the same place).
fn set_list_elems(payload: &mut [u8], span: &TopSpan, xdr: bool, elems: Vec<(&str, Box<dyn Fn(NamesSym) -> Option<Vec<u8>> + '_>)>, splices: &mut Vec<(usize, usize, Vec<u8>)>) -> Result<(), String> {
    let wi = |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&if xdr { v.to_be_bytes() } else { v.to_le_bytes() });
    let rd_i = |p: &[u8], off: usize| -> Result<i32, String> {
        let x: [u8; 4] = p.get(off..off + 4).ok_or("offset outside the file data")?.try_into().unwrap();
        Ok(if xdr { i32::from_be_bytes(x) } else { i32::from_le_bytes(x) })
    };
    let mut new_names: Vec<String> = Vec::new();
    let mut appended: Vec<u8> = Vec::new();
    let mut redefined = false;
    for (name, build) in elems {
        // an element that does not refer to the symbol `names` builds without it
        let plain = build(NamesSym::Unavailable);
        match span.elem_names.iter().position(|x| x == name) {
            Some(i) if e_refs(span, i) == 0 && plain.is_some() => {
                let e = span.list.elems[i];
                splices.push((e.0, e.1, plain.unwrap()));
            }
            Some(i) => {
                let e = *span.list.elems.get(i).ok_or("bad list layout")?;
                let ns = match span.names_sym {
                    Some(d) if d.1 <= e.0 => NamesSym::Ref(d.0),
                    Some(d) if d.1 > e.0 && d.1 <= e.1 && e.2 == 1 => NamesSym::Define,
                    _ => NamesSym::Unavailable,
                };
                let defines = matches!(ns, NamesSym::Define);
                if e.2 != defines as usize {
                    return Err(format!("$basis${name} cannot be replaced (it defines R symbols)"));
                }
                match build(ns) {
                    Some(b) => splices.push((e.0, e.1, b)),
                    None => return Err(format!("$basis${name} cannot be replaced")),
                }
            }
            None => {
                // the symbol `names` defined before the end of the list: a reference. Defined as the first item of
                // the list's own attributes (directly after the list): defined in the appended element instead, and
                // that later definition becomes a reference (the reference table keeps its order)
                let after = span.list.end + 4 + 4 + 4 + 4 + 5;
                let first_attr = |p: &[u8]| -> bool {
                    rd_i(p, span.list.end + 4).ok() == Some(1) && rd_i(p, span.list.end + 12).ok() == Some(5) && p.get(span.list.end + 16..after) == Some(&b"names"[..])
                };
                let ns = match span.names_sym {
                    _ if plain.is_some() => NamesSym::Unavailable,
                    Some(d) if d.1 <= span.list.end => NamesSym::Ref(d.0),
                    Some(d) if d.1 == after && !redefined && first_attr(payload) => NamesSym::Define,
                    _ => NamesSym::Unavailable,
                };
                if let Some(b) = if plain.is_some() { plain } else { build(ns) } {
                    if let (NamesSym::Define, Some(d)) = (ns, span.names_sym) {
                        let mut r = Vec::new();
                        if d.0 < (1 << 23) {
                            wi(&mut r, ((d.0 << 8) | 255) as i32);
                        } else {
                            wi(&mut r, 255);
                            wi(&mut r, d.0 as i32);
                        }
                        splices.push((span.list.end + 4, after, r));
                        redefined = true;
                    }
                    appended.extend(b);
                    new_names.push(name.to_string());
                }
            }
        }
    }
    if !new_names.is_empty() {
        let nl = span.list.elems.len();
        if rd_i(payload, span.list.len_off)? != nl as i32 || rd_i(payload, span.names.0)? != span.n_names as i32 || span.n_names != nl {
            return Err("unexpected list layout in the file".into());
        }
        let mut l = Vec::new();
        wi(&mut l, (nl + new_names.len()) as i32);
        payload[span.list.len_off..span.list.len_off + 4].copy_from_slice(&l);
        payload[span.names.0..span.names.0 + 4].copy_from_slice(&l);
        splices.push((span.list.end, span.list.end, appended));
        let mut c = Vec::new();
        for name in new_names {
            wi(&mut c, 9 | (1 << 18));
            wi(&mut c, name.len() as i32);
            c.extend_from_slice(name.as_bytes());
        }
        splices.push((span.names.1, span.names.1, c));
    }
    Ok(())
}

/// number of R references defined inside element i of a list
fn e_refs(span: &TopSpan, i: usize) -> usize {
    span.list.elems.get(i).map_or(0, |e| e.2)
}

/// the present time as "YYYY-MM-DD hh:mm:ss UTC" (as R's format(Sys.time()), in UTC)
fn utc_now() -> String {
    let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
    let (days, sec) = (t.div_euclid(86400), t.rem_euclid(86400));
    // civil date from days since 1970-01-01 (H. Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + (m <= 2) as i64;
    format!("{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC", sec / 3600, sec % 3600 / 60, sec % 60)
}

/// rotation of the parameter sphere by `deg` degrees about its axis `axis` (0 = x, 1 = y, 2 = z)
pub fn param_rotation(axis: usize, deg: f64) -> [[f64; 3]; 3] {
    let (c, s) = (deg.to_radians().cos(), deg.to_radians().sin());
    match axis {
        0 => [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]],
        1 => [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]],
        _ => [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
    }
}

/// unit eigenvector of a symmetric 3x3 matrix for the eigenvalue farthest from the mean of the other two (the
/// symmetry axis of an oblate / prolate ellipsoid), by Jacobi rotations
fn distinct_axis(m: &[[f64; 3]; 3]) -> [f64; 3] {
    let mut a = *m;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..60 {
        let (mut p, mut q, mut big) = (0, 1, 0.0f64);
        for i in 0..3 {
            for j in i + 1..3 {
                if a[i][j].abs() > big {
                    big = a[i][j].abs();
                    p = i;
                    q = j;
                }
            }
        }
        if big < 1e-15 * (a[0][0].abs() + a[1][1].abs() + a[2][2].abs()).max(1e-300) {
            break;
        }
        let th = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (th.cos(), th.sin());
        for k in 0..3 {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..3 {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
        for k in 0..3 {
            let (vkp, vkq) = (v[k][p], v[k][q]);
            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
        }
    }
    let ev = [a[0][0], a[1][1], a[2][2]];
    let i = (0..3)
        .max_by(|&x, &y| {
            let d = |k: usize| (ev[k] - 0.5 * (ev[(k + 1) % 3] + ev[(k + 2) % 3])).abs();
            d(x).partial_cmp(&d(y)).unwrap()
        })
        .unwrap();
    let e = [v[0][i], v[1][i], v[2][i]];
    let n = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt().max(1e-300);
    e.map(|x| x / n)
}

/// result of an inversion (Alt+I)
#[derive(Clone, Debug)]
pub struct InvertInfo {
    pub centre: [f64; 3],
    pub r: f64,
    /// Area and Volume before
    pub before: [f64; 2],
    /// Area / Volume targets to set after (forward: those before; back: those recorded before the first inversion)
    pub targets: [f64; 2],
    pub v_red: f64,
    pub volume: f64,
    /// the recorded inversion of the member was undone (second inversion)
    pub back: bool,
}

/// the map of an inversion, F(x) = s M (I(x) - t) with I(x) = c + r^2 (x - c) / |x - c|^2, M = diag(mirror, 1, 1),
/// and the parameter map q = T(p) (Lorentz matrix L on (1, p)); `av0`: Area / Volume targets before. Saved per
/// member in `$inversion` (numeric [29 + 3 Ai, 1]: c, r, s, t, mirror, L row-major, A0, V0, fingerprint of the
/// inverted coefficients, the coefficients before)
#[derive(Clone, Debug)]
pub struct InvRec {
    pub c: [f64; 3],
    pub r: f64,
    pub s: f64,
    pub t: [f64; 3],
    pub mirror: f64,
    pub l: [[f64; 4]; 4],
    pub av0: [f64; 2],
    /// fingerprint of the coefficients right after the inversion, and the coefficients before it: unchanged since,
    /// the second inversion restores them exactly
    pub fp: [f64; 2],
    pub a0: Vec<f64>,
}

/// fingerprint of a coefficient vector (to recognise it unchanged)
pub fn coef_fingerprint(a: &[f64]) -> [f64; 2] {
    [a.iter().map(|x| x * x).sum(), a.iter().enumerate().map(|(i, x)| x * ((i % 97) as f64 + 1.0)).sum()]
}

impl InvRec {
    /// numbers before the coefficients
    pub const LEN: usize = 29;
    pub fn to_vec(&self) -> Vec<f64> {
        let mut v = Vec::with_capacity(Self::LEN);
        v.extend_from_slice(&self.c);
        v.push(self.r);
        v.push(self.s);
        v.extend_from_slice(&self.t);
        v.push(self.mirror);
        for row in &self.l {
            v.extend_from_slice(row);
        }
        v.extend_from_slice(&self.av0);
        v.extend_from_slice(&self.fp);
        v.extend_from_slice(&self.a0);
        v
    }
    pub fn from_vec(v: &[f64]) -> Option<InvRec> {
        if v.len() < Self::LEN || !v.iter().all(|x| x.is_finite()) {
            return None;
        }
        let mut l = [[0.0; 4]; 4];
        for (i, row) in l.iter_mut().enumerate() {
            row.copy_from_slice(&v[9 + 4 * i..13 + 4 * i]);
        }
        Some(InvRec { c: [v[0], v[1], v[2]], r: v[3], s: v[4], t: [v[5], v[6], v[7]], mirror: v[8], l, av0: [v[25], v[26]], fp: [v[27], v[28]], a0: v[29..].to_vec() })
    }
}

const LORENTZ_ID: [[f64; 4]; 4] = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];

/// the Lorentz boost of the Moebius map T_c of the unit sphere that takes the ball point c to 0 (T_c(p) = ((1 -
/// |c|^2) p - 2 (1 - c.p) c) / (1 - 2 c.p + |c|^2)): velocity beta = 2 c / (1 + |c|^2), acting on (1, p)
fn boost_of_ball_point(c: [f64; 3]) -> [[f64; 4]; 4] {
    let cc = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
    let b = c.map(|x| 2.0 * x / (1.0 + cc));
    let bb = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    if bb < 1e-300 {
        return LORENTZ_ID;
    }
    let g = 1.0 / (1.0 - bb).sqrt();
    let mut l = [[0.0; 4]; 4];
    l[0][0] = g;
    for i in 0..3 {
        l[0][i + 1] = -g * b[i];
        l[i + 1][0] = -g * b[i];
        for k in 0..3 {
            l[i + 1][k + 1] = if i == k { 1.0 } else { 0.0 } + (g - 1.0) * b[i] * b[k] / bb;
        }
    }
    l
}

/// the point of the unit sphere L (1, p) / its time component
fn lorentz_apply(l: &[[f64; 4]; 4], p: [f64; 3]) -> [f64; 3] {
    let v = [1.0, p[0], p[1], p[2]];
    let y: [f64; 4] = [0, 1, 2, 3].map(|i| (0..4).map(|k| l[i][k] * v[k]).sum::<f64>());
    let q = [y[1] / y[0], y[2] / y[0], y[3] / y[0]];
    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt().max(1e-300);
    q.map(|x| x / n)
}

fn mat4_mul(a: &[[f64; 4]; 4], b: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut c = [[0.0; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            c[i][k] = (0..4).map(|m| a[i][m] * b[m][k]).sum();
        }
    }
    c
}

/// L^-1 = eta L^T eta for a Lorentz matrix (eta = diag(1, -1, -1, -1))
fn lorentz_inverse(l: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let eta = [1.0, -1.0, -1.0, -1.0];
    let mut r = [[0.0; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            r[i][k] = eta[i] * l[k][i] * eta[k];
        }
    }
    r
}

#[cfg(test)]
mod moebius_tests {
    use super::*;
    #[test]
    fn boost_is_the_moebius_map() {
        let tc = |c: [f64; 3], x: [f64; 3]| {
            let cx = c[0] * x[0] + c[1] * x[1] + c[2] * x[2];
            let cc = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
            let den = 1.0 - 2.0 * cx + cc;
            let y = [0, 1, 2].map(|i| ((1.0 - cc) * x[i] - 2.0 * (1.0 - cx) * c[i]) / den);
            let ny = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
            y.map(|t| t / ny)
        };
        // compositions
        let (c1, c2) = ([0.2, 0.1, -0.3], [-0.1, 0.4, 0.2]);
        let (b1, b2) = (boost_of_ball_point(c1), boost_of_ball_point(c2));
        let l12 = mat4_mul(&b2, &b1);
        let l12i = lorentz_inverse(&l12);
        for p in [[1.0, 0.0, 0.0], [0.0, 0.6, 0.8]] {
            let a = tc(c2, tc(c1, p));
            let b = lorentz_apply(&l12, p);
            let back = lorentz_apply(&l12i, b);
            println!("{a:?} {b:?} {back:?}");
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-12, "compose {a:?} {b:?}");
                assert!((back[k] - p[k]).abs() < 1e-12, "inverse {back:?} {p:?}");
            }
        }
        let c = [0.3, -0.2, 0.45];
        let l = boost_of_ball_point(c);
        let li = lorentz_inverse(&l);
        for p in [[1.0, 0.0, 0.0], [0.0, 0.6, 0.8], [-0.48, 0.6, -0.64]] {
            let a = tc(c, p);
            let b = lorentz_apply(&l, p);
            let back = lorentz_apply(&li, b);
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-12, "{a:?} {b:?}");
                assert!((back[k] - p[k]).abs() < 1e-12);
            }
        }
    }
}

/// one row of a parameter fit (Doc::fit_parameters): the free parameters, the fitted values (the others at their
/// present values), the |Gp| left at the shape, and whether all moduli are >= 0
#[derive(Clone, Debug)]
pub struct FitRow {
    pub free: Vec<&'static str>,
    pub c0: f64,
    /// effective spontaneous curvature C0 - 2 (K_ADE / K_b) C / A (what the shape determines)
    pub c0_eff: f64,
    /// K_b (fixed), K_ADE, Ka, mu
    pub moduli: [f64; 4],
    pub gp: f64,
    pub feasible: bool,
}

/// result of Doc::fit_parameters
#[derive(Clone, Debug)]
pub struct ParamFit {
    pub member: usize,
    /// the subsets (C0 and K_ADE not together); rows[0]: nothing free (the present parameters)
    pub rows: Vec<FitRow>,
    pub best: usize,
    pub gp_now: f64,
    pub corr: Vec<(&'static str, &'static str, f64)>,
}

impl ParamFit {
    /// the table for the terminal
    pub fn table(&self) -> String {
        let mut t = format!("parameter fit of member {}: |Gp| with the present parameters {:.4e}\n  free                     C0          C0_eff      K_ADE       Ka          mu          |Gp|        rel.\n", self.member + 1, self.gp_now);
        let mut order: Vec<usize> = (0..self.rows.len()).collect();
        order.sort_by(|&a, &b| self.rows[a].gp.partial_cmp(&self.rows[b].gp).unwrap_or(std::cmp::Ordering::Equal));
        for i in order {
            let r = &self.rows[i];
            t += &format!(
                "  {:<22} {:>11.5} {:>11.5} {:>11.5} {:>11.5} {:>11.5}  {:.4e}  {:>6.3}{}{}\n",
                if r.free.is_empty() { "(present)".to_string() } else { r.free.join(",") },
                r.c0,
                r.c0_eff,
                r.moduli[1],
                r.moduli[2],
                r.moduli[3],
                r.gp,
                r.gp / self.gp_now.max(1e-300),
                if r.feasible { "" } else { "  negative modulus" },
                if i == self.best { "  <- best" } else { "" }
            );
        }
        t += "  C0 and K_ADE are not separable at a fixed shape (both act along grad C): only C0_eff = C0 - 2 (K_ADE / K_b) C / A is determined\n";
        t += "  correlations of the four (projected gradients, W metric): ";
        t += &self.corr.iter().map(|(a, b, c)| format!("{a}/{b} {c:+.3}")).collect::<Vec<_>>().join(", ");
        t
    }
}
