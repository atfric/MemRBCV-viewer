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
#[cfg(windows)]
pub mod winview;
#[cfg(target_os = "linux")]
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
    min_model: OnceLock<Option<minimize::MinModel>>,
    /// the file's R serialization stream and container (to write the object back), and per shape the byte offset of
    /// its coefficient vector in it with the index of the first element
    source: Option<rser::Source>,
    shape_off: Vec<Option<(usize, usize)>>,
    /// interactive minimisation per shape (state, undo, trace)
    pub sessions: std::sync::Mutex<std::collections::HashMap<usize, Arc<std::sync::Mutex<minimize::Session>>>>,
}

#[derive(Default)]
struct Entry {
    /// edited coefficients (None: as in the file)
    coef: Option<Arc<Vec<f64>>>,
    view: OnceLock<Arc<ShapeView>>,
    grad: OnceLock<GradNorms>,
    spic: OnceLock<Arc<spicules::Spicules>>,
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
    if sp.n == 0 {
        return format!("spicules: 0   (highest maximum H = {})", if sp.h_next.is_finite() { rser::fmt_g(sp.h_next) } else { "-".into() });
    }
    format!(
        "spicules: {}   H tips {} .. {}, next {}   P = {}",
        sp.n,
        rser::fmt_g((sp.h_tip_min * 100.0).round() / 100.0),
        rser::fmt_g((sp.h_tip_max * 100.0).round() / 100.0),
        if sp.h_next.is_finite() { rser::fmt_g((sp.h_next * 100.0).round() / 100.0) } else { "-".into() },
        rser::fmt_g((sp.polarity * 1000.0).round() / 1000.0)
    )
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
                let m = Model::new(basis.clone(), Grid::gls(n), s.par.clone(), s.aref);
                let d = if n < DISPLAY_MIN_N { Some(Model::new(basis, Grid::gls(DISPLAY_MIN_N), s.par.clone(), s.aref)) } else { None };
                (Some(m), d)
            }
            Err(_) => (None, None),
        };
        let nsh = set.as_ref().map(|s| s.n + s.n_la).unwrap_or(0);
        let mut source = loaded.source;
        let shape_off: Vec<Option<(usize, usize)>> = match (&set, &source) {
            (Ok(s), Some(src)) => s.src_nodes.iter().map(|x| x.and_then(|(node, base)| src.reals.get(&node).map(|off| (*off, base)))).collect(),
            _ => vec![None; nsh],
        };
        if let Some(src) = source.as_mut() {
            src.reals = std::collections::HashMap::new();
        }
        let sp_model = match &set {
            Ok(s) => s.sp_grid.as_ref().map(|g| {
                let n = g.u.len();
                let grid = Grid { n: 0, nu: 0, nv: 0, u: g.u.clone(), v: g.v.clone(), w: vec![0.0; n], faces: g.faces.clone() };
                let nb = spicules::neighbours(n, &g.faces);
                (Model::new(Basis::new(s.l, s.pointsym), grid, s.par.clone(), s.aref), nb)
            }),
            Err(_) => None,
        };
        Ok(Doc {
            name: name.to_string(),
            format: loaded.format,
            obj_name: loaded.obj_name,
            other_names: loaded.other_names,
            structure,
            structures,
            set,
            model,
            disp,
            entries: (0..nsh).map(|_| std::sync::RwLock::new(Arc::new(Entry::default()))).collect(),
            sp_model,
            sp_disp_nb: OnceLock::new(),
            min_model: OnceLock::new(),
            source,
            shape_off,
            sessions: std::sync::Mutex::new(std::collections::HashMap::new()),
            sp_settings: spicules::SpiculeSettings::default(),
        })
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
            Ok(s) if j >= n && j - n < s.n_la => format!("$LA[[{}]]  (snapshot {} / {})", s.la_index[j - n], j - n + 1, s.n_la),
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
        self.set.as_ref().ok().and_then(|s| s.c0.get(j).copied()).unwrap_or(0.0)
    }

    /// replace the coefficients of shape j (drops the cached results of that shape)
    pub fn set_coef(&self, j: usize, c: Option<Vec<f64>>) {
        if let Some(e) = self.entries.get(j) {
            *e.write().unwrap() = Arc::new(Entry { coef: c.map(Arc::new), ..Default::default() });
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
            if let Some(mm) = self.min_model().filter(|mm| mm.is_stored()) {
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
        Arc::new(ShapeView { x: ev.x, normals, h: ev.h, alpha: ev.alpha, beta: ev.beta, radius, center, energy })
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
                .get_or_init(|| match self.min_model().filter(|mm| mm.is_stored()) {
                    Some(mm) => mm.evaluate_norms(&a, self.c0(j)).1,
                    None => m.evaluate(&a, self.c0(j), true).grad.unwrap_or_default(),
                })
                .clone(),
        )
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
                            Arc::new(spicules::count(&ev.h, &ev.x, nb, st, &format!("stored {kind} mesh, {} points", ev.x.len()), Some((&m.grid.u, &m.grid.v))))
                        }
                        None => match self.view(j) {
                            Some(v) => {
                                let nb = self.sp_disp_nb.get_or_init(|| spicules::neighbours(v.x.len(), self.faces()));
                                let dm = self.disp.as_ref().or(self.model.as_ref());
                                Arc::new(spicules::count(&v.h, &v.x, nb, st, "GLS display mesh", dm.map(|d| (&d.grid.u[..], &d.grid.v[..]))))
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
        let src = self.source.as_ref().ok_or("this format (qdata) cannot be written back; use Ctrl+E for the coefficients")?;
        let s = self.set.as_ref().map_err(|e| e.clone())?;
        let mut payload = src.payload.clone();
        let mut count = 0;
        for j in 0..s.n + s.n_la {
            if !self.is_edited(j) {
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
        // qs2 for qs2 and rds input (one object); RData (several objects) keeps its format
        let bytes = match &src.container {
            rser::Container::Qs2(h) => rser::Source::qs2_bytes(&payload, Some(h)),
            rser::Container::Rds(_) => rser::Source::qs2_bytes(&payload, None),
            rser::Container::RData(_) => src.encode(&payload)?,
        };
        std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(count)
    }

    /// file extension that [Doc::save_object] writes: "qs2", or "RData" for save() files
    pub fn object_ext(&self) -> &'static str {
        match self.source.as_ref().map(|s| &s.container) {
            Some(rser::Container::RData(_)) => "RData",
            _ => "qs2",
        }
    }

    pub fn can_save_object(&self) -> bool {
        self.source.is_some()
    }

    /// minimisation model: stored grid, weights, SEN reference and Sobolev weights of the object when present
    /// (as MemRBC.CUDA uses them), else the standard GLS grid
    pub fn min_model(&self) -> Option<&minimize::MinModel> {
        self.min_model.get_or_init(|| self.set.as_ref().ok().and_then(minimize::MinModel::from_set)).as_ref()
    }

    /// minimisation session of shape j (created on first use)
    pub fn session(&self, j: usize) -> Option<Arc<std::sync::Mutex<minimize::Session>>> {
        let mm = self.min_model()?;
        let a = self.coef(j)?;
        let mut ss = self.sessions.lock().unwrap();
        if let Some(s) = ss.get(&j) {
            return Some(s.clone());
        }
        let target = self.set.as_ref().ok().and_then(|s| s.targets.get(j).copied().flatten());
        let s = Arc::new(std::sync::Mutex::new(minimize::Session::new(mm, a, self.c0(j), target, self.fix_c(j))));
        ss.insert(j, s.clone());
        Some(s)
    }

    /// third constraint on the integrated curvature C for the inner frames 2 .. N-1 of a chain whose members all
    /// have the same C0 (a path between two shapes at fixed C0, e.g. a string); C is fixed at its current value
    pub fn fix_c(&self, j: usize) -> bool {
        let Ok(s) = &self.set else { return false };
        let n = s.n;
        if n < 3 || j == 0 || j >= n - 1 {
            return false;
        }
        let c = &s.c0[..n];
        c.iter().all(|&x| (x - c[0]).abs() <= 1e-12 * c[0].abs().max(1.0))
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
                for h in &s.info.history {
                    line("History", h.clone());
                }
            }
        }
        o
    }

    pub fn table_header() -> String {
        format!(
            "{:>6} {:>8} {:>10} {:>10} {:>7} {:>10} {:>10} {:>8} {:>9} {:>9} {:>9} {:>9} {:>10} {:>10} {:>10} {:>5} {:>8} {:>8} {:>8} {:>6}",
            "member", "C0", "Area", "Volume", "v", "C", "E_aJ", "E/Es", "Wb", "W_H", "W_ADE", "Ws", "|G|", "|Gp|", "|Gp|eucl", "Nsp", "H_tipmin", "H_tipmax", "H_next", "P"
        )
    }

    pub fn table_row(&self, j: usize, with_grad: bool) -> Option<String> {
        let v = self.view(j)?;
        let e = &v.energy;
        let c0 = self.set.as_ref().ok()?.c0[j];
        let g = if with_grad { self.grad(j) } else { self.cached_grad(j) };
        let gs = |x: Option<f64>| x.map(|x| format!("{:>10.4e}", x)).unwrap_or_else(|| format!("{:>10}", "-"));
        let sp = self.spicules(j);
        let f8 = |x: f64| if x.is_finite() { format!("{:>8.3}", x) } else { format!("{:>8}", "NA") };
        let spc = match &sp {
            Some(s) => format!("{:>5} {} {} {} {}", s.n, f8(s.h_tip_min), f8(s.h_tip_max), f8(s.h_next), if s.polarity.is_finite() { format!("{:>6.3}", s.polarity) } else { format!("{:>6}", "NA") }),
            None => String::new(),
        };
        Some(format!(
            "{:>6} {:>8.4} {:>10.4} {:>10.4} {:>7.4} {:>10.4} {:>10.5} {:>8.5} {:>9.4} {:>9.4} {:>9.4} {:>9.4} {} {} {} {}",
            j + 1,
            c0,
            e.area,
            e.volume,
            e.v_red,
            e.curv,
            e.e,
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
            let c0 = self.set.as_ref().map(|s| s.c0[j]).unwrap_or(0.0);
            out.push(format!("{}   C0 = {}", self.shape_label(j), rser::fmt_g(c0)));
            out.push(format!("E = {} aJ   E/Es = {}", rser::fmt_g(e.e), rser::fmt_g(e.e_es)));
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
        self.render_lines(j, field, w, h, rot, zoom, pan, bg, radius, with_bar, clip, marks, &[])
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

    /// as [Doc::render_ex], with polylines (spicule tracks) drawn on the surface
    pub fn render_lines(&self, j: usize, field: Field, w: usize, h: usize, rot: [[f64; 3]; 3], zoom: f64, pan: (f64, f64), bg: Option<[f32; 3]>, radius: Option<f32>, with_bar: bool, clip: Option<f64>, marks: &[[f32; 3]], lines: &[Vec<[f32; 3]>]) -> Option<(Image, Option<(f32, f32)>)> {
        let v = self.view(j)?;
        let mut img = Image::new(w, h, [1.0; 3]);
        match bg {
            Some(c) => img.px.fill(render::rgb(c)),
            None => img.fill_gradient([0.97, 0.97, 0.98], [0.84, 0.86, 0.89]),
        }
        let f = v.field(field);
        let zl = f.map(render::zlim);
        let cols: Vec<[f32; 3]> = match (f, zl) {
            (Some(f), Some((a, b))) => f.iter().map(|&x| render::palette((x - a) / (b - a))).collect(),
            _ => vec![[0.80, 0.80, 0.80]; v.x.len()],
        };
        let r = radius.unwrap_or(v.radius).max(1e-6) as f64;
        let bar = with_bar && zl.is_some() && w > 200;
        let usable = (w.min(h) as f64) * if bar { 0.42 } else { 0.46 };
        let opts = RenderOpts { r: rot, center: v.center.map(|c| c as f64), scale: usable / r * zoom, cx: pan.0 - if bar { w as f64 * 0.03 } else { 0.0 }, cy: pan.1, clip, markers: marks.to_vec(), lines: lines.to_vec(), ..Default::default() };
        render::render(&mut img, &v.x, &v.normals, &cols, self.faces(), &opts);
        if bar {
            render::colorbar(&mut img, (w / 30).max(10));
        }
        Some((img, zl))
    }
}
