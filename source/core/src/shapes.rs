//! Port of MemRBCV R/read_plot.R: infer_L(), as_phi(), shapes_from_object().

use crate::geom::{aref_standard, Params};
use crate::rser::{RObj, RVal};

type Res<T> = Result<T, String>;

#[derive(Clone, Debug)]
pub struct LInfo {
    pub l: usize,
    pub l0: bool,
    pub pointsym: bool,
}

fn kp(l: usize) -> usize {
    (1..=l).step_by(2).map(|k| 2 * k + 1).sum()
}

/// Degree L from the number of coefficient rows K
pub fn infer_l(k: usize, l_hint: Option<usize>, ps: Option<bool>) -> Res<LInfo> {
    if let Some(lh) = l_hint {
        let cands = [((lh + 1) * (lh + 1) - 1, false, false), ((lh + 1) * (lh + 1), true, false), (kp(lh), false, true), (kp(lh) + 1, true, true)];
        for (kk, l0, p) in cands {
            if k == kk && ps.map_or(true, |x| x == p) {
                return Ok(LInfo { l: lh, l0, pointsym: p });
            }
        }
    }
    if ps != Some(true) {
        for l in 1..=80 {
            if k == (l + 1) * (l + 1) - 1 {
                return Ok(LInfo { l, l0: false, pointsym: false });
            }
            if k == (l + 1) * (l + 1) {
                return Ok(LInfo { l, l0: true, pointsym: false });
            }
        }
    }
    if ps != Some(false) {
        for l in (1..=81).step_by(2) {
            let kk = kp(l);
            if k == kk {
                return Ok(LInfo { l, l0: false, pointsym: true });
            }
            if k == kk + 1 {
                return Ok(LInfo { l, l0: true, pointsym: true });
            }
        }
    }
    Err(format!("cannot infer L from {k} coefficient rows"))
}

/// coefficient matrix phi [3K, N] (column-major: columns are shapes)
#[derive(Clone, Debug)]
pub struct Phi {
    pub data: Vec<f64>,
    pub k: usize,
    pub n: usize,
}

/// the numeric node that holds the coefficients of x (following $phi / $A as [as_phi] does)
pub fn phi_node(x: &RObj) -> Option<RObj> {
    if x.is_list() {
        if let Some(p) = x.get("phi") {
            return phi_node(&p);
        }
        if let Some(a) = x.get("A") {
            return phi_node(&a);
        }
        return None;
    }
    x.num().map(|_| x.clone())
}

pub fn as_phi(x: &RObj) -> Res<Phi> {
    if x.inherits(&["torch_tensor"]) {
        return Err("torch tensors cannot be read without R (convert with as.array() before saving)".into());
    }
    if x.is_list() {
        if let Some(p) = x.get("phi") {
            return as_phi(&p);
        }
        if let Some(a) = x.get("A") {
            return as_phi(&a);
        }
        return Err("list without $phi or $A".into());
    }
    let v = x.num().ok_or_else(|| format!("coefficients are of type {}, not numeric", x.type_name()))?;
    match x.dim() {
        None => {
            let len = v.len();
            if len % 3 != 0 {
                return Err("coefficient vector length not divisible by 3".into());
            }
            for n in 1..=200 {
                if len % (3 * n) != 0 {
                    continue;
                }
                let k = len / (3 * n);
                if infer_l(k, None, None).is_ok() {
                    return Ok(Phi { data: v, k, n });
                }
            }
            Err(format!("cannot split a coefficient vector of length {len} into shapes"))
        }
        Some(d) if d.len() == 3 => Ok(Phi { k: d[0], n: d[2], data: v }), // [K, 3, N] -> matrix(x, K*3)
        Some(d) if d.len() == 2 && d[1] == 3 => Ok(Phi { k: d[0], n: 1, data: v }),
        Some(d) if d.len() == 2 && d[0] % 3 == 0 => Ok(Phi { k: d[0] / 3, n: d[1], data: v }),
        Some(d) => Err(format!("unrecognised coefficient layout {}", d.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" x "))),
    }
}

#[derive(Clone, Debug, Default)]
pub struct Info {
    pub class: String,
    pub obj_name: Option<String>,
    pub notes: Vec<String>,
    pub grid_stored: Option<String>,
    pub results: Vec<String>,
    pub history: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct ShapeSet {
    /// [3K, N] column-major, K rows per coordinate (l = 0 rows removed)
    pub phi: Vec<f64>,
    pub k: usize,
    pub l: usize,
    pub pointsym: bool,
    pub n: usize,
    /// additional shapes from the list $LA (coefficient snapshots), stored after the N main shapes in phi / c0
    pub n_la: usize,
    /// 1-based position of each LA shape in $LA
    /// label of each snapshot ($LA[[i]] or $LCh[[i]] member j, ...)
    pub la_label: Vec<String>,
    /// per snapshot: (member, step) for trajectory snapshots ($LCh, Langevin runs of the session); None for $LA
    pub la_member: Vec<Option<(usize, f64)>>,
    /// $Langevin of the file (viewer or MemRBC.CUDA Langevin()): E per member over the recorded steps, for the plot
    pub langevin_rec: Option<LangevinRec>,
    pub c0: Vec<f64>,
    pub c0_attr: Option<Vec<f64>>,
    pub par: Params,
    pub aref: [[f64; 3]; 3],
    /// SEN energy on: false for a MemChain without $ref (MemRBC.CUDA then has Ws = 0; Shift+Ctrl+F inserts the
    /// standard reference)
    pub sen: bool,
    pub assumed: Vec<String>,
    pub info: Info,
    /// grid stored in the object with its triangulation ($grid of MemChain: U, V, faces), used for the
    /// spicule count as in MemRBC.CUDA Chain_spicules()
    pub sp_grid: Option<StoredGrid>,
    /// constraint targets (Area, Volume) per shape from $target (MemChain); None: keep the current values
    pub targets: Vec<Option<[f64; 2]>>,
    /// C target per shape set in the viewer (parameter dialog, Alt+PageUp / PageDown): switches the C constraint on
    /// for that member at this value; None: the C constraint follows Alt+C (C fixed at its present value)
    pub ctargets: Vec<Option<f64>>,
    /// grid, weights, SEN reference and Sobolev weights stored in the object (MemChain), for the minimisation
    pub min_data: Option<MinData>,
    /// per shape: (node address of the double vector in the parsed object, index of its first element); resolved to
    /// byte offsets in the file payload by Doc
    pub src_nodes: Vec<Option<(usize, usize)>>,
    /// coefficient rows per coordinate in the file (with the l = 0 row if present)
    pub k_orig: usize,
    pub l0: bool,
    /// MemChain: nodes of the per-member vectors, to write a chain with inserted members back
    pub chain_nodes: Option<ChainNodes>,
    /// MemChain $par: node of each numeric element (name, node address), to write changed moduli back in place
    pub par_nodes: Vec<(String, usize)>,
    /// per main member: spicule tip parameters (u, v) per recorded minimisation snapshot, from $spicule_tracks
    pub tips_hist: Vec<Vec<Vec<[f64; 2]>>>,
    /// per main member: total elapsed minimisation time of earlier sessions in seconds (incl. undone steps), from
    /// $min_time; None: not stored (then the step times of $min_trace are summed)
    pub min_time: Vec<Option<f64>>,
    /// $TCT: total computation time (s) of earlier sessions; None: not stored
    pub tct: Option<f64>,
    /// $inversion: per member the recorded inversion (Alt+I) as 27 numbers, None: not inverted
    pub inversions: Vec<Option<Vec<f64>>>,
    /// per main member: minimisation trace of earlier sessions, from $min_trace
    pub min_hist: Vec<Vec<HistRow>>,
    /// MemRBC 0.7.0 object read as a chain (as MemRBC.CUDA Chain_from_MemRBC): saved as a new MemChain
    pub conv: Option<Conv>,
    /// $StringTrans of the file (one entry per main member), to show the string profile again
    pub string_trans: Option<StringTrans>,
}

/// what is needed to write a MemRBC 0.7.0 object as a MemChain (grid of $grd)
#[derive(Clone, Debug, Default)]
pub struct Conv {
    /// $grd: GridType and its numeric vectors (U, V, w, wp, nu, nv, wx, wy) as stored
    pub grid_type: String,
    pub grid: Vec<(String, Vec<f64>)>,
    /// triangulation (0-based) of the grid points
    pub faces: Vec<[u32; 3]>,
    /// the coefficients come from $StringTrans$phi (a 0.7.0 string) rather than $A
    pub string: bool,
}

/// $StringTrans as written by the viewer (or MemRBC.CUDA StringTrans): per member arc length x, energy E (aJ),
/// perpendicular gradient, C; with the run's details when present
#[derive(Clone, Debug, Default)]
pub struct StringTrans {
    pub x: Vec<f64>,
    pub e: Vec<f64>,
    pub gperp: Vec<f64>,
    pub c: Vec<f64>,
    /// C0 per image (may differ from $C0 in files saved before 2026-11-20)
    pub c0: Vec<f64>,
    pub length: f64,
    pub iterations: usize,
    pub climb: Option<usize>,
    pub converged: bool,
    pub method: String,
}

fn string_trans(obj: &RObj, n: usize) -> Option<StringTrans> {
    let st = obj.get_exact("StringTrans")?;
    if st.is_null() {
        return None;
    }
    let v = |nm: &str| st.get_exact(nm).and_then(|x| x.num());
    let x = v("x")?;
    if x.len() != n || n < 2 {
        return None;
    }
    let mut e = v("E").filter(|e| e.len() == n).unwrap_or_default();
    // MemRBC.CUDA strings saved before 2026-11-05 hold E/Es in $E (no $E_unit; R's Chain_load converts them the same
    // way); strings of the viewer always held aJ
    if st.get_exact("E_unit").is_none() && st.get_exact("method").is_none() {
        if let Some(es) = obj.path(&["par", "Es"]).and_then(|x| x.num()).and_then(|x| x.first().copied()).filter(|x| x.is_finite() && *x > 0.0) {
            e.iter_mut().for_each(|x| *x *= es);
        }
    }
    let gperp = v("GN_perp").filter(|g| g.len() == n).unwrap_or_else(|| vec![f64::NAN; n]);
    let c = v("C").filter(|c| c.len() == n).unwrap_or_else(|| vec![f64::NAN; n]);
    let one = |nm: &str| v(nm).and_then(|a| a.first().copied());
    Some(StringTrans {
        x,
        e,
        gperp,
        c,
        c0: v("C0").filter(|c| c.len() == n).unwrap_or_default(),
        length: one("PLength").unwrap_or(f64::NAN),
        iterations: one("iterations").filter(|i| i.is_finite()).map(|i| i as usize).unwrap_or(0),
        climb: one("climbing_image").filter(|c| c.is_finite() && *c >= 1.0).map(|c| c as usize - 1),
        converged: one("converged").map_or(false, |c| c != 0.0),
        method: st.get_exact("method").map(|m| m.strings().join(" ")).unwrap_or_else(|| "MemRBC.CUDA StringTrans".into()),
    })
}

/// MemRBC 0.7.0: minimisation data as Chain_from_MemRBC(weights = "stored") builds them: the stored grid $grd
/// (WGrid weights wp, RGrid w), the SEN reference recomputed from the l = 1 rows of ARef, Sobolev weights 1
/// (weights_power = 0) unless $bas$wf is stored
fn min_data_memrbc(obj: &RObj, k: usize) -> Option<MinData> {
    let g = obj.get_exact("grd")?;
    let u = g.get_exact("U")?.num()?;
    let v = g.get_exact("V")?.num()?;
    let kind = g.get_exact("GridType").map(|x| x.strings().join("")).unwrap_or_else(|| "grid".into());
    let w = if kind == "WGrid" { g.get_exact("wp").or_else(|| g.get_exact("w")) } else { g.get_exact("w") }?.num()?;
    let n = u.len();
    if v.len() != n || w.len() != n || n == 0 {
        return None;
    }
    let wf = obj.path(&["bas", "wf"]).and_then(|x| x.num()).filter(|x| x.len() == k && x.iter().all(|v| v.is_finite() && *v > 0.0)).unwrap_or_else(|| vec![1.0; k]);
    Some(MinData { u, v, w, refs: None, wf: Some(wf), kind })
}

/// name of the list element with the total elapsed minimisation time per member (seconds)
pub const TIME_NAME: &str = "min_time";
/// total computation time of the object (seconds, written by the viewer)
pub const TCT_NAME: &str = "TCT";
/// recorded inversions per member (Alt+I), a list of NULL / numeric [1, 27]
pub const INV_NAME: &str = "inversion";

/// name of the list element with the recorded minimisation trace
pub const TRACE_NAME: &str = "min_trace";

/// one recorded minimisation step (of this or an earlier session)
#[derive(Clone, Debug)]
pub struct HistRow {
    /// session number (1 = first recorded run); a new session starts where the minimisation was restarted
    pub session: u32,
    /// step within the session (0 = its start point)
    pub step: usize,
    pub method: &'static str,
    pub e_es: f64,
    pub gpn: f64,
    pub cmax: f64,
    /// spicule count after the step, if recorded
    pub nsp: Option<usize>,
    /// computing time of the step in seconds (0 if not recorded)
    pub seconds: f64,
}

pub fn method_code(m: &str) -> f64 {
    match m {
        "start" => 0.0,
        "PRSD" => 1.0,
        "PRSD_BB" => 2.0,
        "Newton-FD" => 3.0,
        "Newton-HVP" => 4.0,
        "Reorient" => 5.0,
        "C0" => 6.0,
        "Constraint" => 7.0,
        "Params" => 8.0,
        "Targets" => 9.0,
        "Invert" => 10.0,
        _ => 9.0,
    }
}

pub fn method_name(c: f64) -> &'static str {
    match c as i64 {
        0 => "start",
        1 => "PRSD",
        2 => "PRSD_BB",
        3 => "Newton-FD",
        4 => "Newton-HVP",
        5 => "Reorient",
        6 => "C0",
        7 => "Constraint",
        8 => "Params",
        9 => "Targets",
        10 => "Invert",
        _ => "other",
    }
}

/// $min_trace: per member NULL or a numeric matrix [r, 8]: session, step, method (0 start, 1 PRSD, 2 PRSD_BB,
/// 3 Newton-FD, 4 Newton-HVP, 5 Reorient, 6 C0, 7 Constraint), E/Es, |Gp|, max|c|, spicule count (NA if not recorded), seconds ([r, 7] without
/// seconds in files written before 2026-11-12)
fn min_hist(obj: &RObj, n: usize) -> Vec<Vec<HistRow>> {
    let mut out = vec![Vec::new(); n];
    let Some(l) = obj.get_exact(TRACE_NAME) else { return out };
    for (j, e) in l.elements().iter().enumerate().take(n) {
        let Some(v) = e.num() else { continue };
        // 8 columns (with seconds) since 2026-11-12, 7 before; the dim attribute tells
        let nc = e.dim().filter(|d| d.len() == 2 && (d[1] == 7 || d[1] == 8)).map(|d| d[1]).unwrap_or(if v.len() % 8 == 0 { 8 } else { 7 });
        if v.len() % nc != 0 {
            continue;
        }
        let r = v.len() / nc;
        out[j] = (0..r)
            .map(|i| HistRow {
                session: v[i].max(0.0) as u32,
                step: v[r + i].max(0.0) as usize,
                method: method_name(v[2 * r + i]),
                e_es: v[3 * r + i],
                gpn: v[4 * r + i],
                cmax: v[5 * r + i],
                nsp: if v[6 * r + i].is_finite() { Some(v[6 * r + i].max(0.0) as usize) } else { None },
                seconds: if nc == 8 && v[7 * r + i].is_finite() { v[7 * r + i].max(0.0) } else { 0.0 },
            })
            .collect();
    }
    out
}

/// name of the list element with the recorded spicule tracks
pub const TRACKS_NAME: &str = "spicule_tracks";

/// $spicule_tracks: per member NULL or a numeric matrix [m, 3] (columns snapshot, u, v; one row per tip, a row
/// with u = v = NA for a snapshot without tips)
fn tips_hist(obj: &RObj, n: usize) -> Vec<Vec<Vec<[f64; 2]>>> {
    let mut out = vec![Vec::new(); n];
    let Some(l) = obj.get_exact(TRACKS_NAME) else { return out };
    for (j, e) in l.elements().iter().enumerate().take(n) {
        let Some(v) = e.num() else { continue };
        if v.len() % 3 != 0 {
            continue;
        }
        let m = v.len() / 3;
        let mut snaps: Vec<Vec<[f64; 2]>> = Vec::new();
        for r in 0..m {
            let (k, u, w) = (v[r], v[m + r], v[2 * m + r]);
            if !k.is_finite() || k < 0.0 {
                continue;
            }
            let k = k as usize;
            if snaps.len() <= k {
                snaps.resize(k + 1, Vec::new());
            }
            if u.is_finite() && w.is_finite() {
                snaps[k].push([u, w]);
            }
        }
        out[j] = snaps;
    }
    out
}

/// node addresses (in the parsed object) of the per-member data of a MemChain
#[derive(Clone, Debug, Default)]
pub struct ChainNodes {
    pub phi: usize,
    pub phi_dim: Option<usize>,
    pub c0: Option<usize>,
    pub target: Option<usize>,
    pub target_dim: Option<usize>,
    /// rows of $target: count and the rows of Area / Volume
    pub target_rows: (usize, usize, usize),
    /// row of Curv in $target, if present
    pub target_curv: Option<usize>,
    /// $target or $C0 carry names / column names (would no longer fit): no insertion
    pub named: bool,
}

#[derive(Clone, Debug)]
pub struct MinData {
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub w: Vec<f64>,
    /// gi11, gi12, gi22, dA of the SEN reference per grid point (None: computed from ARef)
    pub refs: Option<[Vec<f64>; 4]>,
    /// Sobolev weights per coefficient row (None: power 1)
    pub wf: Option<Vec<f64>>,
    pub kind: String,
}

fn min_data(obj: &RObj, k: usize) -> Option<MinData> {
    if !obj.inherits(&["MemChain"]) {
        return None;
    }
    let g = obj.get_exact("grid")?;
    let u = g.get_exact("U")?.num()?;
    let v = g.get_exact("V")?.num()?;
    // MemRBC.CUDA integrates on WGrid with wp = 4 pi / n / sin(U) (.ch_integ), on RGrid with wx x wy = w
    let kind0 = g.get_exact("type").map(|x| x.strings().join("")).unwrap_or_default();
    let w = if kind0 == "WGrid" { g.get_exact("wp").or_else(|| g.get_exact("w")) } else { g.get_exact("w") }?.num()?;
    let n = u.len();
    if v.len() != n || w.len() != n || n == 0 {
        return None;
    }
    let refs = obj.get_exact("ref").and_then(|r| {
        let f = |nm: &str| r.get_exact(nm).and_then(|x| x.num()).filter(|x| x.len() == n);
        Some([f("gi11")?, f("gi12")?, f("gi22")?, f("dA")?])
    });
    let wf = obj.path(&["basis", "wf"]).and_then(|x| x.num()).filter(|x| x.len() == k && x.iter().all(|v| v.is_finite() && *v > 0.0));
    let kind = g.get_exact("type").map(|x| x.strings().join("")).unwrap_or_else(|| "grid".into());
    Some(MinData { u, v, w, refs, wf, kind })
}

#[derive(Clone, Debug)]
pub struct StoredGrid {
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub faces: Vec<[u32; 3]>,
    pub kind: String,
}

fn stored_grid(obj: &RObj) -> Option<StoredGrid> {
    let g = obj.get_exact("grid").or_else(|| obj.get_exact("grd"))?;
    let u = g.get_exact("U")?.num()?;
    let v = g.get_exact("V")?.num()?;
    let n = u.len();
    // MemChain: $grid$faces; MemRBC 0.7.0: the rgl mesh $grd$Obj$it (vertices $Obj$vb in grid order, checked;
    // only the connectivity is used)
    let f = match g.get_exact("faces") {
        Some(f) => f,
        None => {
            let o = g.get_exact("Obj")?;
            let vb = o.get_exact("vb")?.num()?;
            if vb.len() != 4 * n || v.len() != n {
                return None;
            }
            let ok = (0..n).all(|i| {
                let (su, cu) = u[i].sin_cos();
                let (sv, cv) = v[i].sin_cos();
                let p = [vb[4 * i], vb[4 * i + 1], vb[4 * i + 2]];
                let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt().max(1e-300);
                // MemRBC 0.7.0 meshes may use the azimuth turned by pi (-x, -y, z)
                let d = (p[2] * cu + (p[0] * cv + p[1] * sv).abs() * su) / r;
                d > 0.999
            });
            if !ok {
                return None;
            }
            o.get_exact("it")?
        }
    };
    let fv = f.num()?;
    let d = f.dim()?;
    if u.len() != v.len() || u.is_empty() || d.len() != 2 || d[0] != 3 {
        return None;
    }
    let mut faces = Vec::with_capacity(d[1]);
    for c in fv.chunks(3) {
        let t = [c[0] as i64 - 1, c[1] as i64 - 1, c[2] as i64 - 1];
        if t.iter().any(|&i| i < 0 || i as usize >= n) {
            return None;
        }
        faces.push([t[0] as u32, t[1] as u32, t[2] as u32]);
    }
    let kind = g.get_exact("type").or_else(|| g.get_exact("GridType")).map(|x| x.strings().join("")).unwrap_or_else(|| "grid".into());
    Some(StoredGrid { u, v, faces, kind })
}

impl ShapeSet {
    /// parameters of the energy models: Ka = mu = 0 without SEN reference (Ws and its gradient vanish)
    pub fn model_par(&self) -> Params {
        let mut p = self.par.clone();
        if !self.sen {
            p.ka = 0.0;
            p.mu = 0.0;
        }
        p
    }
    pub fn coef(&self, j: usize) -> &[f64] {
        &self.phi[j * 3 * self.k..(j + 1) * 3 * self.k]
    }
}

fn num_opt(o: Option<RObj>) -> Option<Vec<f64>> {
    o.and_then(|x| x.num())
}

fn int_opt(o: Option<RObj>) -> Option<usize> {
    o.and_then(|x| x.num1()).filter(|x| x.is_finite()).map(|x| x as usize)
}

fn truthy(o: Option<RObj>) -> bool {
    o.and_then(|x| x.num1()).map_or(false, |x| x != 0.0 && !x.is_nan())
}

/// matrix rows/cols of a numeric R object (vector -> n x 1)
fn mat(o: &RObj) -> Option<(Vec<f64>, usize, usize)> {
    let v = o.num()?;
    match o.dim() {
        Some(d) if d.len() == 2 => Some((v, d[0], d[1])),
        _ => {
            let n = v.len();
            Some((v, n, 1))
        }
    }
}

pub fn shapes_from_object(obj: &RObj, obj_name: Option<String>) -> Res<ShapeSet> {
    let mut info = Info { class: obj.class().join("/"), obj_name, ..Default::default() };
    if info.class.is_empty() {
        info.class = obj.type_name().to_string();
    }
    let mut par = Params::default();
    let mut par_nodes: Vec<(String, usize)> = Vec::new();
    let mut c0: Option<Vec<f64>> = None;
    let mut aref: Option<RObj> = None;
    let mut assumed = Vec::new();
    let phi: Phi;
    let lp: LInfo;
    let main_node: Option<RObj>;
    let mut chain_nodes: Option<ChainNodes> = None;

    if obj.inherits(&["MemChain"]) {
        let ph = obj.get("phi").ok_or("MemChain without $phi")?;
        main_node = Some(ph.clone());
        {
            let addr = |o: &RObj| std::rc::Rc::as_ptr(o) as usize;
            let mut cn = ChainNodes { phi: addr(&ph), phi_dim: ph.attr("dim").map(addr), ..Default::default() };
            if let Some(c) = obj.get_exact("C0") {
                cn.c0 = Some(addr(&c));
                cn.named |= c.attr("names").is_some();
            }
            if let Some(t) = obj.get_exact("target") {
                cn.target = Some(addr(&t));
                cn.target_dim = t.attr("dim").map(addr);
                let d0 = t.dim().map(|d| d[0]).unwrap_or(2);
                let dn = t.attr("dimnames").map(|dn| dn.elements()).unwrap_or_default();
                let rn: Vec<String> = dn.first().map(|r| r.strings()).unwrap_or_default();
                let ia = rn.iter().position(|x| x == "Area").unwrap_or(0);
                let iv = rn.iter().position(|x| x == "Volume").unwrap_or(1);
                cn.target_rows = (d0, ia, iv);
                cn.target_curv = rn.iter().position(|x| x == "Curv" || x == "C");
                cn.named |= dn.get(1).map_or(false, |c| !c.is_null()) || t.attr("names").is_some();
            }
            chain_nodes = Some(cn);
        }
        let v = ph.num().ok_or("MemChain $phi is not numeric")?;
        let k = int_opt(obj.path(&["basis", "Ai"])).ok_or("MemChain without $basis$Ai")?;
        let l = int_opt(obj.path(&["basis", "L"])).ok_or("MemChain without $basis$L")?;
        let n = v.len() / (3 * k).max(1);
        phi = Phi { data: v, k, n };
        lp = LInfo { l, l0: false, pointsym: truthy(obj.path(&["basis", "pointsym"])) };
        if let Some(p) = obj.get("par") {
            for (nm, val) in p.names().iter().zip(p.elements()) {
                if let (Some(slot), Some(x)) = (par.get_mut(nm), val.num1()) {
                    *slot = x;
                    par_nodes.push((nm.to_string(), std::rc::Rc::as_ptr(&val) as usize));
                }
            }
        }
        c0 = num_opt(obj.get("C0"));
        aref = obj.path(&["ref", "ARef"]);
        let gt = obj.path(&["grid", "type"]).map(|x| x.strings().join("")).unwrap_or_else(|| "?".into());
        let gn = int_opt(obj.path(&["grid", "ndof"])).map(|x| x.to_string()).unwrap_or_else(|| "?".into());
        info.grid_stored = Some(format!("{gt}, {gn} points"));
        let nms = obj.names();
        info.results = ["StringTrans", "PRSD", "Newton", "MMC", "MTM", "BiHyperTrans", "Rep", "Saddle", "EstimError", "Modes"]
            .iter()
            .filter(|r| nms.iter().any(|n| n == *r))
            .map(|s| s.to_string())
            .collect();
    } else if obj.inherits(&["MemRBC"]) {
        let st = obj.path(&["StringTrans", "phi"]);
        main_node = match &st {
            Some(sp) => phi_node(sp),
            None => obj.get("A").and_then(|a| phi_node(&a)),
        };
        let pp = if let Some(sp) = st {
            let p = as_phi(&sp)?;
            info.notes.push(format!("0.7.0 string: {} images from $StringTrans$phi", p.n));
            c0 = num_opt(obj.path(&["StringTrans", "C0"]));
            p
        } else {
            as_phi(&obj.get("A").ok_or("MemRBC without $A")?)?
        };
        let lmax = int_opt(obj.path(&["bas", "L_max"]));
        let ps = if truthy(obj.path(&["bas", "Pointsymmetry"])) { Some(true) } else { None };
        lp = infer_l(pp.k, lmax, ps).or_else(|_| infer_l(pp.k, None, None))?;
        if let Some(lm) = lmax {
            if lm != lp.l {
                info.notes.push(format!("bas$L_max = {lm}, coefficients give L = {}", lp.l));
            }
        }
        phi = pp;
        if let Some(p) = obj.get("Params") {
            for (nm, val) in p.names().iter().zip(p.elements()) {
                if nm == "M.C0" || nm == "M.Es" {
                    continue;
                }
                let key = nm.strip_prefix("M.").unwrap_or(nm);
                if let (Some(slot), Some(x)) = (par.get_mut(key), val.num1()) {
                    *slot = x;
                }
            }
        }
        if c0.is_none() {
            c0 = num_opt(obj.path(&["Params", "M.C0"]))
                .or_else(|| obj.get("A").and_then(|a| a.attr("C0").and_then(|c| c.num())).map(|v| vec![v[0]]))
                .or_else(|| num_opt(obj.get("C0")));
        }
        aref = obj.path(&["Ref", "ARef"]).or_else(|| obj.get("ARef"));
        info.grid_stored = Some(match obj.path(&["grd", "GridType"]) {
            Some(gt) => format!("{}, {} points", gt.strings().join(""), obj.path(&["grd", "U"]).map(|u| u.len()).unwrap_or(0)),
            None => "?".into(),
        });
        if let Some(h) = obj.get("history") {
            let hs: Vec<String> = if h.is_list() { h.elements().iter().map(|e| e.strings().join(" ")).collect() } else { h.strings() };
            let hs: Vec<String> = hs.into_iter().filter(|x| !x.trim().is_empty()).collect();
            info.history = hs.iter().rev().take(3).rev().cloned().collect();
        }
    } else if obj.inherits(&["MemRBC_Ens"]) {
        let a = obj.get("Aens_save").ok_or("MemRBC_Ens without saved coefficients ($Aens_save)")?;
        phi = as_phi(&a)?;
        main_node = phi_node(&a);
        lp = infer_l(phi.k, None, None)?;
        c0 = num_opt(obj.get("C0"));
        info.notes.push(format!("ensemble: {} members", phi.n));
    } else {
        phi = as_phi(obj)?;
        main_node = phi_node(obj);
        lp = infer_l(phi.k, None, None)?;
        info.notes.push("plain coefficients (no parameters in the file)".into());
    }

    let k_orig = phi.k;
    let mut k = phi.k;
    let n = phi.n;
    if phi.data.len() < 3 * k * n || n == 0 {
        return Err("coefficient matrix has fewer entries than expected".into());
    }
    let mut data = phi.data;
    data.truncate(3 * k * n);
    if lp.l0 {
        // drop the leading l = 0 row of every coordinate block
        let mut out = Vec::with_capacity(3 * (k - 1) * n);
        for j in 0..n {
            for b in 0..3 {
                let base = j * 3 * k + b * k;
                out.extend_from_slice(&data[base + 1..base + k]);
            }
        }
        data = out;
        k -= 1;
        info.notes.push("leading l = 0 row (translation) removed".into());
    }
    // the coefficient count must fit the basis
    let expect = crate::geom::Basis::new(lp.l, lp.pointsym).ai;
    if expect != k {
        return Err(format!("{k} coefficient rows do not match L = {} (pointsym = {}), expected {expect}", lp.l, lp.pointsym));
    }

    let c0_attr: Option<Vec<f64>> = if obj.inherits(&["MemRBC"]) {
        obj.get("A").and_then(|a| a.attr("C0").and_then(|c| c.num()))
    } else if !obj.inherits(&["MemChain", "MemRBC_Ens"]) {
        obj.attr("C0").and_then(|c| c.num())
    } else {
        None
    };
    if let Some(ca) = &c0_attr {
        if c0.is_none() {
            c0 = Some(ca.clone());
        }
        info.notes.push(format!("attr(A, \"C0\") = {}", ca.iter().map(|x| crate::rser::fmt_g(*x)).collect::<Vec<_>>().join(" ")));
    }
    let c0 = match c0 {
        Some(v) if !v.is_empty() => v,
        _ => {
            assumed.push("C0 = 0".into());
            vec![0.0]
        }
    };
    let mut c0: Vec<f64> = (0..n).map(|j| c0[j % c0.len()]).collect();

    // coefficient snapshots in $LA (list of [K, 3] matrices, e.g. from MMC / MALA runs); NULL / other entries skipped
    let mut la_label: Vec<String> = Vec::new();
    let mut la_member: Vec<Option<(usize, f64)>> = Vec::new();
    // where each shape's coefficients sit in the file (node address, first element), for writing back
    let mut src_nodes: Vec<Option<(usize, usize)>> = (0..n).map(|j| main_node.as_ref().map(|m| (std::rc::Rc::as_ptr(m) as usize, j * 3 * k_orig))).collect();
    if let Some(la) = obj.get_exact("LA") {
        for (i, e) in la.elements().iter().enumerate() {
            let Some(v) = e.num() else { continue };
            if v.len() != 3 * k_orig {
                continue;
            }
            for b in 0..3 {
                let base = b * k_orig + if lp.l0 { 1 } else { 0 };
                data.extend_from_slice(&v[base..base + k]);
            }
            c0.push(e.attr("C0").and_then(|c| c.num1()).filter(|x| x.is_finite()).unwrap_or(c0[0]));
            la_label.push(format!("$LA[[{}]]", i + 1));
            la_member.push(None);
            src_nodes.push(Some((std::rc::Rc::as_ptr(e) as usize, 0)));
        }
        let skipped = la.len() - la_label.len();
        info.notes.push(format!("$LA: {} coefficient snapshots{} (Shift+Left/Right)", la_label.len(), if skipped > 0 { format!(", {skipped} empty / other entries skipped") } else { String::new() }));
    }
    // trajectory snapshots of MemRBC.CUDA / the viewer in $LCh: list(phi [3 Ai x N], C0, app, step, ...) per entry;
    // every member of every snapshot becomes a snapshot shape (at most MAX_LCH_SHAPES)
    if let Some(lch) = obj.get_exact("LCh") {
        const MAX_LCH_SHAPES: usize = 20000;
        let (mut nsnap, mut nshape, mut cut) = (0, 0, false);
        for (i, e) in lch.elements().iter().enumerate() {
            let Some(phi) = e.get_exact("phi") else { continue };
            let Some(v) = phi.num() else { continue };
            let blk = 3 * k_orig;
            if v.is_empty() || v.len() % blk != 0 {
                continue;
            }
            let ncol = v.len() / blk;
            let cv = e.get_exact("C0").and_then(|c| c.num()).unwrap_or_default();
            let app = e.get_exact("app").map(|a| a.strings().join(" ")).unwrap_or_default();
            let stepv = e.get_exact("step").and_then(|x| x.num1());
            let step = stepv.map(|x| format!(" step {x}")).unwrap_or_default();
            nsnap += 1;
            for col in 0..ncol {
                if nshape >= MAX_LCH_SHAPES {
                    cut = true;
                    break;
                }
                for b in 0..3 {
                    let base = col * blk + b * k_orig + if lp.l0 { 1 } else { 0 };
                    data.extend_from_slice(&v[base..base + k]);
                }
                c0.push(cv.get(col).copied().filter(|x| x.is_finite()).unwrap_or(c0[col.min(n - 1)]));
                la_label.push(format!("$LCh[[{}]] member {}{}", i + 1, col + 1, if app.is_empty() { step.clone() } else { format!(" ({app}{step})") }));
                la_member.push(Some((col, stepv.unwrap_or(i as f64))));
                src_nodes.push(Some((std::rc::Rc::as_ptr(&phi) as usize, col * blk)));
                nshape += 1;
            }
        }
        if nsnap > 0 {
            info.notes.push(format!("$LCh: {nsnap} trajectory snapshots, {nshape} shapes (Shift+Left/Right){}", if cut { format!(", only the first {MAX_LCH_SHAPES} shapes") } else { String::new() }));
        }
    }
    let n_la = la_label.len();
    // $Langevin: E per member over the recorded samples (sample$E [rows, N], after par$burnin every par$sample_every)
    let langevin_rec = obj.get_exact("Langevin").and_then(|l| {
        let e = l.path(&["sample", "E"])?;
        let v = e.num()?;
        let d = e.dim().unwrap_or_else(|| vec![v.len(), 1]);
        let (r, nc) = (d[0], d.get(1).copied().unwrap_or(1));
        if r == 0 || r * nc != v.len() {
            return None;
        }
        let num = |p: &[&str]| l.path(p).and_then(|x| x.num1());
        let burnin = num(&["par", "burnin"]).unwrap_or(0.0).max(0.0);
        let se = num(&["par", "sample_every"]).unwrap_or(1.0).max(1.0);
        Some(LangevinRec {
            e: (0..nc).map(|j| v[j * r..(j + 1) * r].to_vec()).collect(),
            burnin,
            sample_every: se,
            steps: num(&["steps"]).unwrap_or(burnin + r as f64 * se),
            mala: l.path(&["par", "method"]).map_or(true, |m| m.strings().join("") != "ULA"),
            acc: l.get_exact("acc_rate").and_then(|x| x.num()).unwrap_or_default(),
            dt: l.get_exact("dt").and_then(|x| x.num()).unwrap_or_default(),
        })
    });

    let aref = match aref.as_ref().and_then(mat) {
        Some((v, mut nr, nc)) if nc >= 3 => {
            let mut off = 0;
            if nr > 3 && infer_l(nr, None, None).map(|x| x.l0).unwrap_or(false) {
                off = 1;
                nr -= 1;
            }
            if nr >= 3 {
                let rows = nr + off;
                let mut a = [[0.0; 3]; 3];
                for (r, ar) in a.iter_mut().enumerate() {
                    for (c, x) in ar.iter_mut().enumerate() {
                        *x = v[c * rows + r + off];
                    }
                }
                a
            } else {
                assumed.push("standard ellipsoid SEN reference".into());
                aref_standard()
            }
        }
        _ => {
            assumed.push("standard ellipsoid SEN reference".into());
            aref_standard()
        }
    };
    if !obj.inherits(&["MemChain", "MemRBC"]) {
        assumed.push("parameters model_params()".into());
    }
    let sp_grid = stored_grid(obj);
    let mut targets: Vec<Option<[f64; 2]>> = vec![None; n + n_la];
    let ctargets: Vec<Option<f64>> = vec![None; n + n_la];
    if obj.inherits(&["MemChain"]) {
        if let Some(t) = obj.get_exact("target") {
            if let (Some(tv), Some(d)) = (t.num(), t.dim()) {
                if d.len() == 2 && d[1] == n && d[0] >= 2 {
                    // row names Area / Volume if present, else rows 1, 2
                    let rn: Vec<String> = t.attr("dimnames").map(|dn| dn.elements().first().map(|r| r.strings()).unwrap_or_default()).unwrap_or_default();
                    let ia = rn.iter().position(|x| x == "Area").unwrap_or(0);
                    let iv = rn.iter().position(|x| x == "Volume").unwrap_or(1);
                    for j in 0..n {
                        targets[j] = Some([tv[j * d[0] + ia], tv[j * d[0] + iv]]);
                    }
                }
            }
        }
    }
    let mut min_data = min_data(obj, k);
    let mut conv: Option<Conv> = None;
    if obj.inherits(&["MemRBC"]) && !obj.inherits(&["MemChain"]) {
        if let Some(md) = min_data_memrbc(obj, k) {
            let g = obj.get_exact("grd");
            let grid: Vec<(String, Vec<f64>)> = ["U", "V", "w", "wp", "nu", "nv", "wx", "wy"]
                .iter()
                .filter_map(|nm| g.as_ref().and_then(|g| g.get_exact(nm)).and_then(|x| x.num()).map(|v| (nm.to_string(), v)))
                .collect();
            conv = Some(Conv { grid_type: md.kind.clone(), grid, faces: sp_grid.as_ref().map(|s| s.faces.clone()).unwrap_or_default(), string: obj.path(&["StringTrans", "phi"]).is_some() });
            min_data = Some(md);
            info.notes.push("MemRBC 0.7.0 object read as a chain (as MemRBC.CUDA Chain_from_MemRBC): stored grid, targets $bas$Target; V / W save a MemChain".into());
        }
        // constraint targets: $bas$Target (Area, Volume) for every member, as Chain_from_MemRBC
        if let Some(t) = obj.path(&["bas", "Target"]).and_then(|x| x.num()).filter(|t| t.len() >= 2) {
            for tj in targets.iter_mut().take(n) {
                *tj = Some([t[0], t[1]]);
            }
        }
    }
    let tips_hist = tips_hist(obj, n);
    let inversions: Vec<Option<Vec<f64>>> = match obj.get_exact(INV_NAME) {
        Some(l) if l.elements().len() == n => l.elements().iter().map(|e| e.num().filter(|v| v.len() >= 29)).collect(),
        _ => vec![None; n],
    };
    let tct: Option<f64> = obj.get_exact(TCT_NAME).and_then(|x| x.num()).and_then(|v| v.first().copied()).filter(|x| x.is_finite() && *x >= 0.0);
    let min_time: Vec<Option<f64>> = match obj.get_exact(TIME_NAME).and_then(|x| x.num()) {
        Some(v) if v.len() == n => v.into_iter().map(|x| if x.is_finite() { Some(x.max(0.0)) } else { None }).collect(),
        _ => vec![None; n],
    };
    let min_hist = min_hist(obj, n);
    let string_trans = string_trans(obj, n);
    // a $StringTrans whose images are not the members (e.g. a chain saved with the two ends only): profile only
    if string_trans.is_none() {
        if let Some(x) = obj.path(&["StringTrans", "x"]).and_then(|x| x.num()) {
            if x.len() != n && x.len() >= 2 {
                info.notes.push(format!(
                    "$StringTrans: a string of {} images, but $phi holds only {} members: the images are not in this file (no plot, no continuation); Ctrl+K: new string from the ends",
                    x.len(),
                    n
                ));
            }
        }
    }
    let l0 = lp.l0;
    // MemRBC.CUDA: a chain without $ref has no shear-elastic network energy (Ws = 0)
    let sen = !(obj.inherits(&["MemChain"]) && obj.get_exact("ref").map_or(true, |r| r.is_null()));
    if !sen {
        assumed.retain(|a| a != "standard ellipsoid SEN reference");
        assumed.push("no SEN reference ($ref NULL): Ws = 0 as in MemRBC.CUDA \u{2013} Shift+Ctrl+F inserts the standard one".into());
    }
    Ok(ShapeSet { sen, string_trans, min_time, tct, inversions, conv, min_hist, tips_hist, chain_nodes, src_nodes, k_orig, l0, sp_grid, targets, ctargets, min_data, phi: data, k, l: lp.l, pointsym: lp.pointsym, n, n_la, la_label, la_member, langevin_rec, par_nodes, c0, c0_attr, par, aref, assumed, info })
}

/// for diagnostics: is this object one of the MemRBC classes
pub fn is_memrbc(o: &RObj) -> bool {
    o.inherits(&["MemRBC", "MemChain", "MemRBC_Ens"]) || matches!(o.val, RVal::Real(_))
}

/// $Langevin of a file, for the E-over-steps plot (Shift+J) and the trajectory animation
#[derive(Clone, Debug)]
pub struct LangevinRec {
    /// E per member over the samples
    pub e: Vec<Vec<f64>>,
    pub burnin: f64,
    pub sample_every: f64,
    pub steps: f64,
    pub mala: bool,
    pub acc: Vec<f64>,
    pub dt: Vec<f64>,
}

