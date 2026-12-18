//! Exploration of the landscape of minima (`--explore DIR`): from a root minimum along its lowest modes of the
//! constrained Hessian in both directions up to the saddles and down into the next minima (string::mode_search),
//! recursively from every new minimum. The inventory of minima and saddles (with persistent IDs) is kept in DIR
//! and written after every task, so that the same command continues an interrupted run.
//!
//! Files in DIR:
//! * `setting.txt`   the setting key and what it is made of (C0, A, V, moduli, reference, L, grid, weights), the
//!                   source file and member of the root, the options of the first run
//! * `minima.csv`    one row per minimum (serial, ID, energies, shape measures, lowest eigenvalues, depth, found from)
//! * `saddles.csv`   one row per saddle (serial, ID, the two minima it joins, energy, barriers, the mode it was found
//!                   on: number, eigenvalue at the parent minimum, normal part, direction; mu, |Gp|)
//! * `tasks.csv`     one row per finished task (minimum, mode): done / skipped and why
//! * `minima.coef`, `saddles.coef`  the coefficients (ID, then 3 Ai numbers, full precision), for the restart
//! * `minima.qs2`, `saddles.qs2`    all minima / saddles as chains (members in serial order) for the viewer
//! * `explore.log`   the log
//! * `STOP`          created by the user: the run ends after the current task
//!
//! IDs: `M-<setting>-<shape>` / `S-<setting>-<shape>`, 8 hex digits each. The setting key hashes everything that
//! defines the energy landscape exactly (C0, Area / Volume targets, moduli and all energy parameters, ARef, L,
//! the energy grid and the Sobolev weights). The shape key hashes a canonical form of the representative found
//! first (rotated to the principal axes of its l = 1 coefficients, mirror images included, rounded to 5
//! significant digits); it names the shape but is not used for matching: a new shape is the same as a known one
//! when the energies agree (relative 1e-7) and the W distance after the best rotation (or of the mirror image) is
//! below `match_rel` |a|_W.

use crate::minimize::MinModel;
use crate::string::{self, SearchOpts};
use crate::Doc;
use std::io::Write;
use std::path::{Path, PathBuf};

/// settings of an exploration
#[derive(Clone, Debug)]
pub struct ExploreOpts {
    /// modes followed from every minimum (1-based)
    pub modes: Vec<usize>,
    /// largest depth (saddle steps from the root) of a minimum that is expanded
    pub max_depth: usize,
    /// energy window above the root (kT): minima above it are recorded, not expanded
    pub ewin_kt: f64,
    /// at most this many minima
    pub max_minima: usize,
    /// smallest normal part of a followed mode (tangential / material modes are skipped)
    pub min_normal: f64,
    /// relative W distance below which two shapes are the same
    pub match_rel: f64,
    pub search: SearchOpts,
}

impl Default for ExploreOpts {
    fn default() -> Self {
        ExploreOpts { modes: vec![1, 2, 3, 4], max_depth: 3, ewin_kt: 50.0, max_minima: 200, min_normal: 0.3, match_rel: 1e-3, search: SearchOpts::default() }
    }
}

#[derive(Clone, Debug)]
pub struct Minimum {
    pub serial: usize,
    pub id: String,
    pub a: Vec<f64>,
    pub e: f64,
    pub area: f64,
    pub volume: f64,
    pub curv: f64,
    pub v_red: f64,
    pub nsp: i64,
    /// the two lowest eigenvalues of the constrained Hessian (a minimum: both > 0)
    pub mu: [f64; 2],
    pub gp: f64,
    pub depth: usize,
    /// serial of the saddle it was first reached through (0: the root)
    pub via_saddle: usize,
    pub is_min: bool,
}

#[derive(Clone, Debug)]
pub struct Saddle {
    pub serial: usize,
    pub id: String,
    pub a: Vec<f64>,
    pub e: f64,
    /// the minimum it was found from, and the one on the other side (0: none reached; equal: a loop)
    pub min_a: usize,
    pub min_b: usize,
    /// the mode it was found on: number at the parent minimum, its eigenvalue there, its normal part, direction
    pub mode: usize,
    pub mode_mu: f64,
    pub mode_normal: f64,
    pub sign: f64,
    /// eigenvalue of the followed mode at the saddle and |Gp| there
    pub mu: f64,
    pub gp: f64,
    pub task: usize,
}

#[derive(Clone, Debug)]
pub struct TaskRow {
    pub serial: usize,
    pub minimum: usize,
    pub mode: usize,
    pub status: String,
    pub seconds: f64,
}

/// the inventory of an exploration (in memory; files in `dir`)
pub struct Inventory {
    pub dir: PathBuf,
    pub setting: String,
    pub minima: Vec<Minimum>,
    pub saddles: Vec<Saddle>,
    pub tasks: Vec<TaskRow>,
}

fn fnv(bytes: impl Iterator<Item = u8>) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

fn fnv_f64(v: &[f64]) -> u64 {
    fnv(v.iter().flat_map(|x| x.to_bits().to_le_bytes()))
}

/// the setting key: C0, targets, all energy parameters, ARef, L, energy grid and Sobolev weights
pub fn setting_key(d: &Doc, mm: &MinModel, c0: f64, t: [f64; 2]) -> (String, String) {
    let s = d.set.as_ref().unwrap();
    let mut v: Vec<f64> = vec![c0, t[0], t[1], s.l as f64, s.pointsym as u8 as f64];
    v.extend_from_slice(&s.par.values());
    for r in &s.aref {
        v.extend_from_slice(r);
    }
    v.extend_from_slice(&mm.model.grid.u);
    v.extend_from_slice(&mm.model.grid.v);
    v.extend_from_slice(&mm.model.grid.w);
    v.extend_from_slice(&mm.wf);
    let key = format!("{:08x}", (fnv_f64(&v) >> 32) as u32);
    let desc = format!(
        "C0 {}\nArea {}\nVolume {}\nL {}{}\nparameters {}\nARef {:?}\nenergy grid {} ({} points)\nweights {}",
        c0,
        t[0],
        t[1],
        s.l,
        if s.pointsym { " (point-symmetric)" } else { "" },
        crate::geom::Params::NAMES.iter().zip(s.par.values().iter()).map(|(n, x)| format!("{n}={x}")).collect::<Vec<_>>().join(" "),
        s.aref,
        mm.info,
        mm.model.grid.u.len(),
        d.weights_label()
    );
    (key, desc)
}

/// the shape key: canonical orientation (principal axes of the l = 1 block; improper allowed, so mirror images
/// share it), coefficients rounded to 5 significant digits
pub fn shape_key(a: &[f64], ai: usize) -> String {
    // l = 1 block: rows 0..3 of every coordinate column
    let col = |c: usize, r: usize| a[c * ai + r];
    let mut cov = [[0.0f64; 3]; 3];
    for p in 0..3 {
        for q in 0..3 {
            cov[p][q] = (0..3.min(ai)).map(|r| col(p, r) * col(q, r)).sum();
        }
    }
    let m4 = [[cov[0][0], cov[0][1], cov[0][2], 0.0], [cov[1][0], cov[1][1], cov[1][2], 0.0], [cov[2][0], cov[2][1], cov[2][2], 0.0], [0.0, 0.0, 0.0, -1.0]];
    let (vals, vecs) = crate::minimize::sym_eig_dense(&m4.iter().map(|r| r.to_vec()).collect::<Vec<_>>());
    // the three eigenvectors of the 3 x 3 block (skip the dummy -1), largest first
    let mut axes: Vec<(f64, [f64; 3])> = vals.iter().zip(&vecs).filter(|(_, v)| v[3].abs() < 0.5).map(|(&l, v)| (l, [v[0], v[1], v[2]])).collect();
    axes.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap_or(std::cmp::Ordering::Equal));
    let n = a.len() / 3;
    let mut out = vec![0.0; a.len()];
    for (k, (_, e)) in axes.iter().enumerate().take(3) {
        let mut colv: Vec<f64> = (0..n).map(|r| e[0] * a[r] + e[1] * a[n + r] + e[2] * a[2 * n + r]).collect();
        // sign: the largest coefficient positive
        let big = colv.iter().copied().fold(0.0f64, |m, x| if x.abs() > m.abs() { x } else { m });
        if big < 0.0 {
            colv.iter_mut().for_each(|x| *x = -*x);
        }
        out[k * n..(k + 1) * n].copy_from_slice(&colv);
    }
    let scale = out.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
    let rounded: Vec<f64> = out.iter().map(|x| ((x / scale) * 1e5).round() / 1e5).collect();
    format!("{:08x}", (fnv_f64(&rounded) >> 32) as u32)
}

/// W distance between two shapes after the best rotation, also of the mirror image of `b`; (distance, mirrored)
pub fn shape_distance(mm: &MinModel, a: &[f64], b: &[f64]) -> (f64, bool) {
    let dist = |q: &[f64]| {
        let r = string::best_rotation(mm, a, q);
        let qr = string::rotate(q, &r, mm.ai);
        mm.nw(&qr.iter().zip(a).map(|(x, y)| x - y).collect::<Vec<f64>>())
    };
    let d0 = dist(b);
    let mut m = b.to_vec();
    for x in m.iter_mut().take(mm.ai) {
        *x = -*x;
    }
    let d1 = dist(&m);
    if d1 < d0 {
        (d1, true)
    } else {
        (d0, false)
    }
}

impl Inventory {
    fn path(&self, f: &str) -> PathBuf {
        self.dir.join(f)
    }

    /// the known minimum (serial) equal to `a` with energy `e`, if any
    pub fn find_minimum(&self, mm: &MinModel, a: &[f64], e: f64, rel: f64) -> Option<usize> {
        let na = mm.nw(a);
        self.minima.iter().filter(|m| (m.e - e).abs() <= 1e-7 * e.abs().max(1.0)).find(|m| shape_distance(mm, &m.a, a).0 < rel * na).map(|m| m.serial)
    }

    pub fn find_saddle(&self, mm: &MinModel, a: &[f64], e: f64, rel: f64) -> Option<usize> {
        let na = mm.nw(a);
        self.saddles.iter().filter(|s| (s.e - e).abs() <= 1e-7 * e.abs().max(1.0)).find(|s| shape_distance(mm, &s.a, a).0 < rel * na).map(|s| s.serial)
    }

    /// write all files (each to a temporary file, then renamed: an interruption never leaves a broken file)
    pub fn save(&self, kt: f64, es: f64) -> std::io::Result<()> {
        let e_root = self.minima.first().map_or(0.0, |m| m.e);
        let write = |name: &str, text: String| -> std::io::Result<()> {
            let p = self.path(name);
            let tmp = p.with_extension("tmp");
            std::fs::write(&tmp, text)?;
            std::fs::rename(&tmp, &p)
        };
        let nb = |m: usize| -> String {
            let mut v: Vec<usize> = self.saddles.iter().filter_map(|s| if s.min_a == m && s.min_b > 0 { Some(s.min_b) } else if s.min_b == m { Some(s.min_a) } else { None }).collect();
            v.sort_unstable();
            v.dedup();
            v.iter().map(|k| format!("M{k:04}")).collect::<Vec<_>>().join(" ")
        };
        let mut t = String::from("serial,id,E_aJ,E_Es,dE_root_kT,Area,Volume,C,v,Nsp,mu1,mu2,Gp,is_minimum,depth,via_saddle,neighbours\n");
        for m in &self.minima {
            t += &format!(
                "M{:04},{},{:.12e},{:.12e},{:.4},{:.10},{:.10},{:.10},{:.8},{},{:.6e},{:.6e},{:.3e},{},{},{},{}\n",
                m.serial,
                m.id,
                m.e,
                m.e / es,
                (m.e - e_root) / kt,
                m.area,
                m.volume,
                m.curv,
                m.v_red,
                m.nsp,
                m.mu[0],
                m.mu[1],
                m.gp,
                m.is_min as u8,
                m.depth,
                if m.via_saddle > 0 { format!("S{:04}", m.via_saddle) } else { "root".into() },
                nb(m.serial)
            );
        }
        write("minima.csv", t)?;
        let mut t = String::from("serial,id,min_a,min_b,E_aJ,barrier_a_aJ,barrier_a_kT,barrier_b_aJ,barrier_b_kT,mode,mode_mu,mode_normal,direction,mu,Gp,task\n");
        let em = |k: usize| self.minima.iter().find(|m| m.serial == k).map(|m| m.e);
        for s in &self.saddles {
            let (ba, bb) = (em(s.min_a).map(|x| s.e - x), if s.min_b > 0 { em(s.min_b).map(|x| s.e - x) } else { None });
            let f = |x: Option<f64>, d: f64| x.map_or("NA".to_string(), |v| format!("{:.6e}", v / d));
            t += &format!(
                "S{:04},{},M{:04},{},{:.12e},{},{},{},{},{},{:.6e},{:.3},{},{:.6e},{:.3e},{}\n",
                s.serial,
                s.id,
                s.min_a,
                if s.min_b > 0 { format!("M{:04}", s.min_b) } else { "NA".into() },
                s.e,
                f(ba, 1.0),
                f(ba, kt),
                f(bb, 1.0),
                f(bb, kt),
                s.mode,
                s.mode_mu,
                s.mode_normal,
                if s.sign > 0.0 { "+" } else { "-" },
                s.mu,
                s.gp,
                s.task
            );
        }
        write("saddles.csv", t)?;
        let mut t = String::from("serial,minimum,mode,status,seconds\n");
        for k in &self.tasks {
            t += &format!("{},M{:04},{},{},{:.1}\n", k.serial, k.minimum, k.mode, k.status.replace(',', ";"), k.seconds);
        }
        write("tasks.csv", t)?;
        let coef = |list: Vec<(String, &Vec<f64>)>| -> String {
            let mut t = String::new();
            for (id, a) in list {
                t += &id;
                for x in a.iter() {
                    t += &format!("\t{:e}", x);
                }
                t.push('\n');
            }
            t
        };
        write("minima.coef", coef(self.minima.iter().map(|m| (format!("M{:04}", m.serial), &m.a)).collect()))?;
        write("saddles.coef", coef(self.saddles.iter().map(|s| (format!("S{:04}", s.serial), &s.a)).collect()))?;
        Ok(())
    }

    /// read an inventory written by [Inventory::save]
    pub fn load(dir: &Path, setting: &str) -> Result<Inventory, String> {
        let rd = |f: &str| std::fs::read_to_string(dir.join(f)).map_err(|e| format!("{}: {e}", dir.join(f).display()));
        let coefs = |f: &str| -> Result<std::collections::HashMap<String, Vec<f64>>, String> {
            let mut m = std::collections::HashMap::new();
            for l in rd(f)?.lines() {
                let mut it = l.split('\t');
                let id = it.next().unwrap_or("").to_string();
                let v: Vec<f64> = it.map(|x| x.parse::<f64>().map_err(|_| format!("{f}: bad number"))).collect::<Result<_, _>>()?;
                m.insert(id, v);
            }
            Ok(m)
        };
        let mc = coefs("minima.coef")?;
        let sc = coefs("saddles.coef")?;
        let num = |x: &str| x.parse::<f64>().unwrap_or(f64::NAN);
        let ser = |x: &str| x.trim_start_matches(['M', 'S']).parse::<usize>().unwrap_or(0);
        let mut inv = Inventory { dir: dir.to_path_buf(), setting: setting.to_string(), minima: Vec::new(), saddles: Vec::new(), tasks: Vec::new() };
        for l in rd("minima.csv")?.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            if f.len() < 16 {
                continue;
            }
            let a = mc.get(f[0]).cloned().ok_or(format!("minima.coef: no coefficients of {}", f[0]))?;
            inv.minima.push(Minimum {
                serial: ser(f[0]),
                id: f[1].to_string(),
                a,
                e: num(f[2]),
                area: num(f[5]),
                volume: num(f[6]),
                curv: num(f[7]),
                v_red: num(f[8]),
                nsp: f[9].parse().unwrap_or(-1),
                mu: [num(f[10]), num(f[11])],
                gp: num(f[12]),
                is_min: f[13] == "1",
                depth: f[14].parse().unwrap_or(0),
                via_saddle: if f[15] == "root" { 0 } else { ser(f[15]) },
            });
        }
        for l in rd("saddles.csv")?.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            if f.len() < 16 {
                continue;
            }
            let a = sc.get(f[0]).cloned().ok_or(format!("saddles.coef: no coefficients of {}", f[0]))?;
            inv.saddles.push(Saddle {
                serial: ser(f[0]),
                id: f[1].to_string(),
                a,
                min_a: ser(f[2]),
                min_b: if f[3] == "NA" { 0 } else { ser(f[3]) },
                e: num(f[4]),
                mode: f[9].parse().unwrap_or(0),
                mode_mu: num(f[10]),
                mode_normal: num(f[11]),
                sign: if f[12] == "-" { -1.0 } else { 1.0 },
                mu: num(f[13]),
                gp: num(f[14]),
                task: f[15].parse().unwrap_or(0),
            });
        }
        for l in rd("tasks.csv")?.lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect();
            if f.len() < 5 {
                continue;
            }
            inv.tasks.push(TaskRow { serial: f[0].parse().unwrap_or(0), minimum: ser(f[1]), mode: f[2].parse().unwrap_or(0), status: f[3].to_string(), seconds: num(f[4]) });
        }
        Ok(inv)
    }
}

/// a working document with member 0 = `a` (fresh sessions, the root's C0 and targets)
fn work_doc(base: &Doc, a: &[f64]) -> Result<Doc, String> {
    let d = base.keep(&[0], "")?;
    d.set_coef(0, Some(a.to_vec()));
    Ok(d)
}

/// normal part of the displacement of the coefficient vector `v` on member 0 of `d` (display mesh)
fn normal_part(d: &Doc, v: &[f64]) -> f64 {
    let (Some(dx), Some(v0)) = (d.mode_field(v), d.view(0)) else { return f64::NAN };
    let (mut sn, mut st) = (0.0f64, 0.0f64);
    for (p, nn) in dx.iter().zip(&v0.normals) {
        let dn = (p[0] * nn[0] + p[1] * nn[1] + p[2] * nn[2]) as f64;
        sn += dn * dn;
        st += (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) as f64;
    }
    sn / st.max(1e-300)
}

/// the summary of a minimum at coefficients `a` (energy, shape measures, the two lowest eigenvalues)
fn describe_minimum(base: &Doc, mm: &MinModel, a: &[f64], c0: f64) -> Result<(crate::geom::Energy, [f64; 2], f64, i64), String> {
    let d = work_doc(base, a)?;
    let e = mm.energy_only(a, c0);
    let ev = mm.evaluate_norms(a, c0);
    let modes = d.low_modes(0, 2, 40, &|_, _| {}, &|| false)?;
    let mu = [modes.first().map_or(f64::NAN, |m| m.mu), modes.get(1).map_or(f64::NAN, |m| m.mu)];
    let nsp = d.spicules(0).map_or(-1, |s| s.n as i64);
    Ok((e, mu, ev.1.gp, nsp))
}

/// run (or continue) an exploration from member `root` of `doc` into `dir`; `log` gets every line of the log,
/// `stop` ends the run after the current task. Returns a summary.
pub fn run(doc: &Doc, root: usize, dir: &Path, o: &ExploreOpts, log: &dyn Fn(&str), stop: &(dyn Fn() -> bool + Sync)) -> Result<String, String> {
    let mm_arc = doc.min_model().ok_or("no minimisation model")?;
    let mm = &*mm_arc;
    let s = doc.set.as_ref().map_err(|e| e.clone())?;
    let kt = string::kt_aj();
    let c0 = doc.c0(root);
    let a_root0 = doc.coef(root).ok_or("no coefficients")?.to_vec();
    let e_root0 = mm.energy_only(&a_root0, c0);
    let t = doc.target(root).unwrap_or([e_root0.area, e_root0.volume]);
    let (setting, sdesc) = setting_key(doc, mm, c0, t);
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let logf = std::sync::Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(dir.join("explore.log")).map_err(|e| e.to_string())?);
    let say = |m: &str| {
        log(m);
        let _ = writeln!(logf.lock().unwrap(), "{m}");
    };
    say("EXPERIMENTAL tool (--explore): the inventory is not validated; counts are lower bounds of what exists");
    let stopfile = dir.join("STOP");
    if stopfile.exists() {
        let _ = std::fs::remove_file(&stopfile);
        say("(an old STOP file was removed)");
    }
    let base = doc.keep(&[root], "explore")?;
    let stopped = || stop() || stopfile.exists();
    // continue or start
    let mut inv = if dir.join("setting.txt").exists() {
        let st = std::fs::read_to_string(dir.join("setting.txt")).map_err(|e| e.to_string())?;
        let key = st.lines().next().unwrap_or("").trim_start_matches("setting ").trim().to_string();
        if key != setting {
            return Err(format!("{} belongs to another setting ({key}; this file and member give {setting}): C0, targets, moduli, reference, L, grid or weights differ", dir.display()));
        }
        let inv = Inventory::load(dir, &setting)?;
        say(&format!("continuing the exploration in {}: {} minima, {} saddles, {} tasks done", dir.display(), inv.minima.len(), inv.saddles.len(), inv.tasks.len()));
        inv
    } else {
        // a new exploration: the root, minimised first when needed
        let mut a = a_root0.clone();
        let gp0 = mm.evaluate_norms(&a, c0).1.gp;
        if gp0 > 1e-6 {
            say(&format!("the root has |Gp| {gp0:.2e}: minimising it first (S, N)"));
            let mut ses = crate::minimize::Session::new(mm, a.clone(), c0, Some(t), false);
            for _ in 0..200 {
                if ses.converged() || ses.trace.last().map_or(false, |r| r.gpn < 1e-3) {
                    break;
                }
                ses.prsd_bb(mm, &|_| {});
            }
            for _ in 0..10 {
                if ses.converged() {
                    break;
                }
                ses.newton_exact(mm, &|_| {});
            }
            a = ses.a.clone();
        }
        let (e, mu, gp, nsp) = describe_minimum(&base, mm, &a, c0)?;
        let id = format!("M-{setting}-{}", shape_key(&a, mm.ai));
        let inv = Inventory {
            dir: dir.to_path_buf(),
            setting: setting.clone(),
            minima: vec![Minimum { serial: 1, id: id.clone(), a, e: e.e, area: e.area, volume: e.volume, curv: e.curv, v_red: e.v_red, nsp, mu, gp, depth: 0, via_saddle: 0, is_min: mu[0] > -1e-6 * mu[1].abs().max(1e-12) }],
            saddles: Vec::new(),
            tasks: Vec::new(),
        };
        let mut f = std::fs::File::create(dir.join("setting.txt")).map_err(|e| e.to_string())?;
        let _ = writeln!(f, "setting {setting}\n{sdesc}\nroot file {} member {}\nroot {id}\nmodes {:?}, depth {}, window {} kT, max minima {}, normal part >= {}, match {} |a|_W\nstarted {}", doc.name, root + 1, o.modes, o.max_depth, o.ewin_kt, o.max_minima, o.min_normal, o.match_rel, crate::utc_now());
        say(&format!("new exploration in {} (setting {setting}): root M0001 {id}, E/Es {:.10}, mu {:.3e} {:.3e}, |Gp| {gp:.1e}", dir.display(), e.e / s.par.es, mu[0], mu[1]));
        inv.save(kt, s.par.es).map_err(|e| e.to_string())?;
        inv
    };
    let e_root = inv.minima[0].e;
    let ai = mm.ai;
    let mut since_export = 0usize;
    loop {
        if stopped() {
            say("stopped (STOP file or stop request); the same command continues");
            break;
        }
        // next minimum to expand: lowest energy first, within depth and window, with modes not yet done
        let done = |tasks: &[TaskRow], m: usize, k: usize| tasks.iter().any(|t| t.minimum == m && t.mode == k);
        let mut cand: Vec<&Minimum> = inv.minima.iter().filter(|m| m.is_min && m.depth < o.max_depth && (m.e - e_root) / kt <= o.ewin_kt && o.modes.iter().any(|&k| !done(&inv.tasks, m.serial, k))).collect();
        cand.sort_by(|x, y| x.e.partial_cmp(&y.e).unwrap_or(std::cmp::Ordering::Equal));
        let Some(m) = cand.first().map(|m| (*m).clone()) else {
            say("nothing left to explore within the limits");
            break;
        };
        // its modes (Lanczos, deterministic start: the same modes after a restart)
        let wd = work_doc(&base, &m.a)?;
        let kmax = o.modes.iter().copied().max().unwrap_or(1);
        say(&format!("M{:04} (E/Es {:.10}, depth {}): the {} lowest modes", m.serial, m.e / s.par.es, m.depth, kmax.max(2) + 1));
        let modes = wd.low_modes(0, kmax + 1, 90, &|_, _| {}, &|| false)?;
        for &k in &o.modes {
            if done(&inv.tasks, m.serial, k) {
                continue;
            }
            if stopped() || inv.minima.len() >= o.max_minima {
                break;
            }
            let t0 = std::time::Instant::now();
            let tserial = inv.tasks.len() + 1;
            let Some(md) = modes.get(k - 1) else {
                inv.tasks.push(TaskRow { serial: tserial, minimum: m.serial, mode: k, status: "skipped: no such mode".into(), seconds: 0.0 });
                continue;
            };
            let nf = normal_part(&wd, &md.v);
            // degenerate pairs: only the first of the pair
            let degen = k >= 2 && modes.get(k - 2).map_or(false, |p| (p.mu - md.mu).abs() <= 2e-2 * md.mu.abs().max(1e-12)) && o.modes.contains(&(k - 1));
            let status = if nf < o.min_normal {
                Some(format!("skipped: tangential mode (normal part {:.0} %)", 100.0 * nf))
            } else if degen {
                Some(format!("skipped: degenerate with mode {}", k - 1))
            } else {
                None
            };
            if let Some(st) = status {
                say(&format!("  mode {k} (mu {:.3e}): {st}", md.mu));
                inv.tasks.push(TaskRow { serial: tserial, minimum: m.serial, mode: k, status: st, seconds: 0.0 });
                inv.save(kt, s.par.es).map_err(|e| e.to_string())?;
                continue;
            }
            say(&format!("  task {tserial}: M{:04} mode {k} (mu {:.4e}, normal part {:.0} %), both directions", m.serial, md.mu, 100.0 * nf));
            let (rp, rm) = std::thread::scope(|sc| {
                let hp = sc.spawn(|| crate::geom::with_threads((crate::geom::nthreads() / 2).max(1), || string::mode_search(mm, &m.a, c0, t, &md.v, 1.0, &o.search, &|_| {}, &stopped, &|_| {})));
                let rm = crate::geom::with_threads((crate::geom::nthreads() / 2).max(1), || string::mode_search(mm, &m.a, c0, t, &md.v, -1.0, &o.search, &|_| {}, &stopped, &|_| {}));
                (hp.join().unwrap(), rm)
            });
            if stopped() {
                say("  interrupted: this task is repeated after the restart");
                break;
            }
            let mut notes = Vec::new();
            for r in [&rm, &rp] {
                let dir_s = if r.sign > 0.0 { "+" } else { "-" };
                if !r.saddle_found {
                    notes.push(format!("{dir_s}: no saddle ({} it)", r.iterations));
                    say(&format!("    {dir_s}: no saddle within {} iterations (E/Es {:.8}, mu {:.3e})", r.iterations, r.e[1] / s.par.es, r.mu));
                    continue;
                }
                // the saddle: known or new
                let ssn = match inv.find_saddle(mm, &r.saddle, r.e[1], o.match_rel) {
                    Some(k2) => k2,
                    None => {
                        let serial = inv.saddles.len() + 1;
                        inv.saddles.push(Saddle {
                            serial,
                            id: format!("S-{setting}-{}", shape_key(&r.saddle, ai)),
                            a: r.saddle.clone(),
                            e: r.e[1],
                            min_a: m.serial,
                            min_b: 0,
                            mode: k,
                            mode_mu: md.mu,
                            mode_normal: nf,
                            sign: r.sign,
                            mu: r.mu,
                            gp: r.g_saddle,
                            task: tserial,
                        });
                        serial
                    }
                };
                // the minimum beyond it
                let other = if r.fell_back {
                    Some(m.serial)
                } else if r.min_found {
                    match inv.find_minimum(mm, &r.minimum, r.e[2], o.match_rel) {
                        Some(k2) => Some(k2),
                        None if inv.minima.len() < o.max_minima => {
                            let (e, mu, gp, nsp) = describe_minimum(&base, mm, &r.minimum, c0)?;
                            let serial = inv.minima.len() + 1;
                            let id = format!("M-{setting}-{}", shape_key(&r.minimum, ai));
                            let is_min = mu[0] > -1e-6 * mu[1].abs().max(1e-12);
                            say(&format!("    {dir_s}: NEW minimum M{serial:04} {id}: E/Es {:.10} ({:+.3} kT from the root), mu {:.3e}{}", e.e / s.par.es, (e.e - e_root) / kt, mu[0], if is_min { "" } else { " (not a minimum: negative eigenvalue)" }));
                            inv.minima.push(Minimum { serial, id, a: r.minimum.clone(), e: e.e, area: e.area, volume: e.volume, curv: e.curv, v_red: e.v_red, nsp, mu, gp, depth: m.depth + 1, via_saddle: ssn, is_min });
                            Some(serial)
                        }
                        None => None,
                    }
                } else {
                    None
                };
                if let Some(sd) = inv.saddles.iter_mut().find(|x| x.serial == ssn) {
                    // a known saddle met from its other side: complete the edge
                    if sd.min_b == 0 {
                        if let Some(ob) = other {
                            if sd.min_a == m.serial {
                                sd.min_b = ob;
                            } else if ob == sd.min_a {
                                sd.min_b = m.serial;
                            } else {
                                sd.min_b = ob;
                            }
                        }
                    }
                }
                let sd = inv.saddles.iter().find(|x| x.serial == ssn).unwrap();
                let txt = format!(
                    "{dir_s}: saddle S{ssn:04} (E/Es {:.10}, barrier {:.3} kT, found on mode {} of M{:04}) -> {}",
                    sd.e / s.par.es,
                    (sd.e - m.e) / kt,
                    sd.mode,
                    sd.min_a,
                    match other {
                        Some(o2) if o2 == m.serial => "back into the start (loop)".to_string(),
                        Some(o2) => format!("M{o2:04}"),
                        None => "no minimum".into(),
                    }
                );
                say(&format!("    {txt}"));
                notes.push(txt);
            }
            inv.tasks.push(TaskRow { serial: tserial, minimum: m.serial, mode: k, status: format!("done: {}", notes.join("; ")), seconds: t0.elapsed().as_secs_f64() });
            inv.save(kt, s.par.es).map_err(|e| e.to_string())?;
            since_export += 1;
            if since_export >= 5 {
                export(&base, &inv, dir, &say);
                since_export = 0;
            }
        }
    }
    export(&base, &inv, dir, &say);
    let nmin = inv.minima.iter().filter(|m| m.is_min).count();
    let summary = format!("exploration {}: {} minima ({} true minima), {} saddles, {} tasks; files in {}", setting, inv.minima.len(), nmin, inv.saddles.len(), inv.tasks.len(), dir.display());
    say(&summary);
    Ok(summary)
}

/// minima.qs2 / saddles.qs2: the shapes as chains (members in serial order)
fn export(base: &Doc, inv: &Inventory, dir: &Path, say: &dyn Fn(&str)) {
    for (name, list) in [("minima.qs2", inv.minima.iter().map(|m| m.a.clone()).collect::<Vec<_>>()), ("saddles.qs2", inv.saddles.iter().map(|s| s.a.clone()).collect::<Vec<_>>())] {
        if list.is_empty() {
            continue;
        }
        let c0 = base.c0(0);
        let t = base.target(0);
        let mut d = match base.keep(&[0], "") {
            Ok(d) => d,
            Err(e) => {
                say(&format!("  {name} not written: {e}"));
                continue;
            }
        };
        d.set_coef(0, Some(list[0].clone()));
        for (k, a) in list.iter().enumerate().skip(1) {
            d = d.with_member(k, a.clone(), c0, t);
        }
        let p = dir.join(name);
        let tmp = dir.join(format!("{name}.tmp.{}", base.object_ext()));
        match d.save_object(&tmp).and_then(|_| std::fs::rename(&tmp, &p).map_err(|e| e.to_string())) {
            Ok(_) => {}
            Err(e) => say(&format!("  {name} not written: {e}")),
        }
    }
}
