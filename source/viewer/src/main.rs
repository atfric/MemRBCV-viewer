//! memrbcv-view: standalone viewer for MemRBC shape files (.qs2, .qdata, .rds, .RData) without R.
//!
//! Prints the object information and a per-shape energy table to the console and opens an interactive
//! 3D window (Windows). See `memrbcv-view --help`.

use memrbcv_core::{Doc, Field};
use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;

const HELP: &str = "memrbcv-view -- MemRBC shape viewer (no R needed)

usage: memrbcv-view [options] [file]

  file               .qs2 / .qdata (qs2::qs_save / qd_save), .rds (saveRDS), .RData / .rda (save)
                     (without a file: file dialog; on Linux via zenity / kdialog)
options
  --no-window        text output only
  --no-table         no per-shape energy table
  --no-grad          table without gradient norms (faster for long chains)
  --str [depth]      also print the R object structure (default depth 2)
  --png FILE         render to a PNG file (no window)
  --size WxH         PNG size (default 800x800)
  --shape K          shape (member) to show, 1-based (default 1)
  --field F          colouring: H (default), alpha, beta, none
  --theta DEG        azimuth (default 0)
  --phi DEG          elevation in view_matrix() convention (default -60)
  --plot Q           quantity of the chain plot: ees (E/Es, default), wb, ws, c, v, nsp (spicules)
  --steps SEQ        minimisation steps on --shape without window, e.g. s,s,S,n,n (s PRSD step, S PRSD_BB
                     10 steps, n Newton with finite-difference Hessian, N Newton with exact Hessian), prints the trace
  --save-object FILE with --steps: write the whole object with the new coefficients as qs2 (RData input: RData)
  --show             with --steps: open the window afterwards (with the trace)
  --save-rds FILE    with --steps: write the resulting coefficients as .rds (matrix [K, 3], attribute C0)
  --overall-process  minimise all chain members (images) one after the other without window, with the step
                     sequence of --overall-command, then save the whole object (as key V) as
                     <file>-overall-<command>.qs2 next to the input (RData input: .RData); the file is also
                     written after each member, so an interrupted run keeps the finished ones
  --overall-command SEQ  steps for --overall-process (implies it), counts as typed in the window:
                     e.g. 9000S,20N = 9000 x S (PRSD_BB, 10 steps each), then 20 x N (default 1000S)
  --thumb SIZE OUT   thumbnail PNG (first shape, transparent background, no text) -- for file managers
  --tips             mark the spicule tips in the PNG
  --la K             render the K-th coefficient snapshot of $LA instead of a main shape
  --section FRAC     cross-section plane at screen depth FRAC x radius (1 = front, 0 = centre, -1 = back)
  -h, --help         this text

window controls: left drag rotate | right drag / shift+drag pan | wheel zoom | double click reset
  chains: energy plot next to the 3D view (click / drag to select a member)
  E: plotted quantity (E/Es, Wb, Ws, C, v) | P: plot on/off
  left+middle drag: move a cross-section plane in screen depth (drag up = deeper) | X: section on/off
  Shift+Left/Right: coefficient snapshots in $LA (if present)
  s / S / n: minimisation step (PRSD, PRSD_BB, Newton) | Ctrl+Z undo | V: save the object | Ctrl+E: save .rds
  Left/Right, PgUp/PgDn, Home/End: member | Space: play chain | F: field | I: info | C: copy info
  O: open file | also drag and drop files onto the window";

#[derive(Clone)]
pub struct Opts {
    pub file: Option<PathBuf>,
    pub window: bool,
    pub table: bool,
    pub grad: bool,
    pub str_depth: Option<usize>,
    pub png: Option<PathBuf>,
    pub size: (usize, usize),
    pub shape: usize,
    pub field: Field,
    pub theta: f64,
    pub phi: f64,
    pub section: Option<f64>,
    pub la: Option<usize>,
    pub tips: bool,
    pub plot: usize,
    pub steps: Option<String>,
    pub save_rds: Option<PathBuf>,
    pub show: bool,
    pub save_object: Option<PathBuf>,
    pub thumb: Option<(usize, PathBuf)>,
    pub overall: Option<String>,
}

fn parse_args() -> Result<Opts, String> {
    let mut o = Opts { file: None, window: true, table: true, grad: true, str_depth: None, png: None, size: (800, 800), shape: 1, field: Field::H, theta: 0.0, phi: -60.0, section: None, la: None, tips: false, plot: 0, steps: None, save_rds: None, show: false, save_object: None, thumb: None, overall: None };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    let val = |i: &mut usize| -> Result<String, String> {
        *i += 1;
        args.get(*i).cloned().ok_or_else(|| format!("missing value after {}", args[*i - 1]))
    };
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" | "/?" => {
                println!("{HELP}");
                std::process::exit(0);
            }
            "--no-window" => o.window = false,
            "--no-table" => o.table = false,
            "--no-grad" => o.grad = false,
            "--str" => {
                let d = args.get(i + 1).and_then(|s| s.parse().ok());
                if d.is_some() {
                    i += 1;
                }
                o.str_depth = Some(d.unwrap_or(2));
            }
            "--png" => o.png = Some(PathBuf::from(val(&mut i)?)),
            "--size" => {
                let s = val(&mut i)?;
                let (w, h) = s.split_once(['x', 'X']).ok_or("--size WxH")?;
                o.size = (w.parse().map_err(|_| "--size WxH")?, h.parse().map_err(|_| "--size WxH")?);
            }
            "--shape" => o.shape = val(&mut i)?.parse().map_err(|_| "--shape K")?,
            "--field" => o.field = Field::parse(&val(&mut i)?).ok_or("--field H|alpha|beta|none")?,
            "--theta" => o.theta = val(&mut i)?.parse().map_err(|_| "--theta DEG")?,
            "--phi" => o.phi = val(&mut i)?.parse().map_err(|_| "--phi DEG")?,
            "--tips" => o.tips = true,
            "--thumb" => {
                let n: usize = val(&mut i)?.parse().map_err(|_| "--thumb SIZE OUT.png")?;
                let p = PathBuf::from(val(&mut i)?);
                o.thumb = Some((n, p));
                o.window = false;
            }
            "--steps" => o.steps = Some(val(&mut i)?),
            "--overall-process" => {
                if o.overall.is_none() {
                    o.overall = Some("1000S".into());
                }
            }
            "--overall-command" => o.overall = Some(val(&mut i)?),
            "--show" => o.show = true,
            "--save-object" => o.save_object = Some(PathBuf::from(val(&mut i)?)),
            "--save-rds" => o.save_rds = Some(PathBuf::from(val(&mut i)?)),
            "--plot" => {
                let q = val(&mut i)?.to_ascii_lowercase();
                o.plot = ["ees", "wb", "ws", "c", "v", "nsp"].iter().position(|x| *x == q).ok_or("--plot ees|wb|ws|c|v|nsp")?;
            }
            "--la" => o.la = Some(val(&mut i)?.parse().map_err(|_| "--la K")?),
            "--section" => o.section = Some(val(&mut i)?.parse().map_err(|_| "--section FRAC (-1 .. 1)")?),
            s if s.starts_with('-') && s.len() > 1 => return Err(format!("unknown option {s} (see --help)")),
            // the desktop launcher file (.memrbcv) passes itself as first argument: skip it
            s if s.to_ascii_lowercase().ends_with(".memrbcv") => {}
            s => {
                if o.file.is_none() {
                    o.file = Some(PathBuf::from(s));
                }
            }
        }
        i += 1;
    }
    Ok(o)
}

/// object information, structure (optional) and the per-shape table, printed progressively
pub fn print_doc(doc: &Doc, o: &Opts) {
    let mut out = std::io::stdout();
    let _ = writeln!(out, "{}", doc.info_text());
    if let Some(d) = o.str_depth {
        let _ = writeln!(out, "Structure:");
        let _ = writeln!(out, "{}", doc.structure_depth(d));
    }
    if o.table && doc.n_shapes() > 0 {
        let _ = writeln!(out, "{}", Doc::table_header());
        let _ = out.flush();
        for j in 0..doc.n_shapes() {
            if let Some(r) = doc.table_row(j, o.grad) {
                let _ = writeln!(out, "{r}");
                let _ = out.flush();
            }
        }
        let _ = writeln!(out, "(E in aJ; v = reduced volume; |Gp| = Sobolev (power 1) gradient projected on the Area/Volume tangent space)");
    }
    let _ = out.flush();
}


/// log file for diagnosing failed starts (e.g. from an Explorer double click): %TEMP%\memrbcv-view.log
fn log(msg: &str) {
    use std::io::Write;
    let p = std::env::temp_dir().join("memrbcv-view.log");
    if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(p) {
        let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
        let _ = writeln!(f, "[{t}] {msg}");
    }
}

/// true when the console was created for this process alone (started from Explorer, not from cmd)
#[cfg(windows)]
fn own_console() -> bool {
    let mut ids = [0u32; 4];
    unsafe { windows_sys::Win32::System::Console::GetConsoleProcessList(ids.as_mut_ptr(), 4) <= 1 }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    log(&format!("start: {:?}", args));
    std::panic::set_hook(Box::new(|info| {
        let loc = info.location().map(|l| format!(" at {}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        let t = format!("internal error: {msg}{loc}");
        eprintln!("{t}");
        log(&t);
        #[cfg(windows)]
        memrbcv_core::winview::message_box("MemRBCV viewer", &format!("{t}\n\nDetails: %TEMP%\\memrbcv-view.log"));
    }));
    let rc = std::panic::catch_unwind(run).unwrap_or(3);
    log(&format!("exit code {rc}"));
    #[cfg(windows)]
    if rc != 0 && own_console() {
        eprintln!("\n(press Enter to close)");
        let mut l = String::new();
        let _ = std::io::stdin().read_line(&mut l);
    }
    std::process::exit(rc);
}

#[cfg(windows)]
use memrbcv_core::winview as gui;
#[cfg(target_os = "linux")]
use memrbcv_core::linview as gui;

fn run() -> i32 {
    let o = match parse_args() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    #[cfg(any(windows, target_os = "linux"))]
    let file = o.file.clone().or_else(|| if o.window && o.png.is_none() && o.steps.is_none() && o.overall.is_none() { gui::pick_file() } else { None });
    #[cfg(not(any(windows, target_os = "linux")))]
    let file = o.file.clone();
    let Some(file) = file else {
        if o.window && o.png.is_none() {
            #[cfg(any(windows, target_os = "linux"))]
            {
                gui::run_window(None, o.field, o.shape.saturating_sub(1), o.theta, o.phi, None, o.plot);
                return 0;
            }
        }
        eprintln!("{HELP}");
        return 2;
    };
    let doc = match Doc::from_path(&file) {
        Ok(d) => Arc::new(d),
        Err(e) => {
            eprintln!("error: {e}");
            log(&format!("error: {}: {e}", file.display()));
            #[cfg(any(windows, target_os = "linux"))]
            if o.window && o.png.is_none() {
                gui::message_box("MemRBCV viewer", &format!("{}\n\n{e}", file.display()));
            }
            return 1;
        }
    };
    if let Some(cmd) = &o.overall {
        return overall_process(&doc, &file, cmd);
    }
    if let Some(seq) = &o.steps {
        let j = o.shape.clamp(1, doc.n_shapes().max(1)) - 1;
        let Some(mm) = doc.min_model() else {
            eprintln!("error: no shape to minimise");
            return 1;
        };
        println!("minimising {} on {}", doc.shape_label(j), mm.info);
        let Some(ses_arc) = doc.session(j) else { return 1 };
        let mut ses = ses_arc.lock().unwrap();
        println!("target Area {} Volume {} ({})", ses.target[0], ses.target[1], if ses.target_from_file { "$target" } else { "current values" });
        if let Some(c) = ses.target_c {
            println!("third constraint: C = {c} (inner frame {} of a chain with equal C0)", j + 1);
        }
        let pr = |r: &memrbcv_core::minimize::TraceRow| println!("{:>4} {:<10} E/Es {:.10}  |Gp| {:.4e}  max|c| {:.2e}  {:>7.2}s  {}", r.step, r.method, r.e_es, r.gpn, r.cmax, r.seconds, r.info);
        pr(&ses.trace[0].clone());
        for c in seq.split(',').map(|x| x.trim()).filter(|x| !x.is_empty()) {
            let quiet = |_: &str| {};
            let r = match c {
                "s" => ses.prsd_step(mm, &quiet),
                "S" => ses.prsd_bb(mm, &quiet),
                "n" => ses.newton_fd(mm, &quiet),
                "N" => ses.newton_exact(mm, &quiet),
                _ => {
                    eprintln!("unknown step '{c}' (s, S, n, N)");
                    continue;
                }
            };
            pr(&r);
        }
        doc.set_coef(j, Some(ses.a.clone()));
        drop(ses);
        #[cfg(any(windows, target_os = "linux"))]
        if o.show {
            gui::run_window(Some(doc.clone()), o.field, j, o.theta, o.phi, Some(file.clone()), o.plot);
            return 0;
        }
        if let Some(f) = &o.save_object {
            match doc.save_object(f) {
                Ok(k) => println!("written {} ({k} shape(s) with new coefficients)", f.display()),
                Err(e) => eprintln!("error: {e}"),
            }
        }
        let ses = ses_arc.lock().unwrap();
        if let Some(f) = &o.save_rds {
            let k = ses.a.len() / 3;
            match memrbcv_core::rser::write_coef_rds(f, &ses.a, k, ses.c0, &format!("MemRBCV viewer: {} of {}, steps {}", doc.shape_label(j), doc.name, seq)) {
                Ok(_) => println!("written {}", f.display()),
                Err(e) => eprintln!("error: {}: {e}", f.display()),
            }
        }
        return 0;
    }
    if let Some((n, out)) = &o.thumb {
        return match memrbcv_core::ui::thumbnail_image(&doc, *n as u32) {
            Some(img) => match std::fs::write(out, memrbcv_core::render::png_bytes_alpha(&img, 0x00FFFFFF)) {
                Ok(_) => 0,
                Err(e) => {
                    eprintln!("error: {}: {e}", out.display());
                    1
                }
            },
            None => 1,
        };
    }
    if let Some(png) = &o.png {
        print_doc(&doc, &o);
        let j = match o.la {
            Some(k) if doc.n_la() > 0 => doc.n_shapes() + k.clamp(1, doc.n_la()) - 1,
            _ => o.shape.clamp(1, doc.n_shapes().max(1)) - 1,
        };
        let marks: Vec<[f32; 3]> = if o.tips { doc.spicules(j).map(|s| s.tips.clone()).unwrap_or_default() } else { Vec::new() };
        let clip = o.section.and_then(|f| doc.view(j).map(|v| f * v.radius as f64));
        match doc.render_ex(j, o.field, o.size.0, o.size.1, memrbcv_core::render::view_matrix(o.theta, o.phi), 1.0, (0.0, 0.0), None, None, true, clip, &marks) {
            Some((img, _)) => {
                if let Err(e) = std::fs::write(png, memrbcv_core::render::png_bytes(&img)) {
                    eprintln!("error: {}: {e}", png.display());
                    return 1;
                }
                println!("written {} ({}, {})", png.display(), doc.shape_label(j), o.field.label());
            }
            None => {
                eprintln!("error: no shape to render");
                return 1;
            }
        }
        return 0;
    }
    if !o.window {
        print_doc(&doc, &o);
        return 0;
    }
    #[cfg(any(windows, target_os = "linux"))]
    {
        // header immediately, the (possibly slow) table in the background while the window is open
        println!("{}", doc.info_text());
        let d2 = doc.clone();
        let o2 = o.clone();
        std::thread::spawn(move || {
            if let Some(d) = o2.str_depth {
                println!("Structure:\n{}", d2.structure_depth(d));
            }
            if o2.table && d2.n_shapes() > 0 {
                println!("{}", Doc::table_header());
                for j in 0..d2.n_shapes() {
                    if let Some(r) = d2.table_row(j, o2.grad) {
                        println!("{r}");
                    }
                }
                println!("(E in aJ; v = reduced volume; |Gp| = Sobolev (power 1) gradient projected on the Area/Volume tangent space)");
            }
        });
        gui::run_window(Some(doc), o.field, o.shape.saturating_sub(1), o.theta, o.phi, Some(file), o.plot);
    }
    #[cfg(not(any(windows, target_os = "linux")))]
    {
        print_doc(&doc, &o);
        eprintln!("(no 3D window on this platform; use --png)");
    }
    0
}

/// parse "9000S,20N" into [(9000, 'S'), (20, 'N')]
fn parse_overall(cmd: &str) -> Result<Vec<(u64, char)>, String> {
    let mut out = Vec::new();
    for item in cmd.split([',', ' ', ';']).map(|x| x.trim()).filter(|x| !x.is_empty()) {
        let k = item.chars().last().unwrap();
        if !matches!(k, 's' | 'S' | 'n' | 'N') {
            return Err(format!("--overall-command: '{item}' must end with s, S, n or N"));
        }
        let num = &item[..item.len() - 1];
        let c: u64 = if num.is_empty() { 1 } else { num.parse().map_err(|_| format!("--overall-command: bad count in '{item}'"))? };
        if c > 0 {
            out.push((c, k));
        }
    }
    if out.is_empty() {
        return Err("--overall-command: no steps".into());
    }
    Ok(out)
}

/// `<stem>-overall-<command>.<ext>` next to the input (`-2`, `-3`, ... if it exists)
fn overall_path(p: &std::path::Path, cmd: &str, ext: &str) -> PathBuf {
    let stem = p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
    let tag: String = cmd.chars().filter(|c| !c.is_whitespace()).map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect();
    for k in 1.. {
        let name = if k == 1 { format!("{stem}-overall-{tag}.{ext}") } else { format!("{stem}-overall-{tag}-{k}.{ext}") };
        let q = p.with_file_name(name);
        if !q.exists() {
            return q;
        }
    }
    unreachable!()
}

/// minimise every chain member with the step sequence, then save the whole object (key V)
fn overall_process(doc: &Arc<Doc>, file: &std::path::Path, cmd: &str) -> i32 {
    let seq = match parse_overall(cmd) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    let Some(mm) = doc.min_model() else {
        eprintln!("error: no shape to minimise");
        return 1;
    };
    if !doc.can_save_object() {
        eprintln!("error: this format (qdata) cannot be written back");
        return 1;
    }
    let out = overall_path(file, cmd, doc.object_ext());
    let n = doc.n_shapes();
    let name = |k: char| match k {
        's' => "PRSD step",
        'S' => "PRSD_BB (10 steps)",
        'n' => "Newton FD",
        _ => "Newton exact HVP",
    };
    println!("overall process: {} member(s) of {} on {}", n, doc.name, mm.info);
    println!("command {cmd}: {}", seq.iter().map(|(c, k)| format!("{c} x {}", name(*k))).collect::<Vec<_>>().join(", then "));
    println!("output: {}", out.display());
    let t_all = std::time::Instant::now();
    let mut summary: Vec<String> = Vec::new();
    for j in 0..n {
        let Some(ses_arc) = doc.session(j) else { continue };
        let mut ses = ses_arc.lock().unwrap();
        let t0 = std::time::Instant::now();
        let first = ses.trace[0].clone();
        println!("\n== {} (C0 {}){}: start E/Es {:.10}  |Gp| {:.4e}", doc.shape_label(j), doc.c0(j), if ses.target_c.is_some() { ", constraints A, V, C" } else { "" }, first.e_es, first.gpn);
        let quiet = |_: &str| {};
        for &(count, k) in &seq {
            // a progress line about every 5 % of a long group, and the last step
            let every = (count / 20).max(1);
            for i in 1..=count {
                let r = match k {
                    's' => ses.prsd_step(mm, &quiet),
                    'S' => ses.prsd_bb(mm, &quiet),
                    'n' => ses.newton_fd(mm, &quiet),
                    _ => ses.newton_exact(mm, &quiet),
                };
                if i % every == 0 || i == count {
                    println!("  {k} {i:>6}/{count}  E/Es {:.10}  |Gp| {:.4e}  max|c| {:.2e}  {:>7.1}s  {}", r.e_es, r.gpn, r.cmax, t0.elapsed().as_secs_f64(), r.info);
                }
                if !r.e_es.is_finite() || !r.gpn.is_finite() {
                    eprintln!("  non-finite energy or gradient: stopping this member");
                    break;
                }
            }
        }
        let last = ses.trace.last().cloned().unwrap_or(first.clone());
        doc.set_coef(j, Some(ses.a.clone()));
        drop(ses);
        summary.push(format!("{:>4}  {:>8}  {:.10}  {:.10}  {:.3e}  {:.3e}  {:>8.1}", j + 1, memrbcv_core::rser::fmt_g(doc.c0(j)), first.e_es, last.e_es, first.gpn, last.gpn, t0.elapsed().as_secs_f64()));
        // checkpoint: the object with all members finished so far
        if let Err(e) = doc.save_object(&out) {
            eprintln!("error: {}: {e}", out.display());
            return 1;
        }
        println!("  saved {} ({} of {n} member(s) done)", out.display(), j + 1);
    }
    println!("\nmember        C0  E/Es start     E/Es end       |Gp| start  |Gp| end    seconds");
    for l in &summary {
        println!("{l}");
    }
    println!("done in {:.1} s: {}", t_all.elapsed().as_secs_f64(), out.display());
    0
}
