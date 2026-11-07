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
                     (without a file on Windows: file dialog)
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
  --tips             mark the spicule tips in the PNG
  --la K             render the K-th coefficient snapshot of $LA instead of a main shape
  --section FRAC     cross-section plane at screen depth FRAC x radius (1 = front, 0 = centre, -1 = back)
  -h, --help         this text

window controls: left drag rotate | right drag / shift+drag pan | wheel zoom | double click reset
  chains: energy plot next to the 3D view (click / drag to select a member)
  E: plotted quantity (E/Es, Wb, Ws, C, v) | P: plot on/off
  left+middle drag: move a cross-section plane in screen depth (drag up = deeper) | X: section on/off
  Shift+Left/Right: coefficient snapshots in $LA (if present)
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
}

fn parse_args() -> Result<Opts, String> {
    let mut o = Opts { file: None, window: true, table: true, grad: true, str_depth: None, png: None, size: (800, 800), shape: 1, field: Field::H, theta: 0.0, phi: -60.0, section: None, la: None, tips: false, plot: 0 };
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

fn run() -> i32 {
    let o = match parse_args() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    #[cfg(windows)]
    let file = o.file.clone().or_else(|| if o.window && o.png.is_none() { memrbcv_core::winview::open_file_dialog(None) } else { None });
    #[cfg(not(windows))]
    let file = o.file.clone();
    let Some(file) = file else {
        if o.window && o.png.is_none() {
            #[cfg(windows)]
            {
                memrbcv_core::winview::run_window(None, o.field, o.shape.saturating_sub(1), o.theta, o.phi, None, o.plot);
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
            #[cfg(windows)]
            if o.window && o.png.is_none() {
                memrbcv_core::winview::message_box("MemRBCV viewer", &format!("{}\n\n{e}", file.display()));
            }
            return 1;
        }
    };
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
    #[cfg(windows)]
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
        memrbcv_core::winview::run_window(Some(doc), o.field, o.shape.saturating_sub(1), o.theta, o.phi, Some(file), o.plot);
    }
    #[cfg(not(windows))]
    {
        print_doc(&doc, &o);
        eprintln!("(the 3D window is available on Windows only; use --png here)");
    }
    0
}
