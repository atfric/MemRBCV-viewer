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
  --obj fib|gls FILE  write shape --shape K as a Wavefront .obj mesh (vertices, normals, triangles) on a Fibonacci
                     grid (Grid_for_L(L, WGrid), spherical Delaunay triangulation) or the Gauss-Legendre grid
                     (Grid_for_L(L, RGrid)); keys Alt+O / Alt+Shift+O in the window
  --size WxH         PNG size (default 800x800)
  --shape K          shape (member) to show, 1-based (default 1)
  --field F          colouring: H (default), alpha, beta, none
  --theta DEG        azimuth (default 0)
  --phi DEG          elevation in view_matrix() convention (default -60)
  --plot Q           quantity of the chain plot: ees (E/Es, default), wb, ws, c, v, nsp (spicules)
  --steps SEQ        minimisation steps on --shape without window, e.g. s,s,S,n,n or 5S,3N (s PRSD step,
                     S PRSD_BB 10 steps, n Newton with finite-difference Hessian, N Newton with exact Hessian; a
                     count repeats), prints the trace. I<k> inserts a member between k and k+1 (I alone: after
                     the member being minimised); the following steps minimise the new member, e.g.
                     --shape 10 --steps 5N,I10,5N. A / a add a copy of the last / first member with
                     C0 + / - 0.05 (as Ctrl+Shift+A / Ctrl+A) and minimise it next; x<k> selects member k
                     for the following steps, e.g. --steps x19,5S,A,10N
  --save-object FILE with --steps: write the whole object with the new coefficients as qs2 (RData input: RData)
  --show             with --steps: open the window afterwards (with the trace); with --string, --string-continue,
                     --string-hsteps: show the run live in a window from the start (Ctrl+O in the terminal does
                     it later; closing the window lets the run continue in the terminal)
  --save-rds FILE    with --steps: write the resulting coefficients as .rds (matrix [K, 3], attribute C0)
  --threads N        worker threads for energies, gradients and minimisation (default: all logical CPUs, at most
                     16; 0 = automatic). Applies to the window as well
  --gp-tol X         stopping criterion: no further minimisation steps once |Gp| < X (default 5e-10); applies
                     to --steps, --overall-process and repeated steps in the window (e.g. 9S); a single step typed in
                     the window is always done. 0 switches the criterion off
  --string N         minimum energy path: a new string from the first and the last member (fixed ends) with 34
                     interpolated images (--string-images M for another number), no C constraint, then N string
                     iterations (each: one S = 10 perpendicular PRSD_BB steps per image, rotation alignment,
                     equal arc length, Area / Volume restored; climbing image in the second half). Saves
                     <file>-string-N.qs2 (the old $StringTrans replaced) and the energy profile as .csv
  --string-tol B,P,G[,W]  convergence: for W (5) iterations in a row the barrier changes by less than B kT
                     (1e-3), the energy profile E(s) by less than P kT RMS (0.1), and the climbing image has
                     |Gp| < G (1e-4); the run stops then (at the latest after N iterations)
  --weights W        recompute the Sobolev weights before the steps / string / --save-object: power0 (wf = 1),
                     power1, power2 (wf = (4/(l^2(l+1)^2))^p), physical (bending + shear stiffness per degree l),
                     hessian / hessian-l (diagonal of the Hessian of the Lagrangian at the current members and C0,
                     32 Hutchinson probes per member, per row (l,m) / per degree l); keys Ctrl+0..Ctrl+4 in the window
  --string-hsteps n,k  hierarchical string: n levels; each puts a new member between every two neighbouring
                     members (natural cubic spline over the W arc length, coefficients and C0; N -> 2N-1 members)
                     and then runs k string iterations (k required). On the current members (a string file), or
                     after --string N on the new string; writes <file>-hstring-nxk.qs2 and the profile .csv.
                     Key Ctrl+H in the window: one level, with the typed count as k (e.g. 50 Ctrl+H)
  --other-grid       energies and minimisation on the other kind of grid (key Ctrl+G): a stored Fibonacci grid
                     -> Gauss-Legendre Grid_for_L(L, RGrid), a Gauss-Legendre grid -> Fibonacci
                     Grid_for_L(L, WGrid); the file keeps its grid
  --string-perp on|off  on (default): string images descend perpendicular to the path; off: along the full
                     projected gradient (simplified string method, as StringTrans(ortho_proj = FALSE)); key Alt+K
  --spicules both|pos  spicule tips at local maxima of H and (both, default) at local minima of H (negative-
                     curvature spicules); pos: maxima only (as Chain_spicules)
  --spicule-umbilic T  a tip must be nearly umbilic: |k1 - k2| / |k1 + k2| <= T (default 0.3; 0: no test)
  --fix-c auto|on|off  C constraint of the minimisation (s, S, n, N): auto (default) for the inner members of a
                     chain with equal C0 (not strings), on for every member, off never; key Alt+C (cycles)
  --snapshot-hours H  after every H hours of computation (minimisation steps, string iterations, Langevin runs;
                     default 3, 0: off) the whole object is written to <file>-snapshot.qs2 (overwritten each time);
                     the window shows a countdown in minutes while it computes
  --langevin N[,dt]  Langevin dynamics / MALA (default) on all members, each an independent chain at its C0 and
                     kT (--temperature), N steps: y = x - dt S grad W + sqrt(2 kT dt) S^(1/2) xi with the Sobolev
                     weights S and the penalty energy W = E + rho ((A - A_t)^2 + (V - V_t)^2) of MMC() (rho =
                     $par$rho); dt default 0.0065^2 / (96 kT), the MMC-equivalent step (power-1 weights). Writes
                     <file>-langevin.qs2 (or --save-object FILE) with $Langevin (as $MMC) and the snapshots in $LCh.
                     A file STOP_LANGEVIN.txt in the working directory stops the run. Key Ctrl+J in the window
  --mala on|off      Metropolis test of the Langevin steps (default on; off: unadjusted Langevin, O(dt) bias)
  --seed S           random seed (default 1; each member has its own stream)
  --langevin-burnin B  steps without samples (default N / 10); MALA adapts dt in them towards 57.4 % acceptance
                     (--langevin-adapt off: fixed dt)
  --langevin-snap K  snapshot of all members every K steps into $LCh (default N / 100, i.e. 100 snapshots; 0: none)
  --langevin-sample K  record A, V, C, E, W every K steps (default 1)
  --langevin-precond auto|plain  auto (default): mobility along the Area / Volume penalty normals reduced to the
                     stiffness of the shape modes (allows ~1000x larger steps); plain: Sobolev weights only
  --rho X            penalty factor instead of $par$rho
  --precision double|mixed[:G]  double (default): all evaluations in float64. mixed: the steps of s, S and the
                     string iterations use float32 basis tables (sums, energies, constraints in float64) while |Gp|
                     (string images: |g_perp|) is above G (default 1e-3), then float64; Newton, recorded and saved
                     values always float64. Key Alt+P in the window
  --threads-per-image K  string iterations (--string, Ctrl+K): K threads per image and as many images side by
                     side as the threads allow (--threads, else all logical CPUs); default 6; with fewer images the
                     spare threads go to the images (one image: up to 16 threads)
  --temperature T    temperature in kelvin for energies in units of kT (default 298.15 K: kT = 0.004116 aJ)
  --string-images M  images inserted between the two ends for --string and for Ctrl+K in the window
                     (default 34, i.e. 36 members with the ends)
  --string-continue N  N further iterations on the current members as a string
  --string-climb on|off|auto|multi  climbing image always / never / in the second half of the run (default auto);
                     multi: as auto, but every interior maximum of the energy profile climbs (several saddles)
  --overall-process  minimise all chain members (images) one after the other without window, with the step
                     sequence of --overall-command, then save the whole object (as key V) as
                     <file>-overall-<command>.qs2 next to the input (RData input: .RData); the file is also
                     written after each member, so an interrupted run keeps the finished ones
  --overall-command SEQ  steps for --overall-process (implies it), counts as typed in the window:
                     e.g. 9000S,20N = 9000 x S (PRSD_BB, 10 steps each), then 20 x N (default 1000S).
                     A / a add a copy of the last / first member with C0 + / - 0.05 (as Ctrl+Shift+A /
                     Ctrl+A; 2A = twice). I<k> inserts a member between k and k+1 (numbering at
                     that point of the sequence), e.g.
                     I10,9000S,20N; steps before an I run on all members first, the I uses their results
  --fit-params       [EXPERIMENTAL] the parameters that make member --shape closest to an equilibrium at its present shape (as
                     Alt+F): least squares of the projected energy gradient over C0, Ka, mu (K_b fixed; K_ADE and
                     C0 act alike at a fixed shape: only C0_eff = C0 - 2 (K_ADE / K_b) C / A is determined), for every
                     subset; table with |Gp| and the correlations
  --explore DIR      [EXPERIMENTAL] explore the minima around member --shape (the root, minimised first if needed): along its modes
                     (--explore-modes, default 1-4) in both directions to the saddles and the next minima
                     (as --mode-string), then from every new minimum again, lowest energy first, up to depth
                     --explore-depth (3) and --explore-ewin kT above the root (50), at most --explore-max minima
                     (200). Modes with a normal part below --explore-normal (0.3) and the second of a degenerate
                     pair are skipped; --explore-iter: iterations of a saddle search (600). DIR holds the
                     inventory: minima.csv, saddles.csv (the two minima, barriers, the mode the saddle was found on),
                     tasks.csv, coefficients, minima.qs2 / saddles.qs2, explore.log, setting.txt. IDs
                     M-<setting>-<shape> / S-<setting>-<shape>: setting = hash of C0, A, V, moduli, ARef, L, grid,
                     weights; shapes are matched by energy and distance after rotation / mirroring. Running the
                     same command on a non-empty DIR continues the exploration; a file STOP in DIR ends it after
                     the current task
  --mode-string K[,IMAGES[,ITERS]]  [EXPERIMENTAL] from member --shape (a minimum) along its K-th lowest mode of the constrained
                     Hessian (Alt+N) in both directions: up to the saddles (mode following with relaxation, then
                     eigenvector following), past them down into the next minima, then a string min- .. saddle- ..
                     member .. saddle+ .. min+ with IMAGES images besides the member (default 62, split in
                     proportion to the arc lengths) and ITERS string iterations with every energy maximum climbing
                     (default 50). Saved as <file>-mode-K-string.qs2 (or --save-object FILE)
  --invert auto|ball|X,Y,Z  turn every member inside out by an inversion in a sphere about the centre c, X' = c +
                     r^2 (X - c) / |X - c|^2 (mirrored if needed). auto: the centre of an inscribed ball (radius
                     >= 1/4 of the largest) with the least spread of log |X - c| over the membrane (least
                     distortion); ball: centre of the largest inscribed ball; or a given point inside. Inward
                     fingers become outward spikes; umbilic points stay umbilic, the Willmore energy is unchanged.
                     The image is projected onto the spherical harmonics, scaled to the original area, C0 -> -C0,
                     Area / Volume targets = the original values (C target removed). Runs after --keep, before
                     the window, --steps and the other processes (as Alt+I in the window)
  --keep SPEC        keep only some chain members, remove the others (before anything else runs):
                     C0:A,B  members with A <= C0 <= B, e.g. --keep C0:10.232143,11.23932
                     N:LIST  members by number (1-based, as in the file), e.g. --keep N:1,32,128 or N:1-10,20
                     The window, --steps, --overall-process and --insert-after then work on the kept chain;
                     files saved with V or --overall-process carry the selection in the name (-keep-C0_A_B)
  --insert-after LIST insert chain members, e.g. --insert-after 1,3,5,7: one after the other in the given order,
                     each between members K and K+1 of the chain as it is after the insertions before it (so
                     sorted odd numbers 1,3,...,2N-3 halve every interval of an N-member chain); C0 and
                     coefficients are the means of the two neighbours. Combine with --steps / --shape,
                     --overall-process, --show, or --save-object FILE to write the longer chain
  --thumb SIZE OUT   thumbnail PNG (first shape, transparent background, no text) -- for file managers
  --tips             mark the spicule tips in the PNG
  --la K             render the K-th coefficient snapshot of $LA instead of a main shape
  --section FRAC     cross-section plane at screen depth FRAC x radius (1 = front, 0 = centre, -1 = back)
  FILE2 ...          further files: their members are appended to the chain of FILE (same L), e.g. two
                     single shapes become a two-member chain; saved files are named <FILE>-join-<FILE2>-...
  -h, --help         this text

window controls: left drag rotate | right drag / shift+drag pan | wheel zoom | double click reset
  chains: energy plot next to the 3D view (click / drag to select a member)
  E: plotted quantity (E/Es, Wb, Ws, C, v) | P: plot on/off
  left+middle drag: move a cross-section plane in screen depth (drag up = deeper) | X: section on/off
  Shift+Left/Right: coefficient snapshots in $LA (if present)
  s / S / n: minimisation step (PRSD, PRSD_BB, Newton) | Ctrl+Z undo | V: save the object | W: save the member alone | Ctrl+E: save .rds
  Ctrl+M / Ctrl+Shift+M: GIF of the sweep (3D / with plot) | Ctrl+L / Ctrl+Shift+L: dry run of it
  Ctrl+N: plot energies without the C0 terms -K_b C0 C + 1/2 K_b C0^2 A (column E_wo_C0 in the tables)
  Shift+X: x axis of the plot (C0 / arc length s / C)
  Ctrl+K: new string from the end members (--string-images M images, default 34) | Ctrl+Shift+K: continue
  Ctrl+G: energies and minimisation on the other grid (Fibonacci <-> Gauss-Legendre)
  Alt+K: string images perpendicular to the path (default) <-> full gradient
  k Ctrl+H: hierarchical string step: a new member (spline midpoint) between every two members, then k iterations
  Ctrl+B: baseline energy plot (C0 terms removed, right end brought to the left end, linear along the x axis)
  Ctrl+0 / Ctrl+1 / Ctrl+4: Sobolev weights power 0 / 1 / 2 | Ctrl+2 (Shift: per degree l): from the Hessian
  diagonal at the current members | Ctrl+3: physical (bending + shear) weights; V saves them in $basis
  Ctrl+Q: quit (Esc only stops a running minimisation) | Alt+Q: tracks over steps / frames
  Shift+I: insert a chain member after the current one (C0 and coefficients: means of it and the next)
  A / a: add a chain member after the last / before the first (C0 = 2 C0(last) - C0(last-1), resp.
         2 C0(1) - C0(2); coefficients of the boundary member)
  Ctrl+Shift+A / Ctrl+A: copy of the last / first member added after / before it with C0 +/- 0.05
  Left/Right, PgUp/PgDn, Home/End: member | Space: |Gp| / energy plot | Shift+Space: play chain |
  Del (twice): remove the current member | Alt+Z: pole axis | Ctrl+P: (H, alpha, beta) scatter | Ctrl+S / Ctrl+R: spiculated areas (H-alpha-beta / linked tips) | Ctrl+Shift+S: PNG | Ctrl+Left/Right: move the 3D / plot boundary | F: field | I: info | C: copy info
  O: open file | also drag and drop files onto the window";

#[derive(Clone)]
pub struct Opts {
    pub file: Option<PathBuf>,
    /// further files: their members are appended to the chain of the first
    pub more_files: Vec<PathBuf>,
    pub window: bool,
    pub table: bool,
    pub grad: bool,
    pub str_depth: Option<usize>,
    pub png: Option<PathBuf>,
    /// --langevin N[,dt] and its settings
    pub langevin: Option<usize>,
    pub lset: memrbcv_core::langevin::Settings,
    /// --langevin-snap given (else every N / 100 steps)
    pub lsnap: bool,
    /// --obj fib|gls FILE
    pub obj: Option<(bool, PathBuf)>,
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
    pub insert_after: Vec<usize>,
    pub keep: Option<String>,
    /// --invert: inversion of every member in a sphere (None: no; Some(None): about the largest inscribed ball)
    pub invert: Option<Option<[f64; 3]>>,
    /// --invert ball: about the centre of the largest inscribed ball
    pub invert_ball: bool,
    /// --mode-string K[,IMAGES[,ITERS]]
    pub mode_string: Option<(usize, usize, usize)>,
    /// --fit-params: the parameter fit of member --shape
    pub fit_params: bool,
    /// --explore DIR and its settings
    pub explore: Option<PathBuf>,
    pub explore_opts: memrbcv_core::explore::ExploreOpts,
    /// --string N / --string-continue N: string iterations (new string from the end members / continue)
    pub string: Option<(usize, bool)>,
    pub string_images: usize,
    pub string_climb: Option<bool>,
    pub string_tol: memrbcv_core::string::StringTol,
    pub weights: Option<memrbcv_core::minimize::Weights>,
    pub hsteps: Option<(usize, usize)>,
    pub other_grid: bool,
}

fn parse_args() -> Result<Opts, String> {
    let mut o = Opts { file: None, more_files: Vec::new(), window: true, table: true, grad: true, str_depth: None, png: None, obj: None, langevin: None, lset: Default::default(), lsnap: false, size: (800, 800), shape: 1, field: Field::H, theta: 0.0, phi: -60.0, section: None, la: None, tips: false, plot: 0, steps: None, save_rds: None, show: false, save_object: None, thumb: None, overall: None, insert_after: Vec::new(), keep: None, invert: None, invert_ball: false, mode_string: None, fit_params: false, explore: None, explore_opts: Default::default(), string: None, string_images: 34, string_climb: None, string_tol: Default::default(), weights: None, hsteps: None, other_grid: false };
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
            "--obj" => {
                let e = "--obj fib|gls FILE";
                let fib = match val(&mut i)?.as_str() {
                    "fib" => true,
                    "gls" => false,
                    _ => return Err(e.into()),
                };
                o.obj = Some((fib, PathBuf::from(val(&mut i).map_err(|_| e)?)));
            }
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
            "--threads-per-image" => {
                let k: usize = val(&mut i)?.parse().map_err(|_| "--threads-per-image K (1, 2, ...)")?;
                memrbcv_core::string::set_threads_per_image(k);
            }
            "--threads" => {
                let n: usize = val(&mut i)?.parse().map_err(|_| "--threads N (1, 2, ...; 0 = automatic)")?;
                memrbcv_core::geom::set_nthreads(n);
            }
            "--gp-tol" => {
                let x: f64 = val(&mut i)?.parse().map_err(|_| "--gp-tol X (e.g. 1e-11)")?;
                memrbcv_core::minimize::set_gp_tol(x);
            }
            "--overall-process" => {
                if o.overall.is_none() {
                    o.overall = Some("1000S".into());
                }
            }
            "--overall-command" => o.overall = Some(val(&mut i)?),
            "--keep" => o.keep = Some(val(&mut i)?),
            "--fit-params" => o.fit_params = true,
            "--explore" => o.explore = Some(PathBuf::from(val(&mut i)?)),
            "--explore-modes" => {
                let v = val(&mut i)?;
                let e = "--explore-modes LIST (e.g. 1-4 or 1,2,5)";
                let mut m = Vec::new();
                for part in v.split(',') {
                    match part.split_once('-') {
                        Some((a, b)) => {
                            let (a, b) = (a.trim().parse::<usize>().map_err(|_| e)?, b.trim().parse::<usize>().map_err(|_| e)?);
                            m.extend(a..=b);
                        }
                        None => m.push(part.trim().parse::<usize>().map_err(|_| e)?),
                    }
                }
                m.retain(|&k| k >= 1);
                m.sort_unstable();
                m.dedup();
                if m.is_empty() || m.iter().any(|&k| k > 20) {
                    return Err(e.into());
                }
                o.explore_opts.modes = m;
            }
            "--explore-depth" => o.explore_opts.max_depth = val(&mut i)?.parse().map_err(|_| "--explore-depth N")?,
            "--explore-ewin" => o.explore_opts.ewin_kt = val(&mut i)?.parse::<f64>().ok().filter(|x| *x > 0.0).ok_or("--explore-ewin kT (energy window above the root)")?,
            "--explore-max" => o.explore_opts.max_minima = val(&mut i)?.parse::<usize>().ok().filter(|x| *x >= 1).ok_or("--explore-max N (minima)")?,
            "--explore-normal" => o.explore_opts.min_normal = val(&mut i)?.parse::<f64>().ok().filter(|x| (0.0..=1.0).contains(x)).ok_or("--explore-normal F (0 .. 1)")?,
            "--explore-iter" => o.explore_opts.search.max_climb = val(&mut i)?.parse::<usize>().ok().filter(|x| *x >= 10).ok_or("--explore-iter N (iterations of a saddle search)")?,
            "--mode-string" => {
                let v = val(&mut i)?;
                let e = "--mode-string K[,IMAGES[,ITERS]] (mode number 1 .. 12, images besides the member, default 62, string iterations, default 50)";
                let p: Vec<usize> = v.split(',').map(|x| x.trim().parse::<usize>()).collect::<Result<_, _>>().map_err(|_| e)?;
                if p.is_empty() || p[0] < 1 || p[0] > 12 || p.len() > 3 {
                    return Err(e.into());
                }
                o.mode_string = Some((p[0], p.get(1).copied().unwrap_or(62).max(8), p.get(2).copied().unwrap_or(50)));
            }
            "--invert" => {
                let v = val(&mut i)?;
                let e = "--invert auto|ball|X,Y,Z (centre of the inversion; auto: least distortion, ball: largest inscribed ball)";
                o.invert_ball = v == "ball";
                o.invert = Some(if v == "auto" || v == "ball" {
                    None
                } else {
                    let c: Vec<f64> = v.split(',').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| e)?;
                    if c.len() != 3 || !c.iter().all(|x| x.is_finite()) {
                        return Err(e.into());
                    }
                    Some([c[0], c[1], c[2]])
                });
            }
            "--string" => o.string = Some((val(&mut i)?.parse().map_err(|_| "--string N (iterations)")?, true)),
            "--other-grid" => o.other_grid = true,
            "--langevin" => {
                let v = val(&mut i)?;
                let e = "--langevin N[,dt] (N steps; dt the start step, default the MMC-equivalent 0.0065^2 / (96 kT))";
                let (a, b) = v.split_once(',').map_or((v.as_str(), None), |(a, b)| (a, Some(b)));
                o.langevin = Some(a.parse().ok().filter(|n: &usize| *n > 0).ok_or(e)?);
                if let Some(b) = b {
                    o.lset.dt = b.parse().ok().filter(|x: &f64| *x > 0.0).ok_or(e)?;
                }
            }
            "--mala" => {
                o.lset.mala = match val(&mut i)?.as_str() {
                    "on" => true,
                    "off" => false,
                    _ => return Err("--mala on|off".into()),
                }
            }
            "--seed" => o.lset.seed = val(&mut i)?.parse().map_err(|_| "--seed S (integer)")?,
            "--langevin-burnin" => o.lset.burnin = Some(val(&mut i)?.parse().map_err(|_| "--langevin-burnin B (steps)")?),
            "--langevin-snap" => {
                o.lset.snap_every = val(&mut i)?.parse().map_err(|_| "--langevin-snap K (steps between $LCh snapshots; 0: none)")?;
                o.lsnap = true;
            }
            "--langevin-sample" => o.lset.sample_every = val(&mut i)?.parse::<usize>().ok().filter(|k| *k > 0).ok_or("--langevin-sample K (steps between samples)")?,
            "--langevin-adapt" => {
                o.lset.adapt = match val(&mut i)?.as_str() {
                    "on" => true,
                    "off" => false,
                    _ => return Err("--langevin-adapt on|off".into()),
                }
            }
            "--langevin-precond" => {
                o.lset.mobility_c = match val(&mut i)?.as_str() {
                    "auto" => None,
                    "plain" => Some(1.0),
                    _ => return Err("--langevin-precond auto|plain".into()),
                }
            }
            "--rho" => o.lset.rho = Some(val(&mut i)?.parse::<f64>().ok().filter(|x| *x >= 0.0).ok_or("--rho X (penalty factor of the Area / Volume constraints)")?),
            "--snapshot-hours" => memrbcv_core::autosave::set_interval_hours(val(&mut i)?.parse::<f64>().ok().filter(|x| *x >= 0.0).ok_or("--snapshot-hours H (hours of computation between snapshots; 0: none)")?),
            "--spicules" => {
                let v = val(&mut i)?;
                let (_, u) = memrbcv_core::spicules::defaults();
                match v.as_str() {
                    "both" => memrbcv_core::spicules::set_defaults(true, u),
                    "pos" => memrbcv_core::spicules::set_defaults(false, u),
                    _ => return Err("--spicules both|pos".into()),
                }
            }
            "--spicule-umbilic" => {
                let u = val(&mut i)?.parse::<f64>().ok().filter(|x| x.is_finite()).ok_or("--spicule-umbilic T (largest |k1 - k2| / |k1 + k2| at a tip; 0: no test)")?;
                let (b, _) = memrbcv_core::spicules::defaults();
                memrbcv_core::spicules::set_defaults(b, u);
            }
            "--fix-c" => memrbcv_core::set_c_mode(memrbcv_core::CMode::parse(&val(&mut i)?).ok_or("--fix-c auto|on|off")?),
            "--precision" => {
                let v = val(&mut i)?;
                let e = "--precision double|mixed[:G] (G: |Gp| below which float64 is used, default 1e-3)";
                let (k, g) = v.split_once(':').map_or((v.as_str(), None), |(a, b)| (a, Some(b)));
                let g = match g {
                    Some(x) => Some(x.parse::<f64>().ok().filter(|x| *x >= 0.0).ok_or(e)?),
                    None => None,
                };
                match k {
                    "double" | "float64" => memrbcv_core::geom::set_precision_mixed(false, g),
                    "mixed" => memrbcv_core::geom::set_precision_mixed(true, g),
                    _ => return Err(e.into()),
                }
            }
            "--string-perp" => match val(&mut i)?.as_str() {
                "on" => memrbcv_core::string::set_string_perp(true),
                "off" => memrbcv_core::string::set_string_perp(false),
                _ => return Err("--string-perp on|off".into()),
            },
            "--string-hsteps" => {
                let v = val(&mut i)?;
                let e = "--string-hsteps n,k (n levels of insertions, each followed by k string iterations; k is required)";
                let (a, b) = v.split_once(',').ok_or(e)?;
                let (n, k): (usize, usize) = (a.trim().parse().map_err(|_| e)?, b.trim().parse().map_err(|_| e)?);
                if n == 0 || k == 0 {
                    return Err(e.into());
                }
                o.hsteps = Some((n, k));
            }
            "--string-continue" => o.string = Some((val(&mut i)?.parse().map_err(|_| "--string-continue N (iterations)")?, false)),
            "--string-climb" => {
                o.string_climb = match val(&mut i)?.as_str() {
                    "on" => Some(true),
                    "off" => Some(false),
                    "auto" => None,
                    "multi" => {
                        memrbcv_core::string::set_multi_climb(true);
                        None
                    }
                    _ => return Err("--string-climb on|off|auto|multi".into()),
                }
            }
            "--weights" => {
                let v = val(&mut i)?;
                o.weights = Some(memrbcv_core::minimize::Weights::parse(&v).ok_or("--weights power0|power1|power2|physical|hessian|hessian-l")?);
            }
            "--temperature" => memrbcv_core::string::set_temperature(val(&mut i)?.parse().map_err(|_| "--temperature T (kelvin)")?),
            "--string-tol" => {
                // B: barrier change (kT), P: RMS profile change (kT), G: |Gp| of the climbing image[, W: window]
                let v: Vec<f64> = val(&mut i)?.split(',').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| "--string-tol B,P,G[,W] (e.g. 1e-3,0.1,1e-4,5)")?;
                if v.len() < 3 {
                    return Err("--string-tol B,P,G[,W] (e.g. 1e-3,0.1,1e-4,5)".into());
                }
                o.string_tol = memrbcv_core::string::StringTol { barrier_kt: v[0], profile_kt: v[1], g: v[2], window: v.get(3).map(|w| *w as usize).unwrap_or(5).max(1) };
            }
            "--string-images" => {
                o.string_images = val(&mut i)?.parse::<usize>().map_err(|_| "--string-images N")?.max(1);
                memrbcv_core::string::set_string_images(o.string_images);
            }
            "--insert-after" => {
                for x in val(&mut i)?.split([',', ' ', ';']).map(|x| x.trim()).filter(|x| !x.is_empty()) {
                    o.insert_after.push(x.parse().map_err(|_| format!("--insert-after: bad member number '{x}' (e.g. 1,3,5,7)"))?);
                }
            }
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
                } else {
                    o.more_files.push(PathBuf::from(s));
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
        let _ = writeln!(out, "(E in aJ; E_wo_C0 = E + K_b C0 C - 1/2 K_b C0^2 A; v = reduced volume; |Gp| = Sobolev gradient (weights of the object or recomputed) projected on the Area/Volume tangent space)");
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
#[cfg(any(target_os = "linux", target_os = "macos"))]
use memrbcv_core::linview as gui;

fn run() -> i32 {
    let o = match parse_args() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    #[cfg(any(windows, target_os = "linux", target_os = "macos"))]
    let file = o.file.clone().or_else(|| if o.window && o.png.is_none() && o.obj.is_none() && o.steps.is_none() && o.overall.is_none() { gui::pick_file() } else { None });
    #[cfg(not(any(windows, target_os = "linux", target_os = "macos")))]
    let file = o.file.clone();
    let Some(file) = file else {
        if o.window && o.png.is_none() {
            #[cfg(any(windows, target_os = "linux", target_os = "macos"))]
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
            #[cfg(any(windows, target_os = "linux", target_os = "macos"))]
            if o.window && o.png.is_none() {
                gui::message_box("MemRBCV viewer", &format!("{}\n\n{e}", file.display()));
            }
            return 1;
        }
    };
    let mut doc = doc;
    // snapshots after every few hours of computation, next to the input file
    memrbcv_core::autosave::set_base(Some(file.clone()));
    // several files: one chain, the members of each further file appended in order
    for f in &o.more_files {
        let other = match Doc::from_path(f) {
            Ok(d) => d,
            Err(e) => {
                eprintln!("error: {e}");
                return 1;
            }
        };
        let stem = f.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default();
        let tag: String = format!("join-{stem}").chars().map(|c| if c.is_ascii_alphanumeric() || c == '.' || c == '-' || c == '_' { c } else { '_' }).collect();
        match doc.append_from(&other, &tag) {
            Ok(d) => {
                let n0 = doc.n_shapes();
                if other.set.as_ref().map_or(false, |o| o.par.values() != doc.set.as_ref().map(|s| s.par.values()).unwrap_or_default() || o.aref != doc.set.as_ref().map(|s| s.aref).unwrap_or_default()) {
                    println!("note: {} has other parameters or SEN reference; those of {} are used", other.name, doc.name);
                }
                println!("joined {}: member(s) {} .. {} of the chain (C0 {})", other.name, n0 + 1, d.n_shapes(), (n0..d.n_shapes()).map(|j| memrbcv_core::rser::fmt_g(d.c0(j))).collect::<Vec<_>>().join(", "));
                doc = Arc::new(d);
            }
            Err(e) => {
                eprintln!("error: {e}");
                return 1;
            }
        }
    }
    if let Some(spec) = &o.keep {
        match keep_members(&doc, spec) {
            Ok((sel, tag)) => match doc.keep(&sel, &tag) {
                Ok(d) => {
                    println!("--keep {spec}: {} of {} members kept: {}", sel.len(), doc.n_shapes(), sel.iter().map(|j| format!("{} (C0 {})", j + 1, memrbcv_core::rser::fmt_g(doc.c0(*j)))).collect::<Vec<_>>().join(", "));
                    doc = Arc::new(d);
                }
                Err(e) => {
                    eprintln!("error: --keep {spec}: {e}");
                    return 2;
                }
            },
            Err(e) => {
                eprintln!("error: --keep {spec}: {e}");
                return 2;
            }
        }
    }
    if let Some(centre) = o.invert {
        let mut d2 = doc.clone();
        for j in 0..doc.n_shapes() {
            match d2.invert_member_ex(j, centre, !o.invert_ball) {
                Ok(info) => {
                    let (c, r, av, vred) = (info.centre, info.r, info.targets, info.v_red);
                    println!("{}: {} about ({}, {}, {}), r = {}: C0 -> {}, reduced volume {} (targets A {}, V {})", d2.shape_label(j), if info.back { "inverted back (recorded inversion undone)" } else { "inverted" }, memrbcv_core::rser::fmt_g(c[0]), memrbcv_core::rser::fmt_g(c[1]), memrbcv_core::rser::fmt_g(c[2]), memrbcv_core::rser::fmt_g(r), memrbcv_core::rser::fmt_g(d2.c0(j)), memrbcv_core::rser::fmt_g(vred), memrbcv_core::rser::fmt_g(av[0]), memrbcv_core::rser::fmt_g(av[1]));
                    if let Ok(nd) = d2.with_targets(j, av, None) {
                        d2 = Arc::new(nd);
                    }
                }
                Err(e) => {
                    eprintln!("error: --invert: {}: {e}", d2.shape_label(j));
                    return 2;
                }
            }
        }
        doc = d2;
    }
    if !o.insert_after.is_empty() {
        // one after the other, in the given order: each number refers to the chain after the insertions before
        // it, so "1,3,5,7" halves every interval of a 5-member chain
        for &k in &o.insert_after {
            if k == 0 {
                eprintln!("error: --insert-after: members are numbered from 1");
                return 2;
            }
            match doc.insert_after(k - 1) {
                Ok(d) => {
                    println!("inserted member {} / {} between {k} and {}: C0 = {}", k + 1, d.n_shapes(), k + 2, memrbcv_core::rser::fmt_g(d.c0(k)));
                    doc = Arc::new(d);
                }
                Err(e) => {
                    eprintln!("error: --insert-after {k}: {e}");
                    return 1;
                }
            }
        }
    }
    if o.other_grid {
        match doc.toggle_grid() {
            Ok(info) => println!("energy grid: {}", info.split(", ").next().unwrap_or("")),
            Err(e) => {
                eprintln!("error: --other-grid: {e}");
                return 1;
            }
        }
    }
    if let Some(w) = &o.weights {
        let t0 = std::time::Instant::now();
        match doc.recompute_weights(w, &|t: &str| eprintln!("  {t}"), &|| false) {
            Ok(m) => println!("{m} ({:.1} s){}", t0.elapsed().as_secs_f64(), if doc.weights_saveable() { "" } else { "; not stored on saving (no $basis in this object)" }),
            Err(e) => {
                eprintln!("error: --weights: {e}");
                return 1;
            }
        }
    }
    if !o.insert_after.is_empty() || o.keep.is_some() || o.weights.is_some() {
        if o.steps.is_none() && o.overall.is_none() && o.string.is_none() && o.hsteps.is_none() {
            if let Some(f) = &o.save_object {
                return match doc.save_object(f) {
                    Ok(_) => {
                        println!("written {} ({} members: {} inserted, {} removed)", f.display(), doc.n_shapes(), doc.n_inserted(), doc.n_removed());
                        0
                    }
                    Err(e) => {
                        eprintln!("error: {e}");
                        1
                    }
                };
            }
        }
    }
    if let Some(n) = o.langevin {
        return langevin_process(&doc, &file, n, &o);
    }
    if o.fit_params {
        println!("EXPERIMENTAL tool (--fit-params): the results are not validated");
        let j = o.shape.saturating_sub(1).min(doc.n_shapes().saturating_sub(1));
        return match doc.fit_parameters(j) {
            Ok(f) => {
                println!("{}: {}", doc.shape_label(j), f.table());
                0
            }
            Err(e) => {
                eprintln!("error: --fit-params: {e}");
                1
            }
        };
    }
    if let Some(dir) = &o.explore {
        let j = o.shape.saturating_sub(1).min(doc.n_shapes().saturating_sub(1));
        let stop = || false;
        return match memrbcv_core::explore::run(&doc, j, dir, &o.explore_opts, &|m| println!("{m}"), &stop) {
            Ok(_) => 0,
            Err(e) => {
                eprintln!("error: --explore: {e}");
                1
            }
        };
    }
    if let Some((k, nimg, iters)) = o.mode_string {
        println!("EXPERIMENTAL tool (--mode-string): the results are not validated");
        let j = o.shape.saturating_sub(1).min(doc.n_shapes().saturating_sub(1));
        println!("{}: the 12 lowest modes ...", doc.shape_label(j));
        let modes = match doc.low_modes(j, 12, 90, &|_, _| {}, &|| false) {
            Ok(m) if m.len() >= k => m,
            Ok(_) => {
                eprintln!("error: --mode-string: fewer than {k} modes");
                return 2;
            }
            Err(e) => {
                eprintln!("error: --mode-string: {e}");
                return 2;
            }
        };
        for (i, m) in modes.iter().enumerate() {
            println!("  mode {:>2}  mu {:>12.5e}  residual {:.1e}{}", i + 1, m.mu, m.resid, if i + 1 == k { "   <- followed" } else { "" });
        }
        let last = std::sync::Mutex::new(std::time::Instant::now());
        let r = doc.mode_string(j, &modes[k - 1].v, k, nimg, iters, &memrbcv_core::string::SearchOpts::default(), &|m| {
            let mut t = last.lock().unwrap();
            if t.elapsed().as_secs_f64() > 10.0 {
                *t = std::time::Instant::now();
                println!("{m}");
            }
        }, &|| false, &|_, _| {}, &|_| {});
        return match r {
            Ok((nd, rep)) => {
                println!("{rep}");
                let out = o.save_object.clone().unwrap_or_else(|| memrbcv_core::mode_string_path(&file, k, nd.object_ext()));
                match nd.save_object(&out) {
                    Ok(_) => {
                        println!("written {}", out.display());
                        0
                    }
                    Err(e) => {
                        eprintln!("error: {}: {e}", out.display());
                        1
                    }
                }
            }
            Err(e) => {
                eprintln!("error: --mode-string: {e}");
                1
            }
        };
    }
    if let Some((iters, new)) = o.string {
        return string_process(doc, &file, iters, new, o.string_images, o.string_climb, &o.string_tol, o.hsteps, &o);
    }
    if let Some(h) = o.hsteps {
        return string_process(doc, &file, 0, false, o.string_images, o.string_climb, &o.string_tol, Some(h), &o);
    }
    if let Some(cmd) = &o.overall {
        return overall_process(&doc, &file, cmd);
    }
    if let Some(seq) = &o.steps {
        let ops = match parse_seq(seq, "--steps") {
            Ok(x) => x,
            Err(e) => {
                eprintln!("error: {e}");
                return 2;
            }
        };
        let mut j = o.shape.clamp(1, doc.n_shapes().max(1)) - 1;
        // the model stays the same when members are inserted
        let doc_mm = doc.clone();
        let Some(mm) = doc_mm.min_model() else {
            eprintln!("error: no shape to minimise");
            return 1;
        };
        let pr = |r: &memrbcv_core::minimize::TraceRow| println!("{:>4} {:<10} E/Es {:.10}  |Gp| {:.4e}  max|c| {:.2e}  {:>7.2}s  {}", r.step, r.method, r.e_es, r.gpn, r.cmax, r.seconds, r.info);
        // start minimising member j: its session, targets and start row
        let begin = |doc: &Arc<Doc>, j: usize| -> Option<Arc<std::sync::Mutex<memrbcv_core::minimize::Session>>> {
            println!("minimising {} (C0 {}) on {}", doc.shape_label(j), memrbcv_core::rser::fmt_g(doc.c0(j)), mm.info);
            let sa = doc.session(j)?;
            let ses = sa.lock().unwrap();
            println!("target Area {} Volume {} ({})", ses.target[0], ses.target[1], if ses.target_from_file { "$target" } else { "current values" });
            if let Some(c) = ses.target_c {
                println!("third constraint: C = {c} ({})", if memrbcv_core::c_mode() == memrbcv_core::CMode::On { "--fix-c on".to_string() } else { format!("inner frame {} of a chain with equal C0", j + 1) });
            }
            pr(ses.trace.last().unwrap());
            let mut ses = ses;
            if ses.tips.is_empty() {
                record_tips(doc, j, &mut ses);
            }
            drop(ses);
            Some(sa)
        };
        let Some(mut ses_arc) = begin(&doc, j) else { return 1 };
        for op in ops {
            match op {
                Op::Insert(k) => {
                    // insert after member k (default: after the one being minimised) from the current coefficients;
                    // the following steps minimise the new member
                    let k = k.unwrap_or(j + 1);
                    doc.set_coef(j, Some(ses_arc.lock().unwrap().a.clone()));
                    match doc.insert_after(k - 1) {
                        Ok(d) => {
                            doc = Arc::new(d);
                            println!("inserted member {} / {} between {k} and {} (C0 and coefficients: means of the two)", k + 1, doc.n_shapes(), k + 2);
                            j = k;
                            let Some(sa) = begin(&doc, j) else { return 1 };
                            ses_arc = sa;
                        }
                        Err(e) => eprintln!("I{k}: {e}"),
                    }
                }
                Op::Extend(at_end) => {
                    // add a member at the end / start from the boundary member; the following steps minimise it
                    doc.set_coef(j, Some(ses_arc.lock().unwrap().a.clone()));
                    match doc.extend_chain_by(at_end, Some(0.05)) {
                        Ok(d) => {
                            doc = Arc::new(d);
                            let n = doc.n_shapes();
                            j = if at_end { n - 1 } else { 0 };
                            println!("added member {} / {n} {} (C0 {} = boundary C0 {} 0.05, coefficients of the boundary member)", j + 1, if at_end { "after the last" } else { "before the first" }, memrbcv_core::rser::fmt_g(doc.c0(j)), if at_end { "+" } else { "-" });
                            let Some(sa) = begin(&doc, j) else { return 1 };
                            ses_arc = sa;
                        }
                        Err(e) => eprintln!("{}: {e}", if at_end { "A" } else { "a" }),
                    }
                }
                Op::Select(k) => {
                    // continue with member k: the current one keeps its coefficients
                    if k > doc.n_shapes() {
                        eprintln!("x{k}: the chain has {} members", doc.n_shapes());
                        continue;
                    }
                    doc.set_coef(j, Some(ses_arc.lock().unwrap().a.clone()));
                    j = k - 1;
                    let Some(sa) = begin(&doc, j) else { return 1 };
                    ses_arc = sa;
                }
                Op::Step(count, k) => {
                    let quiet = |_: &str| {};
                    let _work = memrbcv_core::autosave::Work::new();
                    let mut ses = ses_arc.lock().unwrap();
                    for _ in 0..count {
                        if ses.converged() {
                            println!("     |Gp| below {:.1e}: no further {k} steps", memrbcv_core::minimize::gp_tol());
                            break;
                        }
                        let r = match k {
                            's' => ses.prsd_step(&mm, &quiet),
                            'S' => ses.prsd_bb(&mm, &quiet),
                            'n' => ses.newton_fd(&mm, &quiet),
                            _ => ses.newton_exact(&mm, &quiet),
                        };
                        record_tips(&doc, j, &mut ses);
                        pr(&r);
                        // snapshot after every few hours of computation (with the session unlocked)
                        if memrbcv_core::autosave::due() {
                            doc.set_coef(j, Some(ses.a.clone()));
                            drop(ses);
                            doc.autosave_if_due();
                            ses = ses_arc.lock().unwrap();
                        }
                    }
                }
            }
        }
        doc.set_coef(j, Some(ses_arc.lock().unwrap().a.clone()));
        #[cfg(any(windows, target_os = "linux", target_os = "macos"))]
        if o.show {
            gui::run_window(Some(doc.clone()), o.field, j, o.theta, o.phi, Some(file.clone()), o.plot);
            return 0;
        }
        if let Some(f) = &o.save_object {
            match doc.save_object(f) {
                Ok(k) if doc.restructured() => println!("written {} ({} members: {} inserted, {} removed, {k} with new coefficients)", f.display(), doc.n_shapes(), doc.n_inserted(), doc.n_removed()),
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
    if let Some((fib, out)) = &o.obj {
        let j = o.shape.clamp(1, doc.n_shapes().max(1)) - 1;
        return match doc.obj_mesh(j, *fib) {
            Ok((text, desc)) => match std::fs::write(out, text) {
                Ok(_) => {
                    println!("written {} ({desc})", out.display());
                    0
                }
                Err(e) => {
                    eprintln!("error: {}: {e}", out.display());
                    1
                }
            },
            Err(e) => {
                eprintln!("error: --obj: {e}");
                1
            }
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
    #[cfg(any(windows, target_os = "linux", target_os = "macos"))]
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
                println!("(E in aJ; E_wo_C0 = E + K_b C0 C - 1/2 K_b C0^2 A; v = reduced volume; |Gp| = Sobolev gradient (weights of the object or recomputed) projected on the Area/Volume tangent space)");
            }
        });
        gui::run_window(Some(doc), o.field, o.shape.saturating_sub(1), o.theta, o.phi, Some(file), o.plot);
    }
    #[cfg(not(any(windows, target_os = "linux", target_os = "macos")))]
    {
        print_doc(&doc, &o);
        eprintln!("(no 3D window on this platform; use --png)");
    }
    0
}

/// one item of a step sequence
#[derive(Clone, Copy, Debug)]
enum Op {
    /// count x key (s, S, n, N)
    Step(u64, char),
    /// insert a member after member k (1-based, numbering of the chain at that point); None: after the current one
    Insert(Option<usize>),
    /// add a copy of the last member after it with C0 + 0.05 (true, "A" = Ctrl+Shift+A) or of the first member
    /// before it with C0 - 0.05 (false, "a" = Ctrl+A)
    Extend(bool),
    /// select member k (1-based) for the following steps ("x19"; --steps only)
    Select(usize),
}

/// parse "I10,9000S,20N" (items separated by commas / blanks; a count before s, S, n, N repeats it, as typed in
/// the window; "I<k>" inserts a member between k and k + 1)
fn parse_seq(cmd: &str, opt: &str) -> Result<Vec<Op>, String> {
    let mut out = Vec::new();
    for item in cmd.split([',', ' ', ';']).map(|x| x.trim()).filter(|x| !x.is_empty()) {
        if let Some(rest) = item.strip_prefix(['I', 'i']) {
            let k = if rest.is_empty() {
                None
            } else {
                let k: usize = rest.parse().map_err(|_| format!("{opt}: bad member number in '{item}'"))?;
                if k == 0 {
                    return Err(format!("{opt}: '{item}': members are numbered from 1"));
                }
                Some(k)
            };
            out.push(Op::Insert(k));
            continue;
        }
        if let Some(rest) = item.strip_prefix(['x', 'X']) {
            let k: usize = rest.parse().map_err(|_| format!("{opt}: bad member number in '{item}' (e.g. x19)"))?;
            if k == 0 {
                return Err(format!("{opt}: '{item}': members are numbered from 1"));
            }
            out.push(Op::Select(k));
            continue;
        }
        if let Some(rest) = item.strip_suffix(['A', 'a']) {
            let c: usize = if rest.is_empty() { 1 } else { rest.parse().map_err(|_| format!("{opt}: bad count in '{item}'"))? };
            for _ in 0..c {
                out.push(Op::Extend(item.ends_with('A')));
            }
            continue;
        }
        let k = item.chars().last().unwrap();
        if !matches!(k, 's' | 'S' | 'n' | 'N') {
            return Err(format!("{opt}: '{item}' must be a step (s, S, n, N with optional count) or I<k>"));
        }
        let num = &item[..item.len() - 1];
        let c: u64 = if num.is_empty() { 1 } else { num.parse().map_err(|_| format!("{opt}: bad count in '{item}'"))? };
        if c > 0 {
            out.push(Op::Step(c, k));
        }
    }
    if out.is_empty() {
        return Err(format!("{opt}: no steps"));
    }
    Ok(out)
}

fn step_name(k: char) -> &'static str {
    match k {
        's' => "PRSD step",
        'S' => "PRSD_BB (10 steps)",
        'n' => "Newton FD",
        _ => "Newton exact HVP",
    }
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

/// minimise every chain member with the step groups between insertions, insert members where I<k> stands, and
/// save the whole object (key V) after each member and at the end
fn overall_process(doc0: &Arc<Doc>, file: &std::path::Path, cmd: &str) -> i32 {
    let seq = match parse_seq(cmd, "--overall-command") {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    if seq.iter().any(|o| matches!(o, Op::Select(_))) {
        eprintln!("error: --overall-command: x<k> (select a member) only applies to --steps; the overall process runs all members");
        return 2;
    }
    if seq.iter().any(|o| matches!(o, Op::Insert(None))) {
        eprintln!("error: --overall-command: I needs a member number, e.g. I10 (insert between 10 and 11)");
        return 2;
    }
    let mut doc = doc0.clone();
    let Some(mm) = doc0.min_model() else {
        eprintln!("error: no shape to minimise");
        return 1;
    };
    if !doc.can_save_object() {
        eprintln!("error: this format (qdata) cannot be written back");
        return 1;
    }
    let out = overall_path(&doc.tagged_path(file), cmd, doc.object_ext());
    println!("overall process: {} member(s) of {} on {}", doc.n_shapes(), doc.name, mm.info);
    let desc: Vec<String> = seq
        .iter()
        .map(|o| match o {
            Op::Step(c, k) => format!("{c} x {}", step_name(*k)),
            Op::Insert(k) => format!("insert a member after member {}", k.unwrap_or(0)),
            Op::Extend(true) => "add a copy of the last member with C0 + 0.05".to_string(),
            Op::Extend(false) => "add a copy of the first member with C0 - 0.05".to_string(),
            Op::Select(k) => format!("select member {k}"),
        })
        .collect();
    println!("command {cmd}: {}", desc.join(", then "));
    println!("output: {}", out.display());
    let t_all = std::time::Instant::now();
    // split into stages: step groups run on every member; insertions between them
    let mut stage: Vec<(u64, char)> = Vec::new();
    let mut ops = seq.clone();
    ops.push(Op::Insert(Some(0))); // end marker
    let n_ops = ops.len();
    for (oi, op) in ops.into_iter().enumerate() {
        match op {
            Op::Step(c, k) => stage.push((c, k)),
            Op::Select(_) => {}
            Op::Insert(_) | Op::Extend(_) => {
                if !stage.is_empty() {
                    if let Err(code) = run_stage(&doc, &mm, &stage, &out) {
                        return code;
                    }
                    stage.clear();
                }
                if oi + 1 == n_ops {
                    break;
                }
                let (res, k) = match op {
                    Op::Insert(k) => {
                        let k = k.unwrap_or(1);
                        (doc.insert_after(k - 1), k)
                    }
                    Op::Extend(at_end) => (doc.extend_chain_by(at_end, Some(0.05)), 0),
                    _ => unreachable!(),
                };
                match res {
                    Ok(d) => {
                        doc = Arc::new(d);
                        match op {
                            Op::Extend(at_end) => {
                                let j = if at_end { doc.n_shapes() - 1 } else { 0 };
                                println!("\n== added member {} / {} {}: C0 = {} (copy of the boundary member, C0 {} 0.05)", j + 1, doc.n_shapes(), if at_end { "after the last" } else { "before the first" }, memrbcv_core::rser::fmt_g(doc.c0(j)), if at_end { "+" } else { "-" });
                            }
                            _ => println!("\n== inserted member {} / {} between {k} and {}: C0 = {} (means of the two)", k + 1, doc.n_shapes(), k + 2, memrbcv_core::rser::fmt_g(doc.c0(k))),
                        }
                        if let Err(e) = doc.save_object(&out) {
                            eprintln!("error: {}: {e}", out.display());
                            return 1;
                        }
                    }
                    Err(e) => {
                        eprintln!("error: {}: {e}", if k > 0 { format!("I{k}") } else { "A / a".into() });
                        return 1;
                    }
                }
            }
        }
    }
    let csv = out.with_extension("csv");
    if let Err(e) = final_report(&doc, &csv, cmd) {
        eprintln!("error: {}: {e}", csv.display());
    }
    println!("done in {:.1} s: {} ({} members{})", t_all.elapsed().as_secs_f64(), out.display(), doc.n_shapes(), if doc.restructured() { format!(": {} inserted, {} removed", doc.n_inserted(), doc.n_removed()) } else { String::new() });
    0
}

/// one stage of the overall process: the step groups on every member, a checkpoint save after each
fn run_stage(doc: &Arc<Doc>, mm: &memrbcv_core::minimize::MinModel, stage: &[(u64, char)], out: &std::path::Path) -> Result<(), i32> {
    let n = doc.n_shapes();
    let _work = memrbcv_core::autosave::Work::new();
    let mut summary: Vec<String> = Vec::new();
    for j in 0..n {
        let Some(ses_arc) = doc.session(j) else { continue };
        let mut ses = ses_arc.lock().unwrap();
        let t0 = std::time::Instant::now();
        let first = ses.trace.last().cloned().unwrap_or_else(|| ses.trace[0].clone());
        println!("\n== {} (C0 {}){}{}: start E/Es {:.10}  |Gp| {:.4e}", doc.shape_label(j), memrbcv_core::rser::fmt_g(doc.c0(j)), if doc.is_inserted(j) { ", inserted" } else { "" }, if ses.target_c.is_some() { ", constraints A, V, C" } else { "" }, first.e_es, first.gpn);
        if ses.tips.is_empty() {
            record_tips(doc, j, &mut ses);
        }
        let quiet = |_: &str| {};
        // spicule tips are recorded every 2nd step of the member (counted over all groups) and after the last
        // step of each group
        let mut nstep: u64 = 0;
        'groups: for &(count, k) in stage {
            // a progress line about every 5 % of a long group, and the last step
            // a progress line after every step of short groups, about every 1 % of long ones, and the last step
            let every = if count <= 50 { 1 } else { (count / 100).max(1) };
            for i in 1..=count {
                if ses.converged() {
                    println!("  |Gp| {:.4e} below {:.1e}: no further steps for this member", ses.trace.last().map_or(0.0, |r| r.gpn), memrbcv_core::minimize::gp_tol());
                    break 'groups;
                }
                let r = match k {
                    's' => ses.prsd_step(&mm, &quiet),
                    'S' => ses.prsd_bb(&mm, &quiet),
                    'n' => ses.newton_fd(&mm, &quiet),
                    _ => ses.newton_exact(&mm, &quiet),
                };
                nstep += 1;
                if nstep % 2 == 0 || i == count {
                    record_tips(doc, j, &mut ses);
                }
                if i % every == 0 || i == count {
                    let cd = memrbcv_core::autosave::countdown();
                    println!("  {k} {i:>6}/{count}  E/Es {:.10}  |Gp| {:.4e}  max|c| {:.2e}  {:>7.1}s  {}{}", r.e_es, r.gpn, r.cmax, t0.elapsed().as_secs_f64(), r.info, if cd.is_empty() { String::new() } else { format!("  ({cd})") });
                }
                if memrbcv_core::autosave::due() {
                    doc.set_coef(j, Some(ses.a.clone()));
                    drop(ses);
                    doc.autosave_if_due();
                    ses = ses_arc.lock().unwrap();
                }
                if !r.e_es.is_finite() || !r.gpn.is_finite() {
                    eprintln!("  non-finite energy or gradient: stopping this member");
                    break 'groups;
                }
            }
        }
        let last = ses.trace.last().cloned().unwrap_or(first.clone());
        // computing time of all recorded steps of the member: earlier runs in the file and this one
        let total = doc.stored_seconds(j) + ses.trace.iter().skip(1).map(|r| r.seconds).sum::<f64>();
        doc.set_coef(j, Some(ses.a.clone()));
        drop(ses);
        summary.push(format!("{:>4}{} {:>8}  {:.10}  {:.10}  {:.3e}  {:.3e}  {:>8.1}  {}", j + 1, if doc.is_inserted(j) { "*" } else { " " }, memrbcv_core::rser::fmt_g(doc.c0(j)), first.e_es, last.e_es, first.gpn, last.gpn, t0.elapsed().as_secs_f64(), memrbcv_core::ui::fmt_hms(total)));
        // checkpoint: the object with all members finished so far
        if let Err(e) = doc.save_object(out) {
            eprintln!("error: {}: {e}", out.display());
            return Err(1);
        }
        println!("  saved {} ({} of {n} member(s) done)", out.display(), j + 1);
    }
    println!("\nmember         C0  E/Es start     E/Es end       |Gp| start  |Gp| end    seconds   all runs   (* inserted)");
    for l in &summary {
        println!("{l}");
    }
    Ok(())
}

/// members selected by --keep ("C0:A,B" or "N:1,32,128" / "N:1-10,20"), 0-based, and the file-name tag
fn keep_members(doc: &Doc, spec: &str) -> Result<(Vec<usize>, String), String> {
    let (kind, list) = spec.split_once(':').ok_or("expected C0:A,B or N:LIST")?;
    let n = doc.n_shapes();
    let items: Vec<&str> = list.split([',', ' ', ';']).map(|x| x.trim()).filter(|x| !x.is_empty()).collect();
    let sel: Vec<usize> = match kind.trim().to_ascii_uppercase().as_str() {
        "C0" => {
            if items.len() != 2 {
                return Err("C0: needs two values A,B (the range A <= C0 <= B)".into());
            }
            let a: f64 = items[0].parse().map_err(|_| format!("bad number {}", items[0]))?;
            let b: f64 = items[1].parse().map_err(|_| format!("bad number {}", items[1]))?;
            let (lo, hi) = (a.min(b), a.max(b));
            let tol = 1e-12 * lo.abs().max(hi.abs()).max(1.0);
            (0..n).filter(|&j| doc.c0(j) >= lo - tol && doc.c0(j) <= hi + tol).collect()
        }
        "N" => {
            let mut v = Vec::new();
            for it in &items {
                let (a, b) = match it.split_once('-') {
                    Some((a, b)) => (a, b),
                    None => (*it, *it),
                };
                let a: usize = a.trim().parse().map_err(|_| format!("bad member number {it}"))?;
                let b: usize = b.trim().parse().map_err(|_| format!("bad member number {it}"))?;
                if a == 0 || b < a || b > n {
                    return Err(format!("member {it} is not in 1 .. {n}"));
                }
                v.extend(a - 1..b);
            }
            v
        }
        _ => return Err("expected C0:A,B or N:LIST".into()),
    };
    if sel.is_empty() {
        return Err(format!("no member selected (C0 of the chain: {} .. {})", memrbcv_core::rser::fmt_g(doc.c0(0)), memrbcv_core::rser::fmt_g(doc.c0(n.saturating_sub(1)))));
    }
    let tag: String = format!("keep-{}_{}", kind.trim(), items.join("_")).chars().map(|c| if c.is_ascii_alphanumeric() || c == '.' || c == '-' || c == '_' { c } else { '_' }).collect();
    Ok((sel, tag))
}

/// spicule tips of member j after the last step (recorded with the trace; saved as $spicule_tracks)
fn record_tips(doc: &Doc, j: usize, ses: &mut memrbcv_core::minimize::Session) {
    doc.set_coef(j, Some(ses.a.clone()));
    if let Some(sp) = doc.spicules(j) {
        let k = ses.trace.len();
        ses.tips.resize(k, None);
        ses.tips[k - 1] = Some(sp.tips_uv.clone());
    }
}

/// final state of all members after the overall process, recomputed from the final coefficients: printed as a table
/// and written to `csv`
fn final_report(doc: &Doc, csv: &std::path::Path, cmd: &str) -> std::io::Result<()> {
    use std::io::Write;
    let n = doc.n_shapes();
    let head = format!("member,C0,inserted,E_aJ,E_wo_C0,E_Es,Wb,W_H,W_ADE,Ws,Area,Volume,v,C,G,Gp,Gp_eucl,Gp_minimiser,max_c,Nsp,{},steps,seconds", Doc::REGION_COLS.join(","));
    let mut rows: Vec<String> = Vec::with_capacity(n);
    println!("\nfinal state (recomputed):");
    println!("member        C0  E_aJ                 E_wo_C0              E/Es           |G|         |Gp|        |Gp|eucl    |Gp| min.   max|c|     Nsp{}  steps", Doc::REGION_HEAD);
    for j in 0..n {
        let Some(v) = doc.view(j) else { continue };
        let e = &v.energy;
        let g = doc.grad(j).unwrap_or_default();
        let nsp = doc.spicules(j).map(|s| s.n as i64).unwrap_or(-1);
        // minimiser view: |Gp| with all constraints of the member (incl. C), max|c|, steps and time of this run
        let (gpm, cmax, steps, secs) = match doc.session(j).and_then(|s| s.lock().ok().map(|g| (g.trace.last().map(|r| (r.gpn, r.cmax)), g.trace.len().saturating_sub(1), g.trace.iter().skip(1).map(|r| r.seconds).sum::<f64>()))) {
            Some((Some((gp, c)), st, sec)) => (gp, c, st, sec.max(0.0) + 0.0),
            _ => (f64::NAN, f64::NAN, 0, 0.0),
        };
        println!(
            "{:>4}{} {:>8}  {:<20} {:<20} {:<14.10} {:<11.4e} {:<11.4e} {:<11.4e} {:<11.4e} {:<10.2e} {:>4}{} {:>6}",
            j + 1,
            if doc.is_inserted(j) { "*" } else { " " },
            memrbcv_core::rser::fmt_g(doc.c0(j)),
            memrbcv_core::rser::fmt_sig(e.e, 15),
            memrbcv_core::rser::fmt_sig(doc.e_wo_c0(j, e.e, e.area, e.curv), 15),
            e.e_es,
            g.gn,
            g.gp,
            g.gp_euclid,
            gpm,
            cmax,
            nsp,
            doc.region_cells(j),
            steps
        );
        rows.push(format!(
            "{},{},{},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{}{},{},{:.3}",
            j + 1,
            doc.c0(j),
            doc.is_inserted(j) as i32,
            e.e,
            doc.e_wo_c0(j, e.e, e.area, e.curv),
            e.e_es,
            e.wb,
            e.w_h,
            e.w_ade,
            e.ws,
            e.area,
            e.volume,
            e.v_red,
            e.curv,
            g.gn,
            g.gp,
            g.gp_euclid,
            gpm,
            cmax,
            if nsp < 0 { "NA".to_string() } else { nsp.to_string() },
            doc.region_csv(j),
            steps,
            secs
        ));
    }
    let mut f = std::fs::File::create(csv)?;
    writeln!(f, "# MemRBCV viewer --overall-process {} of {}; energies in aJ; G, Gp, Gp_eucl: Sobolev norms with the Area/Volume constraints; Gp_minimiser: with all constraints of the member (incl. C); steps, seconds: this run; TCT {:.0} s", cmd, doc.name, doc.tct())?;
    writeln!(f, "{head}")?;
    for r in rows {
        writeln!(f, "{}", r.replace("NaN", "NA"))?;
    }
    println!("report written to {} (TCT {})", csv.display(), memrbcv_core::ui::fmt_hms(doc.tct()));
    Ok(())
}

/// --string / --string-continue: string iterations, then save the object and the energy profile
/// --string / --string-continue / --string-hsteps: the run goes on in a worker thread; Ctrl+O in the terminal (or
/// --show from the start) opens a window that shows it live; closing the window lets it continue in the terminal
fn string_process(doc: Arc<Doc>, file: &std::path::Path, iters: usize, new: bool, n_inner: usize, climb: Option<bool>, tol: &memrbcv_core::string::StringTol, hsteps: Option<(usize, usize)>, o: &Opts) -> i32 {
    use memrbcv_core::ui::LiveRun;
    let live = LiveRun::new(doc.clone());
    memrbcv_core::ui::set_live(Some(live.clone()));
    let (file2, tol2, l2) = (file.to_path_buf(), *tol, live.clone());
    let worker = std::thread::spawn(move || {
        let code = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| string_work(doc, &file2, iters, new, n_inner, climb, &tol2, hsteps, &l2))).unwrap_or(1);
        l2.finish(if code == 0 { "string run finished (see the terminal)".into() } else { "string run ended with an error (see the terminal)".into() });
        code
    });
    let key = term_key::start();
    let mut open = o.show && o.window;
    loop {
        if worker.is_finished() {
            break;
        }
        if open || key.swap(false, std::sync::atomic::Ordering::Relaxed) {
            open = false;
            term_key::pause();
            let d = live.doc.lock().unwrap().clone();
            gui::run_window(Some(d), o.field, 0, o.theta, o.phi, Some(file.to_path_buf()), o.plot);
            *live.notifier.lock().unwrap() = None;
            term_key::resume();
            if !worker.is_finished() {
                println!("window closed; the string run continues (Ctrl+O opens the window again)");
            }
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    term_key::stop();
    memrbcv_core::ui::set_live(None);
    worker.join().unwrap_or(1)
}

fn string_work(doc: Arc<Doc>, file: &std::path::Path, iters: usize, new: bool, n_inner: usize, climb: Option<bool>, tol: &memrbcv_core::string::StringTol, hsteps: Option<(usize, usize)>, live: &memrbcv_core::ui::LiveRun) -> i32 {
    let doc = if new {
        match doc.new_string(n_inner) {
            Ok(d) => {
                println!("new string: {} images between member 1 and member {} of {} (C constraint off)", n_inner, doc.n_shapes(), doc.name);
                let d = Arc::new(d);
                live.set_doc(d.clone(), format!("new string: {n_inner} images"));
                d
            }
            Err(e) => {
                eprintln!("error: --string: {e}");
                return 1;
            }
        }
    } else {
        doc
    };
    let base = doc.tagged_path(file);
    let stem = base.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "shape".into());
    let tag = match (hsteps, new) {
        (Some((n, k)), true) => format!("string-{iters}-h{n}x{k}"),
        (Some((n, k)), false) => format!("hstring-{n}x{k}"),
        (None, _) => format!("string-{iters}"),
    };
    let mut out = base.with_file_name(format!("{stem}-{tag}.{}", doc.object_ext()));
    let mut k = 2;
    while out.exists() {
        out = base.with_file_name(format!("{stem}-{tag}-{k}.{}", doc.object_ext()));
        k += 1;
    }
    let t0 = std::time::Instant::now();
    let (pi, pt) = memrbcv_core::string::parallel_layout(doc.n_shapes().saturating_sub(2));
    println!("parallel: {pi} image(s) at a time with {pt} thread(s) each ({} threads available); images move {}", memrbcv_core::geom::total_threads(), if memrbcv_core::string::string_perp() { "perpendicular to the path" } else { "along the full gradient (--string-perp off)" });
    if memrbcv_core::geom::precision_mixed() {
        println!("{}", memrbcv_core::ui::precision_line());
    }
    let progress = |_: &str| {};
    let after = |r: &memrbcv_core::string::StringResult| {
        live.publish(r, format!("string iteration {} (command line run; Esc stops)", r.iterations));
        let (imax, emax) = r.e.iter().enumerate().fold((0, f64::NEG_INFINITY), |m, (i, &e)| if e > m.1 { (i, e) } else { m });
        let gmax = r.gperp.iter().copied().fold(0.0, f64::max);
        println!(
            "  iteration {:>4}  max E {:.6} aJ at image {:>2} (s = {:.3})  barrier {:.6} aJ = {:.2} kT  dB {:.1e} kT  dE rms {:.1e} max {:.1e} kT  dX {:.1e}  max|g_perp| {:.2e}  L {:.3}{}{}  {:.0} s",
            r.iterations,
            emax,
            imax + 1,
            r.s.get(imax).copied().unwrap_or(0.0),
            emax - r.e[0].max(*r.e.last().unwrap_or(&r.e[0])),
            (emax - r.e[0].max(*r.e.last().unwrap_or(&r.e[0]))) / memrbcv_core::string::kt_aj(),
            r.d_barrier / memrbcv_core::string::kt_aj(),
            r.de_rms / memrbcv_core::string::kt_aj(),
            r.de_max / memrbcv_core::string::kt_aj(),
            r.dx_rel,
            gmax,
            r.length,
            format!("{}{}", r.climb.map(|c| format!("  climbing image {} |Gp| {:.2e}", c + 1, r.g_climb)).unwrap_or_default(), if r.mixed_images > 0 { format!("  f32: {} image(s)", r.mixed_images) } else { String::new() }),
            if r.converged { "  CONVERGED" } else { "" },
            t0.elapsed().as_secs_f64()
        );
        let cd = memrbcv_core::autosave::countdown();
        if !cd.is_empty() && r.iterations % 10 == 0 {
            println!("  ({cd})");
        }
    };
    let mut doc = doc;
    let mut r = None;
    // the plain run: a new string (also before a hierarchy), or --string-continue
    if new || hsteps.is_none() {
        r = match doc.run_string(iters, climb, tol, &progress, &after, &|| live.stopped()) {
            Ok(r) => Some(r),
            Err(e) => {
                eprintln!("error: {e}");
                return 1;
            }
        };
    }
    // hierarchy: per level a new member between every two neighbours (spline), then k string iterations
    if let Some((levels, k)) = hsteps {
        for lev in 1..=levels {
            if live.stopped() {
                println!("stopped before level {lev}");
                break;
            }
            let n0 = doc.n_shapes();
            doc = match doc.refine_string() {
                Ok(d) => Arc::new(d),
                Err(e) => {
                    eprintln!("error: --string-hsteps: {e}");
                    return 1;
                }
            };
            let (pi, pt) = memrbcv_core::string::parallel_layout(doc.n_shapes().saturating_sub(2));
            println!("level {lev} / {levels}: {n0} -> {} members (spline midpoints), {k} string iterations ({pi} image(s) at a time with {pt} thread(s) each)", doc.n_shapes());
            live.set_doc(doc.clone(), format!("level {lev} / {levels}: {n0} -> {} members", doc.n_shapes()));
            r = match doc.run_string(k, climb, tol, &progress, &after, &|| live.stopped()) {
                Ok(r) => Some(r),
                Err(e) => {
                    eprintln!("error: {e}");
                    return 1;
                }
            };
        }
    }
    let Some(r) = r else { return 1 };
    let kt = memrbcv_core::string::kt_aj();
    let e_ref = r.e[0].min(*r.e.last().unwrap_or(&r.e[0]));
    let emax = r.e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    println!("\nbarrier {:.6} aJ = {:.2} kT (T = {} K, kT = {:.6} aJ)", emax - r.e[0].max(*r.e.last().unwrap_or(&r.e[0])), (emax - r.e[0].max(*r.e.last().unwrap_or(&r.e[0]))) / kt, memrbcv_core::string::temperature(), kt);
    println!("\nenergy profile:\nimage        s          E_aJ             E_wo_C0          E/Es          E-Emin/kT  C          |g_perp|     Nsp{}", Doc::REGION_HEAD);
    let mut csv = format!("image,s,E_aJ,E_wo_C0,E_Es,dE_kT,C,C0,g_perp,Nsp,{}\n", Doc::REGION_COLS.join(","));
    for j in 0..r.e.len() {
        // the members' area is held at its target; C of the image from the string result
        let area = doc.view(j).map(|v| v.energy.area).unwrap_or(f64::NAN);
        let ewo = doc.e_wo_c0(j, r.e[j], area, r.c[j]);
        let nsp = doc.spicules(j).map_or("NA".to_string(), |s| s.n.to_string());
        println!("{:>5}{} {:>9.5}  {:<16} {:<16} {:<13.8} {:<10.3} {:<10.5} {:.3e} {:>6}{}", j + 1, if r.climb == Some(j) { "*" } else { " " }, r.s[j], memrbcv_core::rser::fmt_sig(r.e[j], 12), memrbcv_core::rser::fmt_sig(ewo, 12), r.e_es[j], (r.e[j] - e_ref) / kt, r.c[j], r.gperp.get(j).copied().unwrap_or(0.0), nsp, doc.region_cells(j));
        csv.push_str(&format!("{},{:.10},{:.15e},{:.15e},{:.15e},{:.6},{:.10e},{},{:.6e},{}{}\n", j + 1, r.s[j], r.e[j], ewo, r.e_es[j], (r.e[j] - e_ref) / kt, r.c[j], r.c0[j], r.gperp.get(j).copied().unwrap_or(0.0), nsp, doc.region_csv(j)));
    }
    match doc.save_object(&out) {
        Ok(_) => println!("saved {} ({} images, {} iterations)", out.display(), r.e.len(), r.iterations),
        Err(e) => eprintln!("error: {}: {e}", out.display()),
    }
    let csvp = out.with_extension("csv");
    if let Err(e) = std::fs::write(&csvp, csv) {
        eprintln!("error: {}: {e}", csvp.display());
    } else {
        println!("profile written to {}", csvp.display());
    }
    0
}

/// Ctrl+O typed in the terminal during a command-line string run (raw key input on the console)
#[cfg(unix)]
mod term_key {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Arc, Mutex};
    static ORIG: Mutex<Option<libc::termios>> = Mutex::new(None);
    static mut ORIG_SIG: Option<libc::termios> = None;

    extern "C" fn on_signal(sig: libc::c_int) {
        unsafe {
            if let Some(t) = (*std::ptr::addr_of!(ORIG_SIG)).as_ref() {
                libc::tcsetattr(0, libc::TCSANOW, t);
            }
            libc::signal(sig, libc::SIG_DFL);
            libc::raise(sig);
        }
    }

    fn raw() {
        if let Some(t) = *ORIG.lock().unwrap() {
            let mut r = t;
            r.c_lflag &= !(libc::ICANON | libc::ECHO);
            r.c_cc[libc::VMIN] = 1;
            r.c_cc[libc::VTIME] = 0;
            unsafe {
                libc::tcsetattr(0, libc::TCSANOW, &r);
            }
        }
    }

    /// start watching the terminal; the flag is set when Ctrl+O is typed
    pub fn start() -> Arc<AtomicBool> {
        let flag = Arc::new(AtomicBool::new(false));
        unsafe {
            if libc::isatty(0) != 1 {
                return flag;
            }
            let mut t: libc::termios = std::mem::zeroed();
            if libc::tcgetattr(0, &mut t) != 0 {
                return flag;
            }
            *ORIG.lock().unwrap() = Some(t);
            ORIG_SIG = Some(t);
            libc::signal(libc::SIGINT, on_signal as libc::sighandler_t);
            libc::signal(libc::SIGTERM, on_signal as libc::sighandler_t);
        }
        raw();
        println!("(Ctrl+O: show the string run in a window)");
        let f = flag.clone();
        std::thread::spawn(move || {
            let mut b = [0u8; 1];
            loop {
                let n = unsafe { libc::read(0, b.as_mut_ptr() as *mut libc::c_void, 1) };
                if n <= 0 {
                    break;
                }
                if b[0] == 0x0F {
                    f.store(true, Ordering::Relaxed);
                }
            }
        });
        flag
    }
    /// normal terminal while a window is open
    pub fn pause() {
        if let Some(t) = *ORIG.lock().unwrap() {
            unsafe {
                libc::tcsetattr(0, libc::TCSANOW, &t);
            }
        }
    }
    pub fn resume() {
        raw();
    }
    pub fn stop() {
        pause();
    }
}

#[cfg(windows)]
mod term_key {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::Arc;
    use windows_sys::Win32::System::Console::{GetConsoleMode, GetStdHandle, ReadConsoleInputW, INPUT_RECORD, KEY_EVENT, LEFT_CTRL_PRESSED, RIGHT_CTRL_PRESSED, STD_INPUT_HANDLE};

    pub fn start() -> Arc<AtomicBool> {
        let flag = Arc::new(AtomicBool::new(false));
        let h = unsafe { GetStdHandle(STD_INPUT_HANDLE) };
        let mut mode = 0u32;
        if h.is_null() || unsafe { GetConsoleMode(h, &mut mode) } == 0 {
            return flag;
        }
        println!("(Ctrl+O: show the string run in a window)");
        let f = flag.clone();
        let hv = h as usize;
        std::thread::spawn(move || loop {
            let mut rec: INPUT_RECORD = unsafe { std::mem::zeroed() };
            let mut n = 0u32;
            if unsafe { ReadConsoleInputW(hv as _, &mut rec, 1, &mut n) } == 0 {
                break;
            }
            if n == 1 && rec.EventType == KEY_EVENT as u16 {
                let k = unsafe { rec.Event.KeyEvent };
                if k.bKeyDown != 0 && k.wVirtualKeyCode == 0x4F && k.dwControlKeyState & (LEFT_CTRL_PRESSED | RIGHT_CTRL_PRESSED) != 0 {
                    f.store(true, Ordering::Relaxed);
                }
            }
        });
        flag
    }
    pub fn pause() {}
    pub fn resume() {}
    pub fn stop() {}
}

#[cfg(not(any(unix, windows)))]
mod term_key {
    pub fn start() -> std::sync::Arc<std::sync::atomic::AtomicBool> {
        std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false))
    }
    pub fn pause() {}
    pub fn resume() {}
    pub fn stop() {}
}

/// --langevin N: Langevin / MALA run on all members; progress, a summary per member, the result saved
fn langevin_process(doc: &Arc<Doc>, file: &std::path::Path, steps: usize, o: &Opts) -> i32 {
    let kt = memrbcv_core::string::kt_aj();
    let mut set = o.lset.clone();
    if !o.lsnap {
        set.snap_every = (steps / 100).max(1);
    }
    let n = doc.n_shapes();
    println!(
        "Langevin ({}): {steps} steps on {n} member(s), kT = {kt:.6} aJ (T = {} K), seed {}, {}{}",
        if set.mala { "MALA" } else { "unadjusted, ULA" },
        memrbcv_core::string::temperature(),
        set.seed,
        doc.weights_info(),
        if memrbcv_core::geom::precision_mixed() { ", mixed precision" } else { "" }
    );
    let (pi, pt) = memrbcv_core::string::parallel_layout(n);
    println!("parallel: {pi} member(s) at a time with {pt} thread(s) each");
    let t0 = std::time::Instant::now();
    let every = (steps / 20).max(1);
    let last = std::sync::atomic::AtomicUsize::new(0);
    let after = |r: &memrbcv_core::langevin::Run| {
        if r.step / every > last.load(std::sync::atomic::Ordering::Relaxed) / every || r.step == r.steps {
            last.store(r.step, std::sync::atomic::Ordering::Relaxed);
            let acc = r.acc_rate();
            let w: Vec<f64> = r.members.iter().map(|m| m.state.w).collect();
            println!(
                "  step {:>8} / {}{}  acceptance {}  dt {}  W {}  {:.0} s",
                r.step,
                r.steps,
                if r.step <= r.burnin { " (burn-in)" } else { "" },
                acc.iter().map(|a| format!("{a:.2}")).collect::<Vec<_>>().join(" "),
                r.members.iter().map(|m| format!("{:.2e}", m.dt)).collect::<Vec<_>>().join(" "),
                w.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" "),
                t0.elapsed().as_secs_f64()
            );
            let cd = memrbcv_core::autosave::countdown();
            if !cd.is_empty() {
                println!("    ({cd})");
            }
        }
    };
    let stop = || std::path::Path::new("STOP_LANGEVIN.txt").exists();
    let r = match doc.run_langevin(steps, set, 50, &after, &stop) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("error: --langevin: {e}");
            return 1;
        }
    };
    if r.step < r.steps {
        println!("stopped after {} steps (STOP_LANGEVIN.txt)", r.step);
    }
    let (sa, sv, sc, se) = (r.stats(0), r.stats(1), r.stats(2), r.stats(3));
    let acc = r.acc_rate();
    println!("\nsamples after the burn-in of {} steps (mean \u{b1} sd):", r.burnin);
    println!("member  C0        acceptance  dt          samples   E_aJ                      Area                    Volume                  C");
    for j in 0..r.members.len() {
        let m = &r.members[j];
        println!(
            "{:>6}  {:<8} {:<11.3} {:<11.3e} {:<9} {:<25} {:<23} {:<23} {}",
            j + 1,
            memrbcv_core::rser::fmt_g(m.c0),
            acc[j],
            m.dt,
            m.samples.len(),
            format!("{:.6} \u{b1} {:.6}", se[j].0, se[j].1),
            format!("{:.4} \u{b1} {:.4}", sa[j].0, sa[j].1),
            format!("{:.4} \u{b1} {:.4}", sv[j].0, sv[j].1),
            format!("{:.4} \u{b1} {:.4}", sc[j].0, sc[j].1)
        );
    }
    if acc.iter().any(|&a| a < 0.1) && r.settings.mala {
        println!("note: acceptance below 0.1 for some members: the burn-in was too short for the start (e.g. a shape far from equilibrium); run again (dt adapts anew from the present value) or give a longer --langevin-burnin");
    }
    let stem = file.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| "chain".into());
    let out = o.save_object.clone().unwrap_or_else(|| file.with_file_name(format!("{stem}-langevin.qs2")));
    match doc.save_object(&out) {
        Ok(_) => {
            println!("saved {} ($Langevin, {} snapshot(s) appended to $LCh)", out.display(), r.snapshots.len());
            0
        }
        Err(e) => {
            eprintln!("error: {}: {e}", out.display());
            1
        }
    }
}

