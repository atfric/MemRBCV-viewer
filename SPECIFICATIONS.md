# MemRBCV viewer – specifications

This document collects the requirements given for the MemRBCV viewer, grouped by topic. Each item names the key, option or file that implements it. The README describes how to use the viewer.

## 1. Purpose and platforms

| # | Requirement | Implemented as |
|---|---|---|
| 1.1 | A viewer for MemRBC objects of the R package MemRBCV, as a binary that runs without R, written in Rust. | Rust workspace in `source/` (crates `core`, `viewer`, `preview`) |
| 1.2 | Windows Explorer preview pane with 3D controls, like the former Windows 3D (.obj) viewer. | `memrbcv_preview.dll` (COM preview handler and thumbnail provider) |
| 1.3 | Standalone 3D viewer executable with text output of basic object information. | `memrbcv-view.exe`: window, plus the info table on the console |
| 1.4 | Read the files that are mainly in qs2 format, as well as rds, RData and qdata. | R serialization reader in `core/src/rser.rs` and `qdata.rs` |
| 1.5 | Ubuntu / Linux version with an installer, and the 3D window ported to Linux. | `bin/linux/memrbcv-view`, `linux/install.sh`, `linux/uninstall.sh` |
| 1.6 | MemRBC 0.7.0 data such as `samples/Disco-Echino-Mf9-String.qs2` (a string in `$StringTrans`) become a chain inside the viewer, with full functionality (minimisation, insert / append / delete / keep, tracks, saving). | Read as MemRBC.CUDA `Chain_from_MemRBC()` builds the chain; saved as a new MemChain qs2 |
| 1.7 | A port for macOS. | Same viewer on macOS (minifb/Cocoa window, Cmd = Ctrl, Option = Alt); `macos/build_app.sh` builds a universal `MemRBCV Viewer.app` with file associations; `macos/install.sh`, `uninstall.sh`; GitHub Actions workflow `macos.yml` |

## 2. Installation and repository

| # | Requirement | Implemented as |
|---|---|---|
| 2.1 | Work in the git folder `AI/MemRBCV-viewer`, with a `.gitignore`. | Repository root |
| 2.2 | `install.cmd` copies the folder to `C:\Program Files` and replaces existing files there when needed. | `install.cmd` / `install.ps1` |
| 2.3 | Uninstalling releases the DLL, so the viewer folder can be deleted afterwards. | `DllCanUnloadNow` with busy counters |
| 2.4 | Double-clicking a `.qs2` file opens the viewer. | File association in the installers |
| 2.5 | The desktop icon is the user's echinocyte image (Echi-N18-C130.png), shown without the shortcut arrow. | `icons/`, `.memrbcv` desktop launcher |
| 2.6 | `.qs2` files carry the same icon. | File type registration (Windows); MIME type and icon (Linux) |

## 3. 3D view and mouse

| # | Requirement | Implemented as |
|---|---|---|
| 3.1 | Show the chains of an object, not only the first shape. | ←/→, Home/End, energy plot |
| 3.2 | Mouse rotation with y reversed, and later x reversed too. | Left drag |
| 3.3 | Horizontal mouse movement rotates about the screen y axis (trackball-like). | Left drag |
| 3.4 | Cross-section tool: shift a plane in screen depth with middle + left mouse button. | Left+middle drag; X toggles the section |
| 3.5 | In the main information on the 3D graphics, the energy is printed only in aJ, with 15 significant figures; no normalised energy (E/Es) is printed. | Info panel lines "E = … aJ" and "min. step …: E = … aJ" |
| 3.6 | For symmetry checks: an axis plotted pole to pole, 120 % of the total z-range of the displayed shape long, toggled with Alt+Z. | Alt+Z; axis along X(u = 0) → X(u = π), centred between the poles; info line with pole distance and direction |
| 3.7 | A 3D scatter plot replacing the shape plot on Ctrl+P, showing all (H, α, β) data across frames, coloured by their C0 with a colour-bar legend. | Ctrl+P |
| 3.8 | Spicule tips shown as bigger black dots in the (H, α, β) scatter plot, toggled with T. | T in the scatter plot |
| 3.9 | Esc pressed outside the app's focus must not close the viewer; Ctrl+Q quits. | Esc no longer closes; Ctrl+Q quits; tracks steps ↔ frames moved to Alt+Q |

## 4. Chain display

| # | Requirement | Implemented as |
|---|---|---|
| 4.1 | Instead of the play function alone: an energy plot next to the 3D view for chains with N > 1 (not a gallery). | Plot panel; click or drag selects a member; E cycles the quantity; P hides the plot |
| 4.2 | Show the shapes of coefficient snapshots stored in the list `$LA`. | Shift+← / Shift+→ |
| 4.3 | Toggle between the minimisation plot and the chain energy plot with the space key. | Space (the chain animation moved to Shift+Space) |
| 4.4 | The boundary between the left 3D view and the right main 2D plot is movable with Ctrl+← / Ctrl+→. | Plot width 12 % … 80 % of the window, steps of 4 % |
| 4.5 | A toggle for the x coordinate of the energy profile: x = C0 (original) → x = s → x = C → back to C0. | Shift+X (plain x keeps the cross-section); for chain and string plots |
| 4.6 | A toggle in the energy plot to show the energy without the C0 terms of the Helfrich energy (the ~C0² term and the C0-linear term, assumed cancelled by physico-chemical modification), to show actual barriers; the same values in the screen tables and CSV files as E_wo_C0. | Ctrl+N (Shift+N is the exact Newton step); E_wo_C0 = E + K_b C0 C − ½ K_b C0² A |
| 4.7 | Animated GIF of a complete forward + backward sweep over the chain / string: 3D graphics only with Ctrl+M, 3D + energy graph with Ctrl+Shift+M (active image marked); current settings (info panel, scatter plot) kept; a dry run before writing with Ctrl+L / Ctrl+Shift+L. | Ctrl+M, Ctrl+Shift+M → `<file>-sweep[-plot].gif`; Ctrl+L, Ctrl+Shift+L dry run (Esc stops) |
| 4.8 | During the GIF sweep / dry run the (H, α, β) scatter plot shows only the single current image's data, so the sweep is animated. | Fixed axes and colour range of all members; colour by member number when C0 is constant |

## 5. Spicules

| # | Requirement | Implemented as |
|---|---|---|
| 5.1 | N-spicules computation (port of MemRBC.CUDA `Chain_spicules`), with the spicule count shown in the viewer window. | Info panel; console table columns `Nsp …` |
| 5.2 | Key to switch the tip marks off and on. | T |
| 5.3 | The spicule count plot has integer tick lines on the horizontal axis. | Energy plot, quantity "number of spicules" |
| 5.4 | Spicule tracks: the (u, v) paths of the tips drawn on the surface as green lines, switched on with Q and off with q. | Q / q |
| 5.5 | Tracks across minimisation steps (the default), with Ctrl+Q switching between minimisation steps and chain frames. | Ctrl+Q |
| 5.6 | Spicule tracks from the minimisation are recorded in the data, saved in the written qs2 file, and displayed with Q in later sessions. | `$spicule_tracks` |
| 5.7 | In `--overall-process` the spicule tracking is done every 2nd step (important for multi-step Newton). | Tips recorded every 2nd step of each member and after the last step of each group |
| 5.8 | An estimate of the spiculated and non-spiculated area fraction from the (H, α, β) data; Ctrl+S toggles it: in the 3D scatter plot the data of the active shape are shown with the area fractions, spiculated in red, non-spiculated in green, transition in yellow; in the 3D shape view the three areas are shown in these colours. | Ctrl+S (PNG saving moved to Ctrl+Shift+S); two-component Gaussian mixture on (H, α, β) |
| 5.9 | A second area method, toggled with Ctrl+R ("regions"): spicules, their neighbouring spicules and the transition area between them count as spiculated, based on the Euclidean distance between spicules; the area between spicules farther apart than 1.5 times the typical spicule–spicule distance is non-spiculated. | Ctrl+R; tips linked up to 1.5 × median nearest-neighbour distance |

## 6. Interactive minimisation (single object, single steps)

| # | Requirement | Implemented as |
|---|---|---|
| 6.1 | PRSD and Newton from MemRBC in the viewer, to go into a minimisation interactively, one step at a time on one object. | Background steps on the current shape |
| 6.2 | "s" runs one PRSD step. | s |
| 6.3 | "S" runs PRSD_BB with 10 steps. | S |
| 6.4 | "n" runs Newton with a finite-difference Hessian. | n |
| 6.5 | "N" runs Newton with exact Hessian-vector products (dual numbers), as the more precise Newton. | N |
| 6.6 | A numeric repeat prefix: "9S" runs PRSD_BB 9 times. | Digits before s / S / n / N; Esc stops |
| 6.7 | Within a chain of equal C0 values, a third constraint on the current integrated curvature C for all minimisations of frames 2 … N−1. | Constraints Area, Volume and C |
| 6.8 | The \|Gp\| monitor window stays visible during minimisation steps. | Trace panel, shown while a step runs |
| 6.9 | The monitor is updated after every step, also while e.g. "100S" is processed. | Per-step update of the trace |
| 6.10 | Undo of a minimisation step. | Ctrl+Z |
| 6.11 | Stopping criterion for minimiser steps: stop when \|Gp\| is below 5e-10, value settable from the command line; single interactive steps are still accepted. | `--gp-tol X` (default 5e-10); applies to repeat counts, `--steps`, `--overall-process` |
| 6.12 | String method for minimum energy paths at constant C0, without C as reaction coordinate: Ctrl+K sets up a new string (\$StringTrans) from the end points only, with 34 inserted members, revokes the C constraint, erases a previous \$StringTrans, runs the string (string:200 = 200 S per shape) and shows the energy profile. | Ctrl+K (count = iterations, default 200), Ctrl+Shift+K continue; `--string N`, `--string-continue N`; arc-length parametrisation, perpendicular PRSD_BB steps, climbing image; profile E over s |
| 6.13 | Barrier reported in units of kT in the energy plot. | String plot: barrier in aJ and kT, right axis in kT; `--temperature T` (default 298.15 K); console and `.csv` (`dE_kT`) |
| 6.14 | A reasonable convergence criterion for the string algorithm. | Stop when, 5 iterations in a row, the barrier changes < 10⁻³ kT, the profile E(s) < 0.1 kT RMS and the climbing image has \|Gp\| < 10⁻⁴; `--string-tol` |
| 6.15 | A saved string shows its energy profile again when reopened. | `$StringTrans` read on opening; string plot with the members' current energies; C constraint off |
| 6.16 | A key to compute the Sobolev weights de novo: power 1, no weights, physical weights from the Hessian, and others. | Ctrl+0 power 0 (wf = 1), Ctrl+1 power 1, Ctrl+2 Hessian diagonal (Ctrl+Shift+2 per degree l), Ctrl+3 physical (bending + shear), Ctrl+4 power 2; `--weights …`; saved in `$basis` (plain digits stay repeat counts) |
| 6.17 | The spicule count and the spiculated / non-spiculated areas (Ctrl+S, Ctrl+R) in % as columns of the terminal tables and the CSV files. | `Nsp`, `spic_S_pct`, `trans_S_pct`, `nonsp_S_pct`, `spic_R_pct`, `trans_R_pct`, `nonsp_R_pct` in the console table, the `--overall-process` report and CSV, and the string profile and CSV |
| 6.18 | Parallel string computation with many threads: a fixed number of threads per image (e.g. 6) and as many images in parallel as the threads allow. | `--threads-per-image K` (default 6; applies to `--string`, `--string-hsteps`, Ctrl+K, Ctrl+H); spare threads go to the images (one image: up to 16); total from `--threads N` or all logical CPUs |
| 6.19 | Hierarchical string: insert new members between all members (spline-interpolated), each level followed by k string iterations (k required); n levels by `--string-hsteps n,k`; a key to start / repeat. | `--string-hsteps n,k`; k Ctrl+H (one level, k typed first); `Doc::refine_string`, `string::spline_midpoints` |
| 6.20 | Baseline energy plot for strings between different C0, and the other Shift+X plots: after removing the C0 terms, both ends brought to the same (left) energy, the baseline subtraction interpolated linearly for the intermediates; toggle Ctrl+B; no clear physical interpretation. | Ctrl+B; linear along the current x axis (C0 / s / C); string plot (E) and chain plot (E/Es, Wb) |
| 6.21 | Switch on the screen (window with the plot) by Ctrl+O while a string run of the command line (e.g. `--string-hsteps`) is going on. | Ctrl+O in the terminal (raw key input; Linux / macOS: termios, Windows: console input) opens the window showing the run live; Esc stops the run; closing the window lets it continue; `--show` opens it from the start |
| 6.22 | Files that give negative V, C and/or A: switch coordinates automatically so that all are positive (z alone suffices). | On loading, shapes with V < 0 are mirrored in z (A is positive by definition; V and C change sign with the orientation); listed under "Orientation"; saved mirrored |
| 6.23 | For a StringTrans result, a toggle Ctrl+T to trace the tips in pink across the members (starting from low C0); also plotted in animations. | Ctrl+T; tips of the members of lowest C0 up to the current one linked into traces, drawn pink on the current surface; in GIF / dry-run frames as well |
| 6.24 | Upon importing a qs2 without reference shape, insert the standard reference with Shift+Ctrl+F. | MemChain with `$ref` NULL: Ws = 0 as in MemRBC.CUDA (info: "Assumed"); Shift+Ctrl+F inserts the standard ellipsoid reference, and V writes `$ref` in Chain_Ref() form |
| 6.25 | A plot of the reference by Ctrl+F toggle; the reference recomputed upon load? | Ctrl+F shows the reference ellipsoid (semi-axes, A_ref, V_ref in the info panel). On loading the reference is recomputed from ARef (l = 1) as `Chain_load()` does; deviations of a stored `$ref` are reported |
| 6.26 | A switch of the grid ("basis") by Ctrl+B from Fibonacci to GLS and back, to estimate mesh effects on the minimisation methods. | Ctrl+G (Ctrl+B is the baseline plot); `--other-grid`; grids as `Grid_for_L(L, "RGrid" / "WGrid")` |
| 6.27 | Watching gradients for performance / oscillation effects of the minimisers: a gradient spectrum per degree l. | Ctrl+D: Sobolev and unweighted projected gradient per l (plot panel, numbers in the terminal) |
| 6.28 | An x-y-z coefficient rotation key: shift x-y-z to y-z-x and further; the reference does not change. | (removed again on request: an embedding rotation cannot re-orient the poles relative to the reference; see 6.30) |
| 6.29 | Align the reference poles with the shape's poles (axis shuffling is not the solution; MemRBC4 had rotUV / helper matrices for exact block rotation). | (principal-axis alignment removed again on request; replaced by the free rotation of 6.30) |
| 6.30 | Remove the principal-axis transform and the axis swapping; a free rotation in 5° steps by the arrow keys, with a toggle key. | Ctrl+U rotation mode: ↑↓ / ←→ / PgUp PgDn = ±5° about the parameter y / z / x axis, Shift: all members; Esc / Ctrl+U off |
| 6.31 | Show the rotational symmetry axis of the reference in green together with the pole axis of the shape; mark re-orientations (besides restarts) as vertical dashed lines; no automatic re-orientation. | Alt+Z: magenta pole axis + green reference axis (angle in the info panel); Ctrl+U steps recorded as "Reorient" rows: green dashed lines in the \|Gp\| plot, saved in `$min_trace` |
| 6.32 | Option for the string: search along the full gradient instead of perpendicular to the path, to check the implications. | `--string-perp on\|off`, Alt+K; `$StringTrans$ortho_proj` |
| 6.33 | Change C0 of the active shape (input, or keys in units of 0.1); in a chain all C0 must stay monotonic. | Alt+Up / Alt+Down ± 0.1 (Shift ± 0.01, typed count multiplies); refused if a monotonic chain would become non-monotonic; marked "C0" in the trace; saved in `$C0` |
| 6.34 | Optional mixed precision (float32 where helpful) for the minimisers; saved reals stay float64 for R. | `--precision double\|mixed[:G]`, Alt+P; float32 basis tables with float64 sums while \|Gp\| > G (1e-3); constraints, Newton, trace and saved values float64 |
| 6.35 | Toggle of the C constraint. | Alt+C cycles auto → off → on; `--fix-c auto\|on\|off`; existing sessions switch at once, marked "C fix" in the \|Gp\| plot |
| 6.36 | Save the shape as .obj on a Fibonacci grid and on the Gauss-Legendre grid. | Alt+O (Fibonacci, spherical Delaunay triangulation), Alt+Shift+O (Gauss-Legendre); `--obj fib\|gls FILE`; closed, outward-oriented mesh with vertex normals |
| 6.37 | A toggle showing all keyboard shortcuts in a separate text view. | Alt+H: help overlay over the window, grouped, 1–3 columns, scrollable; Esc / Alt+H close |
| 6.38 | Langevin dynamics with MALA (default), R-compatible results. | Ctrl+J (count = steps), Alt+J MALA ↔ ULA, Shift+J plot; `--langevin N[,dt]`, `--mala`, `--seed`, …; penalty energy and kT as `MMC()`; constraint-aware Sobolev mobility; `$Langevin` (as `$MMC`), `$LCh` snapshots; `$LCh` readable as snapshots |
| 6.39 | Parameter editing window for the four elastic moduli and the reference shape's x, y, z coefficients (absolute), with a reset-to-standard button per parameter; recomputation of the reference on exit. | Alt+E dialog: K_b, K_ADE, Ka, mu, ref x / y / z (ARef column lengths); "standard" buttons / S key, "all standard"; Enter or Apply recomputes reference and energies; V saves $par and $ref |
| 6.40 | A, V, C as adjustable constraint targets in the parameter editor; a key to change C in steps of 0.1 / 0.01. | Alt+E fields A / V / C target of the current member ("present" buttons; empty C: none); Alt+PageUp / PageDown ± 0.1, Shift ± 0.01; C target switches the C constraint on; saved in $target |
| 6.41 | Save the current state as "-snapshot.qs2" after every 3 h of computation, with a countdown in minutes to the next saving. | `autosave`: computation time summed; `<file>-snapshot.qs2` at the next safe point; countdown in the window (bottom right) and in command-line progress lines; `--snapshot-hours H` (0: off) |

## 7. Saving

| # | Requirement | Implemented as |
|---|---|---|
| 7.1 | "V" saves the whole object, best as qs2, when working interactively. | V → `<file>-viewer.qs2` (RData input stays RData) |
| 7.2 | The coefficients of a single shape can be exported. | Ctrl+E → `.rds` |
| 7.3 | Write out the current frame as a single-member chain .qs2, keeping its track data, with the key "W" and the name `…-member-N.qs2`. | W → `<file>-member-<k>.qs2` with `$spicule_tracks` and `$min_trace` |

## 8. Command line: batch minimisation

| # | Requirement | Implemented as |
|---|---|---|
| 8.1 | `--overall-process` runs the minimisation across all images with one command. | `--overall-process` |
| 8.2 | `--overall-command "…"` gives the steps, e.g. "9000S,20N" for 9000 S steps and then 20 N steps; the default is "1000S". | `--overall-command` |
| 8.3 | As the last step, "V" runs automatically and saves under a file name that contains the overall command. | `<file>-overall-<command>.qs2`, also written after each member |
| 8.4 | Single-shape step sequences on the command line. | `--shape K --steps …` |
| 8.5 | More `--steps` commands: `a` (as Ctrl+A), `A` (as Ctrl+Shift+A), `I`, and `x19` to select shape 19 for the following steps. | `--steps` tokens `a`, `A`, `I[k]`, `x<k>` |
| 8.6 | During `--overall-process` the printed energies and gradient norms follow the steps; the final report is also written to a `.csv` file. | Progress after every step (≤ 50) or every 1 %; final recomputed table; `<file>-overall-<command>.csv` |

## 9. Inserting and removing frames

| # | Requirement | Implemented as |
|---|---|---|
| 9.1 | Insert a new frame with C0 = mean of the current and the next frame, initialised with the mean coefficients of the two. | Shift+I in the window (plain I keeps toggling the info panel) |
| 9.2 | The insertion command in command-line steps and in the overall command: "I10" inserts one frame between frames 10 and 11. | `I<k>` in `--steps` and `--overall-command`; also `--insert-after K` |
| 9.2a | Multiple `--insert-after` numbers, e.g. "1,3,5,7", inserted one after the other with the indices updated after every insertion, so that a chain (starting from 2 members) can be refined hierarchically with sorted odd numbers in increments of 2. | `--insert-after 1,3,5,7` |
| 9.2b | Append a new C0 frame after the last shape with C0 = 2·C0(last) − C0(last−1), key "A"; likewise a new frame before the first, key "a" (C0 = 2·C0(1) − C0(2)). Both take over the coefficients of the corresponding current boundary frame. | A / a in the window; tokens `A` / `a` in `--steps` and `--overall-command` |
| 9.2c | Delete function for removal of the current shape, with the Del key. | Del, pressed twice to confirm |
| 9.2d | When the viewer is called with two file names, each a separate shape, connect them as a two-member chain (more files: more members). | `memrbcv-view a.qs2 b.qs2`; saved as `a-join-b-…` |
| 9.2e | Ctrl+Shift+A adds a new shape at the end as a copy of the last, with C0 increased by 0.05; Ctrl+A the same with the first member, inserted before it, C0 lowered by 0.05. | Ctrl+Shift+A / Ctrl+A |
| 9.3 | `--keep "C0:A,B"` erases all frames outside the C0 range A … B. | `--keep C0:10.232143,11.23932` |
| 9.4 | `--keep "N:1,32,128"` keeps frames 1, 32 and 128 for interactive processing afterwards. | `--keep N:…` (ranges like `1-10` also work) |
| 9.5 | Files saved afterwards carry the keep command in their name. | `<file>-keep-C0_A_B-viewer.qs2`, `<file>-keep-N_…-overall-….qs2` |

## 10. Minimisation history

| # | Requirement | Implemented as |
|---|---|---|
| 10.1 | Besides the recorded (u, v) traces, the \|Gp\| trace and the spicule count are kept in the saved file. | `$min_trace` (run, step, method, E/Es, \|Gp\|, max\|c\|, spicule count) |
| 10.2 | They are displayed when the minimisation is continued. | The trace panel shows the earlier runs followed by the current one |
| 10.3 | A vertical line marks where the minimisation was restarted. | Dashed line labelled "restart" |
| 10.4 | The plot also marks where the spicule count changed. | Orange tick with the new count ("19 sp") |
| 10.5 | An elapsed-time counter for all s, S, n, N processing, per shape and in total, from the beginning of the processing on, not reset when the viewer is reopened. | Info panel "processing time"; step times saved in `$min_trace` (8th column) |
| 10.6 | Ctrl+Z does not subtract from the total elapsed minimisation time, reported as TEMT in the main info panel; the time of the individual shape is shown in the footer of the right-side plot panel with the label "temt". | TEMT in the info panel, "temt" in the plot footer, `$min_time` in saved files |
| 10.7 | TEMT and temt are not updated while a single s, S, n or N step is processed, only at the end of each step. | Values from finished steps only |

## 11. Performance

| # | Requirement | Implemented as |
|---|---|---|
| 11.1 | Find out why minimisation in the Linux executable seemed slower than in the Windows one, and fix what the viewer causes. | The Linux window no longer redraws while idle; parallel work is split into chunks that free threads pick up |
| 11.2 | Limit the number of threads on the command line. | `--threads N` (default: all logical CPUs, at most 16) |
| 11.3 | A document summarising the technicalities of the implementation (parallelisation, threads, automatic differentiation, …). | [IMPLEMENTATION.md](IMPLEMENTATION.md) |
| 11.4 | A document on the numerical methods, explaining s, S, n and N in detail. | [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md) |
