# MemRBCV viewer – implementation steps (change log)

This log lists, in order, the implementation steps carried out on request, with the features added or changed in each. [SPECIFICATIONS.md](SPECIFICATIONS.md) lists the requirements by topic. [README.md](README.md) describes the use, [IMPLEMENTATION.md](IMPLEMENTATION.md) the software and [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md) the minimisers.

Each step was built for Windows and Linux; the binaries are in `bin/` and `bin/linux/`. The dates are those of the work sessions.

------------------------------------------------------------------------

## Phase 1 – Viewer without R (early November 2026)

### 1. Windows viewer for MemRBCV objects in Rust

- A Rust workspace in `source/` with three crates:
  - `core`: reading, geometry, rendering;
  - `viewer`: the standalone `memrbcv-view.exe`;
  - `preview`: the Explorer preview DLL `memrbcv_preview.dll`.
- **Reader for R serialization streams:** XDR and binary, versions 2 and 3, the reference table, ALTREP compact sequences and wrappers; byte code and environments are skipped.
- **Containers:**
  - qs2: header, zstd blocks, byte shuffle;
  - rds: gzip, bzip2, xz, zstd or uncompressed;
  - RData;
  - qdata.
- **MemRBC objects:** MemChain, MemRBC 0.7.0 (including `$StringTrans` strings), MemRBC_Ens and plain coefficient matrices.
- **Geometry:**
  - the real spherical-harmonic basis in the convention of MemRBC 0.7.0;
  - GLS grids;
  - curvature, the strain measures α and β, and the energies (bending, ADE, shear-elastic network);
  - gradient norms.
- **Rendering:** a software z-buffer renderer with shading, colour fields (H, α, β) and a colour bar.
- **Explorer:** a preview handler with mouse-controlled 3D view and a thumbnail provider, as hand-written COM objects.
- **Text output:** the standalone exe prints basic object information on the console: a table per member and the structure of the R object.
- **Cross-build:** built on Linux for Windows with mingw and `-Zbuild-std`.

### 2. Chains in the window

- Chains are shown member by member (←/→, Home/End) instead of only the first shape.
- The energy plot of the chain is drawn next to the 3D view (instead of a gallery or the play function alone), with the member selected by click or drag.

### 3. Installation and DLL handling

- Fixed: after uninstalling, the viewer folder could not be deleted because Explorer kept the DLL. `DllCanUnloadNow` with busy counters now lets Explorer release it.
- Rebuilds; fixed the double-click on `.qs2` files, where a console window opened and closed at once.
- The desktop icon is the user's echinocyte image; `.qs2` files get the same icon.
- `install.cmd` / `install.ps1` copy the viewer to `C:\Program Files` and replace older files; `uninstall.cmd` removes it.
- The desktop launcher has no shortcut arrow.
- The work moved to the git folder `AI/MemRBCV-viewer`, with a `.gitignore`.

### 4. View controls

- The mouse rotation direction is reversed in y, and later in x.
- Horizontal dragging rotates about the screen y axis (trackball-like).
- Cross-section tool: a plane moved in screen depth with left + middle mouse button; X toggles it.
- Shift+←/→ shows the coefficient snapshots stored in `$LA`.

### 5. Spicules

- Port of the spicule count of MemRBC.CUDA `Chain_spicules()`: local maxima of H on the mesh, merged when close, and polarity.
- The count is shown in the info panel and in the console table.
- T switches the tip marks on and off.
- The spicule-count plot has integer tick lines.

### 6. Interactive minimisation

- The minimisers of MemRBC.CUDA ported to the CPU, each step run in the background on the current shape:

  | Key | Method                                                      |
  |-----|-------------------------------------------------------------|
  | s   | one PRSD step                                               |
  | S   | PRSD_BB, 10 Barzilai–Borwein steps                          |
  | n   | trust-region Newton, Hessian products by finite differences |

- Ctrl+Z undoes the last step, and Ctrl+E exports the coefficients of the shape as `.rds`.

- A \|Gp\| trace plot shows the convergence per step.

- Fixed: the volume gradient is now the exact derivative of the discrete quadrature, so \|Gp\| agrees with the values stored by R (e.g. 2.109e-12).

- **V** saves the whole object as qs2 (RData stays RData). The coefficients are patched in the original byte stream, so everything else stays unchanged.

- The command line got `--steps`, `--save-object`, `--save-rds` and `--show`.

### 7. Linux / Ubuntu version

- The whole viewer logic was moved into a shared module `ui.rs`. The Linux 3D window uses `minifb`/X11.
- `linux/install.sh` and `uninstall.sh` register the MIME type for `.qs2`, the icon, a desktop entry and a thumbnailer.

### 8. Constraint on C within chains

- For the inner members 2 … N−1 of a chain with equal C0, the integrated curvature C is kept at its current value as a third constraint, in all minimisation steps.

### 9. Repeat counts

- A number typed before s, S, n or N repeats the step, e.g. `9S` = 9 × PRSD_BB. Esc stops the repetition.

------------------------------------------------------------------------

## Phase 2 – Exact Newton and long runs (10 November 2026)

### 10. N: Newton with exact Hessian products

- Forward-mode automatic differentiation with dual numbers: the analytic gradient of the Lagrangian is evaluated once with dual coefficients and returns the exact H·v.
- **N** runs one Newton iteration with these exact products.
- A test checks the products against finite differences.
- N was about four times faster than n at L = 22 in the build environment.

### 11. \|Gp\| monitor during runs

- The \|Gp\| plot stays visible while minimisation steps run.
- It is updated after every step, also during long repeats such as `100S`.

### 12. Spicule tracks

- The (u, v) paths of the spicule tips are drawn on the surface as green lines.
- Q shows them, q hides them.
- Ctrl+Q switches between tracks over the minimisation steps and tracks over the chain members.

### 13. Linux performance

- The Linux window no longer resends its image 60 times per second while idle.
- Parallel evaluations use small chunks that free threads pick up, so a busy or slow core no longer holds up the others.

### 14. Batch minimisation of whole chains

- `--overall-process` minimises all members one after the other.
- `--overall-command "9000S,20N"` sets the steps; the default is `1000S`.
- At the end the object is saved automatically, as with V, under a name containing the command. It is also saved after each member.

### 15. Inserting members

- Shift+I inserts a member after the current one: C0 and coefficients are the means of the two neighbours.
- Saving extends `$phi`, `$C0` and `$target` in the stream.
- `--insert-after K` does the same on the command line.

### 16. Insertion in step sequences

- `I10` in `--steps` and `--overall-command` inserts a member between members 10 and 11.

### 17. Removing members on the command line

- `--keep "C0:A,B"` keeps the members with C0 in the range A … B.
- `--keep "N:1,32,128"` keeps the members with these numbers; ranges such as `1-10` also work.
- Saved files carry the keep selection in their name.

### 18. Tracks saved with the object

- The spicule tracks recorded during minimisation are saved as `$spicule_tracks` and shown again with Q in later sessions.

### 19. Minimisation history saved

- The \|Gp\| trace and the spicule count per step are saved as `$min_trace`.
- When the minimisation is continued, the plot shows the whole history.
- A dashed line labelled "restart" marks where each new run begins.
- Orange marks show where the spicule count changed.

### 20. Specification document

- [SPECIFICATIONS.md](SPECIFICATIONS.md) collects all requirements given so far.

### 21. Energy display

- The info panel shows the energy only in aJ, with 15 significant figures; E/Es is no longer shown there.

### 22. Track recording in batch runs

- `--overall-process` records the spicule tips every 2nd step, which matters for multi-step Newton runs.

### 23. Hierarchical refinement

- `--insert-after 1,3,5,7` inserts several members one after the other, with the numbering updated after each insertion.
- Sorted odd numbers thus halve every interval of a chain.

### 24. Adding members at the chain ends

- **A** adds a member after the last one, with C0 = 2·C0(last) − C0(last−1).
- **a** adds one before the first, with C0 = 2·C0(1) − C0(2).
- Both take over the coefficients of the boundary member.
- The tokens `A` and `a` also work in step sequences.

### 25. Saving a single member

- **W** writes the current member as a one-member chain `…-member-N.qs2`, with its tracks and history.

### 26. Plot toggle and deleting members

- **Space** switches between the \|Gp\| plot and the chain energy plot. The chain animation moved to Shift+Space.
- **Del**, pressed twice, removes the current member.

### 27. MemRBC 0.7.0 data as chains

- A MemRBC 0.7.0 object such as `samples/Disco-Echino-Mf9-String.qs2` is read as a chain, as MemRBC.CUDA `Chain_from_MemRBC()` builds it:
  - the stored grid, and the reference recomputed from ARef;
  - the targets from `$bas$Target`;
  - spicules counted on the stored mesh (`$grd$Obj$it`).
- All chain functions work on it.
- Saving writes a new MemChain object with a new serializer.

### 28. Joining files

- Two (or more) files given on the command line become one chain; for example, two single shapes become a two-member chain.
- Saved names contain `-join-`.

------------------------------------------------------------------------

## Phase 3 – Control and documentation (11–12 November 2026)

### 29. Stopping criterion

- Repeated steps stop when \|Gp\| \< 5e-10.
- `--gp-tol X` sets the value; `0` switches it off.
- A single interactive step always runs.

### 30. Movable plot boundary

- Ctrl+←/→ moves the boundary between the 3D view and the plot panel, from 12 % to 80 % of the window width.

### 31. Fixed-step members at the chain ends

- **Ctrl+Shift+A** adds a copy of the last member with C0 + 0.05.
- **Ctrl+A** adds a copy of the first member before it with C0 − 0.05.

### 32. Thread limit and implementation notes

- `--threads N` limits the worker threads; the default is all logical CPUs, at most 16.
- [IMPLEMENTATION.md](IMPLEMENTATION.md) describes file handling, numerics, automatic differentiation and parallelisation.

### 33. Numerical methods document

- [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md) explains s, S, n and N in detail: Sobolev metric, projection, constraint iteration, Barzilai–Borwein steps with non-monotone line search, trust-region SQP with Steihaug CG, and finite-difference against exact Hessian products.

### 34. Pole axis

- **Alt+Z** shows and hides an axis along the direction from pole X(u = 0) to pole X(u = π), for symmetry checks.
- It is drawn solid where visible and dashed where hidden.
- The info panel gives the pole distance and direction.
- Windows: added handling of Alt+letter keys.

### 35. Elapsed time

- The computing time of every s, S, n, N step is recorded and saved in `$min_trace` (8th column).
- It is shown per member and in total, and it is not reset when the viewer is reopened.
- `--overall-process` prints the total per member.

### 36. TEMT / temt

- The total elapsed minimisation time of all members is shown as **TEMT** in the info panel; Ctrl+Z no longer reduces it.
- The time of the current member is shown as **temt** in the footer of the plot panel.
- Saved files keep the totals in `$min_time`.
- The explanatory text was removed from both labels.

### 37. (H, α, β) scatter plot

- **Ctrl+P** replaces the shape with a 3D scatter plot of (H, α, β) of all display-mesh points of all chain members.
- The points are coloured by their member's C0, with a colour bar.
- The plot rotates and zooms like the shape.

### 38. Refinements

- TEMT and temt change only at the end of each step, not while a step runs.
- The pole axis is now 120 % of the z-range of the displayed shape long, centred between the poles.

### 39. This change log

- `ImplementaionSteps.md` (this file).

### 41. Spiculated area
- New module `regions.rs`: an area-weighted two-component Gaussian mixture (EM, full covariances) on the standardised (H, α, β) of the display mesh splits the surface into spiculated (p ≥ 0.75), transition and non-spiculated (p ≤ 0.25) parts. Shapes without spicule tips count as non-spiculated.
- **Ctrl+S** toggles it:
  - in the shape view, the surface is coloured red / yellow / green and the info panel gives the area fractions and the soft estimate Σ p dA / A;
  - in the scatter plot (Ctrl+P), only the current shape's points are shown in these colours, with a legend.
- Saving a PNG moved from Ctrl+S to Ctrl+Shift+S.

### 42. Spiculated area by linked tips
- A second area estimate, toggled with **Ctrl+R**:
  - Spicule tips closer than 1.5 times the typical tip distance (median Euclidean nearest-neighbour distance) are linked.
  - The surface between linked tips and a cap around every tip are spiculated; the surface between tips farther apart is non-spiculated; a band at the border is transition.
  - Points are compared by their direction from the centroid of the shape.
- The info panel gives the fractions plus the number of tips, the typical distance, the links and the clusters.
- Ctrl+S and Ctrl+R switch between the two methods, in the shape view and in the scatter plot.

### 43. Overall-process report
- Progress lines of `--overall-process` after every step of short groups and about every 1 % of long ones (before: every 5 %).
- At the end all members are recomputed from their final coefficients: a table with E (aJ), E/Es, |G|, |Gp|, |Gp|eucl, the minimiser's |Gp|, max|c|, Nsp, steps and TEMT.
- The final report is written to `<file>-overall-<command>.csv`.
- Fixed: "-0.0 s" for members without steps.

---

## Phase 5 – macOS (17 November 2026)

### 44. macOS port
- The Linux window layer (minifb) now also builds for macOS, where minifb uses Cocoa:
  - the Command key acts as Ctrl and Option as Alt;
  - clipboard via `pbcopy`;
  - file dialog and error messages via `osascript`.
- `macos/build_app.sh` (run on a Mac):
  - builds a universal binary (arm64 + x86_64);
  - wraps it in `MemRBCV Viewer.app`, an AppleScript applet that passes the files opened in Finder to the viewer;
  - document types `.qs2` and `.qdata` (owner) and `.rds`, `.RData`, `.rda` (alternate);
  - the icon, converted to `.icns`, and an ad-hoc signature.
- `macos/install.sh` / `uninstall.sh` install the app into `/Applications` and the command `memrbcv-view` into `/usr/local/bin`.
- GitHub Actions workflow `.github/workflows/macos.yml` builds and zips the app on GitHub's macOS machines.
- Checked in the Linux build environment by a type check for `aarch64-apple-darwin`: the minifb Objective-C part needs the macOS SDK, so a macOS binary can only be built on a Mac or by the workflow.

---

## Phase 6 – Minimum energy paths (17–18 November 2026)

### 45. String method (Ctrl+K)
- New module `string.rs`: simplified string method in the Sobolev metric.
  - Each iteration: rigid-rotation alignment of the images (Horn quaternions); upwind tangents; per inner image one S block of perpendicular PRSD_BB steps, in parallel, with the move limited to half the image spacing; smoothing; equal-arc-length reparametrisation; Area / Volume restoration.
  - A climbing image converges to the saddle.
- **Ctrl+K:**
  - builds a new string from the first and the last member with 34 interpolated images;
  - switches the C constraint off;
  - runs 200 iterations (or a typed count) in the background, Esc stops.
- **Ctrl+Shift+K** continues.
- The plot panel shows E over the normalised arc length.
- Saving replaces the file's `$StringTrans` with the new result, or with NULL when the string has not run.
- Command line: `--string N`, `--string-continue N`, `--string-images M`, `--string-climb on|off|auto`; results as `.qs2` and a `.csv` profile.
- `L12-stomatoflip.qs2`:
  - Analysis: the two end stomatocytes are related by a turn of the material parametrisation by π (the cup on the opposite material pole), and R's earlier string had collapsed onto the ends.
  - Result: the new string resolves the flip through a biconcave discocyte, barrier 0.443 aJ at s = 0.513. C is not monotonic along it.

### 46. Barrier in kT
- The string energy plot gives the barrier in aJ and in units of kT, with a second axis in kT (energy above the lower end).
- T = 298.15 K by default (kT = 0.004116 aJ); `--temperature T` sets it.
- The console output and the `.csv` profile (column `dE_kT`) report the same.

### 47. String convergence criterion
- The string stops when it has converged, for 5 iterations in a row:
  - the barrier changes by less than 10⁻³ kT;
  - the energy profile E(s) changes by less than 0.1 kT RMS (compared at equal arc length, so sliding along the path does not count);
  - the climbing image has |Gp| < 10⁻⁴.
- `--string-tol B,P,G[,W]` sets the tolerances.
- The climbing image now starts automatically once the path is stationary.
- The climbing image moves along the path to the vertex of the parabola through it and its neighbours, instead of an uphill gradient step. On the example its |Gp| falls to about 10⁻⁶ in 7 iterations instead of hardly changing.
- Smoothing only in the first 20 iterations of a new string.
- The converged stomatocyte flip has a barrier of 0.443054 aJ = 107.63 kT (298.15 K).

### 48. Number of string images
- `--string-images M` now also sets the number of images that Ctrl+K inserts in a window opened with it (default 34).

### 49. Strings after reopening
- `$StringTrans` (one entry per member) is read when a file is opened, and the string plot is shown again: energy over the arc length with the members' current energies, barrier in aJ and kT, climbing image, convergence state. Before, the generic chain plot over the member number was shown.
- The C constraint stays off for a reopened string.
- Checked: the energies of the saved members agree with the profile written at the end of the run, and the converged stomatocyte flip (107.6 kT) differs clearly from the straight-line start (1452 kT).

### 50. x axis of the plot panel
- **Shift+X** cycles the x axis of the chain energy plot and of the string plot:
  - C0, or the member number when C0 is constant;
  - the normalised arc length s, taken from the string or, for any chain, computed from the W distances between rotation-aligned members;
  - the integrated curvature C;
  - back to C0.
- Plain X keeps toggling the cross-section.

### 51. C0 of string images (fix)
- **Problem:** in strings between ends with different C0, the images move along the path with C0 interpolated. That C0 was kept only in the string run (CSV, `$StringTrans$C0`), not in the members. Saved files therefore had the initial C0 interpolation in `$C0`. The viewer recomputed the members' energies with it: after opening, the profile first showed the stored energies and then changed to wrong values.
- **Fix:**
  - the members now carry their C0 from the string;
  - `$C0` is written with it, rewritten in place when the number of members is unchanged;
  - files saved earlier are repaired on opening: C0 is taken from `$StringTrans$C0` when it differs from `$C0`.
- **Checked:** after a C0 = 0 → 20 string (Disco-Echino, 8 images), the energies computed from the saved file agree with the run's CSV, also for a file written by the previous build.

### 52. Energy without the C0² term
- **Ctrl+N** shows the energies in the plot panel without the pure C0 term ½ K_b C0² A of the Helfrich energy: E/Es and Wb in the chain plot, E in the string plot, with barrier and kT axis. Shift+N stays the exact Newton step.
- New column **E_wo_sqrC0** = E − ½ K_b C0² A (aJ) in the console table, the `--overall-process` report and CSV, and the string profile and CSV.

### 53. Animated GIF of a sweep
- **Ctrl+M / Ctrl+Shift+M** write an animated GIF of the sweep over the chain or string: members 1 … N … 2, looping, 120 ms per frame. Ctrl+M gives the 3D view only, Ctrl+Shift+M the 3D view with the plot panel and the active image marked.
- The frames are rendered as the window shows them, keeping info panel, scatter plot, colouring, rotation and size.
- Encoding with the `gif` crate, colour quantisation of the frames in parallel, in the background.
- Output: `<file>-sweep.gif` / `<file>-sweep-plot.gif`.
- **Ctrl+L / Ctrl+Shift+L:** dry run of the same sweep in the window at the GIF's speed; Esc stops.

### 54. Scatter plot in the GIF sweep

- `Ui.sweeping` is set while GIF frames are rendered (Ctrl+M / Ctrl+Shift+M) and during the dry run (Ctrl+L / Ctrl+Shift+L).
- `scatter_data` stores the member index of every point (`scatter_member`); `render_scatter` skips points of other members while sweeping, and spicule tips are limited to the current member.
- Sweep points are drawn as 3×3 dots at 60 % brightness, so pale mid-palette colours stay visible.
- Axes and colour range are those of all members, so frames are comparable; caption "(H, α, β) of shape k (C0 = …)".
- If C0 is constant over the chain (e.g. a converged string at fixed C0), the colour scale is the member number (label "member").
- Tested on a constant-C0 string (36 images, 70 frames) and a C0-varying chain (25 members, 48 frames).


### 55. Literature references in NUMERICAL_METHODS.md (section "AI Suggested References", DOIs checked against Crossref)

- New section 8 with 38 references, one representative or original per topic: energy model (Helfrich, ADE, SEN), spherical-harmonic surfaces, Sobolev gradients, gradient projection, constraint iteration, BB / adaptive BB / non-monotone line search / Armijo, SQP with composite trust-region steps, projected CG, Steihaug, inexact Newton, finite-difference and AD Hessian products, string method / NEB / upwind tangents / climbing image, Horn rotation, parabolic interpolation, Kramers.
- Bracketed citations [n] in sections 1–6.

### 56. Ctrl+N also without the C0-linear term

- Helfrich: W_H = K_b/2 (∫(2H)² dA − 2 C0 C + C0² A). Ctrl+N and the table column now remove both C0 terms, −K_b C0 C + ½ K_b C0² A, so what remains (½ K_b ∫(2H)² dA + W_ADE + Ws) does not depend on C0.
- `Doc::c0_terms(j, A, C)` and `Doc::e_wo_c0(j, E, A, C)` replace `e_wo_sqr_c0`; the plot uses the member's A and C (string plot: C of the string result).
- Column renamed **E_wo_sqrC0 → E_wo_C0** (console table, `--overall-process` report and CSV, string profile and CSV); plot titles say "without C0 terms".
- Check on a 25-member chain with C0 = 0 … 12: E rises from 20.6 to 1825 aJ, E_wo_C0 only from 20.6 to 40.9 aJ, and equals E + K_b C0 C − ½ K_b C0² A from the table's A and C.

### 57. SECURITY.md

- New document on IT risks: compiler and toolchain (Ubuntu rustc 1.91.1, `-Zbuild-std` with `RUSTC_BOOTSTRAP` for the Windows cross-build, unsigned binaries), third-party crates (about 30 compiled, pinned in `Cargo.lock`), `unsafe` code (FFI only), runtime exposure (preview handler), development process; with recommendations.
- Linked from README.

### 58. No company names

- Documents and metadata name no companies, only operating systems: author line without affiliation, `authors` in Cargo.toml without e-mail, Windows version resource CompanyName = author (resource objects regenerated with windres, exe rebuilt), macOS bundle identifier `org.memrbcv.viewer`; "Apple Silicon / Intel" → arm64 / x86_64, "Apple's SDK" → macOS SDK, "Microsoft 3D viewer" → Windows 3D viewer.
- Technical identifiers stay: registry path `Software\Microsoft\Windows\…`, Rust targets `*-apple-darwin`, `com.apple.quarantine`.

### 59. Sobolev weights de novo

- **Keys:** Ctrl+0 power 0 (wf = 1), Ctrl+1 power 1, Ctrl+2 Hessian diagonal (Ctrl+Shift+2 per degree l), Ctrl+3 physical (bending + shear), Ctrl+4 power 2. Plain digits stay repeat counts. Command line: `--weights power0|power1|power2|physical|hessian|hessian-l`.
- **Port of `Chain_weights()` (MemRBC.CUDA):**
  - physical: w = K_b (l−1)l(l+1)(l+2)/R⁴ + μ l(l+1)/R² + 1, wf = min(w)/w;
  - Hessian: Hutchinson estimate with 32 Rademacher probes per member and exact H·v (forward-mode AD), λ by least squares, averaged over members and x, y, z, floor 10⁻³ × median, wf = min(d)/d. Runs in the background; Esc stops.
- **Doc:** the minimisation model is replaceable (`RwLock<Option<Arc<MinModel>>>`). `recompute_weights` replaces it, clears the cached gradient norms and resets the BB history and trust radius of the sessions. Inserted / kept / string documents inherit the weights.
- **Saving:**
  - MemChain: `$basis$wf`, `$weights_power` (p or NA) and `$weights_type` (list as in R) are replaced, or appended to `$basis`. The R reference table is kept intact: the symbol `names` is referenced, or defined in place when the replaced element or the first attribute after the list defined it.
  - Converted 0.7.0 objects: written into the new MemChain.
  - Old MemRBC objects without `$basis`: the weights are used in the session only.
- **Fix:** saving a file with a stored `$StringTrans` without a string run in the session wrote `$StringTrans` as NULL. It is now left unchanged.
- **Tests:**
  - Hutchinson against the exact diagonal (L12 sample): median deviation 5 % per row with 32 probes (`cargo test --release -p memrbcv-core weights -- --ignored`).
  - Round trips on chain.qs2, L12-stomatoflip.qs2, Disco-Echino-Mf9-String.qs2 and memrbc.rds: energies unchanged; saving twice replaces `$weights_type`.
  - Minimisation of an inserted L12 member with S: E/Es = 5.3335227 after 3 presses with physical / Hessian weights, after 10 with power 1; power 2: 5.69 after 30.

### 60. Spicule count and spiculated areas in the tables

- New columns: `spic_S_pct`, `trans_S_pct`, `nonsp_S_pct` (Ctrl+S, (H, α, β) mixture) and `spic_R_pct`, `trans_R_pct`, `nonsp_R_pct` (Ctrl+R, linked tips). Each is the area of the class in % of the shape's area, from `Regions::frac` on the display mesh.
- Where they appear:
  - console table (after `P`);
  - `--overall-process` report and CSV (after `Nsp`);
  - string profile and CSV, which now also have `Nsp`.
- `Doc::region_pcts / region_cells / region_csv`; missing values print as NA. In the console table, a shape without a spicule result now prints NA in the spicule columns, so the columns stay aligned.
- Cost: about 0.1 s per member (16 members of the Disco–Echino string: 2.4 s for the whole table).

### 61. Threads per image for the string method

- `--threads-per-image K`: each string image's BB block runs with K threads per evaluation (`geom::with_threads`, a thread-local replacing the serial flag), and total / K images at a time (`string::parallel_layout`). The total comes from `geom::total_threads`: `--threads N`, else all logical CPUs, not limited to 16.
- With fewer inner images than total / K, the spare threads go to the images. Default K = 1, which keeps the previous behaviour (serial images), except that more than 16 CPUs are now used.
- The layout is printed at the start of `--string` and shown in the window's progress line.
- Results are identical for the layouts 2 × 1, 1 × 2 and 10 × 6 (2 iterations on the Disco–Echino string). No speed-up could be measured in the 2-core build environment.

### 62. Hierarchical string (--string-hsteps n,k, Ctrl+H)

- `string::spline_midpoints`: natural cubic spline, one tridiagonal solve for all components, value at the parameter midpoint of every interval. Unit test: exact for straight lines; 2.1e-3 against 5.9e-2 for the linear means on sin over uneven parameters.
- `Doc::refine_string`, for N members giving 2N − 1:
  - members rotated onto their predecessors (Horn) and the W arc length as parameter;
  - coefficients and C0 spline-interpolated; targets the neighbours' means;
  - constraint restoration (5 passes, 1e-11);
  - members inserted from the back (`with_member`);
  - a new `StringRun` with the BB step lengths carried over (geometric mean for new images) and the iteration count / history continued.
- **CLI** `--string-hsteps n,k` (k required): n × (refine, k iterations). It works on the current members, or after `--string N`. Output `<file>-hstring-nxk.qs2` / `<file>-string-N-hnxk.qs2` and the profile CSV.
- **Window:** k Ctrl+H runs one level, then k iterations (`run_string_mode(2, k)`). Without a count, a message asks for it.
- **Test** (L12 stomatocyte flip):
  - `--string-images 7 --string 30`: 9 images, barrier 0.443054 aJ = 107.63 kT;
  - `--string-hsteps 2,3`: 9 → 17 → 33 images with the barrier unchanged and |dB| < 1.3e-4 kT per iteration;
  - Ctrl+H in the window: 9 → 17 images.

### 63. Threads per image: default 6, spare threads, Ctrl+O

- With few inner images (e.g. one member inserted), every image was computed with 1 thread. Now `parallel_layout` gives each image at least K threads (default K = 6, as far as available) and shares the spare threads among the images, at most max(16, K) per image.
  - 1 inner image: 2 / 6 / 12 / 16 threads with 2 / 6 / 12 / 64 available;
  - 7 images on 64 threads: 7 × 9;
  - 15 images on 64 threads: 10 × 6.
- Ctrl+O switches between K (the `--threads-per-image` value) and 1 and prints the layout for the current string.

### 64. Baseline energy plot (Ctrl+B)

- Ctrl+B toggles `Ui.baseline`. The C0 terms are removed (as with Ctrl+N), then the line E_left + f (E_right − E_left) is subtracted, so the right end comes down to the left end's value.
- f = (x_j − x_1) / (x_N − x_1) along the current Shift+X axis (C0, normalised arc length s, or C). The member fraction is used where x is not usable (constant C0, unknown C). See `baseline_fracs`.
- It applies to E in the string plot (kT axis and barrier follow) and to E/Es and Wb in the chain plot. Titles: "baseline energy (no clear physical interpretation)". There is no effect on tables or files.
- Checked on the Disco–Echino string (C0 0 … 20, axes C0 and s) and on chain.qs2 (C0 1 … 1.6, axes C0 and C).

### 65. Ctrl+O: watch a command-line string run in a window

- The request "switch on screen by Ctrl+O" was first misread as a threads toggle in the window (step 63). That toggle is removed again; `--threads-per-image` stays.
- `--string`, `--string-continue` and `--string-hsteps` now run in a worker thread (`string_work`), and the main thread waits.
  - **Terminal key:** Ctrl+O typed in the terminal is read in raw key mode. Linux / macOS: `libc` termios with ICANON and ECHO off and ISIG on; the terminal is restored at the end, while the window is open, and on SIGINT / SIGTERM. Windows: `ReadConsoleInputW`. The key opens `run_window` on the main thread.
  - **Shared state:** `ui::LiveRun` holds the current document, the result, the status, a cancel flag and the window's notifier. The worker publishes every iteration and every new document (refinement level). `View::start` attaches to it: the profile is shown live, the document is swapped at each level, and Esc sets the cancel flag.
  - **Closing the window:** the run continues; Ctrl+O opens the window again. `--show` opens the window from the start.
- Tested through a pseudo-terminal under Xvfb with `--string-hsteps 1,2` and `1,4` (Ctrl+O, live 17-image profile, Ctrl+Q): the run continued and saved its result.

### 66. Esc did not stop a command-line string run shown in the window (fix)

- **Cause:** `Doc::run_string` held the document's `string_run` lock for the whole run. When a refinement level gave the window a new document, the window read the lock (`swap_doc`) and waited until the level was finished. Its keys, Esc included, were only handled then (Esc pressed at 14 s, seen at 45.7 s).
- **Fix:**
  - `run_string` takes the run state out of the document while it iterates and puts it back at the end.
  - `swap_doc` only uses `try_lock`.
- **Test** (pseudo-terminal, `--show --string-hsteps 2,6`, Esc at 14 s): handled at once; the run stopped after the current iteration (32), skipped level 2 and saved 17 images. A normal run still writes `$StringTrans`.

### 67. Harmonisation with MemRBC.CUDA

- The R sources were checked (StringTrans, StringTrans_newton, StringTrans_resample, Chain_saddle, PRSD_Chain, Newton_Chain, Chain_weights, Chain_load / Chain_save / Chain_members / Chain_bind). R can continue every chain and string of the viewer on the GPU. The details are in [HARMONIZATION.md](HARMONIZATION.md).
- **Fix:** `$StringTrans` without `E_unit` is converted by R's `Chain_load` as the old E/Es format (E × Es). The viewer now writes `E_unit = "aJ"` plus `x0`, `GN`, `c0_mode = "arc"`, `ortho_proj = TRUE` and a logical `converged`, for both the patched stream and converted 0.7.0 objects.
- **Reading:** R strings of the old format (no `E_unit`, no `method`) are converted to aJ, as R does.
- **Open points**, see HARMONIZATION.md: the arc-length metric (R wf, viewer 1/wf), the automatic C constraint of the viewer against R's `fixC`, the per-member viewer fields after R member operations (R patch suggested, not applied), and `$history`.

### 68. MemRBC.CUDA: member chunks for long strings (R side)

- In MemRBC.CUDA (not the viewer): `options(MemRBC.CUDA.chunk = k)` / `chunk = k` in `StringTrans`, `PRSD_Chain`, `Newton_Chain` and `Chain_weights`. `.ch_energy`, `.ch_eg` and `.ch_hvp_op` work on at most k members at a time (`narrow` slices), so viewer strings with up to 129 images fit on one GPU.
- Syntax-checked with R 4.1 from the Ubuntu archive. torch could not be installed in the build environment (CRAN / torch CDN not reachable), so `tests/testthat/test-chunk.R` (chunked = unchunked for energy, gradients, H·v, PRSD sd / bb, Newton, StringTrans) is still to be run. Uncommitted in the MemRBC-CUDA git repository.

### 69. qs2 checksum; upgrade of older viewer strings on saving

- R's `qs_read` warned "hash not stored" for viewer files, because the header hash was 0.
  - The viewer now writes the hash as qs2 does: XXH3-64 (`twox-hash`, already a dependency of ruzstd) over all bytes after the 24-byte header, 0 → 1, little endian at offset 16.
  - Checked against qs2's own `xxhash.c`, compiled with gcc: the stored and recomputed values agree.
- **Upgrade on saving:** a `$StringTrans` of an older viewer (no `E_unit`, method "MemRBCV viewer …") that was not replaced in the session gets `E_unit`, `c0_mode`, `ortho_proj`, `x0` and `GN` appended. This uses `set_list_elems` on the `$StringTrans` list span (`st_span`). Without `E_unit`, R's `Chain_load` multiplies E by Es.
- **Test:** D2E22p-C0_0-14-string-string-4000-string-6000.qs2 (128 images) resaved with `--keep N:1-128`: hash valid, 21 `$StringTrans` fields, all 14 top-level elements kept.

### 70. Orientation: shapes with negative volume are mirrored in z

- `Doc::fix_orientation` runs on loading. It computes each shape's volume on a coarse GLS grid (n = min(grid_n(L), 40)); for V < 0 the z block of the coefficients is negated (`set_coef`, so the shape counts as edited and is saved mirrored). The mirrored shapes are reported (`orient_note`, info line "Orientation", stderr).
- A = ∫|Xu × Xv| is always positive. V and C change sign with the orientation, so the volume sign is the criterion: a C < 0 with V > 0 can be physical and is left alone.
- Test `core/tests/orient.rs`: chain.qs2 with members 2 and 4 mirrored, saved and loaded again: both are mirrored back, and V, C and E equal the original values to 1e-9.
- Cost: 128 members at L = 22 load in 2.3 s in total (2 cores).

### 71. Tip traces across the members (Ctrl+T)

- `Ui.show_tip_trace`, `tiptrace_lines`: the members are ordered by C0 (ties by number) and taken up to the current member. Their tips (`tips_uv`) are linked with `spicules::tracks` (closest pairs, cutoff 0.35 rad) and mapped onto the current surface (`track_points`). The polylines are cached by tips and coefficients.
- In the window only spicules already computed by the background prefetch are used ("k of m ready"; redraw on each prefetch notification). GIF frames and the dry run compute missing ones, so every frame is complete.
- Renderer: colour per polyline (`RenderOpts::line_colors`, `render_lines(..., line_colors, ...)`). Tip traces are pink (1.0, 0.36, 0.72), the tracks of Q / Alt+Q stay green.
- Checked on the Disco–Echino string: 19 traces over 13 members at member 13; GIF of 30 frames with the traces growing over the sweep.

### 72. Chains without SEN reference; Shift+Ctrl+F inserts the standard one

- `ShapeSet.sen` is false for a MemChain with `$ref` NULL or missing. Then `model_par()` sets Ka = μ = 0 for all energy models, so Ws and its gradient vanish as in MemRBC.CUDA. Info "Assumed: no SEN reference …".
- Shift+Ctrl+F (`Doc::with_standard_ref`): `aref = aref_standard()`, `sen = true`. The models are rebuilt (display, GLS, minimisation model on the stored grid), cached results are dropped, the current member stays selected, and `ref_new` is set.
- Saving (`write_ref`): top-level `$ref` = list(gi11, gi12 = −2F/D, gi22, dA, ARef [3×3] with dim, Lref = 1, source), replacing `$ref = NULL` or appended. It uses the `names` and `dim` symbols defined before it.
- **Test:** example chain D2E9 of MemRBC.CUDA with `$ref <- NULL` (R 4.1, `saveRDS`):
  - the viewer shows Ws = 0;
  - after Shift+Ctrl+F and V the energies equal the original (Ws 0.6656 / 67.1296);
  - R's `readRDS` of the written stream gives gi11 / gi22 / dA equal to R's reference (rel. 1e-13; gi12 is round-off zero) and ARef identical.

### 73. Reference shape (Ctrl+F); reference recomputed on loading

- `MinModel::from_set` always builds the reference from `ARef` (l = 1) on the stored grid (`Model::new`), as `Chain_load(ref_init = TRUE)` does. Stored gi11 / gi12 / gi22 / dA are only compared: the deviation is relative to the metric scale, gi12 scaled by gi11 / gi22 because it is round-off zero for the ellipsoids. It is reported when above 1e-8. D2E9, L12-stomatoflip: equal to round-off.
- Ctrl+F (`Ui.show_ref`): `Doc::reference_view` (coefficients with only the l = 1 rows = ARef, computed once) is drawn through `render_lines(REF_SHAPE, …)` in the current view, scale and colour field. Info panel: semi-axes (column norms × 0.4886), A_ref, V_ref, and whether / how the reference is used.

### 74. Grid switch Fibonacci ↔ Gauss–Legendre (Ctrl+G, --other-grid)

- `Grid::fibonacci(n)` reproduces MemRBC.CUDA `Grid_Fibonacci(n)` (U, V; weights wp = 4π/n/sin U).
- `MinModel::with_grid` gives the same model on another grid.
- `Doc::toggle_grid`: stored WGrid ↔ `Grid::gls(grid_n(L))` (= `Grid_for_L(L, "RGrid")`), and GLS / no stored grid ↔ `Grid::fibonacci(n(n+1))` (= `Grid_for_L(L, "WGrid")`). Sobolev weights are kept, entries (views, |Gp|) are cleared, sessions reset their metric. With `grid_alt`, energies and |Gp| come from the minimisation model. The file's grid is unchanged; `write_ref` always uses the stored grid.
- The key is Ctrl+G, because Ctrl+B is the baseline energy plot.
- **Test, L12-stomatoflip** (stored Fibonacci, 4692 points ↔ GLS n = 68, also 4692 points):
  - member 1: A 140.0000 / 140.0047, V 100.0000 / 99.9898, E 109.35253 / 109.35182 aJ;
  - inserted member, 15 S: E/Es 5.3335227 (Fibonacci) vs 5.3333541 (GLS), |Gp| 8.1e-6 vs 3.4e-6.
- **Test, chain.qs2** (GLS 1482 points ↔ Fibonacci 1482): E 18.43060 / 18.42965.

### 75. Gradient spectrum per degree l (Ctrl+D)

- `MinModel::gradient_spectrum`: projected Sobolev gradient d (as for |Gp|, Area / Volume) and unweighted d / S, summed in squares per degree l. `Doc::gradient_spectrum(j)` uses the minimisation model in use, so the grid switch of Ctrl+G applies.
- `Ui::draw_spectrum`: log plot over l in the plot panel (blue Sobolev, orange unweighted), cached by coefficients / C0 / grid / weights, so it updates after every step. Switching it on prints the table to the terminal.
- **Example:** L12-stomatoflip member 1, converged on the Fibonacci grid (|Gp| 3.7e-14), has |Gp| 2.1e-3 on the GLS grid of the same size. The unweighted spectrum rises from 1.9e-3 (l = 1) to 0.44 (l = 11), mostly odd l. For the inserted, unrelaxed member the spectra of the two grids nearly coincide; the gradient is dominated by the physics.

### 76. Cyclic x-y-z coefficient rotation (Ctrl+X all members, Alt+X current shape)

- `Doc::rotate_xyz(which)`: coefficient blocks [x, y, z] → [y, z, x] (`set_coef`, so edited). Minimisation sessions (coefficients and undo stack; BB / trust region reset) and the images of a running string are permuted alike. ARef / `$ref` are unchanged.
- A cyclic permutation is a proper rotation (det +1): the first fundamental form E, F, G of the shape and the reference metric at each parameter point stay, so A, V, C, Wb and Ws are invariant.
- Test `core/tests/xyz.rs` (L12-stomatoflip): E, A, V, C, Ws unchanged to 1e-9 after one rotation, the blocks permuted as specified, three rotations give the original coefficients. Window: the stomatocyte seen along the three axes in turn.

### 77. Pole alignment by re-parametrisation (Ctrl+J, Ctrl+Shift+J)

- `Doc::reparametrised(j, R)`: X′(p) = X(Rp) projected onto the harmonics (GL in cos u with L + 4 points × uniform v with 2L + 4 points, exact). Identity reproduces the coefficients to 3e-14.
- `Doc::pole_rotation(j)`:
  - the shape axis is the distinct principal axis of the area-weighted second moment (Jacobi eigen-solver);
  - the two pole points are the surface points nearest to that axis (sampling grid, then a local search on the sphere down to 1e-10 rad);
  - the reference pole is the distinct axis of GᵀG, with G = ARefᵀ T and T the l = 1 harmonics at the unit vectors (no assumption on the m ordering);
  - R is the smallest rotation taking the reference pole to the shape pole (Rodrigues).
- `Doc::align_poles(from, which)`: applies R of `from` to the members `which`. Sessions get the new coefficients (undo cleared, metric reset), a running string its images. The report gives the tilt, the miss of the second pole and Ws before / after.
- MemRBC4 had `rotUV` (least-squares refit on the grid) and the Pinchon–Hoggan block rotation with precomputed J matrices (`RotateX.R`). The projection gives the same as the latter for any L without precomputed matrices.
- **Test** `core/tests/poles.rs` (L12-stomatoflip):
  - the file's stomatocyte is already aligned (0.03°);
  - after a 40° tilt (Ws 1.4997 → 29.24 aJ), alignment gives 0.006° and Ws = 1.499653 aJ;
  - A, V, C, Wb are invariant to 1e-9 on the GLS grid and to ~1e-5 on the Fibonacci grid.

### 78. Free rotation of the parameter sphere (Ctrl+U mode); axis shuffle and principal-axis alignment removed

- Removed on request: Ctrl+X / Alt+X (`rotate_xyz`, embedding permutation) and Ctrl+J / Ctrl+Shift+J (`pole_rotation`, `align_poles`, principal-axis search) with their tests.
- Kept: `Doc::reparametrised(j, R)` (exact projection).
- New:
  - `Doc::rotate_param(which, R)`: coefficients, minimisation sessions (undo cleared) and running string;
  - `param_rotation(axis, deg)`.
- Ctrl+U toggles the mode (`Ui.uv_mode`):
  - ↑↓ ±5° about the parameter y-axis (as rotUV du), ←→ about z (dv), PgUp / PgDn about x;
  - Shift: all members;
  - the pole axis is switched on;
  - the message shows the net rotation (angle, axis) of the mode and Ws before / after, E;
  - Esc or Ctrl+U leaves it.
- Test `core/tests/poles.rs`: 8 × 5° about y gives Ws 1.4997 → 30.25 aJ, A / V / C / Wb unchanged (GLS: 1e-9 … 1e-14, Fibonacci: < 1e-4); 8 × −5° restores the coefficients to 3e-13. Window: 6 × ↑, Ws 1.50 → 17.97 aJ, the pole axis turned, the surface unchanged.

### 79. Linux binary for older glibc; macOS check

- The Linux binary built on Ubuntu 22.04 needed glibc 2.34 and did not start on albedo (glibc 2.28).
- `source/tools/build-linux-oldglibc.sh` links against the C library of Ubuntu 18.04 (glibc 2.27, libgcc 8):
  - the sysroot is unpacked from the archive packages, with absolute symlinks made to point into it, and libgcc_s from 18.04;
  - libdl / libpthread / librt are linked explicitly, since they are separate libraries before glibc 2.34;
  - only the target binary is linked this way, the build scripts keep the host libraries.
- Result: highest symbol version GLIBC_2.25. Same energy table under the glibc 2.27 loader (`ld-2.27.so --library-path …`) as on the host; the window opens.
- `bin/linux/memrbcv-view` is now this build.
- macOS: `cargo check --target aarch64-apple-darwin -Zbuild-std` passes with all new code (terminal key reader via libc). For the check only, minifb's build script needs the x11 feature (it tests the host OS) and a stub C compiler for its Objective-C files. The app itself is built by `macos/build_app.sh` on a Mac or by the GitHub Actions workflow.

### 80. Reference symmetry axis (green); re-orientations marked in the trace

- `Doc::ref_axis_dir`: embedding direction of the distinct semi-axis of the ARef ellipsoid (eigenvector of G Gᵀ, G = ARefᵀ T; z for `ARef_standard()`). `Doc::ref_axis` draws it through the shape centre with the length of the pole axis.
- Renderer: `RenderOpts::axis2`, drawn like the pole axis in green. Info panel: direction and angle to the pole axis.
- Re-orientations: `Doc::rotate_param(which, R, label)` creates a session for each rotated member if needed and appends a trace row with method "Reorient" (`Session::mark`): E, |Gp|, max|c| after the rotation. `draw_trace` draws green dashed vertical lines with the label "reorient" (once per run of consecutive rotations). `$min_trace` stores method code 5, so the marks survive saving and reloading.
- No automatic re-orientation, as requested; the rotation stays manual (Ctrl+U).
- Checked in the window: 2 × ↑, 10 S, 1 × ↑, 5 S, V, reload. The trace shows the earlier sessions, the restarts and the green "reorient" lines; |Gp| jumps to ~1 at each re-orientation and decreases under S.

### 81. String images along the full gradient (--string-perp off, Alt+K)

- `string::set_string_perp` / `string_perp` (default on). In `bb_block`, non-climbing images use d instead of d⊥ when off, with the Armijo test on ⟨d, d⟩_W. The climbing image and g0 = |d⊥| (convergence measure) are unchanged. `$StringTrans$ortho_proj` records the mode; the `--string` output names it.
- **L12 stomatocyte flip**, 9 images, 30 iterations, no climbing image:

  | Iteration | Barrier, perpendicular (aJ) | Barrier, full gradient (aJ) |
  |---|---|---|
  | 10 | 0.460045 | 0.458046 |
  | 20 | 0.444651 | 0.443944 |
  | 30 | 0.443054 | 0.443057 |

  max |g⊥| at the end 3.0e-2 vs 2.2e-2: practically the same (symmetric barrier).
- **Disco–Echino string** (C0 0 … 20, E rises by ~5000 aJ along the path), 10 iterations:
  - full gradient: profile change per iteration 1.7e4 kT (3.5e4 at it 5) vs 9.4e3 kT;
  - max |g⊥| 6.7 vs 9.1; path length 4.72 vs 4.41;
  - the images slide downhill and are pulled back by the reparametrisation each iteration.

### 82. C0 of the active member by keys (Alt+Up / Alt+Down); monotonic check

- `Doc::set_c0(j, c0)`: main members only. If the chain's C0 are monotonic (non-strict, either direction) and the new value would break this, it is refused with the neighbours' values. A chain that was not monotonic gets a note.
- Effects: entry c0 override (cached results dropped); the session's C0 is updated (metric reset, trace row "C0", method code 6); a running string uses it too. Saving writes `$C0` (in place, or with the restructured chain).
- Keys: Alt+Up / Alt+Down ± 0.1, with Shift ± 0.01; the repeat count multiplies the step; the value is rounded to 1e-6. The |Gp| plot draws "C0" rows as orange dashed lines, like the green "reorient" lines.
- Test `core/tests/c0.rs` (chain.qs2, C0 1.0 … 1.6):
  - 1.3 → 1.35: E 58.9116 → 59.9703 aJ;
  - 1.55 refused (neighbours 1.2 / 1.4); equal to a neighbour allowed;
  - ends: first member down to 0.5 allowed, up to 1.2 refused; last member to 2.0;
  - saved and reloaded `$C0` = [0.5, 1.1, 1.2, 1.4, 1.4, 1.5, 2.0].
- Window: Alt+Up 1.3 → 1.4; `5` Alt+Up → 1.9 refused; Alt+Shift+Down 1.4 → 1.39.
- Tests: sample files from `MEMRBCV_SAMPLES` or `samples/`; a missing sample skips the test with a message (several samples were removed from `samples/`).

### 83. Security hardening after the external review (2026-12-01)

- **Decompression:** ruzstd 0.9.1 (RUSTSEC-2026-0344). `rser::set_max_decompressed` / `max_decompressed`: limit of the total decompressed size, default 2 GiB, for gzip / bzip2 / zstd (`read_limited`), xz (`LimitedWriter`) and all qs2 blocks together (`zstd_block(z, before)`).
- **Preview handler** (`preview/src/lib.rs`):
  - `ffi!` macro: `catch_unwind` around every COM method; `DllRegisterServer` / `DllUnregisterServer` likewise.
  - `pv` / `th` return raw pointers; Release takes the window and site out of the `RefCell` before `DestroyWindow` and the site's `Release`; no borrow across Win32 / COM calls.
  - File read capped at 512 MiB, shared as `Arc<Vec<u8>>` (no copies); parsing on a 32 MB-stack thread with a 1 GiB decompression limit and a 30 s timeout (`recv_timeout`; the worker keeps a `BusyGuard`, so the DLL is not unloaded under it).
  - `dll_path` checks `GetModuleHandleExW` and truncation; `LockServer(FALSE)` saturates.
- **Window layer** (`core/src/winview.rs`): `Slot { view: RefCell<View>, alive }`; `with_view` borrows briefly (`try_borrow_mut`); `wndproc` = `catch_unwind(handle)`; creation via a hand-over `Cell<Option<Box<Slot>>>` (no double free); class registration under a `Mutex`; `zeroed` is `unsafe`; `GlobalFree` / `DeleteObject` on error paths; the notifier posts only while `alive`.
- **macOS:** message box via `osascript -e 'on run argv' …` with title and text as arguments; zenity `--no-markup`.
- **Old-glibc build script:** pinned SHA-256 of the four Ubuntu 18.04 packages.
- **Tests:** `core/tests/limits.rs` (bomb.rds: 300 MB of zeros in 9.6 kB, refused at 64 MiB in 0.11 s; 100 000 nested lists refused). Under Wine 6 (with a small `ProcessPrng` shim, as Wine 6 lacks `bcryptprimitives.dll`):
  - the viewer window: keys, mouse drag, Alt+F4 → clean exit;
  - a C test host for the preview / thumbnail handler with chain.qs2, L12-stomatoflip.qs2, bomb.rds and random bytes: previews in 54–94 ms, bomb refused after 1.6 s, thumbnails E_FAIL for the two bad files, all reference counts back to 0, `DllCanUnloadNow` S_OK.
- `bin/SHA256SUMS` lists the checksums of the delivered binaries.

### 84. Basis tables, vectorised sums, optional mixed precision (2026-12-01)

- **Basis tables** (`geom.rs`): `Model.tables: Arc<Tables>` with `OnceLock` tables of Y, Yu, Yv, Yuu, Yuv, Yvv per grid point (point-major, 6 × ai), float64 and float32; built at the second evaluation (a single view, e.g. the Explorer preview, builds none), at most `TABLE_MAX_BYTES` = 1 GiB each, else the basis is evaluated on the fly as before.
- **Kernels:** `Model::points<T: TabVal>` (pass 1 per chunk of grid points), `dot_mixed` (8 partial sums, float64), gradient pieces summed in `T` for `T::BLOCK` points (f32: 32, f64: all) and then added to float64. `points_any` / `grad_points_any` dispatch to `#[target_feature(enable = "avx2")]` versions when `is_x86_feature_detected!("avx2")` (switch off with `MEMRBCV_NO_AVX2=1`); no FMA, so the results are bit-identical.
- **H·v** (`hvp.rs`): `Num::NP / part / from_parts` split dual numbers into float64 parts; the sums over the basis use `dot_mixed` and plain axpy loops on the parts.
- **Mixed precision:** `geom::set_precision_mixed(on, switch)`, `precision_mixed`, `mixed_switch` (default 1e-3), `mixed_for(gpn)`, thread-local `with_f32` / `F32Guard`. `Session::use_f32` (last |Gp| > switch) for the gradient / line-search evaluations of `prsd_step` and the BB loop of `prsd_bb` (trace info "mixed precision"); `string::bb_block(…, f32)` per image by its |g⊥| of the previous iteration (`StringResult.mixed_images`, printed as "f32: n image(s)"). Constraint iterations, recorded states, Newton, weights, string profile and climbing image stay float64. Option `--precision double|mixed[:G]`, key Alt+P, info-panel line.
- **R compatibility:** coefficients, energies and all saved reals remain float64 (`$phi` double, `$StringTrans$E` from float64 evaluations); nothing in the file format changes.
- **Checks:**
  - float64 results vs before: max relative difference 3.6e-15 (E, gradients, H·v; L = 12, 22, 9 point-symmetric); AVX2 and non-AVX2 bit-identical.
  - timings, one thread: L = 12 E+grad 19.0 → 5.8 ms (mixed 3.5), H·v 27.3 → 10.1 ms; L = 22 E+grad 174 → 49 ms (mixed 36), H·v 242 → 85 ms.
  - `--string 30` on L12-stomatoflip (34 images, 2 threads): 534 s (previous binary) → 137 s (float64), 132 s (mixed).
  - `core/tests/precision.rs`: table vs on-the-fly to 1e-14; mixed vs float64 E 2e-10, gradient 2e-7; S + N minimisation mixed vs float64: same E (3e-14 aJ), |Gp| 1e-11; float32 |Gp| floor 6.5e-8 at the converged shape.
  - Windows build under Wine and old-glibc Linux build: `--precision mixed --steps 20S` runs; saved `$phi` is double.

### 85. Toggle of the C constraint (Alt+C, --fix-c)

- `CMode { Auto, On, Off }` with `set_c_mode` / `c_mode` (global, lib.rs). `Doc::fix_c(j)`: Off → never; On → every member; Auto → as before (inner members of a chain with equal C0, not strings).
- `Doc::apply_c_mode()`: existing sessions take or drop the constraint via `Session::set_fix_c(mm, on)`: C fixed at its present value, BB history and trust region reset, Newton projects onto the constraints again, trace row "Constraint" (method code 7 in `$min_trace`), drawn as a violet dashed line "C fix" in the |Gp| plot.
- Key Alt+C cycles auto → off → on → auto (message with the mode, the active member's constraints and the changed sessions); the info panel shows the constraints when not automatic. Option `--fix-c auto|on|off` for `--steps` and `--overall-process`. Strings never use it.
- Test `core/tests/cconstraint.rs` (chain.qs2, C0 1.0 … 1.6, member 4): auto: no constraint; on: 5 S blocks keep C = 87.0745338583; off: session changed, trace row "Constraint", C → 87.2989; on again: C fixed at the new value; unchanged mode: no session changed.
- Window (Linux, Xvfb): Alt+C three times prints off / on (sessions changed: 4) / auto (sessions changed: 4).

### 86. Wavefront .obj export (Alt+O Fibonacci, Alt+Shift+O Gauss-Legendre, --obj)

- `geom::sphere_triangulation(u, v)`: QuickHull of the grid points on the unit sphere (convex hull = spherical Delaunay triangulation), outward faces; checks that every point is a vertex and that there are 2N − 4 triangles. Fibonacci grids up to L = 22 (14042 points) in 0.08 s.
- `Doc::obj_mesh(j, fib)`: grid = the stored grid if it is of the requested kind, else `Grid::fibonacci(n (n+1))` or `Grid::gls(n)`, n = grid_n(L); positions from `Model::evaluate` on that grid; only used vertices (the Gauss-Legendre seam column is dropped), orientation by the sign of the enclosed volume, vertex normals from the faces; header comments (source, L, C0, grid, mesh and shape volume).
- Key Alt+O / Alt+Shift+O (`View::save_obj`): `<file>_shape<k>_fib.obj` / `_gls.obj` next to the file; option `--obj fib|gls FILE` with `--shape K`.
- Checks: `core/tests/obj.rs` (triangulations for L = 2, 6, 12, 22: 2N − 4 faces, every edge once in each direction; chain.qs2 member 2: closed, outward, mesh volume 147.64 / 147.07 vs 148.23); L12-stomatoflip: 4692 / 4624 vertices, Euler characteristic 2, no open or non-manifold edges, vertex normals agree with the faces; keys tested in the Linux window (Xvfb) and in the Windows build under Wine.


### 87. Fix: Alt + arrow keys on Windows

- Windows delivers Alt + key as WM_SYSKEYDOWN; the window procedure passed only Alt + letter to the viewer, so Alt+Up / Alt+Down (C0 ± 0.1, with Shift ± 0.01) did nothing on Windows (Linux and macOS were not affected). Alt + arrow keys and Alt+PageUp / PageDown are now handled too; Alt+F4, Alt+Space, Alt+Tab stay with the system.
- Checked under Wine (chain.qs2, member 4): Alt+Up 1.3 → 1.4, Alt+Up refused (1.5 > neighbour 1.4), Alt+Shift+Down 1.4 → 1.39, Alt+Down 1.39 → 1.29.

### 88. Keyboard help (Alt+H)

- `ui::HELP_KEYS`: sections (View, Chain and plots, Minimisation, Members, String, Files and export) of (keys, action); `draw_help`: opaque panel over the whole window, title line with the hint, sections in 1–3 columns (as many as fit, balanced by lines; per-column widths), keys bold and right-aligned, actions left-aligned; theme follows the background (dark / light).
- `View.show_help`, `help_scroll`: Alt+H toggles; while open, ↑ ↓ PgUp PgDn Space Home End and the wheel scroll, Esc closes, any other key closes the help and is then handled as usual. The bottom hint line names Alt+H.
- Checked in the Linux window (1000 × 800: two columns; 600 × 500: one column, scrolling) and in the Windows build under Wine.

### 89. Langevin dynamics and MALA (Ctrl+J, --langevin)

- `core/src/langevin.rs`: xoshiro256++ RNG (Box–Muller normals, one stream per member from seed and index); `Target` trait; `step()` (MALA / ULA with a `Precond`); `Precond` M = S^½(I − Σ(1 − c_k) q_k q_kᵀ)S^½ (apply, noise, inverse quadratic form); `constraint_precond()` (Area / Volume penalty normals, κ_ref by 25 power iterations with `lagrangian_hvp`); `ShapeTarget` (W = E + ρ(ΔA² + ΔV²), ρ = $par$rho); `Run` (members in parallel with `parallel_layout`, burn-in adaptation of dt towards 0.574, samples, snapshots).
- `Doc::run_langevin`, `langevin_w` ($Langevin as $MMC plus dt, par with method, dt0, burnin, adapt, rho, seed, weights, constraint_mobility, precision), `lch_w` ($LCh entries as .lch_add()); written by `write_tracks` (replace $Langevin; append to an existing $LCh by patching its length; new elements otherwise) using `rwrite::item_bytes` (items for an existing stream: only symbols already defined, XDR or little-endian); MemRBC 0.7.0 conversions get them in the new object.
- `shapes.rs`: `$LCh` snapshots (every member of every entry) read as snapshot shapes, labels `$LCh[[i]] member j (app step s)`, at most 20000; `la_label` replaces `la_index`.
- Window: Ctrl+J (background run, live members, `LangHist` plot of E over the steps with burn-in and ⟨E⟩ ± sd), Alt+J MALA ↔ ULA, Shift+J plot; help overlay section "Langevin / MALA". CLI: `--langevin N[,dt]`, `--mala`, `--seed`, `--langevin-burnin`, `--langevin-snap`, `--langevin-sample`, `--langevin-adapt`, `--langevin-precond`, `--rho`; summary table; STOP_LANGEVIN.txt.
- Tests (`core/tests/langevin.rs`): RNG moments; MALA on an anisotropic Gaussian exact (variance ratios 0.997–1.0), ULA biased as theory (1.109–1.118 for 1/(1 − dt/2) = 1.111); reduced-mobility preconditioner: noise covariance = M, inverse consistent, MALA exact; run / save / reload / second run appends to $LCh. `core/tests/langevin_shape.rs` (ignored, minutes): equipartition at the L12 minimum, MALA 255.6 / 252.2 kT for 250.5 kT; ULA dt = 0.01: 257.7 / 265.5 kT; with plain S the step was 1e-5 and only 10 kT were reached.

### 90. Langevin trajectories in Ctrl+L / Ctrl+M; 100 snapshots per run

- Snapshots every N/100 steps by default (window and `--langevin`; `--langevin-snap K` overrides), so a run of 1000 steps records 100 snapshots of all members in $LCh (before: one, every 1000 steps).
- `ShapeSet.la_member` (member, step) for $LCh and session snapshots; `Doc::trajectory(j)`, `Doc::member_of(j)`, `Doc::with_snapshots(snaps)` (the run's snapshots become trajectory shapes after a window run; grid switch, string run, $Langevin and $LCh carried over).
- `View::frame_seq`: Ctrl+L / Ctrl+M use the current member's trajectory when the Langevin plot is on or a trajectory snapshot is selected (also $LCh from R files), else the member sweep; GIF `<file>-langevin-member<k>[-plot].gif`; the Langevin plot marks the step of the frame.
- Checked in the Linux window: `300` Ctrl+J on chain.qs2 → 100 snapshots × 7 members; Ctrl+Shift+L plays 100 frames with the step marker; Ctrl+Shift+M wrote a 100-frame GIF (7.5 MB at 1000 × 800).

### 91. Parameter dialog (Alt+E): elastic moduli and reference z scale

- `Doc::with_params([K_b, K_ADE, Ka, mu], zscale)`: new `Params` and the Z column of ARef multiplied by `zscale`; models, display model and minimisation model rebuilt (same grid, also the Ctrl+G one, and the same Sobolev weights), SEN reference recomputed from ARef; sessions kept, each with a "Params" trace row (method code 8); `par_new` / `ref_new` for saving.
- `ShapeSet.par_nodes`, `Doc.par_off`: payload offsets of the $par doubles, resolved at loading; `write_par` writes the four moduli in place; `write_ref` writes $ref as for Shift+Ctrl+F.
- Keys `Key::Enter`, `Backspace`, `Tab`, and `Char('.')` (period, numpad decimal, comma) on Windows and Linux / macOS. Dialog `ParamEdit` / `draw_params`: fields with caret, the reference semi-axes, error line; Enter applies, Esc cancels; it takes all keys while open.
- Test `core/tests/params.rs` (L12-stomatoflip): K_b × 1.5 → W_H × 1.5 exactly, W_ADE and Ws unchanged; reference z × 1.1 with Ka × 2, mu × 0.5: Ws 1.4997 → 4.9674, W_H unchanged; saved and reloaded: $par values and ARef as set, E equal to 1e-9. Window: Linux (Xvfb) and Windows build under Wine (Alt+E, Tab, typing 7.5, Backspace, 25 → Ka 7.25).

### 92. Parameter dialog: absolute reference coefficients x, y, z; standard values

- `Doc::ref_coefs(aref)`: column lengths of ARef (the l = 1 coefficient of each coordinate for an axis-parallel ellipsoid; semi-axis = 0.4886 × coefficient). `Doc::with_params(moduli, [x, y, z])` sets them absolutely (each column rescaled, direction kept; a zero column takes the direction of ARef_standard()).
- Dialog with 7 fields (K_b, K_ADE, Ka, mu, ref x, ref y, ref z), each with a "standard" button (MemRBC defaults: Params::default(), ARef_standard() = 7.731, 7.731, 5.076) and the S key for the selected field; buttons "all standard", "Apply (Enter)", "Cancel (Esc)"; clicks are hit-tested against the rectangles of the last drawing (`ParamEdit.hits`); the dialog takes all clicks and keys while open. The semi-axis of the typed coefficient is shown live.
- Test `core/tests/params.rs`: z set to 1.1 × 5.076 with x, y kept (ARef columns as expected); setting x, y, z to the standard values gives ARef_standard(); saving / reloading as before. Window (Linux): Ka typed 9, then its "standard" button → 5, ref z typed 6, Apply button → only the reference changed (7.731, 7.731, 5.076 → 6). Windows under Wine: ref z 5.5 by keys.

### 93. Langevin / MALA in MemRBC.CUDA (R)

- `R/Langevin.R` of MemRBC.CUDA: `Langevin(ch, nsteps, dt, kT, mala = TRUE, burnin, adapt, target_acc, precond = "auto", sample_every, LChfreq = nsteps / 100, seed, chunk, ...)`, all members batched on the GPU; helpers `.lg_precond` (QR of S^½∇Q per member on the CPU, eigen of the penalty stiffness, κ_ref by power iteration with `.ch_hvp_op`), `.lg_apply` / `.lg_noise` / `.lg_invquad` (mobility M, M^½, M⁻¹ in O(n)), `.lg_eval` (W and ∇W with `.ch_eg`, chunked); NAMESPACE export, man/Langevin.Rd, NEWS, `$Langevin` dropped by the member operations like `$MMC`; test `tests/testthat/test-langevin.R` (needs torch; not run in the build environment, which has no torch: only parsed and the Rd checked with R 4.1).

### 94. Constraint targets A, V, C in the parameter dialog; C target keys

- `ShapeSet.ctargets` (C target per shape, kept through insert / remove / snapshots), `Doc::target(j)`, `Doc::c_target(j)`, `Doc::with_targets(j, [A, V], C)`: new targets for member j (no energies recomputed); `fix_c(j)` is on for a member with a C target (unless Alt+C "off"); new sessions and Alt+C switches use the C target; an existing session gets `Session::set_targets` (targets, C, reset BB / trust region, "Targets" trace row, method code 9).
- Saving: `write_targets` (in place, $target columns Area / Volume and Curv if that row exists; `ChainNodes.target_curv`), and `write_chain` for restructured chains applies edited targets to the members from the file as well.
- Dialog: fields 8–10 "A target", "V target", "C target" for the current member with "present" buttons; "all standard" resets only the moduli and the reference. Keys Alt+PageUp / Alt+PageDown (± 0.1, Shift ± 0.01, count multiplies) via `View::step_c_target`; info panel line "targets: A … V … C …".
- Test `core/tests/targets.rs` (L12-stomatoflip, member 1): A + 0.5, V − 0.5, C + 0.3 set while a session exists; 12 Newton steps reach A 140.5, V 99.5, C 81.1802 to 1e-7 (E 109.3525 → 109.6897); saved $target read back. Window (Linux): Alt+PageUp, Alt+Shift+PageUp, Alt+PageDown → 80.8802 → 80.9802 → 80.9902 → 80.8902; V target 99.8 in the dialog applied.

### 95. Snapshots after every 3 h of computation

- `core/src/autosave.rs`: process-wide computation clock (`Work` guards in the window's minimisation thread, `Doc::run_string`, `Doc::run_langevin`, `--steps`, `--overall-process`), interval (default 3 h, `set_interval_hours`, `--snapshot-hours`), base file (`set_base`: the window's file, the command-line input), `due`, `minutes_left`, `countdown`, `saved`, `last`.
- `Doc::autosave_if_due` at safe points: after each minimisation step (session unlocked), after each string iteration (the run state put back into the document for $StringTrans), after each Langevin block (the run so far as $Langevin, its snapshots in $LCh), after each step of `--steps` / `--overall-process`; writes `Doc::snapshot_path` = `<stem>-snapshot.qs2` (RData for RData input).
- Countdown: window, bottom right of the 3D view while computing ("next snapshot in N min of computation", "last snapshot (time)"); command line: Langevin progress lines, every 10th string iteration, `--overall-process` lines.
- Checked with short intervals: `--steps 200S` (snapshots every ~0.7 s of computation), `--langevin 300` (snapshot with $Langevin and 90 $LCh entries mid-run), `--string 6` (snapshot with $StringTrans), window Ctrl+J (two snapshots, countdown and last-snapshot lines shown).

### 96. Trajectory GIF / dry run for single-member chains and files with $LCh

- Ctrl+L / Ctrl+M on a single-member chain with recorded snapshots used the member sweep (impossible with one member: "needs a chain of at least 2 members"). `View::frame_seq` now takes the trajectory also when the chain has fewer than 2 members.
- `ShapeSet.langevin_rec` (`$Langevin$sample$E`, `par$burnin`, `par$sample_every`, `steps`, `par$method`, `acc_rate`, `dt`) → `LangHist` at opening (thinned to ~4000 points): Shift+J shows E over the recorded samples of a file, and the GIF with the plot marks each frame's step.
- Memory / time for long trajectories at high L: frames computed in batches of 2 × threads (views in parallel), the snapshot data dropped after rendering (also in the dry run); no background gradient / spicule job per trajectory frame (`ensure_grad` skipped while sweeping a trajectory); `write_gif` quantises in batches and frees the source frames as it goes. S90f-C017-38spikes-MALA.qs2 (L = 28, N = 1, 221 $LCh snapshots): Ctrl+M 136 s, peak 2.6 GB (1.05 GB before), GIF 26.9 MB; before: killed for memory (3.9 GB machine).
- Checked: a single member cut from chain.qs2 (`--keep N:4`), `--langevin 300`, reopened: Ctrl+L plays 100 frames, Ctrl+M writes the GIF without Shift+J.

### 97. Condensing long trajectories for the GIF (significant shape change)

- `Doc::condense_trajectory(frames, max)`: greedy selection along the trajectory, a frame kept when its distance to the last kept frame is ≥ th; distance |R b − a|_W with the optimal rotation R (`string::best_rotation`, Horn quaternion, weights 1/wf) and W = 1/wf; first and last frame always; th by bisection (40 steps) so that as many frames as possible, at most `max`, remain; changes below 1e-9 × |a|_W never count.
- `View::frame_seq(d, maxf)`: trajectories longer than `maxf` (default `GIF_FRAMES` = 200, typed count with Ctrl+L / Ctrl+M) are condensed; message with the threshold.
- Test `core/tests/condense.rs`: 30 rigidly rotated copies of a member → 2 frames (rotations do not count); a 400-step Langevin trajectory → 50 frames, 17 of them in the first 100 steps (relaxation), 10 in the last 100. Window: S90f-C017-38spikes-MALA.qs2, 221 → 50 frames (`50` Ctrl+L, threshold 6.14) and → 200 (default, 2.63).

### 98. GIF header of trajectory frames

- In the frames of Ctrl+L / Ctrl+M over a trajectory the info panel shows "Langevin (MALA) snapshot k / K   C0 = …" (k the position in the member's trajectory, K its length; the method from the snapshot's app and the run's MALA / ULA; "MMC" etc. for R trajectories) instead of "$LCh[[i]] member j (app step s)"; the "Shift+←→: … snapshots" hint is left out; the Langevin plot title names no member for a single-member chain; the condensing message in the window is short (the full one goes to the terminal).
- (2026-12-04) The counter is the bold head line of the frame, "Langevin (MALA) snapshot k / K · step s" (s the step of the run recorded with the snapshot), the file name below it; the shape line keeps only "C0 = …"; the |G| / |Gp| line (not computed for frames) and "TEMT" are left out. There is no physical time to show: the Langevin time is that of the Sobolev metric (mobility S), not of a hydrodynamic model.

### 99. C0 from the multiplier of the C constraint; C0 in the parameter dialog

- `Doc::c0_estimate(j)`: at the present coefficients the Lagrange multipliers of Area, Volume and C (projection in the Sobolev metric, `MinModel::project` with three constraints); C0' = C0 + λ_C / K_b. Reason: the Helfrich term −K_b C0 C contributes −K_b C0 ∇C to ∇E, so a change dC0 replaces the force λ_C ∇C of the constraint when K_b dC0 = λ_C (the ½ K_b C0² A part only changes λ_A). Exact at a constrained stationary point; |Gp| (with A, V, C) is returned with it.
- Parameter dialog: field 11 "C0" of the member (applied with `Doc::set_c0`, monotonic check) with an "estimate" button (S key) and the line "estimate C0 + λ_C / K_b = … (λ_C, |Gp|; "not stationary, rough" above 1e-3)"; the estimate is printed in the terminal when the dialog opens.
- Test (`core/tests/targets.rs`): L12-stomatoflip member 1 at its A, V minimum: λ_C = −6e-14, estimate = C0 = −2; held at C* = C + 0.2 by the C constraint (12 N steps, |Gp| 6e-14): λ_C = 0.03569, C0' = −1.821544; C0 set to C0', C target removed, 12 N steps: C = C* to 1e-6 (81.080198), |Gp| 4e-14.

### 100. GNOME desktop integration

- The Linux window gets WM_CLASS "memrbcv-view" (`linview::set_wm_class`, XSetClassHint through x11-dl after minifb opened the window; minifb sets none), matching `StartupWMClass` of the desktop entry: GNOME Shell shows the window with the entry's icon and name (dash, app grid, Alt+Tab) instead of a generic one. Checked under Xvfb: the window is found by its class.
- `linux/memrbcv-mime.xml`: also `application/x-r-rds` (*.rds) and `application/x-r-data` (*.rdata, *.rda; case-insensitive), the names RStudio uses; desktop entry and thumbnailer list them, the default application stays as it is (only .qs2 / .qdata are set to the viewer). Checked with a temporary HOME: `update-mime-database`, `gio info` gives application/x-memrbc-qs2 and application/x-r-rds, the thumbnailer command writes a 256 × 256 PNG.
- README: requirements (glibc ≥ 2.25, XWayland), Open With for R files, the window class.

### 101. Saving a replaced $StringTrans that defined R symbols

- A $StringTrans written by R can contain the first definition of an R symbol (StomaFlip-C0-2_N36-L22.qs2: `row.names`, from a data.frame in $StringTrans$par). The rest of the stream refers to it by its index in the reference table, so the element could not be replaced: "the stored $StringTrans cannot be replaced (it defines R symbols)".
- Now the new $StringTrans defines these symbols again, in their original order, in its first element `R_symbols` (a pairlist with these tags and NULL values); the reference indices of the stream stay valid. `TopSpan.syms` (all symbols with index and stream offset) finds the symbols defined inside the element; if the element defines other references than symbols the error remains. `names` defined inside the element is handled the same way.
- Checked with StomaFlip-C0-2_N36-L22.qs2: `--string 2` (new string of 6 images) saved; base R 4.1 `unserialize()` of the written payload: all 15 top-level elements, $StringTrans (R_symbols + 21 fields), $spicule_tracks, $min_trace, $target dimnames, $ref, $grid$X intact (the old binary refused to save).
- (2026-12-08) StomaFlip-C0-2_N36-L22.qs2 holds a 36-image $StringTrans (x, E, C, … of length 36) but only the two ends in $phi (504 × 2): the images are not stored, so the viewer cannot show or continue that string (a string needs one entry per member). The viewer now says so at opening (note and window message). A string computed in the viewer and saved with V contains its images and is shown again (checked: 6-image string saved from this file, reopened, profile and barrier shown).

### 102. install.cmd restored

- `install.cmd` had been removed from the folder (git commit "minimized D28f"). Without it `install.ps1` was started directly, which Windows does not run under its default execution policy: the window closed at once, before the UAC prompt.
- Restored and improved: removes the "from the internet" mark of the folder's files (`Unblock-File`), runs `install.ps1` with `-ExecutionPolicy Bypass`, keeps the window open if the installation fails. `install.ps1` got a `trap` that shows any unexpected error (message and line) and waits for Enter instead of closing; `uninstall.cmd` pauses on errors as well.

## Step 103 (2026-12-08): status lights, C0 estimate at C0 = 0

- Info panel: a row of red/green/grey lights below the head line: converged (|Gp| < --gp-tol from the member's session, else the cached gradient when no C constraint), C constraint, ortho string search, mixed precision, alternate grid, MALA/ULA. Not drawn while sweeping a trajectory.
- `Doc::session_gpn(j)`: |Gp| of the last trace row of a member's session.
- `Doc::c0_estimate` now evaluates the C multiplier at C0 = 0 for the same shape: estimate λ_C(0)/K_b; returns (λ_C(0), estimate, |Gp|, λ_C(C0)). The Alt+E C0 row shows both multipliers. Test (targets.rs): λ_C(0) = λ_C(C0) + K_b C0 to 1e-8.
- C-constraint light follows Alt+C: on red, off green, auto yellow ("auto (on)" when active for the member).

## Step 104 (2026-12-09): negative spicules, umbilic test

- `ShapeEval.kg` / `ShapeView.kg`: Gaussian curvature K = (LN − M²)/(EG − F²) per point (same pass as H).
- `spicules::count_k`: local maxima of H (H ≥ H_crit) and, with `both` (default), local minima (H ≤ −H_crit); each tip must satisfy |k1 − k2|/|k1 + k2| = √(H² − 4K)/|H| ≤ `umbilic` (default 0.3). `Spicules` gained n_pos, n_neg, H− range, h_next_neg, tips_sign, tips_aniso, n_aniso. Negative tips drawn blue.
- CLI: `--spicules both|pos`, `--spicule-umbilic T`. Test spicule_sign.rs (38-spike sample: all 38 outward tips kept with ratio ≤ 0.12; mirrored H gives the same tips as negative).
- MemRBC.CUDA: `Chain_fields(field = "K")`, `Chain_spicules(both = TRUE, umbilic = 0.3)` with the same definition (checked on the St26 and 38-spike display meshes: identical counts, 8 negative / 38 positive).
- One tip per connected region of sign·H ≥ H_crit (second extrema on the same finger dropped). St26 snapshot: 8 negative spicules (test stomatocyte_with_eight_inward_spicules).

## Step 105 (2026-12-10): inversion in a sphere (Alt+I, --invert)

- `Doc::invert_member(_ex)`, `inversion_centre` (largest inscribed ball or least log-distance spread), `moebius_balanced` (hyperbolic re-centring of the parameter sphere), `param_samples(_da)`; `set_c0_ex(check)`; trace method "Invert" (code 10), dashed line in the |Gp| plot.
- UI: Alt+I (least distortion), Alt+Shift+I (largest ball); targets A, V = before, C target removed. CLI `--invert auto|ball|X,Y,Z` (after --keep).
- Memory: the minimisation model shares the basis tables of the spicule model on the same stored grid (`Model::share_tables`): St26 after one step 1.74 GB instead of 2.5 GB; Alt+I had run out of memory (3.9 GB machine).
- Test invert.rs (St26: area = target, C0 flipped, ∫H² within 25 %, undo restores, trace finite).
- Saving targets: when $target cannot be patched in place (not a plain stored double matrix, e.g. written by R as an ALTREP wrapper or integer, or missing), the element is rewritten as a double matrix [Area, Volume (, Curv)] with dimnames, or appended (`write_target_element`); checked with R readRDS. MEMRBCV_REWRITE_TARGET=1 forces the rewrite (test).

## Step 106 (2026-12-12): AppImage

- `source/tools/build-appimage.sh`: AppDir (AppRun, desktop entry, hicolor icons, MIME XML) from `bin/linux/memrbcv-view`, packed by appimagetool (continuous, git 11d54c9) with `--runtime-file` (type2 runtime, static) and `--appimage-extract-and-run` (no FUSE needed to build). Output `bin/linux/MemRBCV-x86_64.AppImage` (3.3 MB), in SHA256SUMS. Tested in the VM: --help, --png, window under Xvfb (with --appimage-extract-and-run; the VM has no FUSE).

## Step 107 (2026-12-12): TCT instead of TEMT

- TEMT (info panel) and temt (plot footer) removed, with `View::elapsed` / `elapsed_cache`.
- `autosave::process_seconds()`: computing time of the process (Work guards of minimisation, string and Langevin runs; idle time not counted; not reset by snapshots). `Doc::tct()` = TCT of the file ($TCT, else the summed $min_time / trace times) + process time since load. Written as `$TCT` (numeric(1)) with $min_time; in a new MemChain too.
- Shown at load: window message, "TCT" line of `info_text`; `--overall-process` prints it (the per-member temt column of its table / CSV is removed).

## Step 108 (2026-12-12): mode display (Alt+N), active weights in the info panel

- `minimize::Session::low_modes` (Lanczos in the W inner product on the constraint tangent space, rotations removed, exact HVP of the Lagrangian), `sym_eig_dense`; `MinModel::constraint_gradients / constraint_multipliers`; `Doc::low_modes`, `mode_field`, `render_deformed` (render_lines split into render_view).
- UI: `ModeState` / `ModeShow`; Alt+N starts the computation (background, progress in the info panel), animation via the play timer (1.8 s period), ↑↓ modes, Alt+Shift+N arrows; normal-displacement colours, normal part in %. Off with Alt+N or a member change.
- Info panel: "weights k" (Ctrl+0 … Ctrl+4 numbering, recognised for stored power weights, else "stored") before |G| / |Gp|.
- Test modes.rs.

## Step 109 (2026-12-13): weights light, involutive inversion, mode table

- Info panel: "weights k" moved into the status lights (red unless 1 = power-1); removed from the |Gp| line.
- Inversion as an involution: `InvRec` (c, r, s, t, mirror, Lorentz matrix of the Möbius re-centring, targets before, fingerprint, coefficients before) per member, saved as `$inversion` (list of NULL / numeric [29 + 3 Ai, 1]). Alt+I on an inverted member: unchanged → the coefficients before (exact identity); changed → the inverse map F⁻¹ with T(p) = L(1, p). Möbius re-centring composed as Lorentz boosts (`boost_of_ball_point`, `lorentz_apply`, `lorentz_inverse`; unit test against T_c). Finding: the re-centring loses the detail of the far side of the original at degree L (|Δa|/|a| 0.6 at L = 12 for the inverse map with it, 0.01 without), hence the stored coefficients. Tests: twice_inverted_is_the_identity (incl. save / reload), back_inversion_of_a_changed_shape_is_the_inverse_map.
- Alt+N prints the table of the 12 modes (mu, normal %, residual) when they are computed.

## Step 110 (2026-12-14): saddles and minima along a mode, mode strings, multi-climbing

- string.rs: `climbing_images` (multi: every interior maximum), `StringRun::multi_climb`, reparametrisation between fixed images, g_climb = max over climbing images; `$StringTrans$climbing_images`; `--string-climb multi`.
- minimize.rs: `modes_at` (Lanczos at any point, optional start vector), `Session::low_modes` on top.
- string.rs: `mode_search` (activation along the tracked mode + perpendicular BB with line search; μ < 0: Newton along the mode + perpendicular descent; descent with PRSD_BB / Newton), `SearchOpts`, `SearchResult`, `resample_path`, `path_length`, `bb_block_perp`.
- lib.rs: `Doc::mode_string` (both directions in parallel, images by arc length, new string document, string run with multi-climbing, report), `mode_string_path` (`<file>-mode-N-string.qs2`).
- UI: Alt+Shift+N in the mode display (typed count: images), progress in the info line, result saved and opened; arrows moved to Alt+A. CLI `--mode-string K[,IMAGES[,ITERS]]`.
- Test mode_search.rs (needs samples/sf-string-2.qs2). Pipeline check: sf-string-2 image 3, mode 1, 20 images: saddle E/Es 5.33218 both ways, minima 5.31066 / 5.31064 (the string's ends), 21-member string saved.
- Live energy profile of a mode string (2026-12-14): `string::SearchObs` observer of `mode_search` ([distance, E, mu, phase]), `Doc::mode_string(.., obs, obs_string)`; UI `ModeLive`, `draw_mode_live` in the plot panel (searches over the distance, saddles / current points / minima marked; then the string profile with the climbing images); no animation or arrows during the job; short progress line; the info panel clipped at the plot panel.

## Step 111 (2026-12-15): exploration of minima and saddles (--explore DIR)

- core/src/explore.rs: `ExploreOpts`, `Minimum`, `Saddle` (with the mode it was found on: number, eigenvalue and normal part at the parent minimum, direction), `TaskRow`, `Inventory` (find_minimum / find_saddle by energy + rotated / mirrored W distance, atomic save, load), `setting_key`, `shape_key` (canonical principal-axes form, mirror-invariant), `shape_distance`, `run` (root minimised if needed; queue: minima within depth and window, lowest energy first; per minimum the modes once, deterministic; per mode both directions in parallel via string::mode_search; tangential and degenerate modes skipped; new minima checked by their two lowest eigenvalues; exports minima.qs2 / saddles.qs2 every 5 tasks and at the end; STOP file).
- CLI `--explore DIR`, `--explore-modes`, `--explore-depth`, `--explore-ewin`, `--explore-max`, `--explore-normal`, `--explore-iter`. `MinModel::nw` public.
- Tests: explore.rs (shape key invariant under rotation and mirroring, matching, save / load). Checked: L12 run with small budgets, restart with more modes, STOP in the middle of a task and continuation.

## Step 112 (2026-12-15): parameter fit for a given shape (Alt+F, --fit-params)

- `Doc::fit_parameters` (component gradients by evaluations with one modulus set, projection onto the A / V tangent space, normal equations in the W metric for every subset of (C0, K_ADE, Ka, mu) except C0 with K_ADE, feasibility, tie rule: C0 at the present K_ADE, then fewer free), `FitRow` (with C0_eff), `ParamFit::table`.
- Finding: C0 and K_ADE are exactly collinear at a fixed shape (W_ADE = K_ADE C²/A): only C0_eff = C0 − 2 (K_ADE/K_b) C/A is determined.
- UI Alt+F (fit, table on the terminal), Alt+Shift+F (apply the best row: with_params + set_c0). CLI --fit-params. Test fit_params.rs (recovers C0, Ka, mu of the L12 minimum from wrong values; C0_eff invariant under K_ADE).

## Step 113 (2026-12-16): quicklooks in saved files

- Viewer: `ui::quicklook_image` / `quicklook_png` (400 × 400: three views oblique / side / top coloured by H, a panel with L, C0, A, V, v, C, E, E/Es, |Gp|, spicules, H range, $LCh, $StringTrans, TCT), stored on every save as `$quicklook_png` (RAWSXP; `rwrite::V::Raw`; write_tracks raw element); `Doc::ql_member` (the window's current member). Checked: R `readRDS` + `writeBin` gives the PNG (127 / 183 KB for L12 / L28).
- MemRBC.CUDA: R/Quicklook.R: `.quicklook` (base R only: the viewer's spherical harmonics, view rotation and H; painter's algorithm with polygon(); 2 / 4 s at L = 12 / 28), exported as `Quicklook()`; `Chain_save(quicklook = TRUE)` stores it with environment baseenv() plus `$quicklook_info` (Chain_Energy). Test test-quicklook.R (sphere: area 4πr², v = 1, |H| = 2/r; only stats / graphics / grDevices used).
- NUMERICAL_METHODS section 14 (2026-12-16): equivalence with the ADE model of Miao et al. / Lim et al.: K_b = κ_b, K_ADE = κ̄π/2, K_b C0 = κ_b C0′ + κ̄π ΔA0/(A D); D-free reduced form Δa0 = K_b C0 A/(16π K_ADE R_A); Lim's Δā0 = K_b D C0/(2 K_ADE) needs D (left unspecified).

## Step 114 (2026-12-17): experimental tools marked

- Alt+Shift+N (mode strings), Alt+F (parameter fit), --explore, --mode-string, --fit-params marked EXPERIMENTAL: their info lines and messages start with "EXPERIMENTAL" and are drawn in red (ui::EXPERIMENTAL, experimental_color); Alt+H has a section "Experimental (results not validated)" in red; command-line help "[EXPERIMENTAL]" and a note when they run (also in explore.log); README / NUMERICAL_METHODS headings.

## Step 115 (2026-12-17): method references in NUMERICAL_METHODS.md

- Each method section 2–14 ends with a "References for section N" line; in-text citations added where a specific technique is used (Pinchon–Hoggan rotation, Fibonacci grid, Euler–Maruyama, MALA / Metropolis–Hastings, step adaptation, Möbius normalisation, shrinking ball, Lanczos / Jacobi, ART / ART nouveau, dimer, eigenvector following, multi-climbing as own extension of [33, 36], least squares, mixed precision). Own constructions without a published original are named as such.
- New refs 40–68 in section 15. ✓ = checked against Crossref (40–43, 47, 48, 57); † = from the assistant's training data, to be checked manually.
