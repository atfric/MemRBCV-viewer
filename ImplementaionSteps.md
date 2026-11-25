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
