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
