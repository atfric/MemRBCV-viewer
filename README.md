# MemRBCV viewer for Windows (Rust, no R needed)

Author: Stephan Frickenhaus; created with Claude on the basis of MemRBCV, an R MemRBC shape object viewer.

This project gives you two ways to view MemRBC shape files on Windows. R is not needed for either one:

- **Explorer preview pane**: select a `.qs2`, `.qdata`, `.rds`, `.RData`, `.rda` or `.rdat` file and the preview pane shows the shape in 3D. You can rotate, zoom and step through chains with the mouse and keyboard. Explorer thumbnails (medium or large icons) show the shape too.
- **`memrbcv-view.exe`**: a standalone 3D viewer. It also prints the object information and a per-shape energy table to the console.

![](images/clipboard-1501685962.png)

**Fig.**: MemRBCV Screenshot from energy minimizing a spiculated sphere, originating from MemRBC.

The geometry and energy code is ported from the R package MemRBCV 0.2.0:

| Ported item | Source in MemRBCV |
|------------------------------------|------------------------------------|
| Spherical-harmonics basis | `ylm.c` (MemRBC 0.7.0 convention) |
| Integration grid | GLS grid, `grid_gls` |
| `shapes_from_object` | — |
| Energy model | `shape_energy`: Helfrich + ADE + SEN |
| Analytic gradients | — |
| Projected norms | `gradient_norms`: \|G\|, \|Gp\| (Sobolev power 1), \|Gp\| Euclidean |

It reads MemRBC 0.7.0, MemRBC4 and MemRBC.CUDA objects (`MemRBC`, `MemChain`, `MemRBC_Ens`) as well as plain coefficient arrays.

Implementation details (file formats, numerics, automatic differentiation, threads) are in [IMPLEMENTATION.md](IMPLEMENTATION.md). The minimisation methods s, S, n and N are explained in [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md). The change log of the implementation steps is [ImplementaionSteps.md](ImplementaionSteps.md). Compatibility with MemRBC.CUDA (file format, what R can continue, remaining differences) is described in [HARMONIZATION.md](HARMONIZATION.md). IT security considerations (toolchain, crates, `unsafe` code, runtime exposure) are in [SECURITY.md](SECURITY.md).

## Install

1.  Double-click `install.cmd`. You can start it from any copy of the folder, including this git checkout. It does three things:
    - **Copies** `bin\`, `samples\`, README, LICENSE and the (un)install scripts to `C:\Program Files\MemRBCV-viewer`. This needs one UAC prompt for administrator permission. Existing files are replaced. Files that Explorer or the preview host still holds are renamed to `*.old`, and the next install removes them.
    - **Registers** the installed copy for the current user (HKEY_CURRENT_USER, not elevated):
      - the preview handler
      - the thumbnail provider
      - a context-menu entry "View with MemRBCV". On Windows 11 it appears under *Show more options*.
      - the file type "MemRBC shape file" for `.qs2` / `.qdata`, with the viewer icon. Double click opens the viewer. In medium and larger icon views Explorer shows the rendered shape thumbnail instead. `.rds` / `.RData` stay associated with R.
    - **Creates** a desktop icon "MemRBCV viewer" with the echinocyte icon and no shortcut arrow. It is a small launcher file of the registered type `.memrbcv`. Double click starts the viewer; drop files on it to open them.
2.  In Explorer, turn on the preview pane with **Alt+P**. If nothing appears, or old icons persist, restart Explorer.

To update, pull or rebuild and run `install.cmd` again.

To remove it, run `uninstall.cmd`. It unregisters everything, removes the desktop shortcut and deletes `C:\Program Files\MemRBCV-viewer`. That needs one UAC prompt. Files still in use are deleted at the next reboot.

If you downloaded the folder as a zip, open *Properties* on the zip and tick *Unblock* before you unpack it.

## Ubuntu / Linux

The same viewer runs on Linux with the same controls as on Windows: 3D window, chain plot, cross-section, spicules and minimisation. It has no Explorer preview pane; file-manager thumbnails take its place.

```         
cd linux
bash install.sh            # for the current user (~/.local), no sudo
bash install.sh --system   # for all users (/usr/local, sudo); needed for thumbnails in GNOME Files
```

The installer sets up:

- the viewer `memrbcv-view`
- the file types `.qs2` / `.qdata` with the echinocyte icon; double click opens the viewer
- `.rds`, `.RData` / `.rda` ("Open With → MemRBCV viewer" in GNOME Files; the types are registered with the names RStudio uses, `application/x-r-rds` / `application/x-r-data`, and the default application for them is not changed)
- shape thumbnails in file managers (GNOME Files, Nemo, Caja and others)
- a menu entry and a desktop icon "MemRBCV viewer"; the window carries the class `memrbcv-view`, so GNOME Shell shows it with this entry's icon and name in the dash, the app grid and Alt+Tab

`bash uninstall.sh` (or `bash uninstall.sh --system`) removes it again. Use `bash`: a checkout made on Windows may not keep the executable bit.

Requirements and limits:

- The binary in `bin/linux/` (x86_64) needs glibc ≥ 2.25: Ubuntu 18.04 and newer, Debian 10+, RHEL / Rocky 8+, Fedora. It is a native X11 program; GNOME on Wayland runs it through XWayland (installed by default).
- Optional helpers: `zenity` for the file dialog (key O) and `xclip` or `wl-clipboard` for copying the info (key C).
- The same command-line options as on Windows work: `--no-window`, `--png`, `--steps`, and `--thumb SIZE OUT.png`.

## macOS

The same viewer runs on macOS 11 or newer, on arm64 and x86_64 Macs, with the 3D window and all keys and command-line options. The Explorer-style preview and thumbnails are Windows / Linux only; on the Mac, `memrbcv-view --png` or `--thumb` give images.

**Build and install on a Mac:** 1. Install the Xcode command line tools (`xcode-select --install`) and Rust (<https://rustup.rs>). 2. In the repository: `bash macos/build_app.sh`. This builds a universal binary (arm64 + x86_64) and `macos/build/MemRBCV Viewer.app`. 3. `bash macos/install.sh` copies the app to `/Applications` (or `~/Applications`) and links the command `memrbcv-view` into `/usr/local/bin` (or `~/bin`). `bash macos/uninstall.sh` removes both.

**Or let GitHub build it:** in the GitHub repository, Actions \> "macOS build" \> Run workflow. The run's artifact `MemRBCV-Viewer-macOS.zip` contains the app, the command-line program and the install scripts; unzip it and run `bash install.sh`.

**Use:** - Double-click a `.qs2` file, drag files onto the app icon, or use "Open With". Several files opened together become one chain, as on the command line. To make the viewer the default for `.qs2`: Get Info \> Open with \> MemRBCV Viewer \> Change All. - The app registers `.qs2` and `.qdata` as its own documents, and `.rds`, `.RData`, `.rda` as alternatives. - Console output of the app goes to `~/Library/Logs/MemRBCV-viewer.log`; started from Terminal (`memrbcv-view file.qs2`), it prints to the terminal as on Linux. - Keys: the Command key works as Ctrl (Cmd+Z undo, Cmd+S areas, Cmd+Q quit, …); Option is Alt (Option+Z pole axis, Option+Q tracks steps ↔ frames). - The app is signed ad hoc only (no developer ID). If macOS refuses to open a downloaded copy, `install.sh` removes the quarantine flag; or right-click the app \> Open once.

## Standalone viewer

```         
memrbcv-view.exe [file]                 window + console info and energy table
memrbcv-view.exe --no-window file       text only
memrbcv-view.exe --png out.png --size 1200x900 --shape 3 --field alpha file
memrbcv-view.exe --str 3 file           also print the R object structure (str-like)
memrbcv-view.exe --png cut.png --section 0 file   cross-section through the centre (-1 back .. 1 front)
memrbcv-view.exe --png la.png --la 300 file       300th coefficient snapshot of $LA
memrbcv-view.exe --help
```

If you start it without a file, it opens a file dialog. `install.cmd` also points Explorer's "Open with → memrbcv-view.exe" entry to this copy, so double-clicking a `.qs2` opens it here. When started from Explorer, a failed start keeps the console open and shows the error. Every start is logged to `%TEMP%\memrbcv-view.log`. You can also drop files onto the window.

## Controls

These work in the preview pane and in the window:

| Input | Action |
|------------------------------------|------------------------------------|
| left drag | rotate (turntable, z axis up) |
| right drag / Shift+drag | pan |
| mouse wheel, + / − | zoom |
| double click, R | reset the view |
| ← → PgUp PgDn Home End | previous / next / first / last member of a chain or ensemble |
| click / drag in the energy plot | jump to a member |
| E | plotted quantity: E/Es → Wb → Ws → C → reduced volume v → number of spicules |
| P | show or hide the energy plot |
| ↑ ↓ | elevation |
| Space | switch between the minimisation \|Gp\| plot and the chain energy plot (a new minimisation step switches back to \|Gp\|) |
| Shift+Space | play the chain as an animation |
| Ctrl+M / Ctrl+Shift+M | animated GIF of a forward and backward sweep over the chain or string (members 1 … N … 2, looping, 120 ms per frame): 3D view only / 3D view with the plot panel (the active image marked). The frames are rendered as the window shows them now (size, rotation, colouring, info panel, scatter plot, …) and written in the background to `<file>-sweep.gif` / `<file>-sweep-plot.gif` |
| Ctrl+L / Ctrl+Shift+L | dry run of the GIF: plays the same sweep in the window at the GIF's speed without writing anything; Esc stops |
| (scatter plot during a sweep) | with the (H, α, β) scatter plot open (Ctrl+P), GIF and dry run show only the current member's points (larger, darker dots; axes and colour scale of all members stay fixed); if C0 is the same for all members, points are coloured by member number instead of C0 |
| Ctrl+N | energies in the plot panel without the C0 terms of the Helfrich energy, −K_b C0·C + ½ K_b C0² A (E/Es and Wb in the chain plot, E in the string plot, barrier and kT axis included). What remains is ½ K_b ∫(2H)² dA + ADE + shear energy, independent of C0. Shift+N stays the exact Newton step |
| Ctrl+B | baseline energy plot (no clear physical interpretation): the C0 terms are removed as with Ctrl+N; then the straight line from the left end to the right end, along the current x axis (Shift+X: C0, s or C), is subtracted, so both ends show the left end's value. Member numbers are used where the x values cannot serve, e.g. constant C0. It applies to E in the string plot and to E/Es and Wb in the chain plot |
| Ctrl+T | tip traces: the spicule tips linked across the members, from the member of lowest C0 up to the current one, drawn in pink on the current surface (the info panel shows how many traces over how many members). Shown in the GIF sweep and dry run as well (Ctrl+M / Ctrl+L), where they grow with the sweep. Members are ordered by C0, ties by member number. Linking: closest pairs first, as for the green tracks (Q / Alt+Q). T alone still toggles the tip dots |
| Shift+Ctrl+F | a MemChain without SEN reference (`$ref` NULL; Ws = 0 then, as in MemRBC.CUDA) gets the standard one: the ellipsoid of the l = 1 rows of `ARef_standard()`, Lref = 1, as `Chain_Ref()` builds it. Energies are recomputed with Ws, and V writes `$ref` (gi11, gi12, gi22, dA on the stored grid, ARef, Lref, source) |
| Ctrl+F | show the SEN reference shape instead of the member (same view and scale, colour field as chosen with F): the ellipsoid of the l = 1 rows of ARef, with its semi-axes, A_ref, V_ref and the source of the reference in the info panel; Ctrl+F again returns to the members |
| Ctrl+G | energy grid switch for energies, gradients and all minimisation steps (s, S, n, N, strings, weights): a stored Fibonacci grid (WGrid) ↔ the Gauss–Legendre grid of MemRBC.CUDA `Grid_for_L(L, "RGrid")`, or a Gauss–Legendre grid ↔ the Fibonacci grid `Grid_for_L(L, "WGrid")`. Size rule `Grid_size(L)`: n = 5(L+1)+2 rounded up to even, n(n+1) points. Parameters, reference and Sobolev weights stay; energies and \|Gp\| are recomputed and the step-length history is reset. The file keeps its own grid. Command line: `--other-grid`. Useful for judging grid effects on the minimisers |
| Ctrl+D | gradient spectrum in the plot panel: the projected gradient (Area / Volume tangent space) of the current member per spherical-harmonic degree l, log scale. Blue: Sobolev gradient, whose squares over l add up to \|Gp\|². Orange: unweighted gradient, which shows the high-l content (e.g. quadrature noise of the grid) that the Sobolev weights damp. It updates after every step, and the numbers are printed to the terminal when switched on. Together with Ctrl+G it shows how much of the remaining gradient is a grid effect |
| Ctrl+U | rotation mode for the parameter sphere, to place the shape's poles relative to the SEN reference poles by hand (as MemRBC4 `rotUV`). Up / Down: ±5° about the parameter y-axis; Left / Right: ±5° about z; PageUp / PageDown: ±5° about x; with Shift for all members (keeps a chain consistent). The surface and A, V, C, Wb stay, while Ws changes; the message gives the net rotation and Ws / E after each step. The pole axis (Alt+Z) is shown. Coefficients by exact projection per degree l, equivalent to MemRBC4's Pinchon–Hoggan block rotation. Each step is marked in the member's \|Gp\| trace as a green dashed vertical line ("reorient"), like a restart, and saved with the trace (`$min_trace`, method code 5). With Alt+Z, the rotational symmetry axis of the reference ellipsoid is drawn in green through the shape's centre, next to the magenta pole axis, and the info panel gives the angle between them. Nothing re-orients automatically. Esc or Ctrl+U ends the mode |
| Shift+X | x axis of the plot panel (chain energy plot and string plot): C0 (the member number when C0 is constant) → arc length s (from the string, else the W distance between the rotation-aligned members) → integrated curvature C → C0 |
| Ctrl+← / Ctrl+→ | move the boundary between the 3D view and the plot panel (wider / narrower plot) |
| Del | remove the current chain member (press Del twice; any other key cancels); V then saves the shorter chain |
| left + middle button drag | cross-section: moves a plane parallel to the screen through the shape (drag up = deeper). The cut-open inside is grey, and the intersection contour is black. |
| X | cross-section on (at the centre) / off |
| T | spicule tip markers on / off (in the scatter plot of Ctrl+P: the tips as bigger black dots) |
| Q / q | spicule tracks (green lines on the surface) on / off |
| Alt+Q | tracks over minimisation steps ↔ over chain frames |
| Ctrl+Q | quit the viewer (Esc does not close it; Esc only stops a running minimisation or clears a typed count) |
| Shift + ← → | coefficient snapshots stored in the list `$LA` (e.g. MMC / MALA runs). Shown after the main shapes; plain ← → returns to the main shapes. |
| F | colouring: mean curvature H → SEN α → SEN β → none |
| I | show or hide the info overlay |
| Alt+H | keyboard help: all keys, grouped (view, chain and plots, minimisation, members, string, files and export), in as many columns as the window allows; ↑ ↓ PgUp PgDn and the wheel scroll, Alt+H or Esc close it, any other key closes it and acts |
| C | copy the info (parameters, energies, structure) to the clipboard |
| Ctrl+S | spiculated / transition / non-spiculated areas of the current shape on / off: the shape is coloured red / yellow / green, the info panel gives the area fractions; in the scatter plot (Ctrl+P) only the current shape's (H, α, β) points are shown in these colours, with a legend |
| Ctrl+R | as Ctrl+S, with the tip-based estimate: spicules and the area between neighbouring spicules count as spiculated (see Spicules) |
| Ctrl+Shift+S (window) | save a PNG next to the file |
| O (window) | open a file |
| s | minimisation: one PRSD step (projected Sobolev steepest descent, `del` = 1e-3) |
| S | minimisation: PRSD_BB, 10 Barzilai-Borwein steps |
| n | minimisation: one Newton iteration (trust-region SQP, finite-difference Hessian) |
| N | minimisation: one Newton iteration with exact Hessian-vector products (forward-mode dual numbers; faster and exact) |
| digits, then s / S / n | repeat count: `9S` runs PRSD_BB 9 times, `25s` 25 PRSD steps. The window shows the count as you type it and the progress `[k / N]`; Esc stops after the current step, or clears a typed count |
| Ctrl+0 / Ctrl+1 / Ctrl+4 | Sobolev weights de novo: power 0 (wf = 1), power 1, power 2 (wf = (4/(l²(l+1)²))\^p) |
| Ctrl+2 / Ctrl+Shift+2 | Sobolev weights from the diagonal of the Hessian of the Lagrangian E − λ_A A − λ_V V at the current members and C0 (32 Hutchinson probes per member, averaged over the members; per row (l, m) / per degree l); Esc stops |
| Ctrl+3 | physical Sobolev weights: wf ∝ 1 / (K_b (l−1)l(l+1)(l+2)/R⁴ + μ l(l+1)/R² + 1), R² = A/4π (bending + shear stiffness per degree l), wf_1 = 1 |
| Ctrl+K | new string (minimum energy path) from the first and the last member: 34 interpolated images (another number with the start option `--string-images M`), no C constraint, then 200 string iterations (a typed count sets the number, e.g. `50` Ctrl+K); the plot shows E over the arc length; Esc stops |
| k Ctrl+H | hierarchical string, one level: a new member between every two neighbouring members (natural cubic spline over the arc length through coefficients and C0; N → 2N − 1 members), then k string iterations. k is typed first and required, e.g. `50` Ctrl+H; repeat for the next level |
| Alt+O / Alt+Shift+O | save the current shape as a Wavefront `.obj` mesh (vertices, vertex normals, triangles; units of the coefficients) next to the file: `<file>_shape<k>_fib.obj` on a Fibonacci grid (as `Grid_for_L(L, "WGrid")`, n (n+1) points with n = 5 (L+1) + 2, triangulated as the spherical Delaunay triangulation of the grid points), `<file>_shape<k>_gls.obj` on the Gauss-Legendre grid (`Grid_for_L(L, "RGrid")`, its own triangulation). A stored grid of that kind is used as it is. The mesh is closed and oriented outward. Command line: `--obj fib\|gls FILE` with `--shape K` |
| Alt+C | C constraint of the minimisation (s, S, n, N), cycling auto → off → on → auto. auto (default): C is fixed for the inner members of a chain with equal C0, not for strings; off: Area and Volume only; on: every member being minimised keeps its present C. Existing sessions switch at once (C fixed at its value at that moment), shown as a violet dashed line "C fix" in the \|Gp\| plot. Strings (Ctrl+K) never use it. Command line: `--fix-c auto\|on\|off` |
| Alt+E | parameter dialog: the elastic moduli K_b, K_ADE (aJ), Ka, mu (SEN, aJ/µm²) and the reference coefficients x, y, z: the absolute l = 1 coefficients of ARef per coordinate (column lengths of ARef; semi-axis = 0.4886 × coefficient, shown next to each). Each field has a "standard" button (S key on the selected field) for the MemRBC default (K_b 0.2, K_ADE 0.2, Ka 5, mu 2.5; ARef_standard(): 7.731, 7.731, 5.076), and "all standard" resets every field. ↑ ↓ Tab choose a field, digits . − E type a number, Backspace / Del edit; Enter or Apply: energies, gradients and the SEN reference (from the new ARef) are recomputed for all members, running minimisation sessions continue with a "Params" row in their trace; Esc or Cancel: unchanged. The dialog also holds the constraint targets of the current member: A target, V target and C target (empty: no C target), each with a "present" button (the member's present value). A C target switches the C constraint on for that member at that value (unless Alt+C is "off"); a running session continues with the new targets (a "Targets" row in its trace) and the next steps (s, S, n, N) move the shape to them. A last field sets C0 of the member (as Alt+Up / Down, with the monotonic check of the chain); its "estimate" button takes λ_C(C0 = 0) / K_b, the spontaneous curvature at which the present shape is stationary without the C constraint (λ_C(C0 = 0) the Lagrange multiplier of C from the projection onto the Area / Volume / C tangent space, evaluated for the same shape at C0 = 0; it equals C0 + λ_C(C0) / K_b exactly, both multipliers are shown; exact at a stationary point, the dialog shows |Gp|). Use: hold a member at a C target (Alt+PageUp / PageDown), minimise with N, open Alt+E, "estimate", Apply, remove the C target. V writes the moduli into `$par` (in place) and the reference into `$ref` (ARef, gi11, gi12, gi22, dA on the stored grid, as `Chain_Ref()`) and the targets into `$target` (Area, Volume; C only if `$target` has a Curv row) |
| (info panel) | status lights below the file name (I shows or hides the panel): **converged** (green: |Gp| of the minimisation, with the C constraint if on, below --gp-tol; red: |Gp| shown; grey: not known), **C constraint** (Alt+C: red on, green off, yellow auto, "auto (on)" when it holds C for this member), **ortho string** (red: perpendicular string search on), **float64 / mixed precision** (red: mixed), **stored / other grid** (red: alternate grid), **MALA / ULA** (red: unadjusted Langevin) |
| Alt+PageUp / Alt+PageDown | C target of the current member + / − 0.1 (with Shift ± 0.01; a typed count multiplies), starting from its present C; switches the C constraint on for the member at that value (shown in the info panel). Minimise to reach it |
| Ctrl+J / Alt+J / Shift+J | Langevin dynamics on all members (typed count = steps, default 1000; MALA by default) / MALA ↔ unadjusted Langevin / E-over-steps plot on or off; see "Langevin dynamics and MALA" |
| Alt+P | mixed precision on / off (float32 basis tables in the steps of s, S and the string while |
| Alt+K | string images move perpendicular to the path (default) or along the full projected gradient. The second is the simplified string method, as MemRBC.CUDA `StringTrans(ortho_proj = FALSE)`: the redistribution to equal arc length alone takes care of the motion along the path. The climbing image and the convergence measure \|g⊥\| are the same in both modes. Command line: `--string-perp on|off`; `$StringTrans$ortho_proj` records the mode |
| Alt+Up / Alt+Down | C0 of the active member ± 0.1 (with Shift ± 0.01); a typed count multiplies the step (e.g. `15` Alt+Up: + 1.5). In a chain whose C0 are monotonic, a value that would break this is refused, and the message names the neighbours' C0. Energies are recomputed; a running minimisation continues with the new C0, marked in the \|Gp\| trace as an orange dashed line ("C0", saved in `$min_trace`). V saves `$C0` |
| Ctrl+Shift+K | continue the string on the current members |
| Shift+I | insert a chain member after the current one (C0 and coefficients: means of it and the next member) |
| A / a | add a chain member after the last / before the first (C0 extrapolated, coefficients of the boundary member) |
| Ctrl+Shift+A / Ctrl+A | add a copy of the last member after it with C0 + 0.05 / of the first member before it with C0 − 0.05 (works for a single shape, too) |
| Ctrl+P | 3D scatter plot instead of the shape: (H, α, β) of every display-mesh point of all chain members, coloured by the member's C0 (colour bar); rotate and zoom as the shape; Ctrl+P again shows the shape |
| Alt+Z | pole axis on / off: a straight line along the direction from X(u = 0) to X(u = π) of the parametrisation, centred between the two poles, 1.2 times as long as the z-range of the shape (magenta; solid where visible, dashed where hidden by the surface); the info panel gives the pole distance and the unit direction |
| Ctrl+Z | undo the last minimisation step |
| Ctrl+E | save the current coefficients as `.rds` next to the file |
| V | save the whole object with the minimised coefficients as `<file>-viewer.qs2` |
| W | save the current member alone as a one-member chain `<file>-member-<k>.qs2`, with its spicule tracks and minimisation history |

For chains (N \> 1), an energy plot sits next to the 3D view (below it in narrow, tall panes). Members are computed in the background, and the plot fills in as they finish. The x axis is C0 when C0 changes monotonically along the chain (C0 series), otherwise the member index. The current member is marked in red.

The overlay shows these values for the current shape:

| Group | Values |
|-------------------|-----------------------------------------------------|
| Energy | E in aJ with 15 significant figures (no E/Es), Wb (W_H, W_ADE), Ws |
| Geometry | Area, Volume, reduced volume v, C |
| Gradients | \|G\|, \|Gp\| and \|Gp\|eucl, computed in the background |

## Interactive minimisation

Single steps on the current shape, ported from MemRBC.CUDA (CPU, float64). Each runs in the background, and the window stays usable.

| Key | R counterpart | One step |
|------------------------|------------------------|------------------------|
| s | `PRSD_Chain(method = "sd")` | constraint iteration (`ncons` = 2), one projected Sobolev gradient step with `del` = 1e-3 (rejected if E rises), constraint iteration |
| S | `PRSD_Chain(method = "bb")` | 10 Barzilai-Borwein steps with non-monotone line search (`nm` = 8, `bb_tau` = 0.1); the BB step length carries over between presses |
| n | `Newton_Chain()` | one trust-region SQP iteration: normal step onto the constraints, then Steihaug projected-preconditioned CG (`cg_max` = 60, `cg_tol` = 0.1) with rigid rotations projected out, then the ρ test and restoration |

For Newton's Hessian-vector products H·v there are two options:

| Key | H·v | Notes |
|------------------------|------------------------|------------------------|
| n | central finite differences of the analytic gradient |  |
| N | exact, forward mode | the analytic gradient of the Lagrangian is evaluated once with dual numbers A + εv, and the ε part is H·v (R uses double autograd) |

N is exact and about four times faster at L = 22. On the unconverged D2E22f C0 = 12.5 file it took 8–13 s per iteration in the build environment (2 cores), against 36–53 s with n. Its ρ values follow R's stored Newton trace for this file (1.018 / 0.942 against R's 1.019 / 0.947). Both reach \|Gp\| ≈ 1e-14 on converged shapes. The CLI letter is `N`: `--steps N,N,N`.

**Third constraint on C.** In a chain where all members have the same C0 (e.g. a string between two shapes), minimising an inner frame 2 … N-1 also keeps the integrated curvature C at the value it had when that frame was first minimised. This is the equivalent of R's `fixC = TRUE`. The constraint iteration, the projected gradient and Newton's SQP step then use Area, Volume and C. \|Gp\| and max\|c\| refer to all three constraints. The end frames 1 and N, and chains with different C0 values, keep Area and Volume only. The info panel shows "minimisation constraints: Area, Volume and C" for such frames.

**Where it runs.** On a MemChain the steps use the object's stored grid (`$grid`; on WGrid the weights `wp`, as R does), its stored SEN reference (`$ref`), its Sobolev weights (`$basis$wf`) and the targets `$target`. Other objects use the GLS grid, and the targets are the Area and Volume at the start.

**What you see.** - The plot panel shows \|Gp\| per step on a log scale: blue = s, green = S, red = n, violet = N. It appears when a step starts, even if the plot is hidden (P), and is updated after every step, also during a repeated run such as `100S` (one point per S, i.e. per 10 BB iterations). - The info panel shows the last step: E in aJ (15 significant figures), \|Gp\| and max\|c\|. - The console prints one line per step.

**Linux binary and older systems.** `bin/linux/memrbcv-view` is linked against glibc 2.27 (Ubuntu 18.04) and needs only glibc ≥ 2.25. It therefore runs on RHEL/Rocky 8 clusters (glibc 2.28) as well as on current distributions. It was tested under the glibc 2.27 loader. To rebuild it on a newer machine: `sh tools/build-linux-oldglibc.sh` in `source/`. A plain `cargo build` binary needs the glibc of the build machine (e.g. 2.34 on Ubuntu 22.04).

**macOS.** The app has to be built on a Mac (Apple SDK, code signing): `macos/build_app.sh`, or the GitHub Actions workflow `.github/workflows/macos.yml` (Actions \> "macOS build" \> Run workflow; the artifact `MemRBCV-Viewer-macOS.zip` contains the app). The sources are type-checked for `aarch64-apple-darwin` in the Linux build environment.

**Threads.** Energies, gradients and minimisation steps use all logical CPUs (at most 16). `--threads N` limits them, e.g. `--threads 4` to leave cores free for other work; it applies to command-line runs and to the window. String iterations (`--string`, Ctrl+K) relax the inner images side by side. `--threads-per-image K` gives each image K threads and runs as many images at a time as the threads allow: on 64 logical CPUs, for example, `--threads-per-image 6` runs 10 images with 6 threads each. If there are fewer images than that, the spare threads are shared out among the images; a single image gets up to 16 threads. The default is 6 threads per image. The run prints the layout, e.g. `parallel: 10 image(s) at a time with 6 thread(s) each (64 threads available)`.

**Speed and precision.** Since 2026-12-01 the basis functions are computed once per grid and kept (from the second evaluation of a model on; up to 1 GiB, e.g. 176 MB at L = 22), the sums over the basis are vectorised, and CPUs with AVX2 use it (chosen at run time, without FMA, so results are bit-identical with and without AVX2). One energy-and-gradient evaluation at L = 22 takes 49 ms instead of 174 ms on one thread; a 30-iteration string on `L12-stomatoflip.qs2` (34 images, 2 threads) 137 s instead of 534 s.

`--precision mixed` (key Alt+P) adds mixed precision: the steps of s, S and the string images use the basis table in float32 (half the memory traffic, twice the SIMD width in the gradient sums), while energies, areas, volumes and gradients are still summed in float64. Each state switches back to float64 once its \|Gp\| (string images: \|g⊥\|) is below 1e-3 (`--precision mixed:G` sets G). Constraint iterations, Newton (n, N), the recorded trace, the string profile and everything saved stay float64, so files remain exactly as R / MemRBC.CUDA expect them (double vectors). Accuracy of one mixed evaluation: E to about 1e-10, gradients to about 1e-7 (relative); the \|Gp\| a float32 table can resolve is about 1e-7, far below the switch value. On the test machine mixed precision gains 10–30 % per evaluation (E+grad at L = 22: 36 vs 49 ms) and only a few % for whole runs; it may help more on many-core machines where many images share the memory bandwidth. Results of float64 runs are unchanged (to round-off).

**Snapshots during long computations.** After every 3 hours of computation (minimisation steps in the window, `--steps`, `--overall-process`, string iterations, Langevin runs; time in which a computation runs, summed) the whole object is written to `<file>-snapshot.qs2` next to the file, overwritten each time, at the next safe point (after a step, an iteration or a block of Langevin steps; a running string or Langevin run is included as `$StringTrans` / `$Langevin` and `$LCh`). While a computation runs the window shows "next snapshot in N min of computation" and the time of the last snapshot at the bottom right; command-line runs print the countdown with their progress lines. `--snapshot-hours H` sets the interval (0: off); it applies to the window as well.

**Stopping criterion.** Repeated steps stop as soon as \|Gp\| is below 5e-10: in the window for a repeat count (`9S` stops early and says "converged"), in `--steps`, and in `--overall-process`, where a converged member gets no further steps. A single step typed in the window (s, S, n, N without count) is always done. Set the value with `--gp-tol X` (e.g. `--gp-tol 1e-11`; `--gp-tol 0` switches the criterion off); it also applies to the window opened with that option.

**Undo and saving.** Ctrl+Z undoes the last step. Ctrl+E writes the coefficients as `<file>_shape<k>_step<m>.rds`: a matrix [K, 3] with attribute `C0`, readable by `readRDS()` and by the viewer.

**Saving one member (W).** Writes the current chain member alone as a MemChain with one member to `<file>-member-<k>.qs2` next to the input (k = its number in the chain as shown; `-2`, `-3`, … if the name exists; a `--keep` selection tag is part of the name). It contains the current, possibly minimised, coefficients, its C0 and target, and its recorded `$spicule_tracks` and `$min_trace` including this session's steps, so Q and the \|Gp\| history work when it is opened later. Everything else, including `$LA`, is copied from the file.

**Saving the whole object (V).** Writes `<file>-viewer.qs2` next to the input (`-viewer2`, … if the name exists). The original file is never overwritten. - `.qs2` and `.rds` inputs become qs2: zstd blocks, no checksum, readable with `qs2::qs_read()`. `.RData` holds several objects, so it is written back as `.RData`. - The viewer keeps the file's R serialization stream and overwrites only the coefficient values of the minimised shapes, including `$LA` snapshots. - Everything else stays exactly as in the file: grid, reference, `$history`, `$Newton` / `$PRSD` results, environments. Stored results therefore describe the old coefficients. The minimisation is not added to `$history`. - qdata files cannot be written back; use Ctrl+E for the coefficients.

**Without a window.** Run `memrbcv-view.exe --shape K --steps s,S,n,n [--save-object out.qs2] [--save-rds out.rds] [--show] file`. - A count repeats a step, as typed in the window: `--steps 5S,3N`. - `x<k>` selects member k for the following steps, e.g. `--steps x19,5S,10N`. - `A` / `a` add a copy of the last / first member with C0 + / − 0.05 (as Ctrl+Shift+A / Ctrl+A); the following steps minimise it. - `I<k>` inserts a member between k and k + 1 from the current coefficients; `I` alone inserts after the member being minimised. The steps after an insertion minimise the new member, e.g. `--shape 3 --steps 2N,I,3N` minimises member 3, inserts member 4 from it and member 5, and minimises that.

**Inserting chain members (Shift+I).** Shift+I inserts a new member between the current member and the next one; plain I still toggles the info panel. - C0 is the mean of the two C0 values, the coefficients are the means of their current coefficients (minimised ones if you minimised them), and the Area / Volume targets are the means of theirs. - The new member is selected; minimise it with s, S, n, N as any other. Other members keep their edits, trace and cached results. - V writes the longer chain: `$phi` gets N + 1 columns, `$C0` N + 1 entries and `$target` N + 1 columns. Everything else is copied from the file unchanged, so stored per-member results such as `$Newton`, `$PRSD` or `$StringTrans` still describe the old chain. - This works for MemChain objects whose `$C0` / `$target` are plain vectors without names, and not after the last member. - Command line: `--insert-after LIST` inserts before anything else runs, e.g. `--insert-after 3 --overall-process` or `--insert-after 3 --save-object longer.qs2`. - The numbers are applied one after the other in the given order, each referring to the chain as it is after the insertions before it. Sorted odd numbers 1, 3, …, 2N−3 therefore halve every interval of an N-member chain, for hierarchical refinement: a 2-member chain becomes 3 members with `1`, then 5 with `1,3`, then 9 with `1,3,5,7`, then 17 with `1,3,5,…,15`. - In step sequences (`--steps`, `--overall-command`) `I<k>` inserts a member between members k and k + 1, numbered as the chain is at that point of the sequence (see below).

**Joining files into a chain.** Given two (or more) files, e.g. `memrbcv-view.exe shapeA-member-3.qs2 shapeB.qs2`, the viewer connects them into one chain: the members of each further file are appended after those of the first, in the order given, with their coefficients, C0, targets, recorded spicule tracks and minimisation history. Two single-shape files thus become a two-member chain, ready for Shift+I / `--insert-after` refinement and minimisation. - All files must have the same L (and point symmetry). Grid, parameters and SEN reference are those of the first file; a note is printed when a further file has other parameters or reference. - The first file must be a MemChain or a MemRBC 0.7.0 object with a stored grid. Saved files carry the join in their name: `<first>-join-<second>-viewer.qs2`. - Joining happens before `--keep`, `--insert-after`, `--steps` and `--overall-process`, which then work on the joined chain.

**Keeping part of a chain (`--keep`).** Removes all other chain members before anything else runs; the window, `--steps`, `--insert-after` and `--overall-process` then work on the kept members (numbered 1 … in their new order). - `--keep "C0:10.232143,11.23932"` keeps the members with 10.232143 ≤ C0 ≤ 11.23932. - `--keep "N:1,32,128"` keeps members 1, 32 and 128 (numbered as in the file); ranges also work: `"N:1-10,20"`. - Files saved afterwards carry the selection in their name: V writes `<file>-keep-C0_10.232143_11.23932-viewer.qs2`, `--overall-process` writes `<file>-keep-N_1_32_128-overall-<command>.qs2`. `--save-object FILE` uses the name given. - The saved chain has only the kept members in `$phi`, `$C0` and `$target`; `$LA` snapshots and everything else are copied unchanged.

**Extending a chain (A / a).** A (Shift+A) adds a member after the last one with C0 = 2·C0(last) − C0(last−1); a adds one before the first with C0 = 2·C0(1) − C0(2). The new member takes over the current coefficients and Area / Volume targets of the boundary member next to it and is selected for minimisation. It needs at least 2 members; saving works as for inserted members. In step sequences (`--steps`, `--overall-command`) the tokens `A` and `a` work like Ctrl+Shift+A and Ctrl+A (copy of the boundary member with C0 ± 0.05; `3A` = three times); in `--steps` the following steps minimise the new member.

**String method: minimum energy paths (Ctrl+K, `--string N`).** For a transition between two shapes at constant C0, where C cannot serve as reaction coordinate: - Ctrl+K takes the first and the last member as fixed ends, puts 34 images on the straight line between them (after rotating the second end onto the first), switches the C constraint off and runs 200 iterations in the background (a typed count before Ctrl+K sets the number; Esc stops after the current iteration). Ctrl+Shift+K continues on the current members. - One iteration: rigid-rotation alignment of neighbouring images; per inner image one S block (10 Barzilai–Borwein steps on the projected Sobolev gradient with its component along the path removed, the move limited to half the image spacing; images in parallel); mild smoothing; redistribution to equal arc length in the Sobolev metric; Area and Volume restored. In the second half of a run the highest image climbs to the saddle (climbing image). Details in [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md). - The run stops when it has converged: for 5 iterations in a row the barrier changes by less than 10⁻³ kT, the energy profile E(s) by less than 0.1 kT RMS, and the climbing image (the saddle) has \|Gp\| \< 10⁻⁴. Without a converged path the climbing image starts only once the path is stationary (or half the iterations are used). `--string-tol B,P,G[,W]` sets the tolerances; the plot footer and the console show the changes per iteration, and the end message says whether the string converged. - The plot panel shows E (aJ) over the normalised arc length s, the climbing image in orange and the selected image; ← / → step through the images. The barrier (highest image above the higher end) is also given in units of kT, and the right axis shows the energy above the lower end in kT; T = 298.15 K (kT = 0.004116 aJ) unless set with `--temperature T` (kelvin). The console lines and the `.csv` profile (column `dE_kT`) report the same. - When the ends have different C0, C0 is interpolated along the path and moves with the images; it is saved per member in `$C0` (files saved before 2026-11-20 had the initial interpolation there; the viewer takes the correct values from `$StringTrans$C0` when opening them). - Reopening a saved string shows the string plot again: from `$StringTrans` (one entry per member, also from MemRBC.CUDA) the arc length s, with the members' current energies, the barrier in aJ and kT, the climbing image and whether it had converged. The C constraint stays off for such a file. Ctrl+Shift+K continues it. - V saves the string; the `$StringTrans` of the file is replaced by the new result (`x` = s, `E`, `E_Es`, `GN_perp`, `C`, `C0`, `PLength`, `iterations`, `climbing_image`, convergence history, `method`), or removed (NULL) when the string has not run. - Sobolev weights: the keys Ctrl+0 … Ctrl+4 (or `--weights power0|power1|power2|physical|hessian|hessian-l` on the command line) recompute the weights wf of the metric used by s, S, n, N and the string method, as `Chain_weights()` of MemRBC.CUDA. \|Gp\| is recomputed, and the BB step history and the Newton trust radius restart. V saves them in `$basis` (`$wf`, `$weights_power`, `$weights_type`); objects without `$basis` (old MemRBC) use them in the session only. Hessian weights describe the shapes and C0 where they were computed: recompute them after large changes. On the L12 sample, S reached the minimum of an inserted member in 3 presses with Hessian or physical weights, in 10 with power 1; power 2 had not converged after 30. - **Hierarchical strings:** `--string-hsteps n,k` runs n levels. Each level puts a new member between every two neighbours, at the midpoint of the natural cubic spline through the members (coefficients and C0, over the arc length in the W metric, each member rotated onto its predecessor), restores Area and Volume, and then runs k string iterations. k is required. It works on the current members of a string file, or after `--string N` on the new string (e.g. `--string-images 7 --string 30 --string-hsteps 2,3`). The output is `<file>-hstring-nxk.qs2` with the profile `.csv`. Example (L12 stomatocyte flip, 2 cores): a 9-image string converged in 30 iterations (114 s) to the barrier 0.443054 aJ = 107.63 kT, the same as the 36-image string earlier (137 iterations at about 17 s each). Two levels with 3 iterations each (9 → 17 → 33 images, about 1 min) kept it, and right after an insertion the profile changed by less than 1 kT RMS. - **Watching a command-line string run:** during `--string`, `--string-continue` or `--string-hsteps`, Ctrl+O typed in the terminal opens a window that shows the run live: the energy profile per iteration and the new members after each refinement level. Esc in the window stops the run after the current iteration. Closing the window lets the run continue in the terminal, and Ctrl+O opens it again. With `--show` the window opens from the start. The terminal is put into raw key mode for this and restored at the end, on Ctrl+C and while the window is open. - Command line: `--string N` (new string, N iterations, `--string-images M` for another number of images — this also sets the number for Ctrl+K in a window opened with it, e.g. `memrbcv-view --string-images 50 file.qs2`, `--string-climb on|off|auto`) and `--string-continue N`; they write `<file>-string-N.qs2` and the profile as `.csv`. - Example `samples/L12-stomatoflip.qs2` (two stomatocytes at C0 = −2 whose cups face opposite poles of the material): the path relaxes within about 40 iterations to a flip through a biconcave discocyte; barrier 0.4431 aJ = 107.6 kT at 298 K at s = 0.513 (converged), while C rises from 80.88 to 81.78 and falls back (not monotonic).

**All members in one run (`--overall-process`).** `memrbcv-view.exe --overall-process --overall-command "9000S,20N" file.qs2` minimises every chain member, one after the other, without a window: - The command uses the window's key counts: `9000S` means 9000 × S (PRSD_BB, 10 BB steps each), then `20N` means 20 Newton iterations with exact Hessian. `s`, `S`, `n`, `N` and counts can be combined freely, separated by commas. The default is `1000S`; `--overall-command` alone also starts the run. - `I<k>` in the command inserts a member between members k and k + 1 (numbered as the chain is at that point). The step groups before an `I` run on all members first, so the new member is the mean of their results; the groups after it run on all members of the longer chain. Examples: `I10,9000S,20N` inserts first and then minimises everything; `9000S,I10,20N` minimises, inserts from the minimised neighbours, then runs 20 N on all members. `I` needs a number here. - Inner frames of a chain with equal C0 keep the third constraint on C, as in the window; `--fix-c on|off` overrides this for all members. - At the end the whole object is saved, as with key V, to `<file>-overall-<command>.qs2` next to the input, e.g. `D2E22f-C0-series-overall-9000S_20N.qs2` (`-2`, `-3`, … if it exists; RData input stays `.RData`). The file is also written after each member, so an interrupted run keeps the members already finished. - The console prints a progress line after every step of short groups (up to 50 steps) and about every 1 % of longer ones, each with the current E/Es, \|Gp\| and max\|c\|; per stage a table with E/Es and \|Gp\| at start and end and the time. - At the end every member is recomputed from its final coefficients and printed as a table: E (aJ, 15 significant figures), E/Es, \|G\|, \|Gp\|, \|Gp\|eucl, the minimiser's \|Gp\| (with the C constraint where it applies), max\|c\|, spicule count, steps and TEMT. - The same final report is written to `<file>-overall-<command>.csv` next to the saved object: one row per member with C0, inserted flag, all energy terms (E, E/Es, Wb, W_H, W_ADE, Ws), Area, Volume, v, C, the gradient norms, max\|c\|, Nsp, steps and seconds of this run and the total elapsed minimisation time; missing values are `NA`.

**Energies match R.** For MemChain objects the overlay energies and \|Gp\| are computed on the stored grid, as in R. On converged files the viewer reproduces R's stored Newton GpN:

| File         | Viewer \|Gp\| | R GpN     |
|--------------|---------------|-----------|
| D2E22f-C0_1  | 2.109e-12     | 2.109e-12 |
| D2E22p-C0_11 | 3.020e-10     | 3.017e-10 |
| D2E22p-C0_0  | 6.468e-12     | 6.478e-12 |

The Volume gradient is the exact derivative of the discrete quadrature sum, as R's autograd computes it. The continuum identity δV = ∫ δX·N dA is off by the quadrature error at high l, enough to leave \|Gp\| ≈ 3e-4 at converged points. Note that MemRBCV's R `shape_gradient()` still uses the continuum form.

## Langevin dynamics and MALA

Thermal sampling of every member at its C0 and temperature kT (`--temperature`, default 298.15 K), as MemRBC.CUDA's `MMC()`, but with gradient-driven steps. Each member is an independent chain.

- **Step** (overdamped Langevin in the Sobolev metric): y = x − dt M ∇W(x) + √(2 kT dt) M^½ ξ, ξ ~ N(0, 1), with the penalty energy of `MMC()`, W = E + ρ ((A − A_t)² + (V − V_t)²), ρ = `$par$rho`.
- **MALA** (default): the step is accepted with the Metropolis–Hastings probability of the Gaussian proposal, so the samples follow exp(−W/kT) exactly, whatever dt. Alt+J / `--mala off`: unadjusted Langevin (every step taken, O(dt) bias).
- **Mobility M**: the Sobolev weights in use (power 1 by default: noise amplitude ∝ 1/(l(l+1)), as the `MMC` proposal), reduced along the two normals of the Area / Volume penalty. That penalty is far stiffer than the shape modes and would otherwise limit dt (`--langevin-precond plain` switches the reduction off). M is fixed for a run, so MALA stays exact.
- **dt**: starts at the MMC-equivalent 0.0065² / (96 kT) (or the last value of this session) and is adapted during the burn-in (the first N/10 steps, `--langevin-burnin`) towards 57.4 % acceptance; then fixed.
- **Window**: `1000` Ctrl+J runs 1000 steps (default 1000) in the background; the members move live, the plot panel shows E of the current member over the steps with the burn-in shaded and ⟨E⟩ ± sd after it (Shift+J hides / shows it); Esc stops. V saves.
- **Trajectory animation**: a run records 100 snapshots of every member (every N/100 steps). After the run they are trajectory shapes (Shift+← →); `$LCh` snapshots of a file (viewer, R's `Langevin()`, `MMC()`, …) are read the same way, `$phi[, k]` of each entry being member k. Ctrl+L / Ctrl+Shift+L play and Ctrl+M / Ctrl+Shift+M write the GIF of the current member's trajectory instead of the member sweep when the chain has a single member, when the Langevin plot is on (Shift+J; for a file with `$Langevin` it shows E over its recorded samples), or when a trajectory snapshot is selected: `<file>-langevin-member<k>[-plot].gif`, the plot marking the step of each frame. Trajectories longer than 200 frames are condensed to frames of significant shape change: along the trajectory a snapshot is kept when its distance to the last kept one reaches a threshold (coefficients in the Sobolev metric W = 1/wf after the optimal rigid rotation onto the last kept frame, so rotational diffusion does not count; changes below 1e-9 relative never count); the threshold is set so that at most 200 frames remain, first and last always included. Phases of fast change thus get denser frames than stationary ones. A typed count sets the number of frames, e.g. `300` Ctrl+M or `50` Ctrl+L; the message gives the threshold. Long trajectories at high L are computed in batches and their data dropped after each frame (L = 28, 221 frames: 2.2 min, 27 MB GIF).
- **Command line**: `--langevin N[,dt]`, `--mala on|off`, `--seed S`, `--langevin-burnin B`, `--langevin-snap K` (default N/100: 100 snapshots), `--langevin-sample K`, `--rho X`, `--langevin-precond auto|plain`. Progress lines, a table per member (acceptance, dt, ⟨E⟩, ⟨A⟩, ⟨V⟩, ⟨C⟩ ± sd), and `<file>-langevin.qs2`. A file `STOP_LANGEVIN.txt` in the working directory stops the run (like R's stopper files).
- **Saved** (R-compatible, all float64): `$Langevin` laid out as `$MMC` (`sample`: matrices [step, member] of Area, Volume, Curv, E, W, accepted; `acc_rate`, `kT`, `steps`, `dt`, `par`), and every `--langevin-snap` steps (default N/100) a snapshot of all members appended to `$LCh` as `.lch_add()` writes it (`phi`, `C0`, `app = "Langevin"`, `step`, `time`, `info = list(kT, W)`), readable by `Movie()` in R. The viewer shows `$LCh` snapshots (also from MMC, MTM, StringTrans runs in R) with Shift+← →.
- **Check** (L12 stomatocyte at its minimum, 8000 steps): ⟨W⟩ − W_min = 252 kT against the equipartition value (3Ai − 3)/2 = 250.5 kT (MALA); unadjusted at dt = 0.01: 258–266 kT. Without the constraint-aware mobility, dt stays 3000 times smaller and the shape modes do not thermalize within such a run.
- **Speed**: one step costs one energy-and-gradient evaluation; `--precision mixed` applies (its energy errors, ~10⁻⁸ aJ, are far below kT). Members run side by side as string images.

## Spicules

The number of spicules is computed as in MemRBC.CUDA `Chain_spicules()`, with the same defaults: H_crit = 2, ring = 2, merge = 0.5, sign = +1.

- A tip is a strict local maximum of the mean curvature H over its 2-ring neighbourhood on the grid mesh, with H ≥ 2.
- Maxima closer than 0.5 to a higher tip are merged into it.
- The mesh is the stored triangulated grid of the object (`$grid` with `U`, `V`, `faces`), as in R. Objects without one use the GLS display mesh.

The viewer shows:

| Where | What |
|------------------------------------|------------------------------------|
| Info overlay | n, H range at the tips, the highest maximum below H_crit ("next", the threshold margin), and the polarity P |
| 3D view | visible tips marked with dots (T toggles them); tracks of the tips as green lines (Q / q, Alt+Q) |
| Energy plot | n along the chain (press E until "number of spicules" appears) |
| Console table | columns `Nsp H_tipmin H_tipmax H_next P` |

**Spicule tracks (Q).** Q shows how the tips moved, as green lines drawn on the current surface; q hides them. By default the tracks follow the minimisation steps of the current shape (the tips are recorded after every step, and Ctrl+Z removes them with the step). Alt+Q switches to tracks over the chain frames 1 … N and back. Tips of successive snapshots are linked closest pair first, up to 0.35 rad on the parameter sphere (u, v); a tip without a partner starts a new track, so spicules that appear, merge or vanish give tracks that start or end. Tips sit on grid vertices, so a tip that moves less than the grid spacing gives no visible line.

**The minimisation history is saved too.** Each saved file also gets `$min_trace`: per chain member NULL or a matrix [r, 8] with columns run, step, method (0 start, 1 PRSD, 2 PRSD_BB, 3 Newton-FD, 4 Newton-HVP), E/Es, \|Gp\|, max\|c\|, spicule count (NA where not recorded) and the computing time of the step in seconds (files written before 2026-11-12 have 7 columns, without the time). When the minimisation of a member is continued in a later session, the \|Gp\| plot shows the whole history: the earlier runs, a dashed vertical line labelled "restart" where each new run begins, and an orange tick with the new count ("19 sp") wherever the spicule count changes (the first known count is labelled at the start). The plot title gives the total step and the run number.

**Elapsed minimisation time (TEMT / temt).** The info panel shows **TEMT**, the total elapsed minimisation time of all s / S / n / N steps of all members, counted from the first recorded step on: earlier sessions (stored in the file) plus this session; both values change at the end of each step, not while a step runs. Undo (Ctrl+Z) does not reduce it: the time was spent. The footer of the plot panel on the right shows **temt**, the same for the current member. Saved files keep it in `$min_time` (seconds per member), so reopening continues the count; for files without `$min_time` the step times of `$min_trace` are summed. `--overall-process` prints the per-member value in its summary ("all runs").

**Tracks are saved with the object.** The tips recorded during minimisation are written into the saved file (V, `--overall-process`, `--steps … --save-object`) as a new list element `$spicule_tracks`, so a later session shows them with Q right after opening, and further minimisation appends to them. - `$spicule_tracks` is a list with one entry per chain member: `NULL`, or a numeric matrix [m, 3] with columns snapshot, u, v (one row per tip; a snapshot without tips is a row with u = v = NA). In R: `split(as.data.frame(x), x[, 1])` gives the tips per snapshot. - The window records the tips after every step. `--steps` does too. `--overall-process` records them every 2nd step of each member (counted over all step groups) and after the last step of each group, so tracks stay continuous also over multi-step Newton runs. - Ctrl+Z removes the snapshot with its step. `--keep` and inserted members (Shift+I, `I<k>`) keep the tracks of their members; a new member starts without.

The port is checked against the reference values in `Spicules.R` (D2E22p series):

| C0  | Result                            |
|-----|-----------------------------------|
| 8   | discocyte rim maximum 1.465       |
| 11  | 9 tips, H 2.29 … 2.60             |
| 14  | 22 tips, H 3.92 … 5.56, next 0.33 |
| 15  | 24 tips, H 5.46 … 7.13, next 1.51 |

**Spiculated area (Ctrl+S).** An estimate of how much of the surface belongs to spicules, from the local data (H, α, β) of the display mesh of the current shape: - The points are standardised and fitted with an area-weighted mixture of two Gaussian distributions (full covariances, EM). The component with the larger mean H is the spiculated one. - Each point gets the probability p of belonging to it: p ≥ 0.75 spiculated (red), p ≤ 0.25 non-spiculated (green), in between transition (yellow). - The fractions are the vertex areas per class divided by the total area; the soft estimate is Σ p dA / A. - A shape without spicule tips (count 0) is non-spiculated as a whole. - The estimate depends on the method: the boundary between spicule and body is where the two fitted distributions are equally likely, not a physical definition.

**Spiculated area by linked tips (Ctrl+R).** A second estimate based on the positions of the spicule tips: - The typical tip distance is the median of the Euclidean nearest-neighbour distances between the tips. Tips closer than 1.5 times that distance are neighbours (linked); tips farther apart are not. - Surface points are compared by their direction from the centroid of the shape, which ignores the depth of the valleys between spicules. For a point with nearest tip i and a linked tip k nearby at angles θᵢ, θₖ: θᵢ + θₖ ≤ 1.3 · angle(i, k) is spiculated (the area between neighbouring spicules), up to 1.5 · angle(i, k) transition. - Around every tip, also an isolated one, the cap up to half the typical nearest-neighbour angle is spiculated, up to 1.25 times that transition. - Everything else, including the area between tips farther apart than 1.5 times the typical distance, is non-spiculated. The info panel also gives the number of tips, the typical distance, the links and the clusters of linked tips. - Ctrl+S and Ctrl+R switch between the two methods; pressing the same key again hides the colouring.

## File formats

| Written by | Read |
|------------------------------------|------------------------------------|
| `qs2::qs_save` (`.qs2`) | zstd blocks, with or without byte shuffle |
| `qs2::qd_save` (`.qdata`) | yes |
| `saveRDS` | gzip, bzip2, xz, zstd or uncompressed; XDR or binary; versions 2 and 3, including ALTREP compact sequences and wrappers |
| `save` (`.RData`, `.rda`) | the first MemRBC object in the file is shown, and the console lists the others |

**SEN reference on loading.** Like MemRBC.CUDA's `Chain_load()` (default `ref_init = TRUE`), the viewer recomputes the shear-elastic reference from `ARef` (the ellipsoid of its l = 1 rows) on the stored grid. It does not use the stored `$ref` fields. If they differ from the recomputed ones, the info line "Energy grid" says by how much; for the sample files they agree to round-off. A MemChain without `$ref` has no SEN energy (Ws = 0, see Shift+Ctrl+F).

**Orientation.** On loading, every shape (members and `$LA` snapshots) with negative volume is mirrored in z (its z coefficients are negated). A negative volume means the surface normal points inward, which also makes C = ∫2H dA negative; the area is positive by definition. Mirroring makes V and C positive and gives the MemRBC sign convention of H and C0, which matters for the spontaneous-curvature terms of the energy. The info panel and the terminal list the mirrored shapes ("Orientation"). Mirrored shapes count as edited, so V / `--save-object` writes them in the corrected orientation.

Environments, closures and byte code inside the objects are skipped. The console table, the `--overall-process` report and the string profile (screen and `.csv`) contain the column `E_wo_C0` = E + K_b C0·C − ½ K_b C0² A (aJ), the energy without the C0 terms of the Helfrich energy (C = ∫2H dA). They also contain the spicule count `Nsp` and the spiculated / transition / non-spiculated area in % of the shape's area, by the (H, α, β) mixture of Ctrl+S (`spic_S_pct`, `trans_S_pct`, `nonsp_S_pct`) and by the linked spicule tips of Ctrl+R (`spic_R_pct`, `trans_R_pct`, `nonsp_R_pct`). The areas are computed on the display mesh. Legacy `qs` (`qs::qsave`) files are not supported.

If an `.rds` file holds no shape, the preview shows the structure of the object (like `str()`).

**Limits for damaged or crafted files.** Decompressed data may total at most 2 GiB (1 GiB in the Explorer preview), and R objects may be nested at most 400 levels deep. The Explorer preview reads files up to 512 MiB and gives up after 30 s. Details in [SECURITY.md](SECURITY.md).

**MemRBC 0.7.0 objects are read as chains.** A MemRBC object with a stored grid (`$grd`), e.g. a 0.7.0 string such as `samples/Disco-Echino-Mf9-String.qs2` (16 images in `$StringTrans$phi`), becomes a chain in the viewer, as MemRBC.CUDA `Chain_from_MemRBC()` builds it: - Members: the images of `$StringTrans$phi` with `$StringTrans$C0` (otherwise `$A` with `attr(A, "C0")`); `$LA` snapshots as usual. - Energies, gradients and minimisation use the stored grid (`$grd$U`, `$grd$V`, WGrid weights `wp`), the SEN reference recomputed from the l = 1 rows of ARef, Sobolev weights 1 (`weights_power = 0`, unless `$bas$wf` is stored) and the targets `$bas$Target` (Area, Volume) for every member. For the sample this reproduces R's stored values: C equals `$StringTrans$C`, and \|G\| of the first image equals `$StringTrans$GN[1]` = 3.1278. - Spicules are counted on the stored mesh (`$grd$Obj$it`), as `Chain_spicules()` does on the converted chain. - Everything that works on chains works: minimisation, Shift+I / A / a / Del, `--keep`, `I<k>`, tracks and history. - V, W, `--overall-process` and `--save-object` write a new MemChain object (qs2): `phi`, `C0`, `grid` (with `X` and `faces`), `basis` (without the Ylm matrices), `ref`, `target`, `par`, `device`, `dtype`, `history`, `proc_time`, plus `LA`, `spicule_tracks` and `min_trace`. The other 0.7.0 contents (`$StringTrans` results, `$Ref` fields, `$history` calls, …) are not carried over. Reopened in the viewer, it gives identical values; it is meant to be read in R with `qs2::qs_read()` as a MemChain (not yet checked in R).

## Numerical notes

- Energies are computed on the standard Gauss-Legendre × Simpson grid of MemRBCV, `grid_for_L(L, "RGrid")`. They should agree with `shape_energy()` / `diagnose_shapes()` in R on the RGrid. On the Fibonacci WGrid, R values differ slightly (integration error).
- If L \< 9, the display mesh is refined to n = 48.
- Missing items (C0, parameters, SEN reference) fall back to the defaults of `shapes_from_object()`. The info output lists them under "Assumed".

## Building from source

The source is in `source/`.

- **On Windows**: install Rust (rustup, stable toolchain), then run `cargo build --release` in `source/`. The binaries are written to `target\release\`.
- **On Linux**: `cargo build --release -p memrbcv-view` in `source/`. Building needs no X11 development packages; X11 is loaded at run time.
- **Layout**: viewer logic and drawing live in `core/src/ui.rs`. The thin window layers are `winview.rs` (Win32, also the preview pane) and `linview.rs` (X11, minifb). Text uses the embedded DejaVu fonts (`core/fonts/`, see `LICENSE-DejaVu.txt`).
- **Windows binaries built on Linux**: the shipped exe and DLL were cross-compiled with `cargo build --release --target x86_64-pc-windows-gnu`.
- **Tests**: run `cargo test -p memrbcv-core`. The tests check:
  - basis orthonormality
  - sphere area, volume, curvature, W_H and W_ADE
  - zero SEN energy at the reference shape
  - analytic gradients against finite differences, for full and point-symmetric bases
- **Test tools** in `tools/`:
  - `gen_testfiles.py` writes synthetic rds / RData / qs2 / qdata files without R.
  - `host_test.c` loads the preview DLL the way Explorer does.

Crates (all pure Rust): `windows-sys`, `flate2`, `lzma-rs`, `bzip2-rs`, `ruzstd`.
