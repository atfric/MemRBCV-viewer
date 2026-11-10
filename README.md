# MemRBCV viewer for Windows (Rust, no R needed)

Author: Stephan Frickenhaus, Alfred-Wegener-Institute Helmholtz Centre for Polar and Marine Research, Bremerhaven, Germany; created with Claude on the basis of MemRBCV, an R MemRBC shape object viewer.

This project gives you two ways to view MemRBC shape files on Windows. R is not needed for either one:

- **Explorer preview pane**: select a `.qs2`, `.qdata`, `.rds`, `.RData`, `.rda` or `.rdat` file and the preview pane shows the shape in 3D. You can rotate, zoom and step through chains with the mouse and keyboard. Explorer thumbnails (medium or large icons) show the shape too.
- **`memrbcv-view.exe`**: a standalone 3D viewer. It also prints the object information and a per-shape energy table to the console.

The geometry and energy code is ported from the R package MemRBCV 0.2.0:

| Ported item | Source in MemRBCV |
|----|----|
| Spherical-harmonics basis | `ylm.c` (MemRBC 0.7.0 convention) |
| Integration grid | GLS grid, `grid_gls` |
| `shapes_from_object` | — |
| Energy model | `shape_energy`: Helfrich + ADE + SEN |
| Analytic gradients | — |
| Projected norms | `gradient_norms`: \|G\|, \|Gp\| (Sobolev power 1), \|Gp\| Euclidean |

It reads MemRBC 0.7.0, MemRBC4 and MemRBC.CUDA objects (`MemRBC`, `MemChain`, `MemRBC_Ens`) as well as plain coefficient arrays.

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
- shape thumbnails in file managers (GNOME Files, Nemo, Caja and others)
- a menu entry and a desktop icon "MemRBCV viewer"

`bash uninstall.sh` (or `bash uninstall.sh --system`) removes it again. Use `bash`: a checkout made on Windows may not keep the executable bit.

Requirements and limits:

- The binary in `bin/linux/` is built on Ubuntu 22.04 (x86_64). It runs on Ubuntu 22.04 and newer; Wayland sessions use XWayland.
- Optional helpers: `zenity` for the file dialog (key O) and `xclip` or `wl-clipboard` for copying the info (key C).
- The same command-line options as on Windows work: `--no-window`, `--png`, `--steps`, and `--thumb SIZE OUT.png`.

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
|----|----|
| left drag | rotate (turntable, z axis up) |
| right drag / Shift+drag | pan |
| mouse wheel, + / − | zoom |
| double click, R | reset the view |
| ← → PgUp PgDn Home End | previous / next / first / last member of a chain or ensemble |
| click / drag in the energy plot | jump to a member |
| E | plotted quantity: E/Es → Wb → Ws → C → reduced volume v → number of spicules |
| P | show or hide the energy plot |
| ↑ ↓ | elevation |
| Space | play the chain as an animation |
| left + middle button drag | cross-section: moves a plane parallel to the screen through the shape (drag up = deeper). The cut-open inside is grey, and the intersection contour is black. |
| X | cross-section on (at the centre) / off |
| T | spicule tip markers on / off |
| Q / q | spicule tracks (green lines on the surface) on / off |
| Ctrl+Q | tracks over minimisation steps ↔ over chain frames |
| Shift + ← → | coefficient snapshots stored in the list `$LA` (e.g. MMC / MALA runs). Shown after the main shapes; plain ← → returns to the main shapes. |
| F | colouring: mean curvature H → SEN α → SEN β → none |
| I | show or hide the info overlay |
| C | copy the info (parameters, energies, structure) to the clipboard |
| Ctrl+S (window) | save a PNG next to the file |
| O (window) | open a file |
| s | minimisation: one PRSD step (projected Sobolev steepest descent, `del` = 1e-3) |
| S | minimisation: PRSD_BB, 10 Barzilai-Borwein steps |
| n | minimisation: one Newton iteration (trust-region SQP, finite-difference Hessian) |
| N | minimisation: one Newton iteration with exact Hessian-vector products (forward-mode dual numbers; faster and exact) |
| digits, then s / S / n | repeat count: `9S` runs PRSD_BB 9 times, `25s` 25 PRSD steps. The window shows the count as you type it and the progress `[k / N]`; Esc stops after the current step, or clears a typed count |
| Ctrl+Z | undo the last minimisation step |
| Ctrl+E | save the current coefficients as `.rds` next to the file |
| V | save the whole object with the minimised coefficients as `<file>-viewer.qs2` |

For chains (N \> 1), an energy plot sits next to the 3D view (below it in narrow, tall panes). Members are computed in the background, and the plot fills in as they finish. The x axis is C0 when C0 changes monotonically along the chain (C0 series), otherwise the member index. The current member is marked in red.

The overlay shows these values for the current shape:

| Group     | Values                                                   |
|-----------|----------------------------------------------------------|
| Energy    | E (aJ), E/Es, Wb (W_H, W_ADE), Ws                        |
| Geometry  | Area, Volume, reduced volume v, C                        |
| Gradients | \|G\|, \|Gp\| and \|Gp\|eucl, computed in the background |

## Interactive minimisation

Single steps on the current shape, ported from MemRBC.CUDA (CPU, float64). Each runs in the background, and the window stays usable.

| Key | R counterpart | One step |
|---|---|---|
| s | `PRSD_Chain(method = "sd")` | constraint iteration (`ncons` = 2), one projected Sobolev gradient step with `del` = 1e-3 (rejected if E rises), constraint iteration |
| S | `PRSD_Chain(method = "bb")` | 10 Barzilai-Borwein steps with non-monotone line search (`nm` = 8, `bb_tau` = 0.1); the BB step length carries over between presses |
| n | `Newton_Chain()` | one trust-region SQP iteration: normal step onto the constraints, then Steihaug projected-preconditioned CG (`cg_max` = 60, `cg_tol` = 0.1) with rigid rotations projected out, then the ρ test and restoration |

For Newton's Hessian-vector products H·v there are two options:

| Key | H·v | Notes |
|---|---|---|
| n | central finite differences of the analytic gradient | |
| N | exact, forward mode | the analytic gradient of the Lagrangian is evaluated once with dual numbers A + εv, and the ε part is H·v (R uses double autograd) |

N is exact and about four times faster at L = 22. On the unconverged D2E22f C0 = 12.5 file it took 8–13 s per iteration in the build environment (2 cores), against 36–53 s with n. Its ρ values follow R's stored Newton trace for this file (1.018 / 0.942 against R's 1.019 / 0.947). Both reach |Gp| ≈ 1e-14 on converged shapes. The CLI letter is `N`: `--steps N,N,N`.

**Third constraint on C.** In a chain where all members have the same C0 (e.g. a string between two shapes), minimising an inner frame 2 … N-1 also keeps the integrated curvature C at the value it had when that frame was first minimised. This is the equivalent of R's `fixC = TRUE`. The constraint iteration, the projected gradient and Newton's SQP step then use Area, Volume and C. |Gp| and max|c| refer to all three constraints. The end frames 1 and N, and chains with different C0 values, keep Area and Volume only. The info panel shows "minimisation constraints: Area, Volume and C" for such frames.

**Where it runs.** On a MemChain the steps use the object's stored grid (`$grid`; on WGrid the weights `wp`, as R does), its stored SEN reference (`$ref`), its Sobolev weights (`$basis$wf`) and the targets `$target`. Other objects use the GLS grid, and the targets are the Area and Volume at the start.

**What you see.**
- The plot panel shows |Gp| per step on a log scale: blue = s, green = S, red = n, violet = N. It appears when a step starts, even if the plot is hidden (P), and is updated after every step, also during a repeated run such as `100S` (one point per S, i.e. per 10 BB iterations).
- The info panel shows the last step: E/Es, |Gp| and max|c|.
- The console prints one line per step.

**Undo and saving.** Ctrl+Z undoes the last step. Ctrl+E writes the coefficients as `<file>_shape<k>_step<m>.rds`: a matrix [K, 3] with attribute `C0`, readable by `readRDS()` and by the viewer.

**Saving the whole object (V).** Writes `<file>-viewer.qs2` next to the input (`-viewer2`, … if the name exists). The original file is never overwritten.
- `.qs2` and `.rds` inputs become qs2: zstd blocks, no checksum, readable with `qs2::qs_read()`. `.RData` holds several objects, so it is written back as `.RData`.
- The viewer keeps the file's R serialization stream and overwrites only the coefficient values of the minimised shapes, including `$LA` snapshots.
- Everything else stays exactly as in the file: grid, reference, `$history`, `$Newton` / `$PRSD` results, environments. Stored results therefore describe the old coefficients. The minimisation is not added to `$history`.
- qdata files cannot be written back; use Ctrl+E for the coefficients.

**Without a window.** Run `memrbcv-view.exe --steps s,S,n,n [--save-object out.qs2] [--save-rds out.rds] [--show] file`.

**All members in one run (`--overall-process`).** `memrbcv-view.exe --overall-process --overall-command "9000S,20N" file.qs2` minimises every chain member, one after the other, without a window:
- The command uses the window's key counts: `9000S` means 9000 × S (PRSD_BB, 10 BB steps each), then `20N` means 20 Newton iterations with exact Hessian. `s`, `S`, `n`, `N` and counts can be combined freely, separated by commas. The default is `1000S`; `--overall-command` alone also starts the run.
- Inner frames of a chain with equal C0 keep the third constraint on C, as in the window.
- At the end the whole object is saved, as with key V, to `<file>-overall-<command>.qs2` next to the input, e.g. `D2E22f-C0-series-overall-9000S_20N.qs2` (`-2`, `-3`, … if it exists; RData input stays `.RData`). The file is also written after each member, so an interrupted run keeps the members already finished.
- The console prints a progress line about every 5 % of each group, and finally a table per member: E/Es and |Gp| at start and end, and the time.

**Energies match R.** For MemChain objects the overlay energies and |Gp| are computed on the stored grid, as in R. On converged files the viewer reproduces R's stored Newton GpN:

| File | Viewer \|Gp\| | R GpN |
|---|---|---|
| D2E22f-C0_1 | 2.109e-12 | 2.109e-12 |
| D2E22p-C0_11 | 3.020e-10 | 3.017e-10 |
| D2E22p-C0_0 | 6.468e-12 | 6.478e-12 |

The Volume gradient is the exact derivative of the discrete quadrature sum, as R's autograd computes it. The continuum identity δV = ∫ δX·N dA is off by the quadrature error at high l, enough to leave |Gp| ≈ 3e-4 at converged points. Note that MemRBCV's R `shape_gradient()` still uses the continuum form.

## Spicules

The number of spicules is computed as in MemRBC.CUDA `Chain_spicules()`, with the same defaults: H_crit = 2, ring = 2, merge = 0.5, sign = +1.

- A tip is a strict local maximum of the mean curvature H over its 2-ring neighbourhood on the grid mesh, with H ≥ 2.
- Maxima closer than 0.5 to a higher tip are merged into it.
- The mesh is the stored triangulated grid of the object (`$grid` with `U`, `V`, `faces`), as in R. Objects without one use the GLS display mesh.

The viewer shows:

| Where | What |
|----|----|
| Info overlay | n, H range at the tips, the highest maximum below H_crit ("next", the threshold margin), and the polarity P |
| 3D view | visible tips marked with dots (T toggles them); tracks of the tips as green lines (Q / q, Ctrl+Q) |
| Energy plot | n along the chain (press E until "number of spicules" appears) |
| Console table | columns `Nsp H_tipmin H_tipmax H_next P` |

**Spicule tracks (Q).** Q shows how the tips moved, as green lines drawn on the current surface; q hides them. By default the tracks follow the minimisation steps of the current shape (the tips are recorded after every step, and Ctrl+Z removes them with the step). Ctrl+Q switches to tracks over the chain frames 1 … N and back. Tips of successive snapshots are linked closest pair first, up to 0.35 rad on the parameter sphere (u, v); a tip without a partner starts a new track, so spicules that appear, merge or vanish give tracks that start or end. Tips sit on grid vertices, so a tip that moves less than the grid spacing gives no visible line.

The port is checked against the reference values in `Spicules.R` (D2E22p series):

| C0  | Result                            |
|-----|-----------------------------------|
| 8   | discocyte rim maximum 1.465       |
| 11  | 9 tips, H 2.29 … 2.60             |
| 14  | 22 tips, H 3.92 … 5.56, next 0.33 |
| 15  | 24 tips, H 5.46 … 7.13, next 1.51 |

## File formats

| Written by | Read |
|----|----|
| `qs2::qs_save` (`.qs2`) | zstd blocks, with or without byte shuffle |
| `qs2::qd_save` (`.qdata`) | yes |
| `saveRDS` | gzip, bzip2, xz, zstd or uncompressed; XDR or binary; versions 2 and 3, including ALTREP compact sequences and wrappers |
| `save` (`.RData`, `.rda`) | the first MemRBC object in the file is shown, and the console lists the others |

Environments, closures and byte code inside the objects are skipped. Legacy `qs` (`qs::qsave`) files are not supported.

If an `.rds` file holds no shape, the preview shows the structure of the object (like `str()`).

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
