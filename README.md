# MemRBCV viewer for Windows (Rust, no R needed)

Author: Stephan Frickenhaus, Alfred-Wegener-Institute Helmholtz Centre for Polar and Marine Research, Bremerhaven, Germany; created with Claude on the basis of MemRBCV, an R MemRBC shape object viewer.

This project gives you two ways to view MemRBC shape files on Windows. R is not needed for either one:

- **Explorer preview pane**: select a `.qs2`, `.qdata`, `.rds`, `.RData`, `.rda` or `.rdat` file and the preview pane shows the shape in 3D. You can rotate, zoom and step through chains with the mouse and keyboard. Explorer thumbnails (medium or large icons) show the shape too.
- **`memrbcv-view.exe`**: a standalone 3D viewer. It also prints the object information and a per-shape energy table to the console.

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

## Install

1.  Keep the folder somewhere permanent and outside OneDrive, for example `C:\Tools\MemRBCV-viewer`.
2.  Double-click `install.cmd`. It runs `regsvr32` on `bin\memrbcv_preview.dll` and registers everything under HKEY_CURRENT_USER, so it needs no administrator rights. It registers:
    - the preview handler
    - the thumbnail provider
    - a context-menu entry "View with MemRBCV". On Windows 11 it appears under *Show more options*.
3.  In Explorer, turn on the preview pane with **Alt+P**. If nothing appears, restart Explorer.

To remove it, run `uninstall.cmd`. It unregisters the handler and ends the preview host. Then close the Explorer windows and delete the folder. The DLL unloads itself once no preview, thumbnail or background computation uses it.

If you downloaded the folder as a zip, open *Properties* on the zip and tick *Unblock* before you unpack it.

## Standalone viewer

```         
memrbcv-view.exe [file]                 window + console info and energy table
memrbcv-view.exe --no-window file       text only
memrbcv-view.exe --png out.png --size 1200x900 --shape 3 --field alpha file
memrbcv-view.exe --str 3 file           also print the R object structure (str-like)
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
| E | plotted quantity: E/Es → Wb → Ws → C → reduced volume v |
| P | show or hide the energy plot |
| ↑ ↓ | elevation |
| Space | play the chain as an animation |
| F | colouring: mean curvature H → SEN α → SEN β → none |
| I | show or hide the info overlay |
| C | copy the info (parameters, energies, structure) to the clipboard |
| S (window) | save a PNG next to the file |
| O (window) | open a file |

For chains (N \> 1), an energy plot sits next to the 3D view (below it in narrow, tall panes). Members are computed in the background, and the plot fills in as they finish. The x axis is C0 when C0 changes monotonically along the chain (C0 series), otherwise the member index. The current member is marked in red.

The overlay shows these values for the current shape:

| Group     | Values                                                   |
|-----------|----------------------------------------------------------|
| Energy    | E (aJ), E/Es, Wb (W_H, W_ADE), Ws                        |
| Geometry  | Area, Volume, reduced volume v, C                        |
| Gradients | \|G\|, \|Gp\| and \|Gp\|eucl, computed in the background |

## File formats

| Written by | Read |
|------------------------------------|------------------------------------|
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
- **On Linux (cross-compile)**: these binaries were built with `cargo build --release --target x86_64-pc-windows-gnu`.
- **Tests**: run `cargo test -p memrbcv-core`. The tests check:
  - basis orthonormality
  - sphere area, volume, curvature, W_H and W_ADE
  - zero SEN energy at the reference shape
  - analytic gradients against finite differences, for full and point-symmetric bases
- **Test tools** in `tools/`:
  - `gen_testfiles.py` writes synthetic rds / RData / qs2 / qdata files without R.
  - `host_test.c` loads the preview DLL the way Explorer does.

Crates (all pure Rust): `windows-sys`, `flate2`, `lzma-rs`, `bzip2-rs`, `ruzstd`.
