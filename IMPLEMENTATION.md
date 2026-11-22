# MemRBCV viewer – implementation notes

This document explains how the viewer is built inside. It is for developers and for checking the numerics against MemRBC.CUDA. [README.md](README.md) explains how to use the viewer, and [SPECIFICATIONS.md](SPECIFICATIONS.md) lists the requirements.

## 1. Overview

The viewer is about 9 900 lines of Rust in a Cargo workspace under `source/`. It runs without R and without a GPU. All numerics run on the CPU in double precision (`f64`); only the display mesh and the image are `f32`.

| Crate | Output | Purpose |
|----|----|----|
| `core` (`memrbcv-core`) | library | reading and writing R data, geometry, energy, minimisation, rendering, user interface, window adapters |
| `viewer` (`memrbcv-view`) | `memrbcv-view.exe`, `bin/linux/memrbcv-view` | command line and the standalone window |
| `preview` (`memrbcv-preview`) | `memrbcv_preview.dll` | Windows Explorer preview handler and thumbnail provider (COM) |

| Module in `core/src` | Content |
|----|----|
| `rser.rs` | reader for R serialization streams and their containers; records stream positions; writes the patched streams back |
| `qdata.rs` | reader for `qs2::qd_save` files |
| `rwrite.rs` | small writer for new R serialization streams (used for converted MemRBC objects) |
| `shapes.rs` | turns the R object into a `ShapeSet`: coefficients, C0, parameters, reference, grid, targets, `$LA`, recorded tracks and trace |
| `geom.rs` | spherical harmonic basis, grids, energy and analytic gradients, parallel evaluation |
| `hvp.rs` | dual numbers and exact Hessian-vector products |
| `minimize.rs` | constraint iteration, PRSD, PRSD_BB, trust-region Newton, sessions with undo and trace |
| `spicules.rs` | spicule count, tip tracking |
| `render.rs` | software renderer (z-buffer), PNG output |
| `ui.rs` | the viewer state and all drawing: 3D view, plots, text, keys and mouse; shared by Windows and Linux |
| `winview.rs` / `linview.rs` | thin window layers for Win32 and X11 |
| `lib.rs` | `Doc`: one opened file with its members, cached results, editing (insert, keep, join) and saving |

Dependencies, all pure Rust:

| Crate                   | Used for                                       |
|-------------------------|------------------------------------------------|
| `ruzstd` 0.8            | zstd: qs2 blocks; compression when writing qs2 |
| `flate2` (Rust backend) | gzip for rds and RData                         |
| `lzma-rs`               | xz-compressed rds                              |
| `bzip2-rs`              | bzip2-compressed rds                           |
| `fontdue`               | text rendering with the embedded DejaVu fonts  |
| `windows-sys`           | Win32 API (Windows only)                       |
| `minifb` (X11 only)     | Linux window (Linux only)                      |

## 2. Reading R data

### R serialization (`rser.rs`)

- **Formats:** XDR and native binary streams, versions 2 and 3.
- **Data types:** all vector types, lists, pairlists, attributes, symbols and the reference table (`REFSXP`).
- **Skipped content:** environments (counted but not evaluated), external pointers, and byte code (read past).
- **ALTREP:** compact integer and real sequences and wrapper objects are expanded.
- **Containers:**
  - **qs2:** a 24-byte header, then zstd blocks of up to 1 MiB, optionally byte-shuffled; the payload is a plain R serialization stream.
  - **rds:** gzip, bzip2, xz, zstd or uncompressed.
  - **RData:** the `RDX2`/`RDX3` magic, then a pairlist of named objects; the first MemRBC object is used.
  - **qdata** (`qs2::qd_save`): its own format, in `qdata.rs`.
- **Positions for writing back:** while reading, the reader records for every numeric vector the byte offset of its data, and for every list and character vector the offsets of the length field, of each element and of the end. It also records the reference index of each symbol. These positions allow saving without re-serialising the whole object (section 3).

### MemRBC objects (`shapes.rs`)

| Class | Members (shapes) | Minimisation model |
|----|----|----|
| `MemChain` (MemRBC.CUDA) | columns of `$phi` [3K, N], `$C0` | stored grid `$grid` (weights `wp` on WGrid), stored reference `$ref`, Sobolev weights `$basis$wf`, `$target` |
| `MemRBC` 0.7.0 with `$grd` | images of `$StringTrans$phi`, otherwise `$A` | built as MemRBC.CUDA `Chain_from_MemRBC()` builds it: stored grid, reference from the l = 1 rows of ARef, weights 1, targets `$bas$Target` |
| `MemRBC_Ens`, plain matrices | `$Aens_save` or the matrix | standard GLS grid, reference from ARef |

The `$LA` coefficient snapshots are added as extra, view-only members. The recorded `$spicule_tracks` and `$min_trace` are read per member.

## 3. Writing back

Saving keeps everything the viewer does not change byte for byte as in the file. The method depends on the change.

1.  **Only coefficients changed:** the new doubles are written over the old ones at the recorded offsets in the decompressed stream.
2.  **Members inserted, removed or joined** (MemChain):
    - `$phi`, `$C0` and `$target` are rewritten with their new length.
    - The `dim` attributes are updated in place.
    - The new vectors are spliced into the stream, from the last position to the first so that the recorded offsets stay valid.
3.  **New list elements** (`$spicule_tracks`, `$min_trace`):
    - They are appended to the object's top-level list, and the list length and `names` vector are extended.
    - The matrices refer back to the existing `dim` symbol (`REFSXP`) instead of defining it again. This keeps R's reference table unchanged for everything that follows in the stream.
    - An element that already exists is replaced in place.
4.  **Converted MemRBC 0.7.0 objects:** a new MemChain object is built in `rwrite.rs`, a minimal writer for XDR version-3 streams with its own symbol table. It contains `phi`, `C0`, `grid`, `basis` without the Ylm matrices, `ref`, `target`, `par`, `device`, `dtype`, `history`, `proc_time`, `LA` and the track elements.

**Containers:** qs2 and rds input is written as qs2, compressed with `ruzstd` at its fastest level, with no checksum and no byte shuffle. RData stays RData. qdata files cannot be written back.

## 4. Geometry and energy (`geom.rs`)

### Basis and grids

- **Basis:** real spherical harmonics up to degree L without the l = 0 row: K = (L+1)² − 1 rows per coordinate, or only odd l with point symmetry.
- **Convention:** that of MemRBC 0.7.0, including its sign flips of Y_u and Y_uv.
- **Legendre functions:** fully normalised associated Legendre functions are computed by recursion in cos u. Their first and second derivatives in u come from the same recursion; derivatives in v are analytic. At each point the basis gives Y, Y_u, Y_v, Y_uu, Y_uv and Y_vv for all K columns at once.
- **Shape:** X(u, v) = Σ A_k Y_k(u, v) with the coefficient matrix A [K, 3].
- **Grids:**
  - the stored grid of the object, with its quadrature weights, for the minimisation;
  - a Gauss–Legendre × uniform grid (GLS) with n = `grid_n(L)` as fallback;
  - a display mesh of at least n = 48.

### Per grid point

- **Surface quantities:**
  - the metric E, F, G, the area element dA = √(EG − F²) and the normal;
  - the second fundamental form L, M, N and the mean curvature H.
- **Local strain** against the SEN reference (per point: inverse reference metric gi11, gi12, gi22 and reference area dA_ref):
  - area dilation α = dA / dA_ref − 1;
  - shear β = m / (α + 1) − 1, with m = ½ (gi11 E + gi12 F + gi22 G).
- **Energy:**
  - **bending (Helfrich):** ½ K_b ∫ (2H − C0)² dA;
  - **area-difference elasticity (ADE):** with K_ADE;
  - **SEN:** ∫ [½ Ka (a2 α² + a3 α³ + a4 α⁴) + μ (b0 β + b1 αβ + b2 β²)] dA_ref.
- **Integrals:** the integrals area, volume, ∫2H dA (C) and ∫(2H)² dA are quadrature sums with the grid weights.

### Analytic gradients

- **Derivation:** all gradients with respect to the coefficients are derived by hand and accumulated per point as weighted sums over the basis columns.
- **Volume:** the volume gradient is the exact derivative of the discrete quadrature sum, with terms in Y·N_r, Y_u·(X_v × X) and Y_v·(X × X_u). The continuum formula δV = ∫ δX·N dA differs from it by the quadrature error, which left \|Gp\| ≈ 3e-4 at converged points.
- **Agreement with R:** the result reproduces the gradient norms stored by R, e.g. \|Gp\| = 2.109e-12 for D2E22f-C0_1.
- **Projected gradient:** \|Gp\| is the gradient in the Sobolev metric (diagonal weights `wf` per row), projected onto the tangent space of the constraints. This is the quantity shown in the plots and used by the stopping criterion.

## 5. Minimisation (`minimize.rs`)

This is a port of MemRBC.CUDA's chain minimisers to the CPU. Each member is minimised on its own. The methods are explained in detail in [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md).

| Part | Method |
|----|----|
| Constraints | Area and Volume (targets from the file or the start values); for the inner members of a chain with equal C0, also C at its start value |
| Constraint iteration (`consiter`) | Newton iteration on the constraints along their gradients (as `.ch_consiter`) |
| s: PRSD | one Sobolev-preconditioned projected gradient step with `del` = 1e-3, rejected if E rises, then constraint iteration |
| S: PRSD_BB | 10 Barzilai–Borwein steps (step length switch at `bb_tau` = 0.1) with a non-monotone line search over the last `nm` = 8 energies; the step length carries over between calls |
| n / N: Newton | trust-region SQP: normal step onto the constraints, then Steihaug projected CG (`cg_max` = 60, `cg_tol` = 0.1) with the rigid rotations projected out, a trial point brought back onto the constraints, the ratio ρ = actual / predicted reduction, and the trust radius Δ updated |
| Hessian-vector products | n: central finite differences of the analytic gradient (`fd_eps` = 1e-5); N: exact, with dual numbers (section 6) |
| Stopping | repeated steps stop when \|Gp\| \< `--gp-tol` (default 5e-10); a single step in the window always runs |
| Sessions | one per member: current coefficients, trace (step, method, E/Es, \|Gp\|, max\|c\|, seconds), recorded spicule tips, undo stack of up to 200 steps |

## 6. Automatic differentiation (`hvp.rs`)

- **Mechanism:** forward mode with dual numbers `Dual { v, d }`, i.e. v + d·ε with ε² = 0. The arithmetic carries the derivative part d along by the chain rule. Implemented: +, −, ×, ÷, negation, √ and scaling by a constant.
- **Generic gradient:** a trait `Num` is implemented for `f64` and `Dual`. The gradient of the Lagrangian L = E − Σ λ_k Q_k is written once for any `Num` (`lagrangian_gradient<T: Num>`).
- **Exact H·v:** evaluating that gradient at A + ε·v returns g(A) + ε·(H·v), so one pass gives the exact Hessian-vector product (`lagrangian_hvp`).
- **Cost and accuracy:** a pass costs about 2–3 gradient evaluations and is exact to rounding. Finite differences cost two evaluations and reach about 1e-8 relative accuracy.
- **Relation to R:** MemRBC.CUDA gets the same products by differentiating the gradient a second time with torch autograd. The ρ values of N follow R's stored Newton traces closely.
- **Hand-derived parts:** the first derivatives themselves (`evaluate` in `geom.rs`) are derived by hand. The dual numbers only differentiate that gradient once more.
- **Not implemented:** reverse mode, a tape, nested duals for second derivatives of non-quadratic energy laws, and `exp`, `log`, `tanh`. These would be needed for energy laws given as formulas, e.g. via the `num-dual` crate or by making `Dual` generic.
- **Test:** `exact_hvp_vs_finite_differences` in `core/tests/model.rs` checks the exact products against finite differences.

## 7. Parallelisation and threads

### Evaluations: energy, gradient, H·v (`geom.rs`, `hvp.rs`)

- **Splitting the work:** each evaluation splits its grid points with `par_chunks` into about 8 chunks per thread.
- **Scheduling:** the threads take the next free chunk from an atomic counter, so a slow or busy core does not hold up the others.
- **Deterministic results:** each chunk sums its own contributions; the chunk sums are then added in chunk order. The result therefore does not depend on which thread computed which chunk.
- **Threads per call:** the threads live for one evaluation (`std::thread::scope`), and the calling thread works as one of them. There is no global thread pool.
- **Number of threads:** by default all logical CPUs, at most 16. `--threads N` sets it, e.g. `--threads 4`; `0` means automatic. This applies to the command-line runs and to the window. Measured in the 2-core build environment for one S step: 16.9 s with 1 thread, 9.7 s with 2.
- **String iterations:** the inner images are relaxed side by side, each image's 10 BB steps by one worker.
  - `--threads-per-image K` (default 1) sets K threads per evaluation in each worker, through a thread-local override (`geom::with_threads`; `serial` is K = 1).
  - The number of workers is total / K, at most the number of inner images. The total is `--threads N`, else all logical CPUs, without the limit of 16 of a single evaluation (`geom::total_threads`).
  - With more threads than images × K, K is raised to total / images.
  - Each image's evaluations are independent of the layout, so the results are the same for every layout (checked: 2 × 1, 1 × 2, 10 × 6).

### Background work in the window (`ui.rs`)

| Thread | Work |
|----|----|
| UI thread | input, drawing (the software renderer runs on one thread), redraw only on change |
| Prefetch | energy, display mesh and spicules of all chain members, for the energy plot |
| Gradient | \|G\|, \|Gp\| and spicules of the current member |
| Minimisation | the requested steps, one at a time; the session is locked only during a step |

- **Results to the window:** background threads send small notifications: a channel on Linux, `PostMessageW` with `WM_APP` on Windows. After each step the minimisation thread hands over a copy of the trace and tips, so the \|Gp\| monitor updates although the session is locked again right away.
- **Cancelling:** stopping a prefetch or a repeated minimisation (Esc) is done with atomic flags.
- **Explorer DLL:** a busy counter tells Explorer whether the preview DLL may be unloaded (`DllCanUnloadNow`), so the DLL is never released while a background thread still runs.

## 8. Rendering and user interface

- **3D renderer:** a software z-buffer rasteriser with per-vertex colours.
  - **Shading:** Lambert shading with ambient 0.36 plus a specular highlight.
  - **Colours:** fields H, α and β through a blue–white–red palette.
  - **Cross-section:** clipping by a screen-depth plane, with a shaded inside and the contour.
  - **Tips and tracks:** spicule tip markers and track polylines are drawn only where visible (depth-tested).
- **Text:** rendered with `fontdue` from three embedded DejaVu fonts (sans, sans bold, mono). No system fonts are needed.
- **One code base:** the complete viewer, including drawing, plots and keys, is in `ui.rs` and draws into an image. The window layers only translate input and copy the image to the screen: `SetDIBitsToDevice` on Windows, `minifb` with an input-callback key queue on Linux.

## 9. Spicules (`spicules.rs`)

- **Tips:** strict local maxima of H over the 2-ring neighbourhood of the mesh with H ≥ 2. Maxima closer than 0.5 to a higher tip are merged into it. This is a port of `Chain_spicules()`.
- **Mesh:**
  - the stored triangulation of the object (`$grid$faces`, or the rgl mesh `$grd$Obj$it` of 0.7.0 objects; its vertex order is checked against the grid);
  - otherwise the GLS display mesh.
- **Tracks:**
  - **Linking:** tips of successive snapshots (minimisation steps or chain members) are linked closest pair first, with each tip used once and a cutoff of 0.35 rad on the parameter sphere.
  - **Drawing:** the tracks are drawn on the current surface along great circles in (u, v), in steps of 0.01 rad.

## 10. Platforms and builds

- **Windows:**
  - Win32 through `windows-sys`.
  - The COM objects of the preview DLL are written by hand: class factory, preview handler, thumbnail provider and stream access.
  - The executable embeds the icon resource.
- **Linux:** X11 through `minifb`, loaded at run time. The installer registers the `.qs2` MIME type, a thumbnailer and a desktop entry.
- **macOS:** the same window layer as Linux (`linview.rs` with `minifb`, which uses Cocoa there); the Command key acts as Ctrl, Option as Alt, clipboard via `pbcopy`, dialogs via `osascript`. `macos/build_app.sh` builds a universal binary and an AppleScript applet `MemRBCV Viewer.app` that passes opened files to it. There is no Quick Look preview. A macOS binary needs the macOS SDK (for the Objective-C part of `minifb`), so it is built on a Mac or by the GitHub Actions workflow `macos.yml`, not cross-compiled.
- **Cross-compiling:** both Windows binaries are built on Linux with `--target x86_64-pc-windows-gnu`, the mingw linker and `-Zbuild-std=std,panic_unwind`. Building natively on Windows with `cargo build --release` also works.
- **Optimisation:** the release profile uses `opt-level = 3`, thin LTO, 4 codegen units and stripped symbols. It targets generic x86-64, without CPU-specific instructions. `RUSTFLAGS="-C target-cpu=native"` can be added for a local build.

## 11. Validation

| Test (`core/tests/model.rs`) | Checks |
|----|----|
| `basis_orthonormal` | the basis is orthonormal under the grid quadrature |
| `sphere_energy` | bending energy of a sphere |
| `reference_has_no_sen_energy` | the SEN reference shape has zero SEN energy |
| `gradient_vs_finite_differences` | analytic gradient against finite differences |
| `derivative_signs` | sign conventions of Y_u, Y_uv |
| `exact_hvp_vs_finite_differences` | dual-number H·v against finite differences |

Checks against R data: - \|Gp\| on converged files equals R's stored values (D2E22f-C0_1 2.109e-12, D2E22p-C0_11 3.020e-10 against 3.017e-10). - Spicule counts equal the reference values in `Spicules.R`. - For `Disco-Echino-Mf9-String.qs2`, C equals `$StringTrans$C` and \|G\| of the first image equals `$StringTrans$GN[1]`. - Written files read back with identical values. - Files written by the viewer have not yet been read in R in this environment.
