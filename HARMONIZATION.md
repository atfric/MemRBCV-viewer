# MemRBCV viewer and MemRBC.CUDA: data structures and capabilities

Status 2026-11-23. Checked against the R sources of MemRBC.CUDA 0.1.0 (`R/StringTrans.R`, `Utilities.R`, `Newton.R`, `PRSD_Chain.R`, `Saddle.R`, `Resolution.R`, `Plotting.R`). The aim: prepare chains and strings in the viewer and continue them as CUDA production runs in R, and back.

## 1. What MemRBC.CUDA can do

| Task | MemRBC.CUDA (GPU) | Viewer |
|---|---|---|
| Chain minimisation, steepest descent / BB | `PRSD_Chain(method = "sd" / "bb" / "prplus")`, all members in parallel | s, S (one member at a time; `--overall-process` for all) |
| Newton | `Newton_Chain()` (trust region, projected CG, exact H·v by autograd) | n (FD), N (forward-mode AD) |
| C constraint | `fixC = TRUE`, `Ctarget` (per call) | automatic for inner members of an equal-C0 chain, off for strings; Alt+C / `--fix-c auto\|on\|off` |
| String method | `StringTrans()` (spline resampling to equidistant arc length, SD steps, optional tangent projection) | Ctrl+K, `--string` (BB steps perpendicular to the path, upwind tangents, climbing image) |
| Refining a string | `StringTrans_resample(ch, N)` (spline, equidistant) | Ctrl+H, `--string-hsteps n,k` (spline midpoints, N → 2N − 1) |
| Saddle | `Chain_saddle()` (P-RFO, dense Hessian), `StringTrans_newton()` (Newton on hyperplanes) | climbing image (parabola step) |
| Sobolev weights | `Chain_weights(type = "power" / "physical" / "hessian")` | Ctrl+0 … Ctrl+4, `--weights` (same formulas) |
| Sampling | `MMC`, `MMC.Rep`, `MTM`, `BiHyperTrans`, `Langevin` (since 2026-12-03) | Langevin / MALA (Ctrl+J, `--langevin`): the same method as R's `Langevin()` (penalty energy, mobility with the reduced constraint normals, dt adaptation, `$Langevin` laid out as `$MMC`, snapshots in `$LCh`); `$LCh` of R runs shown as snapshots. Differences: R's penalty takes all rows of `$target` (also Curv, if present), the viewer Area and Volume; default kT 0.00411 (R) / 0.0041164 at 298.15 K (viewer, `--temperature`) |

So everything the viewer does with chains and strings can be continued in R on the GPU. The usual hand-over is a coarse string, or a refined chain, from the viewer, then `StringTrans()` / `StringTrans_newton()` / `Chain_saddle()` in R.

## 2. File format: what both sides read and write

The object is a `MemChain` list, written as qs2 (R: `Chain_save`, `qs2::qs_save`; viewer: V, `--save-object`).

| Element | R | Viewer |
|---|---|---|
| `$phi` [3·Ai × N], `$C0`, `$target` (rows Area, Volume[, Curv]) | read / write | read / write (members inserted or removed: the vectors grow in place, dimnames kept) |
| `$grid`, `$ref` (gi11, gi12, gi22, dA, ARef, Lref, source), `$par`, `$device`, `$dtype`, `$history`, `$proc_time` | read / write; `Chain_load` recomputes `$ref` from `ARef` (l = 1) and the basis matrices | read, kept unchanged; energies on the stored grid and reference agree with R |
| `$basis` (L, Ai, l, m, G.tk, wf, weights_power, pointsym, weights_type) | read / write | read; new weights written to `$wf`, `$weights_power`, `$weights_type` in R's form |
| `$StringTrans` | x, x0, GN, GN_perp, E (aJ), E_Es, E_unit = "aJ", C, C0, PLength, c0_mode, ortho_proj, par | since 2026-11-23 the same fields, plus iterations, climbing_image, history_*, converged, method |
| `$LCh` (trajectory snapshots) | written by the apps | kept (not written) |
| `$PRSD`, `$Newton`, `$MMC`, … | written by the apps | kept; listed as results |
| `$spicule_tracks`, `$min_trace`, `$min_time` (one entry per member) | not known to R; kept by `Chain_save` | written by the viewer |

## 3. Fixed in the viewer (2026-11-23)

- **`$StringTrans$E_unit`.** R's `Chain_load()` treats a `$StringTrans` without `E_unit` as the format before 2026-11-05 (E/Es in `$E`). It then multiplies `$E` by Es and moves the old value to `$E_Es`. Strings of the viewer hold aJ in `$E`, so in R their energies came out about Es ≈ 20.6 times too large.
  - The viewer now writes `E_unit = "aJ"`, and also `x0`, `GN`, `c0_mode = "arc"`, `ortho_proj = TRUE` and a logical `converged`.
- **Reading.** Like R, the viewer converts R strings of the old format: no `E_unit` and no `method` means `E` holds E/Es. Strings of earlier viewer versions, which have a `method` field, are taken as aJ.
- **Strings saved by the viewer before this fix** (e.g. `L12-stomatoflip-string-converged.qs2`, `L12-stomatoflip-string-30*.qs2` in the results folder) lack `E_unit`. Mark them in R **before** `Chain_load`:

  ```r
  ch <- qs2::qs_read("L12-stomatoflip-string-converged.qs2")
  ch$StringTrans$E_unit <- "aJ"
  qs2::qs_save(ch, "L12-stomatoflip-string-converged.qs2")
  ch <- Chain_load("L12-stomatoflip-string-converged.qs2")
  ```

- **qs2 checksum.** Since 2026-11-23 the viewer stores the qs2 hash (XXH3-64 of everything after the 24-byte header, as qs2 writes it; checked against qs2's own xxhash.c). Before, `qs_read` warned "hash not stored; object returned without checksum validation". That warning was harmless.
- **Upgrade on saving.** When the viewer saves a file whose `$StringTrans` came from an older viewer version (no `E_unit`, `method` "MemRBCV viewer …"), it adds `E_unit = "aJ"`, `c0_mode`, `ortho_proj`, `x0` and `GN` and keeps everything else. So V in the window, or on the command line `--keep N:1-<N> --save-object <out>.qs2 <file>`, repairs such files for R. Alternatively use the R snippet above.

## 4. Remaining differences (methods, not file format)

1. **Arc-length metric.**
   - R `StringTrans()`: segment length sqrt(Σ Δφ² · wf) (`weights_in_arc = TRUE`, default), or Euclidean.
   - Viewer: sqrt(Σ Δφ² / wf), the metric of the Sobolev steps (W = S⁻¹). R's `StringTrans_newton()` also uses Δφ²/wf for its step distances.
   - Consequence: `$StringTrans$x` of the two programs differs for the same string, and R redistributes the viewer's images in its first step. That is harmless for continuing, but a C0-varying string gets its C0 per image re-assigned by R (linear in R's equidistant x0).
   - Options: an R option `weights_in_arc = "inverse"` (Δφ²/wf), or a viewer option for R's metric.
2. **C constraint.** The viewer fixes C of the inner members of an equal-C0 chain automatically, while R does so only with `PRSD_Chain(fixC = TRUE)` / `Newton_Chain(fixC = TRUE)`. To reproduce a viewer chain minimisation in R, pass `fixC = TRUE` for such chains; conversely `--fix-c off` (Alt+C) gives R's default, and `--fix-c on` corresponds to `fixC = TRUE` for every member. Strings have no C constraint on either side.
3. **String algorithm.**
   - R: equidistant spline resampling every step and plain SD steps (`del`, `ngrad`), no climbing image; the saddle via `Chain_saddle` / `StringTrans_newton`.
   - Viewer: BB steps with non-monotone line search, upwind tangents, climbing image, convergence criterion in kT.
   - Converged paths agree; iteration counts and `$StringTrans$par` are not comparable.
4. **Per-member viewer fields after R member operations.** `Chain_members()`, `Chain_bind()`, `Chain_interpolate()` and `StringTrans()` with 2 → N members do not know `$spicule_tracks`, `$min_trace` and `$min_time`. These then no longer match the members. The viewer reads them by member index, so recorded tracks can be shown for the wrong member. Suggested R patch (not applied):

   ```r
   .viewer_fields <- c("spicule_tracks", "min_trace", "min_time")
   # Chain_members(): after subsetting phi, C0, target
   for (k in .viewer_fields) if (!is.null(ch[[k]])) ch[[k]] <- ch[[k]][idx]
   # Chain_bind(): kept only if all chains have them
   for (k in .viewer_fields) ch[[k]] <- if (all(!vapply(L, function(c) is.null(c[[k]]), logical(1))))
     do.call(c, lapply(L, `[[`, k)) else NULL
   # Chain_interpolate(), StringTrans_resample(): the members are new
   for (k in .viewer_fields) out[[k]] <- NULL
   ```
5. **History.** R appends each call to `$history`; the viewer does not yet record its operations there.
6. **Precision.** MemRBC.CUDA computes in `dtype` float32 or float64 throughout. The viewer computes in float64; with `--precision mixed` (Alt+P) only the basis table of the early s / S / string steps is float32, with float64 sums, and it returns to float64 below |Gp| = 1e-3. Files are float64 either way: `$phi`, `$C0`, `$target`, `$StringTrans` and the viewer fields are written as double vectors, as R writes them.

## 5. Recommended workflow for production runs

1. Viewer: build or prepare the chain (insert members, Sobolev weights, a coarse string with `--string`, refine with `--string-hsteps`). Save with V.
2. R: `ch <- Chain_load(file, device = "cuda", dtype = "float64")`. Check `ch$StringTrans$E` against the viewer's profile CSV.
3. R: `StringTrans(ch, nsteps = …, ortho_proj = TRUE)`, then `StringTrans_newton()` / `Chain_saddle()` at the barrier; `Chain_save()`.
4. Viewer: open the R result to inspect the profile (the energies are recomputed from the members, on the stored grid as in R).

## 6. GPU memory for long strings (MemRBC.CUDA, 2026-11-23)

The viewer has no memory limit for the number of images. MemRBC.CUDA computes all members in one torch batch, which at L = 22 needs roughly 10-15 MB per member for gradients, and 2-3 times that for Hessian-vector products.

- **Chunks:** `options(MemRBC.CUDA.chunk = k)`, or `chunk = k` in `StringTrans()`, `PRSD_Chain()`, `Newton_Chain()` and `Chain_weights()`, computes at most k members at a time with the same results. Strings from `--string-hsteps` with up to 129 images can therefore be continued on one GPU, e.g. with chunk = 32 on 11 GB.
- **Cost:** Hessian-vector products cost about twice as much with chunks.
- **Status:** written and syntax-checked without torch; run `tests/testthat/test-chunk.R` before production use.


## 7. SEN reference (2026-11-26)

- A MemChain without `$ref` (NULL) has no shear-elastic energy in MemRBC.CUDA (`.ch_energy`: Ws = 0, and `Chain_load` skips `Chain_Ref`).
  - The viewer now does the same: Ka = μ = 0 for such chains, shown under "Assumed".
  - Before, it silently used the standard ellipsoid, so its energies differed from R's.
- Shift+Ctrl+F inserts the standard reference, and V writes `$ref` as `Chain_Ref(ch, ARef_standard(), 1)` stores it.
- Check: `$ref` = NULL set in R on the example chain D2E9 (which carries this reference), then inserted again in the viewer and saved. R's `readRDS` of the written stream gives gi11, gi22 and dA equal to R's own reference to 1e-13, ARef identical, and the energies equal the original.

- **Recomputed on loading** (2026-11-26): the viewer builds the SEN reference from `ARef` (l = 1) on the stored grid, as `Chain_load(ref_init = TRUE)` does, instead of taking the stored `$ref` fields. A stored `$ref` that deviates (e.g. after `Chain_load(ref_init = FALSE)` and a different reference) is reported in the "Energy grid" info line. For the sample files the two agree to round-off.

## 8. Spicule definition (2026-12-09)

Viewer and `Chain_spicules()` use the same definition: local maxima of H ≥ H_crit and (default) local minima H ≤ −H_crit, each tip nearly umbilic (|k1 − k2| / |k1 + k2| ≤ 0.3, from H and the Gaussian curvature K, `Chain_fields(field = "K")`), one tip per connected region of |H| ≥ H_crit, merge distance 0.5. Viewer `--spicules pos --spicule-umbilic 0` = R `both = FALSE, umbilic = 0`. Checked with the same mesh fields on both sides: St26 snapshot 8 negative spicules, 38-spike echinocyte 38 positive.
