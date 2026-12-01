# MemRBCV viewer – IT security considerations

This document assesses the IT risks of the Rust implementation: compiler and toolchain, third-party crates, `unsafe` code, runtime exposure, and the development process. Status: 1 December 2026, rustc 1.91.1, crate versions as pinned in `source/Cargo.lock`. Section 7 lists the changes after an external review (2026-11-30).

**Summary.** The overall risk is low to moderate. The main points are:

- a non-standard build chain;
- binaries that were not built by the user;
- an Explorer preview handler that parses files automatically.

The Rust code itself is a minor risk: all file parsers and decompressors are memory-safe Rust.

## 1. Compiler and toolchain

| Aspect | Situation | Assessment |
|---|---|---|
| Source of the compiler | rustc / cargo 1.91.1 from Ubuntu 22.04 packages (`rustc-1.91`, `libstd-rust-1.91`), unpacked into a user directory (not installed via rustup) | signed distribution packages; trustworthy source |
| Windows cross-build | Ubuntu ships no Windows standard library. It is built with `-Zbuild-std` (nightly-only), enabled on the stable compiler by `RUSTC_BOOTSTRAP=1`. The linker is MinGW gcc from Ubuntu packages | unsupported configuration. A miscompilation or broken build is more likely than with an official toolchain; this is not a malware risk |
| Compromised compiler | possible in principle for any compiler ("trusting trust") | negligible with rustup or distribution packages, which verify signatures and checksums |
| Delivered binaries | `bin/memrbcv-view.exe`, `bin/memrbcv_preview.dll` and `bin/linux/memrbcv-view` were built in an AI-assistant sandbox the user does not control; they are **not code-signed** | the most relevant toolchain risk |

**Recommendations**

- Build the binaries yourself from source:
  - on Windows with rustup and the official `x86_64-pc-windows-msvc` toolchain;
  - on Linux/macOS with rustup's stable toolchain.
- Sign the Windows binaries with this institution's code-signing certificate, if one is available.
- Publish SHA-256 checksums of released binaries (done for the delivered binaries: `bin/SHA256SUMS`; check with `sha256sum -c SHA256SUMS` or PowerShell `Get-FileHash`).

## 2. Third-party crates

About 30 crates are compiled in. All of them come from crates.io and are pinned to exact versions with checksums in `Cargo.lock`.

| Purpose | Crates |
|---|---|
| Decompression (pure Rust) | flate2 / miniz_oxide, ruzstd, lzma-rs, bzip2-rs |
| Fonts | fontdue, ttf-parser |
| Animated GIF | gif, weezl, color_quant |
| Window (Linux, macOS) | minifb, x11-dl |
| Windows API bindings | windows-sys, windows-targets |
| Small helpers | hashbrown, crc, crc32fast, tinyvec, libm, … |

- **Lock file vs. build:** `Cargo.lock` also lists tokio, sdl2, wasm-bindgen and the futures crates. These are optional dependencies of minifb and are **not compiled** for Linux or Windows (checked with `cargo tree --target …`).
- **Known advisories (RustSec, checked 2026-11-30):**
  - ruzstd < 0.9.1: RUSTSEC-2026-0344 (unbounded memory with crafted zstd frames). **Fixed:** the viewer now uses ruzstd 0.9.1, and in addition limits the total decompressed size itself (section 4).
  - ttf-parser: RUSTSEC-2026-0192, *unmaintained* (informational, no known vulnerability). It parses only the font bundled into the program, never fonts from files, so the risk is negligible. Replacement when fontdue moves on.
  - lzma-rs, bzip2-rs, flate2 / miniz_oxide, gif: no advisories.
- **Supply-chain risk:** crates.io has had typosquatting and malicious crates, so a compromised new release of a dependency is possible. The lock file protects against this as long as `cargo update` is not run without review.
- **Code executed at build time:**
  - On Linux, `cc` and `pkg-config` run as build helpers.
  - On Windows, `windows_x86_64_gnu` ships a precompiled import library, a binary blob from the windows-rs project.
  - There are no procedural macros in the dependency tree.
  - The project's own `viewer/build.rs` only sets linker arguments (stack size, icon / version resource).

**Recommendations**

- Run `cargo audit` (RustSec vulnerability database) and `cargo deny` (licences, sources, duplicates) regularly, e.g. before each release. `cargo vet` is optional.
- Keep `Cargo.lock` under version control and build with `--locked`.
- Review the changes of dependencies before running `cargo update`.

## 3. `unsafe` code in the project

| File | `unsafe` occurrences | Purpose |
|---|---|---|
| `preview/src/lib.rs` | 68 | COM / Win32 FFI of the Explorer preview handler |
| `core/src/winview.rs` | 21 | Win32 window, GDI, clipboard, dialogs |
| `viewer/src/main.rs` | 11 | console: process list, raw keyboard input for Esc in command-line runs |
| numerics, R / qs2 parser, energy, string method | 0 | – |

- **FFI code:** this is where a memory error is possible in principle, e.g. COM reference counts or pointer lifetimes. Rules followed since 2026-12-01:
  - every `extern "system"` entry point (COM methods, window procedure, `DllRegisterServer` / `DllUnregisterServer`) runs its body under `catch_unwind`; a panic becomes an error code (E_FAIL, SELFREG_E_CLASS) instead of aborting Explorer's host process;
  - COM objects are reached through raw pointers only; no Rust reference to an object is held across `Release`, which may free it;
  - the `RefCell` state of the preview object and of a view window is borrowed only briefly and never across calls that can re-enter (DestroyWindow, SetParent, the site's `Release`, file dialogs); a re-entrant message finds the state busy and is passed to `DefWindowProcW`;
  - the view state is handed to `CreateWindowExW` through a cell that WM_NCCREATE empties, so it is freed exactly once, whether or not the window is created;
  - background threads post results to a window only while an alive flag (under a mutex) says it exists;
  - window class registration under a mutex; error paths free their GDI / global memory (`DeleteObject`, `GlobalFree`).
- **File parsers and decompressors:** these are safe Rust. A crafted `.qs2`, `.rds` or `.RData` file cannot cause buffer overflows there. This is the main security advantage over an equivalent C/C++ implementation.

## 4. Runtime exposure

- **Explorer preview handler (most exposed component):**
  - Explorer loads `memrbcv_preview.dll` into the surrogate `prevhost.exe`, not into Explorer itself. The handler is registered with the AppID {6d2b5079-2f0b-48dd-ab7f-97cec514d30b}, so prevhost runs at **low integrity**: even a compromised handler could not write to the user's files or the registry.
  - It parses every selected `.qs2` / `.rds` / `.RData` file automatically, without the user opening it.
  - The release build uses `panic = unwind`; all entry points catch panics (section 3).
  - Limits against crafted files (denial of service):

    | Limit | Viewer | Preview / thumbnail handler |
    |---|---|---|
    | file size read | – | 512 MiB (larger files are not previewed) |
    | total decompressed size (gzip, bzip2, xz, zstd, all qs2 blocks together) | 2 GiB | 1 GiB |
    | nesting depth of R objects | 400 | 400 |
    | up-front allocation from a length field | 2²⁰ elements | 2²⁰ elements |
    | parse time | – | 30 s, then an error is shown (the worker thread finishes in the background) |

  - Tests (`core/tests/limits.rs`): a 9.6 kB `.rds` that unpacks to 300 MB of zeros is refused after 0.11 s at a 64 MiB limit; 100 000 nested lists give "nesting too deep". In the preview handler under Wine, the same bomb is refused after 1.6 s, and random bytes give an error message, without a crash or leak (reference counts back to 0, `DllCanUnloadNow` = S_OK).
- **External programs:**
  - zenity, kdialog and osascript are started with an argument list, not through a shell, so there is no command injection.
  - osascript (macOS message box) receives title and text as script arguments (`on run argv`), never as part of the script source; zenity gets `--no-markup`.
- **No code execution from data:** R environments, closures and bytecode in the files are skipped and never executed.
- **No network access:** the program reads and writes only local files.
- **File writes only on user action:** the viewer writes only when the user asks for it: V / `--save-object` (shape file), PNG / GIF / CSV exports, `--out`. The preview and thumbnail handlers never write.

**Recommendations**

- Register the preview handler only on machines where the convenience is needed.

## 5. Development process

The code was written by an AI assistant (Claude) on behalf of the author and has not been independently reviewed. For a research tool used within this institution this is acceptable. Before wider distribution:

- have the two FFI files (`preview/src/lib.rs`, `core/src/winview.rs`) reviewed independently;
- fuzz the parsers (`rser`, `qdata`, decompression) with `cargo fuzz`;
- build, sign and checksum the binaries as in section 1.

## 6. Build scripts

- `tools/build-linux-oldglibc.sh` downloads four Ubuntu 18.04 packages (glibc 2.27 for the old-glibc Linux build). Their SHA-256 sums are pinned in the script; a download that differs is deleted and the build stops. The pins were taken from the packages used for the builds since 2026-11 (trust on first use). They could not be compared with Ubuntu's signed package index here, because the archive was unreachable from the build sandbox; to do so: `gpgv --keyring /usr/share/keyrings/ubuntu-archive-keyring.gpg Release.gpg Release`, then the SHA256 of `main/binary-amd64/Packages.xz` in `Release`, then the package entries in `Packages.xz`.

## 7. Changes after the external review (2026-12-01)

| Finding | Action |
|---|---|
| ruzstd RUSTSEC-2026-0344 | ruzstd 0.9.1; own limit of the total decompressed size |
| decompression bombs in general | total-size limit for all four codecs (2 GiB viewer, 1 GiB preview) |
| unlimited nesting (claimed) | not correct: the parser stopped at depth 400 already; now tested |
| panics across FFI | `catch_unwind` on every entry point (preview handler, window procedure, registration) |
| `&` references to COM objects across `Release`, `RefCell` borrows across re-entrant Win32 calls | raw pointers; short borrows (section 3) |
| possible double free when `CreateWindowExW` fails after WM_NCCREATE | hand-over cell |
| `LockServer(FALSE)` could underflow the lock count | saturating |
| `GetModuleFileNameW` failure or truncation at registration | checked; registration fails with SELFREG_E_CLASS |
| copies of the whole file in the preview | shared `Arc<Vec<u8>>`, read cap 512 MiB |
| no parse time limit in the preview | 30 s |
| osascript text in the script source | passed as `argv` |
| unverified package downloads in the old-glibc build | pinned SHA-256 |
| preview at medium integrity (claimed) | not correct: prevhost runs it at low integrity (AppID above) |

Still open: an independent review of the two FFI files, fuzzing of the parsers, and code-signed release binaries (sections 1, 5).

