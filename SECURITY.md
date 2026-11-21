# MemRBCV viewer – IT security considerations

This document assesses the IT risks of the Rust implementation: compiler and toolchain, third-party crates, `unsafe` code, runtime exposure, and the development process. Status: November 2026, rustc 1.91.1, crate versions as pinned in `source/Cargo.lock`.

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
- Publish SHA-256 checksums of released binaries.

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
| `preview/src/lib.rs` | 67 | COM / Win32 FFI of the Explorer preview handler |
| `core/src/winview.rs` | 17 | Win32 window, GDI, dialogs |
| `viewer/src/main.rs` | 1 | console handling |
| numerics, R / qs2 parser, energy, string method | 0 | – |

- **FFI code:** this is where a memory error is possible in principle, e.g. COM reference counts or pointer lifetimes.
- **File parsers and decompressors:** these are safe Rust. A crafted `.qs2`, `.rds` or `.RData` file cannot cause buffer overflows there. This is the main security advantage over an equivalent C/C++ implementation.

## 4. Runtime exposure

- **Explorer preview handler (most exposed component):**
  - Explorer loads `memrbcv_preview.dll` into `prevhost.exe`. It parses every selected `.qs2` file automatically, without the user opening it.
  - Rust panics are caught with `catch_unwind`, so they cannot unwind into Explorer.
  - The remaining risk is denial of service: a manipulated file could cause high memory or CPU use.
  - Up-front allocations taken from length fields in the file are capped at 2²⁰ elements. Large real data, deep nesting or a decompression bomb are not limited further.
- **External programs:**
  - zenity, kdialog and osascript are started with an argument list, not through a shell, so there is no command injection.
  - Text passed to osascript is escaped.
- **No code execution from data:** R environments, closures and bytecode in the files are skipped and never executed.
- **No network access:** the program reads and writes only local files.

**Recommendations**

- Add hard limits to the parser: maximum decompressed size, maximum nesting depth, and a time limit in the preview handler.
- Register the preview handler only on machines where the convenience is needed.

## 5. Development process

The code was written by an AI assistant (Claude) on behalf of the author and has not been independently reviewed. For a research tool used within this institution this is acceptable. Before wider distribution:

- have the two FFI files (`preview/src/lib.rs`, `core/src/winview.rs`) reviewed independently;
- fuzz the parsers (`rser`, `qdata`, decompression) with `cargo fuzz`;
- build, sign and checksum the binaries as in section 1.
