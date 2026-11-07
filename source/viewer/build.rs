fn main() {
    println!("cargo:rerun-if-changed=res");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("windows") {
        return;
    }
    let dir = std::env::var("CARGO_MANIFEST_DIR").unwrap();
    // 32 MB main-thread stack (deeply nested R objects) and the icon / version resource (precompiled with
    // windres from res/memrbcv.rc: COFF object for the GNU toolchain, .res for MSVC)
    if std::env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc") {
        println!("cargo:rustc-link-arg-bins=/STACK:33554432");
        println!("cargo:rustc-link-arg-bins={dir}/res/memrbcv.res");
    } else {
        println!("cargo:rustc-link-arg-bins=-Wl,--stack,33554432");
        println!("cargo:rustc-link-arg-bins={dir}/res/memrbcv_gnu.o");
    }
}
