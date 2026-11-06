fn main() {
    // 32 MB main-thread stack on Windows (deeply nested R objects)
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        if std::env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc") {
            println!("cargo:rustc-link-arg-bins=/STACK:33554432");
        } else {
            println!("cargo:rustc-link-arg-bins=-Wl,--stack,33554432");
        }
    }
}
