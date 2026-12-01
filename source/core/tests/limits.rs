// decompression limit (decompression bombs) and nesting limit of the R serialization reader
use memrbcv_core::{rser, Doc};

fn samples() -> std::path::PathBuf {
    std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples"))
}

#[test]
fn decompression_bomb_is_refused() {
    // 300 MB of zeros as one zstd stream (a few kB): refused with a 64 MiB limit, quickly and without the memory
    let p = samples().join("bomb.rds");
    if !p.exists() {
        eprintln!("skipped: {} not found", p.display());
        return;
    }
    rser::set_max_decompressed(64 << 20);
    let t0 = std::time::Instant::now();
    let r = Doc::from_path(&p);
    rser::set_max_decompressed(2 << 30);
    let e = r.err().expect("must be refused");
    println!("{e} ({:.2} s)", t0.elapsed().as_secs_f64());
    assert!(e.contains("limit"), "{e}");
}

#[test]
fn deep_nesting_is_refused() {
    // an R serialization stream (XDR, version 2) with 100000 nested lists of length 1: refused by the depth limit
    let mut b: Vec<u8> = b"X\n".to_vec();
    for v in [2i32, 0x040300, 0x020300] {
        b.extend_from_slice(&v.to_be_bytes());
    }
    for _ in 0..100_000 {
        b.extend_from_slice(&19i32.to_be_bytes());
        b.extend_from_slice(&1i32.to_be_bytes());
    }
    b.extend_from_slice(&254i32.to_be_bytes());
    let r = Doc::from_bytes(&b, "nested.rds");
    let e = r.err().expect("must be refused");
    println!("{e}");
    assert!(e.contains("deep"), "{e}");
}
