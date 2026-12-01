// .obj export (Alt+O / Alt+Shift+O, --obj): triangulation of Fibonacci grids and closed, oriented meshes
use memrbcv_core::geom::*;
use std::collections::HashMap;

fn closed_oriented(faces: &[[u32; 3]]) -> bool {
    let mut e: HashMap<(u32, u32), u32> = HashMap::new();
    for f in faces {
        for k in 0..3 {
            *e.entry((f[k], f[(k + 1) % 3])).or_default() += 1;
        }
    }
    e.iter().all(|(&(a, b), &c)| c == 1 && e.get(&(b, a)) == Some(&1))
}

#[test]
fn fibonacci_triangulation() {
    for l in [2usize, 6, 12, 22] {
        let n = grid_n(l);
        let g = Grid::fibonacci(n * (n + 1));
        let t0 = std::time::Instant::now();
        let f = sphere_triangulation(&g.u, &g.v).unwrap();
        println!("L = {l}: {} points, {} triangles, {:.3} s", g.ndof(), f.len(), t0.elapsed().as_secs_f64());
        assert_eq!(f.len(), 2 * g.ndof() - 4);
        assert!(closed_oriented(&f));
    }
    // the Gauss-Legendre triangulation is closed and oriented as well (seam column unused)
    let g = Grid::gls(grid_n(6));
    assert!(closed_oriented(&g.faces));
}

#[test]
fn obj_files() {
    let p = std::env::var("MEMRBCV_SAMPLES").map(std::path::PathBuf::from).unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../samples")).join("chain.qs2");
    if !p.exists() {
        eprintln!("skipped: sample {} not found (set MEMRBCV_SAMPLES)", p.display());
        return;
    }
    let d = memrbcv_core::Doc::from_path(&p).unwrap();
    let vol = d.view(1).unwrap().energy.volume;
    for fib in [true, false] {
        let (text, desc) = d.obj_mesh(1, fib).unwrap();
        let mut v: Vec<[f64; 3]> = Vec::new();
        let mut f: Vec<[u32; 3]> = Vec::new();
        for l in text.lines() {
            let t: Vec<&str> = l.split_whitespace().collect();
            match t.first() {
                Some(&"v") => v.push([t[1].parse().unwrap(), t[2].parse().unwrap(), t[3].parse().unwrap()]),
                Some(&"f") => f.push([1, 2, 3].map(|k| t[k].split("//").next().unwrap().parse::<u32>().unwrap() - 1)),
                _ => {}
            }
        }
        let mv: f64 = f.iter().map(|t| dot(v[t[0] as usize], cross(v[t[1] as usize], v[t[2] as usize])) / 6.0).sum();
        println!("{desc}: mesh volume {mv:.4} (shape {vol:.4})");
        assert!(closed_oriented(&f));
        assert!(mv > 0.0 && (mv - vol).abs() < 0.01 * vol);
    }
}
