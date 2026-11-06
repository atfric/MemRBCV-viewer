//! Software z-buffer renderer (port of MemRBCV src/render.c, Gouraud shading, two-sided lighting),
//! colour palette, view matrices and a minimal PNG encoder.

/// 32 bit pixels 0x00RRGGBB (same memory layout as a Windows top-down 32 bpp DIB)
pub struct Image {
    pub w: usize,
    pub h: usize,
    pub px: Vec<u32>,
}

impl Image {
    pub fn new(w: usize, h: usize, bg: [f32; 3]) -> Image {
        Image { w, h, px: vec![rgb(bg); w * h] }
    }
    pub fn fill_gradient(&mut self, top: [f32; 3], bottom: [f32; 3]) {
        for y in 0..self.h {
            let t = y as f32 / (self.h.max(2) - 1) as f32;
            let c = rgb([top[0] + t * (bottom[0] - top[0]), top[1] + t * (bottom[1] - top[1]), top[2] + t * (bottom[2] - top[2])]);
            self.px[y * self.w..(y + 1) * self.w].fill(c);
        }
    }
    pub fn rect(&mut self, x0: i64, y0: i64, x1: i64, y1: i64, c: u32) {
        for y in y0.max(0)..y1.min(self.h as i64) {
            for x in x0.max(0)..x1.min(self.w as i64) {
                self.px[y as usize * self.w + x as usize] = c;
            }
        }
    }
}

#[inline]
pub fn rgb(c: [f32; 3]) -> u32 {
    let f = |v: f32| (v.clamp(0.0, 1.0) * 255.0 + 0.5) as u32;
    (f(c[0]) << 16) | (f(c[1]) << 8) | f(c[2])
}

/// view rotation as MemRBCV view_matrix(theta, phi): Rx(phi) %*% Rz(theta); screen = R x (x right, y up, z to viewer)
pub fn view_matrix(theta_deg: f64, phi_deg: f64) -> [[f64; 3]; 3] {
    let (t, p) = (theta_deg.to_radians(), phi_deg.to_radians());
    let rz = [[t.cos(), -t.sin(), 0.0], [t.sin(), t.cos(), 0.0], [0.0, 0.0, 1.0]];
    let rx = [[1.0, 0.0, 0.0], [0.0, p.cos(), -p.sin()], [0.0, p.sin(), p.cos()]];
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                r[i][j] += rx[i][k] * rz[k][j];
            }
        }
    }
    r
}

/// ColorBrewer RdYlBu, reversed (blue = low, red = high), as hcl.colors(n, "RdYlBu", rev = TRUE)
const RDYLBU: [[u8; 3]; 11] = [
    [0x31, 0x36, 0x95],
    [0x45, 0x75, 0xb4],
    [0x74, 0xad, 0xd1],
    [0xab, 0xd9, 0xe9],
    [0xe0, 0xf3, 0xf8],
    [0xff, 0xff, 0xbf],
    [0xfe, 0xe0, 0x90],
    [0xfd, 0xae, 0x61],
    [0xf4, 0x6d, 0x43],
    [0xd7, 0x30, 0x27],
    [0xa5, 0x00, 0x26],
];

pub fn palette(t: f32) -> [f32; 3] {
    let t = if t.is_nan() { 0.5 } else { t.clamp(0.0, 1.0) } * 10.0;
    let i = (t.floor() as usize).min(9);
    let f = t - i as f32;
    let a = RDYLBU[i];
    let b = RDYLBU[i + 1];
    [0, 1, 2].map(|k| (a[k] as f32 + f * (b[k] as f32 - a[k] as f32)) / 255.0)
}

/// 1 % and 99 % quantiles (as draw_shapes)
pub fn zlim(f: &[f32]) -> (f32, f32) {
    let mut v: Vec<f32> = f.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return (0.0, 1.0);
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let q = |p: f32| {
        let h = (v.len() - 1) as f32 * p;
        let lo = h.floor() as usize;
        let hi = (lo + 1).min(v.len() - 1);
        v[lo] + (h - lo as f32) * (v[hi] - v[lo])
    };
    let (a, b) = (q(0.01), q(0.99));
    if (b - a).abs() < 1e-12 { (a - 0.5, b + 0.5) } else { (a, b) }
}

pub struct RenderOpts {
    pub r: [[f64; 3]; 3],
    /// model point shown at the image centre
    pub center: [f64; 3],
    pub scale: f64,
    pub cx: f64,
    pub cy: f64,
    pub light: [f64; 3],
    pub ambient: f64,
    pub specular: f64,
}

impl Default for RenderOpts {
    fn default() -> Self {
        RenderOpts { r: view_matrix(0.0, -60.0), center: [0.0; 3], scale: 1.0, cx: 0.0, cy: 0.0, light: [-0.4, 0.5, 1.0], ambient: 0.36, specular: 0.25 }
    }
}

/// z-buffer rasterisation into img; x, normals, colours per vertex; faces 0-based
pub fn render(img: &mut Image, x: &[[f32; 3]], nrm: &[[f32; 3]], col: &[[f32; 3]], faces: &[[u32; 3]], o: &RenderOpts) {
    let (w, h) = (img.w, img.h);
    let r = &o.r;
    let mut l = o.light;
    let ln = (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt();
    if ln > 0.0 {
        l = [l[0] / ln, l[1] / ln, l[2] / ln];
    }
    let mut hv = [l[0], l[1], l[2] + 1.0];
    let hn = (hv[0] * hv[0] + hv[1] * hv[1] + hv[2] * hv[2]).sqrt();
    hv = [hv[0] / hn, hv[1] / hn, hv[2] / hn];
    let n = x.len();
    let mut sx = vec![0f64; n];
    let mut sy = vec![0f64; n];
    let mut sz = vec![0f64; n];
    let mut cr = vec![[0f32; 3]; n];
    for i in 0..n {
        let q0 = x[i];
        let p = [q0[0] as f64 - o.center[0], q0[1] as f64 - o.center[1], q0[2] as f64 - o.center[2]];
        let px = r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2];
        let py = r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2];
        let pz = r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2];
        sx[i] = 0.5 * w as f64 + o.cx + o.scale * px;
        sy[i] = 0.5 * h as f64 + o.cy - o.scale * py;
        sz[i] = pz;
        let q = nrm[i].map(|v| v as f64);
        let mut qx = r[0][0] * q[0] + r[0][1] * q[1] + r[0][2] * q[2];
        let mut qy = r[1][0] * q[0] + r[1][1] * q[1] + r[1][2] * q[2];
        let mut qz = r[2][0] * q[0] + r[2][1] * q[1] + r[2][2] * q[2];
        let qn = (qx * qx + qy * qy + qz * qz).sqrt();
        if qn > 0.0 {
            qx /= qn;
            qy /= qn;
            qz /= qn;
        }
        if qz < 0.0 {
            qx = -qx;
            qy = -qy;
            qz = -qz;
        }
        let d = (qx * l[0] + qy * l[1] + qz * l[2]).max(0.0);
        let s = qx * hv[0] + qy * hv[1] + qz * hv[2];
        let s = if s > 0.0 { o.specular * s.powi(40) } else { 0.0 };
        let f = o.ambient + (1.0 - o.ambient) * d;
        for c in 0..3 {
            cr[i][c] = ((col[i][c] as f64) * f + s).min(1.0) as f32;
        }
    }
    let mut zb = vec![f64::NEG_INFINITY; w * h];
    for t in faces {
        let (a, b, c) = (t[0] as usize, t[1] as usize, t[2] as usize);
        let (x0, y0, x1, y1, x2, y2) = (sx[a], sy[a], sx[b], sy[b], sx[c], sy[c]);
        let area = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
        if area.abs() < 1e-12 {
            continue;
        }
        let xmin = (x0.min(x1).min(x2).floor() as i64).max(0);
        let xmax = (x0.max(x1).max(x2).ceil() as i64).min(w as i64 - 1);
        let ymin = (y0.min(y1).min(y2).floor() as i64).max(0);
        let ymax = (y0.max(y1).max(y2).ceil() as i64).min(h as i64 - 1);
        if xmin > xmax || ymin > ymax {
            continue;
        }
        let ia = 1.0 / area;
        for py in ymin..=ymax {
            let yc = py as f64 + 0.5;
            for px in xmin..=xmax {
                let xc = px as f64 + 0.5;
                let w0 = ((x1 - xc) * (y2 - yc) - (x2 - xc) * (y1 - yc)) * ia;
                let w1 = ((x2 - xc) * (y0 - yc) - (x0 - xc) * (y2 - yc)) * ia;
                let w2 = 1.0 - w0 - w1;
                if w0 < -1e-9 || w1 < -1e-9 || w2 < -1e-9 {
                    continue;
                }
                let z = w0 * sz[a] + w1 * sz[b] + w2 * sz[c];
                let p = py as usize * w + px as usize;
                if z <= zb[p] {
                    continue;
                }
                zb[p] = z;
                let (fa, fb, fc) = (w0 as f32, w1 as f32, w2 as f32);
                img.px[p] = rgb([0, 1, 2].map(|k| fa * cr[a][k] + fb * cr[b][k] + fc * cr[c][k]));
            }
        }
    }
}

/// vertical colour bar at the right edge; returns (x, y_top, y_bottom) of the bar
pub fn colorbar(img: &mut Image, margin: usize) -> (usize, usize, usize) {
    let bw = (img.w / 40).clamp(8, 18);
    let x0 = img.w.saturating_sub(margin + bw);
    let y0 = img.h / 5;
    let y1 = img.h - img.h / 5;
    for y in y0..y1 {
        let t = 1.0 - (y - y0) as f32 / (y1 - y0).max(1) as f32;
        let c = rgb(palette(t));
        for x in x0..x0 + bw {
            if x < img.w {
                img.px[y * img.w + x] = c;
            }
        }
    }
    (x0, y0, y1)
}

// ------------------------------------------------------------------------------------------------
// PNG

fn crc32(data: &[u8]) -> u32 {
    let mut table = [0u32; 256];
    for (i, t) in table.iter_mut().enumerate() {
        let mut c = i as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xEDB88320 ^ (c >> 1) } else { c >> 1 };
        }
        *t = c;
    }
    let mut c = 0xFFFFFFFFu32;
    for &b in data {
        c = table[((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8);
    }
    c ^ 0xFFFFFFFF
}

pub fn png_bytes(img: &Image) -> Vec<u8> {
    use std::io::Write;
    let mut raw = Vec::with_capacity((img.w * 3 + 1) * img.h);
    for y in 0..img.h {
        raw.push(0u8);
        for x in 0..img.w {
            let p = img.px[y * img.w + x];
            raw.extend_from_slice(&[(p >> 16) as u8, (p >> 8) as u8, p as u8]);
        }
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&raw).unwrap();
    let idat = z.finish().unwrap();
    let mut out = vec![0x89, b'P', b'N', b'G', 0x0D, 0x0A, 0x1A, 0x0A];
    let mut chunk = |ty: &[u8], data: &[u8]| {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut c = ty.to_vec();
        c.extend_from_slice(data);
        out.extend_from_slice(&c);
        out.extend_from_slice(&crc32(&c).to_be_bytes());
    };
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&(img.w as u32).to_be_bytes());
    ihdr.extend_from_slice(&(img.h as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(b"IHDR", &ihdr);
    chunk(b"IDAT", &idat);
    chunk(b"IEND", &[]);
    out
}
