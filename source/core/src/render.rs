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

/// rotation by `deg` about the screen x (axis 0) or y (axis 1) axis, applied after the view rotation r
/// (trackball: the rotation is about the screen axis, whatever the current orientation)
pub fn rotate_screen(r: &[[f64; 3]; 3], axis: usize, deg: f64) -> [[f64; 3]; 3] {
    let (s, c) = deg.to_radians().sin_cos();
    let m = if axis == 0 { [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]] } else { [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]] };
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                o[i][j] += m[i][k] * r[k][j];
            }
        }
    }
    // re-orthonormalise (Gram-Schmidt on the rows) against drift
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let norm = |a: [f64; 3]| {
        let l = dot(&a, &a).sqrt().max(1e-300);
        [a[0] / l, a[1] / l, a[2] / l]
    };
    let r0 = norm(o[0]);
    let d = dot(&o[1], &r0);
    let r1 = norm([o[1][0] - d * r0[0], o[1][1] - d * r0[1], o[1][2] - d * r0[2]]);
    let r2 = [r0[1] * r1[2] - r0[2] * r1[1], r0[2] * r1[0] - r0[0] * r1[2], r0[0] * r1[1] - r0[1] * r1[0]];
    [r0, r1, r2]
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
    /// cross-section: only geometry behind the plane at this screen depth (relative to `center`, model units,
    /// positive towards the viewer) is drawn; the cut-open interior is shaded in `section_color` and the
    /// intersection contour is drawn in `contour_color`
    pub clip: Option<f64>,
    pub section_color: [f32; 3],
    pub contour_color: [f32; 3],
    /// points marked with a dot when visible (spicule tips), model coordinates
    pub markers: Vec<[f32; 3]>,
    /// per marker: true = negative-curvature tip (blue dot); empty or shorter: dark dot
    pub marker_neg: Vec<bool>,
    /// polylines on the surface (spicule tracks), model coordinates, drawn where visible
    pub lines: Vec<Vec<[f32; 3]>>,
    pub line_color: [f32; 3],
    /// colour per polyline (empty or shorter: `line_color`)
    pub line_colors: Vec<[f32; 3]>,
    /// a straight axis (pole to pole, extended): solid where visible, dashed where hidden by the surface (magenta)
    pub axis: Option<[[f32; 3]; 2]>,
    /// a second axis drawn the same way in green (symmetry axis of the SEN reference)
    pub axis2: Option<[[f32; 3]; 2]>,
}

impl Default for RenderOpts {
    fn default() -> Self {
        RenderOpts { r: view_matrix(0.0, -60.0), center: [0.0; 3], scale: 1.0, cx: 0.0, cy: 0.0, light: [-0.4, 0.5, 1.0], ambient: 0.36, specular: 0.25, clip: None, section_color: [0.80, 0.78, 0.74], contour_color: [0.05, 0.05, 0.05], markers: Vec::new(), marker_neg: Vec::new(), lines: Vec::new(), line_color: [0.05, 0.75, 0.15], line_colors: Vec::new(), axis: None, axis2: None }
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
    let mut cs = vec![[0f32; 3]; n];
    let mut back = vec![false; n];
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
        back[i] = qz < 0.0;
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
            cs[i][c] = ((o.section_color[c] as f64) * f).min(1.0) as f32;
        }
    }
    let clip = o.clip;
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
        // inner side of the (outward oriented) surface, visible only through the cut
        let inner = clip.is_some() && (back[a] as u8 + back[b] as u8 + back[c] as u8) >= 2;
        if let Some(cz) = clip {
            if sz[a] > cz && sz[b] > cz && sz[c] > cz {
                continue;
            }
        }
        let ccol = if inner { &cs } else { &cr };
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
                if let Some(cz) = clip {
                    if z > cz {
                        continue;
                    }
                }
                let p = py as usize * w + px as usize;
                if z <= zb[p] {
                    continue;
                }
                zb[p] = z;
                let (fa, fb, fc) = (w0 as f32, w1 as f32, w2 as f32);
                img.px[p] = rgb([0, 1, 2].map(|k| fa * ccol[a][k] + fb * ccol[b][k] + fc * ccol[c][k]));
            }
        }
    }
    // polylines on the surface (visible parts only), 2 px wide
    if !o.lines.is_empty() {
        let zr = sz.iter().fold(0.0f64, |m, &z| m.max(z.abs()));
        let tol = 0.03 * zr.max(1e-9);
        let lc0 = rgb(o.line_color);
        let proj = |q: &[f32; 3]| {
            let p = [q[0] as f64 - o.center[0], q[1] as f64 - o.center[1], q[2] as f64 - o.center[2]];
            (
                0.5 * w as f64 + o.cx + o.scale * (r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2]),
                0.5 * h as f64 + o.cy - o.scale * (r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2]),
                r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
            )
        };
        for (li, pl) in o.lines.iter().enumerate() {
            let lc = o.line_colors.get(li).map_or(lc0, |c| rgb(*c));
            for s in pl.windows(2) {
                let (a, b) = (proj(&s[0]), proj(&s[1]));
                let m = ((b.0 - a.0).abs().max((b.1 - a.1).abs()).ceil() as usize).clamp(1, 4096);
                for i in 0..=m {
                    let t = i as f64 / m as f64;
                    let (x, y, z) = (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1), a.2 + t * (b.2 - a.2));
                    if clip.map_or(false, |cz| z > cz) {
                        continue;
                    }
                    let (ix, iy) = (x.round() as i64, y.round() as i64);
                    if ix < 0 || iy < 0 || ix as usize >= w || iy as usize >= h || z < zb[iy as usize * w + ix as usize] - tol {
                        continue;
                    }
                    for (dx, dy) in [(0i64, 0i64), (1, 0), (0, 1), (1, 1)] {
                        let (xx, yy) = (ix + dx, iy + dy);
                        if xx >= 0 && yy >= 0 && (xx as usize) < w && (yy as usize) < h {
                            img.px[yy as usize * w + xx as usize] = lc;
                        }
                    }
                }
            }
        }
    }
    // axis: 3 px solid where visible, 1 px dashed where behind / inside the surface
    for (ax, acol) in [(o.axis, [0.85f32, 0.10, 0.85]), (o.axis2, [0.05f32, 0.65, 0.15])] {
        let Some([p0, p1]) = ax else { continue };
        let zr = sz.iter().fold(0.0f64, |m, &z| m.max(z.abs()));
        let tol = 0.01 * zr.max(1e-9);
        let col = rgb(acol);
        let proj = |q: &[f32; 3]| {
            let p = [q[0] as f64 - o.center[0], q[1] as f64 - o.center[1], q[2] as f64 - o.center[2]];
            (
                0.5 * w as f64 + o.cx + o.scale * (r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2]),
                0.5 * h as f64 + o.cy - o.scale * (r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2]),
                r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2],
            )
        };
        let (a, b) = (proj(&p0), proj(&p1));
        let m = ((b.0 - a.0).abs().max((b.1 - a.1).abs()).ceil() as usize).clamp(1, 8192);
        for i in 0..=m {
            let t = i as f64 / m as f64;
            let (x, y, z) = (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1), a.2 + t * (b.2 - a.2));
            let (ix, iy) = (x.round() as i64, y.round() as i64);
            if ix < 0 || iy < 0 || ix as usize >= w || iy as usize >= h {
                continue;
            }
            let cut = clip.map_or(false, |cz| z > cz);
            let visible = !cut && z >= zb[iy as usize * w + ix as usize] - tol;
            if visible {
                for dy in -1i64..=1 {
                    for dx in -1i64..=1 {
                        let (xx, yy) = (ix + dx, iy + dy);
                        if xx >= 0 && yy >= 0 && (xx as usize) < w && (yy as usize) < h {
                            img.px[yy as usize * w + xx as usize] = col;
                        }
                    }
                }
            } else if (i / 5) % 2 == 0 {
                img.px[iy as usize * w + ix as usize] = col;
            }
        }
    }
    // markers (visible = not behind the surface, not cut away)
    if !o.markers.is_empty() {
        let zr = sz.iter().fold(0.0f64, |m, &z| m.max(z.abs()));
        let tol = 0.04 * zr.max(1e-9);
        let rr = ((w.min(h) as f64) / 140.0).clamp(2.5, 7.0);
        for (qi, q) in o.markers.iter().enumerate() {
            let fill = if o.marker_neg.get(qi).copied().unwrap_or(false) { 0x002050E0 } else { 0x00101010 };
            let p = [q[0] as f64 - o.center[0], q[1] as f64 - o.center[1], q[2] as f64 - o.center[2]];
            let mx = 0.5 * w as f64 + o.cx + o.scale * (r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2]);
            let my = 0.5 * h as f64 + o.cy - o.scale * (r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2]);
            let mz = r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2];
            if clip.map_or(false, |cz| mz > cz) {
                continue;
            }
            let (ix, iy) = (mx.round() as i64, my.round() as i64);
            if ix < 0 || iy < 0 || ix as usize >= w || iy as usize >= h || mz < zb[iy as usize * w + ix as usize] - tol {
                continue;
            }
            let ri = rr.ceil() as i64 + 1;
            for dy in -ri..=ri {
                for dx in -ri..=ri {
                    let d = ((dx * dx + dy * dy) as f64).sqrt();
                    let (xx, yy) = (ix + dx, iy + dy);
                    if xx < 0 || yy < 0 || xx as usize >= w || yy as usize >= h {
                        continue;
                    }
                    let px = yy as usize * w + xx as usize;
                    if d <= rr - 1.0 {
                        img.px[px] = fill;
                    } else if d <= rr + 0.6 {
                        img.px[px] = 0x00FFFFFF;
                    }
                }
            }
        }
    }
    // intersection contour of the surface with the section plane
    if let Some(cz) = clip {
        let lc = rgb(o.contour_color);
        let thick = (w.min(h) / 400).clamp(1, 3) as i64;
        for t in faces {
            let v = [t[0] as usize, t[1] as usize, t[2] as usize];
            let d = v.map(|i| sz[i] - cz);
            let mut pts: Vec<(f64, f64)> = Vec::with_capacity(2);
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                if (d[i] < 0.0) != (d[j] < 0.0) {
                    let u = d[i] / (d[i] - d[j]);
                    pts.push((sx[v[i]] + u * (sx[v[j]] - sx[v[i]]), sy[v[i]] + u * (sy[v[j]] - sy[v[i]])));
                }
            }
            if pts.len() == 2 {
                draw_line(img, pts[0], pts[1], lc, thick);
            }
        }
    }
}

fn draw_line(img: &mut Image, a: (f64, f64), b: (f64, f64), c: u32, thick: i64) {
    let n = ((b.0 - a.0).abs().max((b.1 - a.1).abs()).ceil() as i64).max(1);
    for k in 0..=n {
        let t = k as f64 / n as f64;
        let (x, y) = ((a.0 + t * (b.0 - a.0)) as i64, (a.1 + t * (b.1 - a.1)) as i64);
        for dy in 0..thick {
            for dx in 0..thick {
                let (xx, yy) = (x + dx - thick / 2, y + dy - thick / 2);
                if xx >= 0 && yy >= 0 && (xx as usize) < img.w && (yy as usize) < img.h {
                    img.px[yy as usize * img.w + xx as usize] = c;
                }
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
    png_encode(img, None)
}

/// PNG with alpha: pixels equal to `transparent` become fully transparent (thumbnails)
pub fn png_bytes_alpha(img: &Image, transparent: u32) -> Vec<u8> {
    png_encode(img, Some(transparent))
}

fn png_encode(img: &Image, transparent: Option<u32>) -> Vec<u8> {
    use std::io::Write;
    let bpp = if transparent.is_some() { 4 } else { 3 };
    let mut raw = Vec::with_capacity((img.w * bpp + 1) * img.h);
    for y in 0..img.h {
        raw.push(0u8);
        for x in 0..img.w {
            let p = img.px[y * img.w + x];
            raw.extend_from_slice(&[(p >> 16) as u8, (p >> 8) as u8, p as u8]);
            if let Some(t) = transparent {
                raw.push(if p == t { 0 } else { 255 });
            }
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
    ihdr.extend_from_slice(&[8, if bpp == 4 { 6 } else { 2 }, 0, 0, 0]);
    chunk(b"IHDR", &ihdr);
    chunk(b"IDAT", &idat);
    chunk(b"IEND", &[]);
    out
}
