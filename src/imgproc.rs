//! Image loading and the small set of filters the pipeline needs, written to give OpenCV's numbers
//! (border reflect-101, OpenCV Gaussian kernel sizes, fixed-point bilinear remap).

use image::RgbImage;
use rayon::prelude::*;
use std::path::Path;

/// Single-channel float image, row-major.
#[derive(Clone)]
pub struct GrayF {
    pub w: usize,
    pub h: usize,
    pub d: Vec<f32>,
}

impl GrayF {
    pub fn new(w: usize, h: usize) -> GrayF {
        GrayF { w, h, d: vec![0.0; w * h] }
    }
    pub fn from_u8(w: usize, h: usize, d: &[u8]) -> GrayF {
        GrayF { w, h, d: d.iter().map(|&v| v as f32).collect() }
    }
}

/// RGB frame, flipped left to right when `mirror` is set.
pub fn load_rgb_m(path: &Path, mirror: bool) -> Result<RgbImage, String> {
    let mut im = load_rgb(path)?;
    if mirror {
        image::imageops::flip_horizontal_in_place(&mut im);
    }
    Ok(im)
}

/// Gray frame, flipped left to right when `mirror` is set.
pub fn load_gray_m(path: &Path, mirror: bool) -> Result<(usize, usize, Vec<u8>), String> {
    let (w, h, mut g) = load_gray(path)?;
    if mirror {
        g.par_chunks_mut(w).for_each(|row| row.reverse());
    }
    Ok((w, h, g))
}

pub fn load_rgb(path: &Path) -> Result<RgbImage, String> {
    if is_fits(path) {
        return read_fits(path);
    }
    image::open(path).map(|i| i.to_rgb8()).map_err(|e| format!("{}: {e}", path.display()))
}

pub fn is_fits(path: &Path) -> bool {
    matches!(path.extension().and_then(|e| e.to_str()).map(|e| e.to_ascii_lowercase()).as_deref(), Some("fits") | Some("fit") | Some("fts"))
}

/// FITS primary image (BITPIX 8, 16, 32, -32 or -64; one plane, or three planes as RGB), stretched to 8 bits
/// between the 0.1 and 99.95 percentiles. FITS stores the bottom row first; rows are turned to the usual order.
pub fn read_fits(path: &Path) -> Result<RgbImage, String> {
    let e = |m: &str| format!("{}: {m}", path.display());
    let bytes = std::fs::read(path).map_err(|x| e(&x.to_string()))?;
    let h = crate::metadata::fits_header(path).ok_or_else(|| e("not a FITS file"))?;
    let get = |k: &str| h.iter().find(|c| c.0 == k).and_then(|c| c.1.parse::<f64>().ok());
    let bitpix = get("BITPIX").ok_or_else(|| e("no BITPIX"))? as i32;
    let (w, hh) = (get("NAXIS1").ok_or_else(|| e("no NAXIS1"))? as usize, get("NAXIS2").ok_or_else(|| e("no NAXIS2"))? as usize);
    let planes = if get("NAXIS").unwrap_or(2.0) >= 3.0 { get("NAXIS3").unwrap_or(1.0) as usize } else { 1 };
    let (bzero, bscale) = (get("BZERO").unwrap_or(0.0), get("BSCALE").unwrap_or(1.0));
    // header length: blocks of 2880 bytes up to the END card
    let mut start = 0;
    while start + 2880 <= bytes.len() {
        let blk = &bytes[start..start + 2880];
        start += 2880;
        if blk.chunks(80).any(|c| c.starts_with(b"END ") || c == b"END") {
            break;
        }
    }
    let bpp = (bitpix.unsigned_abs() / 8) as usize;
    let n = w * hh * planes.min(3);
    if bytes.len() < start + n * bpp {
        return Err(e("the data are shorter than the header says"));
    }
    let val = |i: usize| -> f64 {
        let b = &bytes[start + i * bpp..start + (i + 1) * bpp];
        let raw = match bitpix {
            8 => b[0] as f64,
            16 => i16::from_be_bytes([b[0], b[1]]) as f64,
            32 => i32::from_be_bytes([b[0], b[1], b[2], b[3]]) as f64,
            -32 => f32::from_be_bytes([b[0], b[1], b[2], b[3]]) as f64,
            -64 => f64::from_be_bytes(b.try_into().unwrap()),
            _ => f64::NAN,
        };
        bzero + bscale * raw
    };
    let v: Vec<f64> = (0..n).map(val).collect();
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).step_by(7).collect();
    if s.is_empty() {
        return Err(e("no finite pixel values"));
    }
    s.sort_by(f64::total_cmp);
    let (lo, hi) = (s[(s.len() - 1) * 1 / 1000], s[(s.len() - 1) * 9995 / 10000]);
    let sc = |x: f64| (((x - lo) / (hi - lo).max(1e-12)) * 255.0).clamp(0.0, 255.0) as u8;
    let mut img = RgbImage::new(w as u32, hh as u32);
    for y in 0..hh {
        for x in 0..w {
            let i = y * w + x;
            let px = if planes >= 3 { [sc(v[i]), sc(v[i + w * hh]), sc(v[i + 2 * w * hh])] } else { [sc(v[i]); 3] };
            img.put_pixel(x as u32, (hh - 1 - y) as u32, image::Rgb(px));
        }
    }
    Ok(img)
}

fn png_gamma(bytes: &[u8]) -> Option<u32> {
    if bytes.len() < 8 || &bytes[..8] != b"\x89PNG\r\n\x1a\n" {
        return None;
    }
    let mut i = 8;
    while i + 8 <= bytes.len() {
        let n = u32::from_be_bytes(bytes[i..i + 4].try_into().ok()?) as usize;
        let t = &bytes[i + 4..i + 8];
        if t == b"gAMA" && i + 12 <= bytes.len() {
            return Some(u32::from_be_bytes(bytes[i + 8..i + 12].try_into().ok()?));
        }
        if t == b"IDAT" || t == b"IEND" {
            return None;
        }
        i += 12 + n;
    }
    None
}

/// libpng 8-bit gamma table: floor(255 (i/255)^(g 1e-5) + 0.5), ends kept.
fn png_table(g: f64) -> [u8; 256] {
    let mut t = [0u8; 256];
    for (i, v) in t.iter_mut().enumerate() {
        *v = if i == 0 || i == 255 { i as u8 } else { (255.0 * (i as f64 / 255.0).powf(g * 1e-5) + 0.5).floor() as u8 };
    }
    t
}

/// Grayscale image as OpenCV's imread(..., IMREAD_GRAYSCALE) gives it. For colour PNG files OpenCV asks libpng for
/// rgb_to_gray with weights 0.299 / 0.587; libpng then works in linear light when the file has a gAMA chunk.
pub fn load_gray(path: &Path) -> Result<(usize, usize, Vec<u8>), String> {
    if is_fits(path) {
        let im = read_fits(path)?;
        let (w, h) = (im.width() as usize, im.height() as usize);
        return Ok((w, h, im.as_raw().chunks(3).map(|p| ((9797 * p[0] as u32 + 19234 * p[1] as u32 + 3737 * p[2] as u32 + 16384) >> 15) as u8).collect()));
    }
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let img = image::load_from_memory(&bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    let (w, h) = (img.width() as usize, img.height() as usize);
    if !img.color().has_color() {
        return Ok((w, h, img.to_luma8().into_raw()));
    }
    let rgb = img.to_rgb8();
    let (rc, gc, bc) = (9797u32, 19234u32, 3737u32);
    let tabs = png_gamma(&bytes).map(|g| (png_table((1e10 / g as f64 + 0.5).floor()), png_table(g as f64)));
    let out = rgb
        .as_raw()
        .par_chunks_exact(3)
        .map(|p| {
            let (r, g, b) = (p[0], p[1], p[2]);
            match &tabs {
                Some(_) if r == g && r == b => r,
                Some((to1, from1)) => {
                    from1[((rc * to1[r as usize] as u32 + gc * to1[g as usize] as u32 + bc * to1[b as usize] as u32 + 16384) >> 15) as usize]
                }
                None => ((rc * r as u32 + gc * g as u32 + bc * b as u32 + 16384) >> 15) as u8,
            }
        })
        .collect();
    Ok((w, h, out))
}

/// Reflect-101 index (OpenCV's default border).
#[inline]
fn refl(i: isize, n: usize) -> usize {
    let n = n as isize;
    if n == 1 {
        return 0;
    }
    let mut i = i;
    loop {
        if i < 0 {
            i = -i;
        } else if i >= n {
            i = 2 * n - 2 - i;
        } else {
            return i as usize;
        }
    }
}

/// OpenCV getGaussianKernel for float images.
pub fn gauss_kernel(ksize: usize, sigma: f64) -> Vec<f32> {
    if ksize == 3 && sigma <= 0.0 {
        return vec![0.25, 0.5, 0.25];
    }
    let s = if sigma > 0.0 { sigma } else { ((ksize as f64 - 1.0) * 0.5 - 1.0) * 0.3 + 0.8 };
    let c = (ksize as f64 - 1.0) / 2.0;
    let k: Vec<f64> = (0..ksize).map(|i| (-0.5 * (i as f64 - c).powi(2) / (s * s)).exp()).collect();
    let sum: f64 = k.iter().sum();
    k.iter().map(|v| (v / sum) as f32).collect()
}

/// OpenCV GaussianBlur(src, (0, 0), sigma) on a float image: ksize = round(8 sigma + 1) | 1.
pub fn gaussian(src: &GrayF, sigma: f64) -> GrayF {
    let ks = ((sigma * 8.0 + 1.0).round() as usize) | 1;
    sep_filter(src, &gauss_kernel(ks, sigma), &gauss_kernel(ks, sigma))
}

/// Separable filter, x kernel then y kernel, reflect-101 borders.
pub fn sep_filter(src: &GrayF, kx: &[f32], ky: &[f32]) -> GrayF {
    let (w, h) = (src.w, src.h);
    let (rx, ry) = ((kx.len() / 2) as isize, (ky.len() / 2) as isize);
    let mut tmp = vec![0f32; w * h];
    tmp.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let s = &src.d[y * w..(y + 1) * w];
        for (x, o) in row.iter_mut().enumerate() {
            let mut a = 0f32;
            for (j, k) in kx.iter().enumerate() {
                a += k * s[refl(x as isize + j as isize - rx, w)];
            }
            *o = a;
        }
    });
    let mut out = vec![0f32; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let rows: Vec<usize> = (0..ky.len()).map(|j| refl(y as isize + j as isize - ry, h)).collect();
        for (x, o) in row.iter_mut().enumerate() {
            let mut a = 0f32;
            for (k, &r) in ky.iter().zip(&rows) {
                a += k * tmp[r * w + x];
            }
            *o = a;
        }
    });
    GrayF { w, h, d: out }
}

/// OpenCV Sobel, ksize 3: (d/dx, d/dy).
pub fn sobel(src: &GrayF) -> (GrayF, GrayF) {
    (sep_filter(src, &[-1.0, 0.0, 1.0], &[1.0, 2.0, 1.0]), sep_filter(src, &[1.0, 2.0, 1.0], &[-1.0, 0.0, 1.0]))
}

/// 8-connected components of a mask: (area, centroid x, centroid y) for each, in OpenCV's label order
/// (the order in which a scan of 2 x 2 blocks, two rows at a time, first meets each component).
pub fn components(mask: &[bool], w: usize, h: usize) -> Vec<(usize, f64, f64)> {
    let mut seen = vec![false; w * h];
    let mut out: Vec<((usize, usize), (usize, f64, f64))> = vec![];
    let mut stack = vec![];
    for start in 0..w * h {
        if !mask[start] || seen[start] {
            continue;
        }
        seen[start] = true;
        stack.push(start);
        let (mut n, mut sx, mut sy) = (0usize, 0f64, 0f64);
        let mut key = (usize::MAX, usize::MAX);
        while let Some(i) = stack.pop() {
            let (x, y) = (i % w, i / w);
            key = key.min((y / 2, x / 2));
            n += 1;
            sx += x as f64;
            sy += y as f64;
            for dy in -1isize..=1 {
                for dx in -1isize..=1 {
                    let (nx, ny) = (x as isize + dx, y as isize + dy);
                    if nx < 0 || ny < 0 || nx >= w as isize || ny >= h as isize {
                        continue;
                    }
                    let j = ny as usize * w + nx as usize;
                    if mask[j] && !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        out.push((key, (n, sx / n as f64, sy / n as f64)));
    }
    out.sort_by_key(|c| c.0);
    out.into_iter().map(|c| c.1).collect()
}

/// OpenCV remap, INTER_LINEAR, BORDER_CONSTANT 0, on 8-bit data with `ch` channels: coordinates rounded to 1/32 px,
/// integer weights summing to 32768. `map` gives the source (x, y) of each output pixel, or None for black.
pub fn remap<F: Fn(usize, usize) -> Option<(f64, f64)> + Sync>(src: &[u8], sw: usize, sh: usize, ch: usize, ow: usize, oh: usize, map: F) -> Vec<u8> {
    let mut out = vec![0u8; ow * oh * ch];
    out.par_chunks_mut(ow * ch).enumerate().for_each(|(y, row)| {
        for x in 0..ow {
            let Some((mx, my)) = map(x, y) else { continue };
            if !mx.is_finite() || !my.is_finite() || mx.abs() > 1e7 || my.abs() > 1e7 {
                continue;
            }
            let (fx, fy) = ((mx * 32.0).round() as i64, (my * 32.0).round() as i64);
            let (ix, iy, ax, ay) = (fx >> 5, fy >> 5, fx & 31, fy & 31);
            let w = [(32 - ax) * (32 - ay) * 32, ax * (32 - ay) * 32, (32 - ax) * ay * 32, ax * ay * 32];
            let px = |xx: i64, yy: i64, c: usize| -> i64 {
                if xx < 0 || yy < 0 || xx >= sw as i64 || yy >= sh as i64 { 0 } else { src[(yy as usize * sw + xx as usize) * ch + c] as i64 }
            };
            for c in 0..ch {
                let v = w[0] * px(ix, iy, c) + w[1] * px(ix + 1, iy, c) + w[2] * px(ix, iy + 1, c) + w[3] * px(ix + 1, iy + 1, c);
                row[x * ch + c] = ((v + (1 << 14)) >> 15).clamp(0, 255) as u8;
            }
        }
    });
    out
}

/// numpy.percentile with linear interpolation.
pub fn percentile(v: &[f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    let p = q / 100.0 * (s.len() - 1) as f64;
    let (i, f) = (p.floor() as usize, p - p.floor());
    if i + 1 < s.len() { s[i] + (s[i + 1] - s[i]) * f } else { s[i] }
}

/// numpy.histogram of values clipped to [lo, hi] with n equal bins.
pub fn histogram(v: &[f64], n: usize, lo: f64, hi: f64) -> Vec<usize> {
    let mut h = vec![0; n];
    for &x in v {
        let x = x.clamp(lo, hi);
        let i = (((x - lo) / (hi - lo)) * n as f64) as usize;
        h[i.min(n - 1)] += 1;
    }
    h
}

/// Anti-aliased line of a given width on an 8-bit image with `ch` channels, blended over what is there.
#[allow(clippy::too_many_arguments)]
pub fn line(img: &mut [u8], w: usize, h: usize, ch: usize, p: (f64, f64), q: (f64, f64), col: &[u8], width: f64) {
    let r = width / 2.0;
    let (x0, x1) = ((p.0.min(q.0) - r - 1.0).floor().max(0.0) as isize, (p.0.max(q.0) + r + 1.0).ceil().min(w as f64 - 1.0) as isize);
    let (y0, y1) = ((p.1.min(q.1) - r - 1.0).floor().max(0.0) as isize, (p.1.max(q.1) + r + 1.0).ceil().min(h as f64 - 1.0) as isize);
    let (dx, dy) = (q.0 - p.0, q.1 - p.1);
    let l2 = dx * dx + dy * dy;
    for y in y0..=y1 {
        for x in x0..=x1 {
            let (px, py) = (x as f64 - p.0, y as f64 - p.1);
            let t = if l2 > 0.0 { ((px * dx + py * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let d = (px - t * dx).hypot(py - t * dy);
            let a = (r + 0.5 - d).clamp(0.0, 1.0);
            if a <= 0.0 {
                continue;
            }
            let i = (y as usize * w + x as usize) * ch;
            for c in 0..ch {
                img[i + c] = (img[i + c] as f64 * (1.0 - a) + col[c] as f64 * a).round() as u8;
            }
        }
    }
}

/// Polyline that breaks where a point is missing or where two points jump more than `max_jump` px (a wrap).
#[allow(clippy::too_many_arguments)]
pub fn polyline(img: &mut [u8], w: usize, h: usize, ch: usize, pts: &[Option<(f64, f64)>], col: &[u8], width: f64, max_jump: f64) {
    for pair in pts.windows(2) {
        if let (Some(a), Some(b)) = (pair[0], pair[1]) {
            if (a.0 - b.0).abs() < max_jump && (a.1 - b.1).abs() < max_jump {
                line(img, w, h, ch, a, b, col, width);
            }
        }
    }
}

/// Box-average downscale of an RGB image by an integer factor.
pub fn shrink(img: &RgbImage, f: usize) -> RgbImage {
    if f <= 1 {
        return img.clone();
    }
    let (w, h) = (img.width() as usize / f, img.height() as usize / f);
    let src = img.as_raw();
    let sw = img.width() as usize;
    let mut out = vec![0u8; w * h * 3];
    out.par_chunks_mut(w * 3).enumerate().for_each(|(y, row)| {
        for x in 0..w {
            for c in 0..3 {
                let mut s = 0u32;
                for yy in y * f..(y + 1) * f {
                    for xx in x * f..(x + 1) * f {
                        s += src[(yy * sw + xx) * 3 + c] as u32;
                    }
                }
                row[x * 3 + c] = (s / (f * f) as u32) as u8;
            }
        }
    });
    RgbImage::from_raw(w as u32, h as u32, out).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opencv_kernels() {
        let k = gauss_kernel(9, 1.0);
        assert!((k.iter().sum::<f32>() - 1.0).abs() < 1e-6);
        assert!((k[4] - 0.39894).abs() < 1e-3);
        assert_eq!(refl(-1, 10), 1);
        assert_eq!(refl(10, 10), 8);
    }

    #[test]
    fn components_and_percentile() {
        let mut m = vec![false; 25];
        for i in [0, 1, 6, 18, 24] {
            m[i] = true;
        }
        let c = components(&m, 5, 5);
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].0, 3);
        assert!((percentile(&[1.0, 2.0, 3.0, 4.0], 60.0) - 2.8).abs() < 1e-12);
    }
}

/// Median of the 3 x 3 neighbourhood of pixel (x, y) (edges clamped).
pub fn median3_at(g: &[u8], w: usize, h: usize, x: usize, y: usize) -> u8 {
    let mut v = [0u8; 9];
    let mut n = 0;
    for dy in -1i64..=1 {
        for dx in -1i64..=1 {
            let xx = (x as i64 + dx).clamp(0, w as i64 - 1) as usize;
            let yy = (y as i64 + dy).clamp(0, h as i64 - 1) as usize;
            v[n] = g[yy * w + xx];
            n += 1;
        }
    }
    v.sort_unstable();
    v[4]
}

/// 3 x 3 median filter (hot pixels and single-pixel noise out before dots are found; Kapali et al., 2025, Sec. 4.2.1).
pub fn median3(g: &[u8], w: usize, h: usize) -> Vec<u8> {
    use rayon::prelude::*;
    (0..w * h).into_par_iter().map(|i| median3_at(g, w, h, i % w, i / w)).collect()
}

#[cfg(test)]
mod median_tests {
    #[test]
    fn median_removes_a_hot_pixel_keeps_a_star() {
        let (w, h) = (9, 9);
        let mut g = vec![10u8; w * h];
        g[2 * w + 2] = 250; // hot pixel
        for (x, y) in [(5, 5), (6, 5), (5, 6), (6, 6), (4, 5), (5, 4)] {
            g[y * w + x] = 200; // a star of several pixels
        }
        let m = super::median3(&g, w, h);
        assert_eq!(m[2 * w + 2], 10);
        assert_eq!(m[5 * w + 5], 200);
    }
}
