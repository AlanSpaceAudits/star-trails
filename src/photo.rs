//! Single stacked trail photo: the pole from the direction of the streaks (structure tensor), no tracking.

use crate::camera::{add, axis, cross, dot, normalize, scale, Cam, Equirect, Fisheye, V3};
use crate::imgproc::{percentile, GrayF};
use crate::lm;
use crate::slope::structure;
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::PI;

#[derive(Clone, Debug, Serialize)]
pub struct PhotoFit {
    pub cam: Cam,
    pub s: V3,
    pub u: f64,
    pub w: f64,
    pub points: usize,
    pub lens_from: String,
    pub cost: f64,
    #[serde(skip)]
    pub resid_deg: Vec<f64>,
    pub median_deg: f64,
    pub p90_deg: f64,
}

/// Image circle of a fisheye frame from the outermost lit pixel of each row and column (Kasa circle fit).
/// None when the frame has no clean black surround.
pub fn image_circle(gray: &[u8], w: usize, h: usize) -> Option<(f64, f64, f64)> {
    let lit = |x: usize, y: usize| gray[y * w + x] > 8;
    let mut pts = vec![];
    for y in 0..h {
        if let (Some(a), Some(b)) = ((0..w).find(|&x| lit(x, y)), (0..w).rev().find(|&x| lit(x, y))) {
            if a > 0 { pts.push((a as f64, y as f64)); }
            if b + 1 < w { pts.push((b as f64, y as f64)); }
        }
    }
    for x in 0..w {
        if let (Some(a), Some(b)) = ((0..h).find(|&y| lit(x, y)), (0..h).rev().find(|&y| lit(x, y))) {
            if a > 0 { pts.push((x as f64, a as f64)); }
            if b + 1 < h { pts.push((x as f64, b as f64)); }
        }
    }
    let kasa = |p: &[(f64, f64)]| -> Option<(f64, f64, f64)> {
        let a: Vec<Vec<f64>> = p.iter().map(|q| vec![q.0, q.1, 1.0]).collect();
        let b: Vec<f64> = p.iter().map(|q| q.0 * q.0 + q.1 * q.1).collect();
        let s = lm::lstsq(a, b)?;
        let (cx, cy) = (s[0] / 2.0, s[1] / 2.0);
        Some((cx, cy, (s[2] + cx * cx + cy * cy).sqrt()))
    };
    if pts.len() < 200 {
        return None;
    }
    let mut c = kasa(&pts)?;
    for _ in 0..3 {
        let keep: Vec<_> = pts.iter().copied().filter(|p| ((p.0 - c.0).hypot(p.1 - c.1) - c.2).abs() < 3.0).collect();
        if keep.len() < pts.len() / 2 {
            return None;
        }
        c = kasa(&keep)?;
        pts = keep;
    }
    let rms = (pts.iter().map(|p| ((p.0 - c.0).hypot(p.1 - c.1) - c.2).powi(2)).sum::<f64>() / pts.len() as f64).sqrt();
    (rms < 1.5 && c.2 > 0.25 * w.min(h) as f64).then_some(c)
}

/// Predicted streak direction in the image (radians) at pixel (x, y) for a turn about s.
fn predicted(cam: &Cam, s: V3, x: f64, y: f64, wrap: f64) -> Option<f64> {
    let v = cam.ray(x, y);
    let t = cross(s, v);
    let n = dot(t, t).sqrt();
    if n < 1e-6 {
        return None;
    }
    let v2 = normalize(add(v, scale(t, 1e-3 / n)));
    let (x2, y2) = match cam {
        Cam::Fisheye(f) => { let p = f.pix(v2); (p.0, p.1) }
        Cam::Equirect(e) => e.pix(v2),
    };
    let mut dx = x2 - x;
    if wrap > 0.0 {
        dx = (dx + wrap / 2.0).rem_euclid(wrap) - wrap / 2.0;
    }
    Some((y2 - y).atan2(dx))
}

/// Fit of the pole to the streak directions. Fisheye lens: `center` (pixels) and `fov_deg` (field across the shorter side of
/// the frame) when the user gives them; otherwise the detected image circle (taken as 180 deg) or the frame centre.
pub fn fit(gray: &[u8], w: usize, h: usize, equirect: bool, center: Option<(f64, f64)>, fov_deg: Option<f64>) -> Result<PhotoFit, String> {
    // structure tensor on a copy no larger than 1600 px
    let f = w.max(h).div_ceil(1600).max(1);
    let (sw, sh) = (w / f, h / f);
    let mut small = GrayF::new(sw, sh);
    for y in 0..sh {
        for x in 0..sw {
            let mut a = 0f32;
            for yy in y * f..(y + 1) * f {
                for xx in x * f..(x + 1) * f {
                    a += gray[yy * w + xx] as f32;
                }
            }
            small.d[y * sw + x] = a / (f * f) as f32;
        }
    }
    let (ang, coh, tr) = structure(&small, 5.0);
    let t60 = percentile(&tr, 60.0);
    let (cam, lim, lens_from) = if equirect {
        (Cam::Equirect(Equirect { w, h }), PI, "360 frame".to_string())
    } else {
        let circle = image_circle(gray, w, h);
        let half_side = w.min(h) as f64 / 2.0;
        let (cx, cy, c_from) = match (center, circle) {
            (Some(c), _) => (c.0, c.1, "centre given".to_string()),
            (None, Some((x, y, _))) => (x, y, format!("centre of the image circle ({x:.1}, {y:.1})")),
            (None, None) => (w as f64 / 2.0, h as f64 / 2.0, "centre of the frame".to_string()),
        };
        let (k, k_from) = match (fov_deg, circle) {
            (Some(f), _) => (half_side / (f.to_radians() / 2.0), format!("field {f} deg across the frame given")),
            (None, Some((_, _, r))) => (r / (PI / 2.0), format!("image circle radius {r:.1} px taken as 90 deg")),
            (None, None) => (half_side / (PI / 2.0), "no image circle found: 180 deg across the frame".to_string()),
        };
        let l = (cx, cy, k);
        let from = format!("{c_from}; {k_from}");
        let half = (w as f64).hypot(h as f64) / 2.0 / k;
        (Cam::Fisheye(Fisheye { cx: l.0, cy: l.1, k: l.2 }), half.min(PI / 2.0 * 1.02), from)
    };
    let mut idx: Vec<usize> = (0..sw * sh)
        .filter(|&i| coh[i] > 0.6 && tr[i] > t60)
        .filter(|&i| {
            let (x, y) = (((i % sw) as f64 + 0.5) * f as f64 - 0.5, ((i / sw) as f64 + 0.5) * f as f64 - 0.5);
            match cam {
                Cam::Fisheye(l) => (x - l.cx).hypot(y - l.cy) / l.k < lim * 0.98,
                Cam::Equirect(_) => true,
            }
        })
        .collect();
    if idx.len() < 50 {
        return Err("too few clear streaks in the photo to fit a pole".into());
    }
    if idx.len() > 20000 {
        let step = idx.len() as f64 / 20000.0;
        idx = (0..20000).map(|k| idx[(k as f64 * step) as usize]).collect();
    }
    let pts: Vec<(f64, f64, f64)> = idx
        .iter()
        .map(|&i| (((i % sw) as f64 + 0.5) * f as f64 - 0.5, ((i / sw) as f64 + 0.5) * f as f64 - 0.5, ang[i]))
        .collect();
    let wrap = if equirect { w as f64 } else { 0.0 };
    let res = |q: &[f64]| -> Vec<f64> {
        let s = axis(q[0], q[1]);
        pts.iter().map(|&(x, y, m)| predicted(&cam, s, x, y, wrap).map_or(0.0, |p| (m - p).sin())).collect()
    };
    let opts = lm::Opts { soft_l1: Some(0.1), jac_scale: false };
    let mut starts = vec![];
    for u0 in [10.0f64, 30.0, 50.0, 70.0, 90.0] {
        for w0 in 0..8 {
            starts.push(vec![u0.to_radians(), (w0 as f64 * 45.0).to_radians()]);
        }
    }
    let (cost, r) = starts
        .par_iter()
        .map(|x0| {
            let r = lm::solve_opts(res, x0, opts);
            (lm::robust_cost(&r.fun, &opts), r)
        })
        .filter(|(c, _)| c.is_finite())
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("the photo fit did not converge")?;
    let e: Vec<f64> = r.fun.iter().map(|v| v.clamp(-1.0, 1.0).asin().abs().to_degrees()).collect();
    Ok(PhotoFit {
        cam,
        s: axis(r.x[0], r.x[1]),
        u: r.x[0],
        w: r.x[1],
        points: pts.len(),
        lens_from,
        cost,
        median_deg: percentile(&e, 50.0),
        p90_deg: percentile(&e, 90.0),
        resid_deg: e,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{angle, rotate};
    use crate::imgproc::line;

    #[test]
    fn photo_pole_from_streaks() {
        let (w, h) = (800usize, 800usize);
        let lens = Fisheye { cx: 400.0, cy: 400.0, k: 400.0 / (PI / 2.0) };
        let s = axis(0.7, 1.1);
        let mut img = vec![0u8; w * h];
        let mut st = 99u64;
        let mut rnd = || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..500 {
            let z = rnd();
            let ph = rnd() * 2.0 * PI;
            let v = normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]);
            let pts: Vec<_> = (0..40).map(|t| lens.pix(rotate(v, s, 0.008 * t as f64))).filter(|p| p.2 < 1.5).collect();
            for p in pts.windows(2) {
                line(&mut img, w, h, 1, (p[0].0, p[0].1), (p[1].0, p[1].1), &[200], 1.5);
            }
        }
        let f = fit(&img, w, h, false, Some((lens.cx, lens.cy)), Some(180.0)).unwrap();
        let pole = if f.s[2] >= 0.0 { f.s } else { scale(f.s, -1.0) };
        assert!(angle(pole, s).to_degrees() < 1.0, "pole off by {} deg", angle(pole, s).to_degrees());
    }
}
