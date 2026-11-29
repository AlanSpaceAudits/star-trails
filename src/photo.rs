//! Single stacked trail photo: the pole from the direction of the streaks (structure tensor), no tracking.

use crate::camera::{add, axis, cross, dot, normalize, scale, Cam, Equirect, Fisheye, Lens, V3};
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
    /// Lens image circle (cx, cy, r) in pixels, when one was found.
    pub circle: Option<(f64, f64, f64)>,
    pub cost: f64,
    #[serde(skip)]
    pub resid_deg: Vec<f64>,
    /// Streak points used (x, y, measured direction).
    #[serde(skip)]
    pub pts: Vec<(f64, f64, f64)>,
    pub median_deg: f64,
    pub p75_deg: f64,
    pub p90_deg: f64,
    /// Median angle miss in bins of 1/16 of the image-circle radius (None: 50 points or fewer).
    pub by_radius: Vec<Option<f64>>,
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
        Cam::Panorama(p) => p.pix(v2),
    };
    let mut dx = x2 - x;
    if wrap > 0.0 {
        dx = (dx + wrap / 2.0).rem_euclid(wrap) - wrap / 2.0;
    }
    Some((y2 - y).atan2(dx))
}

/// Fit of the pole to the streak directions. Fisheye lens: `center` (pixels) and `fov_deg` (field across the shorter side of
/// the frame) when the user gives them; otherwise the detected image circle (taken as 180 deg) or the frame centre.
/// `lens`: the fisheye model; None fits all four and picks the lowest median miss. Returns the fits and the chosen index.
#[allow(clippy::too_many_arguments)]
pub fn fit(gray: &[u8], w: usize, h: usize, equirect: bool, center: Option<(f64, f64)>, fov_deg: Option<f64>, lens: Option<Lens>) -> Result<(Vec<PhotoFit>, usize), String> {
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
    let (ang, coh, tr) = structure(&small, 1.0, 5.0);
    let t60 = percentile(&tr, 60.0);
    let cand: Vec<(f64, f64, f64)> = (0..sw * sh)
        .filter(|&i| coh[i] > 0.6 && tr[i] > t60)
        .map(|i| (((i % sw) as f64 + 0.5) * f as f64 - 0.5, ((i / sw) as f64 + 0.5) * f as f64 - 0.5, ang[i]))
        .collect();
    let half_side = w.min(h) as f64 / 2.0;
    if equirect {
        return Ok((vec![fit_cam(&cand, Cam::Equirect(Equirect { w, h }), PI, "360 frame".to_string(), half_side)?], 0));
    }
    let circle = crate::track::find_circle(gray, w, h).map(|c| (c.cx, c.cy, c.r)).or_else(|| image_circle(gray, w, h)).or_else(|| crate::twopole::outer_circle(gray, w, h));
    let (cx, cy, c_from) = match (center, circle) {
        (Some(c), _) => (c.0, c.1, "centre given".to_string()),
        (None, Some((x, y, _))) => (x, y, format!("centre of the image circle ({x:.1}, {y:.1})")),
        (None, None) => (w as f64 / 2.0, h as f64 / 2.0, "centre of the frame".to_string()),
    };
    let seeds = normal_peaks(&cand, w, h);
    // a photo gives no lens parameters beyond the scale: the rules with fitted extras are not tried
    let models = lens.map_or(Lens::ALL.iter().copied().filter(|l| l.extra() == 0).collect(), |l| vec![l]);
    let fits: Vec<PhotoFit> = models
        .iter()
        .map(|&l| {
            let (k, k_from) = match (fov_deg, circle) {
                (Some(fv), _) => (half_side / l.fwd((fv.to_radians() / 2.0).min(0.95 * l.max_theta())), format!("field {fv} deg across the frame given")),
                (None, Some((_, _, r))) => (r / l.fwd((PI / 2.0).min(0.95 * l.max_theta())), format!("image circle radius {r:.1} px taken as 90 deg")),
                (None, None) => (half_side / l.fwd((PI / 2.0).min(0.95 * l.max_theta())), "no image circle found: 180 deg across the frame".to_string()),
            };
            let cam = Fisheye { cx, cy, k, model: l };
            let lim = cam.theta_at((w as f64).hypot(h as f64) / 2.0).min(PI / 2.0 * 1.02);
            let k_free = fov_deg.is_none() && circle.is_none();
            fit_cam_seeded(&cand, Cam::Fisheye(cam), lim, format!("{} lens; {c_from}; {k_from}", l.name()), half_side, k_free, &seeds).map(|f| PhotoFit { circle, ..f })
        })
        .collect::<Result<_, _>>()?;
    let best = (0..fits.len()).min_by(|&a, &b| fits[a].median_deg.total_cmp(&fits[b].median_deg)).unwrap();
    Ok((fits, best))
}

/// Centres of concentric streaks: every streak point votes along the line through it perpendicular to the streak; for
/// trails that circle one point those lines meet there. Returns up to two peaks (pixels), the second at least a quarter
/// of the frame from the first and with at least 40 % of its votes: both ends of the axis can show up.
pub fn normal_peaks(pts: &[(f64, f64, f64)], w: usize, h: usize) -> Vec<(f64, f64)> {
    let ext = w.max(h) as f64;
    let cell = (ext / 200.0).max(1.0);
    let (x0, y0) = (-1.5 * ext, -1.5 * ext);
    let n = ((ext * 4.0) / cell) as usize;
    let mut acc = vec![0f32; n * n];
    let step = (pts.len() / 8000).max(1);
    for &(x, y, m) in pts.iter().step_by(step) {
        let (nx, ny) = (-m.sin(), m.cos());
        let mut last = usize::MAX;
        let mut t = -3.0 * ext;
        while t <= 3.0 * ext {
            let (gx, gy) = ((x + t * nx - x0) / cell, (y + t * ny - y0) / cell);
            if gx >= 0.0 && gy >= 0.0 && (gx as usize) < n && (gy as usize) < n {
                let i = gy as usize * n + gx as usize;
                if i != last {
                    acc[i] += 1.0;
                    last = i;
                }
            }
            t += 0.5 * cell;
        }
    }
    // 5 x 5 box sum, then the strongest cells
    let mut sm = vec![0f32; n * n];
    for gy in 2..n.saturating_sub(2) {
        for gx in 2..n - 2 {
            let mut a = 0.0;
            for dy in 0..5 {
                for dx in 0..5 {
                    a += acc[(gy + dy - 2) * n + gx + dx - 2];
                }
            }
            sm[gy * n + gx] = a;
        }
    }
    let at = |i: usize| (x0 + ((i % n) as f64 + 0.5) * cell, y0 + ((i / n) as f64 + 0.5) * cell);
    let Some(i1) = (0..n * n).max_by(|&a, &b| sm[a].total_cmp(&sm[b])) else { return vec![] };
    let p1 = at(i1);
    let mut out = vec![p1];
    if let Some(i2) = (0..n * n).filter(|&i| {
        let p = at(i);
        (p.0 - p1.0).hypot(p.1 - p1.1) > 0.25 * ext
    }).max_by(|&a, &b| sm[a].total_cmp(&sm[b])) {
        if sm[i2] >= 0.4 * sm[i1] {
            out.push(at(i2));
        }
    }
    out
}

fn fit_cam(cand: &[(f64, f64, f64)], cam: Cam, lim: f64, lens_from: String, half_side: f64) -> Result<PhotoFit, String> {
    fit_cam_seeded(cand, cam, lim, lens_from, half_side, false, &[])
}

/// As `fit_cam`, with the lens scale fitted too when `k_free` (no image circle and no --fov to fix it), and axis starts
/// from the pixels in `seeds` (the peaks of `normal_peaks`).
fn fit_cam_seeded(cand: &[(f64, f64, f64)], cam: Cam, lim: f64, lens_from: String, half_side: f64, k_free: bool, seeds: &[(f64, f64)]) -> Result<PhotoFit, String> {
    let mut pts: Vec<(f64, f64, f64)> = cand
        .iter()
        .copied()
        .filter(|&(x, y, _)| match cam {
            Cam::Fisheye(l) => l.theta_at((x - l.cx).hypot(y - l.cy)) < lim * 0.98,
            Cam::Equirect(_) | Cam::Panorama(_) => true,
        })
        .collect();
    if pts.len() < 50 {
        return Err("too few clear streaks in the photo to fit a pole".into());
    }
    if pts.len() > 20000 {
        let step = pts.len() as f64 / 20000.0;
        pts = (0..20000).map(|k| pts[(k as f64 * step) as usize]).collect();
    }
    // q = (u, w) or (u, w, ln of the scale factor)
    // q = (u, w) or (u, w, ln of the scale factor, centre shift x, y in units of the half side)
    let cam_at = |q: &[f64]| match (cam, k_free) {
        (Cam::Fisheye(f), true) => Cam::Fisheye(Fisheye { k: f.k * q[2].clamp(-3.0, 3.0).exp(), cx: f.cx + q[3].clamp(-0.5, 0.5) * half_side, cy: f.cy + q[4].clamp(-0.5, 0.5) * half_side, ..f }),
        _ => cam,
    };
    let res = |q: &[f64]| residuals(&pts, &cam_at(q), q);
    let opts = OPTS;
    let mut starts = vec![];
    let scales: Vec<f64> = if k_free { vec![0.0, 0.7, 1.4] } else { vec![0.0] };
    for &sc in &scales {
        for u0 in [10.0f64, 30.0, 50.0, 70.0, 90.0] {
            for w0 in 0..8 {
                let mut v = vec![u0.to_radians(), (w0 as f64 * 45.0).to_radians()];
                if k_free {
                    v.extend([sc, 0.0, 0.0]);
                }
                starts.push(v);
            }
        }
        for &(px, py) in seeds {
            let c = cam_at(&[0.0, 0.0, sc, 0.0, 0.0]);
            let v = c.ray(px, py);
            let mut q = vec![v[2].clamp(-1.0, 1.0).acos(), v[1].atan2(v[0])];
            if k_free {
                q.extend([sc, 0.0, 0.0]);
            }
            starts.push(q);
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
    let by_radius = match cam {
        Cam::Fisheye(l) => {
            let bw = half_side / 16.0;
            (0..16)
                .map(|b| {
                    let v: Vec<f64> = pts
                        .iter()
                        .zip(&e)
                        .filter(|((x, y, _), _)| {
                            let r = (x - l.cx).hypot(y - l.cy);
                            r >= b as f64 * bw && r < (b + 1) as f64 * bw
                        })
                        .map(|(_, e)| *e)
                        .collect();
                    (v.len() > 50).then(|| percentile(&v, 50.0))
                })
                .collect()
        }
        Cam::Equirect(_) | Cam::Panorama(_) => vec![],
    };
    Ok(PhotoFit {
        cam: cam_at(&r.x),
        s: axis(r.x[0], r.x[1]),
        u: r.x[0],
        w: r.x[1],
        points: pts.len(),
        lens_from: if k_free { format!("{lens_from}; scale fitted from the streaks") } else { lens_from },
        circle: None,
        cost,
        median_deg: percentile(&e, 50.0),
        p75_deg: percentile(&e, 75.0),
        p90_deg: percentile(&e, 90.0),
        by_radius,
        resid_deg: e,
        pts,
    })
}

pub const OPTS: lm::Opts = lm::Opts { soft_l1: Some(0.1), jac_scale: false };

/// Sine of the angle between each measured streak direction and the direction predicted for the axis (u, w).
pub fn residuals(pts: &[(f64, f64, f64)], cam: &Cam, q: &[f64]) -> Vec<f64> {
    let wrap = match cam {
        Cam::Equirect(e) => e.w as f64,
        _ => 0.0,
    };
    let s = axis(q[0], q[1]);
    pts.iter().map(|&(x, y, m)| predicted(cam, s, x, y, wrap).map_or(1.0, |p| (m - p).sin())).collect()
}

/// Bootstrap of the photo pole: `n` resamples of the streak points (fixed seed), lens fixed, pole refitted.
pub fn bootstrap_axes(f: &PhotoFit, n: usize, seed: u64) -> Vec<V3> {
    let mut rng = crate::slope::NpRng::new(seed);
    let np = f.pts.len();
    let draws: Vec<Vec<usize>> = (0..n).map(|_| (0..np).map(|_| ((rng.uniform(0.0, 1.0) * np as f64) as usize).min(np - 1)).collect()).collect();
    draws
        .par_iter()
        .map(|idx| {
            let sample: Vec<(f64, f64, f64)> = idx.iter().map(|&i| f.pts[i]).collect();
            let r = lm::solve_opts(|q: &[f64]| residuals(&sample, &f.cam, q), &[f.u, f.w], OPTS);
            axis(r.x[0], r.x[1])
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{angle, rotate};
    use crate::imgproc::line;

    #[test]
    fn photo_pole_from_streaks() {
        let (w, h) = (800usize, 800usize);
        let lens = Fisheye { cx: 400.0, cy: 400.0, k: 400.0 / (PI / 2.0), model: crate::camera::Lens::Equidistant };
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
        let (fs, _) = fit(&img, w, h, false, Some((lens.cx, lens.cy)), Some(180.0), Some(Lens::Equidistant)).unwrap();
        let f = &fs[0];
        let pole = if f.s[2] >= 0.0 { f.s } else { scale(f.s, -1.0) };
        assert!(angle(pole, s).to_degrees() < 1.0, "pole off by {} deg", angle(pole, s).to_degrees());
    }

    #[test]
    fn wide_photo_pole_without_lens_data() {
        // an ultra-wide rectilinear frame, the pole near the top right corner, trails curving round it; no image circle,
        // no field given: the scale is fitted and the start comes from where the streak normals meet
        let (w, h) = (972usize, 500usize);
        let lens = Fisheye { cx: w as f64 / 2.0, cy: h as f64 / 2.0, k: 330.0, model: crate::camera::Lens::Rectilinear };
        let s = lens.ray(900.0, 70.0);
        let mut img = vec![0u8; w * h];
        let mut st = 3u64;
        let mut rnd = || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..700 {
            let v = lens.ray(rnd() * w as f64, rnd() * h as f64);
            let pts: Vec<_> = (0..60).map(|t| lens.pix(rotate(v, s, 0.006 * t as f64))).filter(|p| p.2 < 1.4).collect();
            for p in pts.windows(2) {
                line(&mut img, w, h, 1, (p[0].0, p[0].1), (p[1].0, p[1].1), &[200], 1.5);
            }
        }
        let (fs, best) = fit(&img, w, h, false, None, None, None).unwrap();
        let f = &fs[best];
        let Cam::Fisheye(c) = f.cam else { panic!() };
        let (px, py, _) = c.pix(if dot(f.s, s) >= 0.0 { f.s } else { scale(f.s, -1.0) });
        assert!(f.median_deg < 1.0 && (px - 900.0).hypot(py - 70.0) < 25.0, "{} {px} {py} {}", c.model.name(), f.median_deg);
    }

    #[test]
    fn panorama_rule_and_pole() {
        use crate::camera::{Panorama, VRule};
        let (w, h) = (1600usize, 500usize);
        // pole 3 deg above the horizon at azimuth -60 deg (left of centre), so both ends are in the frame
        let (alt, az) = (3f64.to_radians(), -60f64.to_radians());
        let s = [alt.cos() * az.cos(), -alt.cos() * az.sin(), alt.sin()];
        for rule in VRule::ALL {
            let cam = Panorama { x0: w as f64 / 2.0, y0: 380.0, f: w as f64 / (1.4 * PI), rule };
            let mut img = vec![0u8; w * h];
            let mut st = 5u64;
            let mut rnd = || {
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (st >> 11) as f64 / (1u64 << 53) as f64
            };
            for _ in 0..900 {
                let z = rnd() * 0.97;
                let ph = rnd() * 2.0 * PI;
                let v = [(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z];
                let pts: Vec<_> = (0..40).map(|t| rotate(v, s, 0.006 * t as f64)).filter(|v| v[2] > 0.02).map(|v| cam.pix(v)).collect();
                for p in pts.windows(2).filter(|p| (p[0].0 - p[1].0).abs() < 50.0) {
                    line(&mut img, w, h, 1, (p[0].0, p[0].1), (p[1].0, p[1].1), &[200], 1.5);
                }
            }
            let (fs, best, _) = fit_panorama(&img, w, h, &[]).unwrap();
            let f = &fs[best];
            let Cam::Panorama(got) = f.cam else { panic!() };
            let pole = if f.s[2] >= 0.0 { f.s } else { scale(f.s, -1.0) };
            let a = pole[2].asin().to_degrees();
            assert_eq!(got.rule, rule);
            assert!((a - 3.0).abs() < 0.5 && (got.y0 - 380.0).abs() < 5.0, "{rule:?}: pole altitude {a}, horizon row {}", got.y0);
        }
    }
}

/// Stitched panorama: for each vertical rule, the scale f, the horizon row and the pole axis fitted to the streak
/// directions. `masks`: regions to leave out (x, y, w, h). Returns the fits, the index of the lowest median miss, and per rule (rule, median miss deg, horizon row, f).
#[allow(clippy::type_complexity)]
pub fn fit_panorama(gray: &[u8], w: usize, h: usize, masks: &[[f64; 4]]) -> Result<(Vec<PhotoFit>, usize, Vec<(crate::camera::VRule, f64, f64, f64)>), String> {
    use crate::camera::{Panorama, VRule};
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
    let (ang, coh, tr) = structure(&small, 1.0, 3.0);
    let t60 = percentile(&tr, 60.0);
    let margin = 0.02 * w.min(h) as f64;
    let mut pts: Vec<(f64, f64, f64)> = (0..sw * sh)
        .filter(|&i| coh[i] > 0.6 && tr[i] > t60 && small.d[i] < 245.0)
        .map(|i| (((i % sw) as f64 + 0.5) * f as f64 - 0.5, ((i / sw) as f64 + 0.5) * f as f64 - 0.5, ang[i]))
        .filter(|&(x, y, _)| x > margin && y > margin && x < w as f64 - margin && y < h as f64 - margin)
        .filter(|&(x, y, _)| !masks.iter().any(|m| x >= m[0] && x < m[0] + m[2] && y >= m[1] && y < m[1] + m[3]))
        .collect();
    if pts.len() < 50 {
        return Err("too few clear streaks in the panorama to fit a pole".into());
    }
    if pts.len() > 20000 {
        let step = pts.len() as f64 / 20000.0;
        pts = (0..20000).map(|k| pts[(k as f64 * step) as usize]).collect();
    }
    let opts = OPTS;
    let x0 = w as f64 / 2.0;
    let cam_of = |rule: VRule, q: &[f64]| Cam::Panorama(Panorama { x0, y0: q[1], f: q[0].abs().max(1.0), rule });
    let mut fits = vec![];
    let mut rows = vec![];
    for rule in VRule::ALL {
        let res_on = |pts: &[(f64, f64, f64)], q: &[f64]| -> Vec<f64> {
            let cam = cam_of(rule, q);
            let Cam::Panorama(pc) = cam else { unreachable!() };
            let s = axis(q[2], q[3]);
            // a row outside the rule's range, or a point on the axis, has no predicted direction: full miss
            pts.iter().map(|&(x, y, m)| if pc.valid(y) { predicted(&cam, s, x, y, 0.0).map_or(1.0, |p| (m - p).sin()) } else { 1.0 }).collect()
        };
        let res = |q: &[f64]| res_on(&pts, q);
        // the starts run on a subset; the best one is refined on all points
        let sub: Vec<(f64, f64, f64)> = pts.iter().step_by((pts.len() / 3000).max(1)).copied().collect();
        let mut starts = vec![];
        for fs in [2.0 * PI, 1.5 * PI, PI] {
            for yf in [0.5, 0.7, 0.85] {
                for u0 in [45.0f64, 85.0] {
                    for w0 in 0..8 {
                        starts.push(vec![w as f64 / fs, h as f64 * yf, u0.to_radians(), (w0 as f64 * 45.0).to_radians()]);
                    }
                }
            }
        }
        let best = starts
            .par_iter()
            .map(|x0| {
                let r = lm::solve_opts(|q: &[f64]| res_on(&sub, q), x0, opts);
                (lm::robust_cost(&r.fun, &opts), r)
            })
            .filter(|(c, r)| c.is_finite() && r.x[0].abs() > 0.05 * w as f64 / PI && r.x[0].abs() < 20.0 * w as f64)
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, r0)) = best else { continue };
        let mut r = lm::solve_opts(res, &r0.x, opts);
        // texture that is not sky (rock, foliage, borders, text) has directions unrelated to the turn: fit again twice
        // on the points that miss by less than 3 x the median (at least 2 deg)
        let mut kept = pts.clone();
        for _ in 0..2 {
            let e: Vec<f64> = res_on(&kept, &r.x).iter().map(|v| v.clamp(-1.0, 1.0).asin().abs().to_degrees()).collect();
            let lim = (3.0 * percentile(&e, 50.0)).max(2.0);
            let k2: Vec<(f64, f64, f64)> = kept.iter().zip(&e).filter(|(_, e)| **e < lim).map(|(p, _)| *p).collect();
            if k2.len() < 50 || k2.len() == kept.len() {
                break;
            }
            kept = k2;
            r = lm::solve_opts(|q: &[f64]| res_on(&kept, q), &r.x, opts);
        }
        let cost = lm::robust_cost(&r.fun, &opts);
        let e: Vec<f64> = r.fun.iter().map(|v| v.clamp(-1.0, 1.0).asin().abs().to_degrees()).collect();
        let cam = cam_of(rule, &r.x);
        let med = percentile(&e, 50.0);
        rows.push((rule, med, r.x[1], r.x[0].abs()));
        fits.push(PhotoFit {
            cam,
            s: axis(r.x[2], r.x[3]),
            u: r.x[2],
            w: r.x[3],
            points: kept.len(),
            lens_from: format!("panorama, {} rule; scale and horizon row fitted from the streaks; {} of {} streak points kept after leaving out those that miss by over 3 × the median", rule.name(), kept.len(), pts.len()),
            circle: None,
            cost,
            median_deg: med,
            p75_deg: percentile(&e, 75.0),
            p90_deg: percentile(&e, 90.0),
            by_radius: vec![],
            resid_deg: e,
            pts: kept,
        });
    }
    if fits.is_empty() {
        return Err("the panorama fit did not converge".into());
    }
    let best = (0..fits.len()).min_by(|&a, &b| fits[a].median_deg.total_cmp(&fits[b].median_deg)).unwrap();
    Ok((fits, best, rows))
}

