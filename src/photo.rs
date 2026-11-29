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
            fit_cam(&cand, Cam::Fisheye(cam), lim, format!("{} lens; {c_from}; {k_from}", l.name()), half_side).map(|f| PhotoFit { circle, ..f })
        })
        .collect::<Result<_, _>>()?;
    let best = (0..fits.len()).min_by(|&a, &b| fits[a].median_deg.total_cmp(&fits[b].median_deg)).unwrap();
    Ok((fits, best))
}

fn fit_cam(cand: &[(f64, f64, f64)], cam: Cam, lim: f64, lens_from: String, half_side: f64) -> Result<PhotoFit, String> {
    let mut pts: Vec<(f64, f64, f64)> = cand
        .iter()
        .copied()
        .filter(|&(x, y, _)| match cam {
            Cam::Fisheye(l) => l.theta_at((x - l.cx).hypot(y - l.cy)) < lim * 0.98,
            Cam::Equirect(_) => true,
        })
        .collect();
    if pts.len() < 50 {
        return Err("too few clear streaks in the photo to fit a pole".into());
    }
    if pts.len() > 20000 {
        let step = pts.len() as f64 / 20000.0;
        pts = (0..20000).map(|k| pts[(k as f64 * step) as usize]).collect();
    }
    let res = |q: &[f64]| residuals(&pts, &cam, q);
    let opts = OPTS;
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
        Cam::Equirect(_) => vec![],
    };
    Ok(PhotoFit {
        cam,
        s: axis(r.x[0], r.x[1]),
        u: r.x[0],
        w: r.x[1],
        points: pts.len(),
        lens_from,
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
    pts.iter().map(|&(x, y, m)| predicted(cam, s, x, y, wrap).map_or(0.0, |p| (m - p).sin())).collect()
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
}
