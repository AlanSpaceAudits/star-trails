//! Video: trail heads from frame differences, head pairs k frames apart, and the fit of one rotation about one fixed axis.

use crate::camera::{axis, rotate, Cam, Equirect, Fisheye, V3};
use crate::imgproc::{components, load_gray, percentile, sep_filter, gauss_kernel, GrayF};
use crate::lm;
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::PI;
use std::path::PathBuf;

/// Detection settings, given at the 1024 px reference and scaled with the frame size.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Detect {
    /// Resolution scale: frame size over the 1024 px reference.
    pub scale: f64,
    pub threshold: f32,
    pub area_min: usize,
    pub area_max: usize,
    pub max_dist: f64,
    pub step: usize,
}

impl Detect {
    pub fn new(scale: f64, step: usize) -> Detect {
        Detect {
            scale,
            // the blur widens with the frame size, which lowers the peak of a thin trail head
            threshold: (18.0 / scale.max(1.0).sqrt()) as f32,
            area_min: (3.0 * scale).round().max(3.0) as usize,
            area_max: (200.0 * scale * scale).round() as usize,
            max_dist: 25.0 * scale,
            step,
        }
    }
}

/// Heads in one difference image: positive difference, blur, threshold, components of the right size.
pub fn heads(prev: &[u8], cur: &[u8], w: usize, h: usize, d: &Detect) -> Vec<(f64, f64)> {
    let diff = GrayF { w, h, d: prev.iter().zip(cur).map(|(&p, &c)| (c as f32 - p as f32).clamp(0.0, 255.0)).collect() };
    let k = if d.scale < 1.5 {
        gauss_kernel(3, 0.0)
    } else {
        let s = 0.8 * d.scale;
        gauss_kernel(((s * 3.0).ceil() as usize) * 2 + 1, s)
    };
    let b = sep_filter(&diff, &k, &k);
    let mask: Vec<bool> = b.d.iter().map(|&v| v > d.threshold).collect();
    components(&mask, w, h).into_iter().filter(|c| c.0 >= d.area_min && c.0 <= d.area_max).map(|c| (c.1, c.2)).collect()
}

/// Heads of every consecutive frame pair. Frames are decoded in parallel batches.
pub fn all_heads(frames: &[PathBuf], d: &Detect, progress: &(dyn Fn(f32) + Sync)) -> Result<Vec<Vec<(f64, f64)>>, String> {
    let mut out = vec![];
    let batch = 12;
    let mut prev: Option<(usize, usize, Vec<u8>)> = None;
    let mut i = 0;
    while i < frames.len() {
        let j = (i + batch).min(frames.len());
        let g: Vec<(usize, usize, Vec<u8>)> = frames[i..j].par_iter().map(|p| load_gray(p)).collect::<Result<_, _>>()?;
        let mut all = vec![];
        if let Some(p) = prev.take() {
            all.push(p);
        }
        all.extend(g);
        for f in &all[1..] {
            if (f.0, f.1) != (all[0].0, all[0].1) {
                return Err("the frames do not all have the same size".into());
            }
        }
        let hs: Vec<Vec<(f64, f64)>> = all.par_windows(2).map(|p| heads(&p[0].2, &p[1].2, p[0].0, p[0].1, d)).collect();
        out.extend(hs);
        prev = all.pop();
        i = j;
        progress(i as f32 / frames.len() as f32);
    }
    Ok(out)
}

/// Pairs (x0, y0, x1, y1): heads of difference k matched to their nearest head in difference k + step, k = 0, 3, 6, ...
pub fn pairs(heads: &[Vec<(f64, f64)>], d: &Detect) -> Vec<[f64; 4]> {
    let mut out = vec![];
    let mut k = 0;
    while k + d.step < heads.len() {
        let (a, b) = (&heads[k], &heads[k + d.step]);
        k += 3;
        if a.len() < 5 || b.len() < 5 {
            continue;
        }
        let c = d.max_dist;
        let mut grid: std::collections::HashMap<(i64, i64), Vec<usize>> = Default::default();
        for (j, p) in b.iter().enumerate() {
            grid.entry(((p.0 / c).floor() as i64, (p.1 / c).floor() as i64)).or_default().push(j);
        }
        for p in a {
            let (gx, gy) = ((p.0 / c).floor() as i64, (p.1 / c).floor() as i64);
            let mut best: Option<(f64, usize)> = None;
            for dy in -1..=1 {
                for dx in -1..=1 {
                    for &j in grid.get(&(gx + dx, gy + dy)).map(|v| v.as_slice()).unwrap_or(&[]) {
                        let dd = (b[j].0 - p.0).hypot(b[j].1 - p.1);
                        if best.is_none_or(|(bd, bj)| dd < bd || (dd == bd && j < bj)) {
                            best = Some((dd, j));
                        }
                    }
                }
            }
            if let Some((dd, j)) = best {
                if dd < c {
                    out.push([p.0, p.1, b[j].0, b[j].1]);
                }
            }
        }
    }
    out
}

#[derive(Clone, Debug, Serialize)]
pub struct TrackFit {
    pub cam: Cam,
    /// Fitted axis s and the turn a about it between frames `step` apart (radians).
    pub s: V3,
    pub u: f64,
    pub w: f64,
    pub a: f64,
    pub pairs: usize,
    pub cost: f64,
    pub nfev: usize,
    #[serde(skip)]
    pub resid: Vec<f64>,
    pub median_px: f64,
    pub p90_px: f64,
}

/// Pixel residuals of the rotation model, flattened (dx0, dy0, dx1, dy1, ...).
/// `eq` None: fisheye, q = (cx, cy, k, u, w, a); Some: equirect, q = (u, w, a), dx taken across the wrap.
pub fn residuals(q: &[f64], p: &[[f64; 4]], eq: Option<Equirect>) -> Vec<f64> {
    let mut r = Vec::with_capacity(p.len() * 2);
    match eq {
        None => {
            let f = Fisheye { cx: q[0], cy: q[1], k: q[2] };
            let s = axis(q[3], q[4]);
            for m in p {
                let (x, y, _) = f.pix(rotate(f.ray(m[0], m[1]), s, q[5]));
                r.push(x - m[2]);
                r.push(y - m[3]);
            }
        }
        Some(e) => {
            let s = axis(q[0], q[1]);
            let w = e.w as f64;
            for m in p {
                let (x, y) = e.pix(rotate(e.ray(m[0], m[1]), s, q[2]));
                r.push((x - m[2] + w / 2.0).rem_euclid(w) - w / 2.0);
                r.push(y - m[3]);
            }
        }
    }
    r
}

/// Six-parameter (fisheye) or three-parameter (equirect) fit with soft_l1 loss, f_scale 2, from a grid of starts.
pub fn fit(p: &[[f64; 4]], w: usize, h: usize, equirect: bool) -> Result<TrackFit, String> {
    if p.len() < 20 {
        return Err(format!("only {} head pairs were found; the fit needs at least 20", p.len()));
    }
    let opts = lm::Opts { soft_l1: Some(2.0), jac_scale: false };
    let eq = Equirect { w, h };
    let mut starts = vec![];
    for u0 in [30.0f64, 50.0, 70.0] {
        for w0 in (0..8).map(|i| i as f64 * 45.0) {
            for a0 in [0.01, -0.01] {
                starts.push(if equirect {
                    vec![u0.to_radians(), w0.to_radians(), a0]
                } else {
                    vec![w as f64 / 2.0, h as f64 / 2.0, (w.min(h) as f64 / 2.0) / (PI / 2.0), u0.to_radians(), w0.to_radians(), a0]
                });
            }
        }
    }
    let f = |q: &[f64]| residuals(q, p, equirect.then_some(eq));
    let best = starts
        .par_iter()
        .map(|x0| {
            let r = lm::solve_opts(f, x0, opts);
            let c = lm::robust_cost(&r.fun, &opts);
            (c, r)
        })
        .filter(|(c, _)| c.is_finite())
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("the fit did not converge")?;
    let (cost, r) = best;
    let q = r.x.clone();
    let e: Vec<f64> = r.fun.chunks(2).map(|c| c[0].hypot(c[1])).collect();
    let (cam, u, wv, a) = if equirect {
        (Cam::Equirect(eq), q[0], q[1], q[2])
    } else {
        (Cam::Fisheye(Fisheye { cx: q[0], cy: q[1], k: q[2] }), q[3], q[4], q[5])
    };
    Ok(TrackFit {
        cam,
        s: axis(u, wv),
        u,
        w: wv,
        a,
        pairs: p.len(),
        cost,
        nfev: r.nfev,
        median_px: percentile(&e, 50.0),
        p90_px: percentile(&e, 90.0),
        resid: e,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{normalize, rotate, Equirect};

    /// Synthetic fisheye video: stars on the sphere turned about a known axis, drawn as Gaussian blobs.
    #[test]
    fn synthetic_fisheye_video_fits_back() {
        let (w, h) = (512usize, 512usize);
        let truth = Fisheye { cx: 262.0, cy: 251.0, k: 168.0 };
        let (u, wa) = (0.9f64, 2.2f64);
        let s = axis(u, wa);
        let rate = 0.05;
        let mut st = 12345u64;
        let mut rnd = || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        // stars at least 40 deg from the axis, so each blob moves clear of the last one
        let stars: Vec<V3> = std::iter::repeat_with(|| {
            let z = rnd() * 0.95 + 0.05;
            let ph = rnd() * 2.0 * PI;
            normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z])
        })
        .filter(|v| crate::camera::angle(*v, s) > 40f64.to_radians())
        .take(150)
        .collect();
        let nfr = 900;
        let mut frames = vec![];
        for t in 0..nfr {
            let mut acc = vec![0u8; w * h];
            for v in &stars {
                let (x, y, th) = truth.pix(rotate(*v, s, rate * t as f64));
                if th > 1.45 {
                    continue;
                }
                for py in (y as i64 - 3).max(0)..(y as i64 + 4).min(h as i64) {
                    for px in (x as i64 - 3).max(0)..(x as i64 + 4).min(w as i64) {
                        let r2 = (px as f64 - x).powi(2) + (py as f64 - y).powi(2);
                        let v = (220.0 * (-r2 / (2.0 * 1.0 * 1.0)).exp()) as u8;
                        let i = py as usize * w + px as usize;
                        acc[i] = acc[i].max(v);
                    }
                }
            }
            frames.push(acc.clone());
        }
        let d = Detect::new(1.0, 1);
        let hs: Vec<_> = frames.windows(2).map(|f| heads(&f[0], &f[1], w, h, &d)).collect();
        let p = pairs(&hs, &d);
        assert!(p.len() > 300, "pairs {}", p.len());
        let f = fit(&p, w, h, false).unwrap();
        let Cam::Fisheye(l) = f.cam else { panic!() };
        assert!((l.cx - truth.cx).abs() < 2.0 && (l.cy - truth.cy).abs() < 2.0, "{l:?} {} {} {} {} {}", f.u, f.w, f.a, f.median_px, f.pairs);
        assert!((l.k - truth.k).abs() / truth.k < 0.02, "{l:?}");
        let ang = crate::camera::angle(if crate::camera::dot(f.s, s) > 0.0 { f.s } else { crate::camera::scale(f.s, -1.0) }, s);
        assert!(ang.to_degrees() < 1.0, "axis off by {} deg", ang.to_degrees());
        assert!((f.a.abs() - rate).abs() < 2e-3, "a {}", f.a);
        assert!(f.median_px < 1.0, "median {}", f.median_px);
    }

    /// Synthetic 360 video of a sky turning about the north celestial pole at altitude 35 deg:
    /// the fit gives the pole, and the sky orientation gives latitude +35 deg.
    #[test]
    fn synthetic_equirect_video_gives_pole_and_latitude() {
        let (w, h) = (1024usize, 512usize);
        let e = Equirect { w, h };
        let lat: f64 = 35f64.to_radians();
        let ncp = [lat.cos() * 0.5f64.cos(), -lat.cos() * 0.5f64.sin(), lat.sin()];
        let rate = 0.04;
        let mut st = 777u64;
        let mut rnd = || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        let stars: Vec<V3> = std::iter::repeat_with(|| {
            let z = rnd() * 2.0 - 1.0;
            let ph = rnd() * 2.0 * PI;
            normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z])
        })
        .filter(|v| crate::camera::angle(*v, ncp) > 40f64.to_radians() && crate::camera::angle(*v, ncp) < 140f64.to_radians() && v[2].abs() < 0.8)
        .take(80)
        .collect();
        let mut frames = vec![];
        for t in 0..600 {
            let mut acc = vec![0u8; w * h];
            for v in &stars {
                // the sky turns about the north pole by a negative angle
                let (x, y) = e.pix(rotate(*v, ncp, -rate * t as f64));
                for py in (y as i64 - 3).max(0)..(y as i64 + 4).min(h as i64) {
                    for px in (x as i64 - 3).max(0)..(x as i64 + 4).min(w as i64) {
                        let r2 = (px as f64 - x).powi(2) + (py as f64 - y).powi(2);
                        let i = py as usize * w + px as usize;
                        acc[i] = acc[i].max((220.0 * (-r2 / 2.0).exp()) as u8);
                    }
                }
            }
            frames.push(acc);
        }
        let d = Detect::new(1.0, 1);
        let hs: Vec<_> = frames.windows(2).map(|f| heads(&f[0], &f[1], w, h, &d)).collect();
        let p = pairs(&hs, &d);
        let f = fit(&p, w, h, true).unwrap();
        let sky = crate::sky::Sky::new(&f.cam, f.s, Some(f.a), None, PI);
        assert_eq!(sky.south, Some(false));
        assert!(crate::camera::angle(sky.pole, ncp).to_degrees() < 0.5, "pole off by {} deg", crate::camera::angle(sky.pole, ncp).to_degrees());
        assert!((sky.lat_deg.unwrap() - 35.0).abs() < 0.5, "latitude {:?}", sky.lat_deg);
        assert!((f.a.abs() - rate).abs() < 1e-3, "a {}", f.a);
    }
}
