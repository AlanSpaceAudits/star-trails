//! Video: trail heads from frame differences, head pairs k frames apart, the fit of one rotation about one fixed axis
//! for each fisheye lens model, and the rotation test over long frame gaps.

use crate::camera::{axis, rotate, Cam, Equirect, Fisheye, Lens, V3};
use crate::imgproc::{components, gauss_kernel, load_gray, percentile, sep_filter, GrayF};
use crate::lm;
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::PI;
use std::path::PathBuf;

/// Detection settings. Frames larger than 1536 px are box-averaged by a whole factor to a grid of at most 2048 px.
/// The two reference settings: 1024 px grid: threshold 18, blobs 3..200 px, pairs closer than 25 px;
/// 2048 px grid: threshold 14, blobs 8..800 px, pairs closer than 50 px.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Detect {
    /// Box-average factor from the frame to the detection grid.
    pub factor: usize,
    /// Side of the detection grid that the settings refer to (shorter side; half the width for a 360 frame).
    pub side: f64,
    pub threshold: f32,
    pub area_min: usize,
    pub area_max: usize,
    pub max_dist: f64,
    pub step: usize,
}

impl Detect {
    /// Settings for a detection grid of the given side, frames taken as they are.
    pub fn new(side: f64, step: usize) -> Detect {
        if side > 1536.0 {
            Detect { factor: 1, side, threshold: 14.0, area_min: 8, area_max: 800, max_dist: 50.0 * side / 2048.0, step }
        } else {
            Detect { factor: 1, side, threshold: 18.0, area_min: 3, area_max: 200, max_dist: 25.0 * side / 1024.0, step }
        }
    }
    /// Settings for frames of w x h.
    pub fn for_frames(w: usize, h: usize, equirect: bool, step: usize) -> Detect {
        let side = if equirect { w / 2 } else { w.min(h) };
        let factor = if side > 1536 { side.div_ceil(2048) } else { 1 };
        Detect { factor, ..Detect::new((side / factor) as f64, step) }
    }
}

/// Heads in one difference image: positive difference, 3 x 3 Gaussian blur, threshold, components of the right size.
pub fn heads(prev: &[u8], cur: &[u8], w: usize, h: usize, d: &Detect) -> Vec<(f64, f64)> {
    let diff = GrayF { w, h, d: prev.iter().zip(cur).map(|(&p, &c)| (c as f32 - p as f32).clamp(0.0, 255.0)).collect() };
    let k = gauss_kernel(3, 0.0);
    let b = sep_filter(&diff, &k, &k);
    let mask: Vec<bool> = b.d.iter().map(|&v| v > d.threshold).collect();
    components(&mask, w, h).into_iter().filter(|c| c.0 >= d.area_min && c.0 <= d.area_max).map(|c| (c.1, c.2)).collect()
}

/// Box average by a whole factor (OpenCV INTER_AREA for whole factors).
pub fn box_down(g: &[u8], w: usize, h: usize, f: usize) -> (usize, usize, Vec<u8>) {
    if f <= 1 {
        return (w, h, g.to_vec());
    }
    let (ow, oh) = (w / f, h / f);
    let n = (f * f) as u32;
    let mut out = vec![0u8; ow * oh];
    out.par_chunks_mut(ow).enumerate().for_each(|(y, row)| {
        for (x, o) in row.iter_mut().enumerate() {
            let mut s = 0u32;
            for yy in y * f..(y + 1) * f {
                for xx in x * f..(x + 1) * f {
                    s += g[yy * w + xx] as u32;
                }
            }
            *o = ((s + n / 2) / n) as u8;
        }
    });
    (ow, oh, out)
}

/// Heads of every consecutive frame pair, in detection-grid pixels. Frames are decoded in parallel batches.
pub fn all_heads(frames: &[PathBuf], d: &Detect, progress: &(dyn Fn(f32) + Sync)) -> Result<Vec<Vec<(f64, f64)>>, String> {
    let mut out = vec![];
    let batch = 12;
    let mut prev: Option<(usize, usize, Vec<u8>)> = None;
    let mut i = 0;
    while i < frames.len() {
        let j = (i + batch).min(frames.len());
        let g: Vec<(usize, usize, Vec<u8>)> = frames[i..j]
            .par_iter()
            .map(|p| load_gray(p).map(|(w, h, g)| box_down(&g, w, h, d.factor)))
            .collect::<Result<_, _>>()?;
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

/// For each query point, the nearest point of `b` closer than `c` (index), by a grid of cell size c.
pub fn nearest(b: &[(f64, f64)], q: &[(f64, f64)], c: f64) -> Vec<Option<usize>> {
    let mut grid: std::collections::HashMap<(i64, i64), Vec<usize>> = Default::default();
    for (j, p) in b.iter().enumerate() {
        grid.entry(((p.0 / c).floor() as i64, (p.1 / c).floor() as i64)).or_default().push(j);
    }
    q.iter()
        .map(|p| {
            if !p.0.is_finite() || !p.1.is_finite() {
                return None;
            }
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
            best.filter(|(dd, _)| *dd < c).map(|(_, j)| j)
        })
        .collect()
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
        for (p, j) in a.iter().zip(nearest(b, a, d.max_dist)) {
            if let Some(j) = j {
                out.push([p.0, p.1, b[j].0, b[j].1]);
            }
        }
    }
    out
}

/// Camera model being fitted.
#[derive(Clone, Copy, Debug)]
pub enum Model {
    Fisheye(Lens),
    Equirect(Equirect),
}

impl Model {
    /// Camera and rotation (axis, turn) of a parameter vector.
    pub fn unpack(&self, q: &[f64]) -> (Cam, V3, f64, f64, f64) {
        match *self {
            Model::Fisheye(l) => (Cam::Fisheye(Fisheye { cx: q[0], cy: q[1], k: q[2], model: l }), axis(q[3], q[4]), q[3], q[4], q[5]),
            Model::Equirect(e) => (Cam::Equirect(e), axis(q[0], q[1]), q[0], q[1], q[2]),
        }
    }
}

/// Image point after turning it by `a` about `s`.
fn turn(cam: &Cam, s: V3, a: f64, x: f64, y: f64) -> (f64, f64) {
    let v = rotate(cam.ray(x, y), s, a);
    match cam {
        Cam::Fisheye(f) => {
            let p = f.pix(v);
            (p.0, p.1)
        }
        Cam::Equirect(e) => e.pix(v),
    }
}

/// Pixel residuals of the rotation model, flattened (dx0, dy0, dx1, dy1, ...); across the wrap for a 360 frame.
pub fn residuals(q: &[f64], p: &[[f64; 4]], m: Model) -> Vec<f64> {
    let (cam, s, _, _, a) = m.unpack(q);
    let wrap = match m {
        Model::Equirect(e) => e.w as f64,
        _ => 0.0,
    };
    let mut r = Vec::with_capacity(p.len() * 2);
    for t in p {
        let (x, y) = turn(&cam, s, a, t[0], t[1]);
        let dx = x - t[2];
        r.push(if wrap > 0.0 { (dx + wrap / 2.0).rem_euclid(wrap) - wrap / 2.0 } else { dx });
        r.push(y - t[3]);
    }
    r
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
    pub q: Vec<f64>,
    #[serde(skip)]
    pub resid: Vec<f64>,
    pub median_px: f64,
    pub p75_px: f64,
    pub p90_px: f64,
}

const OPTS: lm::Opts = lm::Opts { soft_l1: Some(2.0), jac_scale: false };

/// soft_l1 fits (f_scale 2 px) from each start; the lowest cost wins.
pub fn fit_from(p: &[[f64; 4]], m: Model, starts: &[Vec<f64>]) -> Result<TrackFit, String> {
    if p.len() < 20 {
        return Err(format!("only {} head pairs were found; the fit needs at least 20", p.len()));
    }
    let f = |q: &[f64]| residuals(q, p, m);
    let (cost, r) = starts
        .par_iter()
        .map(|x0| {
            let r = lm::solve_opts(f, x0, OPTS);
            (lm::robust_cost(&r.fun, &OPTS), r)
        })
        .filter(|(c, _)| c.is_finite())
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("the fit did not converge")?;
    let (cam, s, u, w, a) = m.unpack(&r.x);
    let e: Vec<f64> = r.fun.chunks(2).map(|c| c[0].hypot(c[1])).collect();
    Ok(TrackFit {
        cam,
        s,
        u,
        w,
        a,
        pairs: p.len(),
        cost,
        nfev: r.nfev,
        q: r.x.clone(),
        median_px: percentile(&e, 50.0),
        p75_px: percentile(&e, 75.0),
        p90_px: percentile(&e, 90.0),
        resid: e,
    })
}

/// The grid of starts: u = 30, 50, 70 deg, w every 45 deg, a = +/-0.01; fisheye lens at the frame centre.
pub fn fit(p: &[[f64; 4]], w: usize, h: usize, m: Model) -> Result<TrackFit, String> {
    let mut starts = vec![];
    for u0 in [30.0f64, 50.0, 70.0] {
        for w0 in (0..8).map(|i| i as f64 * 45.0) {
            for a0 in [0.01, -0.01] {
                starts.push(match m {
                    Model::Equirect(_) => vec![u0.to_radians(), w0.to_radians(), a0],
                    Model::Fisheye(l) => vec![w as f64 / 2.0, h as f64 / 2.0, (w.min(h) as f64 / 2.0) / l.fwd(PI / 2.0), u0.to_radians(), w0.to_radians(), a0],
                });
            }
        }
    }
    fit_from(p, m, &starts)
}

/// One fisheye lens model fitted to the pairs.
#[derive(Clone, Debug, Serialize)]
pub struct LensFit {
    pub model: Lens,
    pub fit: TrackFit,
    /// Median miss in bins of 1/16 of the image-circle radius from the centre of the equidistant fit (None: 50 pairs or fewer).
    pub by_radius: Vec<Option<f64>>,
}

/// Fits the lens models: the equidistant model from the grid of starts, the others from the equidistant fit with
/// the frame edge at 87 deg from the lens axis and u shifted by 0, +0.2, -0.2 rad. `only`: that model (and the
/// equidistant one it starts from); None: all four. Returns the fits and the index of the lowest median miss.
pub fn fit_lenses(p: &[[f64; 4]], w: usize, h: usize, only: Option<Lens>) -> Result<(Vec<LensFit>, usize), String> {
    let eqd = fit(p, w, h, Model::Fisheye(Lens::Equidistant))?;
    let half = w.min(h) as f64 / 2.0;
    let models: Vec<Lens> = match only {
        None => Lens::ALL.to_vec(),
        Some(Lens::Equidistant) => vec![Lens::Equidistant],
        Some(l) => vec![Lens::Equidistant, l],
    };
    let Cam::Fisheye(c0) = eqd.cam else { unreachable!() };
    let r_in: Vec<f64> = p.iter().map(|t| (t[0] - c0.cx).hypot(t[1] - c0.cy)).collect();
    let mut out = vec![];
    for l in models {
        let f = if l == Lens::Equidistant {
            eqd.clone()
        } else {
            let k0 = half / l.fwd(87f64.to_radians());
            let starts: Vec<Vec<f64>> = [0.0, 0.2, -0.2].iter().map(|du| vec![c0.cx, c0.cy, k0, eqd.u + du, eqd.w, eqd.a]).collect();
            fit_from(p, Model::Fisheye(l), &starts)?
        };
        let bw = half / 16.0;
        let by_radius = (0..16)
            .map(|b| {
                let e: Vec<f64> = f.resid.iter().zip(&r_in).filter(|(_, r)| **r >= b as f64 * bw && **r < (b + 1) as f64 * bw).map(|(e, _)| *e).collect();
                (e.len() > 50).then(|| percentile(&e, 50.0))
            })
            .collect();
        out.push(LensFit { model: l, fit: f, by_radius });
    }
    let best = match only {
        Some(l) => out.iter().position(|f| f.model == l).unwrap(),
        None => (0..out.len()).min_by(|&a, &b| out[a].fit.median_px.total_cmp(&out[b].fit.median_px)).unwrap(),
    };
    Ok((out, best))
}

/// Bootstrap of the rotation axis: `n` resamples of the pairs (drawn with replacement, fixed seed), each fitted again
/// from the best fit with the same camera model (lens centre, scale and pole refitted). Returns the axis of each resample.
pub fn bootstrap_axes(p: &[[f64; 4]], m: Model, q: &[f64], n: usize, seed: u64) -> Vec<V3> {
    let mut rng = crate::slope::NpRng::new(seed);
    let draws: Vec<Vec<usize>> = (0..n).map(|_| (0..p.len()).map(|_| ((rng.uniform(0.0, 1.0) * p.len() as f64) as usize).min(p.len() - 1)).collect()).collect();
    draws
        .par_iter()
        .filter_map(|idx| {
            let sample: Vec<[f64; 4]> = idx.iter().map(|&i| p[i]).collect();
            fit_from(&sample, m, &[q.to_vec()]).ok().map(|f| f.s)
        })
        .collect()
}

#[derive(Clone, Debug, Serialize)]
pub struct GapResult {
    pub gap: usize,
    pub pairs: usize,
    /// Share of heads whose predicted position had a head within the radius.
    pub matched: f64,
    pub median_px: f64,
    pub p75_px: f64,
}

/// Rotation test over a frame gap: each head is turned by the fitted rate x gap, matched to the nearest head of the
/// frame `gap` later within `radius`, and the matched pairs are fitted again with one rotation.
pub fn gap_test(heads: &[Vec<(f64, f64)>], m: Model, q: &[f64], rate: f64, gap: usize, radius: f64) -> Option<GapResult> {
    let (cam, s, ..) = m.unpack(q);
    let na = q.len() - 1;
    let a = rate * gap as f64 * q[na].signum();
    let (mut p, mut tried) = (vec![], 0usize);
    let mut k = 0;
    while k + gap < heads.len() {
        let (h0, h1) = (&heads[k], &heads[k + gap]);
        k += 3;
        if h0.len() < 5 || h1.len() < 5 {
            continue;
        }
        tried += h0.len();
        let pr: Vec<(f64, f64)> = h0.iter().map(|&(x, y)| turn(&cam, s, a, x, y)).collect();
        for (h, j) in h0.iter().zip(nearest(h1, &pr, radius)) {
            if let Some(j) = j {
                p.push([h.0, h.1, h1[j].0, h1[j].1]);
            }
        }
    }
    if p.len() < 20 {
        return None;
    }
    let mut x0 = q.to_vec();
    x0[na] = a;
    let f = fit_from(&p, m, &[x0]).ok()?;
    Some(GapResult { gap, pairs: p.len(), matched: p.len() as f64 / tried.max(1) as f64, median_px: f.median_px, p75_px: f.p75_px })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{normalize, rotate, Equirect};

    /// Synthetic fisheye video: stars on the sphere turned about a known axis, drawn as Gaussian blobs.
    #[test]
    fn synthetic_fisheye_video_fits_back() {
        let (w, h) = (512usize, 512usize);
        let truth = Fisheye { cx: 262.0, cy: 251.0, k: 168.0, model: crate::camera::Lens::Equidistant };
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
        let d = Detect::new(1024.0, 1);
        let hs: Vec<_> = frames.windows(2).map(|f| heads(&f[0], &f[1], w, h, &d)).collect();
        let p = pairs(&hs, &d);
        assert!(p.len() > 300, "pairs {}", p.len());
        let f = fit(&p, w, h, Model::Fisheye(Lens::Equidistant)).unwrap();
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
        let d = Detect::new(1024.0, 1);
        let hs: Vec<_> = frames.windows(2).map(|f| heads(&f[0], &f[1], w, h, &d)).collect();
        let p = pairs(&hs, &d);
        let f = fit(&p, w, h, Model::Equirect(e)).unwrap();
        let sky = crate::sky::Sky::new(&f.cam, f.s, Some(f.a), None, PI);
        assert_eq!(sky.south, Some(false));
        assert!(crate::camera::angle(sky.pole, ncp).to_degrees() < 0.5, "pole off by {} deg", crate::camera::angle(sky.pole, ncp).to_degrees());
        assert!((sky.lat_deg.unwrap() - 35.0).abs() < 0.5, "latitude {:?}", sky.lat_deg);
        assert!((f.a.abs() - rate).abs() < 1e-3, "a {}", f.a);
    }

    /// Fisheye on the zenith at latitude 35 deg S: the south celestial pole is 55 deg from the lens axis,
    /// and the latitude from the stars comes back as -35 deg.
    #[test]
    fn synthetic_fisheye_latitude_from_the_stars() {
        let (w, h) = (512usize, 512usize);
        let truth = Fisheye { cx: 258.0, cy: 254.0, k: 165.0, model: Lens::Equidistant };
        let lat: f64 = -35.0;
        let pa = (90.0 - lat.abs()).to_radians();
        let scp = [pa.sin() * 0.7f64.cos(), pa.sin() * 0.7f64.sin(), pa.cos()];
        let rate = 0.05;
        let mut st = 4242u64;
        let mut rnd = || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        let stars: Vec<V3> = std::iter::repeat_with(|| {
            let z = rnd() * 0.95 + 0.05;
            let ph = rnd() * 2.0 * PI;
            normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z])
        })
        .filter(|v| crate::camera::angle(*v, scp) > 40f64.to_radians())
        .take(150)
        .collect();
        let mut frames = vec![];
        for t in 0..600 {
            let mut acc = vec![0u8; w * h];
            for v in &stars {
                // the sky turns by a positive angle about the south celestial pole
                let (x, y, th) = truth.pix(rotate(*v, scp, rate * t as f64));
                if th > 1.45 {
                    continue;
                }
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
        let d = Detect::new(1024.0, 1);
        let hs: Vec<_> = frames.windows(2).map(|f| heads(&f[0], &f[1], w, h, &d)).collect();
        let p = pairs(&hs, &d);
        let f = fit(&p, w, h, Model::Fisheye(Lens::Equidistant)).unwrap();
        let sky = crate::sky::Sky::new(&f.cam, f.s, Some(f.a), None, 1.45);
        assert_eq!(sky.south, Some(true));
        let boot = bootstrap_axes(&p, Model::Fisheye(Lens::Equidistant), &f.q, 10, 7);
        let est = crate::sky::LatEstimate::new(f.s, sky.south, &boot, String::new());
        assert!((est.deg - lat).abs() < 0.5, "latitude {} sd {}", est.deg, est.sd_deg);
        assert!(est.sd_deg.is_finite() && est.sd_deg < 0.5, "sd {}", est.sd_deg);
    }
}
