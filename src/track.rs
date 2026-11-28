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

/// Options of the frame scan.
#[derive(Clone, Debug, Default)]
pub struct ScanOpts {
    /// Regions to ignore, (x, y, w, h) in frame pixels.
    pub masks: Vec<[f64; 4]>,
}

/// Result of the frame scan, in detection-grid pixels.
pub struct Scan {
    /// Heads of difference k (frames k and k + 1); empty when either frame was dropped.
    pub heads: Vec<Vec<(f64, f64)>>,
    /// Mean gray level of each frame.
    pub means: Vec<f64>,
    /// Frames left out of head detection and of the stack (sudden brightness change, too bright, or saturated).
    pub dropped: Vec<usize>,
    pub masked_heads: usize,
    /// Heads at a spot that keeps showing a head in many frames (captions, blinking lights).
    pub static_heads: usize,
    pub w: usize,
    pub h: usize,
    /// Per-pixel maximum over the used frames of (frame - local mean), clipped at 0: the trails built here.
    pub stack: Vec<u8>,
    /// Share of pixels where the plain maximum over the used frames is brighter than the last used frame by
    /// more than 25 gray levels: near 0 when the footage builds up its own trails.
    pub new_in_max: f64,
    pub last_used: usize,
}

/// Frame minus its local mean (box of side 2r + 1), clipped at 0.
pub fn highpass(g: &[u8], w: usize, h: usize, r: usize) -> Vec<u8> {
    let mut ii = vec![0u64; (w + 1) * (h + 1)];
    for y in 0..h {
        let mut row = 0u64;
        for x in 0..w {
            row += g[y * w + x] as u64;
            ii[(y + 1) * (w + 1) + x + 1] = ii[y * (w + 1) + x + 1] + row;
        }
    }
    let mut out = vec![0u8; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, o)| {
        let (y0, y1) = (y.saturating_sub(r), (y + r + 1).min(h));
        for (x, v) in o.iter_mut().enumerate() {
            let (x0, x1) = (x.saturating_sub(r), (x + r + 1).min(w));
            let sum = ii[y1 * (w + 1) + x1] + ii[y0 * (w + 1) + x0] - ii[y0 * (w + 1) + x1] - ii[y1 * (w + 1) + x0];
            let mean = sum as f64 / ((y1 - y0) * (x1 - x0)) as f64;
            *v = (g[y * w + x] as f64 - mean).clamp(0.0, 255.0) as u8;
        }
    });
    out
}

/// Frames to drop: a sudden brightness change against the frame before, a mean far above the clip's median
/// (dawn, daylight, moon in the lens), or more than 20 % of the pixels saturated.
pub fn bright_frames(means: &[f64], saturated: &[f64]) -> Vec<usize> {
    let n = means.len();
    if n < 3 {
        return vec![];
    }
    let jumps: Vec<f64> = (1..n).map(|i| (means[i] - means[i - 1]).abs()).collect();
    let jm = percentile(&jumps, 50.0);
    let jmad = percentile(&jumps.iter().map(|j| (j - jm).abs()).collect::<Vec<_>>(), 50.0);
    let mm = percentile(means, 50.0);
    let mmad = percentile(&means.iter().map(|m| (m - mm).abs()).collect::<Vec<_>>(), 50.0);
    (0..n)
        .filter(|&i| {
            let jump = i > 0 && jumps[i - 1] > (jm + 8.0 * jmad).max(2.0);
            let level = means[i] > mm + (6.0 * mmad).max(20.0);
            jump || level || saturated[i] > 0.2
        })
        .collect()
}

/// Reads every frame twice: first the brightness of each frame, then the heads of each consecutive pair of used
/// frames and the high-pass trail stack. Frames are decoded in parallel batches at the detection grid.
pub fn scan(frames: &[PathBuf], d: &Detect, o: &ScanOpts, progress: &(dyn Fn(f32) + Sync)) -> Result<Scan, String> {
    let load = |p: &PathBuf| load_gray(p).map(|(w, h, g)| box_down(&g, w, h, d.factor));
    let stats: Vec<(usize, usize, f64, f64)> = frames
        .par_iter()
        .map(|p| {
            load(p).map(|(w, h, g)| {
                let n = g.len() as f64;
                (w, h, g.iter().map(|&v| v as f64).sum::<f64>() / n, g.iter().filter(|&&v| v >= 250).count() as f64 / n)
            })
        })
        .collect::<Result<_, _>>()?;
    let (w, h) = (stats[0].0, stats[0].1);
    if stats.iter().any(|s| (s.0, s.1) != (w, h)) {
        return Err("the frames do not all have the same size".into());
    }
    progress(0.2);
    let means: Vec<f64> = stats.iter().map(|s| s.2).collect();
    let sat: Vec<f64> = stats.iter().map(|s| s.3).collect();
    let dropped = bright_frames(&means, &sat);
    let used: Vec<bool> = (0..frames.len()).map(|i| !dropped.contains(&i)).collect();
    let r = ((6.0 * d.side / 1024.0).round() as usize).max(2);
    let masks: Vec<[f64; 4]> = o.masks.iter().map(|m| m.map(|v| v / d.factor as f64)).collect();
    let in_mask = |p: &(f64, f64)| masks.iter().any(|m| p.0 >= m[0] && p.0 < m[0] + m[2] && p.1 >= m[1] && p.1 < m[1] + m[3]);
    let mut heads_all: Vec<Vec<(f64, f64)>> = vec![];
    let mut stack = vec![0u8; w * h];
    let mut raw_max = vec![0u8; w * h];
    let mut last_raw = vec![];
    let mut last_used = 0;
    let mut masked = 0;
    let batch = 12;
    let mut prev: Option<(usize, Vec<u8>)> = None;
    let mut i = 0;
    while i < frames.len() {
        let j = (i + batch).min(frames.len());
        let g: Vec<(usize, Vec<u8>)> = (i..j).into_par_iter().map(|k| load(&frames[k]).map(|f| (k, f.2))).collect::<Result<_, _>>()?;
        let hp: Vec<Option<Vec<u8>>> = g.par_iter().map(|(k, f)| used[*k].then(|| highpass(f, w, h, r))).collect();
        for (gk, hk) in g.iter().zip(&hp) {
            if let Some(hk) = hk {
                stack.par_iter_mut().zip(hk.par_iter()).for_each(|(s, v)| *s = (*s).max(*v));
                raw_max.par_iter_mut().zip(gk.1.par_iter()).for_each(|(s, v)| *s = (*s).max(*v));
                last_raw = gk.1.clone();
                last_used = gk.0;
            }
        }
        let mut all = vec![];
        if let Some(p) = prev.take() {
            all.push(p);
        }
        all.extend(g);
        let hs: Vec<Vec<(f64, f64)>> = all
            .par_windows(2)
            .map(|p| if used[p[0].0] && used[p[1].0] { heads(&p[0].1, &p[1].1, w, h, d) } else { vec![] })
            .collect();
        for mut v in hs {
            let n0 = v.len();
            v.retain(|p| !in_mask(p));
            masked += n0 - v.len();
            heads_all.push(v);
        }
        prev = all.pop();
        i = j;
        progress(0.2 + 0.8 * i as f32 / frames.len() as f32);
    }
    // a spot that shows a head in more than 30 % of the differences is not a moving star
    let cell = (4.0 * d.side / 1024.0).max(4.0);
    let mut count: std::collections::HashMap<(i64, i64), usize> = Default::default();
    for v in &heads_all {
        let mut seen = std::collections::HashSet::new();
        for p in v {
            let c = ((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64);
            if seen.insert(c) {
                *count.entry(c).or_default() += 1;
            }
        }
    }
    let busy = heads_all.iter().filter(|v| !v.is_empty()).count();
    let lim = (busy as f64 * 0.3).max(10.0) as usize;
    let is_static = |p: &(f64, f64)| {
        let c = ((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64);
        (-1..=1).any(|dy| (-1..=1).any(|dx| count.get(&(c.0 + dx, c.1 + dy)).is_some_and(|&n| n > lim)))
    };
    let mut stat = 0;
    for v in heads_all.iter_mut() {
        let n0 = v.len();
        v.retain(|p| !is_static(p));
        stat += n0 - v.len();
    }
    let new_in_max = raw_max.iter().zip(&last_raw).filter(|(a, b)| **a as i32 - **b as i32 > 25).count() as f64 / raw_max.len() as f64;
    Ok(Scan { heads: heads_all, means, dropped, masked_heads: masked, static_heads: stat, w, h, stack, new_in_max, last_used })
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

    /// Northern sky on a wide (non-square) fisheye frame: the fixed control sky fits one rotation at every gap.
    #[test]
    fn northern_controls_on_a_wide_frame() {
        let (h, gaps) = (900usize, [5usize, 30, 90]);
        let cam = Fisheye { cx: 610.0, cy: 440.0, k: 300.0, model: Lens::Equisolid };
        let pa = (90.0f64 - 32.0).to_radians();
        let ncp = [pa.sin() * 2.0f64.cos(), pa.sin() * 2.0f64.sin(), pa.cos()];
        // the sky turns by a negative angle about the north celestial pole
        let a5 = -0.0125;
        let q = vec![cam.cx, cam.cy, cam.k, ncp[2].acos(), ncp[1].atan2(ncp[0]), a5];
        let lim = cam.theta_at(h as f64 / 2.0);
        let sky = crate::sky::Sky::new(&Cam::Fisheye(cam), ncp, Some(a5), None, lim);
        assert_eq!(sky.south, Some(false));
        let om = a5 / 5.0 * crate::camera::dot(ncp, sky.pole).signum();
        let heads = crate::slope::track_heads(&Cam::Fisheye(cam), &sky, om, 231, 0.0);
        for g in gaps {
            let r = gap_test(&heads, Model::Fisheye(Lens::Equisolid), &q, a5.abs() / 5.0, g, 40.0 * h as f64 / 2048.0).unwrap();
            assert!(r.median_px < 0.05 && r.matched > 0.9, "gap {g}: {r:?}");
        }
    }
}
