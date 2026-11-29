//! Video: trail heads from frame differences, head pairs k frames apart, the fit of one rotation about one fixed axis
//! for each fisheye lens model, and the rotation test over long frame gaps.

use crate::camera::{axis, rotate, Cam, Equirect, Fisheye, Lens, V3};
use crate::imgproc::{components, gauss_kernel, load_gray_m, percentile, sep_filter, GrayF};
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
    /// Median motion of a star between frames, detection-grid px (0 when the step was given).
    pub motion: f64,
}

impl Detect {
    /// Settings for a detection grid of the given side, frames taken as they are.
    pub fn new(side: f64, step: usize) -> Detect {
        if side > 1536.0 {
            Detect { factor: 1, side, threshold: 14.0, area_min: 8, area_max: 800, max_dist: 50.0 * side / 2048.0, step, motion: 0.0 }
        } else {
            Detect { factor: 1, side, threshold: 18.0, area_min: 3, area_max: 200, max_dist: 25.0 * side / 1024.0, step, motion: 0.0 }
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

/// Moving cloud between two frames: the sky background (the median of each block of `CLOUD_BLOCK` px, which a star
/// moving inside the block does not change) that changes by more than 3 grey levels, or 4 times the spread of the
/// change over the frame, after the change of the whole sky is taken off. Returns the cloudy blocks (grown by one
/// block) as a grid of bw x bh and the share of blocks marked.
pub const CLOUD_BLOCK: usize = 32;
pub fn cloud_blocks(prev: &[u8], cur: &[u8], w: usize, h: usize) -> (Vec<bool>, usize, f64) {
    let b = CLOUD_BLOCK;
    let (bw, bh) = (w.div_ceil(b), h.div_ceil(b));
    let med = |g: &[u8], bx: usize, by: usize| -> f64 {
        let mut hist = [0u32; 256];
        let mut n = 0;
        for y in by * b..((by + 1) * b).min(h) {
            for &v in &g[y * w + bx * b..y * w + ((bx + 1) * b).min(w)] {
                hist[v as usize] += 1;
                n += 1;
            }
        }
        let (mut c, mut k) = (0, 0);
        while k < 255 && c + hist[k] <= n / 2 {
            c += hist[k];
            k += 1;
        }
        k as f64
    };
    let dv: Vec<f64> = (0..bw * bh).into_par_iter().map(|i| med(cur, i % bw, i / bw) - med(prev, i % bw, i / bw)).collect();
    if dv.is_empty() {
        return (vec![], bw, 0.0);
    }
    let m = percentile(&dv, 50.0);
    let dev: Vec<f64> = dv.iter().map(|v| (v - m).abs()).collect();
    let lim = (4.0 * 1.4826 * percentile(&dev, 50.0)).max(3.0);
    let raw: Vec<bool> = dev.iter().map(|&v| v > lim).collect();
    let mut grown = raw.clone();
    for by in 0..bh {
        for bx in 0..bw {
            if raw[by * bw + bx] {
                for (dx, dy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1), (-1, -1), (1, 1), (-1, 1), (1, -1)] {
                    let (x, y) = (bx as i64 + dx, by as i64 + dy);
                    if x >= 0 && y >= 0 && (x as usize) < bw && (y as usize) < bh {
                        grown[y as usize * bw + x as usize] = true;
                    }
                }
            }
        }
    }
    let share = grown.iter().filter(|c| **c).count() as f64 / grown.len() as f64;
    (grown, bw, share)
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
    /// Look for the lens image circle and keep heads inside 0.95 of its radius.
    pub circle: bool,
    /// Flip every frame left to right first.
    pub mirror: bool,
}

/// One reason frames were left out, in plain words, and how many.
#[derive(Clone, Debug, Serialize)]
pub struct DropRule {
    pub rule: String,
    pub frames: usize,
}

/// The lens image circle found in the median frame (detection-grid pixels).
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Circle {
    pub cx: f64,
    pub cy: f64,
    pub r: f64,
    pub rms: f64,
    pub points: usize,
}

/// Result of the frame scan, in detection-grid pixels.
pub struct Scan {
    /// Heads of difference k (frames k and k + 1); empty when either frame was dropped.
    pub heads: Vec<Vec<(f64, f64)>>,
    pub means: Vec<f64>,
    /// Frames left out of head detection and of the stack, and why.
    pub dropped: Vec<usize>,
    pub rules: Vec<DropRule>,
    pub masked_heads: usize,
    /// Heads at a spot that keeps showing a head in many frames (captions, blinking lights).
    pub static_heads: usize,
    /// Heads outside 0.95 of the image-circle radius.
    pub outside_heads: usize,
    pub circle: Option<Circle>,
    pub w: usize,
    pub h: usize,
    /// Per-pixel maximum over the used frames of (frame - local mean), clipped at 0: the trails built here.
    pub stack: Vec<u8>,
    /// True when each frame keeps the trails of the frames before it (the footage builds up its own trails).
    pub builds_up: bool,
    /// Share of star-pixel changes between frames that are a star leaving a pixel (near 0 when trails build up).
    pub leave_share: f64,
    pub last_used: usize,
    /// Scenes of the clip: cuts and crossfades between different views (one scene for one fixed shot).
    pub scenes: crate::scenes::Scenes,
    /// Frame gap of the differences that gave the heads (1 unless the stars move little against their size).
    pub diff_gap: usize,
    /// Per difference: the share of the frame with moving cloud (over 0.5: no heads taken), and the heads left out on cloud.
    pub cloud_share: Vec<f64>,
    pub cloud_heads: usize,
    /// Cells (detection grid, side `cell`) where heads kept appearing: captions, lights.
    pub static_cells: Vec<(i64, i64)>,
    pub cell: f64,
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

/// Per-frame numbers of the first pass.
#[derive(Clone, Copy, Debug, Default)]
struct FrameStat {
    mean: f64,
    saturated: f64,
    /// Median gray level of the sky region (a disk around the frame centre).
    background: f64,
    /// Star dots in the sky region: blobs of 2 to 40 px in the high-pass image above 20.
    stars: f64,
    /// High-pass pixels that rose or fell by more than 20 against the frame before.
    rise: f64,
    fall: f64,
}

fn frame_stat(g: &[u8], hp: &[u8], prev_hp: Option<&[u8]>, w: usize, h: usize) -> FrameStat {
    let n = g.len() as f64;
    let (cx, cy, r) = (w as f64 / 2.0, h as f64 / 2.0, 0.35 * w.min(h) as f64);
    let mut bg = vec![];
    for y in (0..h).step_by(3) {
        for x in (0..w).step_by(3) {
            if (x as f64 - cx).hypot(y as f64 - cy) < r {
                bg.push(g[y * w + x] as f64);
            }
        }
    }
    // dots after a 3 x 3 median (hot pixels out): only at pixels above the threshold, where the high-pass is not clipped,
    // so hp of the median image = median - (g - hp)
    let mask: Vec<bool> = (0..w * h)
        .map(|i| {
            hp[i] > 20 && ((i % w) as f64 - cx).hypot((i / w) as f64 - cy) < r && {
                let m = crate::imgproc::median3_at(g, w, h, i % w, i / w) as i32;
                m - (g[i] as i32 - hp[i] as i32) > 20
            }
        })
        .collect();
    let stars = components(&mask, w, h).iter().filter(|c| c.0 >= 2 && c.0 <= 40).count() as f64;
    let (mut rise, mut fall) = (0.0, 0.0);
    if let Some(p) = prev_hp {
        for i in (0..g.len()).step_by(2) {
            let d = hp[i] as i32 - p[i] as i32;
            if d > 20 {
                rise += 1.0;
            } else if d < -20 {
                fall += 1.0;
            }
        }
    }
    FrameStat {
        mean: g.iter().map(|&v| v as f64).sum::<f64>() / n,
        saturated: g.iter().filter(|&&v| v >= 250).count() as f64 / n,
        background: percentile(&bg, 50.0),
        stars,
        rise,
        fall,
    }
}

/// Frames to leave out, by rule. Always: a sudden brightness change, a mean far above the clip's median, or more than
/// 20 % saturated pixels. For footage that does not build up trails also: fewer than half the star dots of the
/// clearest frames (daylight, moon, cloud, a short exposure), then a sky background far above the darkest tenth of
/// the frames left (moon, twilight, cloud glow).
fn select_frames(st: &[FrameStat], builds_up: bool) -> (Vec<usize>, Vec<DropRule>) {
    let n = st.len();
    let mut why: Vec<Option<usize>> = vec![None; n];
    if n >= 3 {
        let means: Vec<f64> = st.iter().map(|s| s.mean).collect();
        let jumps: Vec<f64> = (1..n).map(|i| (means[i] - means[i - 1]).abs()).collect();
        let jm = percentile(&jumps, 50.0);
        let jmad = percentile(&jumps.iter().map(|j| (j - jm).abs()).collect::<Vec<_>>(), 50.0);
        let mm = percentile(&means, 50.0);
        let mmad = percentile(&means.iter().map(|m| (m - mm).abs()).collect::<Vec<_>>(), 50.0);
        for i in 0..n {
            if i > 0 && jumps[i - 1] > (jm + 8.0 * jmad).max(2.0) {
                why[i] = Some(0);
            } else if means[i] > mm + (6.0 * mmad).max(20.0) {
                why[i] = Some(1);
            } else if st[i].saturated > 0.2 {
                why[i] = Some(2);
            }
        }
    }
    let mut margin = f64::NAN;
    if !builds_up && n >= 10 {
        let left: Vec<f64> = (0..n).filter(|&i| why[i].is_none()).map(|i| st[i].stars).collect();
        let star_lim = 0.5 * percentile(&left, 95.0);
        for i in 0..n {
            if why[i].is_none() && st[i].stars < star_lim {
                why[i] = Some(4);
            }
        }
        let keep: Vec<usize> = (0..n).filter(|&i| why[i].is_none()).collect();
        let bg: Vec<f64> = keep.iter().map(|&i| st[i].background).collect();
        let b10 = percentile(&bg, 10.0);
        let dark: Vec<f64> = bg.iter().copied().filter(|&b| b <= percentile(&bg, 30.0)).collect();
        let dm = percentile(&dark, 50.0);
        let dmad = percentile(&dark.iter().map(|b| (b - dm).abs()).collect::<Vec<_>>(), 50.0);
        margin = (6.0 * dmad).max(20.0);
        for &i in &keep {
            if st[i].background > b10 + margin {
                why[i] = Some(3);
            }
        }
    }
    let names = [
        "a sudden change in brightness against the frame before".to_string(),
        "a mean brightness far above the clip's median (dawn, daylight)".to_string(),
        "more than 20 % of the pixels saturated".to_string(),
        format!("sky background more than {margin:.0} gray levels above the darkest tenth of the frames left (moon, twilight, cloud glow)"),
        "fewer than half the star dots of the clearest frames (daylight, moon, cloud, short exposure)".to_string(),
    ];
    let mut rules = vec![];
    for (k, name) in names.iter().enumerate() {
        let c = why.iter().filter(|w| **w == Some(k)).count();
        if c > 0 {
            rules.push(DropRule { rule: name.clone(), frames: c });
        }
    }
    ((0..n).filter(|&i| why[i].is_some()).collect(), rules)
}

/// Lens image circle: the strongest bright-to-dark step on 720 rays out from the frame centre (median frame, blurred),
/// then an algebraic circle fit with outliers trimmed. None when the edge is not a clean circle.
pub fn find_circle(g: &[u8], w: usize, h: usize) -> Option<Circle> {
    let s = (w.min(h) as f64 / 600.0).max(1.0);
    let bl = crate::imgproc::gaussian(&GrayF::from_u8(w, h, g), s);
    let (cx0, cy0, m) = (w as f64 / 2.0, h as f64 / 2.0, w.min(h) as f64);
    let mut pts: Vec<(f64, f64)> = vec![];
    for k in 0..720 {
        let ang = k as f64 / 720.0 * std::f64::consts::TAU;
        let (c, sn) = (ang.cos(), ang.sin());
        let mut prof: Vec<(f64, f64, f32)> = vec![];
        for r in (0.27 * m) as usize..(0.6 * m) as usize {
            let (x, y) = (cx0 + r as f64 * c, cy0 + r as f64 * sn);
            if x < 0.0 || y < 0.0 || x >= w as f64 || y >= h as f64 {
                break;
            }
            prof.push((x, y, bl.d[y as usize * w + x as usize]));
        }
        if prof.len() < (0.15 * m) as usize {
            continue;
        }
        let (i, d) = (1..prof.len()).map(|i| (i, prof[i].2 - prof[i - 1].2)).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        if d < -2.0 {
            pts.push((prof[i].0, prof[i].1));
        }
    }
    let kasa = |p: &[(f64, f64)]| -> Option<(f64, f64, f64)> {
        let a: Vec<Vec<f64>> = p.iter().map(|q| vec![2.0 * q.0, 2.0 * q.1, 1.0]).collect();
        let b: Vec<f64> = p.iter().map(|q| q.0 * q.0 + q.1 * q.1).collect();
        let x = lm::lstsq(a, b)?;
        Some((x[0], x[1], (x[2] + x[0] * x[0] + x[1] * x[1]).sqrt()))
    };
    if pts.len() < 180 {
        return None;
    }
    let mut c = kasa(&pts)?;
    for _ in 0..4 {
        let d: Vec<f64> = pts.iter().map(|p| (p.0 - c.0).hypot(p.1 - c.1) - c.2).collect();
        let sd = (d.iter().map(|v| v * v).sum::<f64>() / d.len() as f64).sqrt();
        pts = pts.iter().zip(&d).filter(|(_, v)| v.abs() < 2.5 * sd + 1.0).map(|(p, _)| *p).collect();
        if pts.len() < 180 {
            return None;
        }
        c = kasa(&pts)?;
    }
    let rms = (pts.iter().map(|p| ((p.0 - c.0).hypot(p.1 - c.1) - c.2).powi(2)).sum::<f64>() / pts.len() as f64).sqrt();
    let ok = rms < 0.05 * c.2 && c.2 > 0.3 * m && c.2 < 0.7 * w.max(h) as f64 && c.0 > 0.0 && c.1 > 0.0 && c.0 < w as f64 && c.1 < h as f64;
    ok.then_some(Circle { cx: c.0, cy: c.1, r: c.2, rms, points: pts.len() })
}

/// Reads the frames twice. First pass, in order: brightness, sky background, stars and the change of the star pixels
/// against the frame before, then the frame selection, the median frame and the image circle. Second pass: the heads
/// of each consecutive pair of used frames and the high-pass trail stack. Frames are decoded in parallel batches.
pub fn scan(frames: &[PathBuf], d: &Detect, o: &ScanOpts, progress: &(dyn Fn(f32) + Sync)) -> Result<Scan, String> {
    let load = |p: &PathBuf| load_gray_m(p, o.mirror).map(|(w, h, g)| box_down(&g, w, h, d.factor));
    let r = ((6.0 * d.side / 1024.0).round() as usize).max(2);
    let batch = 12;
    let (mut w, mut h) = (0, 0);
    let mut st: Vec<FrameStat> = vec![];
    let mut thumbs: Vec<Vec<f32>> = vec![];
    let mut prev_hp: Option<Vec<u8>> = None;
    let mut i = 0;
    while i < frames.len() {
        let j = (i + batch).min(frames.len());
        let g: Vec<(usize, usize, Vec<u8>)> = frames[i..j].par_iter().map(load).collect::<Result<_, _>>()?;
        if w == 0 {
            (w, h) = (g[0].0, g[0].1);
        }
        if g.iter().any(|f| (f.0, f.1) != (w, h)) {
            return Err("the frames do not all have the same size".into());
        }
        let hps: Vec<Vec<u8>> = g.par_iter().map(|f| highpass(&f.2, w, h, r)).collect();
        let stats: Vec<FrameStat> = (0..g.len())
            .into_par_iter()
            .map(|k| {
                let prev = if k == 0 { prev_hp.as_deref() } else { Some(hps[k - 1].as_slice()) };
                frame_stat(&g[k].2, &hps[k], prev, w, h)
            })
            .collect();
        st.extend(stats);
        thumbs.extend(g.par_iter().map(|f| crate::scenes::thumb(&f.2, w, h).0).collect::<Vec<_>>());
        prev_hp = hps.into_iter().last();
        i = j;
        progress(0.3 * i as f32 / frames.len() as f32);
    }
    let shares: Vec<f64> = st.iter().skip(1).filter(|s| s.rise + s.fall > 50.0).map(|s| s.fall / (s.rise + s.fall)).collect();
    let leave_share = if shares.is_empty() { 0.0 } else { percentile(&shares, 50.0) };
    let builds_up = leave_share < 0.15;
    let (dropped, rules) = select_frames(&st, builds_up);
    let used: Vec<bool> = (0..frames.len()).map(|i| !dropped.contains(&i)).collect();
    let means: Vec<f64> = st.iter().map(|s| s.mean).collect();
    let circle = if o.circle {
        // the lens edge stands out best against a bright sky: the brightest frames (twilight, day) when the clip
        // has some, else a spread of the used frames
        let mm = percentile(&means, 50.0);
        let mut by_mean: Vec<usize> = (0..frames.len()).collect();
        by_mean.sort_by(|a, b| means[*b].total_cmp(&means[*a]));
        let bright: Vec<usize> = by_mean.iter().copied().take(15).filter(|&i| means[i] > mm + 20.0).collect();
        let u: Vec<usize> = (0..frames.len()).filter(|&i| used[i]).collect();
        let spread: Vec<usize> = (0..u.len().min(31)).map(|k| u[k * u.len() / u.len().min(31).max(1)]).collect();
        let median_circle = |pick: &[usize]| -> Result<Option<Circle>, String> {
            let g: Vec<Vec<u8>> = pick.par_iter().map(|&k| load(&frames[k]).map(|f| f.2)).collect::<Result<_, _>>()?;
            let mut med = vec![0u8; w * h];
            med.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
                let mut v = vec![0u8; g.len()];
                for (x, o) in row.iter_mut().enumerate() {
                    for (k, f) in g.iter().enumerate() {
                        v[k] = f[y * w + x];
                    }
                    let mid = v.len() / 2;
                    *o = *v.select_nth_unstable(mid).1;
                }
            });
            Ok(find_circle(&med, w, h))
        };
        // both candidates; the edge that fits a circle more closely wins
        let mut cands = vec![median_circle(&spread)?];
        if bright.len() >= 5 {
            cands.push(median_circle(&bright)?);
        }
        cands.into_iter().flatten().min_by(|a, b| (a.rms / a.r).total_cmp(&(b.rms / b.r)))
    } else {
        None
    };
    progress(0.35);
    let masks: Vec<[f64; 4]> = o.masks.iter().map(|m| m.map(|v| v / d.factor as f64)).collect();
    let in_mask = |p: &(f64, f64)| masks.iter().any(|m| p.0 >= m[0] && p.0 < m[0] + m[2] && p.1 >= m[1] && p.1 < m[1] + m[3]);
    let outside = |p: &(f64, f64)| circle.is_some_and(|c| (p.0 - c.cx).hypot(p.1 - c.cy) >= 0.95 * c.r);
    // heads of frame k + 1: the positive difference of frames k + 1 - g and k + 1 (entries before g - 1 stay empty)
    let pass = |g: usize| -> Result<(Vec<Vec<(f64, f64)>>, Vec<u8>, usize, usize, usize, Vec<f64>, usize), String> {
        let mut heads_all: Vec<Vec<(f64, f64)>> = vec![vec![]; g - 1];
        let mut cloud: Vec<f64> = vec![0.0; g - 1];
        let mut clouded = 0;
        let mut stack = vec![0u8; w * h];
        let mut last_used = 0;
        let (mut masked, mut out_c) = (0, 0);
        let mut prev: Vec<(usize, Vec<u8>)> = vec![];
        let mut i = 0;
        while i < frames.len() {
            let j = (i + batch).min(frames.len());
            let g2: Vec<(usize, Vec<u8>)> = (i..j).into_par_iter().map(|k| load(&frames[k]).map(|f| (k, f.2))).collect::<Result<_, _>>()?;
            let hp: Vec<Option<Vec<u8>>> = g2.par_iter().map(|(k, f)| used[*k].then(|| highpass(f, w, h, r))).collect();
            for (gk, hk) in g2.iter().zip(&hp) {
                if let Some(hk) = hk {
                    stack.par_iter_mut().zip(hk.par_iter()).for_each(|(s, v)| *s = (*s).max(*v));
                    last_used = gk.0;
                }
            }
            let mut all = std::mem::take(&mut prev);
            all.extend(g2);
            // heads on moving cloud are left out; a difference with most of the sky clouded gives none
            let hs: Vec<(Vec<(f64, f64)>, f64, usize)> = all
                .par_windows(g + 1)
                .map(|p| {
                    if !(used[p[0].0] && used[p[g].0]) {
                        return (vec![], 0.0, 0);
                    }
                    let mut v = heads(&p[0].1, &p[g].1, w, h, d);
                    let (cb, bw, share) = cloud_blocks(&p[0].1, &p[g].1, w, h);
                    if share > 0.5 {
                        let n = v.len();
                        return (vec![], share, n);
                    }
                    let n0 = v.len();
                    v.retain(|q| !cb[(q.1 as usize / CLOUD_BLOCK) * bw + q.0 as usize / CLOUD_BLOCK]);
                    let n = n0 - v.len();
                    (v, share, n)
                })
                .collect();
            for (mut v, share, nc) in hs {
                cloud.push(share);
                clouded += nc;
                let n0 = v.len();
                v.retain(|p| !in_mask(p));
                masked += n0 - v.len();
                let n1 = v.len();
                v.retain(|p| !outside(p));
                out_c += n1 - v.len();
                heads_all.push(v);
            }
            let keep = all.len().min(g);
            prev = all.split_off(all.len() - keep);
            i = j;
            progress(0.35 + 0.65 * i as f32 / frames.len() as f32);
        }
        Ok((heads_all, stack, last_used, masked, out_c, cloud, clouded))
    };
    // stars that move little against their own size leave weak differences between neighbouring frames: while the
    // differences find under a quarter of the star dots, the frame gap doubles (up to 8)
    let used_n = used.iter().filter(|u| **u).count().max(1) as f64;
    let dots = st.iter().zip(&used).filter(|(_, u)| **u).map(|(s, _)| s.stars).sum::<f64>() / used_n;
    let mut gap = 1;
    let mut best = pass(1)?;
    loop {
        let per = best.0.iter().map(|v| v.len()).sum::<usize>() as f64 / used_n;
        if builds_up || dots < 5.0 || per >= 0.25 * dots || gap >= 8 {
            break;
        }
        let next = pass(gap * 2)?;
        if next.0.iter().map(|v| v.len()).sum::<usize>() as f64 / used_n <= per {
            break;
        }
        gap *= 2;
        best = next;
    }
    let (mut heads_all, stack, last_used, masked, out_c, cloud_share, cloud_heads) = best;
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
    let static_cells: Vec<(i64, i64)> = count.iter().filter(|(_, &n)| n > lim).map(|(c, _)| *c).collect();
    let mut stat = 0;
    for v in heads_all.iter_mut() {
        let n0 = v.len();
        v.retain(|p| !is_static(p));
        stat += n0 - v.len();
    }
    Ok(Scan {
        heads: heads_all,
        means,
        dropped,
        rules,
        masked_heads: masked,
        static_heads: stat,
        outside_heads: out_c,
        circle,
        w,
        h,
        stack,
        builds_up,
        leave_share,
        last_used,
        static_cells,
        cell,
        scenes: crate::scenes::split(&thumbs, 10),
        diff_gap: gap,
        cloud_share,
        cloud_heads,
    })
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
        let c = heads.get(k + 2 * d.step);
        k += 3;
        if a.len() < 5 || b.len() < 5 {
            continue;
        }
        let back = nearest(a, b, d.max_dist);
        for (i, (p, j)) in a.iter().zip(nearest(b, a, d.max_dist)).enumerate() {
            let Some(j) = j else { continue };
            // the match must be mutual
            if back[j] != Some(i) {
                continue;
            }
            let q = b[j];
            // a star moves smoothly: the same step again must land on a head near q + (q - p); a random
            // neighbour does not. Without heads at k + 2 step the pair is kept.
            if let Some(c) = c.filter(|c| c.len() >= 5) {
                let pred = (2.0 * q.0 - p.0, 2.0 * q.1 - p.1);
                let tol = 1.0 + 0.3 * (q.0 - p.0).hypot(q.1 - p.1);
                if !c.iter().any(|r| (r.0 - pred.0).hypot(r.1 - pred.1) < tol) {
                    continue;
                }
            }
            out.push([p.0, p.1, q.0, q.1]);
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
            Model::Fisheye(l) => {
                // full vector: cx, cy, k, the rule's extra parameters, u, w, a
                let e = l.extra();
                let model = l.with(&q[3..3 + e]);
                // the scale enters only as |k|: a negative k is the same lens turned half a turn about its centre
                (Cam::Fisheye(Fisheye { cx: q[0], cy: q[1], k: q[2].abs(), model }), axis(q[3 + e], q[4 + e]), q[3 + e], q[4 + e], q[5 + e])
            }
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
        Cam::Panorama(p) => p.pix(v),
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
    /// Pairs kept in the last refit (misses under 3 x the median, at least 1.5 px).
    pub inliers: usize,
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

/// How mismatched pairs are left out before the refit: 0 none, 1 against the median miss of all pairs, 2 against the
/// median miss of the pairs at a similar distance from the centre of the pairs (8 rings). Set by the latitude study.
pub static TRIM_MODE: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(2);

const OPTS: lm::Opts = lm::Opts { soft_l1: Some(2.0), jac_scale: false };

/// soft_l1 fits (f_scale 2 px) from each start; the lowest cost wins.
/// Parameters held fixed in a fit: the lens centre (fisheye) and the turn per pair.
#[derive(Clone, Copy, Debug, Default)]
pub struct Hold {
    pub center: Option<(f64, f64)>,
    pub turn: Option<f64>,
    /// Lens scale k (fisheye), detection-grid px.
    pub scale: Option<f64>,
    /// The rule's extra lens parameters held at their start values.
    pub extras: bool,
}

impl Hold {
    /// Indices of the free parameters in the full vector.
    fn free(&self, m: Model, n: usize) -> Vec<usize> {
        (0..n)
            .filter(|&i| {
                let fish = matches!(m, Model::Fisheye(_));
                let extra = match m {
                    Model::Fisheye(l) => l.extra(),
                    _ => 0,
                };
                !(fish && self.center.is_some() && i < 2) && !(fish && self.scale.is_some() && i == 2) && !(fish && self.extras && i >= 3 && i < 3 + extra) && !(self.turn.is_some() && i == n - 1)
            })
            .collect()
    }
    fn expand(&self, m: Model, full0: &[f64], free: &[usize], q: &[f64]) -> Vec<f64> {
        let mut x = full0.to_vec();
        if let (Model::Fisheye(_), Some(c)) = (m, self.center) {
            x[0] = c.0;
            x[1] = c.1;
        }
        if let Some(a) = self.turn {
            let n = x.len();
            x[n - 1] = a;
        }
        if let (Model::Fisheye(_), Some(k)) = (m, self.scale) {
            x[2] = k;
        }
        for (k, &i) in free.iter().enumerate() {
            x[i] = q[k];
        }
        x
    }
}

pub fn fit_from(p: &[[f64; 4]], m: Model, starts: &[Vec<f64>]) -> Result<TrackFit, String> {
    fit_held(p, m, Hold::default(), starts)
}

/// soft_l1 fits from each start (full parameter vectors) with the held parameters fixed; the lowest cost wins.
/// A fisheye fit is kept only with its centre within one span of the pairs' extent and k between 0.02 and 20 spans.
fn sane(m: Model, x: &[f64], p: &[[f64; 4]]) -> bool {
    let Model::Fisheye(_) = m else { return true };
    let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for q in p {
        (x0, x1, y0, y1) = (x0.min(q[0]), x1.max(q[0]), y0.min(q[1]), y1.max(q[1]));
    }
    let span = (x1 - x0).max(y1 - y0).max(1.0);
    let k = x[2].abs();
    x[0] > x0 - span && x[0] < x1 + span && x[1] > y0 - span && x[1] < y1 + span && k > 0.02 * span && k < 20.0 * span && x.iter().all(|v| v.is_finite())
}

pub fn fit_held(p: &[[f64; 4]], m: Model, hold: Hold, starts: &[Vec<f64>]) -> Result<TrackFit, String> {
    if p.len() < 20 {
        return Err(format!("only {} star pairs were found; the fit needs at least 20 (the stars are too few, too faint or move too little in this footage)", p.len()));
    }
    let n = starts[0].len();
    let free = hold.free(m, n);
    let (cost, x, r) = starts
        .par_iter()
        .map(|x0| {
            let f = |q: &[f64]| residuals(&hold.expand(m, x0, &free, q), p, m);
            let q0: Vec<f64> = free.iter().map(|&i| x0[i]).collect();
            let r = lm::solve_opts(f, &q0, OPTS);
            (lm::robust_cost(&r.fun, &OPTS), hold.expand(m, x0, &free, &r.x), r)
        })
        .filter(|(c, x, _)| c.is_finite() && sane(m, x, p))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("the fit did not converge")?;
    // mismatched pairs still pull a soft-L1 fit (they move the pole away from the equator): fit again twice on the
    // pairs that miss by less than 3 x the median (at least 1.5 px)
    let (mut x, mut nfev, mut inliers) = (x, r.nfev, p.len());
    let mode = TRIM_MODE.load(std::sync::atomic::Ordering::Relaxed);
    for _ in 0..if mode == 0 { 0 } else { 2 } {
        let e: Vec<f64> = residuals(&x, p, m).chunks(2).map(|c| c[0].hypot(c[1])).collect();
        let keep: Vec<[f64; 4]> = if mode == 2 {
            // ring of each pair by its distance from the centre of the pairs
            let (mx, my) = (p.iter().map(|q| q[0]).sum::<f64>() / p.len() as f64, p.iter().map(|q| q[1]).sum::<f64>() / p.len() as f64);
            let r: Vec<f64> = p.iter().map(|q| (q[0] - mx).hypot(q[1] - my)).collect();
            let rmax = r.iter().cloned().fold(0.0, f64::max).max(1e-9);
            let ring = |v: f64| ((v / rmax * 8.0) as usize).min(7);
            let lims: Vec<f64> = (0..8)
                .map(|k| {
                    let v: Vec<f64> = e.iter().zip(&r).filter(|(_, rr)| ring(**rr) == k).map(|(e, _)| *e).collect();
                    if v.len() < 30 { f64::INFINITY } else { (3.0 * percentile(&v, 50.0)).max(1.5) }
                })
                .collect();
            p.iter().zip(&e).zip(&r).filter(|((_, e), rr)| **e < lims[ring(**rr)]).map(|((q, _), _)| *q).collect()
        } else {
            let lim = (3.0 * percentile(&e, 50.0)).max(1.5);
            p.iter().zip(&e).filter(|(_, e)| **e < lim).map(|(q, _)| *q).collect()
        };
        if keep.len() < 20 || keep.len() == inliers {
            break;
        }
        inliers = keep.len();
        let x0 = x.clone();
        let f = |q: &[f64]| residuals(&hold.expand(m, &x0, &free, q), &keep, m);
        let q0: Vec<f64> = free.iter().map(|&i| x0[i]).collect();
        let r2 = lm::solve_opts(f, &q0, OPTS);
        nfev += r2.nfev;
        let x2 = hold.expand(m, &x0, &free, &r2.x);
        if sane(m, &x2, p) {
            x = x2;
        }
    }
    if let Model::Fisheye(_) = m {
        x[2] = x[2].abs();
    }
    let fun = residuals(&x, p, m);
    let cost = if inliers == p.len() { cost } else { lm::robust_cost(&fun, &OPTS) };
    let (cam, s, u, w, a) = m.unpack(&x);
    let e: Vec<f64> = fun.chunks(2).map(|c| c[0].hypot(c[1])).collect();
    Ok(TrackFit {
        cam,
        s,
        u,
        w,
        a,
        pairs: p.len(),
        inliers,
        cost,
        nfev,
        q: x,
        median_px: percentile(&e, 50.0),
        p75_px: percentile(&e, 75.0),
        p90_px: percentile(&e, 90.0),
        resid: e,
    })
}

/// The grid of starts: u = 30, 50, 70 deg, w every 45 deg, a = +/-0.01; fisheye lens at the frame centre.
pub fn fit(p: &[[f64; 4]], w: usize, h: usize, m: Model) -> Result<TrackFit, String> {
    fit_circle(p, w, h, m, None, Hold::default())
}

/// The grid of starts, with the lens centre at the image circle and its edge at 90 deg when the circle is known.
pub fn fit_circle(p: &[[f64; 4]], w: usize, h: usize, m: Model, circle: Option<(f64, f64, f64)>, hold: Hold) -> Result<TrackFit, String> {
    let mut starts = vec![];
    // a wide frame without an image circle may come from an ordinary lens: also fields of 60, 90 and 120 deg
    let wide = w.max(h) as f64 / w.min(h) as f64 > 1.2;
    let fields: Vec<Option<f64>> = match (m, circle, wide) {
        (Model::Fisheye(_), None, true) => vec![None, Some(60.0), Some(90.0), Some(120.0)],
        _ => vec![None],
    };
    for fov in &fields {
        for u0 in [30.0f64, 50.0, 70.0] {
            for w0 in (0..8).map(|i| i as f64 * 45.0) {
                for a0 in [0.01, -0.01] {
                    starts.push(match m {
                        Model::Equirect(_) => vec![u0.to_radians(), w0.to_radians(), a0],
                        Model::Fisheye(l) => {
                            let half = w.min(h) as f64 / 2.0;
                            let (cx, cy, k) = match (circle, fov) {
                                (Some((cx, cy, r)), _) => (cx, cy, r / l.fwd(PI / 2.0)),
                                (None, None) => (w as f64 / 2.0, h as f64 / 2.0, half / l.fwd((PI / 2.0).min(l.max_theta()))),
                                (None, Some(f)) => (w as f64 / 2.0, h as f64 / 2.0, half / l.fwd((f / 2.0).to_radians())),
                            };
                            let mut v = vec![cx, cy, k];
                            v.extend(l.params());
                            v.extend([u0.to_radians(), w0.to_radians(), a0]);
                            v
                        }
                    });
                }
            }
        }
    }
    if let Some(a) = hold.turn {
        // a held turn has a known size but either sign
        for s in starts.iter_mut().skip(1).step_by(2) {
            let n = s.len();
            s[n - 1] = -a;
        }
        let pos = fit_held(p, m, Hold { turn: Some(a.abs()), ..hold }, &starts.iter().step_by(2).cloned().collect::<Vec<_>>());
        let neg = fit_held(p, m, Hold { turn: Some(-a.abs()), ..hold }, &starts.iter().skip(1).step_by(2).cloned().collect::<Vec<_>>());
        return match (pos, neg) {
            (Ok(x), Ok(y)) => Ok(if x.cost <= y.cost { x } else { y }),
            (x, y) => x.or(y),
        };
    }
    fit_held(p, m, hold, &starts)
}

/// One fisheye lens model fitted to the pairs.
#[derive(Clone, Debug, Serialize)]
pub struct LensFit {
    pub model: Lens,
    pub fit: TrackFit,
    /// Median miss in bins of 1/16 of the image-circle radius from the centre of the equidistant fit (None: 50 pairs or fewer).
    pub by_radius: Vec<Option<f64>>,
}

/// Fits the lens rules: the equidistant rule from the grid of starts, the others from the equidistant fit, with the
/// frame edge at 87 deg (90 deg on a found image circle) and at fields of 60, 90, 120 and 180 deg, and u shifted by 0,
/// +0.2 and -0.2 rad. `only`: that rule (and the equidistant one it starts from); None: all of them, and the pick is
/// the lowest median miss with each extra lens parameter asked to lower it by 5 %. Returns the fits and the pick.
pub fn fit_lenses(p: &[[f64; 4]], w: usize, h: usize, only: Option<Lens>, circle: Option<(f64, f64, f64)>, hold: Hold) -> Result<(Vec<LensFit>, usize), String> {
    let eqd_r = fit_circle(p, w, h, Model::Fisheye(Lens::Equidistant), circle, hold);
    if p.len() < 20 {
        return Err(eqd_r.err().unwrap_or_default());
    }
    let half = circle.map_or(w.min(h) as f64 / 2.0, |c| c.2);
    let models: Vec<Lens> = match only {
        None => Lens::ALL.to_vec(),
        Some(l) if l.same_rule(Lens::Equidistant) => vec![Lens::Equidistant],
        Some(l) => vec![Lens::Equidistant, l],
    };
    // without an equidistant fit to start from, every rule runs its own grid of starts
    let eqd = match eqd_r {
        Ok(e) => e,
        Err(_) => {
            let fits: Vec<LensFit> = models
                .par_iter()
                .filter_map(|&l| fit_circle(p, w, h, Model::Fisheye(l), circle, hold).ok().map(|f| (l, f)))
                .map(|(l, f)| LensFit { model: match f.cam { Cam::Fisheye(c) => c.model, _ => l }, fit: f, by_radius: vec![None; 16] })
                .collect();
            if fits.is_empty() {
                return Err("no lens rule gave a fit".into());
            }
            let best = match only {
                Some(l) => fits.iter().position(|f| f.model.same_rule(l)).ok_or("the chosen lens rule gave no fit")?,
                None => (0..fits.len()).min_by(|&a, &b| fits[a].score().total_cmp(&fits[b].score())).unwrap(),
            };
            return Ok((fits, best));
        }
    };
    let Cam::Fisheye(c0) = eqd.cam else { unreachable!() };
    let r_in: Vec<f64> = p.iter().map(|t| (t[0] - c0.cx).hypot(t[1] - c0.cy)).collect();
    let fits: Vec<Result<LensFit, String>> = models
        .par_iter()
        .map(|&l| {
            let f = if l.same_rule(Lens::Equidistant) {
                eqd.clone()
            } else {
                let edge = if circle.is_some() { PI / 2.0 } else { 87f64.to_radians() };
                let mut ks = vec![];
                if edge < l.max_theta() {
                    ks.push(half / l.fwd(edge));
                }
                for fov in [60.0f64, 90.0, 120.0, 180.0] {
                    let t = (fov / 2.0).to_radians();
                    if t < l.max_theta() {
                        ks.push(half / l.fwd(t));
                    }
                }
                let mut starts = vec![];
                // the equidistant solution itself, with the scale matched at 60 deg (exact for rules that contain it)
                let t60 = 60f64.to_radians();
                let l0 = l.with(&vec![0.0; l.extra()]);
                let mut v = vec![c0.cx, c0.cy, c0.k * t60 / l0.fwd(t60)];
                v.extend(vec![0.0; l.extra()]);
                v.extend([eqd.u, eqd.w, eqd.a]);
                starts.push(v);
                for &k0 in &ks {
                    for du in [0.0, 0.2, -0.2] {
                        let mut v = vec![c0.cx, c0.cy, k0];
                        v.extend(l.params());
                        v.extend([eqd.u + du, eqd.w, eqd.a]);
                        starts.push(v);
                    }
                }
                let from_eqd = fit_held(p, Model::Fisheye(l), Hold { turn: hold.turn.map(|_| eqd.a), ..hold }, &starts);
                // a normal lens with no image circle also runs its own grid of starts with the centre held at the frame
                // centre, then freed: a field facing the equator has near straight trails, and the equidistant centre
                // (and its pole) can lie far off the frame
                let from_centre = (circle.is_none() && hold.center.is_none() && matches!(l, Lens::Rectilinear | Lens::Brown { .. }))
                    .then(|| fit_circle(p, w, h, Model::Fisheye(l), None, Hold { center: Some((w as f64 / 2.0, h as f64 / 2.0)), ..hold }).and_then(|g| fit_held(p, Model::Fisheye(l), hold, &[g.q.clone()])))
                    .and_then(|r| r.ok());
                match (from_eqd, from_centre) {
                    (Ok(a), Some(b)) => if b.median_px < a.median_px { b } else { a },
                    (Ok(a), None) => a,
                    (Err(_), Some(b)) => b,
                    (Err(e), None) => return Err(e),
                }
            };
            let bw = half / 16.0;
            let by_radius = (0..16)
                .map(|b| {
                    let e: Vec<f64> = f.resid.iter().zip(&r_in).filter(|(_, r)| **r >= b as f64 * bw && **r < (b + 1) as f64 * bw).map(|(e, _)| *e).collect();
                    (e.len() > 50).then(|| percentile(&e, 50.0))
                })
                .collect();
            let model = match f.cam {
                Cam::Fisheye(c) => c.model,
                _ => l,
            };
            Ok(LensFit { model, fit: f, by_radius })
        })
        .collect();
    // a rule with no sane fit is left out; the others still compare
    let out: Vec<LensFit> = fits.into_iter().filter_map(|f| f.ok()).collect();
    if out.is_empty() {
        return Err("no lens rule gave a fit".into());
    }
    // with no image circle, a lens centre more than half the frame outside the frame is not picked while another rule
    // keeps it nearer
    let near = |f: &LensFit| {
        let Cam::Fisheye(c) = f.fit.cam else { return true };
        circle.is_some() || (c.cx >= -0.5 * w as f64 && c.cx <= 1.5 * w as f64 && c.cy >= -0.5 * h as f64 && c.cy <= 1.5 * h as f64)
    };
    let pool: Vec<usize> = if out.iter().any(near) { (0..out.len()).filter(|&i| near(&out[i])).collect() } else { (0..out.len()).collect() };
    let best = match only {
        Some(l) => out.iter().position(|f| f.model.same_rule(l)).ok_or("the chosen lens rule gave no fit")?,
        None => pool.into_iter().min_by(|&a, &b| out[a].score().total_cmp(&out[b].score())).unwrap(),
    };
    Ok((out, best))
}

impl LensFit {
    /// Bayesian information criterion of the fit, with the scale of the misses taken from the median miss:
    /// 2n residuals (x and y of n pairs) give 4n ln(median miss) + (extra lens parameters) ln(2n). Lower is better.
    /// An extra parameter is kept when it lowers the miss by more than chance does with that many pairs.
    pub fn score(&self) -> f64 {
        let n = self.fit.pairs.max(1) as f64;
        4.0 * n * self.fit.median_px.max(1e-9).ln() + self.model.extra() as f64 * (2.0 * n).ln()
    }
}

/// Pairs matched by the predicted position: each head of entry k turned by `a_step` about `s` is matched to the nearest
/// head of entry k + step within `radius`, mutual (sparse cadence: stars move further than the pair distance between
/// frames; Kapali et al., 2025, Sec. 4.2.1, cadence up to 15 min).
pub fn predicted_pairs(heads: &[Vec<(f64, f64)>], d: &Detect, cam: &Cam, s: V3, a_step: f64, radius: f64) -> Vec<[f64; 4]> {
    let mut out = vec![];
    let mut k = 0;
    while k + d.step < heads.len() {
        let (a, b) = (&heads[k], &heads[k + d.step]);
        k += 3;
        if a.len() < 5 || b.len() < 5 {
            continue;
        }
        let pred: Vec<(f64, f64)> = a.iter().map(|p| turn(cam, s, a_step, p.0, p.1)).collect();
        let fwd = nearest(b, &pred, radius);
        let back = nearest(&pred, b, radius);
        for (i, j) in fwd.iter().enumerate() {
            if let Some(j) = *j {
                if back[j] == Some(i) {
                    out.push([a[i].0, a[i].1, b[j].0, b[j].1]);
                }
            }
        }
    }
    out
}

/// Pole of each of `n` windows of the heads (equal numbers of entries), fitted from the window's pairs with `hold`
/// (the lens held) from `q`: (first entry, end entry, visible pole). Windows with fewer than 300 pairs are left out.
pub fn window_poles(heads: &[Vec<(f64, f64)>], d: &Detect, m: Model, hold: Hold, q: &[f64], n: usize) -> Vec<(usize, usize, V3)> {
    let nh = heads.len();
    (0..n)
        .filter_map(|k| {
            let (a, b) = (k * nh / n, ((k + 1) * nh / n).min(nh));
            let p = pairs(&heads[a..b], d);
            if p.len() < 300 {
                return None;
            }
            let f = fit_held(&p, m, hold, &[q.to_vec()]).ok()?;
            Some((a, b, if f.s[2] >= 0.0 { f.s } else { crate::camera::scale(f.s, -1.0) }))
        })
        .collect()
}

/// Bootstrap of the rotation axis: `n` resamples of the pairs (drawn with replacement, fixed seed), each fitted again
/// from the best fit with the same camera model (lens centre, scale and pole refitted). Returns the axis of each resample.
pub fn bootstrap_axes(p: &[[f64; 4]], m: Model, hold: Hold, q: &[f64], n: usize, seed: u64) -> Vec<V3> {
    let mut rng = crate::slope::NpRng::new(seed);
    let draws: Vec<Vec<usize>> = (0..n).map(|_| (0..p.len()).map(|_| ((rng.uniform(0.0, 1.0) * p.len() as f64) as usize).min(p.len() - 1)).collect()).collect();
    draws
        .par_iter()
        .filter_map(|idx| {
            let sample: Vec<[f64; 4]> = idx.iter().map(|&i| p[i]).collect();
            fit_held(&sample, m, hold, &[q.to_vec()]).ok().map(|f| f.s)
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
/// `frame`: (w, h) of the detection grid; a head whose predicted place lies outside it is not tried (the star left
/// the frame), so a narrow field does not count leaving stars as misses.
pub fn gap_test(heads: &[Vec<(f64, f64)>], m: Model, q: &[f64], rate: f64, gap: usize, radius: f64, frame: Option<(f64, f64)>) -> Option<GapResult> {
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
        let inside = |p: &(f64, f64)| frame.is_none_or(|(w, h)| p.0 >= radius && p.1 >= radius && p.0 < w - radius && p.1 < h - radius);
        let (h0, pr): (Vec<(f64, f64)>, Vec<(f64, f64)>) = h0.iter().map(|&(x, y)| ((x, y), turn(&cam, s, a, x, y))).filter(|(_, p)| inside(p)).unzip();
        tried += h0.len();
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
    #[test]
    fn moving_cloud_is_masked_moving_stars_are_not() {
        let (w, h) = (640, 480);
        let mut rng = crate::slope::NpRng::new(3);
        let stars: Vec<(usize, usize)> = (0..1500).map(|_| ((rng.uniform(5.0, 630.0)) as usize, (rng.uniform(5.0, 470.0)) as usize)).collect();
        let frame = |shift: usize, cloud: Option<usize>| {
            let mut g = vec![20u8; w * h];
            for &(x, y) in &stars {
                for (dx, dy) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    g[(y + dy) * w + (x + shift + dx).min(w - 1)] = 200;
                }
            }
            if let Some(cx) = cloud {
                for y in 100..300 {
                    for x in cx..(cx + 200).min(w) {
                        g[y * w + x] = 45;
                    }
                }
            }
            g
        };
        let (_, _, s) = cloud_blocks(&frame(0, None), &frame(3, None), w, h);
        assert!(s < 0.01, "stars alone: {s}");
        let (cb, bw, s) = cloud_blocks(&frame(0, Some(100)), &frame(3, Some(160)), w, h);
        assert!(s > 0.05 && s < 0.5, "cloud: {s}");
        assert!(cb[(200 / CLOUD_BLOCK) * bw + 130 / CLOUD_BLOCK] && !cb[(420 / CLOUD_BLOCK) * bw + 600 / CLOUD_BLOCK]);
    }


    #[test]
    fn predicted_pairs_follow_fast_stars() {
        // stars turning 5 deg per frame about a pole near the lens axis: up to ~30 px per frame, beyond the pair distance
        let cam = Fisheye { cx: 512.0, cy: 512.0, k: 330.0, model: Lens::Equidistant };
        let pole = normalize([0.2, 0.1, 1.0]);
        let mut rng = crate::slope::NpRng::new(4);
        let stars: Vec<V3> = (0..250)
            .map(|_| {
                let z = rng.uniform(0.3, 1.0);
                let ph = rng.uniform(0.0, std::f64::consts::TAU);
                [(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]
            })
            .collect();
        let a = 5f64.to_radians();
        let heads: Vec<Vec<(f64, f64)>> = (0..10)
            .map(|t| stars.iter().map(|&v| crate::camera::rotate(v, pole, a * t as f64)).filter(|v| v[2] > 0.05).map(|v| { let p = cam.pix(v); (p.0, p.1) }).collect())
            .collect();
        let d = Detect { step: 1, ..Detect::new(1024.0, 1) };
        // the true rotation, slightly off (as from a first fit)
        let s2 = normalize([0.21, 0.1, 1.0]);
        let p = predicted_pairs(&heads, &d, &Cam::Fisheye(cam), s2, a * 1.01, 3.0);
        assert!(p.len() > 300, "{}", p.len());
        // each pair is one star one frame apart: the turn about the true pole is a
        let ok = p.iter().filter(|q| {
            let (v0, v1) = (cam.ray(q[0], q[1]), cam.ray(q[2], q[3]));
            (crate::camera::angle(v0, pole) - crate::camera::angle(v1, pole)).abs() < 0.01
        }).count();
        assert!(ok as f64 > 0.98 * p.len() as f64, "{ok} of {}", p.len());
    }

    #[test]
    fn window_poles_see_a_move() {
        // 400 stars turning 0.3 deg per frame; after frame 40 the camera tips by 2 deg
        let cam = Fisheye { cx: 512.0, cy: 512.0, k: 330.0, model: Lens::Equidistant };
        let pole = normalize([0.8, 0.0, 0.6]);
        let tip = 2f64.to_radians();
        let mut rng = crate::slope::NpRng::new(9);
        let stars: Vec<V3> = (0..400)
            .map(|_| {
                let z = rng.uniform(0.15, 1.0);
                let ph = rng.uniform(0.0, std::f64::consts::TAU);
                [(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]
            })
            .collect();
        let a = 0.3f64.to_radians();
        let heads: Vec<Vec<(f64, f64)>> = (0..120)
            .map(|t| {
                stars
                    .iter()
                    .map(|&v| {
                        let v = crate::camera::rotate(v, pole, a * t as f64);
                        if t >= 60 { crate::camera::rotate(v, [0.0, 1.0, 0.0], tip) } else { v }
                    })
                    .filter(|v| v[2] > 0.05)
                    .map(|v| {
                        let p = cam.pix(v);
                        (p.0, p.1)
                    })
                    .collect()
            })
            .collect();
        let d = Detect { step: 2, ..Detect::new(1024.0, 2) };
        let mut q = vec![cam.cx, cam.cy, cam.k];
        q.extend([pole[2].acos(), pole[1].atan2(pole[0]), 2.0 * a]);
        let hold = Hold { center: Some((cam.cx, cam.cy)), scale: Some(cam.k), extras: true, turn: None };
        let w = window_poles(&heads, &d, Model::Fisheye(Lens::Equidistant), hold, &q, 2);
        assert_eq!(w.len(), 2);
        let moved = crate::camera::angle(w[0].2, w[1].2).to_degrees();
        assert!((moved - 2.0).abs() < 0.3, "{moved}");
    }

    #[test]
    fn too_few_pairs_say_why() {
        let p: Vec<[f64; 4]> = (0..10).map(|i| [100.0 + i as f64, 100.0, 101.0 + i as f64, 100.0]).collect();
        let e = fit_lenses(&p, 460, 258, None, None, Hold::default()).unwrap_err();
        assert!(e.starts_with("only 10 star pairs were found"), "{e}");
    }

    #[test]
    fn pairs_need_smooth_motion() {
        let d = Detect { step: 1, ..Detect::new(1024.0, 1) };
        // six stars moving 2 px per frame to the right
        let f = |t: f64| -> Vec<(f64, f64)> { (0..6).map(|i| (100.0 + 50.0 * i as f64 + 2.0 * t, 200.0)).collect() };
        let (a, mut b, c) = (f(0.0), f(1.0), f(2.0));
        // a stray head nearer to star 0 than its true next place, off the line of motion
        b.push((100.5, 201.0));
        let p = pairs(&[a, b, c], &d);
        assert_eq!(p.len(), 5, "{p:?}");
        assert!(p.iter().all(|q| (q[2] - q[0] - 2.0).abs() < 1e-9 && q[3] == q[1]));
    }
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
        let sky = crate::sky::Sky::new(&f.cam, f.s, Some(f.a), None, None, PI);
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
        let sky = crate::sky::Sky::new(&f.cam, f.s, Some(f.a), None, None, 1.45);
        assert_eq!(sky.south, Some(true));
        let boot = bootstrap_axes(&p, Model::Fisheye(Lens::Equidistant), Hold::default(), &f.q, 10, 7);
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
        let sky = crate::sky::Sky::new(&Cam::Fisheye(cam), ncp, Some(a5), None, None, lim);
        assert_eq!(sky.south, Some(false));
        let om = a5 / 5.0 * crate::camera::dot(ncp, sky.pole).signum();
        let heads = crate::slope::track_heads(&Cam::Fisheye(cam), &sky, om, 231, 0.0);
        for g in gaps {
            let r = gap_test(&heads, Model::Fisheye(Lens::Equisolid), &q, a5.abs() / 5.0, g, 40.0 * h as f64 / 2048.0, None).unwrap();
            assert!(r.median_px < 0.05 && r.matched > 0.9, "gap {g}: {r:?}");
        }
    }
}
