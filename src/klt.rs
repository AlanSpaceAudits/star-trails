//! Feature tracking for footage from a tracking mount: Shi-Tomasi corners and pyramidal Lucas-Kanade (KLT) with a
//! forward-backward check, and the scene cuts found on the way (histogram jump or most tracks lost at once).

use crate::imgproc::load_gray_m;
use rayon::prelude::*;
use std::path::PathBuf;

#[derive(Clone)]
pub struct Img {
    pub w: usize,
    pub h: usize,
    pub d: Vec<f32>,
}

impl Img {
    fn at(&self, x: isize, y: isize) -> f32 {
        let x = x.clamp(0, self.w as isize - 1) as usize;
        let y = y.clamp(0, self.h as isize - 1) as usize;
        self.d[y * self.w + x]
    }
    fn bil(&self, x: f32, y: f32) -> f32 {
        let (fx, fy) = (x.floor(), y.floor());
        let (ax, ay) = (x - fx, y - fy);
        let (ix, iy) = (fx as isize, fy as isize);
        let a = self.at(ix, iy) * (1.0 - ax) + self.at(ix + 1, iy) * ax;
        let b = self.at(ix, iy + 1) * (1.0 - ax) + self.at(ix + 1, iy + 1) * ax;
        a * (1.0 - ay) + b * ay
    }
}

/// Blur by [1 4 6 4 1] / 16 and keep every second pixel.
fn down2(s: &Img) -> Img {
    let k = [1.0f32, 4.0, 6.0, 4.0, 1.0];
    let (w2, h2) = (s.w.div_ceil(2), s.h.div_ceil(2));
    let mut tmp = vec![0f32; w2 * s.h];
    for y in 0..s.h {
        for x2 in 0..w2 {
            let x = (2 * x2) as isize;
            tmp[y * w2 + x2] = (0..5).map(|i| k[i] * s.at(x + i as isize - 2, y as isize)).sum::<f32>() / 16.0;
        }
    }
    let t = Img { w: w2, h: s.h, d: tmp };
    let mut d = vec![0f32; w2 * h2];
    for y2 in 0..h2 {
        for x in 0..w2 {
            let y = (2 * y2) as isize;
            d[y2 * w2 + x] = (0..5).map(|i| k[i] * t.at(x as isize, y + i as isize - 2)).sum::<f32>() / 16.0;
        }
    }
    Img { w: w2, h: h2, d }
}

/// Scharr gradients.
fn grads(s: &Img) -> (Img, Img) {
    let (w, h) = (s.w, s.h);
    let mut gx = vec![0f32; w * h];
    let mut gy = vec![0f32; w * h];
    for y in 0..h as isize {
        for x in 0..w as isize {
            let i = y as usize * w + x as usize;
            gx[i] = (3.0 * (s.at(x + 1, y - 1) - s.at(x - 1, y - 1)) + 10.0 * (s.at(x + 1, y) - s.at(x - 1, y)) + 3.0 * (s.at(x + 1, y + 1) - s.at(x - 1, y + 1))) / 32.0;
            gy[i] = (3.0 * (s.at(x - 1, y + 1) - s.at(x - 1, y - 1)) + 10.0 * (s.at(x, y + 1) - s.at(x, y - 1)) + 3.0 * (s.at(x + 1, y + 1) - s.at(x + 1, y - 1))) / 32.0;
        }
    }
    (Img { w, h, d: gx }, Img { w, h, d: gy })
}

pub struct Pyr {
    lv: Vec<Img>,
    gx: Vec<Img>,
    gy: Vec<Img>,
}

pub const LEVELS: usize = 3;
const HALF: isize = 7;

pub fn pyramid(img: Img) -> Pyr {
    let mut lv = vec![img];
    for _ in 1..LEVELS {
        let n = down2(lv.last().unwrap());
        lv.push(n);
    }
    let (gx, gy): (Vec<Img>, Vec<Img>) = lv.iter().map(grads).unzip();
    Pyr { lv, gx, gy }
}

impl Pyr {
    pub fn w(&self) -> usize {
        self.lv[0].w
    }
    pub fn h(&self) -> usize {
        self.lv[0].h
    }
}

/// Pyramidal Lucas-Kanade: where the point p of `a` is in `b`, or None when the window has no texture or runs off.
pub fn lk(a: &Pyr, b: &Pyr, p: (f32, f32)) -> Option<(f32, f32)> {
    let mut g = (0f32, 0f32);
    let n = ((2 * HALF + 1) * (2 * HALF + 1)) as f32;
    for l in (0..LEVELS).rev() {
        let sc = (1u32 << l) as f32;
        let (px, py) = (p.0 / sc, p.1 / sc);
        let (ia, ix, iy, jb) = (&a.lv[l], &a.gx[l], &a.gy[l], &b.lv[l]);
        let mut tpl = Vec::with_capacity(n as usize);
        let (mut gxx, mut gxy, mut gyy) = (0f32, 0f32, 0f32);
        for dy in -HALF..=HALF {
            for dx in -HALF..=HALF {
                let (x, y) = (px + dx as f32, py + dy as f32);
                let (vx, vy) = (ix.bil(x, y), iy.bil(x, y));
                gxx += vx * vx;
                gxy += vx * vy;
                gyy += vy * vy;
                tpl.push((ia.bil(x, y), vx, vy, dx as f32, dy as f32));
            }
        }
        let det = gxx * gyy - gxy * gxy;
        let min_eig = ((gxx + gyy) - ((gxx - gyy).powi(2) + 4.0 * gxy * gxy).sqrt()) / 2.0 / n;
        if min_eig < 1e-3 || det.abs() < 1e-9 {
            return None;
        }
        let mut d = (0f32, 0f32);
        for _ in 0..20 {
            let (mut bx, mut by) = (0f32, 0f32);
            for &(iv, vx, vy, dx, dy) in &tpl {
                let e = iv - jb.bil(px + g.0 + d.0 + dx, py + g.1 + d.1 + dy);
                bx += e * vx;
                by += e * vy;
            }
            let ux = (gyy * bx - gxy * by) / det;
            let uy = (gxx * by - gxy * bx) / det;
            d = (d.0 + ux, d.1 + uy);
            if ux * ux + uy * uy < 1e-4 {
                break;
            }
        }
        g = (g.0 + d.0, g.1 + d.1);
        if l > 0 {
            g = (2.0 * g.0, 2.0 * g.1);
        }
    }
    let q = (p.0 + g.0, p.1 + g.1);
    let (w, h) = (a.w() as f32, a.h() as f32);
    let m = HALF as f32;
    (q.0.is_finite() && q.1.is_finite() && q.0 >= m && q.1 >= m && q.0 < w - m && q.1 < h - m).then_some(q)
}

/// Shi-Tomasi corners spread over a grid of cells, at least `min_dist` px from each other and from `existing`.
pub fn corners(img: &Img, existing: &[(f32, f32)], max_n: usize, min_dist: f32, keep: &(dyn Fn(f32, f32) -> bool + Sync)) -> Vec<(f32, f32)> {
    let (w, h) = (img.w, img.h);
    let (gx, gy) = grads(img);
    let r = 2isize;
    let lam: Vec<f32> = (0..w * h)
        .into_par_iter()
        .map(|i| {
            let (x, y) = ((i % w) as isize, (i / w) as isize);
            if x < 8 || y < 8 || x >= w as isize - 8 || y >= h as isize - 8 {
                return 0.0;
            }
            let (mut a, mut b, mut c) = (0f32, 0f32, 0f32);
            for yy in y - r..=y + r {
                for xx in x - r..=x + r {
                    let (vx, vy) = (gx.at(xx, yy), gy.at(xx, yy));
                    a += vx * vx;
                    b += vx * vy;
                    c += vy * vy;
                }
            }
            let n = ((2 * r + 1) * (2 * r + 1)) as f32;
            (((a + c) - ((a - c).powi(2) + 4.0 * b * b).sqrt()) / 2.0 / n).max(0.0)
        })
        .collect();
    let top = lam.iter().cloned().fold(0f32, f32::max);
    let thr = (top * 0.002).max(0.5);
    let mut cand: Vec<(f32, usize)> = (0..w * h)
        .into_par_iter()
        .filter_map(|i| {
            let v = lam[i];
            if v < thr {
                return None;
            }
            let (x, y) = (i % w, i / w);
            for yy in y.saturating_sub(2)..=(y + 2).min(h - 1) {
                for xx in x.saturating_sub(2)..=(x + 2).min(w - 1) {
                    let u = lam[yy * w + xx];
                    if u > v || (u == v && yy * w + xx < i) {
                        return None;
                    }
                }
            }
            keep(x as f32, y as f32).then_some((v, i))
        })
        .collect();
    cand.sort_by(|a, b| b.0.total_cmp(&a.0));
    // occupancy grid of min_dist cells
    let cs = min_dist.max(1.0);
    let (gw, gh) = ((w as f32 / cs) as usize + 1, (h as f32 / cs) as usize + 1);
    let mut occ = vec![Vec::<(f32, f32)>::new(); gw * gh];
    let cell = |x: f32, y: f32| ((x / cs) as usize).min(gw - 1) + ((y / cs) as usize).min(gh - 1) * gw;
    for &p in existing {
        if p.0 >= 0.0 && p.1 >= 0.0 {
            occ[cell(p.0, p.1)].push(p);
        }
    }
    // spread: at most max_n / 48 per coarse cell on the first pass
    let (cw, ch) = (8usize, 6usize);
    let per = (max_n / (cw * ch)).max(2);
    let mut coarse = vec![0usize; cw * ch];
    for &p in existing {
        let c = ((p.0 / w as f32 * cw as f32) as usize).min(cw - 1) + ((p.1 / h as f32 * ch as f32) as usize).min(ch - 1) * cw;
        coarse[c] += 1;
    }
    let mut out = vec![];
    let free = |x: f32, y: f32, occ: &Vec<Vec<(f32, f32)>>| {
        let (cx, cy) = ((x / cs) as isize, (y / cs) as isize);
        for yy in cy - 1..=cy + 1 {
            for xx in cx - 1..=cx + 1 {
                if xx < 0 || yy < 0 || xx >= gw as isize || yy >= gh as isize {
                    continue;
                }
                if occ[yy as usize * gw + xx as usize].iter().any(|q| (q.0 - x).hypot(q.1 - y) < min_dist) {
                    return false;
                }
            }
        }
        true
    };
    for pass in 0..2 {
        for &(_, i) in &cand {
            if existing.len() + out.len() >= max_n {
                return out;
            }
            let (x, y) = ((i % w) as f32, (i / w) as f32);
            let c = ((x / w as f32 * cw as f32) as usize).min(cw - 1) + ((y / h as f32 * ch as f32) as usize).min(ch - 1) * cw;
            if pass == 0 && coarse[c] >= per {
                continue;
            }
            if !free(x, y, &occ) {
                continue;
            }
            coarse[c] += 1;
            occ[cell(x, y)].push((x, y));
            out.push((x, y));
        }
    }
    out
}

/// Tracks over a clip: track k is seen in frames start[k] .. start[k] + pts[k].len().
#[derive(Default, Clone)]
pub struct Tracks {
    pub start: Vec<usize>,
    pub pts: Vec<Vec<(f32, f32)>>,
    /// Tracking grid size and the box factor from the frames to it.
    pub w: usize,
    pub h: usize,
    pub factor: usize,
    /// Per frame: tracks before, tracks kept, histogram jump (L1 of the 32-bin histograms, 0..2), cut here.
    pub stats: Vec<FrameStat>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FrameStat {
    pub before: usize,
    pub kept: usize,
    pub hist_jump: f64,
    pub cut: bool,
}

impl Tracks {
    /// Point of track k in frame i.
    pub fn at(&self, k: usize, i: usize) -> Option<(f32, f32)> {
        let s = self.start[k];
        (i >= s).then(|| self.pts[k].get(i - s).copied()).flatten()
    }
    /// Frames where a new shot starts (frame 0 included).
    pub fn cuts(&self) -> Vec<usize> {
        let mut v = vec![0];
        v.extend(self.stats.iter().enumerate().skip(1).filter(|s| s.1.cut).map(|s| s.0));
        v
    }
    /// Shots as (first, last) frame, both included.
    pub fn shots(&self) -> Vec<(usize, usize)> {
        let c = self.cuts();
        let n = self.stats.len();
        c.iter().enumerate().map(|(k, &a)| (a, c.get(k + 1).map_or(n - 1, |b| b - 1))).collect()
    }
}

fn hist32(g: &[f32]) -> Vec<f64> {
    let mut h = vec![0f64; 32];
    for &v in g.iter().step_by(3) {
        h[((v.clamp(0.0, 255.0) / 8.0) as usize).min(31)] += 1.0;
    }
    let s: f64 = h.iter().sum::<f64>().max(1.0);
    h.iter().map(|v| v / s).collect()
}

pub struct TrackOpts {
    pub factor: usize,
    pub mirror: bool,
    pub max_n: usize,
    /// Keep corners only where this says so (tracking-grid px); None: everywhere.
    pub keep: Option<Box<dyn Fn(f32, f32) -> bool + Sync>>,
}

/// Tracks features through the frames; a scene cut ends every track.
pub fn track(frames: &[PathBuf], o: &TrackOpts, progress: &(dyn Fn(f32) + Sync)) -> Result<Tracks, String> {
    let load = |p: &PathBuf| -> Result<Img, String> {
        let (w, h, g) = load_gray_m(p, o.mirror)?;
        let (w, h, g) = crate::track::box_down(&g, w, h, o.factor);
        Ok(Img { w, h, d: g.iter().map(|&v| v as f32).collect() })
    };
    let keep_all = |_: f32, _: f32| true;
    let keep: &(dyn Fn(f32, f32) -> bool + Sync) = match &o.keep {
        Some(k) => k.as_ref(),
        None => &keep_all,
    };
    let mut t = Tracks { factor: o.factor, ..Default::default() };
    let mut active: Vec<usize> = vec![];
    let mut prev: Option<(Pyr, Vec<f64>)> = None;
    let n = frames.len();
    let min_dist = 8.0;
    for (ci, chunk) in frames.chunks(16).enumerate() {
        let imgs: Vec<Result<(Pyr, Vec<f64>), String>> = chunk.par_iter().map(|p| load(p).map(|im| {
            let h = hist32(&im.d);
            (pyramid(im), h)
        })).collect();
        for (k, r) in imgs.into_iter().enumerate() {
            let i = ci * 16 + k;
            let (pyr, hist) = r?;
            if t.w == 0 {
                (t.w, t.h) = (pyr.w(), pyr.h());
            }
            if pyr.w() != t.w || pyr.h() != t.h {
                return Err(format!("{}: frame size differs from the first frame", frames[i].display()));
            }
            let mut st = FrameStat { before: active.len(), ..Default::default() };
            if let Some((pp, ph)) = &prev {
                st.hist_jump = hist.iter().zip(ph).map(|(a, b)| (a - b).abs()).sum();
                let res: Vec<Option<(f32, f32)>> = active
                    .par_iter()
                    .map(|&id| {
                        let p = *t.pts[id].last().unwrap();
                        let q = lk(pp, &pyr, p)?;
                        let back = lk(&pyr, pp, q)?;
                        ((back.0 - p.0).hypot(back.1 - p.1) < 0.5).then_some(q)
                    })
                    .collect();
                st.kept = res.iter().filter(|r| r.is_some()).count();
                st.cut = st.hist_jump > 0.5 || (st.before >= 40 && (st.kept as f64) < 0.35 * st.before as f64);
                if st.cut {
                    active.clear();
                } else {
                    let mut next = vec![];
                    for (&id, r) in active.iter().zip(res) {
                        if let Some(q) = r {
                            t.pts[id].push(q);
                            next.push(id);
                        }
                    }
                    active = next;
                }
            }
            if active.len() < o.max_n * 4 / 5 {
                let ex: Vec<(f32, f32)> = active.iter().map(|&id| *t.pts[id].last().unwrap()).collect();
                for p in corners(&pyr.lv[0], &ex, o.max_n, min_dist, keep) {
                    t.start.push(i);
                    t.pts.push(vec![p]);
                    active.push(t.pts.len() - 1);
                }
            }
            t.stats.push(st);
            prev = Some((pyr, hist));
            progress((i + 1) as f32 / n as f32);
        }
    }
    Ok(t)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lk_follows_a_shift() {
        let (w, h) = (160usize, 120usize);
        let tex = |x: f32, y: f32| 100.0 + 40.0 * (x * 0.31).sin() * (y * 0.23).cos() + 30.0 * ((x + 2.0 * y) * 0.11).sin();
        let a = Img { w, h, d: (0..w * h).map(|i| tex((i % w) as f32, (i / w) as f32)).collect() };
        let b = Img { w, h, d: (0..w * h).map(|i| tex((i % w) as f32 - 3.4, (i / w) as f32 + 1.7)).collect() };
        let (pa, pb) = (pyramid(a.clone()), pyramid(b));
        let pts = corners(&a, &[], 50, 8.0, &|_, _| true);
        assert!(pts.len() > 10);
        let mut good = 0;
        for p in pts.iter().filter(|p| p.0 > 20.0 && p.1 > 20.0 && p.0 < 140.0 && p.1 < 100.0) {
            if let Some(q) = lk(&pa, &pb, *p) {
                assert!((q.0 - p.0 - 3.4).abs() < 0.1 && (q.1 - p.1 + 1.7).abs() < 0.1, "{p:?} -> {q:?}");
                good += 1;
            }
        }
        assert!(good > 5);
    }
}
