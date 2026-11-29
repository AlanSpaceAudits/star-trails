//! Fixed camera and equatorial mount: the same sky, related by one rotation per frame about the celestial pole.
//!
//! A. Fixed to mount (software equatorial mount): every frame of fixed-camera footage is turned back by
//!    -a (i - i_ref) about the fitted axis s, so the stars hold still and the ground turns.
//! B. Mount to fixed: the camera rotation of each frame of tracked footage is measured from the ground (KLT tracks,
//!    rotation about the lens centre) and undone, so the ground holds still and the stars draw trails.

use crate::camera::{add, angle, dot, normalize, rotate, scale, Cam, Fisheye, Lens, V3};
use crate::imgproc::{load_gray_m, load_rgb_m, percentile, remap, GrayF};
use crate::klt::{self, Tracks};
use crate::pipeline::{scale_cam, Analysis, Opts, TempDir};
use image::RgbImage;
use rayon::prelude::*;
use serde::Serialize;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Arc;

pub const SIDEREAL_DAY_S: f64 = 86164.1;

// ---------------------------------------------------------------- rotations

pub type M3 = [[f64; 3]; 3];
pub const I3: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

pub fn mv(m: &M3, v: V3) -> V3 {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

pub fn mm(a: &M3, b: &M3) -> M3 {
    let mut r = [[0.0; 3]; 3];
    for (i, ri) in r.iter_mut().enumerate() {
        for (j, rij) in ri.iter_mut().enumerate() {
            *rij = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    r
}

pub fn mt(a: &M3) -> M3 {
    let mut r = [[0.0; 3]; 3];
    for (i, ri) in r.iter_mut().enumerate() {
        for (j, rij) in ri.iter_mut().enumerate() {
            *rij = a[j][i];
        }
    }
    r
}

/// Matrix of the Rodrigues rotation by t about the unit axis n.
pub fn rot_m(n: V3, t: f64) -> M3 {
    let c: Vec<V3> = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].iter().map(|e| rotate(*e, n, t)).collect();
    [[c[0][0], c[1][0], c[2][0]], [c[0][1], c[1][1], c[2][1]], [c[0][2], c[1][2], c[2][2]]]
}

/// Rotation vector (axis times angle) of a rotation matrix, angle below pi.
pub fn log_m(m: &M3) -> V3 {
    let tr = m[0][0] + m[1][1] + m[2][2];
    let th = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
    let v = [m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]];
    let s = th.sin();
    if s < 1e-9 {
        return scale(v, 0.5);
    }
    scale(v, th / (2.0 * s))
}

fn norm(v: V3) -> f64 {
    dot(v, v).sqrt()
}

/// Eigenvalues and eigenvectors (columns) of a symmetric 4 x 4 matrix, cyclic Jacobi.
fn jacobi4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0; 4]; 4];
    for (i, r) in v.iter_mut().enumerate() {
        r[i] = 1.0;
    }
    for _ in 0..60 {
        let off: f64 = (0..4).flat_map(|i| (0..4).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off < 1e-24 {
            break;
        }
        for p in 0..4 {
            for q in p + 1..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if th == 0.0 { 1.0 } else { th.signum() / (th.abs() + (th * th + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..4 {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for r in v.iter_mut() {
                    let (vp, vq) = (r[p], r[q]);
                    r[p] = c * vp - s * vq;
                    r[q] = s * vp + c * vq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

/// Rotation R with b = R a in the least-squares sense (Horn's unit quaternion).
pub fn horn(p: &[(V3, V3)]) -> M3 {
    let mut s = [[0.0; 3]; 3];
    for (a, b) in p {
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += a[i] * b[j];
            }
        }
    }
    let (xx, xy, xz, yx, yy, yz, zx, zy, zz) = (s[0][0], s[0][1], s[0][2], s[1][0], s[1][1], s[1][2], s[2][0], s[2][1], s[2][2]);
    let n = [
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
    ];
    let (ev, vec) = jacobi4(n);
    let k = (0..4).max_by(|&i, &j| ev[i].total_cmp(&ev[j])).unwrap();
    let (w, x, y, z) = (vec[0][k], vec[1][k], vec[2][k], vec[3][k]);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn idx(&mut self, n: usize) -> usize {
        ((self.next() * n as f64) as usize).min(n - 1)
    }
}

/// RANSAC on direction pairs: two-pair hypotheses, inliers within `thr` radians, refit on the inliers twice.
pub fn ransac(p: &[(V3, V3)], thr: f64, iters: usize, seed: u64) -> Option<(M3, Vec<usize>)> {
    if p.len() < 3 {
        return None;
    }
    let inl = |r: &M3| -> Vec<usize> { (0..p.len()).filter(|&i| norm(add(mv(r, p[i].0), scale(p[i].1, -1.0))) < thr).collect() };
    let mut rng = Rng(seed);
    let mut best: Vec<usize> = vec![];
    for _ in 0..iters {
        let i = rng.idx(p.len());
        let mut j = rng.idx(p.len());
        if i == j {
            j = (j + 1) % p.len();
        }
        if angle(p[i].0, p[j].0) < 1e-3 {
            continue;
        }
        let r = horn(&[p[i], p[j]]);
        let v = inl(&r);
        if v.len() > best.len() {
            best = v;
        }
    }
    if best.len() < 3 {
        return None;
    }
    let mut r = horn(&best.iter().map(|&i| p[i]).collect::<Vec<_>>());
    for _ in 0..2 {
        let v = inl(&r);
        if v.len() < 3 {
            break;
        }
        r = horn(&v.iter().map(|&i| p[i]).collect::<Vec<_>>());
        best = v;
    }
    Some((r, best))
}

// ---------------------------------------------------------------- turning frames and writing them

/// Frames laid out in another view by one rotation each: source direction = rot[i] x output direction.
#[derive(Clone)]
pub struct Turned {
    pub frames: Vec<PathBuf>,
    pub mirror: bool,
    /// Lens of the frames at their full size (the output view uses the same lens).
    pub cam: Cam,
    pub lim: f64,
    pub w: usize,
    pub h: usize,
    pub rot: Vec<Option<M3>>,
    /// Names of the left (as filmed) and right (converted) views.
    pub left: &'static str,
    pub right: &'static str,
    pub keep: Vec<Arc<TempDir>>,
}

impl Turned {
    pub fn list(&self) -> Vec<usize> {
        (0..self.frames.len()).filter(|&i| self.rot[i].is_some()).collect()
    }
    /// Display size with no side above `max`, even.
    pub fn size(&self, max: usize) -> (usize, usize) {
        let s = (max as f64 / self.w.max(self.h) as f64).min(1.0);
        let even = |v: f64| ((v as usize) / 2 * 2).max(2);
        (even(self.w as f64 * s), even(self.h as f64 * s))
    }
    /// Output direction of each display pixel, None outside the covered sky.
    pub fn rays(&self, dw: usize, dh: usize) -> Vec<Option<V3>> {
        let (sx, sy) = (self.w as f64 / dw as f64, self.h as f64 / dh as f64);
        (0..dw * dh)
            .into_par_iter()
            .map(|i| {
                let (x, y) = ((i % dw) as f64, (i / dw) as f64);
                let v = self.cam.ray((x + 0.5) * sx - 0.5, (y + 0.5) * sy - 0.5);
                self.cam.pix(v, self.lim).map(|_| v)
            })
            .collect()
    }
    /// The frame as filmed and turned, at the display size of `rays`.
    pub fn render(&self, rays: &[Option<V3>], dw: usize, dh: usize, i: usize) -> Result<(RgbImage, RgbImage), String> {
        let f = load_rgb_m(&self.frames[i], self.mirror)?;
        let (fw, fh) = (f.width() as usize, f.height() as usize);
        let (sx, sy) = (fw as f64 / dw as f64, fh as f64 / dh as f64);
        let plain = remap(f.as_raw(), fw, fh, 3, dw, dh, |x, y| Some(((x as f64 + 0.5) * sx - 0.5, (y as f64 + 0.5) * sy - 0.5)));
        let r = self.rot[i].unwrap_or(I3);
        let (kx, ky) = (fw as f64 / self.w as f64, fh as f64 / self.h as f64);
        let turned = remap(f.as_raw(), fw, fh, 3, dw, dh, |x, y| {
            let v = rays[y * dw + x]?;
            self.cam.pix(mv(&r, v), self.lim).map(|(px, py)| ((px + 0.5) * kx - 0.5, (py + 0.5) * ky - 0.5))
        });
        Ok((RgbImage::from_raw(dw as u32, dh as u32, plain).unwrap(), RgbImage::from_raw(dw as u32, dh as u32, turned).unwrap()))
    }
    /// As filmed on the left, turned on the right, with a 4 px gap.
    pub fn pair(&self, rays: &[Option<V3>], dw: usize, dh: usize, i: usize) -> Result<RgbImage, String> {
        let (a, b) = self.render(rays, dw, dh, i)?;
        let mut o = RgbImage::new((2 * dw + 4) as u32, dh as u32);
        image::imageops::replace(&mut o, &a, 0, 0);
        image::imageops::replace(&mut o, &b, (dw + 4) as i64, 0);
        Ok(o)
    }
    /// Writes the turned view and the side-by-side view as mp4 files.
    pub fn write_videos(&self, turned: &Path, side: &Path, fps: f64, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<(), String> {
        let (dw, dh) = self.size(1600);
        let rays = self.rays(dw, dh);
        let (sw, sh) = self.size(960);
        let srays = self.rays(sw, sh);
        let list = self.list();
        let mut a = Mp4::new(turned, dw, dh, fps)?;
        let mut b = Mp4::new(side, 2 * sw + 4, sh, fps)?;
        for (ci, chunk) in list.chunks(16).enumerate() {
            let imgs: Vec<(RgbImage, RgbImage)> = chunk
                .par_iter()
                .map(|&i| Ok((self.render(&rays, dw, dh, i)?.1, self.pair(&srays, sw, sh, i)?)))
                .collect::<Result<_, String>>()?;
            for (x, y) in imgs {
                a.push(&x)?;
                b.push(&y)?;
            }
            progress("video: turned view and side by side", (ci * 16) as f32 / list.len().max(1) as f32);
        }
        a.finish()?;
        b.finish()
    }
}

/// Largest size of the videos the app writes (`--video-size`); analysis keeps the full input resolution.
pub static VIDEO_W: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(1920);
pub static VIDEO_H: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(1080);

/// ffmpeg filter that scales a frame down (never up) to fit the video size, keeping the aspect ratio.
pub fn fit_filter() -> String {
    use std::sync::atomic::Ordering::Relaxed;
    let (w, h) = (VIDEO_W.load(Relaxed), VIDEO_H.load(Relaxed));
    format!("scale='min({w},iw)':'min({h},ih)':force_original_aspect_ratio=decrease:force_divisible_by=2")
}

/// An mp4 written by ffmpeg from raw RGB frames on its stdin, scaled down to fit the video size.
pub struct Mp4 {
    child: std::process::Child,
    path: PathBuf,
}

impl Mp4 {
    pub fn new(path: &Path, w: usize, h: usize, fps: f64) -> Result<Mp4, String> {
        let child = Command::new("ffmpeg")
            .args(["-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", &format!("{w}x{h}"), "-r", &format!("{fps}"), "-i", "-"])
            .args(["-vf", &fit_filter(), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-movflags", "+faststart"])
            .arg(path)
            .stdin(Stdio::piped())
            .spawn()
            .map_err(|_| "ffmpeg was not found: install it and put it on the PATH to write the videos".to_string())?;
        Ok(Mp4 { child, path: path.to_path_buf() })
    }
    pub fn push(&mut self, im: &RgbImage) -> Result<(), String> {
        self.child.stdin.as_mut().unwrap().write_all(im.as_raw()).map_err(|e| format!("ffmpeg: {e}"))
    }
    pub fn finish(mut self) -> Result<(), String> {
        drop(self.child.stdin.take());
        let st = self.child.wait().map_err(|e| e.to_string())?;
        st.success().then_some(()).ok_or(format!("ffmpeg could not write {}", self.path.display()))
    }
}

/// Gray image stretched so the 99.9th percentile of the lit pixels maps to 255, as RGB.
pub fn stretch_rgb(g: &[u8], w: usize, h: usize) -> RgbImage {
    let nz: Vec<f64> = g.iter().filter(|&&v| v > 0).map(|&v| v as f64).collect();
    let gain = 255.0 / percentile(&nz, 99.9).max(8.0);
    RgbImage::from_raw(w as u32, h as u32, g.iter().flat_map(|&v| {
        let x = (v as f64 * gain).min(255.0) as u8;
        [x, x, x]
    }).collect()).unwrap()
}

// ---------------------------------------------------------------- A: fixed camera to mount

/// Share of lit pixels and sharpness of one stack.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct StackStat {
    /// Turn per frame about the visible pole, radians.
    pub turn: f64,
    /// Share of pixels above the lit threshold.
    pub lit: f64,
    /// Mean squared Laplacian of the stack blurred by sigma 1 px.
    pub sharp: f64,
}

#[derive(Clone, Serialize)]
pub struct SoftMount {
    pub frames: usize,
    /// Reference frame (counted from 1): the stars of every frame are turned to where they are in it.
    pub ref_frame: usize,
    pub grid: (usize, usize),
    pub lit_threshold: u8,
    /// Turn per frame about the visible pole from the fit of the star motion, radians.
    pub turn_fit: f64,
    /// Turn per frame that lights the fewest pixels in the turned-back stack.
    pub turn_best: f64,
    pub fixed: StackStat,
    pub at_fit: StackStat,
    pub at_best: StackStat,
    /// Lit share over the scanned turns (every few frames).
    pub scan: Vec<(f64, f64)>,
    pub turn_timing: Option<f64>,
    #[serde(skip)]
    pub stack_fixed: RgbImage,
    #[serde(skip)]
    pub stack_mount: RgbImage,
    #[serde(skip)]
    pub turned: Turned,
}

pub const LIT: u8 = 40;

fn lit_share(s: &[u8]) -> f64 {
    s.iter().filter(|&&v| v > LIT).count() as f64 / s.len().max(1) as f64
}

fn sharpness(s: &[u8], w: usize, h: usize) -> f64 {
    let g = crate::imgproc::gaussian(&GrayF::from_u8(w, h, s), 1.0);
    let l = crate::imgproc::sep_filter(&g, &[1.0, -2.0, 1.0], &[0.0, 1.0, 0.0]);
    let m = crate::imgproc::sep_filter(&g, &[0.0, 1.0, 0.0], &[1.0, -2.0, 1.0]);
    l.d.iter().zip(&m.d).map(|(a, b)| ((a + b) as f64).powi(2)).sum::<f64>() / (w * h) as f64
}

/// Software equatorial mount for fixed-camera footage that has been analysed.
pub fn software_mount(a: &Analysis, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<SoftMount, String> {
    let t = a.track.as_ref().ok_or("the software mount needs a fitted clip (a folder of frames or a video), not one photo")?;
    let d = a.detect.ok_or("the software mount needs a fitted clip")?;
    let used: Vec<usize> = (0..a.frame_paths.len()).filter(|&i| a.used[i]).collect();
    if used.len() < 3 {
        return Err("fewer than 3 frames are used".into());
    }
    let s = t.s;
    let a1 = t.a / d.step as f64;
    // turn about the visible pole: the sign that makes it positive about s
    let sgn = dot(s, a.sky.pole).signum();
    let side = if matches!(a.cam, Cam::Equirect(_)) { a.w / 2 } else { a.w.min(a.h) };
    let f2 = side.div_ceil(1024).max(1);
    let (gw, gh) = (a.w / f2, a.h / f2);
    let gcam = scale_cam(&a.cam, 1.0 / f2 as f64, gw, gh);
    let lim = a.sky.lim;
    progress("software mount: loading the frames", 0.0);
    let masks: Vec<[f64; 4]> = a.masks.iter().map(|m| [m[0] / f2 as f64, m[1] / f2 as f64, m[2] / f2 as f64, m[3] / f2 as f64]).collect();
    let gray: Vec<Vec<u8>> = used
        .par_iter()
        .map(|&i| {
            let (w, h, g) = load_gray_m(&a.frame_paths[i], a.mirrored)?;
            Ok(crate::track::box_down(&g, w, h, f2).2)
        })
        .collect::<Result<_, String>>()?;
    // newest piece of each trail: the frame minus the used frame before it
    let diffs: Vec<(usize, Vec<u8>)> = (1..used.len())
        .into_par_iter()
        .map(|k| {
            let mut v: Vec<u8> = gray[k].iter().zip(&gray[k - 1]).map(|(c, p)| c.saturating_sub(*p)).collect();
            for m in &masks {
                for y in (m[1].max(0.0) as usize)..((m[1] + m[3]).min(gh as f64) as usize) {
                    for x in (m[0].max(0.0) as usize)..((m[0] + m[2]).min(gw as f64) as usize) {
                        v[y * gw + x] = 0;
                    }
                }
            }
            (used[k], v)
        })
        .collect();
    drop(gray);
    let iref = used[used.len() / 2];
    let rays: Vec<Option<V3>> = (0..gw * gh)
        .into_par_iter()
        .map(|i| {
            let v = gcam.ray((i % gw) as f64, (i / gw) as f64);
            gcam.pix(v, lim).map(|_| v)
        })
        .collect();
    let stack = |turn: f64, every: usize| -> Vec<u8> {
        let ang = turn * sgn;
        let mut acc = vec![0u8; gw * gh];
        for (i, dif) in diffs.iter().step_by(every.max(1)) {
            let r = rot_m(s, ang * (*i as f64 - iref as f64));
            let o = remap(dif, gw, gh, 1, gw, gh, |x, y| rays[y * gw + x].and_then(|v| gcam.pix(mv(&r, v), lim)));
            acc.iter_mut().zip(&o).for_each(|(a, b)| *a = (*a).max(*b));
        }
        acc
    };
    let fit = a1 * sgn;
    let every = diffs.len().div_ceil(60).max(1);
    let mut scan = vec![];
    let n0 = 21;
    for k in 0..n0 {
        let f = 0.90 + 0.01 * k as f64;
        scan.push((fit * f, lit_share(&stack(fit * f, every))));
        progress("software mount: turn that freezes the stars", 0.05 + 0.6 * k as f32 / n0 as f32);
    }
    let b0 = scan.iter().cloned().min_by(|x, y| x.1.total_cmp(&y.1)).unwrap().0;
    for k in [-3i32, -2, -1, 1, 2, 3] {
        let r = b0 + fit * 0.0025 * k as f64;
        scan.push((r, lit_share(&stack(r, every))));
    }
    scan.sort_by(|x, y| x.0.total_cmp(&y.0));
    // vertex of the parabola through the lowest point and its two fine neighbours
    let fine: Vec<(f64, f64)> = scan.iter().cloned().filter(|p| ((p.0 - b0) / (fit * 0.0025)).abs() < 3.5).collect();
    let m = (0..fine.len()).min_by(|&i, &j| fine[i].1.total_cmp(&fine[j].1)).unwrap();
    let mut best = fine[m].0;
    if m > 0 && m + 1 < fine.len() {
        let (y0, y1, y2) = (fine[m - 1].1, fine[m].1, fine[m + 1].1);
        let den = y0 - 2.0 * y1 + y2;
        if den > 0.0 {
            best += fit * 0.0025 * (y0 - y2) / (2.0 * den);
        }
    }
    progress("software mount: stacks", 0.7);
    let stat = |turn: f64, st: &[u8]| StackStat { turn, lit: lit_share(st), sharp: sharpness(st, gw, gh) };
    let sf = stack(0.0, 1);
    let sfit = stack(fit, 1);
    let sbest = stack(best, 1);
    let rot: Vec<Option<M3>> = (0..a.frame_paths.len()).map(|i| a.used[i].then(|| rot_m(s, best * sgn * (i as f64 - iref as f64)))).collect();
    Ok(SoftMount {
        frames: used.len(),
        ref_frame: iref + 1,
        grid: (gw, gh),
        lit_threshold: LIT,
        turn_fit: fit,
        turn_best: best,
        fixed: stat(0.0, &sf),
        at_fit: stat(fit, &sfit),
        at_best: stat(best, &sbest),
        scan,
        turn_timing: a.lat.turn_timing_deg.map(|d| d.to_radians()),
        stack_fixed: stretch_rgb(&sf, gw, gh),
        stack_mount: stretch_rgb(&sbest, gw, gh),
        turned: Turned { frames: a.frame_paths.clone(), mirror: a.mirrored, cam: a.cam, lim, w: a.w, h: a.h, rot, left: "fixed camera", right: "software mount", keep: a.tmp.iter().cloned().collect() },
    })
}

impl SoftMount {
    pub fn lines(&self) -> Vec<String> {
        let mut v = vec![
            "Software equatorial mount: every frame turned back about the pole by the turn per frame times its distance from the reference frame".to_string(),
            format!("  frames {}, reference frame {}, stacks on a {} x {} grid of frame differences, lit = above {}", self.frames, self.ref_frame, self.grid.0, self.grid.1, self.lit_threshold),
            format!("  turn per frame from the fit         {:.6} rad ({:.5}°)", self.turn_fit, self.turn_fit.to_degrees()),
            format!("  turn per frame, fewest lit pixels   {:.6} rad ({:.5}°), {:+.1} % against the fit", self.turn_best, self.turn_best.to_degrees(), 100.0 * (self.turn_best / self.turn_fit - 1.0)),
        ];
        if let Some(t) = self.turn_timing {
            v.push(format!("  turn per frame from the interval    {:.6} rad ({:.5}°)", t, t.to_degrees()));
        }
        v.push(format!("  lit pixels: fixed stack {:.2} %, turned back at the fitted turn {:.2} %, at the best turn {:.2} %", 100.0 * self.fixed.lit, 100.0 * self.at_fit.lit, 100.0 * self.at_best.lit));
        v.push(format!("  sharpness (mean squared Laplacian): fixed {:.1}, fitted turn {:.1}, best turn {:.1}", self.fixed.sharp, self.at_fit.sharp, self.at_best.sharp));
        v
    }

    /// Writes the stacks, the numbers and the two videos.
    pub fn write(&self, dir: &Path, stem: &str, videos: bool, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<Vec<PathBuf>, String> {
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        let mut out = vec![];
        for (n, im) in [(format!("{stem}_mount_fixed_stack.png"), &self.stack_fixed), (format!("{stem}_mount_stack.png"), &self.stack_mount)] {
            let p = dir.join(n);
            im.save(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            out.push(p);
        }
        let j = dir.join(format!("{stem}_mount.json"));
        std::fs::write(&j, serde_json::to_string_pretty(self).unwrap()).map_err(|e| e.to_string())?;
        out.push(j);
        if videos {
            let (a, b) = (dir.join(format!("{stem}_mount_view.mp4")), dir.join(format!("{stem}_mount_side_by_side.mp4")));
            self.turned.write_videos(&a, &b, 25.0, progress)?;
            out.extend([a, b]);
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------- B: mount to fixed camera

#[derive(Clone, Debug)]
pub struct MountOpts {
    /// Lens rule of the footage (default rectilinear) and its field across the shorter side; None: fitted.
    pub lens: Lens,
    pub fov: Option<f64>,
    /// Seconds between frames, for the sidereal check.
    pub interval: Option<f64>,
    /// Regions (frame px) that hold the ground; empty: the ground is found from the motion.
    pub ground: Vec<[f64; 4]>,
    /// Width the video is read at (frame folders are read as they are and tracked at most this wide).
    pub max_width: usize,
    pub mirror: bool,
    pub frames: Option<(usize, usize)>,
    /// Write the mp4 files.
    pub videos: bool,
}

impl Default for MountOpts {
    fn default() -> Self {
        MountOpts { lens: Lens::Rectilinear, fov: None, interval: None, ground: vec![], max_width: 1280, mirror: false, frames: None, videos: true }
    }
}

/// Camera rotation of every frame of one segment, from the ground.
pub struct Rots {
    /// Rotation carrying a direction of the first frame of the segment into frame i (index i - first).
    pub r: Vec<Option<M3>>,
    pub gap: usize,
    pub ground: Vec<bool>,
    pub ground_tracks: usize,
    pub sky_tracks: usize,
    /// Keyframe pairs: (first, second, rotation, inliers, moving tracks).
    pub keys: Vec<(usize, usize, M3, Vec<usize>, usize)>,
    /// Share of the ground correspondences that fit the rotation of their frame.
    pub inlier_share: f64,
    /// Still and moving features over the keyframe pairs: count and mean height in the frame (0 top, 1 bottom).
    pub still: (usize, f64),
    pub moving: (usize, f64),
}

fn lens_cam(lens: Lens, fov_deg: f64, w: usize, h: usize) -> Fisheye {
    let half = w.min(h) as f64 / 2.0;
    Fisheye { cx: (w as f64 - 1.0) / 2.0, cy: (h as f64 - 1.0) / 2.0, k: half / lens.fwd(fov_deg.to_radians() / 2.0), model: lens }
}

fn ray_of(cam: &Fisheye, p: (f32, f32)) -> V3 {
    cam.ray(p.0 as f64, p.1 as f64)
}

/// Rotations of the frames first..=last from the tracks: keyframe pairs `gap` apart separate the still features
/// (stars) from the moving ones (ground), RANSAC on the moving ones gives the rotation, and every frame is then
/// fitted against the keyframe before it with the ground tracks only.
pub fn rotations(tr: &Tracks, first: usize, last: usize, cam: &Fisheye, ground_mask: Option<&dyn Fn(f32, f32) -> bool>) -> Rots {
    let n = last + 1 - first;
    let alive = |k: usize, i: usize| tr.at(k, i);
    let ids: Vec<usize> = (0..tr.pts.len()).filter(|&k| tr.start[k] <= last && tr.start[k] + tr.pts[k].len() > first).collect();
    // speed of the faster quarter of the tracks sets the keyframe gap: about 4 px of motion
    let sp: Vec<f64> = ids
        .iter()
        .filter(|&&k| tr.pts[k].len() >= 5)
        .map(|&k| {
            let (a, b) = (tr.pts[k][0], *tr.pts[k].last().unwrap());
            ((b.0 - a.0) as f64).hypot((b.1 - a.1) as f64) / (tr.pts[k].len() - 1) as f64
        })
        .collect();
    let v75 = if sp.is_empty() { 0.0 } else { percentile(&sp, 75.0) };
    let gmax = (n / 4).clamp(1, 30);
    let gap = if v75 > 1e-6 { ((4.0 / v75).ceil() as usize).clamp(1, gmax) } else { gmax };
    let thr = 1.5 / cam.k;
    let mut gv = vec![0u32; tr.pts.len()];
    let mut sv = vec![0u32; tr.pts.len()];
    let mut keys = vec![];
    let (mut still, mut moving) = ((0usize, 0f64), (0usize, 0f64));
    let mut kf: Vec<usize> = (first..=last).step_by(gap).collect();
    if *kf.last().unwrap() != last && last - kf.last().unwrap() >= gap / 2 + 1 {
        kf.push(last);
    }
    for w in kf.windows(2) {
        let (i, j) = (w[0], w[1]);
        let mut pairs = vec![];
        let mut who = vec![];
        for &k in &ids {
            let (Some(p), Some(q)) = (alive(k, i), alive(k, j)) else { continue };
            if let Some(m) = ground_mask {
                if !m(p.0, p.1) {
                    continue;
                }
            }
            let dd = ((q.0 - p.0) as f64).hypot((q.1 - p.1) as f64);
            let span = (j - i) as f64 / gap as f64;
            if dd < 1.0 * span.max(0.5) && ground_mask.is_none() {
                sv[k] += 1;
                still.0 += 1;
                still.1 += p.1 as f64 / tr.h as f64;
            } else if dd > 2.0 * span.max(0.5) || ground_mask.is_some() {
                pairs.push((ray_of(cam, p), ray_of(cam, q)));
                who.push(k);
            }
        }
        if let Some((r, inl)) = ransac(&pairs, thr, 300, (i * 7919 + j) as u64) {
            if inl.len() >= 6 {
                for &x in &inl {
                    gv[who[x]] += 1;
                    let p = alive(who[x], i).unwrap();
                    moving.0 += 1;
                    moving.1 += p.1 as f64 / tr.h as f64;
                }
                let m = pairs.len();
                keys.push((i, j, r, inl.iter().map(|&x| who[x]).collect(), m));
            }
        }
    }
    still.1 /= still.0.max(1) as f64;
    moving.1 /= moving.0.max(1) as f64;
    let ground: Vec<bool> = (0..tr.pts.len()).map(|k| gv[k] > 0 && gv[k] >= sv[k]).collect();
    let (mut tot, mut good) = (0usize, 0usize);
    let mut r: Vec<Option<M3>> = vec![None; n];
    r[0] = Some(I3);
    for i in first + 1..=last {
        let kfi = kf.iter().rev().find(|&&k| k < i).copied().unwrap_or(first);
        let Some(rk) = r[kfi - first] else { break };
        let mut pairs = vec![];
        for &k in &ids {
            if !ground[k] {
                continue;
            }
            if let (Some(p), Some(q)) = (alive(k, kfi), alive(k, i)) {
                pairs.push((ray_of(cam, p), ray_of(cam, q)));
            }
        }
        match ransac(&pairs, thr, 200, i as u64 * 31 + 5) {
            Some((m, inl)) if inl.len() >= 4 => {
                tot += pairs.len();
                good += inl.len();
                r[i - first] = Some(mm(&m, &rk));
            }
            _ => break,
        }
    }
    Rots {
        r,
        gap,
        ground_tracks: ground.iter().filter(|g| **g).count(),
        sky_tracks: (0..tr.pts.len()).filter(|&k| sv[k] > gv[k]).count(),
        ground,
        keys,
        inlier_share: good as f64 / tot.max(1) as f64,
        still,
        moving,
    }
}

/// How the camera moved in one shot, from the still and moving features.
pub fn motion_class(r: &Rots) -> &'static str {
    let (s, m) = (r.still.0 as f64, r.moving.0 as f64);
    if s + m < 30.0 {
        return "unknown (too few features)";
    }
    let fs = s / (s + m);
    if fs < 0.15 {
        "panning (stars and ground move together)"
    } else if fs > 0.9 || m < 20.0 {
        "fixed (little motion)"
    } else if r.still.1 < r.moving.1 {
        "tracked (stars still, ground moves)"
    } else {
        "fixed (ground still, stars move)"
    }
}

/// Median residual (px) of long-baseline ground pairs for a field of view; the pairs' inliers are held.
fn focal_cost(tr: &Tracks, pairs: &[(usize, usize, Vec<usize>)], lens: Lens, fov: f64) -> f64 {
    let cam = lens_cam(lens, fov, tr.w, tr.h);
    let mut all = vec![];
    for (i, j, ids) in pairs {
        let p: Vec<(V3, V3)> = ids.iter().filter_map(|&k| Some((ray_of(&cam, tr.at(k, *i)?), ray_of(&cam, tr.at(k, *j)?)))).collect();
        if p.len() < 6 {
            continue;
        }
        let r = horn(&p);
        for (a, b) in &p {
            let (x, y, _) = cam.pix(mv(&r, *a));
            let (u, v, _) = cam.pix(*b);
            all.push((x - u).hypot(y - v));
        }
    }
    if all.is_empty() {
        return f64::INFINITY;
    }
    percentile(&all, 50.0)
}

#[derive(Clone, Serialize)]
pub struct MountFit {
    /// Frames of the clip (counted from 1) that were converted.
    pub first: usize,
    pub last: usize,
    pub clip_frames: usize,
    /// Shots of the clip, (first, last) counted from 1, and the longest one.
    pub shots: Vec<(usize, usize)>,
    pub motion: String,
    pub lens: Lens,
    pub fov_deg: f64,
    pub k_px: f64,
    pub fov_fitted: bool,
    pub fov_scan: Vec<(f64, f64)>,
    pub tracking_size: (usize, usize),
    pub gap: usize,
    pub tracks: usize,
    pub ground_tracks: usize,
    pub sky_tracks: usize,
    pub inlier_share: f64,
    /// Polar axis of the mount in the camera frame of the reference frame (x right, y down, z along the lens axis),
    /// pointing so that the ground turns right-handed about it.
    pub axis: V3,
    pub axis_from_lens_axis_deg: f64,
    pub axis_px: Option<(f64, f64)>,
    pub ref_frame: usize,
    pub rate_deg: f64,
    pub total_deg: f64,
    pub resid_rms_deg: f64,
    pub resid_max_deg: f64,
    pub resid_rms_px: f64,
    pub rate_spread: f64,
    pub single_axis: bool,
    pub notes: Vec<String>,
    pub interval_s: Option<f64>,
    /// Interval that makes the rate the sidereal rate.
    pub implied_interval_s: f64,
    /// Per frame (counted from 1): turn from the reference frame and miss of the one-axis model, degrees.
    pub per_frame: Vec<(usize, f64, f64)>,
    #[serde(skip)]
    pub turned: Option<Turned>,
}

impl MountFit {
    pub fn lines(&self) -> Vec<String> {
        let mut v = vec![
            "Mount to fixed camera: the camera rotation of each frame measured from the ground and undone".to_string(),
            format!("  shots in the clip: {}", self.shots.iter().map(|s| format!("{}..{}", s.0, s.1)).collect::<Vec<_>>().join(", ")),
            format!("  converted: frames {} to {} of {} ({} frames), reference frame {}", self.first, self.last, self.clip_frames, self.last + 1 - self.first, self.ref_frame),
            format!("  camera motion: {}", self.motion),
            format!(
                "  lens: {} {}, field {:.1}° across the shorter side ({}), k = {:.1} px at {} x {}",
                self.lens.name(),
                self.lens.formula(),
                self.fov_deg,
                if self.fov_fitted { "fitted to the ground motion" } else { "given" },
                self.k_px,
                self.tracking_size.0,
                self.tracking_size.1
            ),
            format!("  tracks {}, ground {}, sky (still) {}, ground pairs that fit one rotation per frame {:.1} %, keyframe gap {}", self.tracks, self.ground_tracks, self.sky_tracks, 100.0 * self.inlier_share, self.gap),
            format!(
                "  one fixed axis: rate {:.5}° per frame, {:.2}° in all; axis {:.2}° from the lens axis{}",
                self.rate_deg,
                self.total_deg,
                self.axis_from_lens_axis_deg,
                self.axis_px.map_or(" (outside the frame)".to_string(), |p| format!(", at pixel ({:.1}, {:.1})", p.0, p.1))
            ),
            format!("  miss of the one-axis model: rms {:.3}° ({:.2} px), largest {:.3}°; spread of the rate between keyframes {:.1} %", self.resid_rms_deg, self.resid_rms_px, self.resid_max_deg, 100.0 * self.rate_spread),
        ];
        match self.interval_s {
            Some(t) => {
                let sid = 360.0 * t / SIDEREAL_DAY_S;
                v.push(format!("  sidereal rate at {t} s per frame: {sid:.5}° per frame; measured / sidereal = {:.4}", self.rate_deg / sid));
            }
            None => v.push(format!("  at the sidereal rate this is {:.2} s between frames", self.implied_interval_s)),
        }
        v.push(format!("  {}", if self.single_axis { "the motion is one rotation about one fixed axis at a steady rate: a polar-aligned mount" } else { "the motion is not one rotation about one fixed axis at a steady rate (pan, tilt or a change of rate)" }));
        for n in &self.notes {
            v.push(format!("  note: {n}"));
        }
        v
    }
}

/// Frames of a video at most `max_w` wide, as JPEG files in `dir`.
pub fn decode(file: &Path, dir: &Path, max_w: usize) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let out = Command::new("ffmpeg")
        .args(["-v", "error", "-nostdin", "-y", "-i"])
        .arg(file)
        .args(["-vf", &format!("scale='min({max_w},iw)':-2"), "-fps_mode", "passthrough", "-q:v", "2"])
        .arg(dir.join("%06d.jpg"))
        .output()
        .map_err(|_| "ffmpeg was not found: install it and put it on the PATH, or give a folder of frames".to_string())?;
    if !out.status.success() {
        return Err(format!("ffmpeg could not read {}: {}", file.display(), String::from_utf8_lossy(&out.stderr).trim()));
    }
    crate::pipeline::folder_frames(dir)
}

fn tmp_dir(tag: &str) -> PathBuf {
    crate::pipeline::work_dir().join(format!("star-trails-{tag}-{}-{}", std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_nanos())))
}

/// Frames of the input (decoded when it is a video) and the folder to delete afterwards.
pub fn input_frames(input: &Path, max_w: usize) -> Result<(Vec<PathBuf>, Option<Arc<TempDir>>), String> {
    if input.is_dir() {
        return Ok((crate::pipeline::folder_frames(input)?, None));
    }
    if !input.is_file() {
        return Err(format!("{}: not found", input.display()));
    }
    let t = tmp_dir("src");
    let keep = Arc::new(TempDir(t.clone()));
    Ok((decode(input, &t, max_w)?, Some(keep)))
}

/// Measures the camera rotation of the frames first..=last (indices into `frames`) and builds the fixed view.
pub fn convert(frames: &[PathBuf], tr: &Tracks, first: usize, last: usize, mo: &MountOpts, shots: Vec<(usize, usize)>, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<MountFit, String> {
    let fr = tr.factor as f64;
    let ground: Vec<[f64; 4]> = mo.ground.iter().map(|g| [g[0] / fr, g[1] / fr, g[2] / fr, g[3] / fr]).collect();
    let gm = move |x: f32, y: f32| ground.iter().any(|g| (x as f64) >= g[0] && (y as f64) >= g[1] && (x as f64) < g[0] + g[2] && (y as f64) < g[1] + g[3]);
    let gmask: Option<&dyn Fn(f32, f32) -> bool> = if mo.ground.is_empty() { None } else { Some(&gm) };
    let mut notes = vec![];
    let fov0 = mo.fov.unwrap_or(60.0);
    progress("mount: rotations from the ground", 0.3);
    let mut rots = rotations(tr, first, last, &lens_cam(mo.lens, fov0, tr.w, tr.h), gmask);
    let mut fov = fov0;
    let mut scan = vec![];
    if mo.fov.is_none() {
        // long baselines between keyframes with shared ground tracks
        let kf: Vec<usize> = rots.keys.iter().map(|k| k.0).collect();
        let mut long: Vec<(usize, usize, Vec<usize>)> = vec![];
        for &i in &kf {
            let mut best: Option<(usize, Vec<usize>)> = None;
            for &j in kf.iter().filter(|&&j| j > i) {
                let ids: Vec<usize> = (0..tr.pts.len()).filter(|&k| rots.ground[k] && tr.at(k, i).is_some() && tr.at(k, j).is_some()).collect();
                if ids.len() >= 15 {
                    best = Some((j, ids));
                }
            }
            if let Some((j, ids)) = best {
                long.push((i, j, ids));
            }
        }
        long.sort_by_key(|l| std::cmp::Reverse(l.1 - l.0));
        long.truncate(12);
        // inliers of each long pair at the starting field
        let cam0 = lens_cam(mo.lens, fov0, tr.w, tr.h);
        let long: Vec<(usize, usize, Vec<usize>)> = long
            .into_iter()
            .filter_map(|(i, j, ids)| {
                let p: Vec<(V3, V3)> = ids.iter().map(|&k| (ray_of(&cam0, tr.at(k, i).unwrap()), ray_of(&cam0, tr.at(k, j).unwrap()))).collect();
                let (_, inl) = ransac(&p, 3.0 / cam0.k, 300, (i * 13 + j) as u64)?;
                (inl.len() >= 8).then(|| (i, j, inl.iter().map(|&x| ids[x]).collect()))
            })
            .collect();
        if long.is_empty() {
            notes.push(format!("too few long ground tracks to fit the field; {fov0:.0}° is assumed (give --fov)"));
        } else {
            let hi = if mo.lens.max_theta() < 1.6 { 150.0 } else { 220.0 };
            let mut x = 15.0;
            while x <= hi {
                scan.push((x, focal_cost(tr, &long, mo.lens, x)));
                x += 2.5;
            }
            let b = scan.iter().cloned().min_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0;
            let (mut lo, mut up) = ((b - 2.5f64).max(10.0), (b + 2.5f64).min(hi));
            let g = 0.618_033_988_75;
            for _ in 0..30 {
                let (m1, m2) = (up - g * (up - lo), lo + g * (up - lo));
                if focal_cost(tr, &long, mo.lens, m1) < focal_cost(tr, &long, mo.lens, m2) {
                    up = m2;
                } else {
                    lo = m1;
                }
            }
            fov = (lo + up) / 2.0;
            progress("mount: rotations with the fitted field", 0.45);
            rots = rotations(tr, first, last, &lens_cam(mo.lens, fov, tr.w, tr.h), gmask);
        }
    }
    let cam = lens_cam(mo.lens, fov, tr.w, tr.h);
    let ok = rots.r.iter().take_while(|r| r.is_some()).count();
    if ok < 10 {
        return Err(format!("the ground gives a rotation for only {ok} frames: no usable ground motion (motion: {})", motion_class(&rots)));
    }
    let last_ok = first + ok - 1;
    if last_ok < last {
        notes.push(format!("the ground was lost at frame {}; frames {} to {} are used", last_ok + 2, first + 1, last_ok + 1));
    }
    // re-reference to the middle frame and fit one axis at one rate
    let mid = first + ok / 2;
    let rmid_t = mt(&rots.r[mid - first].unwrap());
    let rr: Vec<M3> = (0..ok).map(|k| mm(&rots.r[k].unwrap(), &rmid_t)).collect();
    let (mut num, mut den) = ([0.0; 3], 0.0);
    for (k, r) in rr.iter().enumerate() {
        let t = (first + k) as f64 - mid as f64;
        num = add(num, scale(log_m(r), t));
        den += t * t;
    }
    let b = scale(num, 1.0 / den.max(1e-12));
    let rate = norm(b);
    let n = if rate > 1e-12 { normalize(b) } else { [0.0, 0.0, 1.0] };
    let mut per_frame = vec![];
    let mut res = vec![];
    for (k, r) in rr.iter().enumerate() {
        let t = (first + k) as f64 - mid as f64;
        let e = norm(log_m(&mm(&mt(&rot_m(n, rate * t)), r)));
        res.push(e);
        per_frame.push((first + k + 1, norm(log_m(r)).to_degrees() * if dot(log_m(r), n) < 0.0 { -1.0 } else { 1.0 }, e.to_degrees()));
    }
    let rms = (res.iter().map(|e| e * e).sum::<f64>() / res.len() as f64).sqrt();
    let rmax = res.iter().cloned().fold(0.0, f64::max);
    let rates: Vec<f64> = rots.keys.iter().filter(|k| k.1 <= last_ok).map(|k| norm(log_m(&k.2)) / (k.1 - k.0) as f64).collect();
    let rate_spread = if rates.len() > 2 {
        let m = rates.iter().sum::<f64>() / rates.len() as f64;
        (rates.iter().map(|r| (r - m).powi(2)).sum::<f64>() / rates.len() as f64).sqrt() / m.max(1e-12)
    } else {
        0.0
    };
    let rms_px = rms * cam.k;
    let single = rms_px < 1.5 && rate_spread < 0.25;
    let motion = motion_class(&rots).to_string();
    if motion.starts_with("fixed") {
        notes.push("the stars move and the ground holds still: this looks like fixed-camera footage, not tracked footage".into());
    }
    if motion.starts_with("panning") {
        notes.push("stars and ground move together: a pan or tilt of the camera, not a tracking mount".into());
    }
    if rots.inlier_share < 0.8 {
        notes.push(format!("{:.0} % of the ground pairs do not fit the rotation of their frame (near ground with parallax, moving objects or bad tracks); they are left out", 100.0 * (1.0 - rots.inlier_share)));
    }
    let interval_s = mo.interval;
    // output at the frame size: the lens scaled from the tracking grid
    let (fw, fh) = image::image_dimensions(&frames[first]).map(|d| (d.0 as usize, d.1 as usize)).map_err(|e| e.to_string())?;
    let full = Fisheye { cx: (fw as f64 - 1.0) / 2.0, cy: (fh as f64 - 1.0) / 2.0, k: cam.k * fw as f64 / tr.w as f64, model: cam.model };
    let lim = full.model.max_theta();
    let mut rot: Vec<Option<M3>> = vec![None; frames.len()];
    for (k, r) in rr.iter().enumerate() {
        rot[first + k] = Some(*r);
    }
    let axis_px = {
        let (x, y, th) = full.pix(n);
        (th < lim && x >= 0.0 && y >= 0.0 && x < fw as f64 && y < fh as f64).then_some((x, y))
    };
    Ok(MountFit {
        first: first + 1,
        last: last_ok + 1,
        clip_frames: frames.len(),
        shots: shots.iter().map(|s| (s.0 + 1, s.1 + 1)).collect(),
        motion,
        lens: mo.lens,
        fov_deg: fov,
        k_px: full.k,
        fov_fitted: mo.fov.is_none() && !scan.is_empty(),
        fov_scan: scan,
        tracking_size: (tr.w, tr.h),
        gap: rots.gap,
        tracks: tr.pts.iter().enumerate().filter(|(k, _)| tr.start[*k] <= last_ok && tr.start[*k] + tr.pts[*k].len() > first).count(),
        ground_tracks: rots.ground_tracks,
        sky_tracks: rots.sky_tracks,
        inlier_share: rots.inlier_share,
        axis: n,
        axis_from_lens_axis_deg: angle(n, [0.0, 0.0, 1.0]).to_degrees(),
        axis_px,
        ref_frame: mid + 1,
        rate_deg: rate.to_degrees(),
        total_deg: rate.to_degrees() * (ok - 1) as f64,
        resid_rms_deg: rms.to_degrees(),
        resid_max_deg: rmax.to_degrees(),
        resid_rms_px: rms_px,
        rate_spread,
        single_axis: single,
        notes,
        interval_s,
        implied_interval_s: rate.to_degrees() / 360.0 * SIDEREAL_DAY_S,
        per_frame,
        turned: Some(Turned { frames: frames.to_vec(), mirror: mo.mirror, cam: Cam::Fisheye(full), lim, w: fw, h: fh, rot, left: "tracked (as filmed)", right: "fixed view", keep: vec![] }),
    })
}

/// Frame step for the trail analysis of a fixed view: only for very slow footage, so that a star 30° or more from
/// the pole moves at least about 0.5 px between the frames compared (the analysis also picks its own pair step).
pub fn analysis_every(fit: &MountFit) -> usize {
    let px = fit.rate_deg.to_radians() * fit.k_px * 0.5;
    let n = fit.last + 1 - fit.first;
    if px <= 0.0 {
        return 1;
    }
    ((0.5 / px).round() as usize).clamp(1, (n / 40).max(1))
}

/// Writes every `every`-th converted frame as a PNG file, and the trail stack of all of them (maximum of the
/// high-pass of every frame).
pub fn write_frames(t: &Turned, dir: &Path, every: usize, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<(Vec<PathBuf>, RgbImage), String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let (w, h) = (t.w, t.h);
    let rays = t.rays(w, h);
    let list = t.list();
    let mut out = vec![];
    let mut acc = vec![0u8; w * h];
    let r = ((6.0 * w.min(h) as f64 / 1024.0).round() as usize).max(2);
    for (ci, chunk) in list.chunks(16).enumerate() {
        let got: Vec<(Option<PathBuf>, Vec<u8>)> = chunk
            .par_iter()
            .enumerate()
            .map(|(k, &i)| {
                let im = t.render(&rays, w, h, i)?.1;
                let n = ci * 16 + k;
                let p = (n % every.max(1) == 0).then(|| dir.join(format!("{:06}.png", n + 1)));
                if let Some(p) = &p {
                    im.save(p).map_err(|e| format!("{}: {e}", p.display()))?;
                }
                let g: Vec<u8> = im.as_raw().chunks(3).map(|c| ((c[0] as u32 * 77 + c[1] as u32 * 150 + c[2] as u32 * 29) >> 8) as u8).collect();
                Ok((p, crate::track::highpass(&g, w, h, r)))
            })
            .collect::<Result<_, String>>()?;
        for (p, hp) in got {
            acc.iter_mut().zip(&hp).for_each(|(a, b)| *a = (*a).max(*b));
            out.extend(p);
        }
        progress("mount: writing the fixed view", (ci * 16) as f32 / list.len().max(1) as f32);
    }
    Ok((out, stretch_rgb(&acc, w, h)))
}

/// The whole conversion of tracked footage, then the normal analysis of the fixed view.
pub struct FromMount {
    pub fit: MountFit,
    pub stack: RgbImage,
    pub analysis: Result<Analysis, String>,
}

pub fn from_mount(input: &Path, o: &Opts, mo: &MountOpts, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<FromMount, String> {
    progress("mount: reading the frames", 0.0);
    let (all, keep) = input_frames(input, mo.max_width)?;
    let (a0, b0) = match mo.frames {
        Some((a, b)) => (a.max(1) - 1, b.min(all.len()) - 1),
        None => (0, all.len() - 1),
    };
    if a0 > b0 {
        return Err("--frames: the range is outside the clip".into());
    }
    let frames = all[a0..=b0].to_vec();
    let (w, _) = image::image_dimensions(&frames[0]).map(|d| (d.0 as usize, d.1 as usize)).map_err(|e| e.to_string())?;
    let factor = w.div_ceil(mo.max_width.max(64)).max(1);
    let fr = factor as f32;
    let ground = mo.ground.clone();
    let keep_fn: Option<Box<dyn Fn(f32, f32) -> bool + Sync>> = if ground.is_empty() {
        None
    } else {
        Some(Box::new(move |x: f32, y: f32| ground.iter().any(|g| (x * fr) as f64 >= g[0] && (y * fr) as f64 >= g[1] && ((x * fr) as f64) < g[0] + g[2] && ((y * fr) as f64) < g[1] + g[3])))
    };
    let tr = klt::track(&frames, &klt::TrackOpts { factor, mirror: mo.mirror, max_n: 600, keep: keep_fn }, &|f| progress("mount: tracking features (KLT)", 0.05 + 0.25 * f))?;
    let shots = tr.shots();
    let (s0, s1) = *shots.iter().max_by_key(|s| s.1 - s.0).unwrap();
    let mut fit = convert(&frames, &tr, s0, s1, mo, shots, progress)?;
    // numbers counted in the whole clip
    fit.first += a0;
    fit.last += a0;
    fit.ref_frame += a0;
    fit.clip_frames = all.len();
    fit.shots = fit.shots.iter().map(|s| (s.0 + a0, s.1 + a0)).collect();
    for p in fit.per_frame.iter_mut() {
        p.0 += a0;
    }
    let t = fit.turned.as_mut().unwrap();
    t.keep.extend(keep.iter().cloned());
    let out_dir = tmp_dir("fixed");
    let guard = Arc::new(TempDir(out_dir.clone()));
    let every = analysis_every(&fit);
    let t = fit.turned.as_ref().unwrap();
    let (_, stack) = write_frames(t, &out_dir, every, progress)?;
    if every > 1 {
        fit.notes.push(format!("the trail analysis uses every {every}th frame of the fixed view, so the stars move at least about 0.5 px between the frames it compares"));
    }
    progress("mount: analysing the fixed view", 0.6);
    let mut oo = o.clone();
    oo.kind = Some(crate::pipeline::Kind::Fisheye);
    // the fixed view has the lens of the footage: the trail fit keeps its rule and fits its centre and scale
    oo.lens = Some(oo.lens.unwrap_or(mo.lens));
    oo.frames = None;
    oo.mirrored = false;
    let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("clip").to_string();
    let analysis = crate::pipeline::analyze(&out_dir, &oo, &|m, f| progress(m, 0.6 + 0.4 * f)).map(|mut a| {
        a.stem = format!("{stem}_fixed_view");
        a.input = input.display().to_string();
        a.tmp = Some(guard.clone());
        a
    });
    Ok(FromMount { fit, stack, analysis })
}

impl FromMount {
    /// Pole of the trail fit of the fixed view next to the mount axis, as lines.
    pub fn compare_lines(&self) -> Vec<String> {
        let Ok(a) = &self.analysis else { return vec![] };
        let t = &self.fit;
        let pole = a.sky.pole;
        let n = if dot(t.axis, pole) >= 0.0 { t.axis } else { scale(t.axis, -1.0) };
        let (px, py) = (a.pole_px.0, a.pole_px.1);
        let mut v = vec!["Mount axis from the ground against the pole from the trails of the fixed view".to_string()];
        v.push(format!(
            "  angle between the mount axis and the pole of the trails, each in its own lens fit (camera axes shared): {:.3}°",
            angle(n, pole).to_degrees()
        ));
        if let Some(Cam::Fisheye(f)) = t.turned.as_ref().map(|x| x.cam) {
            let (x, y, th) = f.pix(n);
            let inside = |x: f64, y: f64| x >= 0.0 && y >= 0.0 && x < a.w as f64 && y < a.h as f64;
            if th < f.model.max_theta() && inside(x, y) && inside(px, py) {
                v.push(format!("  mount axis at pixel ({x:.1}, {y:.1}); pole of the trails at pixel ({px:.1}, {py:.1}); {:.1} px apart", (x - px).hypot(y - py)));
            }
        }
        v
    }

    pub fn write(&self, dir: &Path, stem: &str, progress: &(dyn Fn(&str, f32) + Sync), videos: bool) -> Result<Vec<PathBuf>, String> {
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        let mut out = vec![];
        let p = dir.join(format!("{stem}_fixed_view_trails.png"));
        self.stack.save(&p).map_err(|e| e.to_string())?;
        out.push(p);
        let j = dir.join(format!("{stem}_mount_conversion.json"));
        std::fs::write(&j, serde_json::to_string_pretty(&self.fit).unwrap()).map_err(|e| e.to_string())?;
        out.push(j);
        if videos {
            if let Some(t) = &self.fit.turned {
                let (a, b) = (dir.join(format!("{stem}_fixed_view.mp4")), dir.join(format!("{stem}_mount_to_fixed_side_by_side.mp4")));
                t.write_videos(&a, &b, 25.0, progress)?;
                out.extend([a, b]);
            }
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------- shots of a compilation

#[derive(Clone, Serialize)]
pub struct ShotRow {
    pub shot: usize,
    pub first: usize,
    pub last: usize,
    pub seconds: f64,
    pub motion: String,
    pub still: usize,
    pub moving: usize,
    pub converted: Option<String>,
    pub fit: Option<String>,
}

/// Cuts a compilation into shots, says how the camera moved in each, and converts the tracked ones.
pub fn shots(input: &Path, out: &Path, o: &Opts, mo: &MountOpts, min_frames: usize, fps: f64, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<Vec<ShotRow>, String> {
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    progress("shots: reading the video", 0.0);
    let (frames, _keep) = input_frames(input, mo.max_width)?;
    let tr = klt::track(&frames, &klt::TrackOpts { factor: 1, mirror: mo.mirror, max_n: 400, keep: None }, &|f| progress("shots: tracking and cuts", 0.1 + 0.3 * f))?;
    // shots: hard cuts and crossfades between different views (the scene split), not only the hard cuts of the tracker
    let thumbs: Vec<Vec<f32>> = {
        use rayon::prelude::*;
        frames.par_iter().map(|f| load_gray_m(f, mo.mirror).map(|(w, h, g)| crate::scenes::thumb(&g, w, h).0)).collect::<Result<_, _>>()?
    };
    let list = crate::scenes::split(&thumbs, 10).scenes;
    let mut rows = vec![];
    let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("clip").to_string();
    for (si, &(a, b)) in list.iter().enumerate() {
        let n = b + 1 - a;
        let mut row = ShotRow { shot: si + 1, first: a + 1, last: b + 1, seconds: n as f64 / fps, motion: "too short".into(), still: 0, moving: 0, converted: None, fit: None };
        if n >= min_frames {
            let r = rotations(&tr, a, b, &lens_cam(mo.lens, mo.fov.unwrap_or(60.0), tr.w, tr.h), None);
            row.motion = motion_class(&r).to_string();
            (row.still, row.moving) = (r.still.0, r.moving.0);
            if row.motion.starts_with("tracked") {
                progress(&format!("shots: converting shot {}", si + 1), 0.4 + 0.6 * si as f32 / list.len() as f32);
                match convert(&frames, &tr, a, b, mo, vec![(a, b)], &|_, _| {}) {
                    Ok(fit) => {
                        let name = format!("{stem}_shot{:03}", si + 1);
                        let dir = tmp_dir("shot");
                        let guard = Arc::new(TempDir(dir.clone()));
                        let every = analysis_every(&fit);
                        let (_, stack) = write_frames(fit.turned.as_ref().unwrap(), &dir, every, &|_, _| {})?;
                        let mut oo = o.clone();
                        oo.kind = Some(crate::pipeline::Kind::Fisheye);
                        oo.lens = Some(mo.lens);
                        let an = crate::pipeline::analyze(&dir, &oo, &|_, _| {}).map(|mut x| {
                            x.stem = format!("{name}_fixed_view");
                            x.tmp = Some(guard.clone());
                            x
                        });
                        let fm = FromMount { fit, stack, analysis: an };
                        fm.write(out, &name, &|_, _| {}, mo.videos)?;
                        let mut txt = fm.fit.lines().join("\n");
                        match &fm.analysis {
                            Ok(x) => {
                                txt += "\n";
                                txt += &fm.compare_lines().join("\n");
                                txt += "\n\n";
                                txt += &crate::results::text(x, false, false);
                                let _ = x.write(&out.join(&name));
                            }
                            Err(e) => txt += &format!("\n  analysis of the fixed view stopped: {e}"),
                        }
                        let _ = std::fs::write(out.join(format!("{name}_report.txt")), &txt);
                        row.converted = Some(format!("{name}_fixed_view.mp4"));
                        row.fit = Some(format!(
                            "axis {:.1}° from the lens axis, {:.4}°/frame, model miss {:.2} px, {}",
                            fm.fit.axis_from_lens_axis_deg,
                            fm.fit.rate_deg,
                            fm.fit.resid_rms_px,
                            if fm.fit.single_axis { "one axis" } else { "not one axis" }
                        ));
                    }
                    Err(e) => row.fit = Some(format!("conversion stopped: {e}")),
                }
            }
        }
        rows.push(row);
    }
    let j = out.join(format!("{stem}_shots.json"));
    std::fs::write(&j, serde_json::to_string_pretty(&rows).unwrap()).map_err(|e| e.to_string())?;
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn horn_and_log() {
        let n = normalize([0.3, -0.4, 0.85]);
        let r = rot_m(n, 0.37);
        let lg = log_m(&r);
        assert!((norm(lg) - 0.37).abs() < 1e-12 && angle(normalize(lg), n) < 1e-6);
        let mut rng = Rng(3);
        let p: Vec<(V3, V3)> = (0..20)
            .map(|_| {
                let a = normalize([rng.next() - 0.5, rng.next() - 0.5, rng.next() + 0.2]);
                (a, mv(&r, a))
            })
            .collect();
        let h = horn(&p);
        for i in 0..3 {
            for j in 0..3 {
                assert!((h[i][j] - r[i][j]).abs() < 1e-9, "{h:?} {r:?}");
            }
        }
        let rr = mm(&r, &mt(&r));
        assert!((rr[0][0] - 1.0).abs() < 1e-12 && rr[0][1].abs() < 1e-12);
        let mut q = p.clone();
        q[3].1 = normalize([1.0, 2.0, 3.0]);
        q[7].1 = normalize([-1.0, 0.0, 3.0]);
        let (m, inl) = ransac(&q, 1e-6, 100, 1).unwrap();
        assert_eq!(inl.len(), 18);
        assert!((m[1][2] - r[1][2]).abs() < 1e-9);
    }

    #[test]
    fn rodrigues_matrix_matches_rotate() {
        let n = normalize([0.1, 0.7, -0.3]);
        let v = normalize([0.4, -0.2, 0.9]);
        let a = mv(&rot_m(n, 1.1), v);
        let b = rotate(v, n, 1.1);
        assert!(angle(a, b) < 1e-6);
    }
}

/// Commands of the two conversions that are not `analyze`: `shots` and `mount-test`. None: not one of them.
pub fn cli(a: &[String]) -> Option<Result<(), String>> {
    match a.first()?.as_str() {
        "shots" => Some(shots_cli(&a[1..])),
        "mount-test" => Some((|| {
            let out = PathBuf::from(a.get(1).ok_or("mount-test OUTDIR [--no-video]")?);
            let videos = !a.iter().any(|x| x == "--no-video");
            let only = a.iter().position(|x| x == "--case").and_then(|i| a.get(i + 1)).cloned();
            let lines = crate::mount_synth::run_all(&out, videos, only.as_deref())?;
            std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
            std::fs::write(out.join("mount_test.txt"), lines.join("\n") + "\n").map_err(|e| e.to_string())?;
            println!("{}", lines.join("\n"));
            Ok(())
        })()),
        _ => None,
    }
}

fn shots_cli(a: &[String]) -> Result<(), String> {
    let mut input = None;
    let mut out = None;
    let (mut mo, mut min_frames, mut fps) = (MountOpts { max_width: 960, ..MountOpts::default() }, 60usize, 29.97);
    let mut it = a.iter();
    while let Some(x) = it.next() {
        if x == "--no-video" {
            mo.videos = false;
            continue;
        }
        if let Some(k) = x.strip_prefix("--") {
            let v = it.next().ok_or(format!("--{k} needs a value"))?;
            let num = |v: &str| v.trim().parse::<f64>().map_err(|_| format!("--{k}: '{v}' is not a number"));
            match k {
                "out" => out = Some(PathBuf::from(v)),
                "width" => mo.max_width = num(v)? as usize,
                "min-frames" => min_frames = num(v)? as usize,
                "fps" => fps = num(v)?,
                "fov" => mo.fov = Some(num(v)?),
                "lens" => mo.lens = v.parse::<Lens>()?,
                _ => return Err(format!("shots: unknown option --{k}")),
            }
        } else {
            input = Some(PathBuf::from(x));
        }
    }
    let input = input.ok_or("shots VIDEO --out DIR [--width 960] [--min-frames 60] [--fps 29.97] [--lens L] [--fov DEG] [--no-video]")?;
    let out = out.unwrap_or_else(|| input.parent().unwrap_or(Path::new(".")).join("star_trails_shots"));
    let rows = shots(&input, &out, &Opts::default(), &mo, min_frames, fps, &|m, f| eprintln!("[{:3.0}%] {m}", f * 100.0))?;
    println!("shot  frames          seconds  motion");
    for r in &rows {
        println!("{:4}  {:6}..{:<6}  {:7.1}  {}{}", r.shot, r.first, r.last, r.seconds, r.motion, r.fit.as_ref().map_or(String::new(), |f| format!("\n      {f}")));
    }
    println!("wrote {}", out.display());
    Ok(())
}
