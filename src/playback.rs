//! Playback of the source footage in the three views, with the circles of fixed declination, and the mp4 export.

use crate::camera::Cam;
use crate::imgproc::{load_rgb_m, polyline, remap};
use crate::pipeline::{Analysis, TempDir};
use crate::sky::{Sky, AMBER};
use image::RgbImage;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum View {
    Input,
    Pano,
    Cel,
}

/// Inverse map of a view: the source pixel of each display pixel.
pub struct ViewMap {
    pub w: usize,
    pub h: usize,
    pub src: Vec<Option<(f64, f64)>>,
}

/// Everything playback needs from an analysis; cheap to clone and to move to a worker thread.
#[derive(Clone)]
pub struct Player {
    pub frames: Vec<PathBuf>,
    pub used: Vec<bool>,
    pub cam: Cam,
    pub sky: Sky,
    pub w: usize,
    pub h: usize,
    pub heads: Arc<Vec<Vec<(f64, f64)>>>,
    pub factor: f64,
    pub mirror: bool,
    _tmp: Option<Arc<TempDir>>,
}

impl Player {
    pub fn new(a: &Analysis) -> Player {
        Player {
            frames: a.frame_paths.clone(),
            used: a.used.clone(),
            cam: a.cam,
            sky: a.sky.clone(),
            w: a.w,
            h: a.h,
            heads: Arc::new(a.heads.clone()),
            factor: a.detect.map_or(1.0, |d| d.factor as f64),
            mirror: a.mirrored,
            _tmp: a.tmp.clone(),
        }
    }

    /// Frame indices to play: the used frames, or all of them.
    pub fn list(&self, all: bool) -> Vec<usize> {
        (0..self.frames.len()).filter(|&i| all || self.used[i]).collect()
    }

    /// Display size of a view, no side above `max`.
    pub fn size(&self, view: View, max: usize) -> (usize, usize) {
        let even = |v: f64| ((v as usize) / 2 * 2).max(2);
        match view {
            View::Input => {
                let s = (max as f64 / self.w.max(self.h) as f64).min(1.0);
                (even(self.w as f64 * s), even(self.h as f64 * s))
            }
            _ => (even(max as f64), even(max as f64 / 2.0)),
        }
    }

    pub fn map(&self, view: View, dw: usize, dh: usize) -> ViewMap {
        let (sx, sy) = (self.w as f64 / dw as f64, self.h as f64 / dh as f64);
        let src = (0..dw * dh)
            .into_par_iter()
            .map(|i| {
                let (x, y) = (i % dw, i / dw);
                match view {
                    View::Input => Some(((x as f64 + 0.5) * sx - 0.5, (y as f64 + 0.5) * sy - 0.5)),
                    View::Pano => self.sky.pano_src(&self.cam, x, y, dw, dh),
                    View::Cel => self.sky.cel_src(&self.cam, x, y, dw, dh),
                }
            })
            .collect();
        ViewMap { w: dw, h: dh, src }
    }

    /// One source frame laid out in a view.
    pub fn render(&self, m: &ViewMap, idx: usize) -> Result<RgbImage, String> {
        let f = load_rgb_m(&self.frames[idx], self.mirror)?;
        let (fw, fh) = (f.width() as usize, f.height() as usize);
        let d = remap(f.as_raw(), fw, fh, 3, m.w, m.h, |x, y| m.src[y * m.w + x]);
        Ok(RgbImage::from_raw(m.w as u32, m.h as u32, d).unwrap())
    }

    /// Point of a sky direction in a view, as a share of the display width and height.
    fn view_point(&self, view: View, v: crate::camera::V3) -> Option<(f32, f32)> {
        match view {
            View::Input => self.cam.pix(v, self.sky.lim).map(|(x, y)| (((x + 0.5) / self.w as f64) as f32, ((y + 0.5) / self.h as f64) as f32)),
            View::Pano => {
                let (x, y) = self.sky.pano_pix(v, 1, 1);
                Some(((x + 0.5) as f32, (y + 0.5) as f32))
            }
            View::Cel => {
                let (h, dec) = self.sky.hour_dec(v);
                Some((((h + PI) / TAU) as f32, ((self.sky.dec_top - dec.to_degrees()) / (self.sky.dec_top + 90.0)) as f32))
            }
        }
    }

    /// Circles of fixed declination in a view, as shares of the display size; None breaks the line.
    pub fn circles(&self, view: View) -> Vec<Vec<Option<(f32, f32)>>> {
        self.sky
            .circle_decs()
            .into_iter()
            .map(|d| {
                if view == View::Cel {
                    let y = ((self.sky.dec_top - d) / (self.sky.dec_top + 90.0)) as f32;
                    return (0..=64).map(|i| Some((i as f32 / 64.0, y))).collect();
                }
                self.sky.circle(d).into_iter().map(|v| self.view_point(view, v)).collect()
            })
            .collect()
    }

    /// Star heads found in frame `idx`, as shares of the display size.
    pub fn heads_at(&self, view: View, idx: usize) -> Vec<(f32, f32)> {
        if idx == 0 || idx > self.heads.len() {
            return vec![];
        }
        self.heads[idx - 1]
            .iter()
            .filter_map(|&(x, y)| {
                let (fx, fy) = (x * self.factor, y * self.factor);
                if view == View::Input {
                    return Some((((fx + 0.5) / self.w as f64) as f32, ((fy + 0.5) / self.h as f64) as f32));
                }
                self.view_point(view, self.cam.ray(fx, fy))
            })
            .collect()
    }
}

/// Lines of the circles drawn into an image (wrap jumps broken).
pub fn draw_circles(img: &mut RgbImage, lines: &[Vec<Option<(f32, f32)>>]) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = (w as f64 / 700.0).max(1.5);
    for l in lines {
        let pts: Vec<Option<(f64, f64)>> = l.iter().map(|p| p.map(|(x, y)| (x as f64 * w as f64 - 0.5, y as f64 * h as f64 - 0.5))).collect();
        polyline(img, w, h, 3, &pts, &AMBER, lw, w as f64 / 2.0);
    }
}

/// Writes one mp4 per view (the used frames, circles drawn) with ffmpeg. Returns the files written.
pub fn write_videos(a: &Analysis, dir: &Path, fps: f64, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<Vec<PathBuf>, String> {
    if a.frame_paths.len() < 2 {
        return Ok(vec![]);
    }
    let p = Player::new(a);
    let list = p.list(false);
    let first = if matches!(a.cam, Cam::Fisheye(_)) { "fisheye" } else { "input" };
    let mut out = vec![];
    for (vi, (view, name, max)) in [(View::Input, first, 1280usize), (View::Pano, "360", 1920), (View::Cel, "declination", 1920)].into_iter().enumerate() {
        let (dw, dh) = p.size(view, max);
        let m = p.map(view, dw, dh);
        let lines = p.circles(view);
        let file = dir.join(format!("{}_{name}_play.mp4", a.stem));
        let mut child = Command::new("ffmpeg")
            .args(["-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", &format!("{dw}x{dh}"), "-r", &format!("{fps}"), "-i", "-"])
            .args(["-vf", &crate::mount::fit_filter(), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-movflags", "+faststart"])
            .arg(&file)
            .stdin(Stdio::piped())
            .spawn()
            .map_err(|_| "ffmpeg was not found: install it and put it on the PATH to write the playback videos".to_string())?;
        let mut stdin = child.stdin.take().unwrap();
        for (ci, chunk) in list.chunks(16).enumerate() {
            let imgs: Vec<RgbImage> = chunk
                .par_iter()
                .map(|&i| {
                    let mut im = p.render(&m, i)?;
                    draw_circles(&mut im, &lines);
                    Ok(im)
                })
                .collect::<Result<_, String>>()?;
            for im in imgs {
                stdin.write_all(im.as_raw()).map_err(|e| format!("ffmpeg: {e}"))?;
            }
            progress(&format!("video: {name}"), (vi as f32 + (ci * 16) as f32 / list.len() as f32) / 3.0);
        }
        drop(stdin);
        let st = child.wait().map_err(|e| e.to_string())?;
        if !st.success() {
            return Err(format!("ffmpeg could not write {}", file.display()));
        }
        out.push(file);
    }
    Ok(out)
}
