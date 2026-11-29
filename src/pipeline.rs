//! The whole analysis, shared by the window and the command line.

use crate::camera::{angle, Cam, Equirect, Fisheye, Lens};
use serde::Serialize;
use crate::imgproc::{histogram, load_gray_m, load_rgb_m};
use crate::photo::{self, PhotoFit};
use crate::sky::{self, LatEstimate, Sky};
use crate::slope::{self, SlopeTest};
use crate::track::{self, Detect, GapResult, Model, TrackFit};
use image::RgbImage;
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::process::Command;

pub const IMAGE_EXT: [&str; 5] = ["png", "jpg", "jpeg", "tif", "tiff"];
pub const VIDEO_EXT: [&str; 10] = ["mp4", "mov", "mkv", "avi", "webm", "m4v", "mts", "m2ts", "wmv", "mpg"];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Fisheye,
    Equirect,
    Photo,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Fisheye => "fisheye",
            Kind::Equirect => "equirect",
            Kind::Photo => "photo",
        }
    }
}

impl std::str::FromStr for Kind {
    type Err = String;
    fn from_str(s: &str) -> Result<Kind, String> {
        match s.to_ascii_lowercase().as_str() {
            "fisheye" | "fulldome" => Ok(Kind::Fisheye),
            "equirect" | "360" => Ok(Kind::Equirect),
            "photo" => Ok(Kind::Photo),
            o => Err(format!("unknown kind '{o}': use fisheye, equirect or photo")),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Opts {
    pub kind: Option<Kind>,
    pub lat: Option<f64>,
    pub size: (usize, usize),
    /// Frame gap of the head pairs; None: the largest gap up to 5 that the star motion allows.
    pub step: Option<usize>,
    /// Photo, fisheye: lens field across the shorter side of the frame (degrees) and lens centre (pixels).
    pub fov: Option<f64>,
    pub center: Option<(f64, f64)>,
    /// Fisheye lens model; None: fit all four and keep the lowest median miss.
    pub lens: Option<Lens>,
    /// Declination at the top of the layouts; None: the top of the covered sky, rounded up to 10 deg.
    pub dec_top: Option<f64>,
    /// Regions to ignore, (x, y, w, h) in frame pixels.
    pub masks: Vec<[f64; 4]>,
    /// Frames to use, first and last, counted from 1.
    pub frames: Option<(usize, usize)>,
    /// Hold the lens centre on the image circle (true) or fit it, started at the circle (false).
    pub center_on_circle: bool,
    /// Seconds between frames: holds the turn per frame at 360 deg x interval / 86,164.1 s.
    pub interval: Option<f64>,
    /// Flip every frame left to right before anything else.
    pub mirrored: bool,
    /// Camera height above a sea or flat-plain horizon, metres (horizon dip).
    pub height: Option<f64>,
    pub credit: String,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { kind: None, lat: None, size: (3200, 1600), step: None, fov: None, center: None, lens: None, dec_top: None, masks: vec![], frames: None, center_on_circle: false, interval: None, mirrored: false, height: None, credit: String::new() }
    }
}

/// One fisheye lens model in the comparison.
#[derive(Clone, Debug, Serialize)]
pub struct LensRow {
    pub model: Lens,
    /// Lens parameters fitted: centre (2), scale and the rule's extras.
    pub params: usize,
    pub median: f64,
    pub p75: f64,
    pub p90: f64,
    pub cx: f64,
    pub cy: f64,
    pub k: f64,
    pub fov_deg: f64,
    pub pole_from_axis_deg: f64,
    pub by_radius: Vec<Option<f64>>,
}

/// Long-gap rotation test for the footage and the two control skies.
#[derive(Clone, Debug, Serialize)]
pub struct GapTest {
    pub gaps: Vec<usize>,
    pub radius_px: f64,
    pub real: Vec<Option<GapResult>>,
    pub fixed: Vec<Option<GapResult>>,
    pub drift: Vec<Option<GapResult>>,
}

pub struct Analysis {
    pub input: String,
    pub stem: String,
    pub kind: Kind,
    pub kind_auto: bool,
    pub frames: usize,
    pub w: usize,
    pub h: usize,
    pub detect: Option<Detect>,
    pub heads_total: usize,
    pub track: Option<TrackFit>,
    pub photo: Option<PhotoFit>,
    /// Lens models compared (fisheye), the chosen one, and the unit of the miss (detection-grid px or deg).
    pub lenses: Vec<LensRow>,
    pub lens_chosen: Option<usize>,
    pub lens_auto: bool,
    pub miss_unit: &'static str,
    pub gaps: Option<GapTest>,
    /// Latitude from the footage: camera pointed straight up (fisheye) or level (360 frame).
    pub lat_est: Option<LatEstimate>,
    pub lat_given: Option<f64>,
    pub cam: Cam,
    pub sky: Sky,
    pub pole_px: (f64, f64),
    pub pole_axis_deg: f64,
    pub slope: SlopeTest,
    pub resid_hist: Vec<usize>,
    pub resid_unit: &'static str,
    pub sim_note: String,
    pub notes: Vec<String>,
    pub credit: String,
    pub size: (usize, usize),
    pub input_img: RgbImage,
    pub input_circles: RgbImage,
    pub pano: RgbImage,
    pub pano_circles: RgbImage,
    pub cel: RgbImage,
    pub cel_circles: RgbImage,
    /// Frames of the clip in the range used, which of them went into the analysis, and the frame shown by default.
    pub frame_paths: Vec<PathBuf>,
    pub used: Vec<bool>,
    pub view_frame: usize,
    /// Heads of each frame difference (detection grid).
    pub heads: Vec<Vec<(f64, f64)>>,
    pub masked_heads: usize,
    pub static_heads: usize,
    pub masks: Vec<[f64; 4]>,
    pub range_note: Option<String>,
    pub trails: Option<Trails>,
    /// The trail image built here (high-pass maximum over the used frames), detection-grid size.
    pub stack: Option<RgbImage>,
    pub stack_circles: Option<RgbImage>,
    /// Temporary folder of a decoded video; kept while the analysis is in use (playback reads from it).
    pub tmp: Option<std::sync::Arc<TempDir>>,
    /// Why frames were left out.
    pub drop_rules: Vec<track::DropRule>,
    /// Lens image circle in frame pixels, and the heads left out beyond 0.95 of its radius.
    pub circle: Option<track::Circle>,
    pub outside_heads: usize,
    pub center_on_circle: bool,
    pub lat: LatChecks,
    pub mirrored: bool,
    /// Both ends of the axis.
    pub two_pole: Option<crate::twopole::TwoPole>,
    /// The horizon found in the footage.
    pub horizon: Option<crate::horizon::Horizon>,
}

/// Other latitudes from the same footage, to show how firmly the footage fixes it.
#[derive(Clone, Debug, Default, Serialize)]
pub struct LatChecks {
    /// Latitude with the lens centre held on the image circle, and with it fitted.
    pub center_held: Option<f64>,
    pub center_free: Option<f64>,
    /// Latitudes of the lens rules whose median miss is within 10 % of the best: (rule, latitude).
    pub rules: Vec<(String, f64)>,
    pub rule_range: Option<(f64, f64)>,
    /// Turn per frame from the fit and from the timing, degrees, when an interval is given.
    pub turn_fit_deg: Option<f64>,
    pub turn_timing_deg: Option<f64>,
    pub interval_s: Option<f64>,
    /// Shown when the footage does not pin the lens down.
    pub warning: Option<String>,
    /// Why the latitude cannot be read from this framing; None when it can.
    pub not_measurable: Option<String>,
    /// Shown when the typed latitude and the sense of rotation disagree.
    pub sign_warning: Option<String>,
}

/// Where the trails of the trail views and the slope test come from.
#[derive(Clone, Debug, Serialize)]
pub struct Trails {
    /// True: built here by stacking; false: already in the footage.
    pub built: bool,
    pub frames: usize,
    /// Share of the star-pixel changes between frames that are a star leaving a pixel: near 0 when each frame keeps
    /// the trails of the frames before it.
    pub leave_share: f64,
}

impl Trails {
    pub fn text(&self) -> String {
        if self.built {
            format!("built by stacking {} frames", sep(self.frames))
        } else {
            "already in the footage (the last frame used)".to_string()
        }
    }
}

fn ext_of(p: &Path) -> String {
    p.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase()
}

/// Image files of a folder, sorted by name.
pub fn folder_frames(dir: &Path) -> Result<Vec<PathBuf>, String> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_file() && IMAGE_EXT.contains(&ext_of(p).as_str()))
        .collect();
    v.sort();
    if v.is_empty() {
        return Err(format!("{}: no png, jpg or tif frames in the folder", dir.display()));
    }
    Ok(v)
}

/// Frames of a video file, written by ffmpeg into a temporary folder.
fn video_frames(file: &Path, tmp: &Path) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(tmp).map_err(|e| e.to_string())?;
    // -fps_mode needs ffmpeg 5.1 or newer; older builds take -vsync
    let mut last = String::new();
    for sync in [["-fps_mode", "passthrough"], ["-vsync", "0"]] {
        let out = Command::new("ffmpeg")
            .args(["-v", "error", "-nostdin", "-y", "-i"])
            .arg(file)
            .args(sync)
            .arg(tmp.join("%06d.png"))
            .output()
            .map_err(|_| "ffmpeg was not found. Install ffmpeg and put it on the PATH, or give a folder of frames instead of the video.".to_string())?;
        if out.status.success() {
            return folder_frames(tmp);
        }
        last = String::from_utf8_lossy(&out.stderr).trim().to_string();
        if !last.contains("fps_mode") {
            break;
        }
    }
    Err(format!("ffmpeg could not read {}: {last}", file.display()))
}

fn is_equirect(w: usize, h: usize) -> bool {
    (w as f64 / h as f64 - 2.0).abs() < 0.02
}

pub struct TempDir(PathBuf);
impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub type Progress<'a> = &'a (dyn Fn(&str, f32) + Sync);

/// Camera with its pixel scale multiplied by `f` (for an image of a different size).
pub fn scale_cam(cam: &Cam, f: f64, w: usize, h: usize) -> Cam {
    match *cam {
        Cam::Fisheye(c) => Cam::Fisheye(Fisheye { cx: c.cx * f, cy: c.cy * f, k: c.k * f, model: c.model }),
        Cam::Equirect(_) => Cam::Equirect(Equirect { w, h }),
    }
}

/// Gray image stretched so the 99.9th percentile maps to 255, as RGB.
fn stretch(g: &[u8], w: usize, h: usize) -> (Vec<u8>, RgbImage) {
    let mut s: Vec<u8> = g.iter().copied().filter(|&v| v > 0).collect();
    let top = if s.is_empty() {
        1.0
    } else {
        let i = ((s.len() - 1) as f64 * 0.999) as usize;
        *s.select_nth_unstable(i).1 as f64
    };
    let gain = 255.0 / top.max(8.0);
    let gs: Vec<u8> = g.iter().map(|&v| (v as f64 * gain).min(255.0) as u8).collect();
    let rgb = RgbImage::from_raw(w as u32, h as u32, gs.iter().flat_map(|&v| [v, v, v]).collect()).unwrap();
    (gs, rgb)
}

pub fn analyze(input: &Path, o: &Opts, progress: Progress) -> Result<Analysis, String> {
    let mut notes = vec![];
    let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("star_trails").to_string();
    let mut tmp = None;
    let (all_frames, single) = if input.is_dir() {
        (folder_frames(input)?, false)
    } else if input.is_file() && IMAGE_EXT.contains(&ext_of(input).as_str()) {
        (vec![input.to_path_buf()], true)
    } else if input.is_file() {
        progress("ffmpeg: reading the video frames", 0.0);
        let t = std::env::temp_dir().join(format!("star-trails-{}-{}", std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_millis())));
        tmp = Some(std::sync::Arc::new(TempDir(t.clone())));
        (video_frames(input, &t)?, false)
    } else {
        return Err(format!("{}: not found", input.display()));
    };
    let (frames, range_note) = match o.frames {
        Some((a, b)) => {
            let n = all_frames.len();
            let (a, b) = (a.max(1), b.min(n));
            if a > b {
                return Err(format!("--frames {a}..{b}: the clip has {n} frames"));
            }
            (all_frames[a - 1..b].to_vec(), Some(format!("frames {a} to {b} of {n}")))
        }
        None => (all_frames, None),
    };
    let last = frames.last().unwrap().clone();
    let (w, h) = image::image_dimensions(&last).map(|d| (d.0 as usize, d.1 as usize)).map_err(|e| format!("{}: {e}", last.display()))?;
    let kind_auto = o.kind.is_none();
    let kind = match o.kind {
        Some(k) => k,
        None if single || frames.len() < 2 => Kind::Photo,
        None if is_equirect(w, h) => Kind::Equirect,
        None => Kind::Fisheye,
    };
    if kind == Kind::Photo && frames.len() > 1 {
        notes.push(format!("Photo mode on a frame sequence: the last frame ({}) is used as the photo.", last.file_name().and_then(|s| s.to_str()).unwrap_or("")));
    }
    let (mut track, mut photo, mut detect, mut heads_total) = (None, None, None, 0);
    let (mut lenses, mut lens_chosen, mut miss_unit) = (vec![], None, "px");
    let mut gap_input = None;
    let boot: Vec<crate::camera::V3>;
    let boot_method: String;
    let mut used = vec![true; frames.len()];
    let (mut heads, mut masked_heads, mut static_heads, mut trails, mut stack_gray) = (vec![], 0, 0, None, None);
    let mut view_frame = frames.len() - 1;
    let mut drop_rules = vec![];
    let (mut outside_heads, mut circle_full) = (0, None);
    let mut lat_checks = LatChecks::default();
    let mut split_src: Option<(Vec<[f64; 4]>, Model, Vec<f64>)> = None;
    let fish_row = |l: Lens, c: &Fisheye, s: crate::camera::V3, med: f64, p75: f64, p90: f64, by: Vec<Option<f64>>| {
        let pole = if s[2] >= 0.0 { s } else { crate::camera::scale(s, -1.0) };
        LensRow { model: l, params: 3 + l.extra(), median: med, p75, p90, cx: c.cx, cy: c.cy, k: c.k, fov_deg: c.fov_deg(w.min(h)), pole_from_axis_deg: angle(pole, [0.0, 0.0, 1.0]).to_degrees(), by_radius: by }
    };
    let (cam, s, turn) = if kind == Kind::Photo {
        progress("photo: fitting the pole to the streak directions", 0.1);
        let (_, _, gray_last) = load_gray_m(&last, o.mirrored)?;
        let eq = is_equirect(w, h);
        let (fits, best) = photo::fit(&gray_last, w, h, eq, o.center, o.fov, o.lens)?;
        if !eq {
            miss_unit = "deg";
            lenses = fits.iter().filter_map(|p| match p.cam { Cam::Fisheye(c) => Some(fish_row(c.model, &c, p.s, p.median_deg, p.p75_deg, p.p90_deg, p.by_radius.clone())), _ => None }).collect();
            lens_chosen = Some(best);
        }
        let p = fits.into_iter().nth(best).unwrap();
        progress("latitude: bootstrap of the pole (50 resamples)", 0.4);
        boot = photo::bootstrap_axes(&p, 50, 7);
        boot_method = format!("50 resamples of the {} streak points, drawn with replacement; lens fixed, pole fitted again for each", sep(p.points));
        let r = (p.cam, p.s, None);
        photo = Some(p);
        r
    } else {
        let equirect = kind == Kind::Equirect;
        if equirect && !is_equirect(w, h) {
            notes.push(format!("The frames are {w} x {h}; a 360 frame is normally twice as wide as it is high."));
        }
        let mut d = Detect::for_frames(w, h, equirect, o.step.unwrap_or(5).max(1));
        let (dw, dh) = (w / d.factor, h / d.factor);
        let n = frames.len();
        let sc = track::scan(&frames, &d, &track::ScanOpts { masks: o.masks.clone(), circle: !equirect, mirror: o.mirrored }, &|f| progress(&format!("heads: frame differences ({n} frames)"), 0.05 + 0.45 * f))?;
        for &i in &sc.dropped {
            used[i] = false;
        }
        if used.iter().filter(|u| **u).count() < 3 {
            return Err("fewer than 3 frames are left after the bright-frame check".into());
        }
        trails = Some(Trails { built: !sc.builds_up, frames: used.iter().filter(|u| **u).count(), leave_share: sc.leave_share });
        drop_rules = sc.rules.clone();
        outside_heads = sc.outside_heads;
        let circ = sc.circle.map(|c| (c.cx, c.cy, c.r));
        circle_full = sc.circle.map(|c| track::Circle { cx: c.cx * d.factor as f64, cy: c.cy * d.factor as f64, r: c.r * d.factor as f64, ..c });
        let turn_held = o.interval.map(|t| (t * d.step as f64 / 86164.1 * std::f64::consts::TAU).abs());
        let hold = track::Hold { center: if o.center_on_circle { circ.map(|c| (c.0, c.1)) } else { None }, turn: turn_held };
        stack_gray = Some((sc.stack.clone(), sc.w, sc.h));
        view_frame = sc.last_used;
        heads_total = sc.heads.iter().map(|v| v.len()).sum();
        if o.step.is_none() {
            // keep the step times the median motion of a star per frame under half the pair distance
            let p1 = track::pairs(&sc.heads, &Detect { step: 1, ..d });
            let mv: Vec<f64> = p1.iter().map(|q| (q[2] - q[0]).hypot(q[3] - q[1])).collect();
            if mv.len() > 100 {
                let med = crate::imgproc::percentile(&mv, 50.0).max(1e-3);
                d.motion = med;
                d.step = ((0.5 * d.max_dist / med).floor() as usize).clamp(1, 5);
            }
        }
        let pr = track::pairs(&sc.heads, &d);
        let fd = d.factor as f64;
        let (t, model) = if equirect {
            progress(&format!("fit: {} head pairs, 48 starts", pr.len()), 0.5);
            let m = Model::Equirect(Equirect { w: dw, h: dh });
            (track::fit_circle(&pr, dw, dh, m, None, hold)?, m)
        } else {
            progress(&format!("fit: {} head pairs, lens models", pr.len()), 0.5);
            let (fits, best) = track::fit_lenses(&pr, dw, dh, o.lens, circ, hold)?;
            // how firmly the footage fixes the latitude: the other lens rules, the centre held or free, the free turn
            let lat_of = |f: &TrackFit| crate::sky::lat_from_axis(f.s);
            let bestm = fits.iter().map(|f| f.fit.median_px).fold(f64::INFINITY, f64::min);
            lat_checks.rules = fits.iter().filter(|f| f.fit.median_px <= 1.1 * bestm).map(|f| (f.model.name().to_string(), lat_of(&f.fit))).collect();
            let lr: Vec<f64> = lat_checks.rules.iter().map(|r| r.1).collect();
            if lr.len() > 1 {
                lat_checks.rule_range = Some((lr.iter().cloned().fold(f64::INFINITY, f64::min), lr.iter().cloned().fold(f64::NEG_INFINITY, f64::max)));
            }
            let chosen = Model::Fisheye(fits[best].model);
            if let Some(c) = circ {
                let other = track::Hold { center: if o.center_on_circle { None } else { Some((c.0, c.1)) }, ..hold };
                if let Ok(f2) = track::fit_circle(&pr, dw, dh, chosen, circ, other) {
                    let (main, alt) = (lat_of(&fits[best].fit), lat_of(&f2));
                    if o.center_on_circle {
                        (lat_checks.center_held, lat_checks.center_free) = (Some(main), Some(alt));
                    } else {
                        (lat_checks.center_free, lat_checks.center_held) = (Some(main), Some(alt));
                    }
                }
            }
            if let Some(t) = turn_held {
                lat_checks.interval_s = o.interval;
                lat_checks.turn_timing_deg = Some(t.to_degrees() / d.step as f64);
                if let Ok(f3) = track::fit_circle(&pr, dw, dh, chosen, circ, track::Hold { turn: None, ..hold }) {
                    lat_checks.turn_fit_deg = Some(f3.a.abs().to_degrees() / d.step as f64);
                }
            }
            lenses = fits
                .iter()
                .map(|f| {
                    let Cam::Fisheye(c) = f.fit.cam else { unreachable!() };
                    let full = Fisheye { cx: c.cx * fd, cy: c.cy * fd, k: c.k * fd, model: c.model };
                    fish_row(f.model, &full, f.fit.s, f.fit.median_px, f.fit.p75_px, f.fit.p90_px, f.by_radius.clone())
                })
                .collect();
            lens_chosen = Some(best);
            (fits[best].fit.clone(), Model::Fisheye(fits[best].model))
        };
        let full = scale_cam(&t.cam, fd, w, h);
        progress("latitude: bootstrap of the pole (50 resamples)", 0.55);
        boot = track::bootstrap_axes(&pr, model, track::Hold { center: hold.center, turn: hold.turn.map(|_| t.a) }, &t.q, 50, 7);
        boot_method = format!(
            "50 resamples of the {} pairs, drawn with replacement; {} pole fitted again for each",
            sep(pr.len()),
            match (equirect, hold.center.is_some()) {
                (true, _) => "360 frame,",
                (false, true) => "lens rule and centre fixed; lens scale and",
                (false, false) => "lens rule fixed; lens centre, scale and",
            }
        );
        let r = (full, t.s, Some(t.a));
        split_src = Some((pr.clone(), model, t.q.clone()));
        gap_input = Some((model, t.q.clone(), t.cam, t.a.abs() / d.step as f64, d.side, d.step));
        masked_heads = sc.masked_heads;
        static_heads = sc.static_heads;
        heads = sc.heads;
        detect = Some(d);
        track = Some(t);
        r
    };
    // edge of the covered sky: the image circle, the frame corners for a wide frame, else half the shorter side
    let lim = match cam {
        Cam::Fisheye(f) => {
            let photo_r = photo.as_ref().and_then(|p| p.circle).map(|c| c.2);
            let r = match (circle_full.map(|c| c.r).or(photo_r), w.max(h) as f64 / w.min(h) as f64 > 1.2) {
                (Some(r), _) => r,
                (None, true) => [(0.0, 0.0), (w as f64, 0.0), (0.0, h as f64), (w as f64, h as f64)].iter().map(|p| (p.0 - f.cx).hypot(p.1 - f.cy)).fold(0.0, f64::max),
                (None, false) => w.min(h) as f64 / 2.0,
            };
            f.theta_at(r).min(f.model.max_theta()).min(std::f64::consts::PI)
        }
        Cam::Equirect(_) => std::f64::consts::PI,
    };
    let mut sky = Sky::new(&cam, s, turn, o.lat, lim);
    if let Some(t) = o.dec_top {
        sky.dec_top = t;
    }
    let lat_est = Some(LatEstimate::new(s, sky.south, &boot, boot_method));
    // both ends of the axis: the far end near the covered sky turns on the two-pole layout and the split fit
    let field_known = photo.as_ref().is_none_or(|p| p.circle.is_some() || o.fov.is_some());
    let mut two_pole = crate::twopole::ends(&cam, &sky, w, h, field_known, sky::lat_from_axis(s));
    if two_pole.active {
        if o.dec_top.is_none() {
            sky.dec_top = 90.0;
        }
        two_pole.split = match (&split_src, &photo) {
            (Some((pr, m, q)), _) => crate::twopole::split_track(pr, *m, q, sky.pole, sky.south),
            (None, Some(p)) => crate::twopole::split_photo(p, sky.pole, sky.south),
            _ => None,
        };
        if let Some(sp) = &two_pole.split {
            two_pole.equator = sp.mean_deg.abs() < crate::twopole::EQUATOR_DEG;
        }
    }
    if let Some(e) = &lat_est {
        let sign = if e.deg < 0.0 { -1.0 } else { 1.0 };
        for r in lat_checks.rules.iter_mut() {
            r.1 *= sign;
        }
        lat_checks.rule_range = lat_checks.rule_range.map(|(a, b)| if sign < 0.0 { (-b, -a) } else { (a, b) });
        lat_checks.center_held = lat_checks.center_held.map(|v| v * sign);
        lat_checks.center_free = lat_checks.center_free.map(|v| v * sign);
        let mut all: Vec<f64> = vec![e.deg];
        all.extend(lat_checks.rules.iter().map(|r| r.1));
        let spread_rules = lat_checks.rule_range.map_or(0.0, |(a, b)| b - a);
        let spread_centre = match (lat_checks.center_held, lat_checks.center_free) {
            (Some(a), Some(b)) => {
                all.extend([a, b]);
                (a - b).abs()
            }
            _ => 0.0,
        };
        if spread_rules > 1.0 || spread_centre > 1.0 {
            let (lo, hi) = (all.iter().map(|v| v.abs()).fold(f64::INFINITY, f64::min) * sign, all.iter().map(|v| v.abs()).fold(f64::NEG_INFINITY, f64::max) * sign);
            let f = |v: f64| format!("{:.1}° {}", v.abs(), if v < 0.0 { "S" } else { "N" });
            lat_checks.warning = Some(format!("The footage does not pin the lens down; the latitude range is {} to {}.", f(lo), f(hi)));
        }
    }
    if let (Some(l), Some(south)) = (o.lat, sky.south) {
        if turn.is_some() && (l < 0.0) != south {
            lat_checks.sign_warning = Some(format!(
                "The sense of rotation shows the {} celestial pole, but the latitude given is {}: the footage may be mirrored, or the latitude sign is wrong.",
                if south { "south" } else { "north" },
                if l < 0.0 { "south" } else { "north" }
            ));
        }
    }
    // latitude = 90 deg - pole angle needs the lens axis on the zenith: say when this framing cannot give it
    if let Cam::Fisheye(f) = cam {
        let field = f.fov_deg(w.min(h));
        let mut why = vec![];
        if matches!(f.model, Lens::Rectilinear | Lens::Brown { .. }) {
            why.push(format!("the {} lens rule cannot reach the horizon", f.model.name()));
        } else if field < 120.0 {
            why.push(format!("the field across the frame is {field:.0}°, under 120°"));
        }
        let (px, py, _) = f.pix(sky.pole);
        let edge = 0.05 * w.min(h) as f64;
        if !field_known {
            why.push("the lens field is not measured: no image circle was found and no --fov was given".to_string());
        }
        if !two_pole.active && (px < edge || py < edge || px > w as f64 - edge || py > h as f64 - edge) {
            why.push("the pole lies at the edge of the frame".to_string());
        }
        let rule_spread = lat_checks.rule_range.map_or(0.0, |(a, b)| b - a);
        let centre_spread = match (lat_checks.center_held, lat_checks.center_free) {
            (Some(a), Some(b)) => (a - b).abs(),
            _ => 0.0,
        };
        if rule_spread > 3.0 || centre_spread > 3.0 {
            why.push("the lens rules or the two centre fits give latitudes more than 3° apart".to_string());
        }
        if !why.is_empty() {
            lat_checks.not_measurable = Some(why.join("; "));
        }
    }
    // turn per frame about the visible pole: the hour angle of the control stars grows by this much per frame
    let vis_pole = sky.pole;
    let pole_turn = |a: f64, step: f64| a / step * crate::camera::dot(s, vis_pole).signum();
    let gaps = gap_input.map(|(model, q, dcam, rate, side, step)| {
        progress("rotation test: long frame gaps", 0.6);
        let nfr = frames.len();
        let mut g: Vec<usize> = [5usize, 30, 90].iter().map(|&g| if nfr >= 231 { g } else { ((g as f64 * nfr as f64 / 231.0).round() as usize).max(1) }).collect();
        g.dedup();
        g.retain(|&x| x + 3 < nfr);
        let radius = 40.0 * side / 2048.0;
        let dsky = Sky::new(&dcam, s, turn, o.lat, lim);
        let om = pole_turn(q[q.len() - 1], step as f64);
        let run = |heads: &[Vec<(f64, f64)>]| -> Vec<Option<GapResult>> { g.par_iter().map(|&x| track::gap_test(heads, model, &q, rate, x, radius)).collect() };
        let fixed_h = slope::track_heads(&dcam, &dsky, om, nfr, 0.0);
        let drift_h = slope::track_heads(&dcam, &dsky, om, nfr, slope::DRIFT);
        GapTest { gaps: g.clone(), radius_px: radius, real: run(&heads), fixed: run(&fixed_h), drift: run(&drift_h) }
    });
    let pole_px = match cam {
        Cam::Fisheye(f) => {
            let p = f.pix(sky.pole);
            (p.0, p.1)
        }
        Cam::Equirect(e) => e.pix(sky.pole),
    };
    let pole_axis_deg = angle(sky.pole, [0.0, 0.0, 1.0]).to_degrees();

    // the trail image: built here when the footage does not hold the trails, else the last used frame
    let built = trails.as_ref().is_some_and(|t| t.built);
    let stack = stack_gray.map(|(g, sw, sh)| stretch(&g, sw, sh));
    let (src_img, src_gray, src_cam) = match (&stack, built) {
        (Some((g, rgb)), true) => {
            let f = rgb.width() as f64 / w as f64;
            (rgb.clone(), g.clone(), scale_cam(&cam, f, rgb.width() as usize, rgb.height() as usize))
        }
        _ => {
            let p = &frames[view_frame];
            (load_rgb_m(p, o.mirrored)?, load_gray_m(p, o.mirrored)?.2, cam)
        }
    };
    let (sw, sh) = (src_img.width() as usize, src_img.height() as usize);
    // horizon: the lower edge of the sky that carries trails gives the zenith
    progress("horizon: lower edge of the sky with trails", 0.68);
    let horizon = if field_known {
        let fsc = sw as f64 / w as f64;
        let circ = circle_full.map(|c| (c.cx, c.cy, c.r)).or(photo.as_ref().and_then(|p| p.circle));
        let masks = o.masks.clone();
        let valid = move |x: f64, y: f64| -> bool {
            let (fx, fy) = (x / fsc, y / fsc);
            if circ.is_some_and(|(cx, cy, r)| (fx - cx).hypot(fy - cy) > 0.97 * r) || masks.iter().any(|m| fx >= m[0] && fx < m[0] + m[2] && fy >= m[1] && fy < m[1] + m[3]) {
                return false;
            }
            match src_cam {
                Cam::Fisheye(f) => f.theta_at((x - f.cx).hypot(y - f.cy)) <= lim * 0.99,
                Cam::Equirect(_) => true,
            }
        };
        let fit = crate::horizon::Fit { cam: &src_cam, pole: sky.pole, south: sky.south, boot_axes: &boot, lat_camera_up: lat_est.as_ref().map(|e| e.deg) };
        crate::horizon::measure(&src_gray, sw, sh, &fit, &valid, o.height)
    } else {
        None
    };
    if let Some(hz) = horizon.as_ref().filter(|h| h.good() && o.lat.is_none()) {
        crate::horizon::set_zenith(&mut sky, hz.zenith);
    }
    progress("reprojecting: 360 frame and declination layout", 0.7);
    let (ow, oh) = o.size;
    let (pano, cel) = rayon::join(|| sky::render(&src_img, &src_cam, &sky, ow, oh, false), || sky::render(&src_img, &src_cam, &sky, ow, oh, true));
    // the input view shows one raw frame: the last used frame, or the middle used frame when the trails are stacked here
    if built {
        let u: Vec<usize> = (0..frames.len()).filter(|&i| used[i]).collect();
        view_frame = u[u.len() / 2];
    }
    let input_img = if built { load_rgb_m(&frames[view_frame], o.mirrored)? } else { src_img.clone() };
    let mut input_circles = input_img.clone();
    let mut pano_circles = pano.clone();
    let mut cel_circles = cel.clone();
    if two_pole.active {
        crate::twopole::circles_input(&mut input_circles, &cam, &sky);
        crate::twopole::circles_pano(&mut pano_circles, &sky);
        crate::twopole::circles_cel(&mut cel_circles, &sky);
    } else {
        sky::circles_input(&mut input_circles, &cam, &sky);
        sky::circles_pano(&mut pano_circles, &sky);
        sky::circles_cel(&mut cel_circles, &sky);
    }
    if let Some(hz) = &horizon {
        crate::horizon::draw_input(&mut input_circles, &cam, lim, hz);
        crate::horizon::draw_pano(&mut pano_circles, &sky, hz);
    }
    let (stack, stack_circles) = match stack {
        Some((_, rgb)) => {
            let f = rgb.width() as f64 / w as f64;
            let c = scale_cam(&cam, f, rgb.width() as usize, rgb.height() as usize);
            let mut sc = rgb.clone();
            if let Some(hz) = &horizon {
                crate::horizon::draw_input(&mut sc, &c, lim, hz);
            }
            if two_pole.active {
                crate::twopole::circles_input(&mut sc, &c, &sky);
            } else {
                sky::circles_input(&mut sc, &c, &sky);
            }
            (Some(rgb), Some(sc))
        }
        None => (None, None),
    };

    progress("slope test: real trails and the two control skies", 0.85);
    let (om, nfr, sim_note) = match &track {
        Some(t) => {
            let om = pole_turn(t.a, detect.map_or(5, |d| d.step) as f64);
            (om, frames.len(), format!("turning rate from the fit: {:.6} rad per frame over {} frames", om.abs(), frames.len()))
        }
        None => (30f64.to_radians() / 230.0, 230, "a photo has no turning rate: the control tracks span 30 deg of hour angle in 230 steps".to_string()),
    };
    let m = slope::layout_scale(if matches!(cam, Cam::Equirect(_)) { w / 2 } else { w.min(h) });
    let real = slope::real_layout(&src_gray, sw, sh, &src_cam, &sky, m);
    let st = slope::run(&real, &cam, &sky, om, nfr, m);
    let (resid_hist, resid_unit) = match (&track, &photo) {
        (Some(t), _) => (histogram(&t.resid, 40, 0.0, 40.0), "px"),
        (_, Some(p)) => (histogram(&p.resid_deg, 40, 0.0, 40.0), "deg"),
        _ => (vec![], ""),
    };
    progress("done", 1.0);
    Ok(Analysis {
        input: input.display().to_string(),
        stem,
        kind,
        kind_auto,
        frames: frames.len(),
        w,
        h,
        detect,
        heads_total,
        track,
        photo,
        lenses,
        lens_chosen,
        lens_auto: o.lens.is_none(),
        miss_unit,
        gaps,
        lat_est,
        lat_given: o.lat,
        cam,
        sky,
        pole_px,
        pole_axis_deg,
        slope: st,
        resid_hist,
        resid_unit,
        sim_note,
        notes,
        credit: o.credit.clone(),
        size: o.size,
        input_img,
        input_circles,
        pano,
        pano_circles,
        cel,
        cel_circles,
        frame_paths: frames,
        used,
        view_frame,
        heads,
        masked_heads,
        static_heads,
        masks: o.masks.clone(),
        range_note,
        trails,
        stack,
        stack_circles,
        tmp,
        drop_rules,
        circle: circle_full,
        outside_heads,
        center_on_circle: o.center_on_circle,
        lat: lat_checks,
        mirrored: o.mirrored,
        two_pole: Some(two_pole),
        horizon,
    })
}

impl Analysis {
    pub fn fov_deg(&self) -> Option<f64> {
        match self.cam {
            Cam::Fisheye(f) => Some(f.fov_deg(self.w.min(self.h))),
            Cam::Equirect(_) => None,
        }
    }

    /// The lens-model table and the miss against radius.
    pub fn lens_lines(&self) -> Vec<String> {
        let mut l = vec![];
        if self.lenses.len() < 2 {
            return l;
        }
        let ch = self.lens_chosen.unwrap_or(0);
        l.push(format!(
            "Lens models      median miss ({}); {}",
            self.miss_unit,
            if self.lens_auto { format!("lowest median: {}", self.lenses[ch].model.name()) } else { format!("{} chosen by the user", self.lenses[ch].model.name()) }
        ));
        for (i, r) in self.lenses.iter().enumerate() {
            l.push(format!(
                "  {}{:<14} median {:.3}, p75 {:.3}; cx {:.1}, cy {:.1}, k {:.1}, field {:.1} deg, pole {:.2} deg from the axis",
                if i == ch { "* " } else { "  " },
                r.model.name(),
                r.median,
                r.p75,
                r.cx,
                r.cy,
                r.k,
                r.fov_deg,
                r.pole_from_axis_deg
            ));
        }
        l.push(format!("Miss vs radius   median miss ({}) in 16 rings of 1/16 of the image-circle radius, centre outward", self.miss_unit));
        for r in &self.lenses {
            l.push(format!("  {:<16}{}", r.model.name(), r.by_radius.iter().map(|v| v.map_or("    -".into(), |v| format!("{v:5.2}"))).collect::<Vec<_>>().join(" ")));
        }
        l
    }

    /// The long-gap rotation test table.
    pub fn gap_lines(&self) -> Vec<String> {
        let Some(g) = &self.gaps else { return vec![] };
        let mut l = vec![format!("Rotation test    one rotation over long gaps, match radius {:.0} px; median miss px (pairs, share matched)", g.radius_px)];
        for (name, v) in [("footage", &g.real), ("fixed sky", &g.fixed), ("drift 0.25", &g.drift)] {
            let cells: Vec<String> = g
                .gaps
                .iter()
                .zip(v)
                .map(|(gap, r)| match r {
                    Some(r) => format!("gap {gap}: {:.3} ({}, {:.0} %)", r.median_px, r.pairs, r.matched * 100.0),
                    None => format!("gap {gap}: too few pairs"),
                })
                .collect();
            l.push(format!("  {name:<14} {}", cells.join("; ")));
        }
        l
    }

    /// Every number as JSON.
    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({
            "input": self.input,
            "kind": self.kind.name(),
            "kind_detected": self.kind_auto,
            "frames": self.frames,
            "width": self.w,
            "height": self.h,
            "detect": self.detect,
            "heads_total": self.heads_total,
            "track_fit": self.track,
            "photo_fit": self.photo,
            "lens_models": {"unit": self.miss_unit, "chosen": self.lens_chosen.map(|i| self.lenses[i].model.name()), "auto": self.lens_auto, "rows": self.lenses},
            "rotation_test": self.gaps,
            "latitude_from_stars": self.lat_est,
            "latitude_given": self.lat_given,
            "trails": self.trails,
            "image_circle": self.circle,
            "heads_outside_circle": self.outside_heads,
            "center_on_circle": self.center_on_circle,
            "frames_drop_rules": self.drop_rules,
            "latitude_checks": self.lat,
            "two_pole": self.two_pole,
            "horizon": self.horizon,
            "frames_used": self.used.iter().filter(|u| **u).count(),
            "frames_dropped": self.used.iter().filter(|u| !**u).count(),
            "frame_range": self.range_note,
            "masks": self.masks,
            "heads_masked": self.masked_heads,
            "heads_static": self.static_heads,
            "camera": self.cam,
            "fov_deg": self.fov_deg(),
            "sky": self.sky,
            "pole_pixel": [self.pole_px.0, self.pole_px.1],
            "pole_angle_from_lens_axis_deg": self.pole_axis_deg,
            "residual_hist": {"unit": self.resid_unit, "bins": 40, "lo": 0, "hi": 40, "counts": self.resid_hist},
            "slope_test": self.slope,
            "control_simulation": self.sim_note,
            "notes": self.notes,
            "credit": self.credit,
            "output_size": [self.size.0, self.size.1],
        })
    }

    /// Writes the PNG images, the JSON and the HTML report into `dir`.
    pub fn write(&self, dir: &Path) -> Result<Vec<PathBuf>, String> {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        let mut out = vec![];
        let imgs = self.image_files();
        for (name, img) in &imgs {
            let p = dir.join(name);
            img.save(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            out.push(p);
        }
        let j = dir.join(format!("{}_results.json", self.stem));
        std::fs::write(&j, serde_json::to_string_pretty(&self.json()).unwrap()).map_err(|e| e.to_string())?;
        out.push(j);
        let h = dir.join(format!("{}_star_trails_report.html", self.stem));
        std::fs::write(&h, crate::report::html(self, &imgs.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>())).map_err(|e| e.to_string())?;
        out.push(h);
        Ok(out)
    }

    pub fn image_files(&self) -> Vec<(String, &RgbImage)> {
        let s = &self.stem;
        let mut v = vec![
            (format!("{s}_input_circles.png"), &self.input_circles),
            (format!("{s}_360.png"), &self.pano),
            (format!("{s}_360_circles.png"), &self.pano_circles),
            (format!("{s}_declination.png"), &self.cel),
            (format!("{s}_declination_circles.png"), &self.cel_circles),
        ];
        if let (Some(a), Some(b)) = (&self.stack, &self.stack_circles) {
            v.push((format!("{s}_stack.png"), a));
            v.push((format!("{s}_stack_circles.png"), b));
        }
        v
    }
}

/// Whole number with thousands separators.
pub fn sep(n: usize) -> String {
    let d = n.to_string();
    let mut o = String::new();
    for (i, c) in d.chars().enumerate() {
        if i > 0 && (d.len() - i) % 3 == 0 {
            o.push(',');
        }
        o.push(c);
    }
    o
}

/// Number with `dp` decimals and thousands separators.
pub fn num(x: f64, dp: usize) -> String {
    if !x.is_finite() {
        return "-".into();
    }
    let t = format!("{:.*}", dp, x.abs());
    let (int, frac) = t.split_once('.').map_or((t.as_str(), None), |(a, b)| (a, Some(b)));
    let mut o = if x < 0.0 && t.chars().any(|c| c.is_ascii_digit() && c != '0') { "-".to_string() } else { String::new() };
    o += &sep(int.parse::<usize>().unwrap_or(0));
    if let Some(f) = frac {
        o.push('.');
        o += f;
    }
    o
}

/// Masks typed as "x,y,w,h" separated by ';' (or one per --mask option).
pub fn parse_masks(t: &str) -> Result<Vec<[f64; 4]>, String> {
    t.split(';')
        .map(str::trim)
        .filter(|m| !m.is_empty())
        .map(|m| {
            let v: Vec<f64> = m.split(',').map(|x| x.trim().parse::<f64>().map_err(|_| format!("mask '{m}': four numbers x,y,w,h"))).collect::<Result<_, _>>()?;
            if v.len() != 4 || v[2] <= 0.0 || v[3] <= 0.0 {
                return Err(format!("mask '{m}': four numbers x,y,w,h with w and h above 0"));
            }
            Ok([v[0], v[1], v[2], v[3]])
        })
        .collect()
}

/// Frame range typed as "a..b" (counted from 1, both included).
pub fn parse_range(t: &str) -> Result<Option<(usize, usize)>, String> {
    let t = t.trim();
    if t.is_empty() {
        return Ok(None);
    }
    let (a, b) = t.split_once("..").ok_or(format!("frames '{t}': write first..last, for example 10..300"))?;
    let p = |x: &str| x.trim().parse::<usize>().map_err(|_| format!("frames '{t}': whole numbers"));
    let (a, b) = (p(a)?, p(b)?);
    if a == 0 || b < a {
        return Err(format!("frames '{t}': first..last with 1 <= first <= last"));
    }
    Ok(Some((a, b)))
}
