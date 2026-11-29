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

pub const IMAGE_EXT: [&str; 8] = ["png", "jpg", "jpeg", "tif", "tiff", "fits", "fit", "fts"];
pub const VIDEO_EXT: [&str; 10] = ["mp4", "mov", "mkv", "avi", "webm", "m4v", "mts", "m2ts", "wmv", "mpg"];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Fisheye,
    Equirect,
    Photo,
    /// A stitched panorama (one photo): azimuth across, altitude by a vertical rule.
    Panorama,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Fisheye => "fisheye",
            Kind::Equirect => "equirect",
            Kind::Photo => "photo",
            Kind::Panorama => "panorama",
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
            "panorama" | "pano" => Ok(Kind::Panorama),
            o => Err(format!("unknown kind '{o}': use fisheye, equirect, photo or panorama")),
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
    /// Site longitude (deg, east positive) and the UTC time of the first frame, for the horizon-frame attitude of the
    /// catalog check (with --with-checks only).
    pub lon: Option<f64>,
    pub time: Option<String>,
    /// A lens (centre, scale, rule and its parameters) to hold, from the results JSON of an earlier run.
    pub lens_from: Option<PathBuf>,
    /// The pole the user names for a photo (true: south). A photo has no sense of rotation.
    pub pole: Option<bool>,
    /// Seconds between frames: holds the turn per frame at 360 deg x interval / 86,164.1 s.
    pub interval: Option<f64>,
    /// Flip every frame left to right before anything else.
    pub mirrored: bool,
    /// Where video frames are unpacked (blank: the system temp folder), whether they stay afterwards, and the frame
    /// step (use every Nth frame).
    pub work_dir: Option<PathBuf>,
    pub keep_frames: bool,
    /// Dim the ground (below the horizon of the zenith in use) in the 360 frame and the declination layout.
    pub dim_ground: bool,
    pub frame_step: usize,
    /// Report whether the footage looks mirrored, from the pattern of the bright stars (on by default; changes nothing).
    pub mirror_check: bool,
    /// Outside sources as independent checks (metadata, OCR, lens database); false: the footage alone.
    pub with_checks: bool,
    pub ocr: bool,
    pub lensfun: Option<PathBuf>,
    pub allsky_csv: Option<PathBuf>,
    pub camera: Option<String>,
    pub lens_name: Option<String>,
    pub focal: Option<f64>,
    pub lens_from_db: bool,
    pub interval_from_metadata: bool,
    /// Camera height above a sea or flat-plain horizon, metres (horizon dip).
    pub height: Option<f64>,
    pub credit: String,
    /// Check against catalog stars (video only, needs `with_checks`). It never changes the footage-only results.
    pub identify: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { kind: None, lat: None, size: (3200, 1600), step: None, fov: None, center: None, lens: None, dec_top: None, masks: vec![], frames: None, center_on_circle: false, lon: None, time: None, lens_from: None, pole: None, interval: None, mirrored: false, mirror_check: true, work_dir: None, keep_frames: false, dim_ground: false, frame_step: 1, height: None, with_checks: false, ocr: false, lensfun: None, allsky_csv: None, camera: None, lens_name: None, focal: None, lens_from_db: false, interval_from_metadata: false, identify: false, credit: String::new() }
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
    /// Set when the control skies of the rotation test do not behave (stars leave a narrow field, too few found):
    /// the rotation test is then left out of the verdict.
    pub unusable: Option<String>,
}

pub struct Analysis {
    pub input: String,
    pub stem: String,
    pub kind: Kind,
    pub kind_auto: bool,
    /// Why this kind: chosen, the spherical tag of the file, the frame ratio.
    pub kind_reason: String,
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
    /// Per frame difference: the share of the frame with moving cloud; heads on cloud left out.
    pub cloud_share: Vec<f64>,
    pub cloud_heads: usize,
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
    /// Why no fixed-or-drifting verdict is given; empty when it is.
    pub no_verdict: Vec<String>,
    /// Panorama: each vertical rule with its median streak miss (deg), horizon row and scale.
    pub pano_rules: Vec<(crate::camera::VRule, f64, f64, f64)>,
    /// "footage_only" or "with_checks".
    pub mode: &'static str,
    pub metadata: Option<crate::metadata::Metadata>,
    /// Camera tilt and yaw from the catalog check, a time and a site.
    pub horizon_attitude: Option<crate::starid::HorizonAttitude>,
    pub lens_check: Option<LensDbResult>,
    /// Stars identified against the catalogue: mirrored or not, which pole, and a lens from the star directions.
    pub starid: Option<crate::starid::StarId>,
    /// The mirror check (pattern of the bright stars), when it ran.
    pub mirror_check: Option<MirrorCheck>,
    /// Ring spacing (presentation): rings every 10 deg from the pole and their pixel gaps, and the star-pair check.
    pub rings: Option<crate::rings::RingSpacing>,
    pub ring_img: Option<RgbImage>,
    /// Both ends of the axis.
    pub two_pole: Option<crate::twopole::TwoPole>,
    /// The horizon found in the footage.
    pub horizon: Option<crate::horizon::Horizon>,
}

/// The lens database check and, with --lens-from-db, the fit with the lens held to it.
#[derive(Clone, Debug, Serialize)]
pub struct LensDbResult {
    pub check: crate::lensdb::LensCheck,
    /// Latitude, field and median miss with the lens held to the database values.
    pub held_lat: Option<f64>,
    pub held_field_deg: Option<f64>,
    pub held_median_px: Option<f64>,
}

/// The all-sky camera and lens table that ships with the program.
const ALLSKY_CSV: &str = include_str!("../data/allsky_lenses.csv");

impl Opts {
    /// Refuses outside-source options without --with-checks.
    pub fn validate(&self) -> Result<(), String> {
        let asked: Vec<&str> = [
            (self.ocr, "--ocr"),
            (self.lensfun.is_some(), "--lensfun"),
            (self.allsky_csv.is_some(), "--allsky-table"),
            (self.camera.is_some(), "--camera"),
            (self.lens_name.is_some(), "--lens-name"),
            (self.focal.is_some(), "--focal"),
            (self.lens_from_db, "--lens-from-db"),
            (self.interval_from_metadata, "--interval-from-metadata"),
            (self.identify, "--identify"),
            (self.lon.is_some(), "--lon"),
            (self.time.is_some(), "--time"),
        ]
        .iter()
        .filter(|a| a.0)
        .map(|a| a.1)
        .collect();
        if !self.with_checks && !asked.is_empty() {
            return Err(format!("{} use outside sources: add --with-checks (the default is --footage-only)", asked.join(", ")));
        }
        Ok(())
    }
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
    /// Latitude with the refit trim off and with one limit for all pairs: (choice, latitude).
    pub trims: Vec<(String, f64)>,
    /// Lowest and highest latitude over the lens rules within 10 %, the centre held and fitted, and the trim choices.
    pub method_range: Option<(f64, f64)>,
    /// Pole pixel of the three thirds of the frames with the lens held: (first entry, last entry, x, y), and the largest
    /// distance between them (px).
    pub windows: Vec<(usize, usize, f64, f64)>,
    pub window_jump_px: Option<f64>,
    /// Spread (rms, full-frame px) of the pole pixel over the resampled pairs.
    pub pole_px_sd: Option<f64>,
    /// Shown when the pole moves between the thirds of the clip by more than the resampling allows.
    pub move_warning: Option<String>,
    /// Latitude of the free lens fit when a lens is held from a file (--lens-from).
    pub free_lens: Option<f64>,
    /// A normal lens without an image circle: the fit again with the centre held at the frame centre.
    pub frame_centre: Option<FrameCentreFit>,
    /// Pole from one small circle per track (tracks of at least 7.5 deg of turn), median of the centres.
    pub track_poles: Option<crate::tracks::TrackPoles>,
    /// Set when a soft gate (field, method spread, resampling) was outweighed by the per-track pole agreeing: the reasons.
    pub released: Option<String>,
    /// Stated uncertainty: the bootstrap sd and half the method range, added in quadrature.
    pub total_sd: Option<f64>,
    /// How far the heads reach from the lens axis around it: (cosine amplitude deg, image angle of the far side deg,
    /// mean reach deg) from 12 sectors.
    pub edge_tilt: Option<(f64, f64, f64)>,
    /// Shown when the edge of the sky with trails is lopsided about the lens axis.
    pub up_warning: Option<String>,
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

/// Frames of a video file, written by ffmpeg into a temporary folder. `select`: frames a..b (1-based) and every
/// `step`th of them, picked by ffmpeg so the others are never written. The room needed (about 1.5 bytes per pixel and
/// frame as PNG) is checked against the free space first.
fn video_frames(file: &Path, tmp: &Path, select: Option<(usize, usize)>, step: usize, progress: Progress) -> Result<Vec<PathBuf>, String> {
    let step = step.max(1);
    let size = video_size(file);
    let (a, b) = match (select, size) {
        (Some((a, b)), Some((_, _, n))) => (a.max(1), b.min(n as usize)),
        (Some((a, b)), None) => (a.max(1), b),
        (None, Some((_, _, n))) => (1, n as usize),
        (None, None) => (1, 0),
    };
    let expected = if b >= a { (b - a + 1).div_ceil(step) } else { 0 };
    if let Some((w, h, _)) = size {
        let parent = tmp.parent().unwrap_or(tmp);
        space_check(expected as u64 * w * h * 3 / 2, free_bytes(parent), parent)?;
    }
    std::fs::create_dir_all(tmp).map_err(|e| e.to_string())?;
    let filter = (select.is_some() || step > 1).then(|| format!("select='between(n\\,{}\\,{})*not(mod(n-{}\\,{}))'", a - 1, b.max(a) - 1, a - 1, step));
    // -fps_mode needs ffmpeg 5.1 or newer; older builds take -vsync
    let mut last = String::new();
    for sync in [["-fps_mode", "passthrough"], ["-vsync", "0"]] {
        let mut child = Command::new("ffmpeg")
            .args(["-v", "error", "-nostdin", "-y", "-i"])
            .arg(file)
            .args(sync)
            .args(filter.iter().flat_map(|f| ["-vf".to_string(), f.clone()]))
            .arg(tmp.join("%06d.png"))
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .map_err(|_| "ffmpeg was not found. Install ffmpeg and put it on the PATH, or give a folder of frames instead of the video.".to_string())?;
        let pid = child.id();
        CHILDREN.lock().unwrap().push(pid);
        FRAME_DIRS.lock().unwrap().push(tmp.to_path_buf());
        // frames written so far, once a second, with the time left
        let t0 = std::time::Instant::now();
        let status = loop {
            match child.try_wait() {
                Ok(Some(st)) => break Ok(st),
                Ok(None) => {}
                Err(e) => break Err(e.to_string()),
            }
            std::thread::sleep(std::time::Duration::from_millis(1000));
            let done = std::fs::read_dir(tmp).map_or(0, |r| r.count());
            if expected > 0 {
                let el = t0.elapsed().as_secs_f64();
                let eta = if done > 0 { format!(", about {:.0} s left", el / done as f64 * (expected.saturating_sub(done)) as f64) } else { String::new() };
                progress(&format!("ffmpeg: {done} of {expected} frames written{eta}"), 0.05 * (done as f32 / expected as f32).min(1.0));
            } else {
                progress(&format!("ffmpeg: {done} frames written"), 0.0);
            }
        };
        CHILDREN.lock().unwrap().retain(|&p| p != pid);
        FRAME_DIRS.lock().unwrap().retain(|d| d != tmp);
        let mut err = String::new();
        if let Some(mut e) = child.stderr.take() {
            use std::io::Read;
            let _ = e.read_to_string(&mut err);
        }
        if status?.success() {
            let mut v = folder_frames(tmp)?;
            // the files carry the frame numbers of the video: frame a, a + step, ...
            if a > 1 || step > 1 {
                let mut named = vec![];
                for (k, f) in v.iter().enumerate() {
                    let to = tmp.join(format!("{:06}.png", a + k * step));
                    named.push((f.clone(), to));
                }
                // rename from the last so a new name never meets an old one still waiting
                for (f, to) in named.iter().rev() {
                    std::fs::rename(f, to).map_err(|e| e.to_string())?;
                }
                v = folder_frames(tmp)?;
            }
            return Ok(v);
        }
        last = err.trim().to_string();
        if !last.contains("fps_mode") {
            break;
        }
    }
    Err(format!("ffmpeg could not read {}: {last}", file.display()))
}

/// ffmpeg processes started by this program that are still running.
static CHILDREN: std::sync::Mutex<Vec<u32>> = std::sync::Mutex::new(vec![]);

/// Frame folders being written by those processes.
static FRAME_DIRS: std::sync::Mutex<Vec<PathBuf>> = std::sync::Mutex::new(vec![]);

/// Stops every ffmpeg this program started (window closed, run cancelled) and removes the frames it was writing.
pub fn kill_children() {
    for pid in CHILDREN.lock().unwrap().drain(..) {
        #[cfg(unix)]
        let _ = Command::new("kill").arg(pid.to_string()).status();
        #[cfg(windows)]
        let _ = Command::new("taskkill").args(["/PID", &pid.to_string(), "/F"]).status();
    }
    for d in FRAME_DIRS.lock().unwrap().drain(..) {
        if !KEEP_FRAMES.load(std::sync::atomic::Ordering::Relaxed) {
            let _ = std::fs::remove_dir_all(d);
        }
    }
}

#[cfg(all(test, unix))]
mod child_tests {
    #[test]
    fn kill_children_stops_a_running_child() {
        let mut c = std::process::Command::new("sleep").arg("30").spawn().unwrap();
        let d = std::env::temp_dir().join(format!("st_kill_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        super::CHILDREN.lock().unwrap().push(c.id());
        super::FRAME_DIRS.lock().unwrap().push(d.clone());
        super::kill_children();
        let st = c.wait().unwrap();
        assert!(!st.success() && !d.exists());
    }
}

/// Projection named by the spherical side data of the first video stream in ffprobe JSON (-show_streams), lower case.
pub fn spherical_projection(probe_json: &str) -> Option<String> {
    let j: serde_json::Value = serde_json::from_str(probe_json).ok()?;
    let s = j["streams"].as_array()?.iter().find(|s| s["codec_type"] == "video" || s["width"].is_number())?;
    let sd = s["side_data_list"].as_array()?.iter().find(|d| d["side_data_type"].as_str().is_some_and(|t| t.to_ascii_lowercase().contains("spherical")))?;
    Some(sd["projection"].as_str().unwrap_or("unknown").to_ascii_lowercase())
}

fn spherical_projection_of(file: &Path) -> Option<String> {
    let out = Command::new("ffprobe").args(["-v", "error", "-select_streams", "v:0", "-show_streams", "-of", "json"]).arg(file).output().ok()?;
    spherical_projection(&String::from_utf8_lossy(&out.stdout))
}

/// One image: analysed as a level frame (360 or panorama) or a lens photo. An explicit kind wins over the shape.
pub fn photo_level(kind: Option<Kind>, w: usize, h: usize) -> bool {
    match kind {
        Some(Kind::Photo) => false,
        Some(Kind::Equirect | Kind::Panorama) => true,
        _ => is_equirect(w, h),
    }
}

fn is_equirect(w: usize, h: usize) -> bool {
    (w as f64 / h as f64 - 2.0).abs() < 0.02
}

pub struct TempDir(pub PathBuf);
impl Drop for TempDir {
    fn drop(&mut self) {
        if !KEEP_FRAMES.load(std::sync::atomic::Ordering::Relaxed) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
}

static WORK_DIR: std::sync::Mutex<Option<PathBuf>> = std::sync::Mutex::new(None);
/// --keep-frames: the unpacked frames stay on disk after the run.
pub static KEEP_FRAMES: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Where video frames are unpacked (--work-dir; blank: the system temp folder).
pub fn set_work_dir(p: Option<PathBuf>) {
    *WORK_DIR.lock().unwrap() = p.filter(|p| !p.as_os_str().is_empty());
}
pub fn work_dir() -> PathBuf {
    WORK_DIR.lock().unwrap().clone().unwrap_or_else(std::env::temp_dir)
}

/// Free bytes on the file system of `dir` (POSIX `df`); None when it cannot be read. STAR_TRAILS_FREE_BYTES overrides
/// it (tests).
pub fn free_bytes(dir: &Path) -> Option<u64> {
    if let Some(v) = std::env::var("STAR_TRAILS_FREE_BYTES").ok().and_then(|v| v.parse().ok()) {
        return Some(v);
    }
    let out = Command::new("df").args(["-Pk"]).arg(dir).output().ok()?;
    let text = String::from_utf8_lossy(&out.stdout);
    let kb: u64 = text.lines().nth(1)?.split_whitespace().nth(3)?.parse().ok()?;
    Some(kb * 1024)
}

/// Stops before unpacking when the work folder lacks room: `need` bytes against `free`.
pub fn space_check(need: u64, free: Option<u64>, dir: &Path) -> Result<(), String> {
    let gb = |b: u64| b as f64 / 1e9;
    match free {
        Some(f) if need > f => Err(format!(
            "Needs about {:.1} GB in {}, {:.1} GB free. Pick another work folder (--work-dir), use Frames A..B, or a frame step (--frame-step).",
            gb(need),
            dir.display(),
            gb(f)
        )),
        _ => Ok(()),
    }
}

/// Removes leftover star-trails-<pid>-... folders in `dir` whose process no longer runs (Linux: /proc).
pub fn cleanup_stale(dir: &Path) {
    if !Path::new("/proc/self").exists() {
        return;
    }
    let Ok(rd) = std::fs::read_dir(dir) else { return };
    for e in rd.flatten() {
        let name = e.file_name().to_string_lossy().to_string();
        let Some(rest) = name.strip_prefix("star-trails-") else { continue };
        // the process id is the first all-digit part of the name
        let Some(pid) = rest.split('-').find(|p| !p.is_empty() && p.chars().all(|c| c.is_ascii_digit())).and_then(|p| p.parse::<u32>().ok()) else { continue };
        if pid != std::process::id() && !Path::new(&format!("/proc/{pid}")).exists() {
            let p = e.path();
            let _ = if p.is_dir() { std::fs::remove_dir_all(&p) } else { std::fs::remove_file(&p) };
        }
    }
}

/// Width, height and frame count of a video (ffprobe), when it can be read.
pub fn video_size(file: &Path) -> Option<(u64, u64, u64)> {
    let out = Command::new("ffprobe")
        .args(["-v", "error", "-select_streams", "v:0", "-show_entries", "stream=width,height,nb_frames,r_frame_rate,duration:format=duration", "-of", "json"])
        .arg(file)
        .output()
        .ok()?;
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).ok()?;
    let s = &j["streams"][0];
    let (w, h) = (s["width"].as_u64()?, s["height"].as_u64()?);
    let n = s["nb_frames"].as_str().and_then(|v| v.parse::<u64>().ok()).or_else(|| {
        let d: f64 = s["duration"].as_str().or(j["format"]["duration"].as_str())?.parse().ok()?;
        let r = s["r_frame_rate"].as_str()?;
        let (a, b) = r.split_once('/')?;
        Some((d * a.parse::<f64>().ok()? / b.parse::<f64>().ok()?).round() as u64)
    })?;
    Some((w, h, n))
}

pub type Progress<'a> = &'a (dyn Fn(&str, f32) + Sync);

/// Altitude and azimuth (from north toward east), degrees, of every pixel of the input frame: the inverse of the fitted
/// lens and the zenith in use (the horizon zenith when it is good, else the lens axis); NaN outside the covered sky.
/// A sky map like those of Kapali et al. (2025, Sec. 4) and THEMIS, from the footage alone.
pub fn altaz_map(a: &Analysis) -> (Vec<f32>, Vec<f32>) {
    use rayon::prelude::*;
    let (w, h) = (a.w, a.h);
    let s = &a.sky;
    let v: Vec<(f32, f32)> = (0..w * h)
        .into_par_iter()
        .map(|i| {
            let (x, y) = ((i % w) as f64, (i / w) as f64);
            if let Cam::Fisheye(f) = a.cam {
                if f.theta_at((x - f.cx).hypot(y - f.cy)) > s.lim {
                    return (f32::NAN, f32::NAN);
                }
            }
            let r = a.cam.ray(x, y);
            let alt = crate::camera::dot(r, s.zenith).clamp(-1.0, 1.0).asin().to_degrees();
            let az = crate::camera::dot(r, s.east).atan2(crate::camera::dot(r, s.north)).to_degrees().rem_euclid(360.0);
            (alt as f32, az as f32)
        })
        .collect();
    (v.iter().map(|p| p.0).collect(), v.iter().map(|p| p.1).collect())
}

/// A float32 array of h x w in NumPy .npy format (version 1.0, little endian, C order).
pub fn npy_f32(path: &Path, data: &[f32], h: usize, w: usize) -> Result<(), String> {
    let mut head = format!("{{'descr': '<f4', 'fortran_order': False, 'shape': ({h}, {w}), }}");
    // magic (6) + version (2) + header length (2) + header, padded with spaces to a multiple of 64 and ended by a newline
    while (10 + head.len() + 1) % 64 != 0 {
        head.push(' ');
    }
    head.push('\n');
    let mut b: Vec<u8> = b"\x93NUMPY\x01\x00".to_vec();
    b.extend((head.len() as u16).to_le_bytes());
    b.extend(head.as_bytes());
    for v in data {
        b.extend(v.to_le_bytes());
    }
    std::fs::write(path, b).map_err(|e| format!("{}: {e}", path.display()))
}

/// Writes NAME_altitude.npy, NAME_azimuth.npy and NAME_altaz.json (the lens and the zenith used).
pub fn write_altaz(a: &Analysis, dir: &Path) -> Result<Vec<PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let (alt, az) = altaz_map(a);
    let p1 = dir.join(format!("{}_altitude.npy", a.stem));
    let p2 = dir.join(format!("{}_azimuth.npy", a.stem));
    let p3 = dir.join(format!("{}_altaz.json", a.stem));
    npy_f32(&p1, &alt, a.h, a.w)?;
    npy_f32(&p2, &az, a.h, a.w)?;
    let j = serde_json::json!({
        "width": a.w, "height": a.h, "units": "degrees", "azimuth_from": "north, toward east", "outside_covered_sky": "NaN",
        "camera": a.cam, "zenith_from": a.sky.zenith_from, "zenith_lens_frame": a.sky.zenith, "north_lens_frame": a.sky.north,
        "edge_of_covered_sky_deg": a.sky.lim.to_degrees(),
    });
    std::fs::write(&p3, serde_json::to_string_pretty(&j).unwrap_or_default()).map_err(|e| e.to_string())?;
    Ok(vec![p1, p2, p3])
}

/// The lens of an earlier run: `camera` of its results JSON (full-frame pixels).
pub fn lens_from_json(p: &Path) -> Result<Fisheye, String> {
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("--lens-from {}: {e}", p.display()))?).map_err(|e| format!("--lens-from {}: {e}", p.display()))?;
    let c = &j["camera"];
    let num = |k: &str| c[k].as_f64().ok_or(format!("--lens-from {}: no camera.{k}", p.display()));
    let model = match &c["model"] {
        serde_json::Value::String(s) => s.parse::<Lens>()?,
        serde_json::Value::Object(m) => {
            let (name, v) = m.iter().next().ok_or("--lens-from: empty lens model")?;
            let base: Lens = name.parse()?;
            let ps: Vec<f64> = v.as_object().map(|o| o.values().filter_map(|x| x.as_f64()).collect()).unwrap_or_default();
            base.with(&ps)
        }
        _ => return Err(format!("--lens-from {}: camera.model not understood", p.display())),
    };
    Ok(Fisheye { cx: num("cx")?, cy: num("cy")?, k: num("k")?, model })
}

/// True when the per-track pole outweighs the soft gates: every reason is a field under 120 deg, a method spread or a
/// resampling spread; the per-track pole (40 tracks or more) lies within 0.6 deg of the rotation-fit pole with a scatter
/// of at most 3 deg; the method spread is at most 5 deg, the resampled sd at most 1.5 deg and the field at least 60 deg;
/// and the camera is seen to point up: the edge of the sky with trails was measured all round (`edge_tilt`) with a
/// cosine amplitude of at most 5 deg. Without that check a tilted camera passes every motion test (holdout v0.2.6:
/// ASK077, PENTELI and an ALMA fulldome, whose footage agrees with the catalog lens axis, 5 to 16 deg off the site).
pub fn track_pole_releases(why: &[String], tp: Option<&crate::tracks::TrackPoles>, method_spread: f64, sd: f64, field: f64, edge_tilt: Option<f64>) -> bool {
    let soft = |w: &String| w.starts_with("the field across the frame") || w.starts_with("the lens rules, the centre held") || w.starts_with("the resampled pairs");
    let agrees = tp.is_some_and(|t| t.tracks >= 40 && t.offset_deg <= 0.6 && t.mad_deg <= 3.0);
    agrees && !why.is_empty() && why.iter().all(soft) && method_spread <= 5.0 && sd <= 1.5 && field.abs() >= 60.0 && edge_tilt.is_some_and(|a| a <= 5.0)
}

/// The fit of a normal lens with its centre held at the frame centre, next to the free fit.
#[derive(Clone, Debug, Serialize)]
pub struct FrameCentreFit {
    pub lat_deg: f64,
    pub median_px: f64,
    pub free_median_px: f64,
    /// How far the free centre lies from the frame centre (share of the longer side) and the relative change of the scale.
    pub centre_moved_share: f64,
    pub scale_change: f64,
    /// The held fit misses within 5 % of the free one while the centre moves over 10 % and the scale over 10 %:
    /// the footage does not fix the lens.
    pub loose: bool,
}

/// One night of a `--batch` run: latitude (None when not measurable), stated ±, why not measurable, and the fit:
/// pairs, median miss (px), pole pixel and the spread of the resampled pole pixel (px).
#[derive(Clone, Debug, Default)]
pub struct BatchRow {
    pub clip: String,
    pub lat: Option<f64>,
    pub pm: Option<f64>,
    pub why: String,
    pub pairs: usize,
    pub miss: f64,
    pub pole_px: Option<(f64, f64)>,
    pub pole_sd: Option<f64>,
    /// Mean miss of the matched catalog stars (px), when the catalog check ran.
    pub catalog_mean_px: Option<f64>,
}

impl BatchRow {
    pub fn of(clip: &str, a: &Analysis) -> BatchRow {
        let nm = a.lat.not_measurable.clone().or(a.no_verdict.first().cloned());
        BatchRow {
            clip: clip.into(),
            lat: a.lat_est.as_ref().filter(|_| nm.is_none()).map(|e| e.deg),
            pm: a.lat.total_sd.or(a.lat_est.as_ref().map(|e| e.sd_deg)),
            why: nm.unwrap_or_default(),
            pairs: a.track.as_ref().map_or(0, |t| t.pairs),
            miss: a.track.as_ref().map_or(f64::NAN, |t| t.median_px),
            pole_px: Some(a.pole_px),
            pole_sd: a.lat.pole_px_sd,
            catalog_mean_px: a.starid.as_ref().and_then(crate::starid::mean_miss),
        }
    }
    /// Rank of a night: more pairs and a smaller miss are better; nights without a latitude come last.
    pub fn rank(&self) -> f64 {
        if self.lat.is_none() { f64::NEG_INFINITY } else { self.pairs as f64 / self.miss.max(1e-3) }
    }
}

/// The night whose lens the others hold: the best ranked night with a latitude.
pub fn batch_best(rows: &[BatchRow]) -> Option<usize> {
    (0..rows.len()).filter(|&i| rows[i].lat.is_some()).max_by(|&a, &b| rows[a].rank().total_cmp(&rows[b].rank()))
}

/// Summary of the nights of one camera. `free`: each night with its own lens; `held`: each night with the lens of the
/// best night (`best`), when that pass ran. The spread uses the held latitudes when there are any, so it shows the
/// camera, not lens noise. Flags nights over 2 deg apart, and a pole that moves between nights (held lens) by more than
/// 3 x the spread of the two resampled poles: the camera moved (Kapali et al., 2025, Sec. 3.2, 5).
pub fn batch_summary(free: &[BatchRow], held: &[BatchRow], best: Option<usize>) -> (Vec<String>, bool) {
    let mut out = vec![];
    let use_held = !held.is_empty();
    for (i, r) in free.iter().enumerate() {
        let f = match r.lat {
            Some(l) => format!("{l:.3}°{}", r.pm.map_or(String::new(), |p| format!(" ± {p:.2}°"))),
            None => format!("no latitude: {}", r.why),
        };
        let h = held.iter().find(|h| h.clip == r.clip).map(|h| match h.lat {
            Some(l) => format!("; with the lens of the best night {l:.3}°{}", h.pm.map_or(String::new(), |p| format!(" ± {p:.2}°"))),
            None => format!("; with the lens of the best night: no latitude ({})", h.why),
        });
        let mark = if Some(i) == best { " (best night: its lens is held for the others)" } else { "" };
        out.push(format!("{:32} {f}{}{mark}", r.clip, h.unwrap_or_default()));
    }
    let set: Vec<&BatchRow> = if use_held {
        free.iter().enumerate().map(|(i, r)| if Some(i) == best { r } else { held.iter().find(|h| h.clip == r.clip).unwrap_or(r) }).collect()
    } else {
        free.iter().collect()
    };
    let l: Vec<f64> = set.iter().filter_map(|r| r.lat).collect();
    let mut flag = false;
    if l.len() >= 2 {
        let (lo, hi) = (l.iter().cloned().fold(f64::INFINITY, f64::min), l.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
        let mut v = l.clone();
        v.sort_by(f64::total_cmp);
        out.push(format!(
            "{} nights with a latitude{}: median {:.3}°, from {:.3}° to {:.3}° ({:.2}° apart)",
            l.len(),
            if use_held { " (one lens for all)" } else { "" },
            v[v.len() / 2],
            lo,
            hi,
            hi - lo
        ));
        if hi - lo > 2.0 {
            flag = true;
            out.push("The nights disagree by more than 2°: one fixed camera should give the same latitude every night. Check the camera (moved, tilted, refocused) and the nights' quality before using any of them.".into());
        }
    } else {
        out.push(format!("{} night(s) with a latitude: no spread to compare", l.len()));
    }
    if use_held {
        for w in set.windows(2) {
            if let (Some(a), Some(b), Some(sa), Some(sb)) = (w[0].pole_px, w[1].pole_px, w[0].pole_sd, w[1].pole_sd) {
                let d = (a.0 - b.0).hypot(a.1 - b.1);
                let lim = 3.0 * sa.hypot(sb);
                if d > lim.max(1.0) {
                    flag = true;
                    out.push(format!("The pole moves by {d:.1} px between {} and {} with the same lens (above {:.1} px): the camera moved.", w[0].clip, w[1].clip, lim.max(1.0)));
                }
            }
        }
    }
    (out, flag)
}

/// Reach of the heads from the lens axis around it: in 12 sectors of image angle, the 95th percentile of the angle from
/// the lens axis; a cosine fitted to the sectors gives (amplitude, image angle of the far side, mean), degrees. Only
/// when the covered field reaches 85 deg or more from the lens axis.
pub fn edge_tilt(f: &Fisheye, pts: &[(f64, f64)], lim: f64) -> Option<(f64, f64, f64)> {
    if lim < 85f64.to_radians() {
        return None;
    }
    let mut sec: Vec<Vec<f64>> = vec![vec![]; 12];
    for p in pts.iter().step_by((pts.len() / 200_000).max(1)) {
        let (dx, dy) = (p.0 - f.cx, p.1 - f.cy);
        let k = ((dy.atan2(dx).to_degrees().rem_euclid(360.0) / 30.0) as usize).min(11);
        sec[k].push(f.theta_at(dx.hypot(dy)).to_degrees());
    }
    let rows: Vec<(f64, f64)> = sec.iter().enumerate().filter(|(_, v)| v.len() >= 30).map(|(k, v)| (((k as f64 + 0.5) * 30.0).to_radians(), crate::imgproc::percentile(v, 95.0))).collect();
    if rows.len() < 8 {
        return None;
    }
    // least squares of t = a + b cos(az) + c sin(az)
    let n = rows.len() as f64;
    let a = rows.iter().map(|r| r.1).sum::<f64>() / n;
    let b = rows.iter().map(|r| (r.1 - a) * r.0.cos()).sum::<f64>() * 2.0 / n;
    let c = rows.iter().map(|r| (r.1 - a) * r.0.sin()).sum::<f64>() * 2.0 / n;
    Some((b.hypot(c), c.atan2(b).to_degrees().rem_euclid(360.0), a))
}

/// Camera with its pixel scale multiplied by `f` (for an image of a different size).
pub fn scale_cam(cam: &Cam, f: f64, w: usize, h: usize) -> Cam {
    match *cam {
        Cam::Fisheye(c) => Cam::Fisheye(Fisheye { cx: c.cx * f, cy: c.cy * f, k: c.k * f, model: c.model }),
        Cam::Equirect(_) => Cam::Equirect(Equirect { w, h }),
        Cam::Panorama(p) => Cam::Panorama(crate::camera::Panorama { x0: p.x0 * f, y0: p.y0 * f, f: p.f * f, ..p }),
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
    let mut a = analyze_fit(input, o, progress)?;
    // mirror check: star motion cannot tell a mirrored southern sky from a northern one; the pattern of the bright stars
    // can. It only reports; the footage stays as given unless the user sets --mirrored.
    if o.mirror_check && a.track.is_some() {
        progress("mirror check: pattern of the bright stars", 0.9);
        let t0 = std::time::Instant::now();
        let mut mc = MirrorCheck::of(identify(&a, None, true));
        mc.flipped_by_user = o.mirrored;
        mc.seconds = t0.elapsed().as_secs_f64();
        a.mirror_check = Some(mc);
    }
    // footage only unless checks are on: the catalogue is not read at all
    if o.with_checks && o.identify {
        progress("check against catalog stars", 0.95);
        a.starid = identify(&a, obs_time(&a, o, a.view_frame).map(|t| t.0), false);
        a.horizon_attitude = horizon_attitude(&a, o);
    }
    // ring spacing: rings every 10 deg from the pole on the stack (trails built here) or the input frame
    let rs = crate::rings::compute(&a);
    let base = match (&a.stack, a.trails.as_ref().is_some_and(|t| t.built)) {
        (Some(st), true) => Some(st.clone()),
        _ => a.frame_paths.get(a.view_frame).and_then(|p| load_rgb_m(p, a.mirrored).ok()),
    };
    if let Some(mut img) = base {
        crate::rings::draw(&mut img, &a, &rs);
        a.ring_img = Some(img);
    }
    a.rings = Some(rs);
    progress("done", 1.0);
    Ok(a)
}

/// Result of the mirror check: the four hypotheses (pole, mirrored) with their matched stars, the decision, and
/// whether the frames were flipped and the run made again.
#[derive(Clone, Debug, Serialize)]
pub struct MirrorCheck {
    pub ran: bool,
    pub clear: bool,
    pub mirrored: bool,
    pub south: Option<bool>,
    pub verdict: String,
    /// (pole, mirrored, matched stars) for each hypothesis.
    pub scores: Vec<(String, bool, usize)>,
    pub stars: Vec<String>,
    /// The frames were flipped because the user set --mirrored (the check never flips).
    pub flipped_by_user: bool,
    pub seconds: f64,
}

/// A mirror verdict is clear when the best hypothesis matches at least 50 stars and 3 times as many as the next: a
/// chance alignment of many heads gives tens of matches (on the dev pool such weak "clear" votes named a pole the site
/// cannot see; every vote that passes this rule named the right one).
pub fn mirror_clear(matched: &[usize]) -> bool {
    let mut v = matched.to_vec();
    v.sort_unstable_by(|a, b| b.cmp(a));
    v.first().is_some_and(|&b| b >= 50 && b >= 3 * v.get(1).copied().unwrap_or(0).max(1))
}

impl MirrorCheck {
    fn of(sid: Option<crate::starid::StarId>) -> MirrorCheck {
        match sid {
            Some(s) => MirrorCheck {
                ran: true,
                clear: s.clear && mirror_clear(&s.hypotheses.iter().map(|h| h.matched).collect::<Vec<_>>()),
                mirrored: s.mirrored,
                south: Some(s.south),
                verdict: s.verdict.clone(),
                scores: s.hypotheses.iter().map(|h| (h.pole.to_string(), h.mirrored, h.matched)).collect(),
                stars: s.matched.iter().take(10).map(|m| m.name.clone()).collect(),
                flipped_by_user: false,
                seconds: 0.0,
            },
            None => MirrorCheck { ran: true, clear: false, mirrored: false, south: None, verdict: "too few stars to compare with the catalogue".into(), scores: vec![], stars: vec![], flipped_by_user: false, seconds: 0.0 },
        }
    }
}

/// UTC (seconds since 1970) of frame `r`: from --time (the first frame) and the interval, or the frame times of the
/// files; with where it came from.
pub fn obs_time(a: &Analysis, o: &Opts, r: usize) -> Option<(f64, String)> {
    let m = a.metadata.clone().unwrap_or_default();
    let interval = o.interval.or(m.interval_s.as_ref().map(|i| i.0));
    match (&o.time, m.frame_times.get(r).copied().flatten()) {
        (Some(ts), _) => {
            let t0 = crate::metadata::parse_datetime(ts)?;
            let iv = if r == 0 { 0.0 } else { interval? };
            Some((t0 + iv * r as f64, format!("--time {ts} for the first frame, {iv} s between frames")))
        }
        (None, Some(t)) if m.times_from.is_some() => Some((t, format!("frame time from {}", m.times_from.clone().unwrap_or_default()))),
        _ => None,
    }
}

/// The camera in the horizon frame from the catalog attitude, when a time and a site are known: the site from --lat and
/// --lon or the files; the time of the reference frame from the frame times of the files, or from --time (first
/// frame) and the interval.
pub fn horizon_attitude(a: &Analysis, o: &Opts) -> Option<crate::starid::HorizonAttitude> {
    let sid = a.starid.as_ref().filter(|s| s.clear)?;
    let rot = sid.rot?;
    let m = a.metadata.clone().unwrap_or_default();
    let (lat, lon, site_from) = match (o.lat, o.lon, &m.lat, &m.lon) {
        (Some(la), Some(lo), _, _) => (la, lo, "typed (--lat, --lon)".to_string()),
        (_, _, Some(la), Some(lo)) => (la.0, lo.0, format!("{} / {}", la.1, lo.1)),
        _ => return None,
    };
    let (t, time_from) = obs_time(a, o, sid.ref_frame)?;
    let mut h = crate::starid::horizon_attitude(&rot, sid.mirrored, t, lat, lon);
    h.site_from = site_from;
    h.time_from = time_from;
    Some(h)
}

/// Star identification from the heads and the fit of an analysis.
pub fn identify(a: &Analysis, utc: Option<f64>, decide_only: bool) -> Option<crate::starid::StarId> {
    let (t, d) = (a.track.as_ref()?, a.detect.as_ref()?);
    let f = d.factor;
    let (dw, dh) = (a.w / f, a.h / f);
    let load = |i: usize| -> Option<Vec<u8>> {
        let (w, h, g) = load_gray_m(a.frame_paths.get(i)?, a.mirrored).ok()?;
        Some(track::box_down(&g, w, h, f).2)
    };
    let r = (6.0 * d.side / 1024.0).round().max(2.0) as usize;
    let built = a.trails.as_ref().is_some_and(|t| t.built);
    let bright = if built {
        load(a.view_frame).map(|g| track::highpass(&g, dw, dh, r))
    } else {
        let prev = (0..a.view_frame).rev().find(|&i| a.used[i]);
        match (load(a.view_frame), prev.and_then(load)) {
            (Some(c), Some(p)) => Some(c.iter().zip(&p).map(|(c, p)| c.saturating_sub(*p)).collect()),
            _ => None,
        }
    };
    // footage without trails: the stars of the reference frame itself, followed in 8 other used frames
    let frame = if built {
        let u: Vec<usize> = (0..a.used.len()).filter(|&i| a.used[i] && i != a.view_frame).collect();
        let pick: Vec<usize> = (0..u.len().min(8)).map(|n| u[(2 * n + 1) * u.len() / (2 * u.len().min(8))]).collect();
        let others: Vec<(f64, Vec<u8>)> = pick.par_iter().filter_map(|&i| load(i).map(|g| (i as f64, track::highpass(&g, dw, dh, r)))).collect();
        bright.clone().map(|b| (b, others))
    } else {
        None
    };
    let year = 1970.0 + std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(56.0 * 31_557_600.0, |x| x.as_secs_f64()) / 31_557_600.0;
    crate::starid::identify(&crate::starid::Input {
        heads: &a.heads,
        cam: t.cam,
        s: t.s,
        a: t.a,
        step: d.step,
        w: dw,
        h: dh,
        side: d.side,
        t_ref: a.view_frame as f64,
        bright,
        frame,
        pole: a.sky.pole,
        south: a.sky.south,
        factor: f as f64,
        epoch: utc.map_or(year, |t| 1970.0 + t / 31_557_600.0),
        utc,
        decide_only,
    })
}

fn analyze_fit(input: &Path, o: &Opts, progress: Progress) -> Result<Analysis, String> {
    let mut notes = vec![];
    let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("star_trails").to_string();
    let mut tmp = None;
    let mut scene_parts: Option<(String, String)> = None;
    let mut move_stop: Option<String> = None;
    set_work_dir(o.work_dir.clone());
    KEEP_FRAMES.store(o.keep_frames, std::sync::atomic::Ordering::Relaxed);
    cleanup_stale(&work_dir());
    cleanup_stale(&std::env::temp_dir());
    let mut pre_selected = false;
    let (all_frames, single) = if input.is_dir() {
        (folder_frames(input)?, false)
    } else if input.is_file() && IMAGE_EXT.contains(&ext_of(input).as_str()) {
        (vec![input.to_path_buf()], true)
    } else if input.is_file() {
        progress("ffmpeg: reading the video frames", 0.0);
        let t = work_dir().join(format!("star-trails-{}-{}", std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_millis())));
        tmp = Some(std::sync::Arc::new(TempDir(t.clone())));
        pre_selected = o.frames.is_some() || o.frame_step > 1;
        (video_frames(input, &t, o.frames, o.frame_step, progress)?, false)
    } else {
        return Err(format!("{}: not found", input.display()));
    };
    let (frames, range_note) = match o.frames {
        Some((a, b)) if pre_selected => (all_frames, Some(format!("frames {a} to {b}{}", if o.frame_step > 1 { format!(", every {}th", o.frame_step) } else { String::new() }))),
        None if pre_selected => (all_frames, Some(format!("every {}th frame", o.frame_step))),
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
    let (w, h) = if crate::imgproc::is_fits(&last) {
        let hd = crate::metadata::fits_header(&last).ok_or(format!("{}: not a FITS file", last.display()))?;
        let g = |k: &str| hd.iter().find(|c| c.0 == k).and_then(|c| c.1.parse::<f64>().ok()).unwrap_or(0.0) as usize;
        (g("NAXIS1"), g("NAXIS2"))
    } else {
        image::image_dimensions(&last).map(|d| (d.0 as usize, d.1 as usize)).map_err(|e| format!("{}: {e}", last.display()))?
    };
    o.validate()?;
    let metadata = o.with_checks.then(|| crate::metadata::read(input, &frames));
    let mut o = o.clone();
    // with every Nth frame used, the time between used frames is N times the interval
    if o.frame_step > 1 {
        o.interval = o.interval.map(|t| t * o.frame_step as f64);
    }
    if o.interval_from_metadata && o.interval.is_none() {
        o.interval = metadata.as_ref().and_then(|m| m.interval_s.as_ref().map(|i| i.0));
        if o.interval.is_none() {
            notes.push("--interval-from-metadata: the files give no frame times; the turn is fitted".into());
        }
    }
    let o = &o;
    let lens_db = o.with_checks.then(|| {
        let mut db = crate::lensdb::LensDb::default();
        let tmp = work_dir().join(format!("star-trails-allsky-{}.csv", std::process::id()));
        if std::fs::write(&tmp, ALLSKY_CSV).is_ok() {
            let _ = db.read_allsky(&tmp);
            let _ = std::fs::remove_file(&tmp);
        }
        if let Some(p) = &o.allsky_csv {
            let _ = db.read_allsky(p);
        }
        if let Some(d) = &o.lensfun {
            if let Err(e) = db.read_lensfun(d) {
                notes.push(format!("lensfun: {e}"));
            }
        }
        db
    });
    let kind_auto = o.kind.is_none();
    // an explicit kind always wins over the frame shape; one 360 image is analysed as a photo of a 360 frame
    let still = single || frames.len() < 2;
    // a video tagged as spherical (equirectangular projection) is a 360 frame whatever its ratio
    let tagged = (o.kind.is_none() && input.is_file() && !single).then(|| spherical_projection_of(input)).flatten();
    let ratio = w as f64 / h as f64;
    let (kind, kind_reason) = match o.kind {
        Some(Kind::Equirect) if still => (Kind::Photo, "chosen (one 360 image is read as a photo of a 360 frame)".to_string()),
        Some(k) => (k, "chosen".to_string()),
        None if single || frames.len() < 2 => (Kind::Photo, "one image".to_string()),
        None if tagged.as_deref() == Some("equirectangular") => (Kind::Equirect, "from the file's spherical tag (equirectangular projection)".to_string()),
        None if is_equirect(w, h) => (Kind::Equirect, "from the frame ratio 2:1".to_string()),
        None if (1.8..=2.1).contains(&ratio) => {
            notes.push(format!("The frames are {w} × {h} (ratio {ratio:.3}:1) with no spherical tag: read as a 360 frame. Use --kind fisheye if they are not."));
            (Kind::Equirect, format!("from the frame ratio {ratio:.3}:1 (no spherical tag)"))
        }
        None => (Kind::Fisheye, "from the frames (not 360)".to_string()),
    };
    if matches!(kind, Kind::Photo | Kind::Panorama) && frames.len() > 1 {
        notes.push(format!("Photo mode on a frame sequence: the last frame ({}) is used as the photo.", last.file_name().and_then(|s| s.to_str()).unwrap_or("")));
    }
    let (mut track, mut photo, mut detect, mut heads_total) = (None, None, None, 0);
    let (mut lenses, mut lens_chosen, mut miss_unit) = (vec![], None, "px");
    let mut gap_input = None;
    let boot: Vec<crate::camera::V3>;
    let boot_method: String;
    let mut used = vec![true; frames.len()];
    let (mut heads, mut masked_heads, mut static_heads, mut trails, mut stack_gray) = (vec![], 0, 0, None, None);
    let (mut cloud_share, mut cloud_heads): (Vec<f64>, usize) = (vec![], 0);
    let mut view_frame = frames.len() - 1;
    let mut drop_rules = vec![];
    let (mut outside_heads, mut circle_full) = (0, None);
    let mut lat_checks = LatChecks::default();
    let mut lens_check: Option<LensDbResult> = None;
    let mut pano_rules: Vec<(crate::camera::VRule, f64, f64, f64)> = vec![];
    let mut static_boxes: Vec<[u32; 4]> = vec![];
    let mut split_src: Option<(Vec<[f64; 4]>, Model, Vec<f64>)> = None;
    let fish_row = |l: Lens, c: &Fisheye, s: crate::camera::V3, med: f64, p75: f64, p90: f64, by: Vec<Option<f64>>| {
        let pole = if s[2] >= 0.0 { s } else { crate::camera::scale(s, -1.0) };
        LensRow { model: l, params: 3 + l.extra(), median: med, p75, p90, cx: c.cx, cy: c.cy, k: c.k, fov_deg: c.fov_deg(w.min(h)), pole_from_axis_deg: angle(pole, [0.0, 0.0, 1.0]).to_degrees(), by_radius: by }
    };
    let (cam, s, turn) = if matches!(kind, Kind::Photo | Kind::Panorama) {
        progress("photo: fitting the pole to the streak directions", 0.1);
        let (_, _, gray_last) = load_gray_m(&last, o.mirrored)?;
        let eq = photo_level(o.kind, w, h);
        let (fits, best) = if kind == Kind::Panorama {
            let (f, b, rows) = photo::fit_panorama(&gray_last, w, h, &o.masks)?;
            pano_rules = rows;
            (f, b)
        } else {
            photo::fit(&gray_last, w, h, eq, o.center, o.fov, o.lens)?
        };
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
        // the scenes of the clip (cuts, crossfades), in the frame numbers of the user: where to cut when the pole moves
        let num = |i: usize| frames.get(i).and_then(|f| f.file_stem()).and_then(|s| s.to_str()).and_then(|s| s.parse::<usize>().ok()).unwrap_or(i + 1);
        if sc.scenes.scenes.len() > 1 {
            scene_parts = Some((
                sc.scenes.scenes.iter().skip(1).map(|s| num(s.0).to_string()).collect::<Vec<_>>().join(" and "),
                sc.scenes.scenes.iter().map(|s| format!("{}..{}", num(s.0), num(s.1))).collect::<Vec<_>>().join(", "),
            ));
        }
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
        let hold = track::Hold { center: if o.center_on_circle { circ.map(|c| (c.0, c.1)) } else { None }, turn: turn_held, scale: None, extras: false };
        let mut boot_hold = track::Hold { scale: None, ..hold };
        let mut sparse = false;
        let held_lens = match &o.lens_from { Some(p) => Some(lens_from_json(p)?), None => None };
        stack_gray = Some((sc.stack.clone(), sc.w, sc.h));
        view_frame = sc.last_used;
        heads_total = sc.heads.iter().map(|v| v.len()).sum();
        if o.step.is_none() {
            // keep the step times the median motion of a star per frame under half the pair distance
            let mut p1 = track::pairs(&sc.heads, &Detect { step: 1, ..d });
            let mut mv: Vec<f64> = p1.iter().map(|q| (q[2] - q[0]).hypot(q[3] - q[1])).collect();
            // stars that move more than half the pair distance per frame (minutes between frames): look further
            if mv.len() > 100 && crate::imgproc::percentile(&mv, 50.0) > 0.5 * d.max_dist {
                d.max_dist = (d.max_dist * 3.0).min(0.25 * d.side);
                sparse = true;
                p1 = track::pairs(&sc.heads, &Detect { step: 1, ..d });
                mv = p1.iter().map(|q| (q[2] - q[0]).hypot(q[3] - q[1])).collect();
                notes.push(format!("Stars move about half the pair distance or more between frames: pairs are sought within {:.0} px and matched again by the predicted position after the first fit.", d.max_dist * d.factor as f64));
            }
            if mv.len() > 100 {
                let med = crate::imgproc::percentile(&mv, 50.0).max(1e-3);
                d.motion = med;
                d.step = ((0.5 * d.max_dist / med).floor() as usize).clamp(1, 5);
            }
        }
        let mut pr = track::pairs(&sc.heads, &d);
        // ponytail: study hook, writes the pairs and the circle for offline refits
        if let Ok(path) = std::env::var("STAR_TRAILS_DUMP_PAIRS") {
            let _ = std::fs::write(path, serde_json::to_string(&serde_json::json!({"w": dw, "h": dh, "circle": circ, "step": d.step, "pairs": pr})).unwrap_or_default());
        }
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
            // a normal lens with no image circle: centre, scale and pole can trade off; fit again with the centre held at
            // the frame centre and compare
            if circ.is_none() && matches!(fits[best].model, Lens::Rectilinear | Lens::Brown { .. }) && hold.center.is_none() {
                let fc = (dw as f64 / 2.0, dh as f64 / 2.0);
                if let Ok(f2) = track::fit_circle(&pr, dw, dh, chosen, None, track::Hold { center: Some(fc), ..hold }) {
                    let fb = &fits[best].fit;
                    if let (Cam::Fisheye(a1), Cam::Fisheye(a2)) = (fb.cam, f2.cam) {
                        let moved = (a1.cx - fc.0).hypot(a1.cy - fc.1) / dw.max(dh) as f64;
                        let dk = (a1.k / a2.k - 1.0).abs();
                        let loose = f2.median_px <= 1.05 * fb.median_px && moved > 0.10 && dk > 0.10;
                        lat_checks.frame_centre = Some(FrameCentreFit {
                            lat_deg: lat_of(&f2),
                            median_px: f2.median_px,
                            free_median_px: fb.median_px,
                            centre_moved_share: moved,
                            scale_change: dk,
                            loose,
                        });
                    }
                }
            }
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
            // the trim choice of the refit: none, and one limit for all pairs (the default is a limit per ring)
            let main_mode = track::TRIM_MODE.load(std::sync::atomic::Ordering::Relaxed);
            for (mode, name) in [(0u8, "no trim"), (1, "one limit for all pairs")] {
                track::TRIM_MODE.store(mode, std::sync::atomic::Ordering::Relaxed);
                if let Ok(f4) = track::fit_from(&pr, chosen, &[fits[best].fit.q.clone()]) {
                    lat_checks.trims.push((name.to_string(), lat_of(&f4)));
                }
            }
            track::TRIM_MODE.store(main_mode, std::sync::atomic::Ordering::Relaxed);
            // a second pole from tracks of at least half an hour, one small circle each (Kapali et al., 2025, Sec. 4.2.1)
            let fb = &fits[best].fit;
            let vis = if fb.s[2] >= 0.0 { fb.s } else { crate::camera::scale(fb.s, -1.0) };
            lat_checks.track_poles = crate::tracks::poles(&sc.heads, &d, &fb.cam, fb.a, vis);
            let mut all: Vec<f64> = lr.clone();
            all.extend(lat_checks.track_poles.as_ref().map(|tp| crate::sky::lat_from_axis(tp.pole)));
            all.push(lat_of(&fits[best].fit));
            all.extend(lat_checks.center_held);
            all.extend(lat_checks.center_free);
            all.extend(lat_checks.trims.iter().map(|t| t.1));
            lat_checks.method_range = Some((all.iter().cloned().fold(f64::INFINITY, f64::min), all.iter().cloned().fold(f64::NEG_INFINITY, f64::max)));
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
            // a lens from a file (Kapali et al., 2025, Sec. 2 and 4.1.1: intrinsics fitted once and held): only the axis
            // and the turn are fitted; the free fit stays for comparison
            if let Some(hl) = &held_lens {
                let l = Fisheye { cx: hl.cx / fd, cy: hl.cy / fd, k: hl.k / fd, model: hl.model };
                let fb = &fits[best].fit;
                let mut q0 = vec![l.cx, l.cy, l.k];
                q0.extend(l.model.params());
                q0.extend([fb.u, fb.w, fb.a]);
                let hh = track::Hold { center: Some((l.cx, l.cy)), scale: Some(l.k), extras: true, ..hold };
                let f = track::fit_held(&pr, Model::Fisheye(l.model), hh, &[q0])?;
                lat_checks.free_lens = Some(lat_of(fb));
                boot_hold = hh;
                notes.push(format!(
                    "Lens held from {}: {} rule, centre ({:.1}, {:.1}) px, k {:.1} px; only the pole and the turn are fitted.",
                    o.lens_from.as_ref().map_or(String::new(), |p| p.display().to_string()),
                    hl.model.name(),
                    hl.cx,
                    hl.cy,
                    hl.k
                ));
                (f, Model::Fisheye(l.model))
            } else {
                (fits[best].fit.clone(), Model::Fisheye(fits[best].model))
            }
        };
        // sparse cadence: match the heads again where the first fit predicts them, then fit again from it
        let t = if sparse {
            let radius = (3.0 * t.median_px).max(1.5);
            let p2 = track::predicted_pairs(&sc.heads, &d, &t.cam, t.s, t.a, radius);
            match (p2.len() >= pr.len().min(500)).then(|| track::fit_held(&p2, model, boot_hold, &[t.q.clone()])) {
                Some(Ok(t2)) => {
                    notes.push(format!("{} pairs matched by the predicted position (within {:.1} px); fitted again.", p2.len(), radius * fd));
                    pr = p2;
                    t2
                }
                _ => t,
            }
        } else {
            t
        };
        let full = scale_cam(&t.cam, fd, w, h);
        progress("latitude: bootstrap of the pole (50 resamples)", 0.55);
        boot = track::bootstrap_axes(&pr, model, track::Hold { turn: boot_hold.turn.map(|_| t.a), ..boot_hold }, &t.q, 50, 7);
        boot_method = format!(
            "50 resamples of the {} pairs, drawn with replacement; {} pole fitted again for each",
            sep(pr.len()),
            match (equirect, hold.center.is_some()) {
                (true, _) => "360 frame,",
                (false, true) => "lens rule and centre fixed; lens scale and",
                (false, false) => "lens rule fixed; lens centre, scale and",
            }
        );
        // a camera that moved during the clip (Kapali et al., 2025, Sec. 3.2 and 5): pole and turn fitted again in three
        // windows of the used frames with the lens held; the pole pixel should stay within the spread of the resampling
        if let (Model::Fisheye(lm_), Cam::Fisheye(c)) = (model, t.cam) {
            let spread = {
                let px: Vec<(f64, f64)> = boot.iter().map(|v| {
                    let v = if crate::camera::dot(*v, t.s) >= 0.0 { *v } else { crate::camera::scale(*v, -1.0) };
                    let p = c.pix(v);
                    (p.0, p.1)
                }).collect();
                let n = px.len().max(1) as f64;
                let (mx, my) = (px.iter().map(|p| p.0).sum::<f64>() / n, px.iter().map(|p| p.1).sum::<f64>() / n);
                (px.iter().map(|p| (p.0 - mx).powi(2) + (p.1 - my).powi(2)).sum::<f64>() / n).sqrt()
            };
            let nh = sc.heads.len();
            let hh = track::Hold { center: Some((c.cx, c.cy)), scale: Some(c.k), extras: true, ..hold };
            let _ = nh;
            let wins: Vec<(usize, usize, (f64, f64))> = track::window_poles(&sc.heads, &d, Model::Fisheye(lm_), hh, &t.q, 3)
                .into_iter()
                .map(|(a, b, v)| {
                    let pp = c.pix(v);
                    (a, b, (pp.0 * fd, pp.1 * fd))
                })
                .collect();
            if wins.len() == 3 {
                let mut jump: f64 = 0.0;
                for i in 0..3 {
                    for j in i + 1..3 {
                        jump = jump.max((wins[i].2 .0 - wins[j].2 .0).hypot(wins[i].2 .1 - wins[j].2 .1));
                    }
                }
                let limit = (3.0 * std::f64::consts::SQRT_2 * spread * 3f64.sqrt() * fd).max(2.0 * fd);
                lat_checks.pole_px_sd = Some(spread * fd);
                lat_checks.windows = wins.iter().map(|w| (w.0, w.1, w.2 .0, w.2 .1)).collect();
                lat_checks.window_jump_px = Some(jump);
                if jump > limit {
                    lat_checks.move_warning = Some(format!(
                        "The camera may have moved during the clip: with the lens held, the pole of the three thirds of the frames lies up to {jump:.1} px apart, above {limit:.1} px (3 times the spread of the resampled pole for a third of the pairs). Frames: {}.",
                        wins.iter().map(|w| format!("{}..{} at ({:.0}, {:.0})", w.0, w.1, w.2 .0, w.2 .1)).collect::<Vec<_>>().join(", ")
                    ));
                }
            }
        }
        // a 360 frame: the same check in degrees (no lens to hold)
        if let (Model::Equirect(_), Cam::Equirect(_)) = (model, t.cam) {
            let vis = |v: crate::camera::V3| if crate::camera::dot(v, t.s) >= 0.0 { v } else { crate::camera::scale(v, -1.0) };
            let n = boot.len().max(1) as f64;
            let m3 = boot.iter().fold([0.0; 3], |a, v| {
                let v = vis(*v);
                [a[0] + v[0], a[1] + v[1], a[2] + v[2]]
            });
            let mean = crate::camera::normalize(m3);
            let spread = (boot.iter().map(|v| crate::camera::angle(vis(*v), mean).powi(2)).sum::<f64>() / n).sqrt().to_degrees();
            let wins = track::window_poles(&sc.heads, &d, model, track::Hold::default(), &t.q, 3);
            if wins.len() == 3 {
                let mut jump: f64 = 0.0;
                for i in 0..3 {
                    for j in i + 1..3 {
                        jump = jump.max(crate::camera::angle(wins[i].2, wins[j].2).to_degrees());
                    }
                }
                let limit = (3.0 * std::f64::consts::SQRT_2 * spread * 3f64.sqrt()).max(0.5);
                if jump > limit {
                    lat_checks.move_warning = Some(format!(
                        "The camera moved or the scene changed: the pole of the three thirds of the frames lies up to {jump:.1}° apart, above {limit:.1}° (3 times the spread of the resampled pole for a third of the pairs)."
                    ));
                    lat_checks.window_jump_px = Some(jump);
                }
            }
        }
        // a moved camera or a new scene: one fit over all the frames gives a pole of none of them
        if lat_checks.move_warning.is_some() {
            let parts = match &scene_parts {
                Some((at, parts)) => format!("The camera moved or the scene changed at frame {at}; run each part separately (--frames): {parts}"),
                None => {
                    let nh = sc.heads.len();
                    let num = |i: usize| frames.get(i.min(frames.len().saturating_sub(1))).and_then(|f| f.file_stem()).and_then(|s| s.to_str()).and_then(|s| s.parse::<usize>().ok()).unwrap_or(i + 1);
                    format!("The camera moved during the clip; run its parts separately (--frames), for example {}..{}, {}..{}, {}..{}", num(0), num(nh / 3), num(nh / 3 + 1), num(2 * nh / 3), num(2 * nh / 3 + 1), num(nh))
                }
            };
            notes.push(parts.clone());
            move_stop = Some(parts.trim_end_matches('.').to_string());
            lat_checks.not_measurable = Some("the camera moved or the scene changed during the clip".into());
        }
        // lens database check, and the fit with the lens held to it when asked for
        let m = metadata.clone().unwrap_or_default();
        let cam_q = o.camera.clone().or(m.camera.clone());
        let lens_q = o.lens_name.clone().or(m.lens.clone());
        if let (Some(db), true) = (&lens_db, cam_q.is_some() || lens_q.is_some() || o.focal.or(m.focal_mm).is_some()) {
            let chk = crate::lensdb::check(db, cam_q.as_deref(), lens_q.as_deref(), o.focal.or(m.focal_mm), m.pixel_um, (w, h));
            let mut res = LensDbResult { check: chk.clone(), held_lat: None, held_field_deg: None, held_median_px: None };
            if o.lens_from_db && !equirect {
                if let (Some(rule), Some(k)) = (chk.rule, chk.k_px) {
                    let kd = k / fd;
                    let mut x0 = vec![circ.map_or(dw as f64 / 2.0, |c| c.0), circ.map_or(dh as f64 / 2.0, |c| c.1), kd];
                    x0.extend(rule.params());
                    x0.extend([t.u, t.w, t.a]);
                    if let Ok(f) = track::fit_held(&pr, Model::Fisheye(rule), track::Hold { scale: Some(kd), ..hold }, &[x0]) {
                        res.held_lat = Some(crate::sky::lat_from_axis(f.s));
                        res.held_median_px = Some(f.median_px);
                        res.held_field_deg = Some(2.0 * rule.inv(w.min(h) as f64 / 2.0 / k).to_degrees());
                    }
                }
            }
            lens_check = Some(res);
        }
        let r = (full, t.s, Some(t.a));
        split_src = Some((pr.clone(), model, t.q.clone()));
        gap_input = Some((model, t.q.clone(), t.cam, t.a.abs() / d.step as f64, d.side, d.step));
        masked_heads = sc.masked_heads;
        if sc.diff_gap > 1 {
            notes.push(format!("Heads: the stars move little against their own size, so each frame is compared with the frame {} before it.", sc.diff_gap));
        }
        // caption regions for OCR: groups of fixed-spot cells, padded, in frame pixels
        {
            let cells: std::collections::HashSet<(i64, i64)> = sc.static_cells.iter().copied().collect();
            let mut seen = std::collections::HashSet::new();
            for &c0 in &sc.static_cells {
                if !seen.insert(c0) {
                    continue;
                }
                let (mut x0, mut y0, mut x1, mut y1) = (c0.0, c0.1, c0.0, c0.1);
                let mut stack = vec![c0];
                while let Some(c) = stack.pop() {
                    (x0, y0, x1, y1) = (x0.min(c.0), y0.min(c.1), x1.max(c.0), y1.max(c.1));
                    for dy in -3..=3 {
                        for dx in -3..=3 {
                            let n = (c.0 + dx, c.1 + dy);
                            if cells.contains(&n) && seen.insert(n) {
                                stack.push(n);
                            }
                        }
                    }
                }
                let s = sc.cell * d.factor as f64;
                let pad = 3.0 * s;
                let (bx, by) = ((x0 as f64 * s - pad).max(0.0), (y0 as f64 * s - pad).max(0.0));
                static_boxes.push([bx as u32, by as u32, ((x1 + 1 - x0) as f64 * s + 2.0 * pad) as u32, ((y1 + 1 - y0) as f64 * s + 2.0 * pad) as u32]);
            }
        }
        static_heads = sc.static_heads;
        cloud_share = sc.cloud_share.clone();
        cloud_heads = sc.cloud_heads;
        {
            let cl: Vec<f64> = sc.cloud_share.iter().copied().filter(|v| *v > 0.0).collect();
            let full = sc.cloud_share.iter().filter(|v| **v > 0.5).count();
            if !cl.is_empty() {
                notes.push(format!(
                    "Moving cloud: {} of {} frame differences show moving cloud (largest share of the frame {:.0} %); {} heads on cloud were left out{}.",
                    cl.len(),
                    sc.cloud_share.len(),
                    cl.iter().cloned().fold(0.0, f64::max) * 100.0,
                    sc.cloud_heads,
                    if full > 0 { format!(", and {full} differences with most of the frame clouded gave no heads") } else { String::new() }
                ));
            }
        }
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
        Cam::Equirect(_) | Cam::Panorama(_) => std::f64::consts::PI,
    };
    let mut sky = Sky::new(&cam, s, turn, o.lat, o.pole, lim);
    if let Some(t) = o.dec_top {
        sky.dec_top = t;
    }
    let lat_est = Some(LatEstimate::new(s, sky.south, &boot, boot_method));
    // a camera that does not point straight up sees the edge of the sky further from the lens axis on one side
    if let (Cam::Fisheye(f), Some(dd)) = (cam, detect.as_ref()) {
        let pts: Vec<(f64, f64)> = heads.iter().flatten().map(|p| (p.0 * dd.factor as f64, p.1 * dd.factor as f64)).collect();
        lat_checks.edge_tilt = edge_tilt(&f, &pts, lim);
        if let Some((amp, az, _)) = lat_checks.edge_tilt.filter(|t| t.0 > 5.0) {
            lat_checks.up_warning = Some(format!(
                "The camera may not point straight up: the trails reach {:.0}° further from the lens axis toward image angle {:.0}° than on the opposite side (a tilt of the camera, or terrain on one side). The latitude from the camera-up rule is off by up to the tilt.",
                2.0 * amp,
                az
            ));
        }
    }
    // both ends of the axis: the far end near the covered sky turns on the two-pole layout and the split fit
    let field_known = kind == Kind::Panorama || photo.as_ref().is_none_or(|p| p.circle.is_some() || o.fov.is_some());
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
        for t in lat_checks.trims.iter_mut() {
            t.1 *= sign;
        }
        lat_checks.free_lens = lat_checks.free_lens.map(|v| v * sign);
        lat_checks.method_range = lat_checks.method_range.map(|(a, b)| if sign < 0.0 { (-b, -a) } else { (a, b) });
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
        } else if f.model == Lens::Stereographic {
            why.push("the stereographic rule maps every circle on the sky to a circle in the image, so the star motion fits many pole angles and scales equally well".to_string());
        } else if field.abs() < 120.0 {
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
        let method_spread = lat_checks.method_range.map_or(0.0, |(a, b)| b - a);
        if method_spread > 2.0 {
            let hint = if lat_checks.center_held.is_some() && !o.center_on_circle { " (with --center-from circle the lens centre is held on the image circle)" } else { "" };
            why.push(format!("the lens rules, the centre held or fitted and the trim choices give latitudes {method_spread:.1}° apart, over 2°{hint}"));
        }
        if let Some(fcf) = lat_checks.frame_centre.as_ref().filter(|f| f.loose) {
            why.push(format!(
                "the lens scale and centre are not fixed by this footage (with the centre held at the frame centre the fit misses {:.3} px against {:.3} px, the scale changes by {:.0} %)",
                fcf.median_px,
                fcf.free_median_px,
                fcf.scale_change * 100.0
            ));
        }
        if let Some(j) = lat_checks.move_warning.as_ref().and(lat_checks.window_jump_px) {
            why.push(format!("the pole moves by up to {j:.1} px between the thirds of the clip: the camera moved"));
        }
        if let (Some(e), Some((lo, hi))) = (lat_est.as_ref(), lat_checks.method_range) {
            lat_checks.total_sd = Some(e.sd_deg.hypot((hi - lo) / 2.0));
        }
        // a 1 sd spread above 1 deg puts the 95 % range over more than 4 deg: the footage does not fix the latitude
        if let Some(e) = lat_est.as_ref().filter(|e| e.sd_deg > 1.0) {
            why.push(format!("the resampled pairs give latitudes ± {:.1}° apart (1 sd), above 1°", e.sd_deg));
        }
        // the per-track pole is a second pole that shares neither the pair model nor the refit trim: when it agrees
        // closely with the rotation fit, a moderate spread of the method choices, of the resampling or a field under
        // 120 deg does not hold the latitude back; when it disagrees, the latitude is held back whatever else passes.
        // Thresholds from the dev pool audit of v0.2.6 (gated clips against their would-be error).
        let sd = lat_est.as_ref().map_or(f64::INFINITY, |e| e.sd_deg);
        let tp = lat_checks.track_poles.as_ref().filter(|t| t.tracks >= 40);
        if let (true, Some(t)) = (track_pole_releases(&why, tp, method_spread, sd, field, lat_checks.edge_tilt.map(|e| e.0)), tp) {
            lat_checks.released = Some(format!(
                "the per-track pole ({} tracks) lies {:.2}° from the pole of the rotation fit, with a scatter of {:.2}°. This outweighs: {}",
                t.tracks,
                t.offset_deg,
                t.mad_deg,
                why.join("; ")
            ));
            why.clear();
        }
        if let Some(t) = tp.filter(|t| t.offset_deg > 1.0) {
            why.push(format!("the per-track pole lies {:.1}° from the pole of the rotation fit, over 1°: the two poles disagree", t.offset_deg));
        }
        if !why.is_empty() {
            lat_checks.not_measurable = Some(why.join("; "));
        }
    }
    // turn per frame about the visible pole: the hour angle of the control stars grows by this much per frame
    let vis_pole = sky.pole;
    let pole_turn = |a: f64, step: f64| a / step * crate::camera::dot(s, vis_pole).signum();
    let equirect_gap = matches!(cam, Cam::Equirect(_));
    let gaps = gap_input.map(|(model, q, dcam, rate, side, step)| {
        progress("rotation test: long frame gaps", 0.6);
        let nfr = frames.len();
        let mut g: Vec<usize> = [5usize, 30, 90].iter().map(|&g| if nfr >= 231 { g } else { ((g as f64 * nfr as f64 / 231.0).round() as usize).max(1) }).collect();
        g.dedup();
        g.retain(|&x| x + 3 < nfr);
        let radius = 40.0 * side / 2048.0;
        let dsky = Sky::new(&dcam, s, turn, o.lat, o.pole, lim);
        let om = pole_turn(q[q.len() - 1], step as f64);
        let fac = detect.map_or(1, |d| d.factor);
        let (gw, gh) = (w / fac, h / fac);
        let fr = (!equirect_gap).then_some((gw as f64, gh as f64));
        let run = |heads: &[Vec<(f64, f64)>]| -> Vec<Option<GapResult>> { g.par_iter().map(|&x| track::gap_test(heads, model, &q, rate, x, radius, fr)).collect() };
        let fixed_h = slope::track_heads_inside(&dcam, &dsky, om, nfr, 0.0, gw, gh);
        let drift_h = slope::track_heads_inside(&dcam, &dsky, om, nfr, slope::DRIFT, gw, gh);
        GapTest { gaps: g.clone(), radius_px: radius, real: run(&heads), fixed: run(&fixed_h), drift: run(&drift_h), unusable: None }
    });
    let pole_px = match cam {
        Cam::Fisheye(f) => {
            let p = f.pix(sky.pole);
            (p.0, p.1)
        }
        Cam::Equirect(e) => e.pix(sky.pole),
        Cam::Panorama(p) => p.pix(sky.pole),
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
                Cam::Equirect(_) | Cam::Panorama(_) => true,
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
    let (mut pano, mut cel) = rayon::join(|| sky::render(&src_img, &src_cam, &sky, ow, oh, false), || sky::render(&src_img, &src_cam, &sky, ow, oh, true));
    if o.dim_ground {
        sky::dim_ground(&mut pano, &sky, false);
        sky::dim_ground(&mut cel, &sky, true);
    }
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
    crate::rings::draw_layout(&mut cel_circles, &sky);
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
    // quality gate: no verdict (and no latitude) from a poor fit, a missing measurement or a control that fails
    let mut fit_bad: Vec<String> = vec![];
    if let (Some(t), Some(d)) = (&track, &detect) {
        let limit = (3.0 * d.side / 2048.0).max(2.0);
        if t.pairs < 500 {
            fit_bad.push(format!("only {} star pairs", sep(t.pairs)));
        }
        if t.median_px > limit {
            fit_bad.push(format!("the fit misses by a median of {:.1} px, above {:.1} px", t.median_px, limit));
        }
    }
    if let Some(p) = &photo {
        // circles that do not follow the streaks: the pole is not where the trails turn
        if p.median_deg > 2.5 {
            fit_bad.push(format!("the streak directions miss by a median of {:.1}°, above 2.5°", p.median_deg));
        }
    }
    if let Some((a, b)) = lat_checks.rule_range {
        if (b - a).abs() > 10.0 {
            fit_bad.push(format!("the lens rules give poles {:.0}° apart", (b - a).abs()));
        }
    }
    if let Cam::Fisheye(f) = cam {
        let (px, py, _) = f.pix(sky.pole);
        let edge = 0.05 * w.min(h) as f64;
        if circle_full.is_none() && (px < edge || py < edge || px > w as f64 - edge || py > h as f64 - edge) {
            fit_bad.push("the pole lies at the edge of the frame and no image circle was found".to_string());
        }
    }
    let mut no_verdict: Vec<String> = move_stop.into_iter().collect();
    if !fit_bad.is_empty() {
        no_verdict.push(format!("the fit is not good enough ({})", fit_bad.join("; ")));
        lat_checks.not_measurable = Some(format!("the fit is not good enough ({})", fit_bad.join("; ")));
    }
    if st.real.n == 0 || !st.real.median.is_finite() {
        no_verdict.push("the slope of the real trails could not be measured".to_string());
    }
    let (bad_controls, bad_rotation) = control_check(&st, gaps.as_ref(), d_side_scale(&detect));
    // each comparison stands on its own controls: failing rotation-test controls drop only the rotation test
    let gaps = gaps.map(|mut g| {
        if !bad_rotation.is_empty() {
            g.unusable = Some(format!("rotation test not usable in this field: {}", bad_rotation.join("; ")));
        }
        g
    });
    if !bad_rotation.is_empty() {
        notes.push(format!("Rotation test not usable in this field ({}); the slope test still compares with its controls.", bad_rotation.join("; ")));
    }
    if !bad_controls.is_empty() {
        no_verdict.push(format!("the control skies did not behave as designed ({})", bad_controls.join("; ")));
    }
    let (resid_hist, resid_unit) = match (&track, &photo) {
        (Some(t), _) => (histogram(&t.resid, 40, 0.0, 40.0), "px"),
        (_, Some(p)) => (histogram(&p.resid_deg, 40, 0.0, 40.0), "deg"),
        _ => (vec![], ""),
    };
    let mut metadata = metadata;
    if let (Some(m), true) = (metadata.as_mut(), o.ocr) {
        // caption lines: each fixed spot widened to a full-width band, overlapping bands merged
        // (y0, y1, x0, x1): a band reaches from the frame edge nearest its spots to the far side of the spots
        let mut bands: Vec<(u32, u32, u32, u32)> = static_boxes.iter().map(|b| (b[1], b[1] + b[3], b[0], b[0] + b[2])).collect();
        bands.sort();
        let mut merged: Vec<(u32, u32, u32, u32)> = vec![];
        for b in bands {
            match merged.last_mut() {
                Some(m) if b.0 <= m.1 + 4 => *m = (m.0, m.1.max(b.1), m.2.min(b.2), m.3.max(b.3)),
                _ => merged.push(b),
            }
        }
        let boxes: Vec<[u32; 4]> = if merged.is_empty() {
            vec![[0, 0, w as u32, (h as f64 * 0.12) as u32], [0, (h as f64 * 0.88) as u32, w as u32, (h as f64 * 0.12) as u32]]
        } else {
            merged
                .iter()
                .take(6)
                .map(|&(y0, y1, x0, x1)| {
                    let (a, b) = if (x0 as usize) < w - x1 as usize { (0, (x1 + 60).min(w as u32)) } else { (x0.saturating_sub(60), w as u32) };
                    [a, y0, b - a, (y1 - y0).min(h as u32 / 4)]
                })
                .collect()
        };
        let u: Vec<usize> = (0..frames.len()).filter(|&i| used[i]).collect();
        let mut times: Vec<(usize, f64)> = vec![];
        let mut have = true;
        for &i in [u.first().copied(), Some(view_frame), u.last().copied()].iter().flatten() {
            let Ok(img) = load_rgb_m(&frames[i], false) else { continue };
            match crate::metadata::ocr(&img, &boxes) {
                None => {
                    have = false;
                    break;
                }
                Some(r) => {
                    for (region, text) in r {
                        for line in text.lines() {
                            if let Some(t) = crate::metadata::parse_datetime(line) {
                                times.push((i, t));
                                break;
                            }
                        }
                        if m.lat.is_none() {
                            if let Some((la, lo)) = crate::metadata::caption_latlon(&text) {
                                m.lat = Some((la, format!("caption text (OCR), {region}")));
                                m.lon = lo.map(|v| (v, format!("caption text (OCR), {region}")));
                            }
                        }
                        m.ocr.push((format!("frame {}, {region}", i + 1), text));
                    }
                }
            }
        }
        if !have {
            m.add_note("OCR: the tesseract command is not installed; caption text not read");
        }
        times.sort_by_key(|t| t.0);
        times.dedup_by_key(|t| t.0);
        if let (Some(a), Some(b)) = (times.first(), times.last()) {
            if b.0 > a.0 && m.interval_s.is_none() && b.1 > a.1 {
                m.interval_s = Some(((b.1 - a.1) / (b.0 - a.0) as f64, format!("caption times (OCR) of frames {} and {}", a.0 + 1, b.0 + 1)));
            }
        }
    }
    Ok(Analysis {
        input: input.display().to_string(),
        stem,
        kind,
        kind_auto,
        kind_reason,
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
        cloud_share,
        cloud_heads,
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
        no_verdict,
        pano_rules,
        mode: if o.with_checks { "with_checks" } else { "footage_only" },
        metadata,
        lens_check,
        starid: None,
        horizon_attitude: None,
        mirror_check: None,
        rings: None,
        ring_img: None,
        two_pole: Some(two_pole),
        horizon,
    })
}

impl Analysis {
    pub fn fov_deg(&self) -> Option<f64> {
        match self.cam {
            Cam::Fisheye(f) => Some(f.fov_deg(self.w.min(self.h))),
            Cam::Equirect(_) | Cam::Panorama(_) => None,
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
            "mode": self.mode,
            "mirror_check": self.mirror_check,
            "ring_spacing": self.rings,
            "horizon_attitude": self.horizon_attitude,
            "metadata": self.metadata,
            "lens_check": self.lens_check,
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
            "heads_on_cloud": self.cloud_heads,
            "cloud_share_per_difference": self.cloud_share.iter().map(|v| (v * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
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
            "check_against_catalog_stars": self.starid.as_ref().map(|sid| crate::starid::check_json(self, sid)),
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
        if let Some(r) = &self.ring_img {
            v.push((format!("{s}_ring_spacing.png"), r));
        }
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

/// Detection-grid size over 1024 px (pixel limits scale with it).
fn d_side_scale(d: &Option<Detect>) -> f64 {
    d.map_or(1.0, |d| (d.side / 1024.0).max(1.0))
}

/// What is wrong with the control skies, if anything. By design the fixed sky gives a slope near 0 and a rotation miss
/// near 0 at every gap; the drifting sky gives a slope near 0.25 and a miss that clearly grows by the longest gap.
/// `scale`: detection grid over 1024 px (pixel limits grow with it).
/// Controls that do not behave as designed: (slope-test reasons, rotation-test reasons). The slope controls gate the
/// verdict; the rotation-test controls only decide whether the rotation test is used.
pub fn control_check(st: &SlopeTest, gaps: Option<&GapTest>, scale: f64) -> (Vec<String>, Vec<String>) {
    let mut why = vec![];
    let mut rot = vec![];
    if st.fixed.n < 1000 || !(st.fixed.median <= 0.02) {
        why.push(format!("fixed-sky slope {:.4} from {} pixels, expected near 0", st.fixed.median, sep(st.fixed.n)));
    }
    let want = st.drift_rate;
    if st.drift.n < 1000 || !(st.drift.median >= 0.6 * want && st.drift.median <= 1.6 * want) {
        why.push(format!("drifting-sky slope {:.4} from {} pixels, expected near {want}", st.drift.median, sep(st.drift.n)));
    }
    if let Some(g) = gaps {
        let fixed_ok = g.fixed.first().is_some_and(|r| r.as_ref().is_some_and(|r| r.matched >= 0.5)) && g.fixed.iter().all(|r| r.as_ref().is_some_and(|r| r.median_px < 0.05 * scale));
        if !fixed_ok {
            rot.push("the fixed sky's rotation test is not near 0 or keeps too few stars".to_string());
        }
        match g.drift.last().and_then(|r| r.as_ref()) {
            Some(r) if r.median_px >= 2.0 * scale && r.matched >= 0.2 => {}
            Some(r) => rot.push(format!(
                "the drifting sky misses by {:.2} px at {} frames with {:.0} % found, expected a clear miss",
                r.median_px,
                g.gaps.last().copied().unwrap_or(0),
                r.matched * 100.0
            )),
            None => rot.push("the drifting sky's rotation test has too few pairs (its stars leave the field)".to_string()),
        }
    }
    (why, rot)
}
