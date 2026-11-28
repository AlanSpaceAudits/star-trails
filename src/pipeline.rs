//! The whole analysis, shared by the window and the command line.

use crate::camera::{angle, Cam};
use crate::imgproc::{histogram, load_gray, load_rgb};
use crate::photo::{self, PhotoFit};
use crate::sky::{self, Sky};
use crate::slope::{self, SlopeTest};
use crate::track::{self, Detect, TrackFit};
use image::RgbImage;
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
    pub step: usize,
    /// Photo, fisheye: lens field across the shorter side of the frame (degrees) and lens centre (pixels).
    pub fov: Option<f64>,
    pub center: Option<(f64, f64)>,
    pub credit: String,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { kind: None, lat: None, size: (3200, 1600), step: 5, fov: None, center: None, credit: String::new() }
    }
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

struct TempDir(PathBuf);
impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub type Progress<'a> = &'a (dyn Fn(&str, f32) + Sync);

pub fn analyze(input: &Path, o: &Opts, progress: Progress) -> Result<Analysis, String> {
    let mut notes = vec![];
    let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("star_trails").to_string();
    let _tmp;
    let (frames, single) = if input.is_dir() {
        (folder_frames(input)?, false)
    } else if input.is_file() && IMAGE_EXT.contains(&ext_of(input).as_str()) {
        (vec![input.to_path_buf()], true)
    } else if input.is_file() {
        progress("ffmpeg: reading the video frames", 0.0);
        let t = std::env::temp_dir().join(format!("star-trails-{}", std::process::id()));
        _tmp = TempDir(t.clone());
        (video_frames(input, &t)?, false)
    } else {
        return Err(format!("{}: not found", input.display()));
    };
    let last = frames.last().unwrap().clone();
    progress("reading the last frame", 0.02);
    let input_img = load_rgb(&last)?;
    let (w, h) = (input_img.width() as usize, input_img.height() as usize);
    let (gw, gh, gray_last) = load_gray(&last)?;
    if (gw, gh) != (w, h) {
        return Err("the frame sizes do not match".into());
    }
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
    let (cam, s, turn) = if kind == Kind::Photo {
        progress("photo: fitting the pole to the streak directions", 0.1);
        let eq = is_equirect(w, h);
        let p = photo::fit(&gray_last, w, h, eq, o.center, o.fov)?;
        let r = (p.cam, p.s, None);
        photo = Some(p);
        r
    } else {
        let equirect = kind == Kind::Equirect;
        if equirect && !is_equirect(w, h) {
            notes.push(format!("The frames are {w} x {h}; a 360 frame is normally twice as wide as it is high."));
        }
        let scale = if equirect { (w as f64 / 2.0) / 1024.0 } else { w.min(h) as f64 / 1024.0 };
        let d = Detect::new(scale, o.step.max(1));
        let n = frames.len();
        let hs = track::all_heads(&frames, &d, &|f| progress(&format!("heads: frame differences ({n} frames)"), 0.05 + 0.5 * f))?;
        heads_total = hs.iter().map(|v| v.len()).sum();
        let pr = track::pairs(&hs, &d);
        progress(&format!("fit: {} head pairs, 48 starts", pr.len()), 0.56);
        let t = track::fit(&pr, w, h, equirect)?;
        let r = (t.cam, t.s, Some(t.a));
        detect = Some(d);
        track = Some(t);
        r
    };
    let lim = match cam {
        Cam::Fisheye(f) => (w.min(h) as f64 / 2.0 / f.k).min(std::f64::consts::PI),
        Cam::Equirect(_) => std::f64::consts::PI,
    };
    let sky = Sky::new(&cam, s, turn, o.lat, lim);
    if kind != Kind::Equirect && o.lat.is_none() && !matches!(cam, Cam::Equirect(_)) {
        notes.push("No latitude given: the lens axis is taken as the zenith for the 360 frame.".into());
    }
    if let (Some(l), Some(south)) = (o.lat, sky.south) {
        if turn.is_some() && (l < 0.0) != south {
            notes.push(format!(
                "The sense of rotation shows the {} celestial pole, but the latitude given is {}.",
                if south { "south" } else { "north" },
                if l < 0.0 { "south" } else { "north" }
            ));
        }
    }
    let pole_px = match cam {
        Cam::Fisheye(f) => { let p = f.pix(sky.pole); (p.0, p.1) }
        Cam::Equirect(e) => e.pix(sky.pole),
    };
    let pole_axis_deg = angle(sky.pole, [0.0, 0.0, 1.0]).to_degrees();

    progress("reprojecting: 360 frame and declination layout", 0.7);
    let (ow, oh) = o.size;
    let (pano, cel) = rayon::join(|| sky::render(&input_img, &cam, &sky, ow, oh, false), || sky::render(&input_img, &cam, &sky, ow, oh, true));
    let mut input_circles = input_img.clone();
    sky::circles_input(&mut input_circles, &cam, &sky);
    let mut pano_circles = pano.clone();
    sky::circles_pano(&mut pano_circles, &sky);
    let mut cel_circles = cel.clone();
    sky::circles_cel(&mut cel_circles, &sky);

    progress("slope test: real trails and the two control skies", 0.85);
    let (om, nfr, sim_note) = match &track {
        Some(t) => (
            t.a.abs() / o.step.max(1) as f64,
            frames.len(),
            format!("turning rate from the fit: {:.6} rad per frame over {} frames", t.a.abs() / o.step.max(1) as f64, frames.len()),
        ),
        None => (30f64.to_radians() / 230.0, 230, "a photo has no turning rate: the control tracks span 30 deg of hour angle in 230 steps".to_string()),
    };
    let real = slope::real_layout(&gray_last, w, h, &cam, &sky);
    let st = slope::run(&real, &cam, &sky, om, nfr);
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
    })
}

impl Analysis {
    pub fn fov_deg(&self) -> Option<f64> {
        match self.cam {
            Cam::Fisheye(f) => Some(f.fov_deg(self.w.min(self.h))),
            Cam::Equirect(_) => None,
        }
    }

    /// Key numbers as text lines (CLI output and the Numbers tab).
    pub fn lines(&self) -> Vec<String> {
        let mut l = vec![
            format!("Input            {}", self.input),
            format!("Kind             {}{}", self.kind.name(), if self.kind_auto { " (detected)" } else { "" }),
            format!("Frames           {} at {} x {} px", self.frames, self.w, self.h),
        ];
        if let Some(t) = &self.track {
            l.push(format!("Heads            {} in {} frame differences", self.heads_total, self.frames.saturating_sub(1)));
            l.push(format!("Pairs            {} (frame k vs k + {}, k step 3)", t.pairs, self.detect.map_or(5, |d| d.step)));
            l.push(format!("Residual         median {:.3} px, p90 {:.3} px", t.median_px, t.p90_px));
            if let Cam::Fisheye(f) = t.cam {
                l.push(format!("Lens             cx {:.2} px, cy {:.2} px, k {:.2} px/rad, field {:.1} deg across the frame", f.cx, f.cy, f.k, self.fov_deg().unwrap_or(0.0)));
            }
            l.push(format!("Axis             u {:.5} rad, w {:.5} rad, turn {:.6} rad per {} frames", t.u, t.w, t.a, self.detect.map_or(5, |d| d.step)));
        }
        if let Some(p) = &self.photo {
            l.push(format!("Streak points    {}", p.points));
            l.push(format!("Direction error  median {:.3} deg, p90 {:.3} deg", p.median_deg, p.p90_deg));
            l.push(format!("Lens             {}", p.lens_from));
            if let Cam::Fisheye(f) = p.cam {
                l.push(format!("Lens values      cx {:.2} px, cy {:.2} px, k {:.2} px/rad", f.cx, f.cy, f.k));
            }
        }
        let which = match self.sky.south {
            Some(true) => "south celestial pole",
            Some(false) => "north celestial pole",
            None => "celestial pole (north or south not known)",
        };
        l.push(format!("Visible pole     {which} at pixel ({:.2}, {:.2})", self.pole_px.0, self.pole_px.1));
        match self.cam {
            Cam::Fisheye(_) => l.push(format!("Pole angle       {:.3} deg from the lens axis", self.pole_axis_deg)),
            Cam::Equirect(_) => l.push(format!("Pole altitude    {:.3} deg", self.sky.pole_alt_deg)),
        }
        match (self.sky.lat_deg, self.sky.lat_measured) {
            (Some(v), true) => l.push(format!("Latitude         {v:.3} deg (altitude of the pole)")),
            (Some(v), false) => l.push(format!("Latitude         {v} deg (given)")),
            _ => {}
        }
        l.push(format!("Zenith           {}", self.sky.zenith_from));
        let s = &self.slope;
        l.push(format!("Slope test       declination layout {} x {}, top {:.0} deg", s.layout_w, s.layout_h, self.sky.dec_top));
        l.push(format!("  real trails    median {:.4}, p90 {:.4} ({} px)", s.real.median, s.real.p90, s.real.n));
        l.push(format!("  fixed sky      median {:.4}, p90 {:.4} ({} px)", s.fixed.median, s.fixed.p90, s.fixed.n));
        l.push(format!("  drift {:.2}     median {:.4}, p90 {:.4} ({} px)", s.drift_rate, s.drift.median, s.drift.p90, s.drift.n));
        l.push(format!("  control        {}", self.sim_note));
        for n in &self.notes {
            l.push(format!("Note             {n}"));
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
        vec![
            (format!("{s}_input_circles.png"), &self.input_circles),
            (format!("{s}_360.png"), &self.pano),
            (format!("{s}_360_circles.png"), &self.pano_circles),
            (format!("{s}_declination.png"), &self.cel),
            (format!("{s}_declination_circles.png"), &self.cel_circles),
        ]
    }
}
