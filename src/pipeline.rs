//! The whole analysis, shared by the window and the command line.

use crate::camera::{angle, Cam, Equirect, Fisheye, Lens};
use serde::Serialize;
use crate::imgproc::{histogram, load_gray, load_rgb};
use crate::photo::{self, PhotoFit};
use crate::sky::{self, Sky};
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
    pub step: usize,
    /// Photo, fisheye: lens field across the shorter side of the frame (degrees) and lens centre (pixels).
    pub fov: Option<f64>,
    pub center: Option<(f64, f64)>,
    /// Fisheye lens model; None: fit all four and keep the lowest median miss.
    pub lens: Option<Lens>,
    /// Declination at the top of the layouts; None: the top of the covered sky, rounded up to 10 deg.
    pub dec_top: Option<f64>,
    pub credit: String,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { kind: None, lat: None, size: (3200, 1600), step: 5, fov: None, center: None, lens: None, dec_top: None, credit: String::new() }
    }
}

/// One fisheye lens model in the comparison.
#[derive(Clone, Debug, Serialize)]
pub struct LensRow {
    pub model: Lens,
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
    let (mut lenses, mut lens_chosen, mut miss_unit) = (vec![], None, "px");
    let mut gap_input = None;
    let fish_row = |l: Lens, c: &Fisheye, s: crate::camera::V3, med: f64, p75: f64, p90: f64, by: Vec<Option<f64>>| {
        let pole = if s[2] >= 0.0 { s } else { crate::camera::scale(s, -1.0) };
        LensRow { model: l, median: med, p75, p90, cx: c.cx, cy: c.cy, k: c.k, fov_deg: c.fov_deg(w.min(h)), pole_from_axis_deg: angle(pole, [0.0, 0.0, 1.0]).to_degrees(), by_radius: by }
    };
    let (cam, s, turn) = if kind == Kind::Photo {
        progress("photo: fitting the pole to the streak directions", 0.1);
        let eq = is_equirect(w, h);
        let (fits, best) = photo::fit(&gray_last, w, h, eq, o.center, o.fov, o.lens)?;
        if !eq {
            miss_unit = "deg";
            lenses = fits.iter().filter_map(|p| match p.cam { Cam::Fisheye(c) => Some(fish_row(c.model, &c, p.s, p.median_deg, p.p75_deg, p.p90_deg, p.by_radius.clone())), _ => None }).collect();
            lens_chosen = Some(best);
        }
        let p = fits.into_iter().nth(best).unwrap();
        let r = (p.cam, p.s, None);
        photo = Some(p);
        r
    } else {
        let equirect = kind == Kind::Equirect;
        if equirect && !is_equirect(w, h) {
            notes.push(format!("The frames are {w} x {h}; a 360 frame is normally twice as wide as it is high."));
        }
        let d = Detect::for_frames(w, h, equirect, o.step.max(1));
        let (dw, dh) = (w / d.factor, h / d.factor);
        let n = frames.len();
        let hs = track::all_heads(&frames, &d, &|f| progress(&format!("heads: frame differences ({n} frames)"), 0.05 + 0.45 * f))?;
        heads_total = hs.iter().map(|v| v.len()).sum();
        let pr = track::pairs(&hs, &d);
        let fd = d.factor as f64;
        let (t, model) = if equirect {
            progress(&format!("fit: {} head pairs, 48 starts", pr.len()), 0.5);
            let m = Model::Equirect(Equirect { w: dw, h: dh });
            (track::fit(&pr, dw, dh, m)?, m)
        } else {
            progress(&format!("fit: {} head pairs, lens models", pr.len()), 0.5);
            let (fits, best) = track::fit_lenses(&pr, dw, dh, o.lens)?;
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
        let full = match t.cam {
            Cam::Fisheye(c) => Cam::Fisheye(Fisheye { cx: c.cx * fd, cy: c.cy * fd, k: c.k * fd, model: c.model }),
            Cam::Equirect(_) => Cam::Equirect(Equirect { w, h }),
        };
        let r = (full, t.s, Some(t.a));
        gap_input = Some((hs, model, t.q.clone(), t.cam, t.a.abs() / d.step as f64, d.side));
        detect = Some(d);
        track = Some(t);
        r
    };
    let lim = match cam {
        Cam::Fisheye(f) => f.theta_at(w.min(h) as f64 / 2.0).min(std::f64::consts::PI),
        Cam::Equirect(_) => std::f64::consts::PI,
    };
    let mut sky = Sky::new(&cam, s, turn, o.lat, lim);
    if let Some(t) = o.dec_top {
        sky.dec_top = t;
    }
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
    let gaps = gap_input.map(|(hs, model, q, dcam, rate, side)| {
        progress("rotation test: long frame gaps", 0.6);
        let nfr = frames.len();
        let mut g: Vec<usize> = [5usize, 30, 90].iter().map(|&g| if nfr >= 231 { g } else { ((g as f64 * nfr as f64 / 231.0).round() as usize).max(1) }).collect();
        g.dedup();
        g.retain(|&x| x + 3 < nfr);
        let radius = 40.0 * side / 2048.0;
        let dsky = Sky::new(&dcam, s, turn, o.lat, lim);
        let run = |heads: &[Vec<(f64, f64)>]| -> Vec<Option<GapResult>> { g.par_iter().map(|&x| track::gap_test(heads, model, &q, rate, x, radius)).collect() };
        let fixed_h = slope::track_heads(&dcam, &dsky, rate, nfr, 0.0);
        let drift_h = slope::track_heads(&dcam, &dsky, rate, nfr, slope::DRIFT);
        GapTest { gaps: g.clone(), radius_px: radius, real: run(&hs), fixed: run(&fixed_h), drift: run(&drift_h) }
    });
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
    let m = slope::layout_scale(if matches!(cam, Cam::Equirect(_)) { w / 2 } else { w.min(h) });
    let real = slope::real_layout(&gray_last, w, h, &cam, &sky, m);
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
            if let Some(d) = self.detect {
                l.push(format!("Detection grid   {} px (frames averaged {} x {}), threshold {}, blobs {}..{} px, pairs closer than {:.0} px", d.side, d.factor, d.factor, d.threshold, d.area_min, d.area_max, d.max_dist));
            }
            l.push(format!("Pairs            {} (frame k vs k + {}, k step 3)", t.pairs, self.detect.map_or(5, |d| d.step)));
            l.push(format!("Residual         median {:.3} px, p90 {:.3} px (detection grid)", t.median_px, t.p90_px));
            l.push(format!("Axis             u {:.5} rad, w {:.5} rad, turn {:.6} rad per {} frames", t.u, t.w, t.a, self.detect.map_or(5, |d| d.step)));
        }
        if let Some(p) = &self.photo {
            l.push(format!("Streak points    {}", p.points));
            l.push(format!("Direction error  median {:.3} deg, p90 {:.3} deg", p.median_deg, p.p90_deg));
            l.push(format!("Lens from        {}", p.lens_from));
        }
        if let Cam::Fisheye(f) = self.cam {
            l.push(format!(
                "Lens             {} ({}), cx {:.2} px, cy {:.2} px, k {:.2} px, field {:.1} deg across the frame",
                f.model.name(),
                f.model.formula(),
                f.cx,
                f.cy,
                f.k,
                self.fov_deg().unwrap_or(0.0)
            ));
        }
        l.extend(self.lens_lines());
        l.extend(self.gap_lines());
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
