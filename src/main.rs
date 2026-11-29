#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]
mod app;
mod mount_ui;
mod play_ui;
mod sphere_ui;

use star_trails::camera::Lens;
use star_trails::pipeline::{analyze, Kind, Opts};
use std::path::{Path, PathBuf};

const USAGE: &str = "Star Trails: fits star-trail footage to one fixed rotation pole and tests whether the stars keep their separations

Usage:
  star-trails                       open the window
  star-trails gui [INPUT]           open the window (INPUT is loaded)
  star-trails analyze INPUT [--kind fisheye|equirect|photo] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                            [--lens auto|equidistant|equisolid|stereographic|orthographic] [--dec-top DEG]
                            [--mask X,Y,W,H]... [--frames A..B] [--center-from circle|fit] [--interval SECONDS] [--height M] [--fov DEG] [--center X,Y] [--credit TEXT] [--details] [--video] [--video-size WxH] [--mirrored] [--no-mirror-check] [--work-dir DIR] [--frame-step N] [--keep-frames] [--dim-ground] [--pole north|south] [--batch] [--sphere-video] [--altaz-map] [--lens-from RESULTS.json]
                            [--footage-only | --with-checks [--ocr] [--lensfun DIR] [--allsky-table CSV] [--camera NAME]
                             [--lens-name NAME] [--focal MM] [--lens-from-db] [--interval-from-metadata] [--identify]]

  INPUT: a folder of frames (png, jpg, tif), one image, or a video file (needs ffmpeg on the PATH).
  --kind: blank: worked out from the input (one image: photo; frames twice as wide as high: equirect; else fisheye).
  --lat: latitude of the camera in degrees (south negative). Blank: measured from the stars (camera pointed straight up).
         Given: sets the zenith (fisheye) and is shown next to the latitude from the stars.
  --out: output folder (default: star_trails_out next to the input).
  --size: size of the 360 frame and the declination layout (default 3200x1600).
  --step: frame gap of the head pairs (default: the largest gap up to 5 that the star motion allows).
  --lens: lens rule: equidistant, equisolid, stereographic, orthographic, rectilinear, polynomial or brown
          (default auto: fit all, keep the lowest median miss, each extra lens parameter must lower it by 5 %).
  --dec-top: declination at the top of the layouts (default: top of the covered sky, rounded up to 10 deg).
  --fov, --center: photo mode, fisheye: lens field across the shorter side of the frame, and lens centre.
  --credit: footage credit printed in the report.
  --mask: a region to ignore, in frame pixels (repeat for more); for captions, lights, the ground.
  --frames: use only frames A to B (counted from 1).
  --center-from: fisheye lens centre: fit (default, started at the image circle) or circle (held on the image circle).
  --interval: seconds between frames; holds the turn per frame at 360 deg x interval / 86,164.1 s.
  --height: camera height above a sea or flat-plain horizon in metres (horizon dip 1.76 arcmin x sqrt(h)).
  --details: also print the technical extras of each section.
  --mirrored: the footage is mirrored left to right; flip every frame first.
  --work-dir DIR: unpack the video frames here (blank: the system temp folder). The room needed is checked first.
  --dim-ground: dim what lies below the horizon in the 360 frame and the declination layout, so the trails read clearly.
  --frame-step N: use every Nth frame (only those are unpacked). --keep-frames: keep the unpacked frames afterwards.
  --sphere-video: also write NAME_sky_sphere.mp4: the trail stack painted on a sphere about the observer, a slow
     look-around from the inside (20 s), then the sphere from the outside (4 s), with the axis and the circles.
  --no-mirror-check: skip the mirror check. By default the pattern of the bright stars is compared with a catalogue
     and the results say whether the footage looks mirrored; it changes nothing (set --mirrored to flip).
  --lon DEG, --time UTC: with --with-checks --identify, the site longitude (east positive) and the UTC time of the
     first frame (YYYY-MM-DDTHH:MM:SS; the interval from --interval or the files): with --lat they give the camera tilt
     and yaw in the horizon frame from the catalog stars. Frame times and a site in the files are used when present.
  --altaz-map: also write NAME_altitude.npy and NAME_azimuth.npy (float32, one value per input pixel, degrees, azimuth
     from north toward east, NaN outside the covered sky) and NAME_altaz.json with the lens and the zenith used.
  --lens-from RESULTS.json: hold the lens (centre, scale, rule and its parameters) of an earlier run of the same camera;
     only the pole and the turn are fitted, and the latitude of the free lens fit is shown next to it.
  --batch: INPUT is a folder of videos, one per night, of one camera: each night is analysed (outputs in OUT/NAME),
     then the per-night latitudes and their spread are listed (OUT/batch_summary.csv); over 2° apart is flagged.
  --video-size WxH: largest size of the videos written (playback, mount views, side by sides); default 1920x1080,
     scaled down only, aspect kept. The analysis always uses the full input resolution.
  --pole north|south: one photo: which celestial pole is in view (a photo has no sense of rotation; --lat never names it).
  --footage-only (default): nothing but the pixels is used. --with-checks: also read what the files say (EXIF, video
  tags, FITS headers, file-name times, --ocr for the caption) and check the lens against a database; these are shown
  as separate checks next to the footage result.
  --identify: with --with-checks, check against catalog stars (mirrored or not, which pole, a lens from the star
              directions) in its own section.
  --video: also write playback videos of the three views with the circles (needs ffmpeg).
  --software-mount: also turn every frame back about the fitted pole (a software equatorial mount): NAME_mount_view.mp4,
              NAME_mount_side_by_side.mp4, the stacks before and after, and the turn per frame that freezes the stars.
  --from-mount: the footage comes from a tracking (equatorial) mount: the camera rotation of each frame is measured from
              the ground and undone (NAME_fixed_view.mp4), then the fixed view is analysed. --lens (default rectilinear)
              and --fov (across the shorter side; blank: fitted) give the lens, --interval the sidereal check,
              --ground X,Y,W,H (repeatable) where the ground is, --mount-width N the width the video is read at (1280).

  star-trails shots VIDEO --out DIR [--width 960] [--min-frames 60] [--fps 29.97] [--lens L] [--fov DEG] [--no-video]
              cuts a compilation into shots, says how the camera moved in each, and converts the tracked ones.
  star-trails mount-test OUTDIR [--no-video] [--case rect_35N|rect_30S|fisheye_35N|fisheye_30S]
              synthetic footage (rectilinear and equisolid, 35 N and 30 S) through both conversions.";

fn parse_pair(s: &str, sep: char, what: &str) -> Result<(f64, f64), String> {
    let (a, b) = s.split_once(sep).ok_or(format!("{what}: expected two numbers separated by '{sep}'"))?;
    let p = |v: &str| v.trim().parse::<f64>().map_err(|_| format!("{what}: '{v}' is not a number"));
    Ok((p(a)?, p(b)?))
}

pub fn default_out(input: &Path) -> PathBuf {
    input.parent().unwrap_or(Path::new(".")).join("star_trails_out")
}

fn cli(a: &[String]) -> Result<(), String> {
    if let Some(r) = star_trails::mount::cli(a) {
        return r;
    }
    match a[0].as_str() {
        "analyze" => {
            let mut o = Opts::default();
            let (mut input, mut out, mut details, mut video) = (None, None, false, false);
            let mut batch = false;
            let mut sphere_video = false;
            let mut altaz = false;
            let mut footage_only_given = false;
            let (mut soft_mount, mut from_mount, mut ground, mut mount_width) = (false, false, vec![], 1280usize);
            let mut it = a[1..].iter();
            while let Some(x) = it.next() {
                if x == "--details" {
                    details = true;
                } else if x == "--identify" {
                    o.identify = true;
                } else if x == "--altaz-map" {
                    altaz = true;
                } else if x == "--sphere-video" {
                    sphere_video = true;
                } else if x == "--batch" {
                    batch = true;
                } else if x == "--video" {
                    video = true;
                } else if x == "--software-mount" {
                    soft_mount = true;
                } else if x == "--from-mount" {
                    from_mount = true;
                } else if x == "--mirrored" {
                    o.mirrored = true;
                } else if x == "--dim-ground" {
                    o.dim_ground = true;
                } else if x == "--keep-frames" {
                    o.keep_frames = true;
                } else if x == "--no-mirror-check" {
                    o.mirror_check = false;
                } else if x == "--with-checks" {
                    o.with_checks = true;
                } else if x == "--footage-only" {
                    footage_only_given = true;
                } else if x == "--ocr" {
                    o.ocr = true;
                } else if x == "--lens-from-db" {
                    o.lens_from_db = true;
                } else if x == "--interval-from-metadata" {
                    o.interval_from_metadata = true;
                } else if let Some(k) = x.strip_prefix("--") {
                    let (k, v) = match k.split_once('=') {
                        Some((k, v)) => (k.to_string(), v.to_string()),
                        None => (k.to_string(), it.next().ok_or(format!("--{k} needs a value"))?.clone()),
                    };
                    let num = |v: &str| v.trim().parse::<f64>().map_err(|_| format!("--{k}: '{v}' is not a number"));
                    match k.as_str() {
                        "kind" => o.kind = Some(v.parse::<Kind>()?),
                        "lat" => o.lat = Some(num(&v)?),
                        "work-dir" => o.work_dir = Some(PathBuf::from(v)),
                        "frame-step" => o.frame_step = v.trim().parse::<usize>().ok().filter(|s| *s >= 1).ok_or("--frame-step: a whole number from 1")?,
                        "lens-from" => o.lens_from = Some(PathBuf::from(v)),
                        "lon" => o.lon = Some(num(&v)?),
                        "time" => o.time = Some(v),
                        "pole" => {
                            o.pole = match v.to_ascii_lowercase().as_str() {
                                "south" => Some(true),
                                "north" => Some(false),
                                _ => return Err("--pole: north or south".into()),
                            }
                        }
                        "out" => out = Some(PathBuf::from(v)),
                        "size" => {
                            let (w, h) = parse_pair(&v.to_ascii_lowercase(), 'x', "--size")?;
                            if w < 16.0 || h < 16.0 {
                                return Err("--size: at least 16x16".into());
                            }
                            o.size = (w as usize, h as usize);
                        }
                        "step" => o.step = Some(v.trim().parse::<usize>().ok().filter(|s| *s >= 1).ok_or("--step: a whole number from 1")?),
                        "fov" => o.fov = Some(num(&v)?),
                        "center" | "centre" => o.center = Some(parse_pair(&v, ',', "--center")?),
                        "credit" => o.credit = v,
                        "lens" => o.lens = if v.eq_ignore_ascii_case("auto") { None } else { Some(v.parse::<Lens>()?) },
                        "dec-top" => o.dec_top = Some(num(&v)?),
                        "height" => o.height = Some(num(&v)?).filter(|x| *x >= 0.0).map(Some).ok_or("--height: metres, 0 or more")?,
                        "mask" => o.masks.extend(star_trails::pipeline::parse_masks(&v)?),
                        "ground" => ground.extend(star_trails::pipeline::parse_masks(&v)?),
                        "mount-width" => mount_width = v.trim().parse::<usize>().ok().filter(|x| *x >= 64).ok_or("--mount-width: a whole number from 64")?,
                        "frames" => o.frames = star_trails::pipeline::parse_range(&v)?,
                        "lensfun" => o.lensfun = Some(PathBuf::from(v)),
                        "allsky-table" => o.allsky_csv = Some(PathBuf::from(v)),
                        "camera" => o.camera = Some(v),
                        "lens-name" => o.lens_name = Some(v),
                        "focal" => o.focal = Some(num(&v)?),
                        "center-from" | "centre-from" => {
                            o.center_on_circle = match v.as_str() {
                                "circle" => true,
                                "fit" => false,
                                _ => return Err("--center-from: circle or fit".into()),
                            }
                        }
                        "interval" => o.interval = Some(num(&v)?).filter(|x| *x > 0.0).map(Some).ok_or("--interval: seconds above 0")?,
                        _ => return Err(format!("unknown option --{k}\n\n{USAGE}")),
                    }
                } else if input.is_none() {
                    input = Some(PathBuf::from(x));
                } else {
                    return Err("give exactly one input".into());
                }
            }
            let input = input.ok_or(format!("give an input\n\n{USAGE}"))?;
            if footage_only_given && o.with_checks {
                return Err("--footage-only and --with-checks: give one of them".into());
            }
            o.validate()?;
            let out = out.unwrap_or_else(|| default_out(&input));
            let t0 = std::time::Instant::now();
            let prog = |m: &str, f: f32| eprintln!("[{:3.0}%] {m}", f * 100.0);
            if batch {
                // a folder of videos, one per night, of one camera
                let mut clips: Vec<PathBuf> = std::fs::read_dir(&input)
                    .map_err(|e| format!("--batch: {}: {e}", input.display()))?
                    .filter_map(|e| e.ok().map(|e| e.path()))
                    .filter(|p| p.extension().and_then(|x| x.to_str()).is_some_and(|x| ["mp4", "mkv", "webm", "mov", "avi", "m4v"].contains(&x.to_ascii_lowercase().as_str())))
                    .collect();
                clips.sort();
                if clips.is_empty() {
                    return Err("--batch: the folder holds no video files".into());
                }
                use star_trails::pipeline::{batch_best, batch_summary, BatchRow};
                let mut rows: Vec<BatchRow> = vec![];
                let mut jsons: Vec<Option<PathBuf>> = vec![];
                for c in &clips {
                    let stem = c.file_stem().and_then(|s| s.to_str()).unwrap_or("clip").to_string();
                    eprintln!("== {stem}");
                    match analyze(c, &o, &prog) {
                        Ok(r) => {
                            let mut js = None;
                            for p in r.write(&out.join(&stem))? {
                                println!("wrote {}", p.display());
                                if p.to_string_lossy().ends_with("_results.json") {
                                    js = Some(p);
                                }
                            }
                            rows.push(BatchRow::of(&stem, &r));
                            jsons.push(js);
                        }
                        Err(e) => {
                            rows.push(BatchRow { clip: stem, why: e, ..Default::default() });
                            jsons.push(None);
                        }
                    }
                }
                // every other night again with the lens of the best night held (Kapali et al., 2025, Sec. 4.2.1, 5)
                let best = batch_best(&rows);
                let mut held: Vec<BatchRow> = vec![];
                if let (Some(b), true) = (best, o.lens_from.is_none() && clips.len() > 1) {
                    if let Some(js) = jsons[b].clone() {
                        let mut oh = o.clone();
                        oh.lens_from = Some(js);
                        for (i, c) in clips.iter().enumerate() {
                            if i == b {
                                continue;
                            }
                            let stem = rows[i].clip.clone();
                            eprintln!("== {stem} (lens of {} held)", rows[b].clip);
                            match analyze(c, &oh, &prog) {
                                Ok(r) => {
                                    r.write(&out.join(format!("{stem}_held_lens")))?;
                                    held.push(BatchRow::of(&stem, &r));
                                }
                                Err(e) => held.push(BatchRow { clip: stem, why: e, ..Default::default() }),
                            }
                        }
                    }
                }
                let (lines, flag) = batch_summary(&rows, &held, best);
                std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
                let mut csv = String::from("clip,lens,latitude_deg,plus_minus_deg,pairs,median_miss_px,pole_x,pole_y,pole_spread_px,catalog_mean_miss_px,not_measurable\n");
                let line = |r: &BatchRow, lens: &str| {
                    format!(
                        "{},{lens},{},{},{},{},{},{},{},{},\"{}\"\n",
                        r.clip,
                        r.lat.map_or(String::new(), |l| format!("{l:.3}")),
                        r.pm.map_or(String::new(), |p| format!("{p:.3}")),
                        r.pairs,
                        if r.miss.is_finite() { format!("{:.3}", r.miss) } else { String::new() },
                        r.pole_px.map_or(String::new(), |p| format!("{:.1}", p.0)),
                        r.pole_px.map_or(String::new(), |p| format!("{:.1}", p.1)),
                        r.pole_sd.map_or(String::new(), |p| format!("{p:.2}")),
                        r.catalog_mean_px.map_or(String::new(), |p| format!("{p:.2}")),
                        r.why.replace('"', "'")
                    )
                };
                for (i, r) in rows.iter().enumerate() {
                    csv += &line(r, if Some(i) == best { "own (best night)" } else { "own" });
                }
                for r in &held {
                    csv += &line(r, "held from the best night");
                }
                std::fs::write(out.join("batch_summary.csv"), csv).map_err(|e| e.to_string())?;
                println!("\nNights of one camera\n{}", lines.join("\n"));
                println!("wrote {}", out.join("batch_summary.csv").display());
                if flag {
                    eprintln!("Warning: the nights disagree by more than 2°");
                }
                eprintln!("time {:.1} s", t0.elapsed().as_secs_f64());
                return Ok(());
            }
            let r = if from_mount {
                let mo = star_trails::mount::MountOpts { lens: o.lens.unwrap_or(Lens::Rectilinear), fov: o.fov, interval: o.interval, ground, max_width: mount_width, mirror: o.mirrored, frames: o.frames, videos: true };
                let fm = star_trails::mount::from_mount(&input, &o, &mo, &prog)?;
                println!("{}", fm.fit.lines().join("\n"));
                println!("{}\n", fm.compare_lines().join("\n"));
                let stem = input.file_stem().and_then(|s| s.to_str()).unwrap_or("clip");
                for p in fm.write(&out, stem, &prog, true)? {
                    println!("wrote {}", p.display());
                }
                fm.analysis.map_err(|e| format!("analysis of the fixed view: {e}"))?
            } else {
                analyze(&input, &o, &prog)?
            };
            use std::io::IsTerminal;
            print!("{}", star_trails::results::text(&r, std::io::stdout().is_terminal(), details));
            if let Some((_, true)) = star_trails::results::mirror_line(&r) {
                if !o.mirrored {
                    eprintln!("Mirror check: to flip the frames, run again with --mirrored");
                }
            }
            if let Some(w) = r.starid.as_ref().and_then(|sid| star_trails::starid::mirror_warning(&r, sid)) {
                eprintln!("Warning: {w}");
            }
            for p in r.write(&out)? {
                println!("wrote {}", p.display());
            }
            if video {
                for p in star_trails::playback::write_videos(&r, &out, 25.0, &|m, f| eprintln!("[{:3.0}%] {m}", f * 100.0))? {
                    println!("wrote {}", p.display());
                }
            }
            if altaz {
                for p in star_trails::pipeline::write_altaz(&r, &out)? {
                    println!("wrote {}", p.display());
                }
            }
            if sphere_video {
                let p = out.join(format!("{}_sky_sphere.mp4", r.stem));
                star_trails::sphere::write_video(&r, &p, &prog)?;
                println!("wrote {}", p.display());
            }
            if soft_mount {
                let sm = star_trails::mount::software_mount(&r, &prog)?;
                println!("{}", sm.lines().join("\n"));
                for p in sm.write(&out, &r.stem, true, &prog)? {
                    println!("wrote {}", p.display());
                }
            }
            eprintln!("time {:.1} s", t0.elapsed().as_secs_f64());
        }
        "gui" => {
            let r = app::run(a.get(1).map(PathBuf::from));
            star_trails::pipeline::kill_children();
            return r;
        }
        "-h" | "--help" | "help" => println!("{USAGE}"),
        o => return Err(format!("unknown command '{o}'\n\n{USAGE}")),
    }
    Ok(())
}

fn main() {
    let mut a: Vec<String> = std::env::args().skip(1).collect();
    // --video-size WxH applies to every command that writes a video
    if let Some(i) = a.iter().position(|x| x == "--video-size" || x.starts_with("--video-size=")) {
        let v = match a[i].split_once('=') {
            Some((_, v)) => v.to_string(),
            None if i + 1 < a.len() => a.remove(i + 1),
            None => String::new(),
        };
        a.remove(i);
        match parse_pair(&v.to_ascii_lowercase(), 'x', "--video-size") {
            Ok((w, h)) if w >= 16.0 && h >= 16.0 => {
                star_trails::mount::VIDEO_W.store(w as usize, std::sync::atomic::Ordering::Relaxed);
                star_trails::mount::VIDEO_H.store(h as usize, std::sync::atomic::Ordering::Relaxed);
            }
            _ => {
                eprintln!("--video-size: WxH, at least 16x16 (for example 1920x1080)");
                std::process::exit(2);
            }
        }
    }
    if a.is_empty() {
        let r = app::run(None);
        // the window is closed: stop any ffmpeg it started
        star_trails::pipeline::kill_children();
        if let Err(e) = r {
            eprintln!("window: {e}");
            std::process::exit(1);
        }
        return;
    }
    // The Windows release build has no console of its own; borrow the one it was started from for the CLI.
    #[cfg(all(windows, not(debug_assertions)))]
    {
        #[link(name = "kernel32")]
        extern "system" {
            fn AttachConsole(pid: u32) -> i32;
        }
        unsafe { AttachConsole(u32::MAX) };
    }
    if let Err(e) = cli(&a) {
        eprintln!("Stopped: {e}");
        std::process::exit(1);
    }
}
