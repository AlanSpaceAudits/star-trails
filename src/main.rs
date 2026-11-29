#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]
mod app;
mod play_ui;

use star_trails::camera::Lens;
use star_trails::pipeline::{analyze, Kind, Opts};
use std::path::{Path, PathBuf};

const USAGE: &str = "Star Trails: fits star-trail footage to one fixed rotation pole and tests whether the stars keep their separations

Usage:
  star-trails                       open the window
  star-trails gui [INPUT]           open the window (INPUT is loaded)
  star-trails analyze INPUT [--kind fisheye|equirect|photo] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                            [--lens auto|equidistant|equisolid|stereographic|orthographic] [--dec-top DEG]
                            [--mask X,Y,W,H]... [--frames A..B] [--center-from circle|fit] [--interval SECONDS] [--height M] [--fov DEG] [--center X,Y] [--credit TEXT] [--details] [--video] [--mirrored] [--pole north|south]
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
  --pole north|south: one photo: which celestial pole is in view (a photo has no sense of rotation; --lat never names it).
  --footage-only (default): nothing but the pixels is used. --with-checks: also read what the files say (EXIF, video
  tags, FITS headers, file-name times, --ocr for the caption) and check the lens against a database; these are shown
  as separate checks next to the footage result.
  --identify: with --with-checks, check against catalog stars (mirrored or not, which pole, a lens from the star
              directions) in its own section.
  --video: also write playback videos of the three views with the circles (needs ffmpeg).";

fn parse_pair(s: &str, sep: char, what: &str) -> Result<(f64, f64), String> {
    let (a, b) = s.split_once(sep).ok_or(format!("{what}: expected two numbers separated by '{sep}'"))?;
    let p = |v: &str| v.trim().parse::<f64>().map_err(|_| format!("{what}: '{v}' is not a number"));
    Ok((p(a)?, p(b)?))
}

pub fn default_out(input: &Path) -> PathBuf {
    input.parent().unwrap_or(Path::new(".")).join("star_trails_out")
}

fn cli(a: &[String]) -> Result<(), String> {
    match a[0].as_str() {
        "analyze" => {
            let mut o = Opts::default();
            let (mut input, mut out, mut details, mut video) = (None, None, false, false);
            let mut footage_only_given = false;
            let mut it = a[1..].iter();
            while let Some(x) = it.next() {
                if x == "--details" {
                    details = true;
                } else if x == "--identify" {
                    o.identify = true;
                } else if x == "--video" {
                    video = true;
                } else if x == "--mirrored" {
                    o.mirrored = true;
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
            let r = analyze(&input, &o, &|m, f| eprintln!("[{:3.0}%] {m}", f * 100.0))?;
            use std::io::IsTerminal;
            print!("{}", star_trails::results::text(&r, std::io::stdout().is_terminal(), details));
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
            eprintln!("time {:.1} s", t0.elapsed().as_secs_f64());
        }
        "gui" => return app::run(a.get(1).map(PathBuf::from)),
        "-h" | "--help" | "help" => println!("{USAGE}"),
        o => return Err(format!("unknown command '{o}'\n\n{USAGE}")),
    }
    Ok(())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.is_empty() {
        if let Err(e) = app::run(None) {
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
