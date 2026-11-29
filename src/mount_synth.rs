//! Synthetic test footage for the two conversions: star dots and a textured, far ground seen through a lens,
//! the camera fixed to the ground or on a mount that turns at the sidereal rate about the polar axis.

use crate::camera::{cross, dot, normalize, rotate, Fisheye, Lens, V3};
use crate::mount::{mt, mv, M3, SIDEREAL_DAY_S};
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub struct SynthOpts {
    pub lens: Lens,
    pub w: usize,
    pub h: usize,
    /// Field across the shorter side, degrees.
    pub fov_deg: f64,
    pub lat_deg: f64,
    /// Direction of the lens axis: azimuth (0 north, 90 east) and altitude, degrees.
    pub az_deg: f64,
    pub alt_deg: f64,
    pub frames: usize,
    pub interval_s: f64,
    /// Camera on a mount that turns with the sky; false: fixed to the ground.
    pub tracked: bool,
    pub stars: usize,
    pub seed: u64,
}

impl SynthOpts {
    /// Rectilinear 960 x 640, 50 deg across the height, pointed toward the visible pole 15 deg below it.
    pub fn rectilinear(lat: f64, tracked: bool) -> SynthOpts {
        SynthOpts { lens: Lens::Rectilinear, w: 960, h: 640, fov_deg: 50.0, lat_deg: lat, az_deg: if lat >= 0.0 { 0.0 } else { 180.0 }, alt_deg: lat.abs() - 15.0, frames: 150, interval_s: 30.0, tracked, stars: 4000, seed: 11 }
    }
    /// Equisolid fisheye 1024 x 1024, 180 deg circle, lens axis 50 deg up toward the visible pole.
    pub fn fisheye(lat: f64, tracked: bool) -> SynthOpts {
        SynthOpts { lens: Lens::Equisolid, w: 1024, h: 1024, fov_deg: 180.0, lat_deg: lat, az_deg: if lat >= 0.0 { 0.0 } else { 180.0 }, alt_deg: 50.0, frames: 150, interval_s: 30.0, tracked, stars: 6000, seed: 12 }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct SynthTruth {
    pub lens: Lens,
    pub fov_deg: f64,
    pub k_px: f64,
    pub lat_deg: f64,
    pub tracked: bool,
    /// North celestial pole axis in the camera frame (x right, y down, z lens axis).
    pub ncp_cam: V3,
    /// Visible celestial pole in the camera frame and its pixel when it is in the frame.
    pub pole_cam: V3,
    pub pole_px: Option<(f64, f64)>,
    /// Turn of the sky per frame, radians.
    pub rate_rad: f64,
    pub frames: Vec<PathBuf>,
}

fn hash(a: i64, b: i64, c: u64) -> f64 {
    let mut x = (a as u64).wrapping_mul(0x9E3779B97F4A7C15) ^ (b as u64).wrapping_mul(0xC2B2AE3D27D4EB4F) ^ c.wrapping_mul(0x165667B19E3779F9);
    x ^= x >> 29;
    x = x.wrapping_mul(0xBF58476D1CE4E5B9);
    x ^= x >> 32;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

fn value_noise(u: f64, v: f64, seed: u64) -> f64 {
    let (iu, iv) = (u.floor(), v.floor());
    let (fu, fv) = (u - iu, v - iv);
    let s = |t: f64| t * t * (3.0 - 2.0 * t);
    let (su, sv) = (s(fu), s(fv));
    let g = |a: i64, b: i64| hash(a, b, seed);
    let (a, b) = (iu as i64, iv as i64);
    let x0 = g(a, b) * (1.0 - su) + g(a + 1, b) * su;
    let x1 = g(a, b + 1) * (1.0 - su) + g(a + 1, b + 1) * su;
    x0 * (1.0 - sv) + x1 * sv
}

/// Altitude of the skyline at an azimuth, radians.
fn skyline(az: f64) -> f64 {
    (3.0 + 2.5 * (3.0 * az).sin() + 1.5 * (7.0 * az + 1.0).sin()).to_radians()
}

/// Ground brightness at a world direction (two octaves of value noise on azimuth and altitude).
fn ground(az: f64, alt: f64) -> f64 {
    let d = alt.to_degrees();
    let a = az.to_degrees();
    25.0 + 60.0 * value_noise(a / 0.8, d / 0.8, 1) + 35.0 * value_noise(a / 0.27, d / 0.27, 2)
}

/// Camera-to-world matrix (columns right, down, forward) for a lens axis at (az, alt); world x east, y north, z up.
pub fn camera(az: f64, alt: f64) -> M3 {
    let f = [alt.cos() * az.sin(), alt.cos() * az.cos(), alt.sin()];
    let r = normalize(cross(f, [0.0, 0.0, 1.0]));
    let d = cross(f, r);
    [[r[0], d[0], f[0]], [r[1], d[1], f[1]], [r[2], d[2], f[2]]]
}

pub fn render(o: &SynthOpts, dir: &Path) -> Result<SynthTruth, String> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let half = o.w.min(o.h) as f64 / 2.0;
    let cam = Fisheye { cx: (o.w as f64 - 1.0) / 2.0, cy: (o.h as f64 - 1.0) / 2.0, k: half / o.lens.fwd(o.fov_deg.to_radians() / 2.0), model: o.lens };
    let lim = if o.lens == Lens::Rectilinear { o.lens.max_theta() } else { (o.fov_deg.to_radians() / 2.0).min(o.lens.max_theta()) };
    let lat = o.lat_deg.to_radians();
    let ncp = [0.0, lat.cos(), lat.sin()];
    let m0 = camera(o.az_deg.to_radians(), o.alt_deg.to_radians());
    let rate = TAU * o.interval_s / SIDEREAL_DAY_S;
    let mut st = o.seed;
    let mut rnd = || {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (st >> 11) as f64 / (1u64 << 53) as f64
    };
    let stars: Vec<(V3, f64)> = (0..o.stars)
        .map(|_| {
            let z = 2.0 * rnd() - 1.0;
            let ph = rnd() * TAU;
            let r = (1.0 - z * z).sqrt();
            ([r * ph.cos(), r * ph.sin(), z], 35.0 + 220.0 * rnd().powi(5))
        })
        .collect();
    let rays: Vec<Option<V3>> = (0..o.w * o.h)
        .into_par_iter()
        .map(|i| {
            let v = cam.ray((i % o.w) as f64, (i / o.w) as f64);
            (v[2].clamp(-1.0, 1.0).acos() <= lim.min(PI)).then_some(v)
        })
        .collect();
    let mut frames = vec![];
    for fi in 0..o.frames {
        let t = fi as f64;
        // camera-to-world now: the mount turns the camera with the sky
        let mt_ = if o.tracked { crate::mount::mm(&crate::mount::rot_m(ncp, -rate * t), &m0) } else { m0 };
        let wtc = mt(&mt_);
        let mut img: Vec<f64> = rays
            .par_iter()
            .enumerate()
            .map(|(i, r)| {
                let Some(c) = r else { return 0.0 };
                let w = mv(&mt_, *c);
                let alt = w[2].clamp(-1.0, 1.0).asin();
                let az = w[0].atan2(w[1]);
                let n = 2.0 * (hash(i as i64, fi as i64, 77) - 0.5);
                if alt < skyline(az) {
                    ground(az, alt) + 2.0 * n
                } else {
                    10.0 + 8.0 * (1.0 - alt / (PI / 2.0)) + 2.0 * n
                }
            })
            .collect();
        for (s0, amp) in &stars {
            let s = rotate(*s0, ncp, -rate * t);
            let alt = s[2].asin();
            if alt < skyline(s[0].atan2(s[1])) {
                continue;
            }
            let c = mv(&wtc, s);
            if c[2].clamp(-1.0, 1.0).acos() > lim.min(PI) {
                continue;
            }
            let (x, y, _) = cam.pix(c);
            if x < 2.0 || y < 2.0 || x > o.w as f64 - 3.0 || y > o.h as f64 - 3.0 {
                continue;
            }
            for yy in (y as i64 - 2)..=(y as i64 + 2) {
                for xx in (x as i64 - 2)..=(x as i64 + 2) {
                    let d2 = (xx as f64 - x).powi(2) + (yy as f64 - y).powi(2);
                    img[yy as usize * o.w + xx as usize] += amp * (-d2 / (2.0 * 0.8 * 0.8)).exp();
                }
            }
        }
        let g: Vec<u8> = img.iter().map(|v| v.round().clamp(0.0, 255.0) as u8).collect();
        let p = dir.join(format!("{:06}.png", fi + 1));
        image::GrayImage::from_raw(o.w as u32, o.h as u32, g).unwrap().save(&p).map_err(|e| e.to_string())?;
        frames.push(p);
    }
    let ncp_cam = mv(&mt(&m0), ncp);
    let pole_cam = if o.lat_deg >= 0.0 { ncp_cam } else { crate::camera::scale(ncp_cam, -1.0) };
    let (px, py, th) = cam.pix(pole_cam);
    let pole_px = (th < lim && px >= 0.0 && py >= 0.0 && px < o.w as f64 && py < o.h as f64).then_some((px, py));
    let _ = dot(ncp, ncp);
    Ok(SynthTruth { lens: o.lens, fov_deg: o.fov_deg, k_px: cam.k, lat_deg: o.lat_deg, tracked: o.tracked, ncp_cam, pole_cam, pole_px, rate_rad: rate, frames })
}

/// One synthetic case through both conversions; returns the report lines.
pub fn run_case(name: &str, o: &SynthOpts, out: &Path, videos: bool, fit_fov: bool) -> Result<Vec<String>, String> {
    use crate::camera::angle;
    use crate::mount::{from_mount, software_mount, MountOpts};
    use crate::pipeline::{analyze, Opts};
    let mut lines = vec![format!("== {name}: {} {:.0}°, latitude {:.0}, {} frames {} s apart", o.lens.name(), o.fov_deg, o.lat_deg, o.frames, o.interval_s)];
    let dir = out.join(name);
    let tmp = std::env::temp_dir().join(format!("star-trails-synth-{name}-{}", std::process::id()));
    let _guard = crate::pipeline::TempDir(tmp.clone());
    let quiet = |_: &str, _: f32| {};
    // A: fixed camera, turned back
    let fo = SynthOpts { tracked: false, ..o.clone() };
    let tf = render(&fo, &tmp.join("fixed"))?;
    let a = analyze(&tmp.join("fixed"), &Opts { kind: Some(crate::pipeline::Kind::Fisheye), size: (1600, 800), ..Opts::default() }, &quiet)?;
    let t = a.track.as_ref().ok_or("no fit")?;
    lines.push(format!(
        "A fit: lens {} (median miss {:.2} px), axis {:.3}° from the true axis",
        match a.cam { crate::camera::Cam::Fisheye(f) => f.model.name(), _ => "360" },
        t.median_px,
        angle(if crate::camera::dot(t.s, tf.ncp_cam) >= 0.0 { t.s } else { crate::camera::scale(t.s, -1.0) }, tf.ncp_cam).to_degrees()
    ));
    let sm = software_mount(&a, &quiet)?;
    lines.push(format!(
        "A software mount: turn per frame true {:.6}, fit {:.6}, fewest lit {:.6} rad; lit {:.2} % fixed, {:.2} % turned back; sharpness {:.1} fixed, {:.1} turned back",
        tf.rate_rad,
        sm.turn_fit.abs(),
        sm.turn_best.abs(),
        100.0 * sm.fixed.lit,
        100.0 * sm.at_best.lit,
        sm.fixed.sharp,
        sm.at_best.sharp
    ));
    sm.write(&dir, &format!("{name}_fixed"), videos, &quiet)?;
    // B: tracked footage to the fixed view
    let to = SynthOpts { tracked: true, ..o.clone() };
    let tt = render(&to, &tmp.join("tracked"))?;
    let mut runs = vec![(Some(o.fov_deg), "field given")];
    if fit_fov {
        runs.push((None, "field fitted"));
    }
    for (fov, label) in runs {
        let mo = MountOpts { lens: o.lens, fov, interval: Some(o.interval_s), videos, ..MountOpts::default() };
        let r = from_mount(&tmp.join("tracked"), &Opts { size: (1600, 800), interval: None, ..Opts::default() }, &mo, &quiet)?;
        let f = &r.fit;
        let n = if crate::camera::dot(f.axis, tt.ncp_cam) >= 0.0 { f.axis } else { crate::camera::scale(f.axis, -1.0) };
        lines.push(format!(
            "B ({label}): field {:.2}°, axis {:.3}° from the true polar axis (pointing {}), rate {:.6} rad/frame (true {:.6}, ratio {:.4}), one-axis miss {:.3} px, {}",
            f.fov_deg,
            angle(n, tt.ncp_cam).to_degrees(),
            if crate::camera::dot(f.axis, tt.ncp_cam) >= 0.0 { "north" } else { "south" },
            f.rate_deg.to_radians(),
            tt.rate_rad,
            f.rate_deg.to_radians() / tt.rate_rad,
            f.resid_rms_px,
            f.motion
        ));
        match &r.analysis {
            Ok(x) => {
                let tk = x.track.as_ref();
                let pole = x.sky.pole;
                let d = tt.pole_px.map(|p| (p.0 - x.pole_px.0).hypot(p.1 - x.pole_px.1));
                lines.push(format!(
                    "B trails of the fixed view: {}, median miss {:.2} px, pole at ({:.1}, {:.1}){}, slope median {:.4}; trail pole {:.3}° from the true pole through the true lens",
                    x.trails.as_ref().map_or("-".to_string(), |t| t.text()),
                    tk.map_or(f64::NAN, |t| t.median_px),
                    x.pole_px.0,
                    x.pole_px.1,
                    d.map_or(String::new(), |d| format!(", {d:.1} px from the true pole")),
                    x.slope.real.median,
                    angle(Fisheye { cx: (o.w as f64 - 1.0) / 2.0, cy: (o.h as f64 - 1.0) / 2.0, k: tt.k_px, model: o.lens }.ray(x.pole_px.0, x.pole_px.1), tt.pole_cam).to_degrees()
                ));
                let _ = pole;
                if label == "field given" {
                    x.write(&dir.join("fixed_view_analysis"))?;
                }
            }
            Err(e) => lines.push(format!("B analysis of the fixed view stopped: {e}")),
        }
        if label == "field given" {
            r.write(&dir, &format!("{name}_tracked"), &quiet, videos)?;
        }
    }
    let _ = (tf.frames.len(), tt.frames.len());
    Ok(lines)
}

/// The four synthetic cases: rectilinear and equisolid, latitude 35 N and 30 S.
pub fn run_all(out: &Path, videos: bool, only: Option<&str>) -> Result<Vec<String>, String> {
    let mut v = vec![];
    for (name, o, fit) in [
        ("rect_35N", SynthOpts::rectilinear(35.0, false), true),
        ("rect_30S", SynthOpts::rectilinear(-30.0, false), true),
        ("fisheye_35N", SynthOpts::fisheye(35.0, false), false),
        ("fisheye_30S", SynthOpts::fisheye(-30.0, false), false),
    ] {
        if only.is_some_and(|c| c != name) {
            continue;
        }
        let l = run_case(name, &o, out, videos, fit)?;
        for x in &l {
            eprintln!("{x}");
        }
        v.extend(l);
    }
    Ok(v)
}
