//! Both ends of the rotation axis. Near the equator both celestial poles sit near the horizon on opposite sides of
//! the sky, and a fisheye pointed up sees both. One axis has two ends: this module reports each end, fits each end
//! again from its own half of the sky, reads the latitude off both, and draws the circles about each end.

use crate::camera::{angle, dot, normalize, scale, Cam, Lens, V3};
use crate::imgproc::{gaussian, percentile, polyline, GrayF};
use crate::lm;
use crate::pipeline::{num, Analysis};
use crate::results::{Block, Section, Spans, Src};
use crate::sky::{line_w, Sky, AMBER};
use crate::track::Model;
use serde::Serialize;

/// Colour of the circles about the far end of the axis.
pub const BLUE: [u8; 3] = [110, 170, 255];
/// Colour of the celestial equator (the circle 90 deg from both ends).
pub const WHITE: [u8; 3] = [235, 235, 235];
/// The far end counts as near the covered sky when it is at most this many degrees outside it.
pub const NEAR_DEG: f64 = 10.0;
/// A latitude closer to 0 than this many degrees is reported as the equator.
pub const EQUATOR_DEG: f64 = 1.0;
/// Fewest pairs or streak points in each half for the split fit.
const MIN_HALF: usize = 100;

/// One end of the rotation axis.
#[derive(Clone, Debug, Serialize)]
pub struct End {
    /// "south pole", "north pole", or the side of the frame it lies on when the sense of rotation is not known.
    pub name: String,
    pub south: Option<bool>,
    pub dir: V3,
    /// Angle from the lens axis (fisheye) or from the zenith (360 frame), degrees.
    pub angle_deg: f64,
    pub pixel: (f64, f64),
    pub in_view: bool,
    /// Angle minus the edge of the covered sky, degrees: above 0 the end is outside the field by this much.
    pub outside_deg: f64,
}

/// Each end fitted again from its own half of the sky, with the lens held at the joint fit.
#[derive(Clone, Debug, Serialize)]
pub struct Split {
    /// Pairs (video) or streak points (photo) in the half of each end: [visible end, far end].
    pub points: [usize; 2],
    /// Angle of each end from the lens axis, degrees.
    pub angle_deg: [f64; 2],
    /// Sum of the two angles: 180 deg when both halves give the same axis.
    pub sum_deg: f64,
    /// Latitude read off each end (south negative; when the hemisphere is not known, positive means the visible end is above the lens horizon).
    pub lat_deg: [f64; 2],
    pub mean_deg: f64,
    /// Latitude from the visible end minus latitude from the far end. Its size is the distance of the sum of the angles from 180 deg.
    pub diff_deg: f64,
    /// Azimuth between the two ends, each from its own half: 180 deg when both halves give the same axis.
    pub az_sep_deg: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct TwoPole {
    /// [visible end, far end].
    pub ends: [End; 2],
    /// True when the far end is in view or near the covered sky: two-pole layout and circles.
    pub active: bool,
    /// Why the two-pole mode is off although the far end looks near (for example a lens field that is not measured).
    pub off_reason: Option<String>,
    pub split: Option<Split>,
    /// Latitude closer to 0 than `EQUATOR_DEG`.
    pub equator: bool,
    pub sign_known: bool,
}

fn side_name(cam: &Cam, p: (f64, f64), dir: V3) -> String {
    match cam {
        Cam::Fisheye(f) => {
            let (dx, dy) = (p.0 - f.cx, p.1 - f.cy);
            let s = if dx.abs() >= dy.abs() { if dx < 0.0 { "left" } else { "right" } } else if dy < 0.0 { "top" } else { "bottom" };
            format!("end on the {s}")
        }
        Cam::Equirect(_) | Cam::Panorama(_) => format!("end at {}° altitude", num(dir[2].clamp(-1.0, 1.0).asin().to_degrees(), 1)),
    }
}

/// Both ends of the axis of `sky`. `field_known`: the lens field is measured (image circle, fitted scale) or given.
pub fn ends(cam: &Cam, sky: &Sky, w: usize, h: usize, field_known: bool, lat_deg: f64) -> TwoPole {
    let z = [0.0, 0.0, 1.0];
    let lim = sky.lim.to_degrees();
    let mk = |dir: V3, south: Option<bool>| -> End {
        let a = angle(dir, z).to_degrees();
        let pixel = match cam {
            Cam::Fisheye(f) => {
                let p = f.pix(dir);
                (p.0, p.1)
            }
            Cam::Equirect(e) => e.pix(dir),
            Cam::Panorama(p) => p.pix(dir),
        };
        let inside = pixel.0 >= 0.0 && pixel.1 >= 0.0 && pixel.0 < w as f64 && pixel.1 < h as f64;
        let (in_view, outside) = match cam {
            Cam::Fisheye(_) => (a <= lim && inside, a - lim),
            Cam::Equirect(_) => (true, 0.0),
            Cam::Panorama(_) => (inside, if inside { 0.0 } else { 1.0 }),
        };
        let name = match south {
            Some(true) => "south pole".to_string(),
            Some(false) => "north pole".to_string(),
            None => side_name(cam, pixel, dir),
        };
        End { name, south, dir, angle_deg: a, pixel, in_view, outside_deg: outside }
    };
    let vis = mk(sky.pole, sky.south);
    let far = mk(scale(sky.pole, -1.0), sky.south.map(|s| !s));
    let (active, off_reason) = match cam {
        Cam::Fisheye(f) if matches!(f.model, Lens::Rectilinear | Lens::Brown { .. }) || f.fov_deg(w.min(h)).abs() < 120.0 => (false, None),
        Cam::Fisheye(_) if far.outside_deg > NEAR_DEG => (false, None),
        Cam::Fisheye(_) if !field_known => (false, Some("the lens field is not measured (no image circle, no --fov), so the place of the far end is not known".to_string())),
        Cam::Fisheye(_) => (true, None),
        Cam::Equirect(_) | Cam::Panorama(_) => (lat_deg.abs() <= NEAR_DEG, None),
    };
    TwoPole { ends: [vis, far], active, off_reason, split: None, equator: lat_deg.abs() < EQUATOR_DEG, sign_known: sky.south.is_some() }
}

/// Horizontal direction toward the visible end: splits the sky into the half of each end.
fn half_dir(pole: V3) -> Option<V3> {
    let hp = [pole[0], pole[1], 0.0];
    (dot(hp, hp).sqrt() > 1e-6).then(|| normalize(hp))
}

/// Combines the axes fitted from each half into the two angles and the two latitudes.
fn combine(pole: V3, south: Option<bool>, axes: [V3; 2], points: [usize; 2]) -> Option<Split> {
    let hp = half_dir(pole)?;
    let z = [0.0, 0.0, 1.0];
    let e0 = if dot(axes[0], hp) >= 0.0 { axes[0] } else { scale(axes[0], -1.0) };
    let e1 = if dot(axes[1], hp) <= 0.0 { axes[1] } else { scale(axes[1], -1.0) };
    let (a0, a1) = (angle(e0, z).to_degrees(), angle(e1, z).to_degrees());
    let az = |e: V3| e[1].atan2(e[0]).to_degrees();
    let az_sep = (az(e0) - az(e1)).rem_euclid(360.0);
    let az_sep_deg = az_sep.min(360.0 - az_sep);
    let sg = if south == Some(true) { -1.0 } else { 1.0 };
    let (l0, l1) = (sg * (90.0 - a0), sg * (a1 - 90.0));
    Some(Split { points, angle_deg: [a0, a1], sum_deg: a0 + a1, lat_deg: [l0, l1], mean_deg: (l0 + l1) / 2.0, diff_deg: l0 - l1, az_sep_deg })
}

const TRACK_OPTS: lm::Opts = lm::Opts { soft_l1: Some(2.0), jac_scale: false };

/// Split fit of video: the pairs of each half (by the first head) fitted with one rotation, lens held at `q`.
pub fn split_track(pairs: &[[f64; 4]], m: Model, q: &[f64], pole: V3, south: Option<bool>) -> Option<Split> {
    let hp = half_dir(pole)?;
    let (cam, ..) = m.unpack(q);
    let n = q.len();
    let fit = |side: f64| -> Option<(V3, usize)> {
        let p: Vec<[f64; 4]> = pairs.iter().copied().filter(|t| dot(cam.ray(t[0], t[1]), hp) * side > 0.0).collect();
        if p.len() < MIN_HALF {
            return None;
        }
        let f = |x: &[f64]| {
            let mut full = q.to_vec();
            full[n - 3..].copy_from_slice(x);
            crate::track::residuals(&full, &p, m)
        };
        let r = lm::solve_opts(f, &q[n - 3..], TRACK_OPTS);
        Some((crate::camera::axis(r.x[0], r.x[1]), p.len()))
    };
    let (a, b) = (fit(1.0)?, fit(-1.0)?);
    combine(pole, south, [a.0, b.0], [a.1, b.1])
}

/// Split fit of one photo: the streak points of each half fitted with one axis, lens held.
pub fn split_photo(f: &crate::photo::PhotoFit, pole: V3, south: Option<bool>) -> Option<Split> {
    let hp = half_dir(pole)?;
    let fit = |side: f64| -> Option<(V3, usize)> {
        let p: Vec<(f64, f64, f64)> = f.pts.iter().copied().filter(|t| dot(f.cam.ray(t.0, t.1), hp) * side > 0.0).collect();
        if p.len() < MIN_HALF {
            return None;
        }
        let r = lm::solve_opts(|x: &[f64]| crate::photo::residuals(&p, &f.cam, x), &[f.u, f.w], crate::photo::OPTS);
        Some((crate::camera::axis(r.x[0], r.x[1]), p.len()))
    };
    let (a, b) = (fit(1.0)?, fit(-1.0)?);
    combine(pole, south, [a.0, b.0], [a.1, b.1])
}

/// Lens image circle from the outer edge of the lit disk: on 720 rays from the frame centre, the outermost point
/// brighter than a tenth of the way from the corner background to the middle of the sky (blurred image), then an
/// algebraic circle fit with outliers trimmed. For a stacked photo, where bright trails inside the circle hide the
/// edge step. None when the edge is not a clean circle.
pub fn outer_circle(g: &[u8], w: usize, h: usize) -> Option<(f64, f64, f64)> {
    let m = w.min(h) as f64;
    let bl = gaussian(&GrayF::from_u8(w, h, g), (m / 150.0).max(1.0));
    let at = |x: f64, y: f64| bl.d[(y as usize).min(h - 1) * w + (x as usize).min(w - 1)] as f64;
    let c = (m / 20.0).max(2.0) as usize;
    let mut bg = vec![];
    for (x0, y0) in [(0, 0), (w - c, 0), (0, h - c), (w - c, h - c)] {
        for y in y0..y0 + c {
            for x in x0..x0 + c {
                bg.push(bl.d[y * w + x] as f64);
            }
        }
    }
    let (cx0, cy0) = (w as f64 / 2.0, h as f64 / 2.0);
    let mut sky = vec![];
    for y in (cy0 - 0.2 * m) as usize..(cy0 + 0.2 * m) as usize {
        for x in (cx0 - 0.2 * m) as usize..(cx0 + 0.2 * m) as usize {
            sky.push(bl.d[y * w + x] as f64);
        }
    }
    let (b, s) = (percentile(&bg, 50.0), percentile(&sky, 50.0));
    if s - b < 8.0 {
        return None;
    }
    let thr = b + 0.1 * (s - b);
    let mut pts = vec![];
    for k in 0..720 {
        let ang = k as f64 / 720.0 * std::f64::consts::TAU;
        let (dc, ds) = (ang.cos(), ang.sin());
        // largest radius still in the frame
        let tx = if dc.abs() > 1e-9 { ((if dc > 0.0 { w as f64 - 1.0 } else { 0.0 }) - cx0) / dc } else { f64::INFINITY };
        let ty = if ds.abs() > 1e-9 { ((if ds > 0.0 { h as f64 - 1.0 } else { 0.0 }) - cy0) / ds } else { f64::INFINITY };
        let rmax = tx.min(ty);
        if at(cx0 + rmax * dc, cy0 + rmax * ds) > thr {
            continue; // lit at the frame edge: the circle is cut off here
        }
        let mut r = rmax;
        while r > 0.2 * m && at(cx0 + r * dc, cy0 + r * ds) <= thr {
            r -= 1.0;
        }
        if r > 0.2 * m {
            pts.push((cx0 + r * dc, cy0 + r * ds));
        }
    }
    if pts.len() < 180 {
        return None;
    }
    let kasa = |p: &[(f64, f64)]| -> Option<(f64, f64, f64)> {
        let a: Vec<Vec<f64>> = p.iter().map(|q| vec![2.0 * q.0, 2.0 * q.1, 1.0]).collect();
        let bb: Vec<f64> = p.iter().map(|q| q.0 * q.0 + q.1 * q.1).collect();
        let x = lm::lstsq(a, bb)?;
        Some((x[0], x[1], (x[2] + x[0] * x[0] + x[1] * x[1]).sqrt()))
    };
    let mut c = kasa(&pts)?;
    for _ in 0..4 {
        let d: Vec<f64> = pts.iter().map(|p| (p.0 - c.0).hypot(p.1 - c.1) - c.2).collect();
        let mad = percentile(&d.iter().map(|v| v.abs()).collect::<Vec<_>>(), 50.0);
        pts = pts.iter().zip(&d).filter(|(_, v)| v.abs() < 3.0 * mad + 1.0).map(|(p, _)| *p).collect();
        if pts.len() < 180 {
            return None;
        }
        c = kasa(&pts)?;
    }
    let rms = (pts.iter().map(|p| ((p.0 - c.0).hypot(p.1 - c.1) - c.2).powi(2)).sum::<f64>() / pts.len() as f64).sqrt();
    let ok = rms < 0.02 * c.2 && c.2 > 0.3 * m && c.2 < 0.75 * w.max(h) as f64 && c.0 > 0.0 && c.1 > 0.0 && c.0 < w as f64 && c.1 < h as f64;
    ok.then_some(c)
}

/// Declinations of the two-pole circles: every 10 deg from -80 (about the visible end) to +80 (about the far end).
fn decs() -> impl Iterator<Item = f64> {
    (0..17).map(|i| -80.0 + 10.0 * i as f64)
}

fn colour(d: f64) -> [u8; 3] {
    if d < -1e-9 {
        AMBER
    } else if d > 1e-9 {
        BLUE
    } else {
        WHITE
    }
}

/// Circles of fixed declination on the input frame: about the visible end in amber, about the far end in blue.
pub fn circles_input(img: &mut image::RgbImage, cam: &Cam, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    for d in decs() {
        let pts: Vec<_> = sky.circle(d).into_iter().map(|v| cam.pix(v, sky.lim)).collect();
        polyline(img, w, h, 3, &pts, &colour(d), lw, w as f64 / 2.0);
    }
}

/// The same circles on the 360 frame.
pub fn circles_pano(img: &mut image::RgbImage, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    for d in decs() {
        let pts: Vec<_> = sky.circle(d).into_iter().map(|v| Some(sky.pano_pix(v, w, h))).collect();
        polyline(img, w, h, 3, &pts, &colour(d), lw, w as f64 / 2.0);
    }
}

/// The same circles in the declination layout: straight rows.
pub fn circles_cel(img: &mut image::RgbImage, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    for d in decs().filter(|d| *d <= sky.dec_top) {
        let y = sky.cel_row(d, h).clamp(lw / 2.0, h as f64 - lw / 2.0);
        polyline(img, w, h, 3, &[Some((0.0, y)), Some((w as f64 - 1.0, y))], &colour(d), lw, f64::INFINITY);
    }
}

fn deg(x: f64, dp: usize) -> String {
    format!("{}°", num(x, dp))
}

fn lat_text(x: f64, sign_known: bool) -> String {
    if !sign_known {
        return format!("{} (north or south not known)", deg(x.abs(), 3));
    }
    format!("{} {}", deg(x.abs(), 3), if x < 0.0 { "S" } else { "N" })
}

/// Results section "Both ends of the axis".
pub fn section(a: &Analysis) -> Option<Section> {
    let tp = a.two_pole.as_ref()?;
    let (t, d) = (|s: String| (s, Src::Text), |s: String| (s, Src::Derived));
    let fish = matches!(a.cam, Cam::Fisheye(_));
    let end_row = |e: &End| -> (String, Spans) {
        let mut v = vec![d(format!("({}, {}) px", num(e.pixel.0, 1), num(e.pixel.1, 1))), t(", ".into()), d(deg(e.angle_deg, 3)), t(if fish { " from the lens axis".into() } else { " from the zenith".into() })];
        if fish {
            if e.in_view {
                v.push(t(", in view".into()));
            } else if e.outside_deg > 0.0 {
                v.push(t(", outside the field by ".into()));
                v.push(d(deg(e.outside_deg, 2)));
            } else {
                v.push(t(", outside the frame".into()));
            }
        }
        (capital(&e.name), v)
    };
    let mut rows = vec![end_row(&tp.ends[0]), end_row(&tp.ends[1])];
    let mut blocks = vec![];
    let mut details = vec![];
    if !tp.active {
        if let Some(r) = &tp.off_reason {
            rows.push(("Two-pole mode".into(), vec![t(format!("off: {r}"))]));
        }
        details.push(Block::Rows(rows));
        return Some(Section {
            title: "Both ends of the axis".into(),
            what: if tp.off_reason.is_some() {
                "One axis has two ends. Only the visible end is used here.".into()
            } else {
                "One axis has two ends. Here the far end is out of reach of the frame, so only the visible end is used.".into()
            },
            blocks: vec![Block::Sentence(vec![t(format!("The far end is {} from the lens axis.", deg(tp.ends[1].angle_deg, 1)))])],
            details,
        });
    }
    blocks.push(Block::Rows(rows));
    if let Some(s) = &tp.split {
        let (n0, n1) = (&tp.ends[0].name, &tp.ends[1].name);
        let (a0, a1) = (deg(s.angle_deg[0], 3), deg(s.angle_deg[1], 3));
        let mut f = vec![vec![t("each end fitted from its own half of the sky, lens held:".into())]];
        if tp.sign_known {
            for (i, n, a) in [(0, n0, &a0), (1, n1, &a1)] {
                let rule = if n.starts_with("south") { format!("−(90° − {a})") } else { format!("90° − {a}") };
                f.push(vec![t(format!("latitude from the {n} = {rule} = ")), d(lat_text(s.lat_deg[i], true))]);
            }
            f.push(vec![t("mean = ".into()), d(lat_text(s.mean_deg, true)), t(", difference ".into()), d(deg(s.diff_deg.abs(), 3))]);
        } else {
            f.push(vec![t(format!("height of the {n0} above the lens horizon, from the {n0}: 90° − {a0} = ")), d(deg(s.lat_deg[0], 3))]);
            f.push(vec![t(format!("the same, from the {n1}: {a1} − 90° = ")), d(deg(s.lat_deg[1], 3))]);
            f.push(vec![t("mean = ".into()), d(deg(s.mean_deg, 3)), t(", difference ".into()), d(deg(s.diff_deg.abs(), 3)), t(", latitude ".into()), d(lat_text(s.mean_deg, false))]);
        }
        f.push(vec![t("sum of the two angles from the lens axis = ".into()), d(a0), t(" + ".into()), d(a1), t(" = ".into()), d(deg(s.sum_deg, 3))]);
        blocks.push(Block::Formula(f));
        blocks.push(Block::Sentence(vec![t(
            "One axis has two opposite ends, so their angles from the lens axis add to 180° for any camera direction. A sum away from 180° (the same number as the difference of the two latitudes) shows that the two halves of the sky do not agree on one axis under the lens rule used.".into(),
        )]));
        details.push(Block::Rows(vec![("Points in each half".into(), vec![d(format!("{} / {}", num(s.points[0] as f64, 0), num(s.points[1] as f64, 0)))])]));
    }
    if tp.equator {
        blocks.push(Block::Sentence(vec![d("Equator: both poles on the horizon.".into())]));
    }
    if fish {
        blocks.push(Block::Sentence(vec![t(
            "Camera tilt toward the north or south pole: not separable from the latitude by the star motion. A tilt of t toward one pole moves the lens axis t along the pole line, and both ends then give a latitude t off, by the same amount.".into(),
        )]));
    }
    blocks.push(Block::Sentence(vec![
        t("Circles: about the ".into()),
        t(format!("{} in amber", tp.ends[0].name)),
        t(", about the ".into()),
        t(format!("{} in blue", tp.ends[1].name)),
        t(", the celestial equator in white. The declination layout runs from the ".into()),
        t(format!("{} (bottom, -90°) to the {} (top, +90°).", tp.ends[0].name, tp.ends[1].name)),
    ]));
    Some(Section {
        title: "Both ends of the axis".into(),
        what: "One axis has two ends. Near the equator both poles are near the horizon, on opposite sides, and a fisheye pointed up sees both.".into(),
        blocks,
        details,
    })
}

fn capital(s: &str) -> String {
    let mut c = s.chars();
    c.next().map_or(String::new(), |f| f.to_uppercase().collect::<String>() + c.as_str())
}

/// Unit vector at angle `th` from the lens axis in the direction of azimuth `ph` of the camera frame.
pub fn dir(th: f64, ph: f64) -> V3 {
    [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()]
}

/// South celestial pole in the frame of a camera at latitude `lat` (deg, south negative), lens axis tilted by `tilt`
/// deg from the zenith toward the north pole; `ph` the azimuth of the north pole in the image.
pub fn scp_in_camera(lat: f64, tilt: f64, ph: f64) -> V3 {
    // north pole altitude = lat; with the lens axis tilted toward it by `tilt`, its angle from the lens axis is 90 - lat - tilt
    scale(dir((90.0 - lat - tilt).to_radians(), ph), -1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{angle, rotate, Fisheye};
    use crate::imgproc::line;
    use crate::sky::LatEstimate;
    use crate::track::{self, Detect};
    use std::f64::consts::PI;

    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut st = seed;
        move || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Stars above the lens horizon (up to `max_th` from the lens axis), 20 deg or more from both poles.
    fn stars(scp: V3, n: usize, max_th: f64, seed: u64) -> Vec<V3> {
        let mut rnd = rng(seed);
        std::iter::repeat_with(|| {
            let z = rnd();
            let ph = rnd() * 2.0 * PI;
            normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z])
        })
        .filter(|v| angle(*v, [0.0, 0.0, 1.0]) < max_th && angle(*v, scp) > 20f64.to_radians() && angle(*v, scp) < 160f64.to_radians())
        .take(n)
        .collect()
    }

    /// Fisheye video at latitude `lat` (deg, south negative), lens axis tilted `tilt` deg from the zenith toward the
    /// north pole. `render`: draw 600 frames and find the heads; else the exact pixel pairs of the star motion.
    /// Returns the latitude from the stars, the sense of rotation and the two-pole report.
    fn video(lat: f64, tilt: f64, render: bool) -> (f64, Option<bool>, TwoPole) {
        let (w, h) = (512usize, 512usize);
        let truth = Fisheye { cx: 257.0, cy: 254.0, k: 240.0 / (PI / 2.0), model: Lens::Equidistant };
        let scp = scp_in_camera(lat, tilt, 0.4);
        let st = stars(scp, 150, 87f64.to_radians(), 4242);
        let rate = 0.05;
        // the sky turns by a positive angle about the south celestial pole
        let at = |v: V3, t: usize| truth.pix(rotate(v, scp, rate * t as f64));
        let p = if render {
            let mut frames = vec![];
            for t in 0..600 {
                let mut acc = vec![0u8; w * h];
                for v in &st {
                    let (x, y, th) = at(*v, t);
                    if th > 88f64.to_radians() {
                        continue;
                    }
                    for py in (y as i64 - 3).max(0)..(y as i64 + 4).min(h as i64) {
                        for px in (x as i64 - 3).max(0)..(x as i64 + 4).min(w as i64) {
                            let r2 = (px as f64 - x).powi(2) + (py as f64 - y).powi(2);
                            let i = py as usize * w + px as usize;
                            acc[i] = acc[i].max((220.0 * (-r2 / 2.0).exp()) as u8);
                        }
                    }
                }
                frames.push(acc);
            }
            let d = Detect::new(1024.0, 1);
            let hs: Vec<_> = frames.windows(2).map(|f| track::heads(&f[0], &f[1], w, h, &d)).collect();
            track::pairs(&hs, &d)
        } else {
            let lim = 88f64.to_radians();
            st.iter().flat_map(|v| (0..120).map(move |t| (at(*v, t), at(*v, t + 1)))).filter(|(a, b)| a.2 < lim && b.2 < lim).map(|(a, b)| [a.0, a.1, b.0, b.1]).collect()
        };
        let m = Model::Fisheye(Lens::Equidistant);
        let f = track::fit(&p, w, h, m).unwrap();
        let sky = Sky::new(&f.cam, f.s, Some(f.a), None, None, None, 90f64.to_radians());
        let est = LatEstimate::new(f.s, sky.south, &[], String::new());
        let mut tp = ends(&f.cam, &sky, w, h, true, est.deg);
        tp.split = split_track(&p, m, &f.q, sky.pole, sky.south);
        (est.deg, sky.south, tp)
    }

    /// The stars give latitude + tilt: a tilt along the pole line moves the reading by the tilt.
    fn check(lat: f64, tilt: f64, render: bool) {
        let (got, south, tp) = video(lat, tilt, render);
        let want = lat + tilt;
        // rendered heads carry a detection bias of about 0.5 deg here; the exact pairs carry none
        let tol = if render { 0.75 } else { 0.02 };
        assert!((got - want).abs() < tol, "lat {lat} tilt {tilt}: got {got}, want {want}");
        if want.abs() > 1.0 {
            assert_eq!(south, Some(want < 0.0));
            assert_eq!(tp.ends[0].name, if want < 0.0 { "south pole" } else { "north pole" });
        }
        assert!(tp.active, "two-pole mode off: {tp:?}");
        assert!((tp.ends[0].angle_deg + tp.ends[1].angle_deg - 180.0).abs() < 1e-9);
        assert!((tp.ends[1].angle_deg - 90.0 - want.abs()).abs() < tol);
        let s = tp.split.as_ref().expect("split fit");
        assert!((s.sum_deg - 180.0).abs() < tol, "sum {}", s.sum_deg);
        assert!((s.mean_deg - want).abs() < tol, "split mean {} want {want}", s.mean_deg);
        if !render {
            assert_eq!(tp.equator, want.abs() < EQUATOR_DEG);
        }
    }

    #[test]
    fn equator_exact_pairs() {
        for (lat, tilt) in [(0.0, 0.0), (5.0, 0.0), (-5.0, 0.0), (0.0, 2.0), (-5.0, 2.0)] {
            check(lat, tilt, false);
        }
    }

    #[test]
    fn equator_video_latitude_0() {
        check(0.0, 0.0, true);
    }

    #[test]
    fn equator_video_5_north() {
        check(5.0, 0.0, true);
    }

    #[test]
    fn equator_video_5_south() {
        check(-5.0, 0.0, true);
    }

    #[test]
    fn equator_video_tilt_2_toward_north() {
        check(0.0, 2.0, true);
    }

    /// Stacked photo: equisolid fisheye, image circle at 90 deg on a faint sky disk, trails over 2 rad.
    fn photo(lat: f64, tilt: f64) -> (crate::photo::PhotoFit, TwoPole) {
        let (w, h) = (900usize, 800usize);
        let truth = Fisheye { cx: 455.0, cy: 398.0, k: 380.0 / Lens::Equisolid.fwd(PI / 2.0), model: Lens::Equisolid };
        let scp = scp_in_camera(lat, tilt, 0.1);
        let mut img = vec![0u8; w * h];
        for y in 0..h {
            for x in 0..w {
                if (x as f64 - truth.cx).hypot(y as f64 - truth.cy) < 380.0 {
                    img[y * w + x] = 30;
                }
            }
        }
        let mut rnd = rng(99);
        for _ in 0..700 {
            let z = rnd() * 2.0 - 1.0;
            let ph = rnd() * 2.0 * PI;
            let v = normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]);
            let pts: Vec<_> = (0..200).map(|t| truth.pix(rotate(v, scp, 0.01 * t as f64))).collect();
            for p in pts.windows(2) {
                if p[0].2 < PI / 2.0 && p[1].2 < PI / 2.0 {
                    line(&mut img, w, h, 1, (p[0].0, p[0].1), (p[1].0, p[1].1), &[200], 1.5);
                }
            }
        }
        let (fits, best) = crate::photo::fit(&img, w, h, false, None, None, Some(Lens::Equisolid)).unwrap();
        let f = fits.into_iter().nth(best).unwrap();
        let c = f.circle.expect("image circle");
        assert!((c.0 - truth.cx).abs() < 3.0 && (c.1 - truth.cy).abs() < 3.0 && (c.2 - 380.0).abs() < 4.0, "circle {c:?}");
        let sky = Sky::new(&f.cam, f.s, None, None, 90f64.to_radians());
        let est = LatEstimate::new(f.s, None, &[], String::new());
        let mut tp = ends(&f.cam, &sky, w, h, true, est.deg);
        tp.split = split_photo(&f, sky.pole, None);
        (f, tp)
    }

    fn check_photo(lat: f64, tilt: f64) {
        let (f, tp) = photo(lat, tilt);
        let want = (lat + tilt).abs();
        let pole = if f.s[2] >= 0.0 { f.s } else { scale(f.s, -1.0) };
        let th = angle(pole, [0.0, 0.0, 1.0]).to_degrees();
        // no false pole in the middle of the frame: the axis lies along the horizon
        assert!(th > 80.0, "pole {th} deg from the lens axis");
        assert!((90.0 - th - want).abs() < 0.2, "lat {lat} tilt {tilt}: pole angle {th}, want |lat| {want}");
        assert!(tp.active);
        let s = tp.split.as_ref().expect("split fit");
        // each half alone pushes its end about 0.35 deg outward on these drawn trails
        assert!((s.sum_deg - 180.0).abs() < 1.0, "sum {}", s.sum_deg);
        assert!((s.mean_deg.abs() - want).abs() < 0.2, "split mean {} want {want}", s.mean_deg);
    }

    #[test]
    fn equator_photos() {
        check_photo(0.0, 0.0);
        check_photo(5.0, 0.0);
        check_photo(-5.0, 0.0);
        check_photo(0.0, 2.0);
    }
}
