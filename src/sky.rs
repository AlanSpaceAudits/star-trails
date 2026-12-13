//! Orientation of the sky in the camera frame (visible pole, zenith, north, east) and the two reprojections:
//! the 360 frame (azimuth across, altitude up) and the declination layout (hour angle across, declination up).

use crate::camera::{add, angle, cross, dot, normalize, scale, sub, Cam, V3};
use crate::imgproc::{polyline, remap};
use serde::Serialize;
use std::f64::consts::{PI, TAU};

#[derive(Clone, Debug, Serialize)]
pub struct Sky {
    /// Visible pole (the end of the axis in front of the lens, or above the horizon).
    pub pole: V3,
    /// True when the visible pole is the south celestial pole; None when the sense of rotation is not known.
    pub south: Option<bool>,
    pub zenith: V3,
    pub north: V3,
    pub east: V3,
    pub e1: V3,
    pub e2: V3,
    /// Where the zenith comes from.
    pub zenith_from: String,
    /// Latitude in degrees: measured (equirect) or given (fisheye).
    pub lat_deg: Option<f64>,
    pub lat_measured: bool,
    /// Edge of the covered sky, radians from the lens axis (pi for a 360 frame).
    pub lim: f64,
    /// Declination at the top of the declination layout, degrees.
    pub dec_top: f64,
    /// Altitude of the visible pole above the horizon, degrees.
    pub pole_alt_deg: f64,
}

impl Sky {
    /// `s` the fitted axis, `turn` the fitted turn (its sign gives which pole is which; None for a photo),
    /// `lat` the user latitude (fisheye zenith), `stated` the pole the user names (true: south), `lim` the edge of the
    /// covered sky. The pole is named from the sense of rotation or from `stated`, never from the sign of `lat`.
    pub fn new(cam: &Cam, s: V3, turn: Option<f64>, lat: Option<f64>, stated: Option<bool>, lim: f64) -> Sky {
        let o = [0.0, 0.0, 1.0];
        let pole = if s[2] >= 0.0 { s } else { scale(s, -1.0) };
        // The sky turns about the axis that points to the south celestial pole by a positive angle (right-handed frame).
        let south = turn.map(|a| dot(scale(s, a.signum()), pole) > 0.0).or(stated);
        let equirect = cam.level();
        let (zenith, zenith_from, lat_deg, lat_measured) = if equirect {
            let alt = pole[2].clamp(-1.0, 1.0).asin().to_degrees();
            let l = match south {
                Some(true) => Some(-alt),
                Some(false) => Some(alt),
                None => None,
            };
            (o, "the up direction of the 360 frame".to_string(), l.or(Some(alt)), true)
        } else if let Some(l) = lat {
            let n = sub(o, scale(pole, dot(o, pole)));
            let nn = dot(n, n).sqrt();
            let n = if nn > 1e-9 { scale(n, 1.0 / nn) } else { perp(pole) };
            let cz = (90.0 - l.abs()).to_radians();
            (normalize(add(scale(pole, cz.cos()), scale(n, cz.sin()))), format!("the latitude given ({:.2}° {}): {:.2}° from the pole toward the lens axis", l.abs(), if l < 0.0 { "S" } else { "N" }, 90.0 - l.abs()), Some(l), false)
        } else {
            (o, "the lens axis: camera pointed straight up, latitude from the stars".to_string(), None, false)
        };
        let so = sub(pole, scale(zenith, dot(pole, zenith)));
        let so = if dot(so, so).sqrt() > 1e-9 { normalize(so) } else { perp(zenith) };
        let north = if south == Some(true) { scale(so, -1.0) } else { so };
        let east = cross(north, zenith);
        let e1 = sub(zenith, scale(pole, dot(zenith, pole)));
        let e1 = if dot(e1, e1).sqrt() > 1e-9 { normalize(e1) } else { perp(pole) };
        let e2 = cross(pole, e1);
        let pole_axis = angle(pole, o);
        let top = if equirect { 90.0 } else { (((pole_axis + lim).min(PI)).to_degrees() - 90.0).div_euclid(10.0) * 10.0 + 10.0 };
        Sky {
            pole,
            south,
            zenith,
            north,
            east,
            e1,
            e2,
            zenith_from,
            lat_deg,
            lat_measured,
            lim,
            dec_top: top.min(90.0),
            pole_alt_deg: dot(pole, zenith).clamp(-1.0, 1.0).asin().to_degrees(),
        }
    }

    pub fn pano_v(&self, az: f64, alt: f64) -> V3 {
        add(scale(add(scale(self.north, az.cos()), scale(self.east, az.sin())), alt.cos()), scale(self.zenith, alt.sin()))
    }

    /// Direction at hour angle h and declination dec (radians), with the visible pole at dec = -90 deg.
    pub fn cel_v(&self, h: f64, dec: f64) -> V3 {
        let p = dec + PI / 2.0;
        add(scale(self.pole, p.cos()), scale(add(scale(self.e1, h.cos()), scale(self.e2, h.sin())), p.sin()))
    }

    /// Hour angle (radians, meridian 0) and declination (radians, visible pole -90 deg) of a direction.
    pub fn hour_dec(&self, v: V3) -> (f64, f64) {
        (dot(v, self.e2).atan2(dot(v, self.e1)), angle(v, self.pole) - PI / 2.0)
    }

    /// Source pixel for an output pixel of the 360 frame.
    pub fn pano_src(&self, cam: &Cam, x: usize, y: usize, w: usize, h: usize) -> Option<(f64, f64)> {
        let az = (x as f64 + 0.5) / w as f64 * TAU;
        let alt = PI / 2.0 - (y as f64 + 0.5) / h as f64 * PI;
        cam.pix(self.pano_v(az, alt), self.lim)
    }

    /// Source pixel for an output pixel of the declination layout.
    pub fn cel_src(&self, cam: &Cam, x: usize, y: usize, w: usize, h: usize) -> Option<(f64, f64)> {
        let span = (self.dec_top + 90.0).to_radians();
        let dec = self.dec_top.to_radians() - (y as f64 + 0.5) / h as f64 * span;
        let hh = (x as f64 + 0.5) / w as f64 * TAU - PI;
        cam.pix(self.cel_v(hh, dec), self.lim)
    }

    /// Row of the declination layout for a declination in degrees.
    pub fn cel_row(&self, dec_deg: f64, h: usize) -> f64 {
        (self.dec_top - dec_deg) / (self.dec_top + 90.0) * h as f64 - 0.5
    }

    /// Pixel of a direction in the 360 frame.
    pub fn pano_pix(&self, v: V3, w: usize, h: usize) -> (f64, f64) {
        let az = dot(v, self.east).atan2(dot(v, self.north)).rem_euclid(TAU);
        let alt = dot(v, self.zenith).clamp(-1.0, 1.0).asin();
        (az / TAU * w as f64 - 0.5, (PI / 2.0 - alt) / PI * h as f64 - 0.5)
    }

    /// Declinations of the drawn circles: every 10 deg from -80 to the top of the layout.
    pub fn circle_decs(&self) -> Vec<f64> {
        (0..).map(|i| -80.0 + 10.0 * i as f64).take_while(|d| *d <= self.dec_top + 1e-9).collect()
    }

    /// Points of one circle of fixed declination, 721 steps of hour angle.
    pub fn circle(&self, dec_deg: f64) -> Vec<V3> {
        (0..721).map(|i| self.cel_v(-PI + TAU * i as f64 / 720.0, dec_deg.to_radians())).collect()
    }
}

/// Latitude magnitude in degrees from the rotation axis, for a fisheye pointed straight up (lens axis = zenith) or a
/// level 360 frame: the altitude of the pole, which is 90 deg minus the pole angle from the lens axis.
pub fn lat_from_axis(s: V3) -> f64 {
    s[2].abs().clamp(0.0, 1.0).asin().to_degrees()
}

/// Latitude measured from the footage, with the spread of a bootstrap.
#[derive(Clone, Debug, Serialize)]
pub struct LatEstimate {
    /// Signed latitude in degrees (south negative); the magnitude when the sign is not known.
    pub deg: f64,
    /// True when the sense of rotation gives north or south.
    pub sign_known: bool,
    /// Standard deviation and 2.5 / 97.5 percentiles of the latitude magnitude over the resamples, degrees.
    pub sd_deg: f64,
    pub lo_deg: f64,
    pub hi_deg: f64,
    pub resamples: usize,
    pub method: String,
}

impl LatEstimate {
    pub fn new(s: V3, south: Option<bool>, boot: &[V3], method: String) -> LatEstimate {
        let m = lat_from_axis(s);
        let v: Vec<f64> = boot.iter().map(|&b| lat_from_axis(b)).collect();
        let mean = v.iter().sum::<f64>() / v.len().max(1) as f64;
        let sd = if v.len() > 1 { (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt() } else { f64::NAN };
        LatEstimate {
            deg: if south == Some(true) { -m } else { m },
            sign_known: south.is_some(),
            sd_deg: sd,
            lo_deg: crate::imgproc::percentile(&v, 2.5),
            hi_deg: crate::imgproc::percentile(&v, 97.5),
            resamples: v.len(),
            method,
        }
    }
}

/// Kilometres per degree of latitude used in the reports.
pub const KM_PER_DEG: f64 = 111.2;

fn perp(a: V3) -> V3 {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    normalize(cross(a, t))
}

pub const AMBER: [u8; 3] = [255, 184, 28];

/// RGB image of the 360 frame or of the declination layout.
pub fn render(src: &image::RgbImage, cam: &Cam, sky: &Sky, w: usize, h: usize, cel: bool) -> image::RgbImage {
    let (sw, sh) = (src.width() as usize, src.height() as usize);
    let d = remap(src.as_raw(), sw, sh, 3, w, h, |x, y| if cel { sky.cel_src(cam, x, y, w, h) } else { sky.pano_src(cam, x, y, w, h) });
    image::RgbImage::from_raw(w as u32, h as u32, d).unwrap()
}

/// Dims what lies below the horizon of `sky.zenith` in a 360 frame or a declination layout of size w x h (to 30 %),
/// so the trails read clearly against the ground.
pub fn dim_ground(img: &mut image::RgbImage, sky: &Sky, cel: bool) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    for y in 0..h {
        for x in 0..w {
            let v = if cel {
                let span = (sky.dec_top + 90.0).to_radians();
                let dec = sky.dec_top.to_radians() - (y as f64 + 0.5) / h as f64 * span;
                sky.cel_v((x as f64 + 0.5) / w as f64 * TAU - PI, dec)
            } else {
                let az = (x as f64 + 0.5) / w as f64 * TAU;
                let alt = PI / 2.0 - (y as f64 + 0.5) / h as f64 * PI;
                sky.pano_v(az, alt)
            };
            if dot(v, sky.zenith) < 0.0 {
                let p = img.get_pixel_mut(x as u32, y as u32);
                p.0 = p.0.map(|c| (c as f64 * 0.3) as u8);
            }
        }
    }
}

/// Line width for overlays, from the image size.
pub fn line_w(w: usize) -> f64 {
    (w as f64 / 800.0).max(1.5)
}

/// Circles of fixed declination drawn on the input frame.
pub fn circles_input(img: &mut image::RgbImage, cam: &Cam, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    for d in sky.circle_decs() {
        let pts: Vec<_> = sky.circle(d).into_iter().map(|v| cam.pix(v, sky.lim)).collect();
        polyline(img, w, h, 3, &pts, &AMBER, lw, w as f64 / 2.0);
    }
}

/// Circles of fixed declination drawn on the 360 frame.
pub fn circles_pano(img: &mut image::RgbImage, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    for d in sky.circle_decs() {
        let pts: Vec<_> = sky.circle(d).into_iter().map(|v| Some(sky.pano_pix(v, w, h))).collect();
        polyline(img, w, h, 3, &pts, &AMBER, lw, w as f64 / 2.0);
    }
}

/// Declination as an astronomer writes it, for a layout row: the layout counts from the visible pole (-90),
/// so a northern visible pole gives +90 at the pole row and a southern one -90. Unknown sense: the size only.
pub fn real_dec_label(sky: &Sky, d: f64) -> String {
    let v = match sky.south { Some(false) => -d, Some(true) => d, None => d.abs() };
    if v.abs() < 1e-9 { "0°".into() } else if sky.south.is_some() { format!("{v:+.0}°") } else { format!("{v:.0}°") }
}

/// Circles of fixed declination in the declination layout: straight rows, each labelled with its declination;
/// the celestial equator (0) is drawn wider and the visible pole row is labelled at the bottom edge.
pub fn circles_cel(img: &mut image::RgbImage, sky: &Sky) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    let s = ((w as f64 / 900.0).round() as u32).max(2);
    for d in sky.circle_decs() {
        let y = sky.cel_row(d, h).max(lw / 2.0);
        let wid = if d.abs() < 1e-9 { 2.5 * lw } else { lw };
        polyline(img, w, h, 3, &[Some((0.0, y)), Some((w as f64 - 1.0, y))], &AMBER, wid, f64::INFINITY);
        let ty = if y < 8.0 * s as f64 { y + 3.0 } else { y - 6.0 * s as f64 };
        crate::rings::label(img, 6.0, ty, &real_dec_label(sky, d), s, AMBER);
    }
    crate::rings::label(img, 6.0, h as f64 - 7.0 * s as f64, &real_dec_label(sky, -90.0), s, AMBER);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn real_dec_labels_follow_the_visible_pole() {
        let cam = Cam::Equirect(Equirect { w: 2000, h: 1000 });
        let alt = 40f64.to_radians();
        let mut sky = Sky::new(&cam, crate::camera::scale([alt.cos(), 0.0, alt.sin()], -1.0), Some(0.01), None, None, std::f64::consts::PI);
        sky.south = Some(false);
        assert_eq!(real_dec_label(&sky, -90.0), "+90°");
        assert_eq!(real_dec_label(&sky, -40.0), "+40°");
        assert_eq!(real_dec_label(&sky, 0.0), "0°");
        assert_eq!(real_dec_label(&sky, 20.0), "-20°");
        sky.south = Some(true);
        assert_eq!(real_dec_label(&sky, -90.0), "-90°");
        assert_eq!(real_dec_label(&sky, 20.0), "+20°");
        sky.south = None;
        assert_eq!(real_dec_label(&sky, -50.0), "50°");
    }

    #[test]
    fn layout_convention_pole_bottom_zenith_at_latitude() {
        // a level 360 frame (zenith up); a northern sky at 38.74 deg and a southern sky at 29.26 deg
        let cam = Cam::Equirect(Equirect { w: 2000, h: 1000 });
        for (lat, turn) in [(38.74f64, 0.01f64), (-29.26, -0.01)] {
            let alt = lat.abs().to_radians();
            let s = [alt.cos(), 0.0, alt.sin()];
            // the sense of rotation names the pole: a positive turn about the axis to the south pole
            let s = if lat < 0.0 { s } else { crate::camera::scale(s, -1.0) };
            let sky = Sky::new(&cam, s, Some(turn.abs()), None, None, std::f64::consts::PI);
            assert_eq!(sky.south, Some(lat < 0.0), "{lat}");
            let (_, dpole) = sky.hour_dec(sky.pole);
            let (_, dzen) = sky.hour_dec([0.0, 0.0, 1.0]);
            // the visible pole is the bottom row of the layout (dec -90); the zenith lies |latitude| from the far side
            assert!((dpole.to_degrees() + 90.0).abs() < 1e-5 && (sky.cel_row(-90.0, 800) - 799.5).abs() < 1e-9, "{}", dpole.to_degrees());
            assert!((dzen.to_degrees() + lat.abs()).abs() < 1e-6, "{lat}: zenith at {}", dzen.to_degrees());
        }
    }
    use crate::camera::{axis, Equirect, Fisheye};

    #[test]
    fn layouts_are_consistent() {
        let cam = Cam::Fisheye(Fisheye { cx: 538.96, cy: 524.22, k: 343.31, model: crate::camera::Lens::Equidistant });
        let s = axis(-2.14964655943821, 7.229223428599379);
        let sky = Sky::new(&cam, s, Some(-0.0103), Some(-29.26), None, 512.0 / 343.31);
        assert_eq!(sky.south, Some(true));
        assert_eq!(sky.dec_top, 60.0);
        assert!((sky.pole_alt_deg - 29.26).abs() < 1e-9);
        let v = sky.cel_v(0.4, -0.3);
        let (h, d) = sky.hour_dec(v);
        assert!((h - 0.4).abs() < 1e-12 && (d + 0.3).abs() < 1e-12);
        // the meridian points up from the pole toward the zenith, and north is opposite the south pole
        assert!(dot(sky.north, sky.pole) < 0.0);
        assert!(dot(sky.e1, sky.zenith) > 0.0);
    }

    #[test]
    fn equirect_latitude() {
        let cam = Cam::Equirect(Equirect { w: 2000, h: 1000 });
        let lat: f64 = 35.0;
        // north celestial pole at altitude 35 deg in the direction of azimuth 0
        let ncp = [lat.to_radians().cos(), 0.0, lat.to_radians().sin()];
        // sky turns about the south pole by a positive angle: axis -ncp with a > 0 equals ncp with a < 0
        let sky = Sky::new(&cam, ncp, Some(-0.01), None, None, PI);
        assert_eq!(sky.south, Some(false));
        assert!((sky.lat_deg.unwrap() - 35.0).abs() < 1e-9);
        assert!((dot(sky.north, [1.0, 0.0, 0.0]) - 1.0).abs() < 1e-9);
    }
}
