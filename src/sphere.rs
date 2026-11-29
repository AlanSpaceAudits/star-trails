//! Sky sphere: every footage pixel painted at its direction on a unit sphere about the observer (the inverse of the
//! fitted lens: pixel -> angle from the lens axis by the lens rule -> unit vector), seen from the inside through a
//! dome (equidistant fisheye about the look direction) or a pinhole camera that looks around, or from the outside. Overlays: the rotation axis, circles of fixed declination,
//! the celestial equator and the horizon.

use crate::camera::{add, cross, dot, normalize, rotate, scale, Cam, V3};
use crate::sky::Sky;
use image::RgbImage;
use rayon::prelude::*;

/// Where the viewer looks: azimuth from north toward east and altitude above the horizon (radians), the field of view
/// across the width (radians); `outside`: the sphere seen from outside, from 3 radii away in that direction, looking
/// at its centre; `dome`: the inside view as an equidistant fisheye (angle from the look direction in proportion to
/// the distance from the middle), so the patch and the circles bend with the sphere; else a pinhole camera.
#[derive(Clone, Copy, Debug)]
pub struct Look {
    pub az: f64,
    pub alt: f64,
    pub fov: f64,
    pub outside: bool,
    pub dome: bool,
}

impl Default for Look {
    fn default() -> Look {
        Look { az: 0.0, alt: 30f64.to_radians(), fov: 90f64.to_radians(), outside: false, dome: true }
    }
}

impl Look {
    fn dome_view(&self) -> bool {
        self.dome && !self.outside
    }
}

/// The footage on the sphere: an image, the camera that maps its pixels to directions, and the edge of the covered sky.
pub struct Scene<'a> {
    pub img: &'a RgbImage,
    pub cam: Cam,
    pub sky: &'a Sky,
    /// Software mount: the image is the frame at a turn `a` about `s` from the reference frame; the stars stay fixed.
    pub mount: Option<(V3, f64)>,
}

/// View basis in the lens frame: forward, right, up.
fn basis(sky: &Sky, l: &Look) -> (V3, V3, V3) {
    let h = add(scale(sky.north, l.az.cos()), scale(sky.east, l.az.sin()));
    let dir = normalize(add(scale(h, l.alt.cos()), scale(sky.zenith, l.alt.sin())));
    // outside: the camera sits in the look direction, 3 radii out, and looks at the centre
    let f = if l.outside { scale(dir, -1.0) } else { dir };
    // right stays level: perpendicular to the zenith and the forward direction
    let r0 = cross(f, sky.zenith);
    let r = if dot(r0, r0) > 1e-12 { normalize(r0) } else { normalize(cross(f, sky.north)) };
    let u = cross(r, f);
    (f, r, u)
}

const DIST: f64 = 3.0;

/// Direction on the sphere seen through display pixel (x, y), or None (outside view: the ray misses the sphere).
pub fn ray(sky: &Sky, l: &Look, w: usize, h: usize, x: f64, y: f64) -> Option<V3> {
    let (f, r, u) = basis(sky, l);
    if l.dome_view() {
        let fl = (w as f64 / 2.0) / (l.fov / 2.0);
        let (dx, dy) = ((x + 0.5 - w as f64 / 2.0) / fl, (h as f64 / 2.0 - y - 0.5) / fl);
        let t = dx.hypot(dy);
        if t > std::f64::consts::PI {
            return None;
        }
        let s = if t > 1e-12 { t.sin() / t } else { 1.0 };
        return Some(normalize(add(scale(f, t.cos()), add(scale(r, dx * s), scale(u, dy * s)))));
    }
    let fl = (w as f64 / 2.0) / (l.fov / 2.0).tan();
    let (dx, dy) = ((x + 0.5 - w as f64 / 2.0) / fl, (h as f64 / 2.0 - y - 0.5) / fl);
    let d = normalize(add(f, add(scale(r, dx), scale(u, dy))));
    if !l.outside {
        return Some(d);
    }
    // camera at -DIST f; nearest hit of the unit sphere
    let p = scale(f, -DIST);
    let b = dot(p, d);
    let c = dot(p, p) - 1.0;
    let disc = b * b - c;
    (disc >= 0.0).then(|| normalize(add(p, scale(d, -b - disc.sqrt()))))
}

/// Display position of a direction (or a point inside the sphere, outside view), and whether it faces the viewer.
pub fn project(sky: &Sky, l: &Look, w: usize, h: usize, v: V3) -> Option<(f32, f32, bool)> {
    let (f, r, u) = basis(sky, l);
    if l.dome_view() {
        let fl = (w as f64 / 2.0) / (l.fov / 2.0);
        let t = dot(v, f).clamp(-1.0, 1.0).acos();
        // stop short of the point behind the viewer, where the dome wraps round, and of what lies off the display
        if t > (0.97 * std::f64::consts::PI).min(l.fov / 2.0 * (w as f64).hypot(h as f64) / w as f64 * 1.1) {
            return None;
        }
        let (a, b) = (dot(v, r), dot(v, u));
        let n = a.hypot(b);
        let (a, b) = if n > 1e-12 { (a / n, b / n) } else { (0.0, 0.0) };
        return Some(((w as f64 / 2.0 + fl * t * a) as f32, (h as f64 / 2.0 - fl * t * b) as f32, true));
    }
    let fl = (w as f64 / 2.0) / (l.fov / 2.0).tan();
    let (rel, front) = if l.outside {
        let p = scale(f, -DIST);
        // a point of the sphere faces the camera when it lies on the camera side of the tangent plane
        (add(v, scale(p, -1.0)), dot(v, p) >= 1.0 || dot(v, v) < 0.99)
    } else {
        (v, true)
    };
    let z = dot(rel, f);
    if z < 1e-3 {
        return None;
    }
    Some(((w as f64 / 2.0 + fl * dot(rel, r) / z) as f32, (h as f64 / 2.0 - fl * dot(rel, u) / z) as f32, front))
}

/// Renders the scene: each display pixel takes the footage pixel of its direction (bilinear), dark where the footage
/// does not reach; the outside view shades the sphere so its shape reads.
pub fn render(s: &Scene, l: &Look, w: usize, h: usize) -> RgbImage {
    let (iw, ih) = (s.img.width() as usize, s.img.height() as usize);
    let raw = s.img.as_raw();
    let lim = s.sky.lim;
    let px: Vec<[u8; 3]> = (0..w * h)
        .into_par_iter()
        .map(|i| {
            let (x, y) = ((i % w) as f64, (i / w) as f64);
            let Some(v) = ray(s.sky, l, w, h, x, y) else { return [8, 10, 14] };
            let src = match s.mount {
                Some((ax, a)) => rotate(v, ax, a),
                None => v,
            };
            let inside = match &s.cam {
                Cam::Fisheye(_) => src[2].clamp(-1.0, 1.0).acos() <= lim,
                _ => true,
            };
            let base = if inside {
                let (sx, sy) = s.cam.pixel(src);
                bilinear(raw, iw, ih, sx, sy).unwrap_or([18, 20, 26])
            } else {
                [18, 20, 26]
            };
            if l.outside {
                // light from the viewer: the rim darker
                let (f, _, _) = basis(s.sky, l);
                let k = 0.45 + 0.55 * (-dot(v, f)).max(0.0);
                [(base[0] as f64 * k) as u8, (base[1] as f64 * k) as u8, (base[2] as f64 * k) as u8]
            } else {
                base
            }
        })
        .collect();
    RgbImage::from_raw(w as u32, h as u32, px.into_iter().flatten().collect()).unwrap()
}

fn bilinear(raw: &[u8], w: usize, h: usize, x: f64, y: f64) -> Option<[u8; 3]> {
    if !(x >= 0.0 && y >= 0.0 && x <= (w - 1) as f64 && y <= (h - 1) as f64) {
        return None;
    }
    let (x0, y0) = (x.floor() as usize, y.floor() as usize);
    let (x1, y1) = ((x0 + 1).min(w - 1), (y0 + 1).min(h - 1));
    let (fx, fy) = (x - x0 as f64, y - y0 as f64);
    let mut o = [0u8; 3];
    for (c, oc) in o.iter_mut().enumerate() {
        let p = |xx: usize, yy: usize| raw[(yy * w + xx) * 3 + c] as f64;
        let v = p(x0, y0) * (1.0 - fx) * (1.0 - fy) + p(x1, y0) * fx * (1.0 - fy) + p(x0, y1) * (1.0 - fx) * fy + p(x1, y1) * fx * fy;
        *oc = v.round().clamp(0.0, 255.0) as u8;
    }
    Some(o)
}

/// A curve of the overlay: points on the sphere (or through it, for the axis), its kind.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Axis,
    Declination,
    Equator,
    Horizon,
}

/// Overlay curves in the lens frame: the axis through both poles (extended past the sphere), circles of fixed
/// declination every 15 deg, the celestial equator, and the horizon when `horizon` is set.
pub fn curves(sky: &Sky, horizon: bool) -> Vec<(Kind, Vec<V3>)> {
    let ring = |dec: f64| -> Vec<V3> { (0..=180).map(|k| sky.cel_v((k as f64 * 2.0).to_radians(), dec.to_radians())).collect() };
    let mut out = vec![(Kind::Axis, (0..=40).map(|k| scale(sky.pole, -1.4 + 2.8 * k as f64 / 40.0)).collect())];
    for dec in (-75..=75).step_by(15) {
        out.push((if dec == 0 { Kind::Equator } else { Kind::Declination }, ring(dec as f64)));
    }
    if horizon {
        let n = sky.north;
        let e = sky.east;
        out.push((Kind::Horizon, (0..=180).map(|k| {
            let a = (k as f64 * 2.0).to_radians();
            add(scale(n, a.cos()), scale(e, a.sin()))
        }).collect()));
    }
    out
}

/// Display polylines of the overlay curves (breaks where a curve leaves the view), with whether each piece faces the viewer.
pub fn polylines(sky: &Sky, l: &Look, w: usize, h: usize, horizon: bool) -> Vec<(Kind, bool, Vec<(f32, f32)>)> {
    let mut out = vec![];
    for (k, pts) in curves(sky, horizon) {
        let mut cur: Vec<(f32, f32)> = vec![];
        let mut cur_front = true;
        for v in pts {
            match project(sky, l, w, h, v) {
                Some((x, y, front)) if (x.abs() < 4.0 * w as f32 && y.abs() < 4.0 * h as f32) => {
                    if !cur.is_empty() && front != cur_front {
                        out.push((k, cur_front, std::mem::take(&mut cur)));
                    }
                    cur_front = front;
                    cur.push((x, y));
                }
                _ => {
                    if cur.len() > 1 {
                        out.push((k, cur_front, std::mem::take(&mut cur)));
                    }
                    cur.clear();
                }
            }
        }
        if cur.len() > 1 {
            out.push((k, cur_front, cur));
        }
    }
    out
}

/// Software mount for frame `i`: the turn from the reference frame `r` that keeps the stars fixed (axis and turn per
/// frame from the fit: frame k + step is frame k turned by `a_step` about `s`).
pub fn mount_turn(s: V3, a_step: f64, step: usize, i: usize, r: usize) -> (V3, f64) {
    (s, a_step / step.max(1) as f64 * (i as f64 - r as f64))
}

/// Draws the overlay polylines on an image (for the video export): axis amber, equator white, declination grey,
/// horizon magenta; pieces behind the sphere faint.
pub fn draw(img: &mut RgbImage, lines: &[(Kind, bool, Vec<(f32, f32)>)]) {
    for (k, front, pts) in lines {
        let c = match k {
            Kind::Axis => [255, 184, 28],
            Kind::Equator => [235, 235, 235],
            Kind::Declination => [140, 150, 165],
            Kind::Horizon => [220, 60, 200],
        };
        let c = if *front { c } else { c.map(|v| v / 3) };
        let pts: Vec<Option<(f64, f64)>> = pts.iter().map(|p| Some((p.0 as f64, p.1 as f64))).collect();
        let (w, h) = (img.width() as usize, img.height() as usize);
        crate::imgproc::polyline(img, w, h, 3, &pts, &c, if *k == Kind::Axis { 3.0 } else { 1.0 }, f64::INFINITY);
    }
}

/// Look-around video of the trail stack (or the photo) on the sphere: 20 s from the inside, one turn in azimuth with the
/// altitude rising and falling, then 4 s from the outside; 1920 x 1080 at 25 fps with the overlays.
pub fn write_video(a: &crate::pipeline::Analysis, path: &std::path::Path, progress: &(dyn Fn(&str, f32) + Sync)) -> Result<(), String> {
    let (img, cam) = match &a.stack {
        Some(st) => (st.clone(), crate::pipeline::scale_cam(&a.cam, st.width() as f64 / a.w as f64, st.width() as usize, st.height() as usize)),
        None => {
            let p = a.frame_paths.get(a.view_frame).ok_or("no frame to show")?;
            (crate::imgproc::load_rgb_m(p, a.mirrored)?, a.cam)
        }
    };
    let (w, h) = (1920usize, 1080usize);
    let hz = a.horizon.as_ref().is_some_and(|z| z.good());
    let mut mp4 = crate::mount::Mp4::new(path, w, h, 25.0)?;
    let n_in = 500usize;
    let n_out = 100usize;
    let looks: Vec<Look> = (0..n_in + n_out)
        .map(|i| {
            if i < n_in {
                let t = i as f64 / n_in as f64;
                Look { az: t * std::f64::consts::TAU, alt: (45.0 - 25.0 * (t * std::f64::consts::TAU * 2.0).cos()).to_radians(), fov: 90f64.to_radians(), outside: false, dome: true }
            } else {
                let t = (i - n_in) as f64 / n_out as f64;
                Look { az: std::f64::consts::TAU * (1.0 + 0.25 * t), alt: 65f64.to_radians(), fov: 50f64.to_radians(), outside: true, dome: true }
            }
        })
        .collect();
    let scene = Scene { img: &img, cam, sky: &a.sky, mount: None };
    for (ci, chunk) in looks.chunks(8).enumerate() {
        let frames: Vec<RgbImage> = chunk
            .iter()
            .map(|l| {
                let mut im = render(&scene, l, w, h);
                draw(&mut im, &polylines(&a.sky, l, w, h, hz));
                im
            })
            .collect();
        for im in frames {
            mp4.push(&im)?;
        }
        progress("sky sphere video", (ci * 8) as f32 / looks.len() as f32);
    }
    mp4.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{angle, Fisheye, Lens};

    #[test]
    fn look_and_project_agree() {
        let cam = Cam::Fisheye(Fisheye { cx: 500.0, cy: 500.0, k: 318.3, model: Lens::Equidistant });
        let s = normalize([0.5, 0.0, 0.8]);
        let sky = Sky::new(&cam, s, Some(0.01), None, None, 1.6);
        for (outside, dome) in [(false, false), (false, true), (true, false)] {
            let l = Look { az: 0.7, alt: 0.4, fov: 1.4, outside, dome };
            let (w, h) = (640, 360);
            for (x, y) in [(10.0, 20.0), (320.0, 180.0), (600.0, 300.0)] {
                if let Some(v) = ray(&sky, &l, w, h, x, y) {
                    let (px, py, front) = project(&sky, &l, w, h, v).unwrap();
                    assert!(front && (px as f64 - x - 0.5).abs() < 0.01 && (py as f64 - y - 0.5).abs() < 0.01, "{outside} {px} {py}");
                }
            }
        }
        // straight ahead from inside is the look direction
        let l = Look { az: 0.0, alt: 90f64.to_radians() - 1e-6, fov: 1.0, outside: false, dome: true };
        let v = ray(&sky, &l, 101, 101, 50.0, 50.0).unwrap();
        assert!(angle(v, sky.zenith) < 1e-3);
    }

    #[test]
    fn pixel_paints_its_own_direction() {
        // a fisheye image with one bright pixel: looking straight at its direction shows it in the middle
        let cam = Fisheye { cx: 200.0, cy: 200.0, k: 127.3, model: Lens::Equisolid };
        let mut img = RgbImage::new(400, 400);
        let (px, py) = (260u32, 170u32);
        for dy in 0..3 {
            for dx in 0..3 {
                img.put_pixel(px + dx - 1, py + dy - 1, image::Rgb([255, 255, 255]));
            }
        }
        let c = Cam::Fisheye(cam);
        let sky = Sky::new(&c, [0.0, 0.0, 1.0], Some(0.01), None, None, 1.57);
        let v = cam.ray(px as f64, py as f64);
        let az = dot(v, sky.east).atan2(dot(v, sky.north));
        let alt = dot(v, sky.zenith).asin();
        let out = render(&Scene { img: &img, cam: c, sky: &sky, mount: None }, &Look { az, alt, fov: 0.2, outside: false, dome: false }, 41, 41);
        assert!(out.get_pixel(20, 20)[0] > 200);
        assert!(out.get_pixel(2, 2)[0] < 50);
    }
}
