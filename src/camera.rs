//! Unit vectors, the rotation about one axis, and the two camera models.

use serde::Serialize;
use std::f64::consts::{PI, TAU};

pub type V3 = [f64; 3];

pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn normalize(a: V3) -> V3 {
    scale(a, 1.0 / dot(a, a).sqrt())
}

/// Angle between two unit vectors, radians.
pub fn angle(a: V3, b: V3) -> f64 {
    dot(a, b).clamp(-1.0, 1.0).acos()
}

/// Axis s = (sin u cos w, sin u sin w, cos u).
pub fn axis(u: f64, w: f64) -> V3 {
    [u.sin() * w.cos(), u.sin() * w.sin(), u.cos()]
}

/// Rodrigues: v' = v cos a + (s x v) sin a + s (s.v)(1 - cos a).
pub fn rotate(v: V3, s: V3, a: f64) -> V3 {
    let (c, sn) = (a.cos(), a.sin());
    let sxv = cross(s, v);
    let k = dot(s, v) * (1.0 - c);
    [v[0] * c + sxv[0] * sn + s[0] * k, v[1] * c + sxv[1] * sn + s[1] * k, v[2] * c + sxv[2] * sn + s[2] * k]
}

/// Fisheye lens model: image radius r = k fwd(theta), theta from the lens axis.
#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Lens {
    Equidistant,
    Equisolid,
    Stereographic,
    Orthographic,
}

impl Lens {
    pub const ALL: [Lens; 4] = [Lens::Equidistant, Lens::Equisolid, Lens::Stereographic, Lens::Orthographic];
    pub fn name(self) -> &'static str {
        match self {
            Lens::Equidistant => "equidistant",
            Lens::Equisolid => "equisolid",
            Lens::Stereographic => "stereographic",
            Lens::Orthographic => "orthographic",
        }
    }
    /// r / k for an angle theta from the lens axis.
    pub fn fwd(self, th: f64) -> f64 {
        match self {
            Lens::Equidistant => th,
            Lens::Equisolid => 2.0 * (th / 2.0).sin(),
            Lens::Stereographic => 2.0 * (th / 2.0).tan(),
            Lens::Orthographic => th.min(PI / 2.0).sin(),
        }
    }
    /// Angle theta from the lens axis for r / k.
    pub fn inv(self, x: f64) -> f64 {
        match self {
            Lens::Equidistant => x,
            Lens::Equisolid => 2.0 * (x / 2.0).clamp(-1.0, 1.0).asin(),
            Lens::Stereographic => 2.0 * (x / 2.0).atan(),
            Lens::Orthographic => x.clamp(-1.0, 1.0).asin(),
        }
    }
    pub fn formula(self) -> &'static str {
        match self {
            Lens::Equidistant => "r = k theta",
            Lens::Equisolid => "r = 2k sin(theta/2)",
            Lens::Stereographic => "r = 2k tan(theta/2)",
            Lens::Orthographic => "r = k sin(theta), theta up to 90 deg",
        }
    }
}

impl std::str::FromStr for Lens {
    type Err = String;
    fn from_str(s: &str) -> Result<Lens, String> {
        Lens::ALL.into_iter().find(|l| l.name() == s.to_ascii_lowercase()).ok_or(format!("unknown lens '{s}': use auto, equidistant, equisolid, stereographic or orthographic"))
    }
}

/// Fisheye: centre (cx, cy) in pixels, scale k in pixels, lens axis (0, 0, 1).
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Fisheye {
    pub cx: f64,
    pub cy: f64,
    pub k: f64,
    pub model: Lens,
}

impl Fisheye {
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        let (dx, dy) = (x - self.cx, y - self.cy);
        let th = self.model.inv(dx.hypot(dy) / self.k);
        let ph = dy.atan2(dx);
        [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()]
    }
    /// Pixel of a direction and its angle from the lens axis.
    pub fn pix(&self, v: V3) -> (f64, f64, f64) {
        let th = v[2].clamp(-1.0, 1.0).acos();
        let ph = v[1].atan2(v[0]);
        let r = self.k * self.model.fwd(th);
        (self.cx + r * ph.cos(), self.cy + r * ph.sin(), th)
    }
    /// Angle from the lens axis at a distance r (pixels) from the centre.
    pub fn theta_at(&self, r: f64) -> f64 {
        self.model.inv(r / self.k)
    }
    pub fn fov_deg(&self, w: usize) -> f64 {
        self.theta_at(w as f64 / 2.0).to_degrees() * 2.0
    }
}

/// Equirectangular 360 frame: column to azimuth 0..2 pi, row to altitude +90..-90.
/// The frame is right-handed: x at azimuth 0, y at azimuth 270 deg, z the zenith (up in the frame).
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Equirect {
    pub w: usize,
    pub h: usize,
}

impl Equirect {
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        let az = (x + 0.5) / self.w as f64 * TAU;
        let alt = PI / 2.0 - (y + 0.5) / self.h as f64 * PI;
        [alt.cos() * az.cos(), -alt.cos() * az.sin(), alt.sin()]
    }
    pub fn pix(&self, v: V3) -> (f64, f64) {
        let az = (-v[1]).atan2(v[0]).rem_euclid(TAU);
        let alt = v[2].clamp(-1.0, 1.0).asin();
        (az / TAU * self.w as f64 - 0.5, (PI / 2.0 - alt) / PI * self.h as f64 - 0.5)
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(tag = "model")]
pub enum Cam {
    Fisheye(Fisheye),
    Equirect(Equirect),
}

impl Cam {
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        match self {
            Cam::Fisheye(f) => f.ray(x, y),
            Cam::Equirect(e) => e.ray(x, y),
        }
    }
    /// Pixel of a direction, or None when it is outside the part of the sky the frame covers (`lim`: radians from the lens axis).
    pub fn pix(&self, v: V3, lim: f64) -> Option<(f64, f64)> {
        match self {
            Cam::Fisheye(f) => {
                let (x, y, th) = f.pix(v);
                (th <= lim).then_some((x, y))
            }
            Cam::Equirect(e) => Some(e.pix(v)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rodrigues() {
        let v = rotate([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], PI / 2.0);
        assert!((v[0]).abs() < 1e-12 && (v[1] - 1.0).abs() < 1e-12 && v[2].abs() < 1e-12);
        let s = normalize([0.3, -0.5, 0.8]);
        let v0 = normalize([0.1, 0.9, -0.2]);
        let v1 = rotate(v0, s, 0.7);
        assert!((dot(v1, s) - dot(v0, s)).abs() < 1e-12);
        assert!((dot(v1, v1) - 1.0).abs() < 1e-12);
        let back = rotate(v1, s, -0.7);
        assert!(dot(sub(back, v0), sub(back, v0)).sqrt() < 1e-12);
        let twice = rotate(rotate(v0, s, 0.3), s, 0.4);
        assert!(dot(sub(twice, v1), sub(twice, v1)).sqrt() < 1e-12);
    }

    #[test]
    fn camera_round_trips() {
        for model in Lens::ALL {
            let f = Fisheye { cx: 538.9, cy: 524.2, k: 343.3, model };
            for &(x, y) in &[(100.0, 200.0), (540.0, 530.0), (900.0, 30.0), (10.0, 1000.0)] {
                // equisolid reaches r = 2k at 180 deg, orthographic r = k at 90 deg
                let r = (x - f.cx).hypot(y - f.cy) / f.k;
                if (model == Lens::Orthographic && r >= 1.0) || (model == Lens::Equisolid && r >= 2.0) {
                    continue;
                }
                let (x2, y2, _) = f.pix(f.ray(x, y));
                assert!((x2 - x).abs() < 1e-8 && (y2 - y).abs() < 1e-8, "{model:?} {x} {y} -> {x2} {y2}");
            }
        }
        let e = Equirect { w: 2000, h: 1000 };
        for &(x, y) in &[(0.0, 10.0), (1500.3, 400.7), (1999.0, 990.0), (700.0, 500.0)] {
            let (x2, y2) = e.pix(e.ray(x, y));
            assert!((x2 - x).abs() < 1e-9 && (y2 - y).abs() < 1e-9, "{x} {y} -> {x2} {y2}");
        }
        let z = e.ray(0.0, -0.5);
        assert!((z[2] - 1.0).abs() < 1e-12);
        let a = e.ray(-0.5, 499.5);
        assert!((a[0] - 1.0).abs() < 1e-12);
        // azimuth grows clockwise seen from above (compass sense), a negative turn about z
        let b = e.ray(499.5, 499.5);
        assert!((dot(cross(a, b), [0.0, 0.0, -1.0]) - 1.0).abs() < 1e-9);
    }
}
