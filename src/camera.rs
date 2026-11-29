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

/// Lens rule: image radius r = k fwd(theta), theta the angle from the lens axis. Fitted extra parameters live in the
/// variant (Kannala-Brandt k1, k2; Brown p1, p2).
#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Lens {
    Equidistant,
    Equisolid,
    Stereographic,
    Orthographic,
    Rectilinear,
    Polynomial { k1: f64, k2: f64 },
    Brown { p1: f64, p2: f64 },
    /// Kannala-Brandt with four terms, the OpenCV fisheye model (Kapali et al., 2025, Eq. 1).
    Polynomial4 { k1: f64, k2: f64, k3: f64, k4: f64 },
}

impl Lens {
    pub const ALL: [Lens; 7] = [
        Lens::Equidistant,
        Lens::Equisolid,
        Lens::Stereographic,
        Lens::Orthographic,
        Lens::Rectilinear,
        Lens::Polynomial { k1: 0.0, k2: 0.0 },
        Lens::Brown { p1: 0.0, p2: 0.0 },
    ];
    /// The rules the catalog check tries: these and the four-term polynomial (not used by the footage fit yet).
    pub const CATALOG: [Lens; 8] = [
        Lens::Equidistant,
        Lens::Equisolid,
        Lens::Stereographic,
        Lens::Orthographic,
        Lens::Rectilinear,
        Lens::Polynomial { k1: 0.0, k2: 0.0 },
        Lens::Brown { p1: 0.0, p2: 0.0 },
        Lens::Polynomial4 { k1: 0.0, k2: 0.0, k3: 0.0, k4: 0.0 },
    ];
    pub fn name(self) -> &'static str {
        match self {
            Lens::Equidistant => "equidistant",
            Lens::Equisolid => "equisolid",
            Lens::Stereographic => "stereographic",
            Lens::Orthographic => "orthographic",
            Lens::Rectilinear => "rectilinear",
            Lens::Polynomial { .. } => "polynomial",
            Lens::Brown { .. } => "brown",
            Lens::Polynomial4 { .. } => "polynomial4",
        }
    }
    /// Same rule, whatever its fitted parameters.
    pub fn same_rule(self, o: Lens) -> bool {
        std::mem::discriminant(&self) == std::mem::discriminant(&o)
    }
    /// Fitted parameters beyond the scale k.
    pub fn params(self) -> Vec<f64> {
        match self {
            Lens::Polynomial { k1, k2 } => vec![k1, k2],
            Lens::Brown { p1, p2 } => vec![p1, p2],
            Lens::Polynomial4 { k1, k2, k3, k4 } => vec![k1, k2, k3, k4],
            _ => vec![],
        }
    }
    pub fn extra(self) -> usize {
        self.params().len()
    }
    /// The rule with its extra parameters set from `p`.
    pub fn with(self, p: &[f64]) -> Lens {
        match self {
            Lens::Polynomial { .. } => Lens::Polynomial { k1: p[0], k2: p[1] },
            Lens::Brown { .. } => Lens::Brown { p1: p[0], p2: p[1] },
            Lens::Polynomial4 { .. } => Lens::Polynomial4 { k1: p[0], k2: p[1], k3: p[2], k4: p[3] },
            l => l,
        }
    }
    /// Largest angle from the lens axis the rule can show.
    pub fn max_theta(self) -> f64 {
        match self {
            Lens::Rectilinear | Lens::Brown { .. } => PI / 2.0 - 1e-6,
            Lens::Orthographic => PI / 2.0,
            _ => PI,
        }
    }
    /// r / k for an angle theta from the lens axis.
    pub fn fwd(self, th: f64) -> f64 {
        match self {
            Lens::Equidistant => th,
            Lens::Equisolid => 2.0 * (th / 2.0).sin(),
            Lens::Stereographic => 2.0 * (th / 2.0).tan(),
            Lens::Orthographic => th.min(PI / 2.0).sin(),
            Lens::Rectilinear => th.min(PI / 2.0 - 1e-6).tan(),
            Lens::Polynomial { k1, k2 } => th + k1 * th.powi(3) + k2 * th.powi(5),
            Lens::Brown { p1, p2 } => {
                let u = th.min(PI / 2.0 - 1e-6).tan();
                u * (1.0 + p1 * u * u + p2 * u.powi(4))
            }
            Lens::Polynomial4 { k1, k2, k3, k4 } => {
                let t2 = th * th;
                th * (1.0 + t2 * (k1 + t2 * (k2 + t2 * (k3 + t2 * k4))))
            }
        }
    }
    /// Angle theta from the lens axis for r / k: closed form, or Newton iteration for the polynomial and Brown rules.
    pub fn inv(self, x: f64) -> f64 {
        match self {
            Lens::Equidistant => x,
            Lens::Equisolid => 2.0 * (x / 2.0).clamp(-1.0, 1.0).asin(),
            Lens::Stereographic => 2.0 * (x / 2.0).atan(),
            Lens::Orthographic => x.clamp(-1.0, 1.0).asin(),
            Lens::Rectilinear => x.atan(),
            Lens::Polynomial { k1, k2 } => {
                let mut t = x;
                for _ in 0..30 {
                    let f = t + k1 * t.powi(3) + k2 * t.powi(5) - x;
                    let d = 1.0 + 3.0 * k1 * t * t + 5.0 * k2 * t.powi(4);
                    if d.abs() < 1e-9 {
                        break;
                    }
                    let nt = (t - f / d).clamp(0.0, PI);
                    if (nt - t).abs() < 1e-13 {
                        t = nt;
                        break;
                    }
                    t = nt;
                }
                t
            }
            Lens::Polynomial4 { k1, k2, k3, k4 } => {
                let mut t = x;
                for _ in 0..40 {
                    let t2 = t * t;
                    let f = t * (1.0 + t2 * (k1 + t2 * (k2 + t2 * (k3 + t2 * k4)))) - x;
                    let d = 1.0 + t2 * (3.0 * k1 + t2 * (5.0 * k2 + t2 * (7.0 * k3 + t2 * 9.0 * k4)));
                    if d.abs() < 1e-9 {
                        break;
                    }
                    let nt = (t - f / d).clamp(0.0, PI);
                    if (nt - t).abs() < 1e-13 {
                        t = nt;
                        break;
                    }
                    t = nt;
                }
                t
            }
            Lens::Brown { p1, p2 } => {
                let mut u = x;
                for _ in 0..30 {
                    let f = u * (1.0 + p1 * u * u + p2 * u.powi(4)) - x;
                    let d = 1.0 + 3.0 * p1 * u * u + 5.0 * p2 * u.powi(4);
                    if d.abs() < 1e-9 {
                        break;
                    }
                    let nu = (u - f / d).max(0.0);
                    if (nu - u).abs() < 1e-13 {
                        u = nu;
                        break;
                    }
                    u = nu;
                }
                u.atan()
            }
        }
    }
    pub fn formula(self) -> &'static str {
        match self {
            Lens::Equidistant => "r = kθ",
            Lens::Equisolid => "r = 2k sin(θ/2)",
            Lens::Stereographic => "r = 2k tan(θ/2)",
            Lens::Orthographic => "r = k sin θ, θ up to 90°",
            Lens::Rectilinear => "r = k tan θ, θ below 90°",
            Lens::Polynomial { .. } => "r = k(θ + k1 θ³ + k2 θ⁵)",
            Lens::Brown { .. } => "r = k u(1 + p1 u² + p2 u⁴), u = tan θ",
            Lens::Polynomial4 { .. } => "r = k θ(1 + k1 θ² + k2 θ⁴ + k3 θ⁶ + k4 θ⁸)",
        }
    }
    pub fn inverse_formula(self) -> &'static str {
        match self {
            Lens::Equidistant => "θ = r / k",
            Lens::Equisolid => "θ = 2 asin(r / 2k)",
            Lens::Stereographic => "θ = 2 atan(r / 2k)",
            Lens::Orthographic => "θ = asin(r / k)",
            Lens::Rectilinear => "θ = atan(r / k)",
            Lens::Polynomial { .. } => "θ solves θ + k1 θ³ + k2 θ⁵ = r / k (Newton iteration)",
            Lens::Brown { .. } => "u solves u(1 + p1 u² + p2 u⁴) = r / k (Newton iteration), θ = atan u",
            Lens::Polynomial4 { .. } => "θ solves θ(1 + k1 θ² + k2 θ⁴ + k3 θ⁶ + k4 θ⁸) = r / k (Newton iteration)",
        }
    }
}

impl std::str::FromStr for Lens {
    type Err = String;
    fn from_str(s: &str) -> Result<Lens, String> {
        let s = s.to_ascii_lowercase();
        let s = match s.as_str() {
            "kannala-brandt" | "kb" | "poly" => "polynomial",
            "kb4" | "opencv-fisheye" | "poly4" => "polynomial4",
            "gnomonic" | "normal" => "rectilinear",
            o => o,
        };
        Lens::CATALOG
            .into_iter()
            .find(|l| l.name() == s)
            .ok_or(format!("unknown lens '{s}': use auto, equidistant, equisolid, stereographic, orthographic, rectilinear, polynomial, polynomial4 or brown"))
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

/// Vertical rule of a stitched panorama: altitude from u = (horizon row - y) / f.
#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum VRule {
    /// alt = u
    Equirect,
    /// alt = atan(u)
    Cylindrical,
    /// alt = 2 atan(exp u) - 90 deg
    Mercator,
}

impl VRule {
    pub const ALL: [VRule; 3] = [VRule::Equirect, VRule::Cylindrical, VRule::Mercator];
    pub fn name(self) -> &'static str {
        match self {
            VRule::Equirect => "equirectangular",
            VRule::Cylindrical => "cylindrical",
            VRule::Mercator => "Mercator",
        }
    }
    pub fn formula(self) -> &'static str {
        match self {
            VRule::Equirect => "altitude = u",
            VRule::Cylindrical => "altitude = atan u",
            VRule::Mercator => "altitude = 2 atan(exp u) − 90°",
        }
    }
    pub fn alt(self, u: f64) -> f64 {
        match self {
            VRule::Equirect => u.clamp(-PI / 2.0, PI / 2.0),
            VRule::Cylindrical => u.atan(),
            VRule::Mercator => 2.0 * u.exp().atan() - PI / 2.0,
        }
    }
    pub fn u(self, alt: f64) -> f64 {
        match self {
            VRule::Equirect => alt,
            VRule::Cylindrical => alt.clamp(-1.55, 1.55).tan(),
            VRule::Mercator => (PI / 4.0 + alt.clamp(-1.55, 1.55) / 2.0).tan().ln(),
        }
    }
}

/// Stitched horizontal panorama: the column gives the azimuth (x - x0) / f, the row the altitude by the vertical rule
/// from u = (y0 - y) / f, y0 the row of the horizon; one scale f (px per radian) across and up. The rows are taken
/// as level: the streaks fix the axis but not a tilt about it, so the tilt comes from the horizon check.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Panorama {
    pub x0: f64,
    pub y0: f64,
    pub f: f64,
    pub rule: VRule,
}

impl Panorama {
    /// Row u inside the range of the vertical rule.
    pub fn valid(&self, y: f64) -> bool {
        self.rule != VRule::Equirect || ((self.y0 - y) / self.f).abs() < PI / 2.0 - 0.01
    }
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        let az = (x - self.x0) / self.f;
        let alt = self.rule.alt((self.y0 - y) / self.f);
        [alt.cos() * az.cos(), -alt.cos() * az.sin(), alt.sin()]
    }
    pub fn pix(&self, v: V3) -> (f64, f64) {
        let az = (-v[1]).atan2(v[0]);
        let alt = v[2].clamp(-1.0, 1.0).asin();
        (self.x0 + az * self.f, self.y0 - self.rule.u(alt) * self.f)
    }
    /// Azimuth span of a frame w px wide, degrees.
    pub fn span_deg(&self, w: usize) -> f64 {
        (w as f64 / self.f).to_degrees()
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
#[serde(tag = "model")]
pub enum Cam {
    Fisheye(Fisheye),
    Equirect(Equirect),
    Panorama(Panorama),
}

impl Cam {
    /// Pixel of a direction, whatever the covered sky.
    pub fn pixel(&self, v: V3) -> (f64, f64) {
        match self {
            Cam::Fisheye(f) => {
                let p = f.pix(v);
                (p.0, p.1)
            }
            Cam::Equirect(e) => e.pix(v),
            Cam::Panorama(p) => p.pix(v),
        }
    }
    /// True for a frame whose up direction is the zenith (360 frame, panorama).
    pub fn level(&self) -> bool {
        !matches!(self, Cam::Fisheye(_))
    }
    pub fn ray(&self, x: f64, y: f64) -> V3 {
        match self {
            Cam::Fisheye(f) => f.ray(x, y),
            Cam::Equirect(e) => e.ray(x, y),
            Cam::Panorama(p) => p.ray(x, y),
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
            Cam::Panorama(p) => Some(p.pix(v)),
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
                let model = model.with(&[0.05, -0.01]);
                let f = Fisheye { model, ..f };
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

#[cfg(test)]
mod poly4_tests {
    use super::*;
    #[test]
    fn four_term_polynomial_inverts() {
        let l = Lens::Polynomial4 { k1: -0.05, k2: 0.004, k3: -0.0005, k4: 0.00002 };
        for th in [0.0f64, 0.3, 0.9, 1.4, 1.6] {
            assert!((l.inv(l.fwd(th)) - th).abs() < 1e-10, "{th}");
        }
        assert_eq!(l.extra(), 4);
        assert_eq!("kb4".parse::<Lens>().unwrap().name(), "polynomial4");
        assert_eq!(l.with(&l.params()).params(), l.params());
    }
}
