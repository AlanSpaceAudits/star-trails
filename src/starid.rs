//! Star identification against the Yale Bright Star Catalogue.
//!
//! The heads of every frame are turned back to one reference frame with the fitted rotation, so each star gives one
//! cluster. The brightest clusters, placed by their distance from the fitted pole and their angle around it, are
//! matched to the catalogue stars around the north and the south celestial pole, each also mirrored (right ascension
//! negated). For each of the four hypotheses a vote over the angle around the pole aligns the two sets; the matched
//! stars then fix the camera attitude and the lens, and a last match over all clusters gives the score.

use crate::camera::{add, angle, cross, dot, normalize, rotate, scale, Cam, Equirect, Fisheye, Lens, V3};
use crate::lm;
use serde::Serialize;
use std::f64::consts::{PI, TAU};

const CATALOG: &str = include_str!("../data/bsc5_v55.csv");

/// Proper names by Bayer designation as written in the catalogue.
const NAMES: [(&str, &str); 91] = [
    ("Alp Eri", "Achernar"),
    ("Alp Car", "Canopus"),
    ("Alp1 Cru", "Acrux"),
    ("Bet Cru", "Mimosa"),
    ("Gam Cru", "Gacrux"),
    ("Alp UMi", "Polaris"),
    ("Bet UMi", "Kochab"),
    ("Gam UMi", "Pherkad"),
    ("Alp CMa", "Sirius"),
    ("Alp1 Cen", "Rigil Kentaurus"),
    ("Bet Cen", "Hadar"),
    ("The Cen", "Menkent"),
    ("Alp Lyr", "Vega"),
    ("Alp Boo", "Arcturus"),
    ("Alp Aur", "Capella"),
    ("Bet Aur", "Menkalinan"),
    ("Bet Ori", "Rigel"),
    ("Alp Ori", "Betelgeuse"),
    ("Gam Ori", "Bellatrix"),
    ("Eps Ori", "Alnilam"),
    ("Zet Ori", "Alnitak"),
    ("Del Ori", "Mintaka"),
    ("Kap Ori", "Saiph"),
    ("Alp CMi", "Procyon"),
    ("Alp Aql", "Altair"),
    ("Alp Tau", "Aldebaran"),
    ("Bet Tau", "Elnath"),
    ("Alp Sco", "Antares"),
    ("Lam Sco", "Shaula"),
    ("The Sco", "Sargas"),
    ("Alp Vir", "Spica"),
    ("Bet Gem", "Pollux"),
    ("Alp Gem", "Castor"),
    ("Gam Gem", "Alhena"),
    ("Alp PsA", "Fomalhaut"),
    ("Alp Cyg", "Deneb"),
    ("Alp Leo", "Regulus"),
    ("Bet Leo", "Denebola"),
    ("Gam1 Leo", "Algieba"),
    ("Eps CMa", "Adhara"),
    ("Alp Gru", "Alnair"),
    ("Alp Pav", "Peacock"),
    ("Bet Car", "Miaplacidus"),
    ("Eps Car", "Avior"),
    ("Iot Car", "Aspidiske"),
    ("Alp TrA", "Atria"),
    ("Lam Vel", "Suhail"),
    ("Zet Pup", "Naos"),
    ("Alp Col", "Phact"),
    ("Alp Phe", "Ankaa"),
    ("Alp UMa", "Dubhe"),
    ("Bet UMa", "Merak"),
    ("Gam UMa", "Phecda"),
    ("Del UMa", "Megrez"),
    ("Eps UMa", "Alioth"),
    ("Zet UMa", "Mizar"),
    ("Eta UMa", "Alkaid"),
    ("Alp Cas", "Schedar"),
    ("Bet Cas", "Caph"),
    ("Alp Cep", "Alderamin"),
    ("Bet Cep", "Alfirk"),
    ("Gam Cep", "Errai"),
    ("Alp Dra", "Thuban"),
    ("Gam Dra", "Eltanin"),
    ("Bet Dra", "Rastaban"),
    ("Alp Per", "Mirfak"),
    ("Bet Per", "Algol"),
    ("Alp And", "Alpheratz"),
    ("Alp Ari", "Hamal"),
    ("Alp Peg", "Markab"),
    ("Bet Peg", "Scheat"),
    ("Gam Peg", "Algenib"),
    ("Eps Peg", "Enif"),
    ("Bet Cet", "Diphda"),
    ("Alp Cet", "Menkar"),
    ("Alp Oph", "Rasalhague"),
    ("Eta Oph", "Sabik"),
    ("Eps Sgr", "Kaus Australis"),
    ("Sig Sgr", "Nunki"),
    ("Alp Hya", "Alphard"),
    ("Alp CrB", "Alphecca"),
    ("Alp Ser", "Unukalhai"),
    ("Bet Lib", "Zubeneschamali"),
    ("Alp2 Lib", "Zubenelgenubi"),
    ("Bet Eri", "Cursa"),
    ("Alp Lep", "Arneb"),
    ("Eps Boo", "Izar"),
    ("Alp2 CVn", "Cor Caroli"),
    ("Gam Crv", "Gienah"),
    ("Del Leo", "Zosma"),
    ("Bet Col", "Wazn"),
];

const GREEK: [(&str, &str); 24] = [
    ("Alp", "α"),
    ("Bet", "β"),
    ("Gam", "γ"),
    ("Del", "δ"),
    ("Eps", "ε"),
    ("Zet", "ζ"),
    ("Eta", "η"),
    ("The", "θ"),
    ("Iot", "ι"),
    ("Kap", "κ"),
    ("Lam", "λ"),
    ("Mu", "μ"),
    ("Nu", "ν"),
    ("Xi", "ξ"),
    ("Omi", "ο"),
    ("Pi", "π"),
    ("Rho", "ρ"),
    ("Sig", "σ"),
    ("Tau", "τ"),
    ("Ups", "υ"),
    ("Phi", "φ"),
    ("Chi", "χ"),
    ("Psi", "ψ"),
    ("Ome", "ω"),
];

/// One catalogue star: unit vector in the equatorial frame of the epoch (x to RA 0, z to the north celestial pole).
#[derive(Clone, Debug)]
pub struct CatStar {
    pub hr: u32,
    pub v: V3,
    pub vmag: f64,
    pub name: String,
}

fn display_name(bayer: &str, hr: u32) -> String {
    if let Some((_, n)) = NAMES.iter().find(|(b, _)| *b == bayer) {
        return n.to_string();
    }
    let Some((desig, con)) = bayer.split_once(' ') else {
        return format!("HR {hr}");
    };
    let letters: String = desig.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let sup = &desig[letters.len()..];
    match GREEK.iter().find(|(a, _)| *a == letters) {
        Some((_, g)) => format!("{g}{sup} {con}"),
        None => format!("{desig} {con}"),
    }
}

/// Precession from J2000 to a Julian epoch (IAU 1976 angles, Lieske 1977).
pub fn precess(ra: f64, dec: f64, epoch: f64) -> (f64, f64) {
    let t = (epoch - 2000.0) / 100.0;
    let as2r = |a: f64| (a / 3600.0).to_radians();
    let zeta = as2r(2306.2181 * t + 0.30188 * t * t + 0.017998 * t * t * t);
    let z = as2r(2306.2181 * t + 1.09468 * t * t + 0.018203 * t * t * t);
    let th = as2r(2004.3109 * t - 0.42665 * t * t - 0.041833 * t * t * t);
    let a = dec.cos() * (ra + zeta).sin();
    let b = th.cos() * dec.cos() * (ra + zeta).cos() - th.sin() * dec.sin();
    let c = th.sin() * dec.cos() * (ra + zeta).cos() + th.cos() * dec.sin();
    ((a.atan2(b) + z).rem_euclid(TAU), c.clamp(-1.0, 1.0).asin())
}

/// The bundled catalogue (stars to V 5.5), proper motion applied and precessed to `epoch`.
pub fn catalog(epoch: f64) -> Vec<CatStar> {
    CATALOG
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let f: Vec<&str> = l.splitn(7, ',').collect();
            let p = |i: usize| f.get(i)?.trim().parse::<f64>().ok();
            let hr = f.first()?.trim().parse::<u32>().ok()?;
            let (ra, dec, pa, pd, vmag) = (p(1)?.to_radians(), p(2)?.to_radians(), p(3)?, p(4)?, p(5)?);
            let dt = epoch - 2000.0;
            let dec1 = dec + (pd * dt / 3600.0).to_radians();
            let ra1 = ra + (pa * dt / 3600.0).to_radians() / dec.cos().max(1e-6);
            let (r, d) = precess(ra1, dec1, epoch);
            Some(CatStar {
                hr,
                v: [d.cos() * r.cos(), d.cos() * r.sin(), d.sin()],
                vmag,
                name: display_name(f.get(6).unwrap_or(&"").trim(), hr),
            })
        })
        .collect()
}

/// RA (radians, 0..2 pi) and Dec (radians) of an equatorial unit vector.
pub fn ra_dec(v: V3) -> (f64, f64) {
    (v[1].atan2(v[0]).rem_euclid(TAU), v[2].clamp(-1.0, 1.0).asin())
}

/// One star found in the footage: its heads turned back to the reference frame.
#[derive(Clone, Debug)]
pub struct ObsStar {
    /// Direction in the camera frame at the reference frame (fitted lens).
    pub v: V3,
    /// Pixel on the detection grid at the reference frame.
    pub px: (f64, f64),
    pub flux: f64,
    /// Heads: (frame time, x, y) on the detection grid.
    pub members: Vec<(f64, f64, f64)>,
}

/// What the identification needs from the fit.
pub struct Input<'a> {
    /// Heads of each frame difference k (time k + 1), detection grid.
    pub heads: &'a [Vec<(f64, f64)>],
    /// Camera on the detection grid, the fitted axis and the turn per `step` frames.
    pub cam: Cam,
    pub s: V3,
    pub a: f64,
    pub step: usize,
    pub w: usize,
    pub h: usize,
    /// Side of the detection grid (sets the pixel tolerances).
    pub side: f64,
    /// Reference frame (time) and an image of the stars at that frame (detection grid), for the brightness.
    pub t_ref: f64,
    pub bright: Option<Vec<u8>>,
    /// Footage without trails: the high-pass image of the reference frame and of other frames (time, image); the stars
    /// are then found in the frames themselves.
    pub frame: Option<(Vec<u8>, Vec<(f64, Vec<u8>)>)>,
    /// The visible pole from the fit, and whether the sense of rotation shows it as the south pole.
    pub pole: V3,
    pub south: Option<bool>,
    /// Full-frame pixels per detection-grid pixel.
    pub factor: f64,
    pub epoch: f64,
    /// UTC of the reference frame (seconds since 1970), when known: planets are then left out.
    pub utc: Option<f64>,
    /// Only decide mirrored or not and which pole (the mirror check): no lens fit per rule.
    pub decide_only: bool,
}

/// Clusters of heads turned back to the reference frame.
pub fn observed(inp: &Input) -> Vec<ObsStar> {
    let (w, h) = (inp.w, inp.h);
    let cell = (2.0 * inp.side / 1024.0).max(2.0);
    let (gw, gh) = ((w as f64 / cell).ceil() as usize + 1, (h as f64 / cell).ceil() as usize + 1);
    let mut pts = vec![];
    for (k, hs) in inp.heads.iter().enumerate() {
        let t = k as f64 + 1.0;
        let ang = -inp.a * (t - inp.t_ref) / inp.step as f64;
        for &(x, y) in hs {
            let v = rotate(inp.cam.ray(x, y), inp.s, ang);
            let Some((xr, yr)) = cam_pix(&inp.cam, v) else {
                continue;
            };
            if xr < 0.0 || yr < 0.0 || xr >= w as f64 || yr >= h as f64 {
                continue;
            }
            pts.push((xr, yr, v, t, x, y));
        }
    }
    let mut count = vec![0u32; gw * gh];
    let ci = |x: f64, y: f64| ((x / cell) as usize, (y / cell) as usize);
    for p in &pts {
        let (i, j) = ci(p.0, p.1);
        count[j * gw + i] += 1;
    }
    let used = inp.heads.iter().filter(|v| !v.is_empty()).count();
    let nmin = (used as u32 / 20).max(3);
    // a peak cell holds at least nmin heads (3 x 3 cells) and is the largest of its 5 x 5 neighbourhood
    let sum3 = |i: usize, j: usize| -> u32 {
        let mut s = 0;
        for jj in j.saturating_sub(1)..=(j + 1).min(gh - 1) {
            for ii in i.saturating_sub(1)..=(i + 1).min(gw - 1) {
                s += count[jj * gw + ii];
            }
        }
        s
    };
    let mut s3 = vec![0u32; gw * gh];
    for j in 0..gh {
        for i in 0..gw {
            if count[j * gw + i] > 0 {
                s3[j * gw + i] = sum3(i, j);
            }
        }
    }
    let mut peaks = vec![];
    for j in 0..gh {
        for i in 0..gw {
            let c = s3[j * gw + i];
            if c < nmin || count[j * gw + i] == 0 {
                continue;
            }
            let mut best = true;
            'n: for jj in j.saturating_sub(2)..=(j + 2).min(gh - 1) {
                for ii in i.saturating_sub(2)..=(i + 2).min(gw - 1) {
                    let o = s3[jj * gw + ii];
                    if o > c || (o == c && (jj * gw + ii) < (j * gw + i)) {
                        best = false;
                        break 'n;
                    }
                }
            }
            if best {
                peaks.push((i, j));
            }
        }
    }
    let mut stars: Vec<(V3, f64, f64, Vec<(f64, f64, f64)>)> = peaks.iter().map(|_| ([0.0; 3], 0.0, 0.0, vec![])).collect();
    let mut grid: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
    for (n, &(i, j)) in peaks.iter().enumerate() {
        grid.insert((i, j), n);
    }
    for p in &pts {
        let (i, j) = ci(p.0, p.1);
        let mut best: Option<(f64, usize)> = None;
        for jj in j.saturating_sub(2)..=j + 2 {
            for ii in i.saturating_sub(2)..=i + 2 {
                if let Some(&n) = grid.get(&(ii, jj)) {
                    let (pi, pj) = ((peaks[n].0 as f64 + 0.5) * cell, (peaks[n].1 as f64 + 0.5) * cell);
                    let d = (pi - p.0).hypot(pj - p.1);
                    if best.is_none_or(|b| d < b.0) {
                        best = Some((d, n));
                    }
                }
            }
        }
        if let Some((_, n)) = best {
            let s = &mut stars[n];
            s.0 = add(s.0, p.2);
            s.1 += p.0;
            s.2 += p.1;
            s.3.push((p.3, p.4, p.5));
        }
    }
    let r_search = (2.0 * cell).round() as isize;
    let r_sum = (inp.side / 512.0).max(2.0);
    stars
        .into_iter()
        .filter(|s| s.3.len() as u32 >= nmin)
        .map(|(sv, sx, sy, m)| {
            let n = m.len() as f64;
            let px = (sx / n, sy / n);
            let flux = match &inp.bright {
                Some(img) => flux_at(img, w, h, px, r_search, r_sum),
                None => n,
            };
            ObsStar {
                v: normalize(sv),
                px,
                flux,
                members: m,
            }
        })
        .collect()
}

/// Star dots of one high-pass frame: above a noise threshold, split into blobs (detection grid).
fn dots(g: &[u8], w: usize, h: usize, side: f64) -> Vec<(f64, f64)> {
    let g = &crate::imgproc::median3(g, w, h)[..];
    let u = side / 1024.0;
    let mut v: Vec<f64> = g.iter().step_by(7).map(|&x| x as f64).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    let (p50, p84) = (v[v.len() / 2], v[v.len() * 84 / 100]);
    let thr = (p50 + 6.0 * (p84 - p50)).max(p50 + 8.0);
    let mask: Vec<bool> = g.iter().map(|&x| x as f64 > thr).collect();
    let amax = (400.0 * u * u) as usize;
    crate::imgproc::components(&mask, w, h).into_iter().filter(|c| c.0 >= 2 && c.0 <= amax).map(|c| (c.1, c.2)).collect()
}

/// Points on a grid of cells for a quick nearest lookup.
struct PointGrid {
    cell: f64,
    map: std::collections::HashMap<(i64, i64), Vec<(f64, f64)>>,
}

impl PointGrid {
    fn new(pts: &[(f64, f64)], cell: f64) -> PointGrid {
        let mut map: std::collections::HashMap<(i64, i64), Vec<(f64, f64)>> = std::collections::HashMap::new();
        for &p in pts {
            map.entry(((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64)).or_default().push(p);
        }
        PointGrid { cell, map }
    }
    /// Nearest point within r (r up to the cell size).
    fn nearest(&self, x: f64, y: f64, r: f64) -> Option<(f64, f64, f64)> {
        let (gx, gy) = ((x / self.cell).floor() as i64, (y / self.cell).floor() as i64);
        let mut best: Option<(f64, f64, f64)> = None;
        for dy in -1..=1 {
            for dx in -1..=1 {
                for &(px, py) in self.map.get(&(gx + dx, gy + dy)).map_or(&[][..], |v| &v[..]) {
                    let d = (px - x).hypot(py - y);
                    if d <= r && best.is_none_or(|b| d < b.0) {
                        best = Some((d, px, py));
                    }
                }
            }
        }
        best
    }
}

/// Stars of the reference frame of footage without trails, and the dots of the other frames. A dot of the reference
/// frame that sits at the same pixel in at least half of the other frames is a fixed spot (a caption, a light) and is
/// left out.
fn frame_stars(inp: &Input, img: &[u8], others: &[(f64, Vec<u8>)]) -> (Vec<ObsStar>, Vec<(f64, PointGrid)>) {
    let (w, h) = (inp.w, inp.h);
    let u = inp.side / 1024.0;
    let cell = (40.0 * u).max(8.0);
    let grids: Vec<(f64, PointGrid)> = others.iter().map(|(t, g)| (*t, PointGrid::new(&dots(g, w, h, inp.side), cell))).collect();
    let r_fix = 1.5 * u.max(1.0);
    let r_sum = (2.0 * u).max(2.0);
    let obs = dots(img, w, h, inp.side)
        .into_iter()
        .filter(|p| 2 * grids.iter().filter(|(_, g)| g.nearest(p.0, p.1, r_fix).is_some()).count() < grids.len().max(1))
        .map(|p| ObsStar {
            v: inp.cam.ray(p.0, p.1),
            px: p,
            flux: flux_at(img, w, h, p, 1, r_sum),
            members: vec![(inp.t_ref, p.0, p.1)],
        })
        .collect();
    (obs, grids)
}

/// Sum of the image in a disk of radius `r_sum` about its brightest pixel within `r_search` of `p`.
fn flux_at(img: &[u8], w: usize, h: usize, p: (f64, f64), r_search: isize, r_sum: f64) -> f64 {
    let (x0, y0) = (p.0.round() as isize, p.1.round() as isize);
    let get = |x: isize, y: isize| {
        if x >= 0 && y >= 0 && (x as usize) < w && (y as usize) < h {
            img[y as usize * w + x as usize] as f64
        } else {
            0.0
        }
    };
    let (mut bx, mut by, mut bv) = (x0, y0, -1.0);
    for y in y0 - r_search..=y0 + r_search {
        for x in x0 - r_search..=x0 + r_search {
            let v = get(x, y);
            if v > bv {
                (bx, by, bv) = (x, y, v);
            }
        }
    }
    let r = r_sum.ceil() as isize;
    let mut s = 0.0;
    for y in by - r..=by + r {
        for x in bx - r..=bx + r {
            if (((x - bx).pow(2) + (y - by).pow(2)) as f64) <= r_sum * r_sum {
                s += get(x, y);
            }
        }
    }
    s
}

fn cam_pix(cam: &Cam, v: V3) -> Option<(f64, f64)> {
    match cam {
        Cam::Fisheye(f) => {
            let (x, y, th) = f.pix(v);
            (th < PI * 0.999).then_some((x, y))
        }
        Cam::Equirect(e) => Some(e.pix(v)),
        Cam::Panorama(p) => Some(p.pix(v)),
    }
}

/// Camera of the star fit: a fisheye lens of any rule (centre, scale and the rule's extra parameters fitted), or a
/// 360 frame.
#[derive(Clone, Copy, Debug)]
enum Proj {
    Radial(Fisheye),
    Equi(Equirect),
    /// A radial lens with the vertical image scale `asp` times the horizontal one (non-square pixels; Kapali et al.,
    /// 2025, Sec. 4.1.1, separate Fx and Fy).
    Aspect(Fisheye, f64),
}

impl Proj {
    fn from_cam(c: &Cam) -> Proj {
        match c {
            Cam::Fisheye(f) => Proj::Radial(*f),
            Cam::Equirect(e) => Proj::Equi(*e),
            Cam::Panorama(_) => unreachable!("the star check runs on video, and panoramas are photos"),
        }
    }
    fn pix(&self, v: V3) -> Option<(f64, f64)> {
        match self {
            Proj::Radial(f) => {
                let (x, y, th) = f.pix(v);
                (th <= f.model.max_theta()).then_some((x, y))
            }
            Proj::Equi(e) => Some(e.pix(v)),
            Proj::Aspect(f, a) => {
                let (x, y, th) = f.pix(v);
                (th <= f.model.max_theta()).then_some((x, f.cy + (y - f.cy) * a))
            }
        }
    }
    fn ray(&self, x: f64, y: f64) -> V3 {
        match self {
            Proj::Radial(f) => f.ray(x, y),
            Proj::Equi(e) => e.ray(x, y),
            Proj::Aspect(f, a) => f.ray(x, f.cy + (y - f.cy) / a),
        }
    }
    /// The camera from a full parameter vector (rotation 3, turn, then cx, cy, k and the rule's extras).
    fn with(&self, x: &[f64]) -> Proj {
        match self {
            Proj::Radial(f) => Proj::Radial(Fisheye {
                cx: x[4],
                cy: x[5],
                k: x[6],
                model: f.model.with(&x[7..]),
            }),
            Proj::Equi(e) => Proj::Equi(*e),
            Proj::Aspect(f, _) => {
                let e = f.model.extra();
                Proj::Aspect(Fisheye { cx: x[4], cy: x[5], k: x[6], model: f.model.with(&x[7..7 + e]) }, x[7 + e])
            }
        }
    }
    fn vector(&self) -> Vec<f64> {
        match self {
            Proj::Radial(f) => {
                let mut v = vec![f.cx, f.cy, f.k];
                v.extend(f.model.params());
                v
            }
            Proj::Equi(_) => vec![],
            Proj::Aspect(f, a) => {
                let mut v = vec![f.cx, f.cy, f.k];
                v.extend(f.model.params());
                v.push(*a);
                v
            }
        }
    }
}

fn perp(a: V3) -> V3 {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    normalize(cross(a, t))
}

/// Catalogue vector under a hypothesis: mirrored means right ascension negated.
fn hyp_vec(c: V3, mirrored: bool) -> V3 {
    if mirrored {
        [c[0], -c[1], c[2]]
    } else {
        c
    }
}

/// Rotation as a 3 x 3 matrix (rows), from a rotation vector.
fn rotvec(w: V3) -> [V3; 3] {
    let th = dot(w, w).sqrt();
    let cols = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| if th < 1e-15 { e } else { rotate(e, scale(w, 1.0 / th), th) });
    [[cols[0][0], cols[1][0], cols[2][0]], [cols[0][1], cols[1][1], cols[2][1]], [cols[0][2], cols[1][2], cols[2][2]]]
}

fn mat_mul(a: &[V3; 3], b: &[V3; 3]) -> [V3; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    o
}

fn mat_v(a: &[V3; 3], v: V3) -> V3 {
    [dot(a[0], v), dot(a[1], v), dot(a[2], v)]
}

fn mat_tv(a: &[V3; 3], v: V3) -> V3 {
    [
        a[0][0] * v[0] + a[1][0] * v[1] + a[2][0] * v[2],
        a[0][1] * v[0] + a[1][1] * v[1] + a[2][1] * v[2],
        a[0][2] * v[0] + a[1][2] * v[1] + a[2][2] * v[2],
    ]
}

/// Rotation taking the basis (a, b, q) to (u1, u2, p): R = [u1 u2 p] [a b q]^T.
fn basis_rot(a: V3, b: V3, q: V3, u1: V3, u2: V3, p: V3) -> [V3; 3] {
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = u1[i] * a[j] + u2[i] * b[j] + p[i] * q[j];
        }
    }
    r
}

/// One hypothesis: which pole is in view and whether the image is mirrored.
#[derive(Clone, Debug, Serialize)]
pub struct Hypothesis {
    pub pole: &'static str,
    pub mirrored: bool,
    /// Stars matched after the attitude and lens fit.
    pub matched: usize,
    /// Stars matched by the first vote over the angle about the pole (brightest stars only).
    pub vote: usize,
    pub median_px: Option<f64>,
    pub median_arcmin: Option<f64>,
    /// True when this hypothesis gives the sense of rotation that the fit measured.
    pub agrees_with_rotation: Option<bool>,
    #[serde(skip)]
    fit: Option<Calib>,
}

/// Lens fit from the matched stars, one row per lens rule.
#[derive(Clone, Debug, Serialize)]
pub struct LensCal {
    /// The rule with its fitted extra parameters; full-frame pixels for the centre and the scale.
    pub model: Lens,
    pub cx: f64,
    pub cy: f64,
    pub k: f64,
    pub median_px: f64,
    pub p90_px: f64,
    pub median_arcmin: f64,
    pub points: usize,
    /// Vertical over horizontal image scale, when fitted (non-square pixels).
    pub aspect: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct MatchedStar {
    pub name: String,
    pub hr: u32,
    pub vmag: f64,
    /// Full-frame pixel at the reference frame.
    pub x: f64,
    pub y: f64,
    pub miss_px: f64,
}

/// Mean pixel miss of the matched stars (full frame), the measure of Kapali et al. (2025, Sec. 6, Fig. 15).
pub fn mean_miss(sid: &StarId) -> Option<f64> {
    (!sid.matched.is_empty()).then(|| sid.matched.iter().map(|s| s.miss_px).sum::<f64>() / sid.matched.len() as f64)
}

#[derive(Clone, Debug, Serialize)]
pub struct StarId {
    pub hypotheses: Vec<Hypothesis>,
    pub best: usize,
    pub clear: bool,
    pub verdict: String,
    pub mirrored: bool,
    pub south: bool,
    /// Where the stars come from: one frame (footage without trails) or the heads of all frames.
    pub stars_from: String,
    pub stars_found: usize,
    pub ref_frame: usize,
    pub epoch: f64,
    pub matched: Vec<MatchedStar>,
    pub lens: Vec<LensCal>,
    pub lens_best: Option<usize>,
    /// Lens axis on the sky at the reference frame (catalogue epoch): Dec is the latitude for a camera pointed straight up.
    pub axis_ra_deg: Option<f64>,
    pub axis_dec_deg: Option<f64>,
    pub pole_from_axis_deg: Option<f64>,
    pub seconds: f64,
    /// Attitude at the reference frame: rows map an equatorial vector (catalogue epoch) to the lens frame.
    #[serde(skip)]
    pub rot: Option<[V3; 3]>,
    /// Footage stars left out because a planet was there (with the catalogue star they had taken).
    pub planets_masked: Vec<String>,
}

/// Mean Keplerian elements and rates per Julian century of the planets (a au, e, I, L, long. perihelion, long. node,
/// degrees), J2000 ecliptic, valid 1800 to 2050: Standish, E. M., Keplerian Elements for Approximate Positions of the
/// Major Planets, JPL Solar System Dynamics, Table 1.
const PLANETS: [(&str, [f64; 6], [f64; 6]); 6] = [
    ("Mercury", [0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593], [0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081]),
    ("Venus", [0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255], [0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418]),
    ("Earth", [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0], [0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0]),
    ("Mars", [1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891], [0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343]),
    ("Jupiter", [5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909], [-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106]),
    ("Saturn", [9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448], [-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794]),
];

fn helio(el: &[f64; 6], rate: &[f64; 6], t: f64) -> V3 {
    let e: Vec<f64> = (0..6).map(|i| el[i] + rate[i] * t).collect();
    let (a, ec, inc, l, wbar, node) = (e[0], e[1], e[2].to_radians(), e[3], e[4], e[5]);
    let w = (wbar - node).to_radians();
    let m = (l - wbar).to_radians().rem_euclid(std::f64::consts::TAU);
    let mut ea = m + ec * m.sin();
    for _ in 0..20 {
        ea -= (ea - ec * ea.sin() - m) / (1.0 - ec * ea.cos());
    }
    let (xp, yp) = (a * (ea.cos() - ec), a * (1.0 - ec * ec).sqrt() * ea.sin());
    let (cw, sw, co, so, ci, si) = (w.cos(), w.sin(), node.to_radians().cos(), node.to_radians().sin(), inc.cos(), inc.sin());
    [
        (cw * co - sw * so * ci) * xp + (-sw * co - cw * so * ci) * yp,
        (cw * so + sw * co * ci) * xp + (-sw * so + cw * co * ci) * yp,
        (sw * si) * xp + (cw * si) * yp,
    ]
}

/// Geocentric directions of the bright planets at a UTC instant, in the equatorial frame of `epoch` (RA, Dec of J2000
/// precessed as the catalogue is): (name, unit vector).
pub fn planets(utc_s: f64, epoch: f64) -> Vec<(&'static str, V3)> {
    let t = (utc_s / 86400.0 + 2440587.5 - 2451545.0) / 36525.0;
    let earth = helio(&PLANETS[2].1, &PLANETS[2].2, t);
    let eps = 23.43928f64.to_radians();
    PLANETS
        .iter()
        .filter(|p| p.0 != "Earth")
        .map(|p| {
            let h = helio(&p.1, &p.2, t);
            let g = [h[0] - earth[0], h[1] - earth[1], h[2] - earth[2]];
            let q = [g[0], g[1] * eps.cos() - g[2] * eps.sin(), g[1] * eps.sin() + g[2] * eps.cos()];
            let (ra, dec) = ra_dec(normalize(q));
            let (r2, d2) = precess(ra, dec, epoch);
            (p.0, [d2.cos() * r2.cos(), d2.cos() * r2.sin(), d2.sin()])
        })
        .collect()
}

/// Greenwich mean sidereal time (radians) at a UTC instant (seconds since 1970): the IAU 1982 expression of
/// Aoki et al. (1982), in the form of Meeus (1998, eq. 12.4).
pub fn gmst(unix_s: f64) -> f64 {
    let jd = unix_s / 86400.0 + 2440587.5;
    let d = jd - 2451545.0;
    let t = d / 36525.0;
    let g = 280.46061837 + 360.98564736629 * d + 0.000387933 * t * t - t * t * t / 38_710_000.0;
    g.rem_euclid(360.0).to_radians()
}

/// The camera in the horizon frame (Kapali et al., 2025, Sec. 3.1, Fig. 6, Sec. 4.2.2): from the catalogue attitude,
/// the time and the site, where the zenith lies in the lens frame.
#[derive(Clone, Debug, Serialize)]
pub struct HorizonAttitude {
    pub utc_s: f64,
    pub lat_deg: f64,
    pub lon_deg: f64,
    pub site_from: String,
    pub time_from: String,
    /// Angle of the lens axis from the zenith, and the azimuth it leans toward (from north toward east), deg.
    pub tilt_deg: f64,
    pub tilt_az_deg: f64,
    /// Azimuth of image-up (from north toward east), deg: the yaw.
    pub yaw_deg: f64,
    /// Tilt toward the visible pole (deg): the error it puts into the camera-up latitude.
    pub tilt_toward_pole_deg: f64,
    /// Zenith in the lens frame.
    pub zenith: V3,
}

/// Horizon-frame attitude from the catalogue attitude `rot` (equatorial of the catalogue epoch to lens frame),
/// `mirrored` as in the catalogue fit, a UTC instant and the site (deg, east positive).
pub fn horizon_attitude(rot: &[V3; 3], mirrored: bool, utc_s: f64, lat_deg: f64, lon_deg: f64) -> HorizonAttitude {
    let lst = gmst(utc_s) + lon_deg.to_radians();
    let phi = lat_deg.to_radians();
    let z_eq = [phi.cos() * lst.cos(), phi.cos() * lst.sin(), phi.sin()];
    let z = normalize(mat_v(rot, hyp_vec(z_eq, mirrored)));
    let ncp = normalize(mat_v(rot, hyp_vec([0.0, 0.0, 1.0], mirrored)));
    let horiz = |v: V3| -> V3 { normalize([v[0] - dot(v, z) * z[0], v[1] - dot(v, z) * z[1], v[2] - dot(v, z) * z[2]]) };
    let north = horiz(ncp);
    let east = cross(north, z);
    let az = |v: V3| -> f64 {
        let h = horiz(v);
        dot(h, east).atan2(dot(h, north)).to_degrees().rem_euclid(360.0)
    };
    let axis = [0.0, 0.0, 1.0];
    let tilt = angle(axis, z).to_degrees();
    let tilt_az = az(axis);
    // the visible pole: north above the horizon of a northern site
    let pole_az = if lat_deg >= 0.0 { 0.0 } else { 180.0 };
    HorizonAttitude {
        utc_s,
        lat_deg,
        lon_deg,
        site_from: String::new(),
        time_from: String::new(),
        tilt_deg: tilt,
        tilt_az_deg: tilt_az,
        yaw_deg: az([0.0, -1.0, 0.0]),
        tilt_toward_pole_deg: tilt * (tilt_az - pole_az).to_radians().cos(),
        zenith: z,
    }
}

/// Camera attitude (equatorial to camera) and the turn per frame.
#[derive(Clone, Debug)]
struct Att {
    rot: [V3; 3],
    /// Turn per frame about the pole axis taken along the fitted axis (stars from heads of many frames).
    rate: f64,
    /// Stars from one frame: the times of the other frames and the turn of the sky at each, fitted one by one, since
    /// the time between frames need not be even.
    times: Vec<f64>,
    turns: Vec<f64>,
}

#[derive(Clone, Debug)]
struct Calib {
    att: Att,
    proj: Proj,
    pairs: Vec<(usize, usize)>,
    per_star_px: Vec<f64>,
    gate: f64,
}

/// Polar coordinates about a pole: distance p and angle h in the basis (e1, e2 = pole x e1).
fn polar(v: V3, pole: V3, e1: V3, e2: V3) -> (f64, f64) {
    (angle(v, pole), dot(v, e2).atan2(dot(v, e1)))
}

fn wrap(a: f64) -> f64 {
    (a + PI).rem_euclid(TAU) - PI
}

/// Distance on the plane of an azimuthal equidistant map about the pole, radians.
fn plane_d(p1: f64, h1: f64, p2: f64, h2: f64) -> f64 {
    (p1 * p1 + p2 * p2 - 2.0 * p1 * p2 * (h1 - h2).cos()).max(0.0).sqrt()
}

/// Match tolerance on the polar plane at a distance p from the pole: (radians, share of p).
type Tol = (f64, f64);

fn tol_of(t: Tol, p: f64) -> f64 {
    t.0 + t.1 * p
}

/// Greedy one-to-one match on the polar plane at angle offset th and scale sc.
fn polar_match(obs: &[(f64, f64)], cat: &[(f64, f64)], th: f64, sc: f64, t: Tol) -> Vec<(usize, usize, f64)> {
    let mut cand = vec![];
    for (i, &(p, h)) in obs.iter().enumerate() {
        for (j, &(pc, hc)) in cat.iter().enumerate() {
            let d = plane_d(p, h, pc * sc, hc + th);
            if d < tol_of(t, p) {
                cand.push((d, i, j));
            }
        }
    }
    greedy(cand, obs.len(), cat.len())
}

/// One-to-one pairs from candidates (cost, i, j), lowest cost first.
fn greedy(mut cand: Vec<(f64, usize, usize)>, ni: usize, nj: usize) -> Vec<(usize, usize, f64)> {
    cand.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut ui, mut uj) = (vec![false; ni], vec![false; nj]);
    let mut out = vec![];
    for (d, i, j) in cand {
        if !ui[i] && !uj[j] {
            ui[i] = true;
            uj[j] = true;
            out.push((i, j, d));
        }
    }
    out
}

/// Vote over the angle about the pole and a scale of the polar distance (0.70 to 1.44); the best match.
/// Candidates (pairs, angle, scale), the largest first, one per distinct angle and scale.
/// `cat` is sorted brightest first; at each scale the `nc` brightest catalogue stars inside the observed range vote,
/// so that every scale sees the same density of catalogue stars.
fn vote(obs: &[(f64, f64)], cat_all: &[(f64, f64)], nc: usize, t: Tol) -> Vec<(Vec<(usize, usize, f64)>, f64, f64)> {
    let nb = 720;
    let mut all: Vec<(Vec<(usize, usize, f64)>, f64, f64)> = vec![];
    let pmax = obs.iter().map(|o| o.0).fold(0.0, f64::max);
    for si in 0..=37 {
        let sc = 0.70 + 0.02 * si as f64;
        let idx: Vec<usize> = (0..cat_all.len()).filter(|&j| cat_all[j].0 * sc <= pmax + tol_of(t, pmax)).take(nc).collect();
        let cat: Vec<(f64, f64)> = idx.iter().map(|&j| cat_all[j]).collect();
        let cat = &cat[..];
        let mut bins = vec![0f64; nb];
        for &(p, h) in obs {
            if p < 2f64.to_radians() {
                continue;
            }
            for &(pc, hc) in cat {
                let tol = tol_of(t, p);
                if (p - pc * sc).abs() > tol {
                    continue;
                }
                let half = (tol / p.sin().max(0.05)).min(0.3);
                let c = wrap(h - hc);
                let (b0, b1) = (((c - half + PI) / TAU * nb as f64).floor() as isize, ((c + half + PI) / TAU * nb as f64).floor() as isize);
                for b in b0..=b1 {
                    bins[b.rem_euclid(nb as isize) as usize] += 1.0;
                }
            }
        }
        let mut order: Vec<usize> = (0..nb).collect();
        order.sort_by(|a, b| bins[*b].total_cmp(&bins[*a]));
        for &b in order.iter().take(4) {
            let mut th = (b as f64 + 0.5) / nb as f64 * TAU - PI;
            let mut sc2 = sc;
            let mut m = polar_match(obs, cat, th, sc2, t);
            // refine the angle and the scale on the matched pairs, then match again
            for _ in 0..3 {
                if m.len() < 3 {
                    break;
                }
                let (mut sx, mut sy, mut num, mut den) = (0.0, 0.0, 0.0, 0.0);
                for &(i, j, _) in &m {
                    let d = wrap(obs[i].1 - cat[j].1 - th);
                    let wgt = obs[i].0.sin();
                    sx += wgt * d.cos();
                    sy += wgt * d.sin();
                    num += obs[i].0 * cat[j].0;
                    den += cat[j].0 * cat[j].0;
                }
                th = wrap(th + sy.atan2(sx));
                sc2 = (num / den).clamp(0.6, 1.6);
                m = polar_match(obs, cat, th, sc2, t);
            }
            if m.len() >= 3 {
                all.push((m.into_iter().map(|(i, j, d)| (i, idx[j], d)).collect(), th, sc2));
            }
        }
    }
    all.sort_by(|a, b| b.0.len().cmp(&a.0.len()));
    let mut out: Vec<(Vec<(usize, usize, f64)>, f64, f64)> = vec![];
    for c in all {
        if !out.iter().any(|o| wrap(o.1 - c.1).abs() < 3f64.to_radians() && (o.2 - c.2).abs() < 0.05) {
            out.push(c);
        }
    }
    out
}

/// Direction of catalogue star c (hypothesis vector) at time t; `rate` is the turn per frame about the pole axis taken
/// along the fitted axis.
fn at_time(att: &Att, q: V3, inp: &Input, c: V3, t: f64) -> V3 {
    let v0 = mat_v(&att.rot, c);
    let ax = mat_v(&att.rot, q);
    let ax = if dot(ax, inp.s) >= 0.0 { ax } else { scale(ax, -1.0) };
    let turn = att.times.iter().position(|&x| x == t).map_or(att.rate * (t - inp.t_ref), |i| att.turns[i]);
    rotate(v0, ax, turn)
}

/// Members of a star used in the fits: up to 16, spread over time.
fn samples(o: &ObsStar) -> Vec<(f64, f64, f64)> {
    let n = o.members.len();
    let k = 16.min(n);
    (0..k).map(|i| o.members[i * n / k]).collect()
}

/// Shared data of the fits of one hypothesis.
struct Ctx<'a> {
    inp: &'a Input<'a>,
    obs: &'a [ObsStar],
    cat: &'a [CatStar],
    mirrored: bool,
    q: V3,
    /// True when the stars carry heads from many frames; else the stars come from the reference frame and `dots`
    /// holds the dots of other frames.
    multi: bool,
    dots: &'a [(f64, PointGrid)],
}

/// Positions (time, x, y) of the footage star i used for catalogue star j: its heads, or (one frame) its position
/// and the nearest dot within `gate` of the prediction in each other frame (None: misses counted as infinite;
/// Some(false): left out).
fn star_samples(cx: &Ctx, i: usize, j: usize, att: &Att, proj: &Proj, gate: Option<f64>, keep_missing: bool) -> Vec<(f64, f64, f64, bool)> {
    let o = &cx.obs[i];
    if cx.multi {
        return samples(o).into_iter().map(|(t, x, y)| (t, x, y, true)).collect();
    }
    let mut v = vec![(cx.inp.t_ref, o.px.0, o.px.1, true)];
    let Some(gate) = gate else { return v };
    let c = hyp_vec(cx.cat[j].v, cx.mirrored);
    for (t, g) in cx.dots {
        let hit = proj.pix(at_time(att, cx.q, cx.inp, c, *t)).and_then(|p| g.nearest(p.0, p.1, gate));
        match hit {
            Some((_, x, y)) => v.push((*t, x, y, true)),
            None if keep_missing => v.push((*t, 0.0, 0.0, false)),
            None => {}
        }
    }
    v
}

/// Fits the attitude and the lens to matched pairs. Parameters: rotation vector (3), turn per frame, cx, cy, k, b;
/// `free` lists the ones fitted.
fn fit_attitude(cx: &Ctx, att0: &Att, proj0: Proj, pairs: &[(usize, usize)], free: &[usize], gate: Option<f64>) -> Option<(Proj, Att)> {
    let data: Vec<(V3, f64, f64, f64)> = pairs
        .iter()
        .flat_map(|&(i, j)| {
            star_samples(cx, i, j, att0, &proj0, gate, false)
                .into_iter()
                .map(move |(t, x, y, _)| (hyp_vec(cx.cat[j].v, cx.mirrored), t, x, y))
        })
        .collect();
    let nl = 4 + proj0.vector().len();
    let mut free: Vec<usize> = free
        .iter()
        .copied()
        .filter(|&i| i < 4 || matches!(proj0, Proj::Radial(..) | Proj::Aspect(..)))
        .filter(|&i| i != 3 || cx.multi)
        .collect();
    if !cx.multi && gate.is_some() {
        // the turn of each other frame that holds a matched star
        for (n, &t) in att0.times.iter().enumerate() {
            if data.iter().filter(|d| d.1 == t).count() >= 3 {
                free.push(nl + n);
            }
        }
    }
    if data.len() * 2 < free.len() + 2 {
        return None;
    }
    let mut full = vec![0.0, 0.0, 0.0, att0.rate];
    full.extend(proj0.vector());
    full.extend(att0.turns.iter().copied());
    let mk = |x: &[f64]| Att {
        rot: mat_mul(&rotvec([x[0], x[1], x[2]]), &att0.rot),
        rate: x[3],
        times: att0.times.clone(),
        turns: x[nl..].to_vec(),
    };
    let expand = |q: &[f64]| {
        let mut x = full.clone();
        for (n, &i) in free.iter().enumerate() {
            x[i] = q[n];
        }
        x
    };
    let res = |q: &[f64]| -> Vec<f64> {
        let x = expand(q);
        let att = mk(&x);
        let proj = proj0.with(&x[..nl]);
        let mut r = Vec::with_capacity(data.len() * 2);
        for &(c, t, ox, oy) in &data {
            match proj.pix(at_time(&att, cx.q, cx.inp, c, t)) {
                Some((px, py)) => {
                    r.push(px - ox);
                    r.push(py - oy);
                }
                None => {
                    r.push(1e3);
                    r.push(1e3);
                }
            }
        }
        r
    };
    let q0: Vec<f64> = free.iter().map(|&i| full[i]).collect();
    let f_scale = (cx.inp.side / 1024.0).max(1.0);
    let sol = lm::solve_opts(
        res,
        &q0,
        lm::Opts {
            soft_l1: Some(f_scale),
            jac_scale: true,
        },
    );
    let x = expand(&sol.x);
    let proj = proj0.with(&x[..nl]);
    if let Proj::Radial(f) | Proj::Aspect(f, _) = proj {
        if !(f.k > 0.0) || f.model.params().iter().any(|p| !p.is_finite() || p.abs() > 5.0) {
            return None;
        }
    }
    if let Proj::Aspect(_, a) = proj {
        if !(0.5..2.0).contains(&a) {
            return None;
        }
    }
    Some((proj, mk(&x)))
}

trait Median {
    fn pipe_median(self) -> f64;
}

impl Median for Vec<f64> {
    fn pipe_median(mut self) -> f64 {
        if self.is_empty() {
            return f64::NAN;
        }
        self.sort_by(|a, b| a.total_cmp(b));
        self[self.len() / 2]
    }
}

/// Match every star of the footage to the catalogue under a fitted attitude and lens: the prediction at the reference
/// frame within `gate` pixels, then the median miss over the heads of the star below `gate`.
/// Only the `nobs` brightest stars of the footage take part (the list is sorted brightest first).
fn match_all(cx: &Ctx, att: &Att, proj: &Proj, gate: f64, nobs: usize) -> Vec<(usize, usize, f64)> {
    let (w, h) = (cx.inp.w as f64, cx.inp.h as f64);
    let preds: Vec<Option<(f64, f64)>> = cx
        .cat
        .iter()
        .map(|c| {
            let v = at_time(att, cx.q, cx.inp, hyp_vec(c.v, cx.mirrored), cx.inp.t_ref);
            if let Proj::Radial(_) | Proj::Aspect(..) = proj {
                if v[2] < -0.2 {
                    return None;
                }
            }
            proj.pix(v).filter(|p| p.0 >= -40.0 && p.1 >= -40.0 && p.0 < w + 40.0 && p.1 < h + 40.0)
        })
        .collect();
    // grid of the predictions for a quick lookup; the position at the reference frame of a star built from heads of
    // many frames carries the turn of the first fit, so the first gate is wider for it
    let pre = if cx.multi { gate.max(12.0 * cx.inp.side / 1024.0) } else { gate };
    let cell = pre.max(1.0);
    let mut grid: std::collections::HashMap<(i64, i64), Vec<usize>> = std::collections::HashMap::new();
    for (j, p) in preds.iter().enumerate() {
        if let Some(p) = p {
            grid.entry(((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64)).or_default().push(j);
        }
    }
    let mut cand = vec![];
    for (i, o) in cx.obs.iter().enumerate().take(nobs) {
        let (gx, gy) = ((o.px.0 / cell).floor() as i64, (o.px.1 / cell).floor() as i64);
        for dy in -1..=1 {
            for dx in -1..=1 {
                for &j in grid.get(&(gx + dx, gy + dy)).map_or(&[][..], |v| &v[..]) {
                    let p = preds[j].unwrap();
                    if (p.0 - o.px.0).hypot(p.1 - o.px.1) > pre {
                        continue;
                    }
                    let c = hyp_vec(cx.cat[j].v, cx.mirrored);
                    let m = star_samples(cx, i, j, att, proj, Some(gate), true)
                        .iter()
                        .map(|&(t, x, y, ok)| {
                            if ok {
                                proj.pix(at_time(att, cx.q, cx.inp, c, t)).map_or(f64::INFINITY, |(px, py)| (px - x).hypot(py - y))
                            } else {
                                f64::INFINITY
                            }
                        })
                        .collect::<Vec<_>>()
                        .pipe_median();
                    if m < gate {
                        cand.push((m + 0.02 * cx.cat[j].vmag * gate, i, j));
                    }
                }
            }
        }
    }
    greedy(cand, cx.obs.len(), cx.cat.len())
}

/// Misses of every head of the matched stars: pixels (detection grid), arcminutes, and the median per star.
fn misses(cx: &Ctx, att: &Att, proj: &Proj, pairs: &[(usize, usize)], gate: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (mut px, mut am, mut per) = (vec![], vec![], vec![]);
    for &(i, j) in pairs {
        let c = hyp_vec(cx.cat[j].v, cx.mirrored);
        let mut mine = vec![];
        let pts: Vec<(f64, f64, f64)> = if cx.multi {
            cx.obs[i].members.clone()
        } else {
            star_samples(cx, i, j, att, proj, Some(gate), false).into_iter().map(|(t, x, y, _)| (t, x, y)).collect()
        };
        for (t, x, y) in pts {
            let v = at_time(att, cx.q, cx.inp, c, t);
            if let Some((ppx, ppy)) = proj.pix(v) {
                let d = (ppx - x).hypot(ppy - y);
                px.push(d);
                mine.push(d);
                am.push(angle(proj.ray(x, y), v).to_degrees() * 60.0);
            }
        }
        per.push(mine.pipe_median());
    }
    (px, am, per)
}

/// Runs one hypothesis: vote, attitude and lens fit, and rounds of matching every star and fitting again.
fn run_hyp(cx: &Ctx, tops: &[Vec<usize>], south: bool) -> Hypothesis {
    let (inp, obs, cat, mirrored, q) = (cx.inp, cx.obs, cx.cat, cx.mirrored, cx.q);
    let pole = inp.pole;
    let e1 = perp(pole);
    let e2 = cross(pole, e1);
    let a: V3 = [1.0, 0.0, 0.0];
    let b = cross(q, a);
    let agrees = inp.south.map(|s| south == (s != mirrored));
    let mut hyp = Hypothesis {
        pole: if south { "south" } else { "north" },
        mirrored,
        matched: 0,
        vote: 0,
        median_px: None,
        median_arcmin: None,
        agrees_with_rotation: agrees,
        fit: None,
    };
    // the vote over the brightest stars (all, and those near the pole); the five largest candidates are refined
    let mut cands: Vec<(Vec<(usize, usize)>, f64, f64)> = vec![];
    for top in tops {
        if top.len() < 3 {
            continue;
        }
        let op: Vec<(f64, f64)> = top.iter().map(|&i| polar(obs[i].v, pole, e1, e2)).collect();
        let pmax = op.iter().map(|o| o.0).fold(0.0, f64::max) * 1.45 + 3f64.to_radians();
        let mut cidx: Vec<usize> = (0..cat.len()).filter(|&j| angle(hyp_vec(cat[j].v, mirrored), q) <= pmax).collect();
        cidx.sort_by(|x, y| cat[*x].vmag.total_cmp(&cat[*y].vmag));
        cidx.truncate(1000);
        let cp: Vec<(f64, f64)> = cidx
            .iter()
            .map(|&j| {
                let c = hyp_vec(cat[j].v, mirrored);
                (angle(c, q), dot(c, b).atan2(dot(c, a)))
            })
            .collect();
        // a tight tolerance for a lens the fit got right, a loose one for a lens it got wrong
        for t in [(0.5f64.to_radians(), 0.015), (1f64.to_radians(), 0.05)] {
            cands.extend(
                vote(&op, &cp, (2 * top.len()).max(40), t)
                    .into_iter()
                    .take(4)
                    .map(|(m, th, sc)| (m.iter().map(|&(i, j, _)| (top[i], cidx[j])).collect::<Vec<_>>(), th, sc)),
            );
        }
    }
    cands.sort_by(|x, y| y.0.len().cmp(&x.0.len()));
    hyp.vote = cands.first().map_or(0, |c| c.0.len());
    let mut best: Option<(Vec<(usize, usize)>, Calib)> = None;
    for (pairs, th, sc) in cands.into_iter() {
        if let Some(r) = refine(cx, pairs, th, sc, (e1, e2, a, b)) {
            if best.as_ref().is_none_or(|bb| r.0.len() > bb.0.len()) {
                best = Some(r);
            }
            // a candidate this large is not chance; the rest need not be tried
            if best.as_ref().is_some_and(|bb| bb.0.len() >= 150) {
                break;
            }
        }
    }
    let Some((fin, calib)) = best else { return hyp };
    let (px, am, _) = misses(cx, &calib.att, &calib.proj, &fin, calib.gate);
    hyp.matched = fin.len();
    if !px.is_empty() {
        hyp.median_px = Some(px.pipe_median() * inp.factor);
        hyp.median_arcmin = Some(am.pipe_median());
    }
    hyp.fit = Some(calib);
    hyp
}

/// From a vote candidate: rounds of fitting the attitude and the lens and matching every star; the final pairs.
fn refine(cx: &Ctx, mut pairs: Vec<(usize, usize)>, th: f64, sc: f64, basis: (V3, V3, V3, V3)) -> Option<(Vec<(usize, usize)>, Calib)> {
    let (inp, q, pole) = (cx.inp, cx.q, cx.inp.pole);
    let (e1, e2, a, b) = basis;
    let u1 = add(scale(e1, th.cos()), scale(e2, th.sin()));
    let u2 = cross(pole, u1);
    let rate = inp.a / inp.step as f64;
    let times: Vec<f64> = cx.dots.iter().map(|d| d.0).collect();
    let turns = times.iter().map(|t| rate * (t - inp.t_ref)).collect();
    let mut att = Att {
        rot: basis_rot(a, b, q, u1, u2, pole),
        rate,
        times,
        turns,
    };
    let mut proj = Proj::from_cam(&inp.cam);
    if let Proj::Radial(f) = &mut proj {
        // the vote's scale of the polar distance, as a first change of the lens scale
        f.k *= sc;
    }
    let u = (inp.side / 1024.0).max(0.5);
    // (gate px on the detection grid, parameters fitted before the match)
    // (gate, stage, brightest stars taken)
    let rounds: [(f64, usize, usize); 7] = [
        (12.0, 0, 150),
        (8.0, 1, 400),
        (5.0, 1, usize::MAX),
        (3.0, 2, usize::MAX),
        (2.5, 2, usize::MAX),
        (2.5, 2, usize::MAX),
        (2.5, 2, usize::MAX),
    ];
    let mut gate = 2.5 * u;
    let n = 7 + proj.vector().len().saturating_sub(3);
    for (g, stage, nobs) in rounds {
        // first the attitude and the scale, then the centre and the turn, then the rule's extras once enough stars match
        let free: Vec<usize> = match stage {
            0 => vec![0, 1, 2, 3, 6],
            1 => (0..7).collect(),
            _ => (0..n).filter(|&i| i < 7 || pairs.len() >= 15).collect(),
        };
        if stage == 1 && !cx.multi && g == 8.0 {
            att.turns = find_turns(cx, &att, &proj, &pairs, gate);
        }
        let Some((p2, a2)) = fit_attitude(cx, &att, proj, &pairs, &free, (stage > 0).then_some(gate)) else {
            break;
        };
        let m = match_all(cx, &a2, &p2, (g * u).max(1.5), nobs);
        if m.len() < 3 {
            break;
        }
        (proj, att, gate) = (p2, a2, (g * u).max(1.5));
        pairs = m.iter().map(|&(i, j, _)| (i, j)).collect();
    }
    let fin: Vec<(usize, usize)> = match_all(cx, &att, &proj, gate, usize::MAX).iter().map(|&(i, j, _)| (i, j)).collect();
    let (_, _, per) = misses(cx, &att, &proj, &fin, gate);
    Some((
        fin.clone(),
        Calib {
            att,
            proj,
            pairs: fin,
            per_star_px: per,
            gate,
        },
    ))
}

/// Turn of the sky at each other frame: a search around the turn from the fitted rate (up to 15 degrees either way in
/// steps of 0.2 degrees, then 0.05 degrees about the best) for the turn that puts the most of the first 60 matched
/// stars on a dot of that frame.
fn find_turns(cx: &Ctx, att: &Att, proj: &Proj, pairs: &[(usize, usize)], gate: f64) -> Vec<f64> {
    let pairs = &pairs[..pairs.len().min(60)];
    cx.dots
        .iter()
        .enumerate()
        .map(|(n, (t, g))| {
            let t0 = att.turns[n];
            let mut best = (0usize, t0);
            let coarse = (-75..=75).map(|k| t0 + k as f64 * 0.2f64.to_radians()).collect::<Vec<_>>();
            for pass in 0..2 {
                let c0 = best.1;
                let trials: Vec<f64> = if pass == 0 {
                    coarse.clone()
                } else {
                    (-4..=4).map(|k| c0 + k as f64 * 0.05f64.to_radians()).collect()
                };
                for turn in trials {
                    let mut a = att.clone();
                    a.turns[n] = turn;
                    let hits = pairs
                        .iter()
                        .filter(|&&(_, j)| {
                            proj.pix(at_time(&a, cx.q, cx.inp, hyp_vec(cx.cat[j].v, cx.mirrored), *t))
                                .and_then(|p| g.nearest(p.0, p.1, gate))
                                .is_some()
                        })
                        .count();
                    if hits > best.0 || (hits == best.0 && (turn - t0).abs() < (best.1 - t0).abs()) {
                        best = (hits, turn);
                    }
                }
            }
            best.1
        })
        .collect()
}

/// Star identification from the heads of the fit, or from one frame of footage without trails.
pub fn identify(inp: &Input) -> Option<StarId> {
    let t0 = std::time::Instant::now();
    let cat = catalog(inp.epoch);
    let (mut obs, multi, dots) = match &inp.frame {
        Some((img, others)) => {
            let (o, g) = frame_stars(inp, img, others);
            (o, false, g)
        }
        None => (observed(inp), true, vec![]),
    };
    if obs.len() < 5 {
        return None;
    }
    obs.sort_by(|a, b| b.flux.total_cmp(&a.flux));
    let pole = inp.pole;
    let near: Vec<usize> = (0..obs.len()).filter(|&i| angle(obs[i].v, pole) < 35f64.to_radians()).take(40).collect();
    let tops = vec![(0..obs.len().min(40)).collect::<Vec<usize>>(), near];
    let mut hyps = vec![];
    for (south, mirrored) in [(false, false), (false, true), (true, false), (true, true)] {
        let q: V3 = if south { [0.0, 0.0, -1.0] } else { [0.0, 0.0, 1.0] };
        let cx = Ctx {
            inp,
            obs: &obs,
            cat: &cat,
            mirrored,
            q,
            multi,
            dots: &dots,
        };
        hyps.push(run_hyp(&cx, &tops, south));
    }
    let mut order: Vec<usize> = (0..4).collect();
    order.sort_by(|&x, &y| hyps[y].matched.cmp(&hyps[x].matched).then(hyps[y].vote.cmp(&hyps[x].vote)));
    let (best, second) = (order[0], order[1]);
    let (nb, ns) = (hyps[best].matched, hyps[second].matched);
    let clear = nb >= 8 && nb >= 2 * ns.max(1);
    let hb = &hyps[best];
    let (mirrored, south) = (hb.mirrored, hb.pole == "south");
    let q: V3 = if south { [0.0, 0.0, -1.0] } else { [0.0, 0.0, 1.0] };
    let cx = Ctx {
        inp,
        obs: &obs,
        cat: &cat,
        mirrored,
        q,
        multi,
        dots: &dots,
    };
    let mut matched = vec![];
    let mut lens = vec![];
    let (mut axis_ra, mut axis_dec, mut pole_axis) = (None, None, None);
    let mut best_rot: Option<[V3; 3]> = None;
    let mut planets_masked: Vec<String> = vec![];
    if let Some(mut f) = hb.fit.clone() {
        // planets circle the pole too: a footage star at a planet takes no catalogue star (Kapali et al., 2025, Sec. 4.2.1)
        if let Some(utc) = inp.utc {
            let pp: Vec<(&str, (f64, f64))> = planets(utc, inp.epoch).into_iter().filter_map(|(n, v)| f.proj.pix(mat_v(&f.att.rot, hyp_vec(v, mirrored))).map(|p| (n, p))).collect();
            let near = |i: usize| pp.iter().find(|(_, p)| (p.0 - obs[i].px.0).hypot(p.1 - obs[i].px.1) < 3.0 * f.gate);
            let kept: Vec<(usize, usize)> = f.pairs.iter().copied().filter(|&(i, _)| near(i).is_none()).collect();
            planets_masked = f.pairs.iter().filter_map(|&(i, j)| near(i).map(|(n, _)| format!("{n} (not {})", cat[j].name))).collect();
            if kept.len() < f.pairs.len() && kept.len() >= 8 {
                let free: Vec<usize> = (0..4 + f.proj.vector().len()).collect();
                if let Some((p2, a2)) = fit_attitude(&cx, &f.att, f.proj, &kept, &free, Some(f.gate)) {
                    let (_, _, per) = misses(&cx, &a2, &p2, &kept, f.gate);
                    f = Calib { att: a2, proj: p2, pairs: kept, per_star_px: per, gate: f.gate };
                }
            }
        }
        for (n, &(i, j)) in f.pairs.iter().enumerate() {
            let c = &cat[j];
            matched.push(MatchedStar {
                name: c.name.clone(),
                hr: c.hr,
                vmag: c.vmag,
                x: obs[i].px.0 * inp.factor,
                y: obs[i].px.1 * inp.factor,
                miss_px: f.per_star_px[n] * inp.factor,
            });
        }
        matched.sort_by(|a, b| a.vmag.total_cmp(&b.vmag));
        // the lens axis on the sky: back through the attitude, and un-mirrored
        best_rot = Some(f.att.rot);
        let (ra, dec) = ra_dec(hyp_vec(mat_tv(&f.att.rot, [0.0, 0.0, 1.0]), mirrored));
        axis_ra = Some(ra.to_degrees());
        axis_dec = Some(dec.to_degrees());
        pole_axis = Some(angle(mat_v(&f.att.rot, q), [0.0, 0.0, 1.0]).to_degrees());
        if let (Proj::Radial(fc), false) = (f.proj, inp.decide_only) {
            // each lens rule from up to 200 matched stars spread over the list; the misses over all of them
            let n = f.pairs.len();
            let sub: Vec<(usize, usize)> = (0..n.min(200)).map(|i| f.pairs[i * n / n.min(200)]).collect();
            let thm = f
                .pairs
                .iter()
                .map(|&(i, _)| angle(f.proj.ray(obs[i].px.0, obs[i].px.1), [0.0, 0.0, 1.0]))
                .collect::<Vec<_>>()
                .pipe_median();
            // every catalogue rule, then the four-term polynomial with the aspect free (Kapali et al., 2025, Eq. 1, Sec. 4.1.1)
            let cands: Vec<(Lens, bool)> = Lens::CATALOG.iter().map(|&l| (l, false)).chain([(Lens::CATALOG[7], true)]).collect();
            for (rule, asp) in cands {
                let base = Fisheye { k: fc.k * fc.model.fwd(thm) / rule.fwd(thm), model: rule, ..fc };
                let p0 = if asp { Proj::Aspect(base, 1.0) } else { Proj::Radial(base) };
                let free: Vec<usize> = (0..7 + rule.extra() + usize::from(asp)).collect();
                let Some((p, att)) = fit_attitude(&cx, &f.att, p0, &sub, &free, Some(f.gate)) else {
                    continue;
                };
                let (px, am, _) = misses(&cx, &att, &p, &f.pairs, f.gate);
                let (pf, aspect) = match p {
                    Proj::Radial(pf) => (pf, None),
                    Proj::Aspect(pf, a) => (pf, Some(a)),
                    _ => continue,
                };
                let mut s = px.clone();
                s.sort_by(|a, b| a.total_cmp(b));
                if s.is_empty() {
                    continue;
                }
                lens.push(LensCal {
                    model: pf.model,
                    cx: pf.cx * inp.factor,
                    cy: pf.cy * inp.factor,
                    k: pf.k * inp.factor,
                    median_px: s[s.len() / 2] * inp.factor,
                    p90_px: s[s.len() * 9 / 10] * inp.factor,
                    median_arcmin: am.pipe_median(),
                    points: px.len(),
                    aspect,
                });
            }
        }
    }
    let lens_best = (0..lens.len()).min_by(|&a, &b| lens[a].median_px.total_cmp(&lens[b].median_px));
    let verdict = if !clear {
        format!(
            "no clear match (best: {} celestial pole, {}, {} stars; next: {} stars)",
            hb.pole,
            if hb.mirrored { "image mirrored" } else { "image not mirrored" },
            nb,
            ns
        )
    } else {
        format!("{} celestial pole, image {}, {} stars matched", hb.pole, if hb.mirrored { "mirrored" } else { "not mirrored" }, nb)
    };
    for h in hyps.iter_mut() {
        h.fit = None;
    }
    Some(StarId {
        hypotheses: hyps,
        best,
        clear,
        verdict,
        mirrored,
        south,
        stars_from: if multi {
            "heads of all frames, turned back to the reference frame".into()
        } else {
            format!("the reference frame, followed in {} other frames", dots.len())
        },
        stars_found: obs.len(),
        ref_frame: inp.t_ref as usize,
        epoch: inp.epoch,
        matched,
        lens,
        lens_best,
        axis_ra_deg: axis_ra,
        axis_dec_deg: axis_dec,
        rot: best_rot,
        planets_masked,
        pole_from_axis_deg: pole_axis,
        seconds: t0.elapsed().as_secs_f64(),
    })
}

/// The warning shown when the catalogue stars show a mirrored image that was not flipped.
pub fn mirror_warning(a: &crate::pipeline::Analysis, sid: &StarId) -> Option<String> {
    (sid.clear && sid.mirrored && !a.mirrored).then(|| {
        "The catalog stars show a mirrored image: the pole in view and the latitude sign from the sense of rotation are reversed. Run again with --mirrored (window: \"mirrored\") to flip the frames.".to_string()
    })
}

/// Footage-only values next to the values from the catalogue stars: (quantity, footage only, catalog stars, difference).
pub fn comparison(a: &crate::pipeline::Analysis, sid: &StarId) -> Vec<[String; 4]> {
    let mut rows = vec![];
    let pole_f = match a.sky.south {
        _ if !a.no_verdict.is_empty() => "not established",
        Some(true) => "south",
        Some(false) => "north",
        None => "not known",
    };
    let pole_s = if sid.south { "south" } else { "north" };
    rows.push(["Pole in view".into(), if a.no_verdict.is_empty() { format!("{pole_f} (sense of rotation)") } else { pole_f.into() }, pole_s.into(), if !a.no_verdict.is_empty() { "-".into() } else if pole_f == pole_s { "same".into() } else { "differs".into() }]);
    rows.push([
        "Image mirrored".into(),
        if a.mirrored { "flipped by you".into() } else { "not known from the motion".into() },
        if sid.mirrored { "yes".into() } else { "no".into() },
        String::new(),
    ]);
    let fl = a.lens_chosen.and_then(|i| a.lenses.get(i));
    let sl = sid.lens_best.and_then(|i| sid.lens.get(i));
    if let (Some(f), Some(st)) = (fl, sl) {
        rows.push(["Lens rule".into(), f.model.name().into(), st.model.name().into(), if f.model.same_rule(st.model) { "same".into() } else { "differs".into() }]);
        rows.push(["Lens centre cx, cy (px)".into(), format!("{:.1}, {:.1}", f.cx, f.cy), format!("{:.1}, {:.1}", st.cx, st.cy), format!("{:.1} px apart", (f.cx - st.cx).hypot(f.cy - st.cy))]);
        rows.push(["Lens scale k (px)".into(), format!("{:.1}", f.k), format!("{:.1}", st.k), format!("{:+.1}", st.k - f.k)]);
    }
    if let Some(p) = sid.pole_from_axis_deg {
        rows.push(["Pole from the lens axis".into(), format!("{:.2}°", a.pole_axis_deg), format!("{p:.2}°"), format!("{:+.2}°", p - a.pole_axis_deg)]);
    }
    if let (Some(e), Some(d)) = (&a.lat_est, sid.axis_dec_deg) {
        let f = |x: f64| format!("{:.2}° {}", x.abs(), if x < 0.0 { "S" } else { "N" });
        rows.push(["Latitude, camera pointed straight up".into(), f(e.deg), format!("{} (Dec of the lens axis)", f(d)), format!("{:+.2}°", d - e.deg)]);
    }
    rows
}

/// The check as JSON: the result, the comparison with the footage-only values and the warning.
pub fn check_json(a: &crate::pipeline::Analysis, sid: &StarId) -> serde_json::Value {
    let rows: Vec<serde_json::Value> = comparison(a, sid).iter().map(|r| serde_json::json!({"quantity": r[0], "footage_only": r[1], "catalog_stars": r[2], "difference": r[3]})).collect();
    serde_json::json!({"result": sid, "comparison": rows, "warning": mirror_warning(a, sid)})
}

/// The results section "Check against catalog stars".
pub fn section(a: &crate::pipeline::Analysis, sid: &StarId) -> crate::results::Section {
    use crate::results::{Block, Section, Src};
    let t = |x: String| (x, Src::Text);
    let m = |x: String| (x, Src::Measured);
    let d = |x: String| (x, Src::Derived);
    let mut blocks = vec![];
    if let Some(w) = mirror_warning(a, sid) {
        blocks.push(Block::Sentence(vec![(w, Src::Derived)]));
    }
    blocks.push(Block::Rows(vec![
        ("Result".into(), vec![d(sid.verdict.clone())]),
        ("Stars found".into(), vec![m(format!("{} ({})", sid.stars_found, sid.stars_from))]),
        ("Brightest matched".into(), vec![d(sid.matched.iter().take(10).map(|s| s.name.clone()).collect::<Vec<_>>().join(", "))]),
        (
            "Mean miss".into(),
            match mean_miss(sid) {
                Some(mm) => vec![d(format!("{mm:.2} px")), t(format!(" over {} matched stars (the mean Euclidean error of Kapali et al., 2025, Sec. 6)", sid.matched.len()))],
                None => vec![t("-".into())],
            },
        ),
    ]));
    if !sid.planets_masked.is_empty() {
        blocks.push(Block::Rows(vec![("Planets left out".into(), vec![d(sid.planets_masked.join(", ")), t("; the attitude was fitted again without them".into())])]));
    }
    if let Some(h) = &a.horizon_attitude {
        let mut rows = vec![
            ("Camera tilt".into(), vec![d(format!("{:.2}° from the zenith, leaning toward azimuth {:.1}°", h.tilt_deg, h.tilt_az_deg)), t(" (catalog stars, time and site)".into())]),
            ("Yaw".into(), vec![d(format!("{:.1}°", h.yaw_deg)), t(": azimuth of image-up, from north toward east".into())]),
            ("Tilt toward the pole".into(), vec![d(format!("{:+.2}°", h.tilt_toward_pole_deg)), t(": the camera-up latitude is off by about this much".into())]),
            ("Time, site".into(), vec![t(format!("{}; {:.4}°, {:.4}° ({})", h.time_from, h.lat_deg, h.lon_deg, h.site_from))]),
        ];
        if let Some(hz) = a.horizon.as_ref().filter(|z| z.good()) {
            rows.push(("Horizon tilt".into(), vec![m(format!("{:.2}° toward azimuth {:.1}°", hz.tilt_deg, hz.tilt_az_deg)), t(" (from the footage, see Horizon)".into())]));
        }
        if a.lat.up_warning.is_some() {
            rows.push(("Edge of the sky".into(), vec![t("the footage-only warning says the camera may not point straight up".into())]));
        }
        blocks.push(Block::Rows(rows));
    }
    blocks.push(Block::Table(
        vec!["quantity".into(), "footage only".into(), "catalog stars".into(), "difference".into()],
        comparison(a, sid).into_iter().map(|r| vec![t(r[0].clone()), m(r[1].clone()), d(r[2].clone()), t(r[3].clone())]).collect(),
        None,
    ));
    let hyp_rows = sid
        .hypotheses
        .iter()
        .map(|h| {
            vec![
                t(format!("{} pole, {}", h.pole, if h.mirrored { "mirrored" } else { "not mirrored" })),
                d(h.matched.to_string()),
                d(h.median_px.map_or("-".into(), |p| format!("{p:.2} px"))),
                t(match h.agrees_with_rotation {
                    Some(true) => "yes".into(),
                    Some(false) => "no".into(),
                    None => "-".into(),
                }),
            ]
        })
        .collect();
    blocks.push(Block::Table(vec!["hypothesis".into(), "stars matched".into(), "median miss".into(), "fits the sense of rotation".into()], hyp_rows, Some(sid.best)));
    let lens_rows = sid
        .lens
        .iter()
        .map(|c| vec![t(match c.aspect { Some(asp) => format!("{}, aspect {asp:.4}", c.model.name()), None => c.model.name().into() }), d(format!("{:.2} px", c.median_px)), d(format!("{:.1}'", c.median_arcmin)), d(format!("{:.1}, {:.1}", c.cx, c.cy)), d(format!("{:.1}", c.k))])
        .collect();
    let details = vec![
        Block::Table(vec!["lens rule".into(), "median miss".into(), "arcmin".into(), "cx, cy".into(), "k".into()], lens_rows, sid.lens_best),
        Block::Rows(vec![
            ("Catalog".into(), vec![t(format!("Yale Bright Star Catalogue, 5th revised edition, stars to V 5.5, precessed to {:.1}", sid.epoch))]),
            ("Reference frame".into(), vec![t(format!("frame {} of the clip, {:.1} s", sid.ref_frame + 1, sid.seconds))]),
        ]),
    ];
    Section {
        title: "Check against catalog stars".into(),
        what: "Real stars matched to a star catalogue. This check does not change the results above, which come from the footage alone.".into(),
        blocks,
        details,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planet_elements_place_the_sun() {
        // at J2000.0 (2000-01-01 12:00 UT) the Sun is near RA 281.3 deg, Dec -23.0 deg: the Earth's elements give it back
        let e = helio(&PLANETS[2].1, &PLANETS[2].2, 0.0);
        let eps = 23.43928f64.to_radians();
        let g = [-e[0], -e[1], -e[2]];
        let q = [g[0], g[1] * eps.cos() - g[2] * eps.sin(), g[1] * eps.sin() + g[2] * eps.cos()];
        let (ra, dec) = ra_dec(normalize(q));
        assert!((ra.to_degrees() - 281.3).abs() < 0.5 && (dec.to_degrees() + 23.0).abs() < 0.3, "{} {}", ra.to_degrees(), dec.to_degrees());
        assert_eq!(planets(946_728_000.0, 2000.0).len(), 5);
    }

    #[test]
    fn horizon_attitude_finds_the_tilt() {
        // GMST at J2000.0 (2000-01-01 12:00 UT) is 280.46061837 deg
        assert!((gmst(946_728_000.0).to_degrees() - 280.46061837).abs() < 1e-6);
        let (t, lat, lon) = (1_795_000_000.0, 40.0f64, -3.7f64);
        let lst = gmst(t) + lon.to_radians();
        let z = [lat.to_radians().cos() * lst.cos(), lat.to_radians().cos() * lst.sin(), lat.to_radians().sin()];
        let n0 = [-z[2] * z[0], -z[2] * z[1], 1.0 - z[2] * z[2]];
        let north = normalize(n0);
        let east = cross(north, z);
        // lens axis tipped 3 deg toward the east; image-up toward the north
        let tip = 3f64.to_radians();
        let ax = normalize(add(scale(z, tip.cos()), scale(east, tip.sin())));
        let yv = scale(normalize([north[0] - dot(north, ax) * ax[0], north[1] - dot(north, ax) * ax[1], north[2] - dot(north, ax) * ax[2]]), -1.0);
        let xv = cross(yv, ax);
        let rot = [xv, yv, ax];
        let h = horizon_attitude(&rot, false, t, lat, lon);
        assert!((h.tilt_deg - 3.0).abs() < 1e-6 && (h.tilt_az_deg - 90.0).abs() < 1e-4, "{h:?}");
        assert!(h.yaw_deg.min(360.0 - h.yaw_deg) < 1e-4 && h.tilt_toward_pole_deg.abs() < 1e-6, "{h:?}");
    }

    #[test]
    fn precession_moves_polaris_toward_the_pole() {
        let (ra, dec) = precess(37.95292f64.to_radians(), 89.26417f64.to_radians(), 2026.0);
        // Polaris is about 0.15 deg closer to the pole in 2026 than in 2000
        assert!(dec.to_degrees() > 89.37 && dec.to_degrees() < 89.42, "{}", dec.to_degrees());
        assert!(ra.to_degrees() > 40.0 && ra.to_degrees() < 50.0, "{}", ra.to_degrees());
        let c = catalog(2026.0);
        assert!(c.len() > 2800);
        assert!(c.iter().any(|s| s.name == "Achernar") && c.iter().any(|s| s.name == "Acrux") && c.iter().any(|s| s.name == "Polaris"));
    }

    /// Synthetic footage of catalogue stars: the pole `pole_dist` deg from the lens axis, one lens rule, the image
    /// mirrored left to right or not; heads of every frame (multi) or dot frames (single).
    fn synth(south: bool, mirrored: bool, model: Lens, dots: bool) -> (Vec<Vec<(f64, f64)>>, Input<'static>) {
        let (w, h) = (1024usize, 1024usize);
        let cam = Fisheye {
            cx: 512.0,
            cy: 512.0,
            k: 512.0 / model.fwd(80f64.to_radians()).max(1e-9),
            model,
        };
        let cat = catalog(2026.0);
        let q: V3 = if south { [0.0, 0.0, -1.0] } else { [0.0, 0.0, 1.0] };
        // attitude: the celestial pole 45 deg from the lens axis, turned 30 deg about the axis
        let p_cam = normalize([45f64.to_radians().sin() * 0.5f64.cos(), 45f64.to_radians().sin() * 0.5f64.sin(), 45f64.to_radians().cos()]);
        let u1 = perp(p_cam);
        let u2 = cross(p_cam, u1);
        let a: V3 = [1.0, 0.0, 0.0];
        let b = cross(q, a);
        let rot = basis_rot(a, b, q, rotate(u1, p_cam, 0.5), rotate(u2, p_cam, 0.5), p_cam);
        // the sky turns by a positive angle about the axis to the south celestial pole
        let scp = mat_v(&rot, [0.0, 0.0, -1.0]);
        let rate = 0.004;
        let nf = 60usize;
        let t_ref = 30.0;
        let flip = |p: (f64, f64)| {
            if mirrored {
                (2.0 * cam.cx - p.0, p.1)
            } else {
                p
            }
        };
        let at = |c: V3, t: f64| -> Option<(f64, f64)> {
            let v = rotate(mat_v(&rot, c), scp, rate * (t - t_ref));
            let (x, y, th) = cam.pix(v);
            (th < 80f64.to_radians() && x >= 0.0 && y >= 0.0 && x < w as f64 && y < h as f64).then(|| flip((x, y)))
        };
        let bright: Vec<&CatStar> = cat.iter().filter(|c| c.vmag <= 4.5).collect();
        let heads: Vec<Vec<(f64, f64)>> = (0..nf).map(|k| bright.iter().filter_map(|c| at(c.v, k as f64 + 1.0)).collect()).collect();
        let render = |t: f64| -> Vec<u8> {
            let mut img = vec![0u8; w * h];
            for c in &bright {
                if let Some((x, y)) = at(c.v, t) {
                    let amp = (250.0 * 10f64.powf(-0.25 * (c.vmag + 1.0))).clamp(30.0, 250.0) as u8;
                    for dy in -1i64..=1 {
                        for dx in -1i64..=1 {
                            let (xx, yy) = (x.round() as i64 + dx, y.round() as i64 + dy);
                            if xx >= 0 && yy >= 0 && (xx as usize) < w && (yy as usize) < h {
                                img[yy as usize * w + xx as usize] = amp;
                            }
                        }
                    }
                }
            }
            img
        };
        // the fit as the app sees it: a mirror turns the rotation the other way about the mirrored axis
        let (s, aa) = if mirrored { ([-scp[0], scp[1], scp[2]], -rate * 5.0) } else { (scp, rate * 5.0) };
        let pole = if s[2] >= 0.0 { s } else { scale(s, -1.0) };
        let south_fit = dot(scale(s, aa.signum()), pole) > 0.0;
        // the fitted lens scale is 4 % off, as from an imperfect fit
        let fit_cam = Cam::Fisheye(Fisheye { k: cam.k * 1.04, ..cam });
        let frame = dots.then(|| (render(t_ref), [5.0, 15.0, 45.0, 55.0].iter().map(|&t| (t, render(t))).collect()));
        let heads_static: &'static [Vec<(f64, f64)>] = Box::leak(heads.clone().into_boxed_slice());
        let inp = Input {
            heads: heads_static,
            cam: fit_cam,
            s,
            a: aa,
            step: 5,
            w,
            h,
            side: 1024.0,
            t_ref,
            bright: Some(render(t_ref)),
            frame,
            pole,
            south: Some(south_fit),
            factor: 1.0,
            epoch: 2026.0,
            utc: None,
            decide_only: false,
        };
        (heads, inp)
    }

    #[test]
    fn mirror_check_decides_from_the_star_pattern() {
        // the vote alone: mirrored or not, which pole, for both poles
        for (south, mirrored) in [(false, false), (false, true), (true, false), (true, true)] {
            let (_, mut inp) = synth(south, mirrored, Lens::Equisolid, false);
            inp.decide_only = true;
            let r = identify(&inp).expect("stars found");
            assert!(r.clear && r.mirrored == mirrored && r.south == south, "south {south} mirrored {mirrored}: {}", r.verdict);
            assert!(r.lens.is_empty());
        }
    }

    #[test]
    fn synthetic_footage_gives_the_right_hypothesis() {
        let cases = [
            (false, false, Lens::Equidistant, false),
            (false, true, Lens::Equisolid, false),
            (true, false, Lens::Stereographic, true),
            (true, true, Lens::Equidistant, true),
            (true, true, Lens::Rectilinear, true),
            (false, true, Lens::Equisolid, true),
        ];
        for (south, mirrored, model, dots) in cases {
            let (_, inp) = synth(south, mirrored, model, dots);
            let r = identify(&inp).expect("stars found");
            let tag = format!("{} pole, mirrored {mirrored}, {}, dots {dots}: {}", if south { "south" } else { "north" }, model.name(), r.verdict);
            assert!(r.clear, "{tag}");
            assert_eq!((r.south, r.mirrored), (south, mirrored), "{tag}");
            assert_eq!(r.hypotheses[r.best].agrees_with_rotation, Some(true), "{tag}");
            assert!(r.matched.len() >= 20, "{tag}");
            let best = &r.lens[r.lens_best.unwrap()];
            assert!(best.median_px < 1.0, "{tag}: lens miss {}", best.median_px);
        }
    }
}
