//! The horizon from the pixels: the sky carries star trails that follow the fitted rotation, the ground does not.
//! The lower edge of the trail-bearing sky in each azimuth sector bounds the horizon. A plane through the camera is
//! fitted to the lowest of these edge points (terrain only raises the edge), and its normal is the zenith.
//! From the zenith: the tilt of the lens axis, and the latitude as the altitude of the pole above the horizon plane.

use crate::camera::{angle, cross, dot, normalize, scale, sub, Cam, V3};
use crate::imgproc::{percentile, polyline, GrayF};
use crate::lm;
use crate::pipeline::{num, Analysis};
use crate::results::{Block, Section, Spans, Src};
use crate::sky::{line_w, Sky};
use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::{PI, TAU};

/// Colour of the horizon points and of the fitted horizon.
pub const GREEN: [u8; 3] = [90, 235, 120];
pub const MAGENTA: [u8; 3] = [240, 80, 210];
/// Azimuth sectors of the edge search and altitude bins, degrees.
const SECTOR_DEG: f64 = 2.0;
const BIN_DEG: f64 = 0.25;
/// Window above and below an edge (degrees): mostly sky above, mostly ground below.
const WIN_DEG: f64 = 2.0;
/// Scale of the one-sided weights (degrees): points higher than this above the plane count less and less.
const SIGMA_DEG: f64 = 0.5;
/// An edge point within this many degrees of the fitted horizon counts as clear horizon.
const CLEAR_DEG: f64 = 1.0;
const BOOT: usize = 50;

#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Quality {
    /// Clear horizon over most of the coverage (sea or flat plain).
    High,
    /// Enough clear horizon to measure the tilt and the latitude.
    Good,
    /// Not enough clear horizon.
    Poor,
}

#[derive(Clone, Debug, Serialize)]
pub struct Horizon {
    /// Edge points (unit vectors in the camera frame) and whether each is within `CLEAR_DEG` of the fitted horizon.
    pub points: Vec<V3>,
    pub clear: Vec<bool>,
    /// Zenith: normal of the fitted horizon plane, camera frame.
    pub zenith: V3,
    /// Dip of the horizon below the horizontal from the camera height, degrees (0 when no height is given).
    pub dip_deg: f64,
    pub height_m: Option<f64>,
    /// Azimuth covered by clear horizon points (10 deg sectors), degrees, and the share of the edge points up to
    /// 10 deg above the fitted horizon that are clear (higher points are gaps in the sky or tall structures).
    pub coverage_deg: f64,
    pub clear_share: f64,
    /// Median height of all edge points above the fitted horizon, degrees (terrain raises it).
    pub terrain_median_deg: f64,
    /// RMS distance of the clear points from the fitted horizon, degrees.
    pub rms_deg: f64,
    pub quality: Quality,
    pub reason: Option<String>,
    /// Edge points left out because they follow a ring about the lens axis (the camera housing or a dome ring).
    pub ring_points: usize,
    /// Lens axis: angle from the zenith, and the azimuth it leans toward (from north through east; from the visible
    /// pole when north is not known), degrees; split into along the pole line (toward the visible pole) and across it
    /// (toward the east).
    pub tilt_deg: f64,
    pub tilt_az_deg: f64,
    pub tilt_along_deg: f64,
    pub tilt_across_deg: f64,
    /// Altitude of the visible pole above the horizon plane, degrees.
    pub pole_alt_deg: f64,
    /// Latitude: the altitude of the north pole above the horizon plane (south negative); the magnitude when the
    /// sense of rotation is not known.
    pub lat_deg: f64,
    pub sign_known: bool,
    /// Bootstrap of the edge points (and the pole spread added): standard deviations, degrees.
    pub lat_sd_deg: f64,
    pub tilt_sd_deg: f64,
    pub resamples: usize,
    /// Refraction at the altitude of the pole (Bennett 1982), arcminutes: the pole seen this much higher than it is.
    pub refraction_arcmin: f64,
    /// Latitude with the lens axis taken as the zenith (camera pointed straight up), for comparison.
    pub lat_camera_up_deg: Option<f64>,
}

impl Horizon {
    pub fn good(&self) -> bool {
        self.quality != Quality::Poor
    }
}

/// Dip of a sea or flat-plain horizon for a camera `h` metres above it: 1.76 arcmin x sqrt(h), terrestrial refraction included.
pub fn dip_deg(h: f64) -> f64 {
    1.76 * h.max(0.0).sqrt() / 60.0
}

/// Astronomical refraction at apparent altitude `alt` (degrees), arcminutes: Bennett (1982), cot(h + 7.31 / (h + 4.4)).
pub fn refraction_arcmin(alt: f64) -> f64 {
    let a = alt.max(-0.9);
    1.0 / (a + 7.31 / (a + 4.4)).to_radians().tan()
}

fn perp(a: V3) -> V3 {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    normalize(cross(a, t))
}

fn proj(cam: &Cam, v: V3) -> (f64, f64) {
    match cam {
        Cam::Fisheye(f) => {
            let p = f.pix(v);
            (p.0, p.1)
        }
        Cam::Equirect(e) => e.pix(v),
        Cam::Panorama(p) => p.pix(v),
    }
}

/// Edge points of the trail-bearing sky. `gray`: the trail image (w x h) seen by `cam`; `s`: the rotation axis;
/// `valid`: pixels inside the picture (image circle, frame, masks); `z0`: the provisional zenith for the azimuth
/// sectors. A sector gives a point only where the picture goes on below the edge, so the edge of the image circle
/// or of the frame never counts as horizon.
pub fn edge_points(gray: &[u8], w: usize, h: usize, cam: &Cam, s: V3, valid: &(dyn Fn(f64, f64) -> bool + Sync), z0: V3) -> Vec<V3> {
    let f = w.max(h).div_ceil(1600).max(1);
    let (sw, sh) = (w / f, h / f);
    let mut small = GrayF::new(sw, sh);
    small.d.par_chunks_mut(sw).enumerate().for_each(|(y, row)| {
        for (x, o) in row.iter_mut().enumerate() {
            let mut a = 0f32;
            for yy in y * f..(y + 1) * f {
                for xx in x * f..(x + 1) * f {
                    a += gray[yy * w + xx] as f32;
                }
            }
            *o = a / (f * f) as f32;
        }
    });
    let (ang, coh, tr) = crate::slope::structure(&small, 1.0, 2.0);
    let full = |i: usize| (((i % sw) as f64 + 0.5) * f as f64 - 0.5, ((i / sw) as f64 + 0.5) * f as f64 - 0.5);
    // direction of each small pixel, None outside the picture
    let rays: Vec<Option<V3>> = (0..sw * sh).into_par_iter().map(|i| {
        let (x, y) = full(i);
        valid(x, y).then(|| cam.ray(x, y))
    }).collect();
    let trv: Vec<f64> = rays.iter().zip(&tr).filter(|(r, _)| r.is_some()).map(|(_, t)| *t).collect();
    if trv.len() < 1000 {
        return vec![];
    }
    let t60 = percentile(&trv, 60.0);
    // streak pixels: a clear streak along the direction a star at that pixel moves
    let wrap = match cam {
        Cam::Equirect(e) => e.w as f64,
        _ => 0.0,
    };
    let streak: Vec<f32> = (0..sw * sh).into_par_iter().map(|i| {
        let Some(v) = rays[i] else { return 0.0 };
        if coh[i] <= 0.5 || tr[i] <= t60 {
            return 0.0;
        }
        let t = cross(s, v);
        let n = dot(t, t).sqrt();
        if n < 1e-6 {
            return 0.0;
        }
        let (x, y) = full(i);
        let (x2, y2) = proj(cam, normalize(crate::camera::add(v, scale(t, 1e-3 / n))));
        let mut dx = x2 - x;
        if wrap > 0.0 {
            dx = (dx + wrap / 2.0).rem_euclid(wrap) - wrap / 2.0;
        }
        let p = (y2 - y).atan2(dx);
        let d = (ang[i] - p).rem_euclid(PI);
        if d.min(PI - d) < 20f64.to_radians() { 1.0 } else { 0.0 }
    }).collect();
    // density of streak pixels over a box of about 1 % of the frame
    let r = (sw.max(sh) / 200).max(2);
    let dens = crate::imgproc::sep_filter(&GrayF { w: sw, h: sh, d: streak.clone() }, &vec![1.0 / (2 * r + 1) as f32; 2 * r + 1], &vec![1.0 / (2 * r + 1) as f32; 2 * r + 1]);
    let dv: Vec<f64> = rays.iter().zip(&dens.d).filter(|(r, _)| r.is_some()).map(|(_, d)| *d as f64).collect();
    let thr = 0.15 * percentile(&dv, 75.0);
    if thr <= 0.0 {
        return vec![];
    }
    // trail pixels, sharp: streak pixels brighter than the mean of a 7 px box by half the typical trail contrast
    let k7 = vec![1.0f32 / 7.0; 7];
    let bg = crate::imgproc::sep_filter(&small, &k7, &k7);
    let hp: Vec<f64> = small.d.iter().zip(&bg.d).map(|(a, b)| (a - b) as f64).collect();
    let hv: Vec<f64> = hp.iter().zip(&streak).filter(|(h, st)| **st > 0.0 && **h > 0.0).map(|(h, _)| *h).collect();
    let bright_thr = if hv.is_empty() { f64::INFINITY } else { 0.5 * percentile(&hv, 50.0) };
    // sectors of azimuth about z0 and bins of altitude: counts of picture pixels, sky pixels and bright pixels
    let e1 = perp(z0);
    let e2 = cross(z0, e1);
    let ns = (360.0 / SECTOR_DEG) as usize;
    let nb = (180.0 / BIN_DEG) as usize;
    let mut cnt = vec![(0u32, 0u32); ns * nb];
    let mut bright = vec![0u32; ns * nb];
    for i in 0..sw * sh {
        let Some(v) = rays[i] else { continue };
        let alt = dot(v, z0).clamp(-1.0, 1.0).asin().to_degrees();
        let az = dot(v, e2).atan2(dot(v, e1)).rem_euclid(TAU).to_degrees();
        let (si, bi) = (((az / SECTOR_DEG) as usize).min(ns - 1), (((alt + 90.0) / BIN_DEG) as usize).min(nb - 1));
        let c = &mut cnt[si * nb + bi];
        c.0 += 1;
        if hp[i] > bright_thr && streak[i] > 0.0 {
            bright[si * nb + bi] += 1;
        }
        if dens.d[i] as f64 > thr {
            c.1 += 1;
        }
    }
    let win = (WIN_DEG / BIN_DEG) as usize;
    let mut out = vec![];
    for si in 0..ns {
        let c = &cnt[si * nb..(si + 1) * nb];
        let br = &bright[si * nb..(si + 1) * nb];
        let sum = |a: usize, b: usize| c[a..b].iter().fold((0u32, 0u32), |s, x| (s.0 + x.0, s.1 + x.1));
        // from the bottom up, the first bin with ground below it and sky above it; sky gaps higher up only make
        // higher points, which the one-sided fit treats as terrain
        let up = (5.0 / BIN_DEG) as usize;
        for b in win..nb - up {
            let (bv, bsky) = sum(b - win, b);
            if bv < 6 || bsky as f64 > 0.2 * bv as f64 {
                continue;
            }
            // ground goes on below: 5 deg (or to the end of the picture) with little sky; a gap between trails
            // has sky again below it
            let (gv, gsky) = sum(b.saturating_sub(up), b);
            if gsky as f64 > 0.15 * gv as f64 {
                continue;
            }
            let (av, asky) = sum(b, b + up);
            let (nv, nsky) = sum(b, b + win);
            if av >= 12 && asky as f64 >= 0.6 * av as f64 && nv >= 4 && nsky as f64 >= 0.5 * nv as f64 {
                // refine on the bright (trail) pixels, which are sharp: the lowest step from under 15 % to over 40 %
                // of the bright share of the sky above, within 2 deg below and 3 deg above the coarse edge
                let fb = |a: usize, b: usize| {
                    let v: u32 = c[a..b].iter().map(|x| x.0).sum();
                    if v == 0 { f64::NAN } else { br[a..b].iter().sum::<u32>() as f64 / v as f64 }
                };
                let fs = fb(b, b + up);
                let q = (1.0 / BIN_DEG) as usize;
                let h2 = q / 2;
                let b = if fs > 0.0 {
                    (b.saturating_sub(2 * q).max(q)..(b + 3 * q).min(nb - q)).find(|&bb| fb(bb, bb + h2) >= 0.4 * fs && fb(bb - q, bb) <= 0.15 * fs).unwrap_or(b)
                } else {
                    b
                };
                let alt = (b as f64 * BIN_DEG - 90.0).to_radians();
                let az = ((si as f64 + 0.5) * SECTOR_DEG).to_radians();
                out.push(normalize(crate::camera::add(scale(z0, alt.sin()), scale(crate::camera::add(scale(e1, az.cos()), scale(e2, az.sin())), alt.cos()))));
                break;
            }
        }
    }
    out
}

/// One-sided fit of a horizon plane: residual = altitude above the plane + dip; points above the plane lose weight
/// fast, as 1 / (1 + (alt / 0.5 deg)^2) (terrain), points below it four times slower (scatter of the edge). Returns the zenith.
pub fn fit_plane(pts: &[V3], n0: V3, dip: f64, iters: usize) -> V3 {
    let mut n = n0;
    let dip = dip.to_radians();
    let sg = SIGMA_DEG.to_radians();
    for _ in 0..iters {
        let wts: Vec<f64> = pts.iter().map(|p| {
            let a = dot(*p, n).clamp(-1.0, 1.0).asin() + dip;
            if a <= 0.0 { 1.0 / (1.0 + (a / (4.0 * sg)).powi(2)) } else { 1.0 / (1.0 + (a / sg).powi(2)) }
        }).collect();
        let (u0, w0) = (n[2].clamp(-1.0, 1.0).acos(), n[1].atan2(n[0]));
        let r = lm::solve_opts(
            |q: &[f64]| {
                let nn = crate::camera::axis(q[0], q[1]);
                pts.iter().zip(&wts).map(|(p, w)| w.sqrt() * (dot(*p, nn).clamp(-1.0, 1.0).asin() + dip)).collect()
            },
            &[u0, w0],
            lm::Opts { soft_l1: None, jac_scale: false },
        );
        let nn = crate::camera::axis(r.x[0], r.x[1]);
        let done = angle(nn, n) < 1e-7;
        n = nn;
        if done {
            break;
        }
    }
    n
}

/// Smallest-eigenvalue direction of sum p p^T: the plane through the camera closest to the points.
fn ls_normal(pts: &[V3]) -> V3 {
    let mut m = [[0.0f64; 3]; 3];
    for p in pts {
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += p[i] * p[j];
            }
        }
    }
    // inverse iteration on m + eps I
    let mut v = [0.3, 0.5, 0.8];
    let a: Vec<Vec<f64>> = (0..3).map(|i| (0..3).map(|j| m[i][j] + if i == j { 1e-9 } else { 0.0 }).collect()).collect();
    for _ in 0..50 {
        let Some(x) = lm::lstsq(a.clone(), v.to_vec()) else { break };
        v = normalize([x[0], x[1], x[2]]);
    }
    v
}

/// Zenith from the edge points. Every pair of points 20 deg or more apart gives a candidate plane through the
/// camera; the candidate with the most points within 0.5 deg of it wins, each point more than 1.5 deg below it
/// counting against it three times (sky cannot lie below the horizon). The one-sided fit then refines it.
/// `sky_dir`: a direction known to be above the horizon, to orient the normal.
pub fn zenith(pts: &[V3], sky_dir: V3, dip: f64) -> Option<V3> {
    if pts.len() < 8 {
        return None;
    }
    let (inl, low) = ((0.5f64).to_radians().sin(), (1.5f64).to_radians().sin());
    let d0 = dip.to_radians().sin();
    let cands: Vec<(usize, usize)> = (0..pts.len()).flat_map(|i| (i + 1..pts.len()).map(move |j| (i, j))).filter(|&(i, j)| angle(pts[i], pts[j]) > 20f64.to_radians()).collect();
    let best = cands
        .par_iter()
        .filter_map(|&(i, j)| {
            let c = cross(pts[i], pts[j]);
            let n = normalize(c);
            let n = if dot(n, sky_dir) < 0.0 { scale(n, -1.0) } else { n };
            // tip the plane down by the dip so the two points sit at -dip
            let score: f64 = pts.iter().map(|p| {
                let a = dot(*p, n) + d0;
                if a.abs() < inl { 1.0 } else if a < -low { -3.0 } else { 0.0 }
            }).sum();
            score.is_finite().then_some((score, n))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|x| x.1)
        .unwrap_or_else(|| {
            let n0 = ls_normal(pts);
            if dot(n0, sky_dir) < 0.0 { scale(n0, -1.0) } else { n0 }
        });
    Some(fit_plane(pts, best, dip, 30))
}

/// Summary numbers of a fitted horizon.
fn stats(pts: &[V3], n: V3, dip: f64) -> (Vec<bool>, f64, f64, f64, f64) {
    let alts: Vec<f64> = pts.iter().map(|p| dot(*p, n).clamp(-1.0, 1.0).asin().to_degrees() + dip).collect();
    let clear: Vec<bool> = alts.iter().map(|a| a.abs() <= CLEAR_DEG).collect();
    let e1 = perp(n);
    let e2 = cross(n, e1);
    let mut sec = [false; 36];
    for (p, c) in pts.iter().zip(&clear) {
        if *c {
            let az = dot(*p, e2).atan2(dot(*p, e1)).rem_euclid(TAU).to_degrees();
            sec[((az / 10.0) as usize).min(35)] = true;
        }
    }
    let cov = sec.iter().filter(|x| **x).count() as f64 * 10.0;
    let nc = clear.iter().filter(|c| **c).count();
    let rms = if nc > 0 { (alts.iter().zip(&clear).filter(|(_, c)| **c).map(|(a, _)| a * a).sum::<f64>() / nc as f64).sqrt() } else { f64::NAN };
    let near = alts.iter().filter(|a| **a < 10.0).count();
    (clear, cov, nc as f64 / near.max(1) as f64, percentile(&alts, 50.0), rms)
}

/// Lens axis relative to the zenith `n`: (tilt, azimuth of the lean from north through east, along the pole line
/// toward the visible pole, across it toward the east), degrees. East = north x zenith (right-handed camera frame).
fn tilt(n: V3, pole: V3, south: Option<bool>) -> (f64, f64, f64, f64) {
    let z = [0.0, 0.0, 1.0];
    let t = angle(z, n).to_degrees();
    let d = sub(z, scale(n, dot(z, n)));
    let ph = sub(pole, scale(n, dot(pole, n)));
    if dot(d, d) < 1e-18 || dot(ph, ph) < 1e-18 {
        return (t, 0.0, 0.0, 0.0);
    }
    let (d, ph) = (normalize(d), normalize(ph));
    let north = if south == Some(true) { scale(ph, -1.0) } else { ph };
    let east = cross(north, n);
    let az = dot(d, east).atan2(dot(d, north)).to_degrees().rem_euclid(360.0);
    (t, az, t * dot(d, ph), t * dot(d, east))
}

/// Leaves out edge points that follow a ring about the lens axis: points within 1.5 deg of one angle from the lens
/// axis that is more than 3 deg from 90 deg, spread over 120 deg or more of the image. A level horizon lies at 90 deg
/// and a tilted one wanders off any fixed angle, so such a ring is the camera housing or a dome ring, not horizon.
fn drop_ring(pts: Vec<V3>, cam: &Cam, dropped: &mut usize) -> Vec<V3> {
    if !matches!(cam, Cam::Fisheye(_)) || pts.len() < 20 {
        return pts;
    }
    let th: Vec<f64> = pts.iter().map(|p| p[2].clamp(-1.0, 1.0).acos().to_degrees()).collect();
    let mut best = (0usize, 0.0f64);
    for c in (0..360).map(|i| i as f64 * 0.5) {
        let k = th.iter().filter(|t| (**t - c).abs() <= 1.5).count();
        if k > best.0 {
            best = (k, c);
        }
    }
    let c = best.1;
    if (c - 90.0).abs() <= 3.0 {
        return pts;
    }
    let mut sec = [false; 36];
    for (p, t) in pts.iter().zip(&th) {
        if (t - c).abs() <= 1.5 {
            sec[((p[1].atan2(p[0]).rem_euclid(TAU).to_degrees() / 10.0) as usize).min(35)] = true;
        }
    }
    if sec.iter().filter(|x| **x).count() < 12 {
        return pts;
    }
    let keep: Vec<V3> = pts.iter().zip(&th).filter(|(_, t)| (**t - c).abs() > 1.5).map(|(p, _)| *p).collect();
    *dropped = pts.len() - keep.len();
    keep
}

/// Inputs of `measure` that come from the rest of the analysis.
pub struct Fit<'a> {
    pub cam: &'a Cam,
    /// The visible pole and whether it is the south one.
    pub pole: V3,
    pub south: Option<bool>,
    /// Bootstrap axes of the pole fit (their spread is added).
    pub boot_axes: &'a [V3],
    pub lat_camera_up: Option<f64>,
}

/// The whole horizon measurement on a trail image.
pub fn measure(gray: &[u8], w: usize, h: usize, fit: &Fit, valid: &(dyn Fn(f64, f64) -> bool + Sync), height_m: Option<f64>) -> Option<Horizon> {
    let cam = fit.cam;
    let dip = height_m.map_or(0.0, dip_deg);
    // provisional zenith: the lens axis for a wide field or a 360 frame, else the image-up direction
    let wide = match cam {
        Cam::Fisheye(f) => f.theta_at(w.min(h) as f64 / 2.0) > 60f64.to_radians(),
        Cam::Equirect(_) | Cam::Panorama(_) => true,
    };
    let z0 = if wide { [0.0, 0.0, 1.0] } else { [0.0, -1.0, 0.0] };
    let mut housing = 0;
    let mut pts = drop_ring(edge_points(gray, w, h, cam, fit.pole, valid, z0), cam, &mut housing);
    let mut n = zenith(&pts, z0, dip)?;
    // second pass: sectors about the zenith found
    let mut housing2 = 0;
    let p2 = drop_ring(edge_points(gray, w, h, cam, fit.pole, valid, n), cam, &mut housing2);
    if p2.len() >= 8 {
        if let Some(n2) = zenith(&p2, n, dip) {
            pts = p2;
            n = n2;
            housing = housing2;
        }
    }
    let (clear, cov, share, terrain, rms) = stats(&pts, n, dip);
    // bootstrap: resample the edge points and the pole
    let mut rng = crate::slope::NpRng::new(11);
    let draws: Vec<Vec<usize>> = (0..BOOT).map(|_| (0..pts.len()).map(|_| ((rng.uniform(0.0, 1.0) * pts.len() as f64) as usize).min(pts.len() - 1)).collect()).collect();
    let north = |p: V3| if fit.south == Some(true) { scale(p, -1.0) } else { p };
    let lat_of = |n: V3, p: V3| dot(north(p), n).clamp(-1.0, 1.0).asin().to_degrees();
    let boots: Vec<(f64, f64)> = draws.par_iter().map(|idx| {
        let s: Vec<V3> = idx.iter().map(|&i| pts[i]).collect();
        let nb = fit_plane(&s, n, dip, 12);
        (lat_of(nb, fit.pole), angle(nb, [0.0, 0.0, 1.0]).to_degrees())
    }).collect();
    let sd = |v: Vec<f64>| {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1).max(1) as f64).sqrt()
    };
    let pole_sd = if fit.boot_axes.len() > 1 {
        sd(fit.boot_axes.iter().map(|b| {
            let b = if dot(*b, fit.pole) < 0.0 { scale(*b, -1.0) } else { *b };
            lat_of(n, b)
        }).collect())
    } else {
        0.0
    };
    // a short arc of a horizon that need not be level leaves the plane free to rock about the arc: refit with the
    // edge points raised by a ramp of +1 and -1 deg from one end of the clear arc to the other
    let terrain_sd = {
        let e1 = perp(n);
        let e2 = cross(n, e1);
        let az = |p: V3| dot(p, e2).atan2(dot(p, e1));
        let cl: Vec<V3> = pts.iter().zip(&clear).filter(|(_, c)| **c).map(|(p, _)| *p).collect();
        let m = cl.iter().fold([0.0; 3], |a, p| [a[0] + p[0], a[1] + p[1], a[2] + p[2]]);
        if cl.len() >= 3 && dot(m, m) > 1e-12 {
            let mid = az(normalize(m));
            let rel = |p: V3| (az(p) - mid + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
            let half = cl.iter().map(|p| rel(*p).abs()).fold(1e-6, f64::max);
            let ramp = |sign: f64| -> f64 {
                let moved: Vec<V3> = pts
                    .iter()
                    .map(|p| {
                        let d = (sign * rel(*p) / half).clamp(-1.0, 1.0).to_radians();
                        normalize(crate::camera::add(scale(*p, d.cos()), scale(n, d.sin())))
                    })
                    .collect();
                lat_of(fit_plane(&moved, n, dip, 12), fit.pole)
            };
            (ramp(1.0) - ramp(-1.0)).abs() / 2.0
        } else {
            0.0
        }
    };
    let lat_sd = sd(boots.iter().map(|b| b.0).collect()).hypot(pole_sd).hypot(terrain_sd);
    let tilt_sd = sd(boots.iter().map(|b| b.1).collect());
    let (t, td, ta, tc) = tilt(n, fit.pole, fit.south);
    let pole_alt = dot(fit.pole, n).clamp(-1.0, 1.0).asin().to_degrees();
    let lat = lat_of(n, fit.pole);
    let nclear = clear.iter().filter(|c| **c).count();
    let (quality, reason) = if nclear < 15 || cov < 90.0 {
        (Quality::Poor, Some(format!("{nclear} clear horizon points over {cov:.0}° of azimuth (needs 15 points over 90°)")))
    } else if share < 0.4 || rms > 0.5 {
        (Quality::Poor, Some(format!("terrain: only {:.0} % of the edge points near the fitted horizon lie on it (RMS {rms:.2}°)", share * 100.0)))
    } else if lat_sd > 1.0 || tilt_sd > 1.0 {
        (Quality::Poor, Some(format!("the edge points leave the plane loose (latitude spread {lat_sd:.1}°, tilt spread {tilt_sd:.1}°)")))
    } else if cov >= 180.0 && share >= 0.7 && rms < 0.3 {
        (Quality::High, None)
    } else {
        (Quality::Good, None)
    };
    Some(Horizon {
        points: pts,
        clear,
        zenith: n,
        dip_deg: dip,
        height_m,
        coverage_deg: cov,
        clear_share: share,
        terrain_median_deg: terrain,
        rms_deg: rms,
        quality,
        reason,
        ring_points: housing,
        tilt_deg: t,
        tilt_az_deg: td,
        tilt_along_deg: ta,
        tilt_across_deg: tc,
        pole_alt_deg: pole_alt,
        lat_deg: if fit.south.is_some() { lat } else { lat.abs() },
        sign_known: fit.south.is_some(),
        lat_sd_deg: lat_sd,
        tilt_sd_deg: tilt_sd,
        resamples: BOOT,
        refraction_arcmin: refraction_arcmin(pole_alt.abs()),
        lat_camera_up_deg: fit.lat_camera_up,
    })
}

/// Turns the sky orientation to the zenith of the horizon (north, east and the meridian follow).
pub fn set_zenith(sky: &mut Sky, z: V3) {
    let so = sub(sky.pole, scale(z, dot(sky.pole, z)));
    let so = if dot(so, so).sqrt() > 1e-9 { normalize(so) } else { perp(z) };
    sky.north = if sky.south == Some(true) { scale(so, -1.0) } else { so };
    sky.east = cross(sky.north, z);
    let e1 = sub(z, scale(sky.pole, dot(z, sky.pole)));
    sky.e1 = if dot(e1, e1).sqrt() > 1e-9 { normalize(e1) } else { perp(sky.pole) };
    sky.e2 = cross(sky.pole, sky.e1);
    sky.zenith = z;
    sky.pole_alt_deg = dot(sky.pole, z).clamp(-1.0, 1.0).asin().to_degrees();
    sky.zenith_from = "the horizon found in the footage".to_string();
}

/// The fitted horizon (a great circle, dip included) as directions.
fn horizon_circle(hz: &Horizon) -> Vec<V3> {
    let n = hz.zenith;
    let e1 = perp(n);
    let e2 = cross(n, e1);
    let a = (-hz.dip_deg).to_radians();
    (0..=720).map(|i| {
        let t = TAU * i as f64 / 720.0;
        normalize(crate::camera::add(scale(n, a.sin()), scale(crate::camera::add(scale(e1, t.cos()), scale(e2, t.sin())), a.cos())))
    }).collect()
}

fn marks(img: &mut image::RgbImage, pts: &[(f64, f64)], col: &[u8; 3], lw: f64) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let r = 2.5 * lw;
    for &(x, y) in pts {
        polyline(img, w, h, 3, &[Some((x - r, y - r)), Some((x + r, y + r))], col, lw, f64::INFINITY);
        polyline(img, w, h, 3, &[Some((x - r, y + r)), Some((x + r, y - r))], col, lw, f64::INFINITY);
    }
}

/// Horizon points (green: clear, grey: raised by terrain) and the fitted horizon (magenta) on the input frame.
pub fn draw_input(img: &mut image::RgbImage, cam: &Cam, lim: f64, hz: &Horizon) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    let line: Vec<_> = horizon_circle(hz).into_iter().map(|v| cam.pix(v, lim)).collect();
    polyline(img, w, h, 3, &line, &MAGENTA, lw, w as f64 / 2.0);
    for (c, col) in [(true, GREEN), (false, [150, 150, 150])] {
        let p: Vec<_> = hz.points.iter().zip(&hz.clear).filter(|x| *x.1 == c).filter_map(|(v, _)| cam.pix(*v, PI)).collect();
        marks(img, &p, &col, lw);
    }
}

/// The same on the 360 frame.
pub fn draw_pano(img: &mut image::RgbImage, sky: &Sky, hz: &Horizon) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = line_w(w);
    let line: Vec<_> = horizon_circle(hz).into_iter().map(|v| Some(sky.pano_pix(v, w, h))).collect();
    polyline(img, w, h, 3, &line, &MAGENTA, lw, w as f64 / 2.0);
    for (c, col) in [(true, GREEN), (false, [150, 150, 150])] {
        let p: Vec<_> = hz.points.iter().zip(&hz.clear).filter(|x| *x.1 == c).map(|(v, _)| sky.pano_pix(*v, w, h)).collect();
        marks(img, &p, &col, lw);
    }
}

fn deg(x: f64, dp: usize) -> String {
    format!("{}°", num(x, dp))
}

pub fn lat_text(x: f64, sign_known: bool, dp: usize) -> String {
    if !sign_known {
        return format!("{} (north or south not known)", deg(x.abs(), dp));
    }
    format!("{} {}", deg(x.abs(), dp), if x < 0.0 { "S" } else { "N" })
}

/// Results section "Horizon".
pub fn section(a: &Analysis) -> Option<Section> {
    let hz = a.horizon.as_ref()?;
    let (t, d, m) = (|s: String| (s, Src::Text), |s: String| (s, Src::Derived), |s: String| (s, Src::Measured));
    let mut rows: Vec<(String, Spans)> = vec![
        ("Horizon points".into(), vec![m(format!("{}", hz.points.len())), t(format!(", {} on clear horizon ({} % of those up to 10° above it)", hz.clear.iter().filter(|c| **c).count(), num(hz.clear_share * 100.0, 0)))]),
        ("Azimuth covered".into(), vec![d(deg(hz.coverage_deg, 0)), t(" by clear horizon".into())]),
        ("Terrain".into(), vec![t("edge points sit a median ".into()), d(deg(hz.terrain_median_deg, 2)), t(" above the fitted horizon; clear points within ".into()), d(deg(hz.rms_deg, 2)), t(" (RMS)".into())]),
        (
            "Quality".into(),
            vec![d(match hz.quality {
                Quality::High => "high: a clear, flat horizon (sea or plain) over most of the coverage".into(),
                Quality::Good => "good".into(),
                Quality::Poor => format!("not enough clear horizon ({})", hz.reason.clone().unwrap_or_default()),
            })],
        ),
    ];
    if hz.ring_points > 0 {
        rows.push(("Ring left out".into(), vec![d(format!("{}", hz.ring_points)), t(" edge points on a ring about the lens axis (camera housing or dome ring), not horizon".into())]));
    }
    if let Some(hm) = hz.height_m {
        rows.push(("Dip".into(), vec![d(format!("{}'", num(hz.dip_deg * 60.0, 1))), t(format!(" for a camera {} m above the horizon (1.76' × √h)", num(hm, 1)))]));
    }
    let mut blocks = vec![Block::Rows(rows)];
    let mut details = vec![];
    if !hz.good() {
        blocks.push(Block::Sentence(vec![d("Horizon: not enough clear horizon to measure the tilt.".into())]));
        details.push(Block::Rows(vec![
            ("Fit, for reference".into(), vec![t(format!("tilt {}, latitude {}", deg(hz.tilt_deg, 2), lat_text(hz.lat_deg, hz.sign_known, 2)))]),
            ("Spread".into(), vec![t(format!("latitude ± {}, tilt ± {} (1 sd, {} resamples)", deg(hz.lat_sd_deg, 2), deg(hz.tilt_sd_deg, 2), hz.resamples))]),
        ]));
    } else {
        let pole = match a.sky.south {
            _ if !a.no_verdict.is_empty() => "fitted axis (pole not established)",
            Some(true) => "south pole",
            Some(false) => "north pole",
            None => "visible pole",
        };
        let dir = if hz.sign_known {
            format!("toward azimuth {} (from north through east)", deg(hz.tilt_az_deg, 1))
        } else {
            format!("toward {} from the direction of the {pole}", deg(hz.tilt_az_deg, 1))
        };
        let mut lr: Vec<(String, Spans)> = vec![
            ("Camera tilt".into(), vec![d(deg(hz.tilt_deg, 2)), t(" ± ".into()), d(deg(hz.tilt_sd_deg, 2)), t(format!(" from the zenith, {dir}"))]),
            ("Along / across the pole line".into(), vec![d(deg(hz.tilt_along_deg, 2)), t(format!(" toward the {pole} / ")), d(deg(hz.tilt_across_deg, 2)), t(" toward the east".into())]),
            ("Pole altitude".into(), vec![d(deg(hz.pole_alt_deg, 3)), t(" above the horizon plane".into())]),
            ("Latitude from the horizon".into(), vec![d(lat_text(hz.lat_deg, hz.sign_known, 3)), t(" ± ".into()), d(deg(hz.lat_sd_deg, 3)), t(format!(" (1 sd, {} resamples of the horizon points, pole spread added)", hz.resamples))]),
        ];
        if let Some(up) = hz.lat_camera_up_deg {
            let diff = if hz.sign_known { hz.lat_deg - up } else { hz.lat_deg.abs() - up.abs() };
            lr.push(("Camera-up latitude".into(), vec![d(lat_text(up, hz.sign_known, 3)), t(" (lens axis as the zenith); difference ".into()), d(deg(diff.abs(), 3))]));
        }
        if let Some(l) = a.lat_given {
            let diff = if hz.sign_known { hz.lat_deg - l } else { hz.lat_deg.abs() - l.abs() };
            lr.push(("Latitude given".into(), vec![(lat_text(l, true, 3), Src::Given), t("; difference ".into()), d(deg(diff.abs(), 3))]));
        }
        lr.push(("Refraction".into(), vec![d(format!("{}'", num(hz.refraction_arcmin, 1))), t(" at the pole's altitude (Bennett 1982): the pole is seen this much higher than it is; not taken off the latitudes above".into())]));
        blocks.push(Block::Formula(vec![
            vec![(String::from("latitude"), Src::Var), t(" = 90° − angle(zenith, north pole) = altitude of the north pole above the horizon plane".into())],
        ]));
        blocks.push(Block::Rows(lr));
    }
    blocks.push(Block::Sentence(vec![t(
        "Horizon points: the lower edge of the sky that carries star trails, in sectors of 2° of azimuth; the edge of the image circle or of the frame does not count. Green: on the fitted horizon (magenta); grey: raised by terrain.".into(),
    )]));
    Some(Section {
        title: "Horizon".into(),
        what: "The horizon gives the zenith whatever way the camera points: the tilt of the camera, and the latitude as the altitude of the pole above the horizon plane.".into(),
        blocks,
        details,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn horizon_latitude_ignores_the_tilt_camera_up_does_not() {
        // a site at 38.7435 deg, the pole due north; the camera tipped 2.67 deg along the pole line, then 0 or 15 deg across
        let phi = 38.7435f64.to_radians();
        let pole_lvl: V3 = [phi.cos(), 0.0, phi.sin()];
        let rot = |v: V3, ax: V3, a: f64| crate::camera::rotate(v, ax, a);
        for across in [0.0f64, 15.0] {
            // the camera frame: the level frame turned about y (along the pole line) and then about x (across it)
            let to_cam = |v: V3| rot(rot(v, [0.0, 1.0, 0.0], -2.67f64.to_radians()), [1.0, 0.0, 0.0], -across.to_radians());
            let (pole, zen) = (to_cam(pole_lvl), to_cam([0.0, 0.0, 1.0]));
            let cam = Cam::Equirect(crate::camera::Equirect { w: 2000, h: 1000 });
            let mut sky = Sky::new(&cam, pole, Some(-0.01), None, None, std::f64::consts::PI);
            set_zenith(&mut sky, zen);
            // the horizon latitude: 90 deg - angle(zenith, pole), whatever the tilt
            assert!((sky.pole_alt_deg - 38.7435).abs() < 1e-6, "{across}: {}", sky.pole_alt_deg);
            // the camera-up latitude: the pole's height above the lens horizon, cos(theta) = cos(across) sin(phi + along)
            let up = pole[2].asin().to_degrees();
            let expect = ((38.7435f64 + 2.67).to_radians().sin() * across.to_radians().cos()).asin().to_degrees();
            assert!((up - expect).abs() < 0.05, "{across}: camera-up {up} expected {expect}");
        }
    }
    use crate::camera::{add, rotate, Fisheye, Lens};
    use crate::imgproc::line;

    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut st = seed;
        move || {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    struct Scene {
        img: Vec<u8>,
        w: usize,
        h: usize,
        cam: Cam,
        lim: f64,
        zenith: V3,
        ncp: V3,
    }

    /// World frame: north (1, 0, 0), zenith (0, 0, 1), east = north x zenith. Lens axis `lens` (world); image up
    /// toward the zenith. Terrain: altitude of the horizon at each azimuth (degrees). Trails of 1500 stars over 1.2 rad.
    #[allow(clippy::too_many_arguments)]
    fn scene(lat: f64, lens: V3, cam: Cam, w: usize, h: usize, lim: f64, terrain: &dyn Fn(f64) -> f64, seed: u64) -> Scene {
        let (nw, zw) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let ew = cross(nw, zw);
        let cz = normalize(lens);
        let up = sub(zw, scale(cz, dot(zw, cz)));
        let cy = if dot(up, up) > 1e-12 { scale(normalize(up), -1.0) } else { [0.0, 1.0, 0.0] };
        let cx = cross(cy, cz);
        let to_cam = |v: V3| [dot(v, cx), dot(v, cy), dot(v, cz)];
        let lr = lat.to_radians();
        let ncp_w = add(scale(nw, lr.cos()), scale(zw, lr.sin()));
        let alt_az = |v: V3| (v[2].clamp(-1.0, 1.0).asin().to_degrees(), dot(v, ew).atan2(dot(v, nw)).to_degrees().rem_euclid(360.0));
        let mut rnd = rng(seed);
        let mut img = vec![0u8; w * h];
        // sky background above the terrain, noisy ground below it
        for y in 0..h {
            for x in 0..w {
                let v = cam.ray(x as f64, y as f64);
                let ok = match cam {
                    Cam::Fisheye(f) => f.theta_at((x as f64 - f.cx).hypot(y as f64 - f.cy)) <= lim,
                    _ => true,
                };
                if !ok {
                    continue;
                }
                let vw = add(add(scale(cx, v[0]), scale(cy, v[1])), scale(cz, v[2]));
                let (alt, az) = alt_az(vw);
                img[y * w + x] = if alt > terrain(az) { 22 + (rnd() * 6.0) as u8 } else { 8 + (rnd() * 14.0) as u8 };
            }
        }
        let scp_w = scale(ncp_w, -1.0);
        for _ in 0..3000 {
            let z = rnd() * 2.0 - 1.0;
            let ph = rnd() * TAU;
            let v = [(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z];
            let b = 30.0 + rnd() * 200.0;
            let pts: Vec<Option<(f64, f64)>> = (0..200)
                .map(|t| {
                    let vw = rotate(v, scp_w, 0.01 * t as f64);
                    let (alt, az) = alt_az(vw);
                    let vc = to_cam(vw);
                    if alt <= terrain(az) {
                        return None;
                    }
                    cam.pix(vc, lim)
                })
                .collect();
            for p in pts.windows(2) {
                if let (Some(a), Some(c)) = (p[0], p[1]) {
                    if (a.0 - c.0).abs() < 50.0 && (a.1 - c.1).abs() < 50.0 {
                        line(&mut img, w, h, 1, a, c, &[b as u8], 1.5);
                    }
                }
            }
        }
        Scene { img, w, h, cam, lim, zenith: to_cam(zw), ncp: to_cam(ncp_w) }
    }

    fn hills(az: f64) -> f64 {
        // flat horizon with three hills of 6, 4 and 9 deg
        [(40.0, 6.0, 12.0), (150.0, 4.0, 20.0), (250.0, 9.0, 8.0)]
            .iter()
            .map(|&(c, a, s): &(f64, f64, f64)| {
                let d = ((az - c + 180.0).rem_euclid(360.0) - 180.0) / s;
                a * (-0.5 * d * d).exp()
            })
            .fold(0.0, f64::max)
    }

    fn run(sc: &Scene, south: bool) -> Horizon {
        let pole = if south { scale(sc.ncp, -1.0) } else { sc.ncp };
        let fit = Fit { cam: &sc.cam, pole, south: Some(south), boot_axes: &[], lat_camera_up: None };
        let lim = sc.lim;
        let cam = sc.cam;
        let valid = move |x: f64, y: f64| match cam {
            Cam::Fisheye(f) => f.theta_at((x - f.cx).hypot(y - f.cy)) <= lim * 0.99,
            _ => true,
        };
        measure(&sc.img, sc.w, sc.h, &fit, &valid, None).expect("horizon")
    }

    fn fisheye(lat: f64, tilt: f64, az: f64, terrain: &dyn Fn(f64) -> f64) {
        let (w, h) = (1000usize, 1000usize);
        // a 200 deg lens keeps the whole horizon in view at a tilt of 5 deg
        let lim = 100f64.to_radians();
        let cam = Cam::Fisheye(Fisheye { cx: 500.0, cy: 500.0, k: 470.0 / lim, model: Lens::Equidistant });
        let (t, a) = (tilt.to_radians(), az.to_radians());
        let lens = [t.sin() * a.cos(), -t.sin() * a.sin(), t.cos()];
        let sc = scene(lat, lens, cam, w, h, lim, terrain, 5);
        let hz = run(&sc, lat < 0.0);
        let zerr = angle(hz.zenith, sc.zenith).to_degrees();
        assert!(hz.good(), "lat {lat} tilt {tilt} az {az}: quality {:?} {:?}", hz.quality, hz.reason);
        assert!(zerr < 0.4, "lat {lat} tilt {tilt} az {az}: zenith off by {zerr} deg; {} points, cover {}", hz.points.len(), hz.coverage_deg);
        assert!((hz.lat_deg - lat).abs() < 0.4, "lat {lat}: got {}", hz.lat_deg);
        assert!((hz.tilt_deg - tilt).abs() < 0.4, "tilt {tilt}: got {}", hz.tilt_deg);
        if tilt >= 2.0 {
            let d = (hz.tilt_az_deg - az + 180.0).rem_euclid(360.0) - 180.0;
            assert!(d.abs() < 10.0, "tilt azimuth {az}: got {}", hz.tilt_az_deg);
        }
    }

    #[test]
    fn fisheye_level_flat() {
        fisheye(-30.0, 0.0, 0.0, &|_| 0.0);
    }

    #[test]
    fn fisheye_tilts_with_hills() {
        for (lat, tilt, az) in [(35.0, 5.0, 90.0), (-30.0, 2.0, 0.0), (-10.0, 5.0, 200.0), (20.0, 2.0, 300.0)] {
            fisheye(lat, tilt, az, &hills);
        }
    }

    #[test]
    fn rectilinear_aimed_at_the_pole() {
        let (w, h) = (1200usize, 800usize);
        let cam = Cam::Fisheye(Fisheye { cx: 600.0, cy: 400.0, k: 600.0 / 50f64.to_radians().tan(), model: Lens::Rectilinear });
        let lat: f64 = -30.0;
        // aimed at the south pole, 2 deg to the east of it
        let (alt, az) = ((-lat).to_radians(), 182f64.to_radians());
        let lens = [alt.cos() * az.cos(), -alt.cos() * az.sin(), alt.sin()];
        // a flat horizon with one narrow 3 deg bump (a tree) in view; a broad hill across a narrow view cannot be
        // told from a tilted horizon
        let bump = |az: f64| {
            let d = (az - 200.0) / 2.0;
            3.0 * (-0.5 * d * d).exp()
        };
        let sc = scene(lat, lens, cam, w, h, 89f64.to_radians(), &bump, 9);
        let hz = run(&sc, true);
        let zerr = angle(hz.zenith, sc.zenith).to_degrees();
        assert!(hz.good(), "quality {:?} {:?}", hz.quality, hz.reason);
        assert!(zerr < 0.3, "zenith off by {zerr} deg; {} points, cover {}", hz.points.len(), hz.coverage_deg);
        assert!((hz.lat_deg - lat).abs() < 0.3, "got {}", hz.lat_deg);
        assert!((hz.tilt_deg - 60.0).abs() < 0.3, "lens axis {} deg from the zenith", hz.tilt_deg);
    }

    #[test]
    fn no_horizon_in_view() {
        // a fisheye whose image circle ends at 80 deg: the sky reaches the circle edge everywhere
        let (w, h) = (800usize, 800usize);
        let lim = 80f64.to_radians();
        let cam = Cam::Fisheye(Fisheye { cx: 400.0, cy: 400.0, k: 380.0 / lim, model: Lens::Equidistant });
        let sc = scene(-30.0, [0.0, 0.0, 1.0], cam, w, h, lim, &|_| 0.0, 3);
        let pole = scale(sc.ncp, -1.0);
        let fit = Fit { cam: &sc.cam, pole, south: Some(true), boot_axes: &[], lat_camera_up: None };
        let valid = move |x: f64, y: f64| (x - 400.0).hypot(y - 400.0) <= 0.97 * 380.0;
        let hz = measure(&sc.img, w, h, &fit, &valid, None);
        assert!(hz.as_ref().is_none_or(|h| !h.good()), "{:?}", hz.map(|h| (h.points.len(), h.coverage_deg)));
    }

    #[test]
    fn dip_and_refraction() {
        assert!((dip_deg(100.0) - 17.6 / 60.0).abs() < 1e-9);
        assert!((refraction_arcmin(0.0) - 34.5).abs() < 0.5);
        assert!(refraction_arcmin(45.0) < 1.1);
    }
}
