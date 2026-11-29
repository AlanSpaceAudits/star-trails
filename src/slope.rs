//! Slope test in the declination layout (structure tensor) and the control simulation of synthetic star tracks.

use crate::camera::Cam;
use crate::imgproc::{gaussian, histogram, line, percentile, remap, sobel, GrayF};
use crate::sky::Sky;
use serde::Serialize;
use std::f64::consts::{PI, TAU};

/// Size of the declination layout the slope test runs on: 1600 x 800 for frames up to about 3000 px
/// (blur sigmas 1 and 5 px), 3200 x 1600 for larger frames (sigmas 2 and 10 px).
pub fn layout_scale(side: usize) -> usize {
    if side >= 3000 { 2 } else { 1 }
}
pub fn layout(m: usize) -> (usize, usize) {
    (1600 * m, 800 * m)
}
pub const NSTAR: usize = 400;
pub const SEED: u64 = 7;
/// Drift of the control sky: degrees of declination per degree of hour angle from the meridian, away from the equator.
pub const DRIFT: f64 = 0.25;

#[derive(Clone, Debug, Serialize)]
pub struct SlopeStats {
    pub n: usize,
    pub median: f64,
    pub p90: f64,
    /// 25 bins from 0 to 0.5 (values above 0.5 counted in the last bin).
    pub hist: Vec<usize>,
}

impl SlopeStats {
    pub fn of(v: &[f64]) -> SlopeStats {
        SlopeStats { n: v.len(), median: percentile(v, 50.0), p90: percentile(v, 90.0), hist: histogram(v, 25, 0.0, 0.5) }
    }
}

/// Structure tensor of a gray image: (orientation of the streaks in radians, coherence, trace).
pub fn structure(gray: &GrayF, pre: f64, sigma: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let g = gaussian(gray, pre);
    let (gx, gy) = sobel(&g);
    let prod = |a: &GrayF, b: &GrayF| GrayF { w: a.w, h: a.h, d: a.d.iter().zip(&b.d).map(|(x, y)| x * y).collect() };
    let (jxx, jyy, jxy) = (gaussian(&prod(&gx, &gx), sigma), gaussian(&prod(&gy, &gy), sigma), gaussian(&prod(&gx, &gy), sigma));
    let n = gray.d.len();
    let (mut ang, mut coh, mut tr) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        let (xx, yy, xy) = (jxx.d[i] as f64, jyy.d[i] as f64, jxy.d[i] as f64);
        tr[i] = xx + yy;
        coh[i] = ((xx - yy).powi(2) + 4.0 * xy * xy).sqrt() / (tr[i] + 1e-6);
        ang[i] = 0.5 * (2.0 * xy).atan2(xx - yy) + PI / 2.0;
    }
    (ang, coh, tr)
}

/// Slopes |tan(angle)| x (deg per px vertical) / (deg per px horizontal) where coherence > 0.6 and the trace is above
/// its 60th percentile; the rows of the top 5 deg are left out.
pub fn slopes(gray: &GrayF, deg_x: f64, deg_y: f64, m: usize) -> Vec<f64> {
    let (ang, coh, tr) = structure(gray, m as f64, 5.0 * m as f64);
    let t60 = percentile(&tr, 60.0);
    let skip = (5.0 / deg_y) as usize;
    (skip * gray.w..gray.d.len()).filter(|&i| coh[i] > 0.6 && tr[i] > t60).map(|i| ang[i].tan().abs() * deg_y / deg_x).collect()
}

/// Degrees per pixel of the slope layout: (hour angle across, declination up).
pub fn layout_deg(sky: &Sky, m: usize) -> (f64, f64) {
    let (w, h) = layout(m);
    (360.0 / w as f64, (sky.dec_top + 90.0) / h as f64)
}

/// Gray frame laid out by declination at the slope-test size.
pub fn real_layout(gray: &[u8], w: usize, h: usize, cam: &Cam, sky: &Sky, m: usize) -> GrayF {
    let (lw, lh) = layout(m);
    let d = remap(gray, w, h, 1, lw, lh, |x, y| sky.cel_src(cam, x, y, lw, lh));
    GrayF::from_u8(lw, lh, &d)
}

/// numpy.random.default_rng(seed): SeedSequence and PCG64, with next_double as numpy draws it.
pub struct NpRng {
    state: u128,
    inc: u128,
}

impl NpRng {
    pub fn new(seed: u64) -> NpRng {
        const INIT_A: u32 = 0x43b0d7e5;
        const MULT_A: u32 = 0x931e8875;
        const INIT_B: u32 = 0x8b51f9dd;
        const MULT_B: u32 = 0x58f38ded;
        let mix = |x: u32, y: u32| {
            let r = 0xca01f9ddu32.wrapping_mul(x).wrapping_sub(0x4973f715u32.wrapping_mul(y));
            r ^ (r >> 16)
        };
        let mut entropy = vec![seed as u32];
        if seed >> 32 != 0 {
            entropy.push((seed >> 32) as u32);
        }
        let mut hc = INIT_A;
        let mut hashmix = |v: u32| {
            let mut v = v ^ hc;
            hc = hc.wrapping_mul(MULT_A);
            v = v.wrapping_mul(hc);
            v ^ (v >> 16)
        };
        let mut pool = [0u32; 4];
        for (i, p) in pool.iter_mut().enumerate() {
            *p = hashmix(*entropy.get(i).unwrap_or(&0));
        }
        for src in 0..4 {
            for dst in 0..4 {
                if src != dst {
                    let h = hashmix(pool[src]);
                    pool[dst] = mix(pool[dst], h);
                }
            }
        }
        for &e in entropy.iter().skip(4) {
            for dst in 0..4 {
                let h = hashmix(e);
                pool[dst] = mix(pool[dst], h);
            }
        }
        let mut hb = INIT_B;
        let words: Vec<u32> = (0..8)
            .map(|i| {
                let mut v = pool[i % 4] ^ hb;
                hb = hb.wrapping_mul(MULT_B);
                v = v.wrapping_mul(hb);
                v ^ (v >> 16)
            })
            .collect();
        let w64: Vec<u64> = words.chunks(2).map(|c| c[0] as u64 | (c[1] as u64) << 32).collect();
        let (seed128, inc128) = ((w64[0] as u128) << 64 | w64[1] as u128, (w64[2] as u128) << 64 | w64[3] as u128);
        let mut r = NpRng { state: 0, inc: (inc128 << 1) | 1 };
        r.step();
        r.state = r.state.wrapping_add(seed128);
        r.step();
        r
    }
    fn step(&mut self) {
        const MULT: u128 = 0x2360ED051FC65DA44385DF649FCCF645;
        self.state = self.state.wrapping_mul(MULT).wrapping_add(self.inc);
    }
    pub fn next_u64(&mut self) -> u64 {
        self.step();
        let s = self.state;
        ((s >> 64) as u64 ^ s as u64).rotate_right((s >> 122) as u32)
    }
    pub fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * ((self.next_u64() >> 11) as f64 * (1.0 / 9007199254740992.0))
    }
}

/// Synthetic tracks (fit_tests.tracks): hour angle turns at `om` rad per frame for `nfr` frames;
/// declination moves away from the celestial equator by drift x |hour angle|. Returns per star: (h, dec deg, visible).
pub fn tracks(cam: &Cam, sky: &Sky, om: f64, nfr: usize, drift: f64) -> Vec<Vec<(f64, f64, bool)>> {
    tracks_n(cam, sky, om, nfr, drift, NSTAR)
}

/// As `tracks`, with `n` stars (the first NSTAR are those of `tracks`).
pub fn tracks_n(cam: &Cam, sky: &Sky, om: f64, nfr: usize, drift: f64, n: usize) -> Vec<Vec<(f64, f64, bool)>> {
    let mut rng = NpRng::new(SEED);
    let h0: Vec<f64> = (0..n).map(|_| rng.uniform(-PI, PI)).collect();
    let d0: Vec<f64> = (0..n).map(|_| rng.uniform(-1.0, 55f64.to_radians().sin()).asin().to_degrees()).collect();
    (0..n)
        .map(|i| {
            (0..nfr)
                .map(|t| {
                    let h = h0[i] + om * (t as f64 - nfr as f64 / 2.0);
                    let dec = (d0[i] + d0[i].signum() * drift * h.abs().to_degrees()).clamp(-89.5, 89.5);
                    let ok = match cam {
                        Cam::Fisheye(f) => f.pix(sky.cel_v(h, dec.to_radians())).2 < sky.lim * 0.97,
                        Cam::Equirect(_) | Cam::Panorama(_) => true,
                    };
                    (h, dec, ok)
                })
                .collect()
        })
        .collect()
}

/// Synthetic tracks drawn into the declination layout, value 230. The line width 3 (layout scale 1) or 4 (scale 2)
/// covers the same pixels as OpenCV's anti-aliased line of thickness 2 or 3.
pub fn synth_layout(cam: &Cam, sky: &Sky, om: f64, nfr: usize, drift: f64, m: usize) -> GrayF {
    let (w, h) = layout(m);
    let line_w = 2.0 + m as f64;
    let mut img = vec![0u8; w * h];
    for tr in tracks(cam, sky, om, nfr, drift) {
        let pts: Vec<(f64, f64)> = tr
            .iter()
            .filter(|p| p.2)
            .map(|&(hh, dec, _)| {
                let x = ((hh + PI).rem_euclid(TAU)) / TAU * w as f64;
                let y = (sky.dec_top - dec) / (sky.dec_top + 90.0) * h as f64;
                (x.trunc(), y.trunc())
            })
            .collect();
        for p in pts.windows(2) {
            if (p[0].0 - p[1].0).abs() < w as f64 / 2.0 {
                line(&mut img, w, h, 1, p[0], p[1], &[230], line_w);
            }
        }
    }
    GrayF::from_u8(w, h, &img)
}

/// Heads of the synthetic tracks, frame by frame, in the pixels of `cam`.
/// Control heads for the rotation test: each star only while it is in the covered sky and inside the frame (w x h),
/// as a camera sees it; 2,000 stars, so a narrow frame still holds enough of them.
pub fn track_heads_inside(cam: &Cam, sky: &Sky, om: f64, nfr: usize, drift: f64, w: usize, h: usize) -> Vec<Vec<(f64, f64)>> {
    let tr = tracks_n(cam, sky, om, nfr, drift, 2000);
    (0..nfr)
        .map(|t| {
            tr.iter()
                .filter(|s| s[t].2)
                .filter_map(|s| cam.pix(sky.cel_v(s[t].0, s[t].1.to_radians()), std::f64::consts::PI))
                .filter(|q| q.0 >= 0.0 && q.1 >= 0.0 && q.0 < w as f64 && q.1 < h as f64)
                .collect()
        })
        .collect()
}

pub fn track_heads(cam: &Cam, sky: &Sky, om: f64, nfr: usize, drift: f64) -> Vec<Vec<(f64, f64)>> {
    let tr = tracks(cam, sky, om, nfr, drift);
    (0..nfr)
        .map(|t| {
            tr.iter()
                .filter(|s| s[t].2)
                .filter_map(|s| cam.pix(sky.cel_v(s[t].0, s[t].1.to_radians()), std::f64::consts::PI))
                .collect()
        })
        .collect()
}

#[derive(Clone, Debug, Serialize)]
pub struct SlopeTest {
    pub real: SlopeStats,
    pub fixed: SlopeStats,
    pub drift: SlopeStats,
    pub drift_rate: f64,
    pub layout_w: usize,
    pub layout_h: usize,
    pub sigma_pre: f64,
    pub sigma_tensor: f64,
    pub deg_per_px_x: f64,
    pub deg_per_px_y: f64,
    pub om_rad_per_frame: f64,
    pub frames: usize,
    pub stars: usize,
    pub seed: u64,
}

pub fn run(real: &GrayF, cam: &Cam, sky: &Sky, om: f64, nfr: usize, m: usize) -> SlopeTest {
    let (dx, dy) = layout_deg(sky, m);
    let (lw, lh) = layout(m);
    let (r, (f, d)) = rayon::join(
        || slopes(real, dx, dy, m),
        || rayon::join(|| slopes(&synth_layout(cam, sky, om, nfr, 0.0, m), dx, dy, m), || slopes(&synth_layout(cam, sky, om, nfr, DRIFT, m), dx, dy, m)),
    );
    SlopeTest {
        real: SlopeStats::of(&r),
        fixed: SlopeStats::of(&f),
        drift: SlopeStats::of(&d),
        drift_rate: DRIFT,
        layout_w: lw,
        layout_h: lh,
        sigma_pre: m as f64,
        sigma_tensor: 5.0 * m as f64,
        deg_per_px_x: dx,
        deg_per_px_y: dy,
        om_rad_per_frame: om,
        frames: nfr,
        stars: NSTAR,
        seed: SEED,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{axis, Equirect, Fisheye};

    #[test]
    fn narrow_field_rotation_controls_stay_in_frame() {
        // a 60 deg rectilinear frame, the pole 50 deg off the lens axis (outside the frame), 0.25 deg per frame
        let (w, h) = (1024usize, 576usize);
        let f = Fisheye { cx: 512.0, cy: 288.0, k: 512.0 / 30f64.to_radians().tan(), model: crate::camera::Lens::Rectilinear };
        let cam = Cam::Fisheye(f);
        let s = axis(50f64.to_radians(), 0.3);
        let a = 0.25f64.to_radians();
        let sky = Sky::new(&cam, s, Some(a), None, None, 89f64.to_radians());
        let nfr = 231;
        let fixed = track_heads_inside(&cam, &sky, a, nfr, 0.0, w, h);
        let drift = track_heads_inside(&cam, &sky, a, nfr, DRIFT, w, h);
        assert!(fixed[0].len() >= 30, "{} stars in the frame", fixed[0].len());
        assert!(fixed.iter().flatten().all(|p| p.0 >= 0.0 && p.1 >= 0.0 && p.0 < w as f64 && p.1 < h as f64));
        let fr = Some((w as f64, h as f64));
        let m = crate::track::Model::Fisheye(crate::camera::Lens::Rectilinear);
        let q = [f.cx, f.cy, f.k, 50f64.to_radians(), 0.3, a];
        let fx = crate::track::gap_test(&fixed, m, &q, a, 90, 40.0 * 1024.0 / 2048.0, fr).unwrap();
        let dr = crate::track::gap_test(&drift, m, &q, a, 90, 40.0 * 1024.0 / 2048.0, fr).unwrap();
        assert!(fx.median_px < 0.05 && fx.matched > 0.9, "{fx:?}");
        assert!(dr.median_px > 2.0 && dr.matched > 0.2, "{dr:?}");
    }

    #[test]
    fn numpy_default_rng() {
        // numpy.random.default_rng(7).uniform(-pi, pi, 3)
        let mut r = NpRng::new(7);
        let v: Vec<f64> = (0..3).map(|_| r.uniform(-PI, PI)).collect();
        let want = [0.7859979977652181, 2.4957679180609933, 1.7321842783482628];
        for (a, b) in v.iter().zip(want) {
            assert!((a - b).abs() < 1e-12, "{v:?}");
        }
    }

    fn eso_sky() -> (Cam, Sky) {
        let cam = Cam::Fisheye(Fisheye { cx: 538.958933833566, cy: 524.2181385013639, k: 343.3106261343704, model: crate::camera::Lens::Equidistant });
        let sky = Sky::new(&cam, axis(-2.14964655943821, 7.229223428599379), Some(-0.010281490320070029), Some(-29.26), None, 512.0 / 343.3106261343704);
        (cam, sky)
    }

    #[test]
    fn slope_of_fixed_and_drifting_sky() {
        let (cam, sky) = eso_sky();
        let om = 0.010281490320070029 / 5.0;
        let t = run(&GrayF::new(1600, 800), &cam, &sky, om, 230, 1);
        assert!(t.fixed.median < 0.01, "fixed {}", t.fixed.median);
        assert!((t.drift.median - 0.25).abs() < 0.02, "drift {}", t.drift.median);
    }

    #[test]
    fn slope_on_equirect_sky() {
        let cam = Cam::Equirect(Equirect { w: 2048, h: 1024 });
        let sky = Sky::new(&cam, axis(0.9, 1.0), Some(0.01), None, None, PI);
        let t = run(&GrayF::new(1600, 800), &cam, &sky, 0.002, 230, 1);
        assert!(t.fixed.median < 0.01 && (t.drift.median - 0.25).abs() < 0.02, "{} {}", t.fixed.median, t.drift.median);
    }
}
