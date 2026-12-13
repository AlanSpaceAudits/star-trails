//! Ring spacing: circles every 10 deg from the fitted pole drawn in the frame, with the pixel gap between neighbouring
//! circles along 8 directions, and a measured check from pairs of tracked stars. Presentation only: it changes no
//! measured number.

use crate::camera::{angle, Cam, V3};
use crate::pipeline::{scale_cam, Analysis};
use serde::Serialize;

#[derive(Clone, Debug, Serialize)]
pub struct Direction {
    /// Hour angle of the direction (deg), 0 toward the zenith side of the pole.
    pub hour_deg: f64,
    /// (angle from the pole of the inner ring, deg; pixel gap to the next ring, px; mid point x, y)
    pub gaps: Vec<(f64, f64, f64, f64)>,
}

#[derive(Clone, Debug, Serialize)]
pub struct PairSeries {
    /// Separation on the sky (deg) and its spread over the run (deg, should be near 0).
    pub sep_deg: f64,
    pub sep_sd_deg: f64,
    /// (frame entry, pixel separation / median pixel separation)
    pub series: Vec<(usize, f64)>,
    /// (largest - smallest) / median pixel separation, per cent.
    pub range_pct: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct RingSpacing {
    /// Angles of the rings from the pole, deg.
    pub rings_deg: Vec<f64>,
    pub directions: Vec<Direction>,
    /// 360 frame: (altitude deg, px per deg along the ring of azimuth W/360/cos(alt), px per deg across H/180).
    pub equirect_scale: Vec<(f64, f64, f64)>,
    pub pairs: Vec<PairSeries>,
    /// Median and 90th percentile of the pairs' ranges, per cent.
    pub pairs_median_pct: Option<f64>,
    pub pairs_p90_pct: Option<f64>,
}

/// Pixel of a direction in the input frame, when the camera shows it.
fn pix(cam: &Cam, v: V3, lim: f64, w: usize, h: usize) -> Option<(f64, f64)> {
    let p = cam.pix(v, lim)?;
    (p.0 >= 0.0 && p.1 >= 0.0 && p.0 < w as f64 && p.1 < h as f64).then_some(p)
}

/// Points of the ring `a` deg from the pole in the input frame (None where the frame does not show it).
pub fn ring_points(an: &Analysis, a: f64) -> Vec<Option<(f64, f64)>> {
    (0..=720).map(|k| pix(&an.cam, an.sky.cel_v((k as f64 * 0.5).to_radians(), (a - 90.0).to_radians()), an.sky.lim, an.w, an.h)).collect()
}

pub fn compute(an: &Analysis) -> RingSpacing {
    let sky = &an.sky;
    let rings: Vec<f64> = (0..18).map(|k| 10.0 * k as f64).filter(|&a| (0..=720).any(|k| pix(&an.cam, sky.cel_v((k as f64 * 0.5).to_radians(), (a - 90.0).to_radians()), sky.lim, an.w, an.h).is_some()) || a == 0.0).collect();
    let directions = (0..8)
        .map(|k| {
            let hh = (k as f64 * 45.0).to_radians();
            let pts: Vec<Option<(f64, f64)>> = (0..18).map(|j| pix(&an.cam, sky.cel_v(hh, (10.0 * j as f64 - 90.0).to_radians()), sky.lim, an.w, an.h)).collect();
            let gaps = (0..17)
                .filter_map(|j| match (pts[j], pts[j + 1]) {
                    // a step across the seam of a 360 frame (or a panorama) wraps: not a gap
                    (Some(p), Some(q)) if (q.0 - p.0).abs() < an.w as f64 / 2.0 => Some((10.0 * j as f64, (q.0 - p.0).hypot(q.1 - p.1), (p.0 + q.0) / 2.0, (p.1 + q.1) / 2.0)),
                    _ => None,
                })
                .collect();
            Direction { hour_deg: k as f64 * 45.0, gaps }
        })
        .collect();
    let equirect_scale = match an.cam {
        Cam::Equirect(e) => (0..9).map(|k| {
            let alt = 10.0 * k as f64;
            (alt, e.w as f64 / 360.0 / alt.to_radians().cos().max(1e-6), e.h as f64 / 180.0)
        }).collect(),
        _ => vec![],
    };
    // measured: tracked star pairs, the same two stars at a fixed distance on the sky
    let mut pairs = vec![];
    if let Some(d) = an.detect {
        let tr: Vec<(usize, Vec<(f64, f64)>)> = crate::tracks::link_timed(&an.heads, &d).into_iter().filter(|t| t.1.len() >= 30).collect();
        let cam = scale_cam(&an.cam, 1.0 / d.factor as f64, an.w / d.factor, an.h / d.factor);
        let step = d.step.max(1);
        let mut cand = vec![];
        'outer: for i in 0..tr.len() {
            for j in i + 1..tr.len() {
                let (s, e) = (tr[i].0.max(tr[j].0), (tr[i].0 + step * (tr[i].1.len() - 1)).min(tr[j].0 + step * (tr[j].1.len() - 1)));
                if e < s + 30 * step {
                    continue;
                }
                let at = |t: &(usize, Vec<(f64, f64)>), k: usize| t.1[(k - t.0) / step];
                let ks: Vec<usize> = (s..=e).step_by(step).collect();
                let px: Vec<f64> = ks.iter().map(|&k| {
                    let (a, b) = (at(&tr[i], k), at(&tr[j], k));
                    (a.0 - b.0).hypot(a.1 - b.1)
                }).collect();
                let sk: Vec<f64> = ks.iter().map(|&k| angle(cam.ray(at(&tr[i], k).0, at(&tr[i], k).1), cam.ray(at(&tr[j], k).0, at(&tr[j], k).1)).to_degrees()).collect();
                let msep = sk.iter().sum::<f64>() / sk.len() as f64;
                let sd = (sk.iter().map(|x| (x - msep).powi(2)).sum::<f64>() / sk.len() as f64).sqrt();
                if !(5.0..=40.0).contains(&msep) || sd > 0.3 {
                    continue;
                }
                let mut sorted = px.clone();
                sorted.sort_by(|a, b| a.total_cmp(b));
                let med = sorted[sorted.len() / 2].max(1e-9);
                cand.push(PairSeries {
                    sep_deg: msep,
                    sep_sd_deg: sd,
                    series: ks.iter().zip(&px).map(|(&k, &p)| (k, p / med)).collect(),
                    range_pct: (sorted[sorted.len() - 1] - sorted[0]) / med * 100.0,
                });
                if cand.len() >= 400 {
                    break 'outer;
                }
            }
        }
        // the longest-followed pairs first
        cand.sort_by(|a, b| b.series.len().cmp(&a.series.len()));
        pairs = cand;
    }
    let rr: Vec<f64> = pairs.iter().map(|p| p.range_pct).collect();
    let pct = |q: f64| {
        let mut v = rr.clone();
        v.sort_by(|a, b| a.total_cmp(b));
        (!v.is_empty()).then(|| v[((v.len() - 1) as f64 * q) as usize])
    };
    let (m, p90) = (pct(0.5), pct(0.9));
    pairs.truncate(12);
    RingSpacing { rings_deg: rings, directions, equirect_scale, pairs, pairs_median_pct: m, pairs_p90_pct: p90 }
}

/// 3 x 5 digits (and the degree sign, 'p', 'x') for labels in exported images.
fn glyph(c: char) -> Option<[u8; 5]> {
    Some(match c {
        '0' => [7, 5, 5, 5, 7],
        '1' => [2, 6, 2, 2, 7],
        '2' => [7, 1, 7, 4, 7],
        '3' => [7, 1, 7, 1, 7],
        '4' => [5, 5, 7, 1, 1],
        '5' => [7, 4, 7, 1, 7],
        '6' => [7, 4, 7, 5, 7],
        '7' => [7, 1, 1, 1, 1],
        '8' => [7, 5, 7, 5, 7],
        '9' => [7, 5, 7, 1, 7],
        '.' => [0, 0, 0, 0, 2],
        '°' => [7, 5, 7, 0, 0],
        'p' => [0, 7, 5, 7, 4],
        'x' => [0, 5, 2, 5, 0],
        '+' => [0, 2, 7, 2, 0],
        '-' => [0, 0, 7, 0, 0],
        ' ' => [0, 0, 0, 0, 0],
        _ => return None,
    })
}

/// Writes `text` (digits, '.', '°', "px") at (x, y) in pixels `s` px wide, with a dark outline.
pub fn label(img: &mut image::RgbImage, x: f64, y: f64, text: &str, s: u32, col: [u8; 3]) {
    let (w, h) = (img.width() as i64, img.height() as i64);
    for pass in 0..2 {
        let mut cx = x as i64;
        for c in text.chars() {
            let Some(g) = glyph(c) else { continue };
            for (r, bits) in g.iter().enumerate() {
                for b in 0..3 {
                    if bits >> (2 - b) & 1 == 1 {
                        for dy in 0..s as i64 {
                            for dx in 0..s as i64 {
                                let (px, py) = (cx + b as i64 * s as i64 + dx, y as i64 + r as i64 * s as i64 + dy);
                                if pass == 0 {
                                    for (ox, oy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1)] {
                                        let (qx, qy) = (px + ox * s as i64 / 2 + ox, py + oy * s as i64 / 2 + oy);
                                        if qx >= 0 && qy >= 0 && qx < w && qy < h {
                                            img.put_pixel(qx as u32, qy as u32, image::Rgb([0, 0, 0]));
                                        }
                                    }
                                } else if px >= 0 && py >= 0 && px < w && py < h {
                                    img.put_pixel(px as u32, py as u32, image::Rgb(col));
                                }
                            }
                        }
                    }
                }
            }
            cx += 4 * s as i64;
        }
    }
}

/// The input frame with the rings, their angles from the pole and the pixel gaps along 8 directions.
pub fn draw(img: &mut image::RgbImage, an: &Analysis, rs: &RingSpacing) {
    let (w, h) = (img.width() as usize, img.height() as usize);
    let f = w as f64 / an.w as f64;
    let lw = (w as f64 / 900.0).max(1.5);
    let s = ((w as f64 / 900.0).round() as u32).max(2);
    for &a in &rs.rings_deg {
        let pts: Vec<Option<(f64, f64)>> = ring_points(an, a).into_iter().map(|p| p.map(|(x, y)| (x * f, y * f))).collect();
        crate::imgproc::polyline(img, w, h, 3, &pts, &crate::sky::AMBER, lw, w as f64 / 2.0);
        if let Some((x, y)) = pts.iter().flatten().next().copied() {
            label(img, x + 4.0, y + 4.0, &format!("{a:.0}°"), s, crate::sky::AMBER);
        }
    }
    // each 10 deg step along the 8 directions as its own segment: alternating colours, end ticks, the gap at its middle
    const SEG: [[u8; 3]; 2] = [[110, 210, 230], [40, 110, 255]];
    for d in &rs.directions {
        let hh = d.hour_deg.to_radians();
        for (n, &(a0, g, x, y)) in d.gaps.iter().enumerate() {
            let pts: Vec<Option<(f64, f64)>> = (0..=10)
                .map(|k| pix(&an.cam, an.sky.cel_v(hh, (a0 + k as f64 - 90.0).to_radians()), an.sky.lim, an.w, an.h).map(|p| (p.0 * f, p.1 * f)))
                .collect();
            let col = SEG[n % 2];
            crate::imgproc::polyline(img, w, h, 3, &pts, &col, 1.6 * lw, w as f64 / 2.0);
            for e in [pts.first(), pts.last()].into_iter().flatten().flatten() {
                // a short tick across the segment at each ring
                let t = 3.0 * lw;
                crate::imgproc::polyline(img, w, h, 3, &[Some((e.0 - t, e.1 - t)), Some((e.0 + t, e.1 + t))], &col, lw, f64::INFINITY);
            }
            label(img, x * f + 3.0, y * f - 3.0 * s as f64, &format!("{g:.0}px"), s, col);
        }
    }
}

/// The same 10 deg steps in the declination layout: straight segments of equal length at the 8 hour angles of the
/// Ring spacing directions, alternating colours, labelled 10°.
pub fn draw_layout(img: &mut image::RgbImage, sky: &crate::sky::Sky) {
    const SEG: [[u8; 3]; 2] = [[110, 210, 230], [40, 110, 255]];
    let (w, h) = (img.width() as usize, img.height() as usize);
    let lw = (w as f64 / 900.0).max(1.5);
    let s = ((w as f64 / 1200.0).round() as u32).max(1);
    let rows: Vec<f64> = sky.circle_decs().into_iter().map(|d| sky.cel_row(d, h)).collect();
    // the pole row (dec -90) closes the first step
    let mut rows_all = vec![sky.cel_row(-90.0, h)];
    rows_all.extend(rows);
    for k in 0..8 {
        let x = ((k as f64 * 45.0).to_radians() + std::f64::consts::PI) / std::f64::consts::TAU * w as f64;
        for (n, pr) in rows_all.windows(2).enumerate() {
            let col = SEG[n % 2];
            crate::imgproc::polyline(img, w, h, 3, &[Some((x, pr[0])), Some((x, pr[1]))], &col, 1.6 * lw, f64::INFINITY);
            for y in [pr[0], pr[1]] {
                crate::imgproc::polyline(img, w, h, 3, &[Some((x - 3.0 * lw, y)), Some((x + 3.0 * lw, y))], &col, lw, f64::INFINITY);
            }
            label(img, x + 4.0, (pr[0] + pr[1]) / 2.0 - 2.5 * s as f64, "10°", s, col);
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn digits_render() {
        let mut img = image::RgbImage::new(60, 20);
        super::label(&mut img, 2.0, 2.0, "10° 37px", 2, [255, 255, 255]);
        assert!(img.pixels().any(|p| p.0 == [255, 255, 255]));
    }
}
