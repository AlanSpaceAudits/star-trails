//! Per-track pole (Kapali et al., 2025, Sec. 4.2.1): the heads are linked into tracks without the fitted rotation, each
//! track long enough (7.5 deg of turn, half an hour) gets its own small circle on the sphere, and the median of the
//! circle centres is a second pole that shares neither the pair model nor the refit trim with the rotation fit.

use crate::camera::{angle, axis, dot, normalize, scale, Cam, V3};
use crate::imgproc::percentile;
use crate::lm;
use crate::track::{nearest, Detect};
use serde::Serialize;

#[derive(Clone, Debug, Serialize)]
pub struct TrackPoles {
    /// Tracks used and the turn each must cover (deg).
    pub tracks: usize,
    pub min_turn_deg: f64,
    /// Median of the per-track centres (oriented to the visible pole), lens frame.
    pub pole: V3,
    /// Its angle from the lens axis and from the pole of the rotation fit (deg).
    pub angle_deg: f64,
    pub offset_deg: f64,
    /// Median absolute deviation of the per-track centres from their median (deg), and the share more than 3 MAD off.
    pub mad_deg: f64,
    pub outlier_share: f64,
    /// Slope of (per-track pole angle from the lens axis) against (the track's mean angle from the lens axis), deg/deg:
    /// near 0 when the lens rule fits; a slope shows a lens rule that stretches or squeezes the edge.
    pub slope: f64,
    /// Per track: mean angle of its heads from the lens axis (deg), angle of its centre from the lens axis (deg).
    pub per_track: Vec<(f64, f64)>,
}

/// Tracks of heads: links from entry k to k + step (mutual nearest heads whose motion continues one step later, as for
/// the pairs), chained. Returns each track as its head positions (detection grid).
pub fn link(heads: &[Vec<(f64, f64)>], d: &Detect) -> Vec<Vec<(f64, f64)>> {
    link_timed(heads, d).into_iter().map(|t| t.1).collect()
}

/// As `link`, with the entry of each track's first head (the heads follow every `step` entries).
pub fn link_timed(heads: &[Vec<(f64, f64)>], d: &Detect) -> Vec<(usize, Vec<(f64, f64)>)> {
    let s = d.step.max(1);
    let mut tracks: Vec<(usize, Vec<(f64, f64)>)> = vec![];
    // open[k]: for each head of entry k, the index of its track
    let mut open: Vec<Option<usize>> = vec![];
    let mut k = 0;
    while k < heads.len() {
        let a = &heads[k];
        let mut next_open: Vec<Option<usize>> = vec![None; heads.get(k + s).map_or(0, |b| b.len())];
        if k == 0 || open.len() != a.len() {
            open = vec![None; a.len()];
        }
        if let Some(b) = heads.get(k + s).filter(|b| !b.is_empty() && !a.is_empty()) {
            let fwd = nearest(b, a, d.max_dist);
            let back = nearest(a, b, d.max_dist);
            let c = heads.get(k + 2 * s);
            for (i, j) in fwd.iter().enumerate() {
                let Some(j) = *j else { continue };
                if back[j] != Some(i) {
                    continue;
                }
                let (p, q) = (a[i], b[j]);
                if let Some(c) = c.filter(|c| !c.is_empty()) {
                    let pred = (2.0 * q.0 - p.0, 2.0 * q.1 - p.1);
                    let tol = 1.0 + 0.3 * (q.0 - p.0).hypot(q.1 - p.1);
                    if !c.iter().any(|r| (r.0 - pred.0).hypot(r.1 - pred.1) < tol) {
                        continue;
                    }
                }
                let t = match open[i] {
                    Some(t) => t,
                    None => {
                        tracks.push((k, vec![p]));
                        tracks.len() - 1
                    }
                };
                tracks[t].1.push(q);
                next_open[j] = Some(t);
            }
        }
        open = next_open;
        k += s;
    }
    tracks
}

/// Centre of the small circle through unit vectors `v`: the direction c that makes angle(c, v_i) the same for all i.
/// Start: the normal of the plane through the points (smallest eigenvector of their covariance); then least squares.
pub fn small_circle(v: &[V3], near: V3) -> Option<V3> {
    if v.len() < 5 {
        return None;
    }
    let n = v.len() as f64;
    let m = [v.iter().map(|p| p[0]).sum::<f64>() / n, v.iter().map(|p| p[1]).sum::<f64>() / n, v.iter().map(|p| p[2]).sum::<f64>() / n];
    let mut c = [[0.0f64; 3]; 3];
    for p in v {
        let d = [p[0] - m[0], p[1] - m[1], p[2] - m[2]];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] += d[i] * d[j];
            }
        }
    }
    let e = smallest_eigvec(c);
    let e = if dot(e, near) >= 0.0 { e } else { scale(e, -1.0) };
    let q0 = [e[2].clamp(-1.0, 1.0).acos(), e[1].atan2(e[0])];
    let res = |q: &[f64]| -> Vec<f64> {
        let a = axis(q[0], q[1]);
        let d: Vec<f64> = v.iter().map(|p| angle(a, *p)).collect();
        let mean = d.iter().sum::<f64>() / d.len() as f64;
        d.iter().map(|x| x - mean).collect()
    };
    let r = lm::solve(res, &q0);
    let c = axis(r.x[0], r.x[1]);
    Some(if dot(c, near) >= 0.0 { c } else { scale(c, -1.0) })
}

fn smallest_eigvec(a: [[f64; 3]; 3]) -> V3 {
    // inverse iteration on a + small shift: converges to the eigenvector of the smallest eigenvalue
    let tr = a[0][0] + a[1][1] + a[2][2];
    let sh = 1e-9 * tr.max(1e-12);
    let m = [[a[0][0] + sh, a[0][1], a[0][2]], [a[1][0], a[1][1] + sh, a[1][2]], [a[2][0], a[2][1], a[2][2] + sh]];
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if det.abs() < 1e-300 {
        return [0.0, 0.0, 1.0];
    }
    let inv = [
        [(m[1][1] * m[2][2] - m[1][2] * m[2][1]) / det, (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / det, (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / det],
        [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / det, (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / det, (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / det],
        [(m[1][0] * m[2][1] - m[1][1] * m[2][0]) / det, (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / det, (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / det],
    ];
    let mut x = normalize([1.0, 0.7, 0.3]);
    for _ in 0..60 {
        let y = [
            inv[0][0] * x[0] + inv[0][1] * x[1] + inv[0][2] * x[2],
            inv[1][0] * x[0] + inv[1][1] * x[1] + inv[1][2] * x[2],
            inv[2][0] * x[0] + inv[2][1] * x[1] + inv[2][2] * x[2],
        ];
        x = normalize(y);
    }
    x
}

/// The per-track pole: tracks covering at least 7.5 deg of turn (`turn_per_step` rad per link), heads to directions by
/// `cam` (detection grid), one small circle per track, the component-wise median of the centres. `pole`: the visible
/// pole of the rotation fit, for orientation and the offset.
pub fn poles(heads: &[Vec<(f64, f64)>], d: &Detect, cam: &Cam, turn_per_step: f64, pole: V3) -> Option<TrackPoles> {
    let min_turn = 7.5f64.to_radians();
    let min_links = (min_turn / turn_per_step.abs().max(1e-9)).ceil() as usize;
    let tracks: Vec<Vec<(f64, f64)>> = link(heads, d).into_iter().filter(|t| t.len() > min_links.max(5)).collect();
    let z = [0.0, 0.0, 1.0];
    let fits: Vec<(V3, f64)> = {
        use rayon::prelude::*;
        tracks
            .par_iter()
            .filter_map(|t| {
                let v: Vec<V3> = t.iter().map(|p| cam.ray(p.0, p.1)).collect();
                let c = small_circle(&v, pole)?;
                let mean_th = v.iter().map(|p| angle(*p, z)).sum::<f64>() / v.len() as f64;
                Some((c, mean_th.to_degrees()))
            })
            .collect()
    };
    if fits.len() < 10 {
        return None;
    }
    let med = |k: usize| percentile(&fits.iter().map(|f| f.0[k]).collect::<Vec<_>>(), 50.0);
    let m = normalize([med(0), med(1), med(2)]);
    let dev: Vec<f64> = fits.iter().map(|f| angle(f.0, m).to_degrees()).collect();
    let mad = percentile(&dev, 50.0);
    let out = dev.iter().filter(|&&x| x > 3.0 * mad.max(1e-6)).count() as f64 / dev.len() as f64;
    // per-track pole angle from the lens axis against the track's mean angle, on the tracks within 3 MAD
    let pts: Vec<(f64, f64)> = fits.iter().zip(&dev).filter(|(_, &d)| d <= 3.0 * mad.max(1e-6)).map(|(f, _)| (f.1, angle(f.0, z).to_degrees())).collect();
    let n = pts.len() as f64;
    let (mx, my) = (pts.iter().map(|p| p.0).sum::<f64>() / n, pts.iter().map(|p| p.1).sum::<f64>() / n);
    let sxx: f64 = pts.iter().map(|p| (p.0 - mx).powi(2)).sum();
    let slope = if sxx > 1e-9 { pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / sxx } else { 0.0 };
    Some(TrackPoles {
        tracks: fits.len(),
        min_turn_deg: 7.5,
        pole: m,
        angle_deg: angle(m, z).to_degrees(),
        offset_deg: angle(m, pole).to_degrees(),
        mad_deg: mad,
        outlier_share: out,
        slope,
        per_track: fits.iter().map(|f| (f.1, angle(f.0, z).to_degrees())).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::{rotate, Fisheye, Lens};

    #[test]
    fn small_circle_finds_its_centre() {
        let c = normalize([0.3, -0.2, 0.9]);
        let v0 = normalize([0.9, 0.1, 0.4]);
        let v: Vec<V3> = (0..40).map(|k| rotate(v0, c, 0.004 * k as f64)).collect();
        let got = small_circle(&v, [0.0, 0.0, 1.0]).unwrap();
        assert!(angle(got, c).to_degrees() < 0.05, "{}", angle(got, c).to_degrees());
    }

    #[test]
    fn tracks_give_the_pole() {
        // heads of 300 stars turning about a pole 60 deg from the lens axis, 0.25 deg per frame, step 1
        let cam = Fisheye { cx: 512.0, cy: 512.0, k: 330.0, model: Lens::Equidistant };
        let pole = normalize([60f64.to_radians().sin(), 0.0, 60f64.to_radians().cos()]);
        let mut rng = crate::slope::NpRng::new(5);
        let stars: Vec<V3> = (0..300).map(|_| {
            let z = rng.uniform(0.2, 1.0);
            let ph = rng.uniform(0.0, std::f64::consts::TAU);
            [(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]
        }).collect();
        let a = 0.25f64.to_radians();
        let heads: Vec<Vec<(f64, f64)>> = (0..60)
            .map(|t| stars.iter().map(|&v| rotate(v, pole, a * t as f64)).filter(|v| v[2] > 0.05).map(|v| { let p = cam.pix(v); (p.0, p.1) }).collect())
            .collect();
        let d = Detect { step: 1, ..Detect::new(1024.0, 1) };
        let r = poles(&heads, &d, &Cam::Fisheye(cam), a, pole).unwrap();
        assert!(r.offset_deg < 0.1 && r.mad_deg < 0.2 && r.tracks > 50, "{r:?}");
    }
}
