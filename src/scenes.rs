//! Scenes of a clip: hard cuts and crossfades between different views. A transition is a run of frame differences
//! well above the clip's usual level; it splits the clip when the ground before and after it differs. Cloud or
//! aircraft lights raise the differences too, but leave the ground the same.

/// Small gray image of a frame: box average to 96 px across.
pub fn thumb(g: &[u8], w: usize, h: usize) -> (Vec<f32>, usize, usize) {
    let tw = 96.min(w).max(1);
    let th = ((h as f64 * tw as f64 / w as f64).round() as usize).max(1);
    let mut out = vec![0f32; tw * th];
    let mut n = vec![0u32; tw * th];
    for y in 0..h {
        let ty = (y * th / h).min(th - 1);
        for x in 0..w {
            let tx = (x * tw / w).min(tw - 1);
            out[ty * tw + tx] += g[y * w + x] as f32;
            n[ty * tw + tx] += 1;
        }
    }
    for (o, c) in out.iter_mut().zip(&n) {
        *o /= (*c).max(1) as f32;
    }
    (out, tw, th)
}

#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct Scenes {
    /// Transitions as (first, last) frame index, both included: the frames that belong to no scene.
    pub transitions: Vec<(usize, usize)>,
    /// Scenes as (first, last) frame index, both included.
    pub scenes: Vec<(usize, usize)>,
    /// Median of the mean absolute difference between consecutive thumbnails.
    pub median_diff: f64,
}

fn pixel_median(stack: &[&Vec<f32>]) -> Vec<f32> {
    let len = stack.first().map_or(0, |t| t.len());
    let mut out = vec![0f32; len];
    let mut col = vec![0f32; stack.len()];
    for (i, o) in out.iter_mut().enumerate() {
        for (k, t) in stack.iter().enumerate() {
            col[k] = t[i];
        }
        col.sort_by(|a, b| a.total_cmp(b));
        *o = col[col.len() / 2];
    }
    out
}

fn correlation(a: &[f32], b: &[f32]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().map(|&v| v as f64).sum::<f64>() / n, b.iter().map(|&v| v as f64).sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (&x, &y) in a.iter().zip(b) {
        let (dx, dy) = (x as f64 - ma, y as f64 - mb);
        sab += dx * dy;
        saa += dx * dx;
        sbb += dy * dy;
    }
    if saa <= 0.0 || sbb <= 0.0 {
        return 1.0;
    }
    sab / (saa * sbb).sqrt()
}

/// Splits a clip into scenes from its thumbnails (all the same size): runs of differences above 5 x the median
/// (runs under 10 frames apart joined) where the median background of up to 30 frames before differs from the one
/// after (correlation under 0.9).
/// Scenes shorter than `min_len` frames are dropped.
pub fn split(thumbs: &[Vec<f32>], min_len: usize) -> Scenes {
    let n = thumbs.len();
    if n < 3 {
        return Scenes { scenes: if n > 0 { vec![(0, n - 1)] } else { vec![] }, ..Default::default() };
    }
    // d[i]: change from frame i - 1 to frame i
    let d: Vec<f32> = (0..n).map(|i| if i == 0 { 0.0 } else { thumbs[i].iter().zip(&thumbs[i - 1]).map(|(a, b)| (a - b).abs()).sum::<f32>() / thumbs[i].len() as f32 }).collect();
    let mut sorted: Vec<f32> = d[1..].to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let med = (sorted[sorted.len() / 2] as f64).max(1e-3);
    let hi = (5.0 * med) as f32;
    let mut runs: Vec<(usize, usize)> = vec![];
    let mut i = 1;
    while i < n {
        if d[i] > hi {
            let s = i;
            while i + 1 < n && d[i + 1] > hi {
                i += 1;
            }
            runs.push((s, i));
        }
        i += 1;
    }
    // runs less than 10 frames apart are one event (a light that comes and goes)
    let mut merged: Vec<(usize, usize)> = vec![];
    for r in runs {
        match merged.last_mut() {
            Some(m) if r.0 <= m.1 + 10 => m.1 = r.1,
            _ => merged.push(r),
        }
    }
    let runs = merged;
    // a run over frames s..=e: the old scene ends at s - 1, the new one starts at e; frames s..e - 1 are mixed
    let mut transitions = vec![];
    let mut splits: Vec<(usize, usize)> = vec![];
    for &(s, e) in &runs {
        let before: Vec<&Vec<f32>> = thumbs[s.saturating_sub(30)..s].iter().collect();
        let after: Vec<&Vec<f32>> = thumbs[e..(e + 30).min(n)].iter().collect();
        if before.is_empty() || after.is_empty() {
            continue;
        }
        if correlation(&pixel_median(&before), &pixel_median(&after)) < 0.9 {
            if e > s {
                transitions.push((s, e - 1));
            }
            splits.push((s, e));
        }
    }
    let mut scenes = vec![];
    let mut start = 0usize;
    for &(s, e) in &splits {
        if s >= start + min_len {
            scenes.push((start, s - 1));
        }
        start = e;
    }
    if n >= start + min_len {
        scenes.push((start, n - 1));
    }
    Scenes { transitions, scenes, median_diff: med }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scene(seed: u32, t: usize) -> Vec<f32> {
        // a fixed ground (lower half, set by the seed) and a sky with a few moving points
        let (w, h) = (96usize, 48usize);
        let mut v = vec![10f32; w * h];
        for y in h / 3..h {
            for x in 0..w {
                v[y * w + x] = 40.0 + 120.0 * (((x as u32 * (seed + 3) + y as u32 * (seed * 7 + 1)) % 17) as f32 / 17.0);
            }
        }
        // sensor and compression noise, different in every frame
        let mut st = (t as u64 + 1) * 0x9E37_79B9_7F4A_7C15;
        for p in v.iter_mut() {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *p += ((st >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 0.4;
        }
        v
    }

    #[test]
    fn crossfades_and_cuts_split_the_scenes() {
        // scene A 0..99, crossfade 100..119 into B, B 120..199, hard cut to C at 200, C 200..279
        let mut th = vec![];
        for t in 0..280 {
            let v = if t < 100 {
                scene(1, t)
            } else if t < 120 {
                let f = (t - 99) as f32 / 21.0;
                scene(1, t).iter().zip(scene(2, t)).map(|(a, b)| a * (1.0 - f) + b * f).collect()
            } else if t < 200 {
                scene(2, t)
            } else {
                scene(3, t)
            };
            th.push(v);
        }
        let s = split(&th, 10);
        assert_eq!(s.scenes.len(), 3, "{s:?}");
        let (a, b, c) = (s.scenes[0], s.scenes[1], s.scenes[2]);
        assert!(a.0 == 0 && (95..=100).contains(&a.1), "{s:?}");
        assert!((119..=122).contains(&b.0) && b.1 == 199, "{s:?}");
        assert!(c.0 == 200 && c.1 == 279, "{s:?}");
    }

    #[test]
    fn one_scene_with_a_passing_light_stays_one() {
        let mut th: Vec<Vec<f32>> = (0..200).map(|t| scene(4, t)).collect();
        // a bright light crosses the sky for 8 frames: the ground stays
        for (t, v) in th.iter_mut().enumerate().skip(80).take(8) {
            for x in 0..40 {
                v[10 * 96 + x + t % 10] = 255.0;
                v[11 * 96 + x + t % 10] = 255.0;
            }
        }
        let r = split(&th, 10);
        assert_eq!(r.scenes.len(), 1, "{r:?}");
    }
}
