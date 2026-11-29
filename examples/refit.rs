//! Offline refits of dumped head pairs (STAR_TRAILS_DUMP_PAIRS): trim modes, centre held, lens rules.
//! cargo run --release --example refit FILE.json
use star_trails::camera::*;
use star_trails::track::{self, Hold, Model};

fn main() {
    let path = std::env::args().nth(1).expect("pairs json");
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let (w, h) = (j["w"].as_u64().unwrap() as usize, j["h"].as_u64().unwrap() as usize);
    let p: Vec<[f64; 4]> = serde_json::from_value(j["pairs"].clone()).unwrap();
    let circ: Option<(f64, f64, f64)> = serde_json::from_value(j["circle"].clone()).unwrap();
    println!("{} pairs, {w}x{h}, circle {circ:?}", p.len());
    let show = |name: &str, f: &track::TrackFit| {
        let Cam::Fisheye(c) = f.cam else { return };
        println!("{name:34} lat {:7.3}  centre ({:7.1}, {:7.1})  k {:7.2}  turn {:.6}  miss {:.3}  inliers {}", star_trails::sky::lat_from_axis(f.s), c.cx, c.cy, c.k, f.a.abs(), f.median_px, f.inliers);
    };
    let modes: Vec<u8> = std::env::var("MODES").ok().map(|s| s.split(',').map(|v| v.parse().unwrap()).collect()).unwrap_or(vec![0, 1, 2]);
    for mode in modes {
        track::TRIM_MODE.store(mode, std::sync::atomic::Ordering::Relaxed);
        let (fits, best) = track::fit_lenses(&p, w, h, None, circ, Hold::default()).unwrap();
        for (i, f) in fits.iter().enumerate() {
            show(&format!("trim {mode} {}{}", f.model.name(), if i == best { " *" } else { "" }), &f.fit);
        }
        if let Some(c) = circ {
            let m = Model::Fisheye(fits[best].model);
            if let Ok(f) = track::fit_circle(&p, w, h, m, circ, Hold { center: Some((c.0, c.1)), ..Hold::default() }) {
                show(&format!("trim {mode} centre held"), &f);
            }
        }
    }
}
