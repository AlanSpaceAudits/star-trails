//! Refit of dumped pairs with the centre (and optionally the scale) held: cargo run --release --example refit_hold FILE RULE CX CY [K]
use star_trails::camera::*;
use star_trails::track::{self, Hold, Model};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let (w, h) = (j["w"].as_u64().unwrap() as usize, j["h"].as_u64().unwrap() as usize);
    let p: Vec<[f64; 4]> = serde_json::from_value(j["pairs"].clone()).unwrap();
    let rule: Lens = a[2].parse().unwrap();
    let (cx, cy): (f64, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let k: Option<f64> = a.get(5).map(|v| v.parse().unwrap());
    for (name, hold) in [("free", Hold::default()), ("centre held", Hold { center: Some((cx, cy)), ..Hold::default() }), ("centre and scale held", Hold { center: Some((cx, cy)), scale: k, ..Hold::default() })] {
        if name.contains("scale") && k.is_none() { continue; }
        match track::fit_circle(&p, w, h, Model::Fisheye(rule), None, hold) {
            Ok(f) => {
                let Cam::Fisheye(c) = f.cam else { continue };
                let pole = if f.s[2] >= 0.0 { f.s } else { scale(f.s, -1.0) };
                println!("{name:24} centre ({:7.1}, {:7.1}) k {:7.1} pole angle {:6.2}° miss {:.3} px inliers {}", c.cx, c.cy, c.k, pole[2].acos().to_degrees(), f.median_px, f.inliers);
            }
            Err(e) => println!("{name}: {e}"),
        }
    }
}
