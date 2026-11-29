//! Latitude bias study: synthetic star pairs at known latitudes for a zenith fisheye (each lens rule), with noise,
//! optional mismatched pairs, refraction (Saemundsson) and image circle, fitted with the program. Run:
//! cargo run --release --example latitude_bias [refr] [circle] [noout] [costcheck] [noise=0.3] [alt=0]
use star_trails::camera::*;
use star_trails::slope::NpRng;
use star_trails::track::{self, Hold};
use std::f64::consts::PI;

fn refract(v: V3) -> V3 {
    // Saemundsson: R (arcmin) from the true altitude h (deg); lifts the star toward the zenith (0,0,1)
    let h = v[2].clamp(-1.0, 1.0).asin().to_degrees();
    if h < -1.0 { return v; }
    let r = (1.02 / (h + 10.3 / (h + 5.11)).to_radians().tan() / 60.0).to_radians();
    let ha = (h.to_radians() + r).min(PI / 2.0);
    let az = v[1].atan2(v[0]);
    [ha.cos() * az.cos(), ha.cos() * az.sin(), ha.sin()]
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let refr = a.iter().any(|x| x == "refr");
    let circle_given = a.iter().any(|x| x == "circle");
    let min_alt: f64 = a.iter().find_map(|x| x.strip_prefix("alt=").and_then(|v| v.parse().ok())).unwrap_or(0.0);
    let noise: f64 = a.iter().find_map(|x| x.strip_prefix("noise=").and_then(|v| v.parse().ok())).unwrap_or(0.3);
    // noise that grows toward the edge: sigma = noise x (1 + edge x (r / r90)^2)
    let edge: f64 = a.iter().find_map(|x| x.strip_prefix("edge=").and_then(|v| v.parse().ok())).unwrap_or(0.0);
    let mode: u8 = a.iter().find_map(|x| x.strip_prefix("trim=").and_then(|v| v.parse().ok())).unwrap_or(2);
    track::TRIM_MODE.store(mode, std::sync::atomic::Ordering::Relaxed);
    let (w, h) = (1024usize, 1024usize);
    let truths: Vec<Lens> = if a.iter().any(|x| x == "quick") { vec![Lens::Equidistant, Lens::Equisolid] } else { vec![Lens::Equidistant, Lens::Equisolid, Lens::Stereographic, Lens::Polynomial { k1: -0.04, k2: 0.003 }] };
    println!("refraction {refr}, circle given {circle_given}, min altitude {min_alt}, noise {noise} px, edge {edge}, trim mode {mode}");
    for tl in truths {
        for lat in [25.0f64, 45.0, 60.0] {
            let r90 = 480.0;
            let cam = Fisheye { cx: 515.0, cy: 508.0, k: r90 / tl.fwd(PI / 2.0), model: tl };
            let pa = (90.0 - lat).to_radians();
            let ncp = [pa.sin(), 0.0, pa.cos()];
            let mut rng = NpRng::new(11);
            let mut p = vec![];
            let rate = 0.0021 * 5.0;
            for _ in 0..30000 {
                let z = rng.uniform(-0.2, 1.0);
                let ph = rng.uniform(0.0, 2.0 * PI);
                let v = normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]);
                let v2 = rotate(v, ncp, -rate);
                let (va, vb) = if refr { (refract(v), refract(v2)) } else { (v, v2) };
                let lim = (90.0 - min_alt).to_radians();
                if va[2].acos() > lim || vb[2].acos() > lim { continue; }
                let (x0, y0, _) = cam.pix(va);
                let (x1, y1, _) = cam.pix(vb);
                let rr = (x0 - cam.cx).hypot(y0 - cam.cy) / r90;
                let sig = noise * (1.0 + edge * rr * rr);
                let g = |r: &mut NpRng| { let u1 = r.uniform(1e-12, 1.0); let u2 = r.uniform(0.0, 1.0); (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos() * sig };
                let mut q = [x0 + g(&mut rng), y0 + g(&mut rng), x1 + g(&mut rng), y1 + g(&mut rng)];
                if !a.iter().any(|x| x == "noout") && rng.uniform(0.0, 1.0) < 0.1 { q[2] += rng.uniform(-15.0, 15.0); q[3] += rng.uniform(-15.0, 15.0); }
                p.push(q);
                if p.len() >= 15000 { break; }
            }
            let circ = circle_given.then_some((cam.cx, cam.cy, r90));
            if a.iter().any(|x| x == "costcheck") {
                let o = star_trails::lm::Opts { soft_l1: Some(2.0), jac_scale: false };
                let mut qt = vec![cam.cx, cam.cy, cam.k];
                qt.extend(tl.params());
                qt.extend([ncp[2].acos(), 0.0, -rate]);
                let ct = star_trails::lm::robust_cost(&track::residuals(&qt, &p, track::Model::Fisheye(tl)), &o);
                let f = track::fit_circle(&p, w, h, track::Model::Fisheye(tl), None, Hold::default()).unwrap();
                let fj = track::fit_held(&p, track::Model::Fisheye(tl), Hold::default(), &[qt.clone()]).unwrap();
                println!("true {:13} lat {lat:4.0}: cost at truth {ct:.3}, grid fit {:.3} (err {:+.3}), fit from truth {:.3} (err {:+.3})", tl.name(), f.cost, star_trails::sky::lat_from_axis(f.s) - lat, fj.cost, star_trails::sky::lat_from_axis(fj.s) - lat);
                continue;
            }
            let (fits, best) = track::fit_lenses(&p, w, h, None, circ, Hold::default()).unwrap();
            let rows: Vec<String> = fits.iter().map(|f| format!("{} {:.2}", f.model.name(), star_trails::sky::lat_from_axis(f.fit.s) - lat)).collect();
            let b = &fits[best];
            let Cam::Fisheye(fc) = b.fit.cam else { panic!() };
            println!("true {:13} lat {lat:4.0}: picked {:13} err {:+.3} deg, k ratio {:.4}, miss {:.3} | {}", tl.name(), b.model.name(), star_trails::sky::lat_from_axis(b.fit.s) - lat, fc.k * b.model.fwd(PI/2.0) / r90, b.fit.median_px, rows.join(", "));
        }
    }
}
