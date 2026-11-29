//! Optional check against lens data: the lensfun database (a folder of its XML files) and a local table of all-sky
//! cameras and lenses (data/allsky_lenses.csv). Shown next to the lens the stars picked; never fed to the fit unless
//! the user asks for it (--lens-from-db).

use crate::camera::Lens;
use serde::Serialize;
use std::path::Path;

#[derive(Clone, Debug, Serialize)]
pub struct DbCamera {
    pub maker: String,
    pub model: String,
    pub crop: Option<f64>,
    pub source: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct DbLens {
    pub maker: String,
    pub model: String,
    pub projection: String,
    pub focal_mm: Option<f64>,
    pub crop: Option<f64>,
    pub source: String,
}

/// One row of the all-sky table (make,model,kind,pixel_um,sensor_w_px,sensor_h_px,focal_mm,projection,fov_deg,
/// image_circle_mm,source_url,notes).
#[derive(Clone, Debug, Serialize)]
pub struct AllskyRow {
    pub make: String,
    pub model: String,
    pub kind: String,
    pub pixel_um: Option<f64>,
    pub sensor_w_px: Option<f64>,
    pub sensor_h_px: Option<f64>,
    pub focal_mm: Option<f64>,
    pub projection: String,
    pub fov_deg: Option<f64>,
    pub image_circle_mm: Option<f64>,
    pub source_url: String,
    pub notes: String,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct LensDb {
    pub cameras: Vec<DbCamera>,
    pub lenses: Vec<DbLens>,
    pub allsky: Vec<AllskyRow>,
}

/// Text of the first <tag ...>text</tag> in `s` without a lang attribute (or the first one).
fn tag(s: &str, t: &str) -> Option<String> {
    let mut best = None;
    let mut i = 0;
    while let Some(a) = s[i..].find(&format!("<{t}")) {
        let a = i + a;
        let gt = a + s[a..].find('>')?;
        let attrs = &s[a + t.len() + 1..gt];
        if !attrs.is_empty() && !attrs.starts_with(' ') {
            i = gt;
            continue;
        }
        let end = gt + s[gt..].find(&format!("</{t}>"))?;
        let text = s[gt + 1..end].trim().to_string();
        if !attrs.contains("lang") {
            return Some(text);
        }
        best.get_or_insert(text);
        i = end;
    }
    best
}

fn attr(s: &str, t: &str, a: &str) -> Option<String> {
    let i = s.find(&format!("<{t} "))?;
    let gt = i + s[i..].find('>')?;
    let seg = &s[i..gt];
    let k = seg.find(&format!("{a}=\""))? + a.len() + 2;
    Some(seg[k..k + seg[k..].find('"')?].to_string())
}

fn blocks<'a>(s: &'a str, t: &str) -> Vec<&'a str> {
    let mut out = vec![];
    let mut i = 0;
    while let Some(a) = s[i..].find(&format!("<{t}>")) {
        let a = i + a;
        let Some(e) = s[a..].find(&format!("</{t}>")) else { break };
        out.push(&s[a..a + e]);
        i = a + e;
    }
    out
}

/// Fields of one CSV line (double quotes allowed).
fn csv_fields(line: &str) -> Vec<String> {
    let mut out = vec![];
    let mut cur = String::new();
    let mut q = false;
    let mut it = line.chars().peekable();
    while let Some(c) = it.next() {
        match c {
            '"' if q && it.peek() == Some(&'"') => {
                cur.push('"');
                it.next();
            }
            '"' => q = !q,
            ',' if !q => out.push(std::mem::take(&mut cur)),
            c => cur.push(c),
        }
    }
    out.push(cur);
    out
}

impl LensDb {
    /// lensfun XML files in `dir`.
    pub fn read_lensfun(&mut self, dir: &Path) -> Result<usize, String> {
        let rd = std::fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        let mut n = 0;
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().and_then(|x| x.to_str()) != Some("xml") {
                continue;
            }
            let Ok(s) = std::fs::read_to_string(&p) else { continue };
            let src = format!("lensfun {}", p.file_name().and_then(|x| x.to_str()).unwrap_or(""));
            for b in blocks(&s, "camera") {
                if let (Some(maker), Some(model)) = (tag(b, "maker"), tag(b, "model")) {
                    self.cameras.push(DbCamera { maker, model, crop: tag(b, "cropfactor").and_then(|v| v.parse().ok()), source: src.clone() });
                    n += 1;
                }
            }
            for b in blocks(&s, "lens") {
                if let Some(model) = tag(b, "model") {
                    let focal = attr(b, "focal", "value").or(attr(b, "focal", "min")).and_then(|v| v.parse().ok());
                    self.lenses.push(DbLens {
                        maker: tag(b, "maker").unwrap_or_default(),
                        model,
                        projection: tag(b, "type").unwrap_or_else(|| "rectilinear".into()),
                        focal_mm: focal,
                        crop: tag(b, "cropfactor").and_then(|v| v.parse().ok()),
                        source: src.clone(),
                    });
                    n += 1;
                }
            }
        }
        Ok(n)
    }

    /// The all-sky CSV table.
    pub fn read_allsky(&mut self, path: &Path) -> Result<usize, String> {
        let s = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut lines = s.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let head: Vec<String> = csv_fields(lines.next().unwrap_or(""));
        let col = |name: &str| head.iter().position(|h| h.trim() == name);
        let num = |f: &[String], c: Option<usize>| c.and_then(|i| f.get(i)).and_then(|v| v.trim().parse::<f64>().ok());
        let txt = |f: &[String], c: Option<usize>| c.and_then(|i| f.get(i)).map(|v| v.trim().to_string()).unwrap_or_default();
        let mut n = 0;
        for l in lines {
            let f = csv_fields(l);
            self.allsky.push(AllskyRow {
                make: txt(&f, col("make")),
                model: txt(&f, col("model")),
                kind: txt(&f, col("kind")),
                pixel_um: num(&f, col("pixel_um")),
                sensor_w_px: num(&f, col("sensor_w_px")),
                sensor_h_px: num(&f, col("sensor_h_px")),
                focal_mm: num(&f, col("focal_mm")),
                projection: txt(&f, col("projection")),
                fov_deg: num(&f, col("fov_deg")),
                image_circle_mm: num(&f, col("image_circle_mm")),
                source_url: txt(&f, col("source_url")),
                notes: txt(&f, col("notes")),
            });
            n += 1;
        }
        Ok(n)
    }
}

/// The lens rule for a projection name (lensfun or the table); the Thoby fisheye has no rule of its own here.
pub fn rule_of(projection: &str) -> Option<Lens> {
    match projection.to_ascii_lowercase().replace([' ', '-'], "_").as_str() {
        "rectilinear" => Some(Lens::Rectilinear),
        "fisheye" | "equidistant" | "fisheye_equidistant" => Some(Lens::Equidistant),
        "equisolid" | "fisheye_equisolid" => Some(Lens::Equisolid),
        "stereographic" | "fisheye_stereographic" => Some(Lens::Stereographic),
        "orthographic" | "fisheye_orthographic" => Some(Lens::Orthographic),
        _ => None,
    }
}

fn norm(s: &str) -> String {
    s.to_ascii_lowercase().chars().filter(|c| c.is_ascii_alphanumeric()).collect()
}

/// Best match: every word of the query appears in the entry's name (or the names are equal without spaces);
/// the shortest such name wins.
fn find<'a, T>(items: &'a [T], q: &str, name: impl Fn(&T) -> String) -> Option<&'a T> {
    let words = |s: &str| -> Vec<String> { s.to_ascii_lowercase().split(|c: char| !c.is_ascii_alphanumeric()).filter(|w| !w.is_empty()).map(String::from).collect() };
    let qw = words(q);
    if qw.is_empty() {
        return None;
    }
    items
        .iter()
        .filter(|it| {
            let n = name(it);
            let nw = words(&n);
            norm(&n) == norm(q) || qw.iter().all(|w| nw.contains(w))
        })
        .min_by_key(|it| name(it).len())
}

/// What the database says about this camera and lens, next to what the stars gave.
#[derive(Clone, Debug, Default, Serialize)]
pub struct LensCheck {
    pub camera_query: Option<String>,
    pub lens_query: Option<String>,
    pub camera: Option<String>,
    pub lens: Option<String>,
    pub sources: Vec<String>,
    pub focal_mm: Option<f64>,
    pub pixel_um: Option<f64>,
    pub projection: Option<String>,
    pub rule: Option<Lens>,
    /// Expected scale k (frame px) and field across the shorter side (deg).
    pub k_px: Option<f64>,
    pub field_deg: Option<f64>,
    pub notes: Vec<String>,
}

/// Looks the camera and lens up. `frame`: frame size; the sensor is taken as filling the frame width.
pub fn check(db: &LensDb, camera: Option<&str>, lens: Option<&str>, focal: Option<f64>, pixel_um: Option<f64>, frame: (usize, usize)) -> LensCheck {
    let mut c = LensCheck { camera_query: camera.map(String::from), lens_query: lens.map(String::from), focal_mm: focal, pixel_um, ..Default::default() };
    if let Some(q) = camera {
        if let Some(r) = find(&db.allsky.iter().filter(|r| r.kind == "sensor").cloned().collect::<Vec<_>>(), q, |r| format!("{} {}", r.make, r.model)) {
            c.camera = Some(format!("{} {}", r.make, r.model));
            c.sources.push(r.source_url.clone());
            if let (Some(p), Some(sw)) = (r.pixel_um, r.sensor_w_px) {
                // the frame may be binned or scaled from the sensor
                c.pixel_um = c.pixel_um.or(Some(p * sw / frame.0 as f64));
                if (sw - frame.0 as f64).abs() > 1.0 {
                    c.notes.push(format!("the sensor is {} px wide and the frame {} px: pixel size scaled to {:.3} µm", sw, frame.0, p * sw / frame.0 as f64));
                }
            }
        } else if let Some(r) = find(&db.cameras, q, |r| format!("{} {}", r.maker, r.model)) {
            c.camera = Some(format!("{} {}", r.maker, r.model));
            c.sources.push(r.source.clone());
            if let Some(cf) = r.crop {
                let sensor_w_mm = 36.0 / cf;
                c.pixel_um = c.pixel_um.or(Some(sensor_w_mm * 1000.0 / frame.0 as f64));
                c.notes.push(format!("crop factor {cf}: sensor about {sensor_w_mm:.1} mm wide, taken as the frame width"));
            }
        } else {
            c.notes.push(format!("camera '{q}' not found"));
        }
    }
    if let Some(q) = lens {
        if let Some(r) = find(&db.allsky.iter().filter(|r| r.kind == "lens").cloned().collect::<Vec<_>>(), q, |r| format!("{} {}", r.make, r.model)) {
            c.lens = Some(format!("{} {}", r.make, r.model));
            c.sources.push(r.source_url.clone());
            c.focal_mm = c.focal_mm.or(r.focal_mm);
            if !r.projection.is_empty() {
                c.projection = Some(r.projection.clone());
            }
            if let Some(f) = r.fov_deg {
                c.notes.push(format!("the table gives a field of {f}°"));
            }
        } else if let Some(r) = find(&db.lenses, q, |r| format!("{} {}", r.maker, r.model)) {
            c.lens = Some(format!("{} {}", r.maker, r.model));
            c.sources.push(r.source.clone());
            c.focal_mm = c.focal_mm.or(r.focal_mm);
            c.projection = Some(r.projection.clone());
        } else {
            c.notes.push(format!("lens '{q}' not found"));
        }
    }
    c.rule = c.projection.as_deref().and_then(rule_of);
    if c.projection.is_some() && c.rule.is_none() {
        c.notes.push(format!("projection '{}' has no rule of its own here", c.projection.clone().unwrap_or_default()));
    }
    if let (Some(f), Some(p)) = (c.focal_mm, c.pixel_um) {
        let k = f / (p / 1000.0);
        c.k_px = Some(k);
        if let Some(l) = c.rule {
            c.field_deg = Some(2.0 * l.inv(frame.0.min(frame.1) as f64 / 2.0 / k).to_degrees());
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lensfun_and_table() {
        let dir = std::env::temp_dir().join(format!("st-lensdb-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join("t.xml"),
            r#"<lensdatabase><camera><maker>Canon</maker><maker lang="de">Kanon</maker><model>Canon EOS 6D</model><cropfactor>1.0</cropfactor></camera>
<lens><maker>Sigma</maker><model>8mm f/3.5 EX DG Circular Fisheye</model><type>equisolid</type><focal value="8"/><cropfactor>1.0</cropfactor></lens></lensdatabase>"#,
        )
        .unwrap();
        std::fs::write(
            dir.join("a.csv"),
            "make,model,kind,pixel_um,sensor_w_px,sensor_h_px,focal_mm,projection,fov_deg,image_circle_mm,source_url,notes\nZWO,ASI178MM,sensor,2.4,3096,2080,,,,,https://example.org/asi178,\n",
        )
        .unwrap();
        let mut db = LensDb::default();
        assert_eq!(db.read_lensfun(&dir).unwrap(), 2);
        assert_eq!(db.read_allsky(&dir.join("a.csv")).unwrap(), 1);
        let c = check(&db, Some("EOS 6D"), Some("Sigma 8mm Circular Fisheye"), None, None, (5472, 3648));
        assert_eq!(c.rule, Some(Lens::Equisolid));
        assert!((c.k_px.unwrap() - 8.0 / (36.0 / 5472.0)).abs() < 1e-6);
        let a = check(&db, Some("ASI178MM"), None, Some(1.55), None, (3096, 2080));
        assert!((a.pixel_um.unwrap() - 2.4).abs() < 1e-9);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
