//! What the files say: EXIF, video tags, FITS headers, file-name times and (optionally) the burned-in caption.
//! Read only when outside checks are on; never fed to the fit unless the user asks for it.

use serde::Serialize;
use std::path::{Path, PathBuf};
use std::process::Command;

#[derive(Clone, Debug, Serialize)]
pub struct Field {
    pub name: String,
    pub value: String,
    pub source: String,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct Metadata {
    pub fields: Vec<Field>,
    /// Latitude and longitude in degrees (south and west negative), with where they came from.
    pub lat: Option<(f64, String)>,
    pub lon: Option<(f64, String)>,
    /// Time of each frame read from the files (seconds, any common zero), and where from.
    pub frame_times: Vec<Option<f64>>,
    pub times_from: Option<String>,
    /// Median seconds between consecutive frames, from the frame times or the frame rate.
    pub interval_s: Option<(f64, String)>,
    pub camera: Option<String>,
    pub lens: Option<String>,
    pub focal_mm: Option<f64>,
    pub pixel_um: Option<f64>,
    /// EXIF orientation 2, 4, 5 or 7: the image is mirrored.
    pub mirrored_flag: Option<bool>,
    pub ocr: Vec<(String, String)>,
}

impl Metadata {
    pub fn add_note(&mut self, v: &str) {
        self.add("note", v, "star-trails");
    }
    fn add(&mut self, name: &str, value: impl Into<String>, source: &str) {
        self.fields.push(Field { name: name.into(), value: value.into(), source: source.into() });
    }
}

/// Days from 1970-01-01 for a calendar date (proleptic Gregorian).
fn days(y: i64, m: i64, d: i64) -> i64 {
    let (y, m) = if m <= 2 { (y - 1, m + 12) } else { (y, m) };
    365 * y + y / 4 - y / 100 + y / 400 + (153 * (m - 3) + 2) / 5 + d - 719469
}

/// Seconds since 1970 for "YYYY?MM?DD?HH?MM?SS[.fff]" (any separators), or None.
pub fn parse_datetime(s: &str) -> Option<f64> {
    let d: Vec<u32> = s.chars().filter_map(|c| c.to_digit(10)).collect();
    if d.len() < 14 {
        return None;
    }
    let n = |a: usize, b: usize| d[a..b].iter().fold(0i64, |x, &v| x * 10 + v as i64);
    let (y, mo, da, h, mi, se) = (n(0, 4), n(4, 6), n(6, 8), n(8, 10), n(10, 12), n(12, 14));
    if !(1990..2100).contains(&y) || !(1..=12).contains(&mo) || !(1..=31).contains(&da) || h > 23 || mi > 59 || se > 60 {
        return None;
    }
    let frac = s.split_once('.').and_then(|(_, f)| format!("0.{}", f.chars().take_while(|c| c.is_ascii_digit()).collect::<String>()).parse::<f64>().ok()).unwrap_or(0.0);
    Some((days(y, mo, da) * 86400 + h * 3600 + mi * 60 + se) as f64 + frac)
}

/// Date and time in a file name: an unbroken run of 14 digits, or 8 digits, a separator and 6 digits.
pub fn name_time(name: &str) -> Option<f64> {
    let b: Vec<char> = name.chars().collect();
    for i in 0..b.len() {
        let mut digits = String::new();
        let mut j = i;
        let mut seps = 0;
        while j < b.len() && digits.len() < 14 {
            if b[j].is_ascii_digit() {
                digits.push(b[j]);
            } else if digits.len() == 8 && seps == 0 && matches!(b[j], '-' | '_' | 'T' | ' ') {
                seps += 1;
            } else {
                break;
            }
            j += 1;
        }
        if digits.len() == 14 && (i == 0 || !b[i - 1].is_ascii_digit()) && (j == b.len() || !b[j].is_ascii_digit()) {
            if let Some(t) = parse_datetime(&digits) {
                return Some(t);
            }
        }
    }
    None
}

/// Degrees from an ISO 6709 string such as "+43.5309+172.6363+020.000/".
fn iso6709(s: &str) -> Option<(f64, f64)> {
    let mut parts = vec![];
    let mut cur = String::new();
    for c in s.chars() {
        if (c == '+' || c == '-') && !cur.is_empty() {
            parts.push(cur.clone());
            cur.clear();
        }
        if c == '/' {
            break;
        }
        cur.push(c);
    }
    parts.push(cur);
    let lat = parts.first()?.parse::<f64>().ok()?;
    let lon = parts.get(1)?.parse::<f64>().ok()?;
    Some((lat, lon))
}

fn exif_into(m: &mut Metadata, path: &Path) {
    let Ok(file) = std::fs::File::open(path) else { return };
    let Ok(ex) = exif::Reader::new().read_from_container(&mut std::io::BufReader::new(file)) else { return };
    let src = format!("EXIF of {}", path.file_name().and_then(|s| s.to_str()).unwrap_or(""));
    let get = |t: exif::Tag| ex.get_field(t, exif::In::PRIMARY);
    let txt = |t: exif::Tag| get(t).map(|f| f.display_value().to_string().trim_matches('"').trim().to_string());
    let dms = |t: exif::Tag| -> Option<f64> {
        match &get(t)?.value {
            exif::Value::Rational(v) if v.len() >= 3 => Some(v[0].to_f64() + v[1].to_f64() / 60.0 + v[2].to_f64() / 3600.0),
            _ => None,
        }
    };
    for (t, name) in [
        (exif::Tag::Make, "camera make"),
        (exif::Tag::Model, "camera model"),
        (exif::Tag::LensModel, "lens model"),
        (exif::Tag::DateTimeOriginal, "taken"),
        (exif::Tag::OffsetTimeOriginal, "time offset"),
        (exif::Tag::ExposureTime, "exposure"),
        (exif::Tag::PhotographicSensitivity, "ISO"),
        (exif::Tag::FocalLength, "focal length"),
        (exif::Tag::Orientation, "orientation"),
    ] {
        if let Some(v) = txt(t) {
            m.add(name, v, &src);
        }
    }
    let make = txt(exif::Tag::Make).unwrap_or_default();
    let model = txt(exif::Tag::Model).unwrap_or_default();
    if !model.is_empty() {
        m.camera = Some(if model.starts_with(&make) { model } else { format!("{make} {model}") });
    }
    m.lens = txt(exif::Tag::LensModel);
    if let Some(exif::Value::Rational(v)) = get(exif::Tag::FocalLength).map(|f| &f.value) {
        m.focal_mm = v.first().map(|r| r.to_f64());
    }
    if let Some(o) = get(exif::Tag::Orientation).and_then(|f| f.value.get_uint(0)) {
        m.mirrored_flag = Some(matches!(o, 2 | 4 | 5 | 7));
    }
    if let (Some(la), Some(lo)) = (dms(exif::Tag::GPSLatitude), dms(exif::Tag::GPSLongitude)) {
        let s = if txt(exif::Tag::GPSLatitudeRef).is_some_and(|r| r.starts_with('S')) { -la } else { la };
        let w = if txt(exif::Tag::GPSLongitudeRef).is_some_and(|r| r.starts_with('W')) { -lo } else { lo };
        m.add("GPS latitude", format!("{s:.5}°"), &src);
        m.add("GPS longitude", format!("{w:.5}°"), &src);
        m.lat = Some((s, format!("{src} (GPS)")));
        m.lon = Some((w, format!("{src} (GPS)")));
    }
    if let Some(a) = get(exif::Tag::GPSAltitude) {
        m.add("GPS altitude", a.display_value().with_unit(&ex).to_string(), &src);
    }
}

/// Header cards of a FITS primary HDU: (keyword, value text).
pub fn fits_header(path: &Path) -> Option<Vec<(String, String)>> {
    use std::io::Read;
    let mut f = std::fs::File::open(path).ok()?;
    let mut cards = vec![];
    let mut block = [0u8; 2880];
    for _ in 0..200 {
        f.read_exact(&mut block).ok()?;
        for c in block.chunks(80) {
            let s = String::from_utf8_lossy(c).to_string();
            let key = s[..8.min(s.len())].trim().to_string();
            if key == "END" {
                return Some(cards);
            }
            if s.len() > 10 && &s[8..10] == "= " {
                let v = s[10..].split(" /").next().unwrap_or("").trim().trim_matches('\'').trim().to_string();
                cards.push((key, v));
            }
        }
        if cards.is_empty() && &block[..6] != b"SIMPLE" {
            return None;
        }
    }
    None
}

fn fits_into(m: &mut Metadata, path: &Path) {
    let Some(h) = fits_header(path) else { return };
    let src = format!("FITS header of {}", path.file_name().and_then(|s| s.to_str()).unwrap_or(""));
    let get = |k: &str| h.iter().find(|c| c.0 == k).map(|c| c.1.clone());
    for k in ["DATE-OBS", "EXPTIME", "INSTRUME", "TELESCOP", "XPIXSZ", "YPIXSZ", "FOCALLEN", "XBINNING", "SITELAT", "SITELONG", "OBSLAT", "OBSLONG", "LAT-OBS", "LONG-OBS"] {
        if let Some(v) = get(k) {
            m.add(k, v, &src);
        }
    }
    let deg = |v: String| -> Option<f64> {
        if let Ok(x) = v.parse::<f64>() {
            return Some(x);
        }
        // "dd mm ss" or "dd:mm:ss"
        let p: Vec<f64> = v.split(|c: char| c == ':' || c == ' ').filter(|s| !s.is_empty()).filter_map(|s| s.parse().ok()).collect();
        (p.len() == 3).then(|| p[0].signum() * (p[0].abs() + p[1] / 60.0 + p[2] / 3600.0))
    };
    if let Some(la) = get("SITELAT").or(get("OBSLAT")).or(get("LAT-OBS")).and_then(deg) {
        m.lat = Some((la, src.clone()));
    }
    if let Some(lo) = get("SITELONG").or(get("OBSLONG")).or(get("LONG-OBS")).and_then(deg) {
        m.lon = Some((lo, src.clone()));
    }
    m.camera = get("INSTRUME").or(m.camera.take());
    m.focal_mm = get("FOCALLEN").and_then(|v| v.parse().ok()).or(m.focal_mm);
    m.pixel_um = get("XPIXSZ").and_then(|v| v.parse::<f64>().ok()).map(|p| p * get("XBINNING").and_then(|b| b.parse::<f64>().ok()).unwrap_or(1.0));
}

fn ffprobe_into(m: &mut Metadata, path: &Path) {
    let Ok(out) = Command::new("ffprobe").args(["-v", "error", "-print_format", "json", "-show_format", "-show_streams"]).arg(path).output() else { return };
    let Ok(j) = serde_json::from_slice::<serde_json::Value>(&out.stdout) else { return };
    let src = "video tags (ffprobe)";
    if let Some(tags) = j["format"]["tags"].as_object() {
        for (k, v) in tags {
            let v = v.as_str().unwrap_or("").to_string();
            m.add(k, v.clone(), src);
            if k.contains("location") && m.lat.is_none() {
                if let Some((la, lo)) = iso6709(&v) {
                    m.lat = Some((la, format!("{src}: {k}")));
                    m.lon = Some((lo, format!("{src}: {k}")));
                }
            }
        }
    }
    if let Some(s) = j["streams"].as_array().and_then(|a| a.iter().find(|s| s["codec_type"] == "video")) {
        if let Some(r) = s["r_frame_rate"].as_str() {
            m.add("frame rate", r, src);
        }
        if let Some(e) = s["tags"]["encoder"].as_str().or(s["tags"]["handler_name"].as_str()) {
            m.add("encoder", e, src);
        }
    }
}

/// Reads what the input carries. `frames`: the frame files used (for EXIF, FITS headers and file-name times).
pub fn read(input: &Path, frames: &[PathBuf]) -> Metadata {
    let mut m = Metadata::default();
    let ext = |p: &Path| p.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    if input.is_file() && !matches!(ext(input).as_str(), "png" | "jpg" | "jpeg" | "tif" | "tiff" | "fits" | "fit") {
        ffprobe_into(&mut m, input);
    }
    if let Some(f) = frames.first() {
        match ext(f).as_str() {
            "fits" | "fit" => fits_into(&mut m, f),
            "jpg" | "jpeg" | "tif" | "tiff" | "png" => exif_into(&mut m, f),
            _ => {}
        }
    }
    // frame times: FITS DATE-OBS, else EXIF DateTimeOriginal, else the file names (per frame)
    let times: Vec<Option<f64>> = frames
        .iter()
        .map(|f| match ext(f).as_str() {
            "fits" | "fit" => fits_header(f).and_then(|h| h.into_iter().find(|c| c.0 == "DATE-OBS")).and_then(|c| parse_datetime(&c.1)),
            _ => None,
        })
        .collect();
    let (times, from) = if times.iter().filter(|t| t.is_some()).count() >= 2 {
        (times, "FITS DATE-OBS")
    } else {
        (frames.iter().map(|f| f.file_name().and_then(|s| s.to_str()).and_then(name_time)).collect(), "file names")
    };
    if times.iter().filter(|t| t.is_some()).count() >= 2 {
        m.times_from = Some(from.into());
        m.frame_times = times;
    } else if frames.len() == 1 || !input.is_file() {
        if let Some(t) = input.file_name().and_then(|s| s.to_str()).and_then(name_time) {
            m.add("date and time in the file name", format!("{t:.0} s since 1970"), "file name");
        }
    }
    if let Some(i) = median_interval(&m.frame_times) {
        m.interval_s = Some((i, format!("median of the frame times ({})", m.times_from.clone().unwrap_or_default())));
    }
    m
}

/// Median of the steps between consecutive known frame times.
pub fn median_interval(t: &[Option<f64>]) -> Option<f64> {
    let mut d: Vec<f64> = t.windows(2).filter_map(|w| Some(w[1]? - w[0]?)).filter(|d| *d > 0.0).collect();
    if d.len() < 2 {
        return None;
    }
    d.sort_by(f64::total_cmp);
    Some(d[d.len() / 2])
}

/// OCR of image regions with the tesseract command; None when it is not installed.
pub fn ocr(img: &image::RgbImage, boxes: &[[u32; 4]]) -> Option<Vec<(String, String)>> {
    Command::new("tesseract").arg("--version").output().ok()?;
    let dir = crate::pipeline::work_dir().join(format!("star-trails-ocr-{}", std::process::id()));
    std::fs::create_dir_all(&dir).ok()?;
    let mut out = vec![];
    for (i, b) in boxes.iter().enumerate() {
        let (x, y) = (b[0].min(img.width().saturating_sub(1)), b[1].min(img.height().saturating_sub(1)));
        let (w, h) = (b[2].min(img.width() - x), b[3].min(img.height() - y));
        if w < 8 || h < 8 {
            continue;
        }
        let crop = image::imageops::crop_imm(img, x, y, w, h).to_image();
        // dark text on white, three times larger: what tesseract reads best
        let gray = image::imageops::grayscale(&crop);
        let mut big = image::imageops::resize(&gray, w * 3, h * 3, image::imageops::FilterType::CatmullRom);
        for p in big.pixels_mut() {
            p[0] = if p[0] > 110 { 0 } else { 255 };
        }
        let p = dir.join(format!("r{i}.png"));
        if big.save(&p).is_err() {
            continue;
        }
        if let Ok(o) = Command::new("tesseract").arg(&p).arg("stdout").args(["--psm", "6"]).output() {
            let t = String::from_utf8_lossy(&o.stdout).trim().to_string();
            if !t.is_empty() {
                out.push((format!("region x {x}, y {y}, {w} x {h} px"), t));
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    Some(out)
}

/// Latitude and longitude in caption text such as "Lat -44 Long 173" or "Lat: 43.5 S".
pub fn caption_latlon(t: &str) -> Option<(f64, Option<f64>)> {
    let low = t.to_ascii_lowercase();
    let num_after = |key: &str| -> Option<f64> {
        let i = low.find(key)? + key.len();
        let rest: String = low[i..].chars().skip_while(|c| !c.is_ascii_digit() && *c != '-' && *c != '+').take_while(|c| c.is_ascii_digit() || matches!(c, '.' | '-' | '+')).collect();
        let v: f64 = rest.parse().ok()?;
        let tail = &low[i..];
        let after = tail.find(&rest).map(|k| &tail[k + rest.len()..]).unwrap_or("");
        let s = after.trim_start().chars().next();
        Some(if matches!(s, Some('s') | Some('w')) { -v.abs() } else { v })
    };
    let la = num_after("lat")?;
    (la.abs() <= 90.0).then(|| (la, num_after("lon").filter(|v| v.abs() <= 180.0)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn times_and_places() {
        assert_eq!(parse_datetime("2026-11-27T20:10:53"), Some(1795810253.0));
        assert_eq!(name_time("image-20261127-231500.jpg"), Some(1795821300.0));
        assert_eq!(name_time("allsky-20261108.mp4"), None);
        assert_eq!(iso6709("+43.5309+172.6363+020.000/"), Some((43.5309, 172.6363)));
        assert_eq!(caption_latlon("Lat -44 Long 173"), Some((-44.0, Some(173.0))));
        assert_eq!(caption_latlon("Lat: 43.5 S  Lon 172.7 E"), Some((-43.5, Some(172.7))));
        assert_eq!(median_interval(&[Some(0.0), Some(43.0), Some(87.0), None, Some(174.0)]), Some(44.0));
    }
}
