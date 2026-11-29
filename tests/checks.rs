//! Footage-only mode uses nothing but the pixels; the optional checks read what the files carry.

use star_trails::camera::{axis, normalize, rotate, Fisheye, Lens};
use star_trails::pipeline::{analyze, Opts};
use std::f64::consts::PI;
use std::path::Path;

/// A stacked trail photo (fisheye, south pole 50 deg from the axis) as JPEG bytes.
fn trail_jpeg() -> Vec<u8> {
    let (w, h) = (600usize, 600usize);
    let lens = Fisheye { cx: 300.0, cy: 300.0, k: 300.0 / (PI / 2.0), model: Lens::Equidistant };
    let s = axis(50f64.to_radians(), 1.0);
    let mut img = vec![0u8; w * h];
    let mut st = 5u64;
    let mut rnd = || {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (st >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..400 {
        let z = rnd();
        let ph = rnd() * 2.0 * PI;
        let v = normalize([(1.0 - z * z).sqrt() * ph.cos(), (1.0 - z * z).sqrt() * ph.sin(), z]);
        let pts: Vec<_> = (0..40).map(|t| lens.pix(rotate(v, s, 0.008 * t as f64))).filter(|p| p.2 < 1.5).collect();
        for p in pts.windows(2) {
            star_trails::imgproc::line(&mut img, w, h, 1, (p[0].0, p[0].1), (p[1].0, p[1].1), &[220], 1.5);
        }
    }
    let rgb: Vec<u8> = img.iter().flat_map(|&v| [v, v, v]).collect();
    let mut out = vec![];
    image::codecs::jpeg::JpegEncoder::new_with_quality(&mut out, 95).encode(&rgb, w as u32, h as u32, image::ExtendedColorType::Rgb8).unwrap();
    out
}

/// JPEG with an EXIF block holding GPS 43 deg 30' S, 172 deg 42' E.
fn with_gps(jpeg: &[u8]) -> Vec<u8> {
    let mut t: Vec<u8> = b"II*\0".to_vec();
    t.extend(8u32.to_le_bytes());
    let entry = |tag: u16, typ: u16, n: u32, val: u32| -> Vec<u8> { [tag.to_le_bytes().to_vec(), typ.to_le_bytes().to_vec(), n.to_le_bytes().to_vec(), val.to_le_bytes().to_vec()].concat() };
    // IFD0 at 8: one entry (GPS IFD pointer), next 0 -> 8 + 2 + 12 + 4 = 26
    t.extend(1u16.to_le_bytes());
    t.extend(entry(0x8825, 4, 1, 26));
    t.extend(0u32.to_le_bytes());
    // GPS IFD at 26: four entries -> data at 26 + 2 + 48 + 4 = 80
    let lat_off = 80u32;
    let lon_off = lat_off + 24;
    t.extend(4u16.to_le_bytes());
    t.extend(entry(1, 2, 2, u32::from_le_bytes(*b"S\0\0\0")));
    t.extend(entry(2, 5, 3, lat_off));
    t.extend(entry(3, 2, 2, u32::from_le_bytes(*b"E\0\0\0")));
    t.extend(entry(4, 5, 3, lon_off));
    t.extend(0u32.to_le_bytes());
    for (a, b) in [(43u32, 1u32), (30, 1), (0, 1), (172, 1), (42, 1), (0, 1)] {
        t.extend(a.to_le_bytes());
        t.extend(b.to_le_bytes());
    }
    let mut app1 = b"Exif\0\0".to_vec();
    app1.extend(t);
    let mut out = jpeg[..2].to_vec();
    out.extend([0xFF, 0xE1]);
    out.extend(((app1.len() + 2) as u16).to_be_bytes());
    out.extend(app1);
    out.extend(&jpeg[2..]);
    out
}

#[test]
fn footage_only_ignores_exif() {
    let dir = std::env::temp_dir().join(format!("st-checks-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plain = trail_jpeg();
    let (a, b) = (dir.join("plain.jpg"), dir.join("gps.jpg"));
    std::fs::write(&a, &plain).unwrap();
    std::fs::write(&b, with_gps(&plain)).unwrap();
    let o = Opts { size: (200, 100), lens: Some(Lens::Equidistant), ..Opts::default() };
    let quiet = |_: &str, _: f32| {};
    let ra = analyze(&a, &o, &quiet).unwrap();
    let rb = analyze(&b, &o, &quiet).unwrap();
    assert!(ra.metadata.is_none() && rb.metadata.is_none());
    assert_eq!(rb.mode, "footage_only");
    assert_eq!(ra.lat_est.as_ref().unwrap().deg, rb.lat_est.as_ref().unwrap().deg);
    assert_eq!(ra.slope.real.median, rb.slope.real.median);
    assert_eq!(ra.pole_px, rb.pole_px);
    // with the checks on, the GPS latitude is read and shown, and the footage numbers stay the same
    let oc = Opts { with_checks: true, ..o.clone() };
    let rc = analyze(&b, &oc, &quiet).unwrap();
    let la = rc.metadata.as_ref().unwrap().lat.as_ref().unwrap().0;
    assert!((la + 43.5).abs() < 1e-9, "{la}");
    assert_eq!(rc.lat_est.as_ref().unwrap().deg, rb.lat_est.as_ref().unwrap().deg);
    assert!(Opts { ocr: true, ..o.clone() }.validate().is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fits_frame_with_site() {
    let dir = std::env::temp_dir().join(format!("st-fits-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (w, h) = (64usize, 48usize);
    let mut head = String::new();
    for c in [
        "SIMPLE  =                    T".to_string(),
        "BITPIX  =                   16".into(),
        "NAXIS   =                    2".into(),
        format!("NAXIS1  = {w:>20}"),
        format!("NAXIS2  = {h:>20}"),
        "BZERO   =                32768".into(),
        "SITELAT = '-29 15 24'".into(),
        "SITELONG=                -70.73".into(),
        "DATE-OBS= '2026-11-27T23:15:00.5'".into(),
        "XPIXSZ  =                 2.4".into(),
        "END".into(),
    ] {
        head += &format!("{c:<80}");
    }
    while head.len() % 2880 != 0 {
        head.push(' ');
    }
    let mut bytes = head.into_bytes();
    for y in 0..h {
        for x in 0..w {
            // bottom row first: brightest at the bottom of the stored data
            let v = (x * 10 + (h - 1 - y) * 1000) as i32 - 32768;
            bytes.extend((v as i16).to_be_bytes());
        }
    }
    while bytes.len() % 2880 != 0 {
        bytes.push(0);
    }
    let p = dir.join("frame_0001.fits");
    std::fs::write(&p, &bytes).unwrap();
    let img = star_trails::imgproc::load_rgb(Path::new(&p)).unwrap();
    assert_eq!((img.width(), img.height()), (w as u32, h as u32));
    // the first stored row is the bottom of the picture
    assert!(img.get_pixel(0, (h - 1) as u32)[0] > img.get_pixel(0, 0)[0]);
    let m = star_trails::metadata::read(&dir, &[p.clone()]);
    let (la, _) = m.lat.unwrap();
    assert!((la + (29.0 + 15.0 / 60.0 + 24.0 / 3600.0)).abs() < 1e-9, "{la}");
    assert_eq!(m.pixel_um, Some(2.4));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn control_skies_must_behave() {
    use star_trails::pipeline::{control_check, GapTest};
    use star_trails::slope::{SlopeStats, SlopeTest};
    use star_trails::track::GapResult;
    let stats = |m: f64| SlopeStats::of(&vec![m; 5000]);
    let st = |fixed: f64, drift: f64| SlopeTest {
        real: stats(0.01),
        fixed: stats(fixed),
        drift: stats(drift),
        drift_rate: 0.25,
        layout_w: 1600,
        layout_h: 800,
        deg_per_px_x: 0.225,
        deg_per_px_y: 0.1875,
        sigma_pre: 1.0,
        sigma_tensor: 5.0,
        om_rad_per_frame: 0.002,
        frames: 300,
        stars: 400,
        seed: 7,
    };
    let gr = |gap: usize, miss: f64, found: f64| Some(GapResult { gap, pairs: 5000, matched: found, median_px: miss, p75_px: miss });
    let gaps = |drift90: f64, found: f64| GapTest {
        gaps: vec![5, 30, 90],
        radius_px: 40.0,
        real: vec![gr(5, 0.3, 0.9), gr(30, 0.5, 0.9), gr(90, 1.5, 0.8)],
        fixed: vec![gr(5, 0.001, 1.0), gr(30, 0.004, 0.98), gr(90, 0.006, 0.93)],
        drift: vec![gr(5, 1.5, 1.0), gr(30, 9.0, 0.99), gr(90, drift90, found)],
        unusable: None,
    };
    // as designed
    let (a, b) = control_check(&st(0.0003, 0.246), Some(&gaps(23.0, 0.6)), 2.0);
    assert!(a.is_empty() && b.is_empty());
    // the ASK070 1108 case: the drifting sky did not drift
    let (sl, rot) = control_check(&st(0.0003, 0.6907), Some(&gaps(0.0, 1.0)), 1.27);
    assert!(sl.len() == 1 && sl[0].contains("drifting-sky slope 0.6907"), "{sl:?}");
    assert!(rot.len() == 1 && rot[0].contains("drifting sky misses by 0.00 px"), "{rot:?}");
    // a narrow field: the slope controls behave, the drifting stars of the rotation test leave the frame
    let (sl, rot) = control_check(&st(0.0, 0.2408), Some(&gaps(0.11, 0.29)), 1.0);
    assert!(sl.is_empty() && !rot.is_empty(), "{sl:?} {rot:?}");
    // a fixed sky that moves
    assert!(!control_check(&st(0.05, 0.25), Some(&gaps(23.0, 0.6)), 2.0).0.is_empty());
}

#[test]
fn explicit_kind_and_photo_pole() {
    use star_trails::camera::{axis, Cam, Fisheye, Lens};
    use star_trails::pipeline::{photo_level, Kind};
    // an exactly 2:1 image is a 360 frame only when no kind is given
    assert!(photo_level(None, 6154, 3077));
    assert!(!photo_level(Some(Kind::Photo), 6154, 3077));
    assert!(photo_level(Some(Kind::Panorama), 1682, 560));
    // one photo: the typed latitude never names the pole; only the pole the user states does
    let cam = Cam::Fisheye(Fisheye { cx: 500.0, cy: 500.0, k: 318.0, model: Lens::Equidistant });
    let s = axis(1.0, 0.3);
    for lat in [-30.0, 0.0, 30.0] {
        assert_eq!(star_trails::sky::Sky::new(&cam, s, None, Some(lat), None, 1.5).south, None);
    }
    assert_eq!(star_trails::sky::Sky::new(&cam, s, None, Some(30.0), Some(true), 1.5).south, Some(true));
}

#[test]
fn batch_flags_nights_that_disagree() {
    use star_trails::pipeline::{batch_best, batch_summary, BatchRow};
    let row = |c: &str, l: Option<f64>, pairs: usize, px: (f64, f64)| BatchRow { clip: c.into(), lat: l, pm: Some(0.2), why: if l.is_none() { "the fit is not good enough".into() } else { String::new() }, pairs, miss: 0.4, pole_px: Some(px), pole_sd: Some(0.5), catalog_mean_px: None };
    let free = vec![row("a", Some(49.1), 9000, (100.0, 100.0)), row("b", Some(49.6), 4000, (100.5, 100.2)), row("c", None, 300, (90.0, 90.0))];
    let best = batch_best(&free);
    assert_eq!(best, Some(0));
    let held = vec![row("b", Some(49.3), 4000, (100.4, 100.1)), row("c", Some(49.2), 300, (100.3, 99.8))];
    let (lines, flag) = batch_summary(&free, &held, best);
    assert!(!flag, "{lines:?}");
    assert!(lines.iter().any(|l| l.contains("one lens for all")));
    // a camera moved between nights b and c
    let held2 = vec![row("b", Some(49.3), 4000, (100.4, 100.1)), row("c", Some(49.2), 300, (112.0, 100.0))];
    let (lines, flag) = batch_summary(&free, &held2, best);
    assert!(flag && lines.iter().any(|l| l.contains("the camera moved")), "{lines:?}");
    let (lines, flag) = batch_summary(&[row("a", Some(43.7), 9000, (0.0, 0.0)), row("b", Some(53.5), 9000, (0.0, 0.0))], &[], None);
    assert!(flag && lines.iter().any(|l| l.contains("9.80° apart")), "{lines:?}");
}

#[test]
fn lens_from_results_json() {
    let dir = std::env::temp_dir().join(format!("st_lens_from_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("r.json");
    std::fs::write(&p, r#"{"camera":{"cx":952.3,"cy":950.7,"k":639.8,"model":{"polynomial":{"k1":-0.05,"k2":-0.002}}}}"#).unwrap();
    let f = star_trails::pipeline::lens_from_json(&p).unwrap();
    assert_eq!(f.model.params(), vec![-0.05, -0.002]);
    assert!((f.k - 639.8).abs() < 1e-9 && (f.cx - 952.3).abs() < 1e-9);
    std::fs::write(&p, r#"{"camera":{"cx":1.0,"cy":2.0,"k":3.0,"model":"equisolid"}}"#).unwrap();
    assert_eq!(star_trails::pipeline::lens_from_json(&p).unwrap().model.name(), "equisolid");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn npy_header_is_valid() {
    let dir = std::env::temp_dir().join(format!("st_npy_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("a.npy");
    star_trails::pipeline::npy_f32(&p, &[1.0, 2.0, f32::NAN, 4.0, 5.0, 6.0], 2, 3).unwrap();
    let b = std::fs::read(&p).unwrap();
    assert_eq!(&b[..8], b"\x93NUMPY\x01\x00");
    let hl = u16::from_le_bytes([b[8], b[9]]) as usize;
    assert_eq!((10 + hl) % 64, 0);
    let head = std::str::from_utf8(&b[10..10 + hl]).unwrap();
    assert!(head.contains("'shape': (2, 3)") && head.ends_with('\n'));
    assert_eq!(b.len(), 10 + hl + 24);
    assert_eq!(f32::from_le_bytes(b[10 + hl + 4..10 + hl + 8].try_into().unwrap()), 2.0);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn mirror_verdict_needs_a_clear_margin() {
    use star_trails::pipeline::mirror_clear;
    assert!(mirror_clear(&[57, 39, 55, 575]));
    assert!(!mirror_clear(&[32, 11, 9, 8])); // too few stars
    assert!(!mirror_clear(&[120, 60, 10, 5])); // under 3 times the next
}

#[test]
fn per_track_pole_outweighs_soft_gates_only() {
    use star_trails::pipeline::track_pole_releases;
    use star_trails::tracks::TrackPoles;
    let tp = |off: f64, mad: f64| TrackPoles { tracks: 200, min_turn_deg: 7.5, pole: [0.0, 0.0, 1.0], angle_deg: 50.0, offset_deg: off, mad_deg: mad, outlier_share: 0.1, slope: 0.0, per_track: vec![] };
    let field = vec!["the field across the frame is 103°, under 120°".to_string()];
    let spread = vec!["the lens rules, the centre held or fitted and the trim choices give latitudes 2.3° apart, over 2°".to_string()];
    let edge = vec!["the pole lies at the edge of the frame".to_string()];
    assert!(track_pole_releases(&field, Some(&tp(0.05, 0.7)), 0.3, 0.05, 103.0, Some(1.2)));
    assert!(track_pole_releases(&spread, Some(&tp(0.12, 1.6)), 2.3, 0.1, 150.0, Some(2.1)));
    assert!(!track_pole_releases(&spread, Some(&tp(0.24, 3.67)), 2.3, 0.1, 190.0, Some(2.0))); // wide per-track scatter (a tilted fulldome)
    assert!(!track_pole_releases(&spread, Some(&tp(1.1, 1.8)), 4.6, 0.5, 150.0, Some(2.0))); // poles disagree
    assert!(!track_pole_releases(&spread, Some(&tp(0.1, 1.0)), 13.9, 0.2, 104.0, Some(2.0))); // spread too large
    assert!(!track_pole_releases(&edge, Some(&tp(0.1, 1.0)), 0.3, 0.1, 150.0, Some(2.0))); // not a soft gate
    assert!(!track_pole_releases(&field, None, 0.3, 0.05, 103.0, Some(2.0)));
    assert!(!track_pole_releases(&field, Some(&tp(0.05, 0.7)), 0.3, 0.05, 103.0, None)); // up not checked
    assert!(!track_pole_releases(&field, Some(&tp(0.05, 0.7)), 0.3, 0.05, 103.0, Some(8.7))); // may not point up
}

#[test]
fn work_folder_space_and_stale_cleanup() {
    use star_trails::pipeline::{cleanup_stale, space_check};
    let d = std::path::Path::new("/some/work");
    let e = space_check(12_000_000_000, Some(4_000_000_000), d).unwrap_err();
    assert!(e.starts_with("Needs about 12.0 GB in /some/work, 4.0 GB free."), "{e}");
    assert!(space_check(1_000, Some(4_000), d).is_ok() && space_check(1_000, None, d).is_ok());
    // a leftover folder of a process that no longer runs goes; the folder of this process stays
    let root = std::env::temp_dir().join(format!("st_stale_{}", std::process::id()));
    let gone = root.join("star-trails-4000000-17");
    let mine = root.join(format!("star-trails-{}-17", std::process::id()));
    std::fs::create_dir_all(&gone).unwrap();
    std::fs::create_dir_all(&mine).unwrap();
    cleanup_stale(&root);
    if std::path::Path::new("/proc/self").exists() {
        assert!(!gone.exists() && mine.exists());
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn spherical_tag_marks_a_360_video() {
    // ffprobe -show_streams of a YouTube 360 file (3840 x 2048, ratio 1.875)
    let j = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/ffprobe_spherical.json")).unwrap();
    assert_eq!(star_trails::pipeline::spherical_projection(&j).as_deref(), Some("equirectangular"));
    assert_eq!(star_trails::pipeline::spherical_projection(r#"{"streams":[{"codec_type":"video","width":1920,"height":1080}]}"#), None);
}
