//! The results page: the same sections, wording and colours for the window, the terminal and the HTML report.

use crate::camera::{Cam, Lens};
use crate::pipeline::{num, sep, Analysis, Kind};
use crate::sky::KM_PER_DEG;

/// Where a value comes from; sets its colour.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Src {
    /// Plain text.
    Text,
    /// Measured from the footage (cyan).
    Measured,
    /// Worked out from measurements (amber).
    Derived,
    /// Given by the user (grey).
    Given,
    /// A variable in a formula.
    Var,
    /// Simulated fixed sky (blue).
    Fixed,
    /// Simulated drifting sky (red).
    Drift,
}

impl Src {
    pub fn rgb(self) -> Option<[u8; 3]> {
        match self {
            Src::Text => None,
            Src::Measured => Some([0x6e, 0xd2, 0xe6]),
            Src::Derived => Some([0xff, 0xa5, 0x46]),
            Src::Given => Some([0x9a, 0x9a, 0xa2]),
            Src::Var => Some([0xc3, 0xa6, 0xff]),
            Src::Fixed => Some([0x4f, 0x8f, 0xd6]),
            Src::Drift => Some([0xf0, 0x5f, 0x5a]),
        }
    }
    pub fn class(self) -> &'static str {
        match self {
            Src::Text => "t",
            Src::Measured => "m",
            Src::Derived => "d",
            Src::Given => "g",
            Src::Var => "v",
            Src::Fixed => "fx",
            Src::Drift => "dr",
        }
    }
}

pub type Spans = Vec<(String, Src)>;

fn t(s: impl Into<String>) -> (String, Src) {
    (s.into(), Src::Text)
}
fn m(s: impl Into<String>) -> (String, Src) {
    (s.into(), Src::Measured)
}
fn d(s: impl Into<String>) -> (String, Src) {
    (s.into(), Src::Derived)
}
fn g(s: impl Into<String>) -> (String, Src) {
    (s.into(), Src::Given)
}
fn v(s: impl Into<String>) -> (String, Src) {
    (s.into(), Src::Var)
}

pub enum Block {
    /// Label and value.
    Rows(Vec<(String, Spans)>),
    /// Lines of a formula, shown in a monospace box.
    Formula(Vec<Spans>),
    Sentence(Spans),
    /// Header, rows, and the row to mark.
    Table(Vec<String>, Vec<Spans>, Option<usize>),
}

pub struct Section {
    pub title: String,
    pub what: String,
    pub blocks: Vec<Block>,
    pub details: Vec<Block>,
}

pub const LEGEND: [(&str, Src); 5] = [
    ("measured from the footage", Src::Measured),
    ("worked out from measurements", Src::Derived),
    ("given by you", Src::Given),
    ("simulated fixed sky", Src::Fixed),
    ("simulated drifting sky", Src::Drift),
];

fn deg(x: f64, dp: usize) -> String {
    format!("{}°", num(x, dp))
}

fn lat_text(x: f64, sign_known: bool, dp: usize) -> String {
    if !sign_known {
        return format!("{} (north or south not known)", deg(x.abs(), dp));
    }
    format!("{} {}", deg(x.abs(), dp), if x < 0.0 { "S" } else { "N" })
}

/// θ from r for a lens rule, as formula spans with the numbers plugged in.
fn theta_lines(l: Lens, r: f64, k: f64) -> Vec<Spans> {
    let th = l.inv(r / k).to_degrees();
    let (rs, ks) = (num(r, 1), num(k, 1));
    match l {
        Lens::Equidistant => vec![
            vec![v("θ"), t(" = "), v("r"), t(" / "), v("k")],
            vec![v("θ"), t(" = "), d(rs), t(" / "), d(ks), t(" rad = "), d(deg(th, 3))],
        ],
        Lens::Equisolid => vec![
            vec![v("θ"), t(" = 2 asin("), v("r"), t(" / 2"), v("k"), t(")")],
            vec![v("θ"), t(" = 2 asin("), d(rs), t(" / (2 × "), d(ks), t(")) = 2 asin("), d(num(r / (2.0 * k), 4)), t(") = "), d(deg(th, 3))],
        ],
        Lens::Stereographic => vec![
            vec![v("θ"), t(" = 2 atan("), v("r"), t(" / 2"), v("k"), t(")")],
            vec![v("θ"), t(" = 2 atan("), d(rs), t(" / (2 × "), d(ks), t(")) = 2 atan("), d(num(r / (2.0 * k), 4)), t(") = "), d(deg(th, 3))],
        ],
        Lens::Orthographic => vec![
            vec![v("θ"), t(" = asin("), v("r"), t(" / "), v("k"), t(")")],
            vec![v("θ"), t(" = asin("), d(rs), t(" / "), d(ks), t(") = asin("), d(num(r / k, 4)), t(") = "), d(deg(th, 3))],
        ],
        Lens::Rectilinear => vec![
            vec![v("θ"), t(" = atan("), v("r"), t(" / "), v("k"), t(")")],
            vec![v("θ"), t(" = atan("), d(rs), t(" / "), d(ks), t(") = atan("), d(num(r / k, 4)), t(") = "), d(deg(th, 3))],
        ],
        Lens::Polynomial { k1, k2 } => vec![
            vec![v("θ"), t(" + "), v("k1"), t(" "), v("θ"), t("³ + "), v("k2"), t(" "), v("θ"), t("⁵ = "), v("r"), t(" / "), v("k"), t("   (solved for θ by Newton iteration)")],
            vec![
                v("θ"),
                t(" + "),
                d(num(k1, 5)),
                t(" "),
                v("θ"),
                t("³ + "),
                d(num(k2, 5)),
                t(" "),
                v("θ"),
                t("⁵ = "),
                d(rs),
                t(" / "),
                d(ks),
                t(" = "),
                d(num(r / k, 4)),
                t(", so θ = "),
                d(deg(th, 3)),
            ],
        ],
        Lens::Polynomial4 { .. } => vec![
            vec![v("θ"), t("(1 + k1 θ² + k2 θ⁴ + k3 θ⁶ + k4 θ⁸) = "), v("r"), t(" / "), v("k"), t("   (solved for θ by Newton iteration)")],
            vec![v("r"), t(" / "), v("k"), t(" = "), d(rs), t(" / "), d(ks), t(" = "), d(num(r / k, 4)), t(", so "), v("θ"), t(" = "), d(deg(th, 3))],
        ],
        Lens::Brown { p1, p2 } => vec![
            vec![v("u"), t("(1 + "), v("p1"), t(" "), v("u"), t("² + "), v("p2"), t(" "), v("u"), t("⁴) = "), v("r"), t(" / "), v("k"), t(",  "), v("θ"), t(" = atan "), v("u"), t("   (u by Newton iteration)")],
            vec![
                v("u"),
                t("(1 + "),
                d(num(p1, 5)),
                t(" "),
                v("u"),
                t("² + "),
                d(num(p2, 5)),
                t(" "),
                v("u"),
                t("⁴) = "),
                d(rs),
                t(" / "),
                d(ks),
                t(" = "),
                d(num(r / k, 4)),
                t(", so u = "),
                d(num(th.to_radians().tan(), 4)),
                t(",  θ = "),
                d(deg(th, 3)),
            ],
        ],
    }
}

pub fn sections(a: &Analysis) -> Vec<Section> {
    let mut out = vec![];
    let video = a.track.is_some();
    let grid = a.detect.map(|x| x.side).unwrap_or(a.w.min(a.h) as f64);

    // 1. footage
    let kind = match a.kind {
        Kind::Fisheye => "fisheye or fulldome video",
        Kind::Equirect => "360 equirectangular video",
        Kind::Photo => "one stacked trail photo",
        Kind::Panorama => "a stitched star-trail panorama",
    };
    out.push(Section {
        title: "Footage".into(),
        what: "What was read.".into(),
        blocks: vec![Block::Rows(vec![
            ("Input".into(), vec![t(a.input.clone())]),
            ("Kind".into(), vec![if a.kind_auto { m(format!("{kind}, {}", a.kind_reason)) } else { g(format!("{kind} (chosen)")) }]),
            ("Frames".into(), vec![m(sep(a.frames))]),
            ("Frame size".into(), vec![m(format!("{} × {} px", sep(a.w), sep(a.h)))]),
        ])],
        details: vec![],
    });

    // 2. stars found
    let mut det = vec![];
    if let Some(x) = a.detect {
        det.push(Block::Rows(vec![
            ("Detection grid".into(), vec![t(format!("{} px (frames averaged {} × {})", num(x.side, 0), x.factor, x.factor))]),
            ("Threshold".into(), vec![t(format!("{} of 255", x.threshold))]),
            ("Head size".into(), vec![t(format!("{} to {} px", x.area_min, x.area_max))]),
            ("Pair distance".into(), vec![t(format!("below {} px", num(x.max_dist, 0)))]),
            (
                "Pair step".into(),
                vec![t(if x.motion > 0.0 {
                    format!("{} frames: stars move a median {} px per frame; the step keeps step x motion under half the pair distance (at most 5)", x.step, num(x.motion, 2))
                } else {
                    format!("{} frames (given)", x.step)
                })],
            ),
        ]));
    }
    let nused = a.used.iter().filter(|u| **u).count();
    let ndrop = a.frames - nused;
    if a.track.is_some() {
        det.push(Block::Rows(vec![
            ("Frames used".into(), vec![m(format!("{} of {}", sep(nused), sep(a.frames))), t(a.range_note.as_ref().map_or(String::new(), |r| format!(" ({r})")))]),
            ("Heads in masks".into(), vec![m(sep(a.masked_heads)), t(format!(" ({} mask{})", a.masks.len(), if a.masks.len() == 1 { "" } else { "s" }))]),
            ("Heads at fixed spots".into(), vec![m(sep(a.static_heads)), t(" (a spot with a head in more than 30 % of the frames: captions, lights)")]),
            ("Heads outside the image circle".into(), vec![m(sep(a.outside_heads)), t(" (beyond 0.95 of its radius)")]),
        ]));
        if !a.drop_rules.is_empty() {
            det.push(Block::Table(
                vec!["frames left out".into(), "rule".into()],
                a.drop_rules.iter().map(|r| vec![m(sep(r.frames)), t(r.rule.clone())]).collect(),
                None,
            ));
        }
    }
    let stars = match (&a.track, &a.photo) {
        (Some(tr), _) => {
            let mut v = vec![m(sep(a.heads_total)), t(" star positions found; "), m(sep(tr.pairs)), t(format!(" matched {} frames apart.", a.detect.map_or(5, |x| x.step)))];
            if ndrop > 0 {
                v.extend([t(" "), m(sep(ndrop)), t(" frames left out (too bright, a sudden change, or too few stars; see Details).")]);
            }
            v
        }
        (_, Some(p)) => vec![m(sep(p.points)), t(" streak points measured in the photo.")],
        _ => vec![],
    };
    out.push(Section {
        title: "Stars found".into(),
        what: if video { "Each frame minus the frame before it leaves the newest piece of every trail: the star heads." } else { "The direction of the streaks at every clear point of the photo." }.into(),
        blocks: vec![Block::Sentence(stars)],
        details: det,
    });

    // 3. lens
    let px_unit = if video { format!("px on the {} px grid", num(grid, 0)) } else { "deg".into() };
    match a.cam {
        Cam::Fisheye(f) => {
            let r = (a.pole_px.0 - f.cx).hypot(a.pole_px.1 - f.cy);
            let mut blocks = vec![Block::Rows(vec![
                (
                    "Lens rule".into(),
                    vec![
                        d(f.model.name()),
                        t(match (a.lens_auto, a.lenses.len() > 1) {
                            (true, true) => " (picked by the stars from the rules below)",
                            (false, _) => " (chosen)",
                            _ => "",
                        }),
                    ],
                ),
                (
                    "Image circle".into(),
                    match a.circle {
                        Some(c) => vec![m(format!("centre ({}, {}) px, radius {} px", num(c.cx, 1), num(c.cy, 1), num(c.r, 1))), t(format!(" (edge fit, rms {} px)", num(c.rms, 1)))],
                        None => vec![t(if a.photo.is_some() { "see Details" } else { "not found: the lens centre comes from the stars alone" })],
                    },
                ),
                (
                    "Centre (cx, cy)".into(),
                    vec![
                        d(format!("{}, {} px", num(f.cx, 1), num(f.cy, 1))),
                        t(match (a.circle.is_some(), a.center_on_circle) {
                            (true, true) => " (held on the image circle)",
                            (true, false) => " (fitted from the stars, started at the image circle)",
                            _ => "",
                        }),
                    ],
                ),
                ("Rule r(θ)".into(), vec![t(f.model.formula())]),
                ("Inverse θ(r)".into(), vec![t(f.model.inverse_formula())]),
                ("Scale k".into(), vec![d(format!("{} px", num(f.k, 1)))]),
                ("Field across the frame".into(), vec![d(deg(a.fov_deg().unwrap_or(0.0), 1))]),
            ])];
            match f.model {
                Lens::Polynomial { k1, k2 } => blocks.push(Block::Rows(vec![("Extra parameters".into(), vec![d(format!("k1 = {}, k2 = {}", num(k1, 5), num(k2, 5)))])])),
                Lens::Brown { p1, p2 } => blocks.push(Block::Rows(vec![("Extra parameters".into(), vec![d(format!("p1 = {}, p2 = {}", num(p1, 5), num(p2, 5)))])])),
                _ => {}
            }
            let mut fl = vec![
                vec![v("r"), t(" = √(("), v("x"), t(" − "), v("cx"), t(")² + ("), v("y"), t(" − "), v("cy"), t(")²)")],
                vec![t(format!("worked example, the pole pixel ({}, {}) px:", num(a.pole_px.0, 1), num(a.pole_px.1, 1)))],
                vec![
                    v("r"),
                    t(" = √(("),
                    d(num(a.pole_px.0, 1)),
                    t(" − "),
                    d(num(f.cx, 1)),
                    t(")² + ("),
                    d(num(a.pole_px.1, 1)),
                    t(" − "),
                    d(num(f.cy, 1)),
                    t(")²) = "),
                    d(format!("{} px", num(r, 1))),
                ],
            ];
            let tl = theta_lines(f.model, r, f.k);
            fl.insert(1, tl[0].clone());
            fl.push(tl[1].clone());
            blocks.push(Block::Sentence(vec![t("Where θ is solved for each pixel:")]));
            blocks.push(Block::Formula(fl));
            if a.lenses.len() > 1 {
                let ch = a.lens_chosen.unwrap_or(0);
                let rows: Vec<Spans> = a
                    .lenses
                    .iter()
                    .enumerate()
                    .map(|(i, r)| vec![t(r.model.name()), t(r.model.formula()), t(r.params.to_string()), d(format!("{} {}", num(r.median, 3), a.miss_unit)), t(if i == ch { "chosen" } else { "" })])
                    .collect();
                blocks.push(Block::Table(vec!["lens rule".into(), "r(θ)".into(), "lens parameters".into(), "median miss".into(), "".into()], rows, Some(ch)));
                blocks.push(Block::Sentence(vec![t(if video {
                    format!("Median miss: how far the predicted star position lands from where the star was seen {} frames later ({px_unit}). A rule with more lens parameters is picked only when it lowers the miss by more than chance does with this many pairs (information criterion: 4n ln(median miss) + extra parameters × ln(2n), n pairs).", a.detect.map_or(5, |x| x.step))
                } else {
                    "Median miss: how far, in degrees, the predicted streak direction turns from the measured one.".into()
                })]));
            }
            let mut details = vec![];
            if a.lenses.len() > 1 {
                details.push(Block::Table(
                    vec!["lens rule".into(), "p75".into(), "cx".into(), "cy".into(), "k".into(), "field".into(), "pole from axis".into()],
                    a.lenses
                        .iter()
                        .map(|r| vec![t(r.model.name()), d(num(r.p75, 3)), d(num(r.cx, 1)), d(num(r.cy, 1)), d(num(r.k, 1)), d(deg(r.fov_deg, 1)), d(deg(r.pole_from_axis_deg, 2))])
                        .collect(),
                    a.lens_chosen,
                ));
                details.push(Block::Sentence(vec![t(format!("Median miss ({}) in 16 rings from the centre, each 1/16 of the image-circle radius:", a.miss_unit))]));
                details.push(Block::Table(
                    std::iter::once("lens rule".to_string()).chain((1..=16).map(|i| i.to_string())).collect(),
                    a.lenses
                        .iter()
                        .map(|r| std::iter::once(t(r.model.name())).chain(r.by_radius.iter().map(|x| d(x.map_or("-".into(), |x| num(x, 2))))).collect())
                        .collect(),
                    a.lens_chosen,
                ));
            }
            if let Some(p) = &a.photo {
                details.push(Block::Rows(vec![("Lens from".into(), vec![t(p.lens_from.clone())])]));
            }
            out.push(Section {
                title: "The lens: an angle θ for every pixel".into(),
                what: "The lens rule turns the distance r of a pixel from the image centre into its angle θ from the lens axis.".into(),
                blocks,
                details,
            });
        }
        Cam::Panorama(p) => {
            let mut blocks = vec![
                Block::Rows(vec![
                    ("Vertical rule".into(), vec![d(p.rule.name()), t(" (picked by the streaks from three rules)")]),
                    ("Horizon row".into(), vec![d(format!("{} px", num(p.y0, 1)))]),
                    ("Scale f".into(), vec![d(format!("{} px per radian", num(p.f, 1)))]),
                    ("Azimuth across the frame".into(), vec![d(deg(p.span_deg(a.w), 1))]),
                    ("Ends of the axis".into(), {
                        let v = a.sky.pole;
                        let alt = v[2].clamp(-1.0, 1.0).asin().to_degrees();
                        let (x1, _) = p.pix(v);
                        let (x2, _) = p.pix([-v[0], -v[1], -v[2]]);
                        let mut r = vec![d(format!("{}° and {}° altitude, at x {} and {} px", num(alt, 2), num(-alt, 2), num(x1, 0), num(x2, 0)))];
                        if let Some(sp) = a.two_pole.as_ref().and_then(|t| t.split.as_ref()) {
                            r.push(t(format!("; fitted from each half of the sky: {} and {} altitude, {} apart in azimuth", deg(90.0 - sp.angle_deg[0], 2), deg(90.0 - sp.angle_deg[1], 2), deg(sp.az_sep_deg, 2))));
                        }
                        r
                    }),
                    ("Celestial equator on the horizon".into(), {
                        // horizontal directions 90 deg from both ends
                        let v = a.sky.pole;
                        let h = (v[0] * v[0] + v[1] * v[1]).sqrt().max(1e-9);
                        let xs: Vec<String> = [[-v[1] / h, v[0] / h, 0.0], [v[1] / h, -v[0] / h, 0.0]]
                            .iter()
                            .map(|e| p.pix(*e).0)
                            .map(|x| if x >= 0.0 && x < a.w as f64 { format!("x {} px", num(x, 0)) } else { "outside the frame".into() })
                            .collect();
                        vec![d(xs.join(" and "))]
                    }),
                ]),
                Block::Formula(vec![
                    vec![v("azimuth"), t(" = ("), v("x"), t(" − "), v("x0"), t(") / "), v("f")],
                    vec![v("u"), t(" = ("), v("horizon row"), t(" − "), v("y"), t(") / "), v("f"), t(",  "), t(p.rule.formula())],
                ]),
            ];
            if !a.pano_rules.is_empty() {
                blocks.push(Block::Table(
                    vec!["vertical rule".into(), "altitude from u".into(), "median miss".into(), "horizon row".into(), "f".into()],
                    a.pano_rules
                        .iter()
                        .map(|r| vec![t(r.0.name()), t(r.0.formula()), d(format!("{}°", num(r.1, 2))), d(format!("{} px", num(r.2, 1))), d(format!("{} px", num(r.3, 1)))])
                        .collect(),
                    a.pano_rules.iter().position(|r| r.0 == p.rule),
                ));
                blocks.push(Block::Sentence(vec![t("Median miss: the median angle between the measured streak directions and the directions the fitted pole predicts.")]));
            }
            out.push(Section {
                title: "The panorama: an angle for every pixel".into(),
                what: "A stitched panorama: the column is the azimuth, the row gives the altitude by a vertical rule that the streaks pick.".into(),
                blocks,
                details: vec![],
            });
        }
        Cam::Equirect(_) => out.push(Section {
            title: "The 360 frame: an angle for every pixel".into(),
            what: "A 360 frame needs no lens rule: the column is the azimuth and the row is the altitude.".into(),
            blocks: vec![Block::Formula(vec![
                vec![v("azimuth"), t(" = ("), v("x"), t(" + 0.5) / "), v("width"), t(" × 360°")],
                vec![v("altitude"), t(" = 90° − ("), v("y"), t(" + 0.5) / "), v("height"), t(" × 180°")],
            ])],
            details: vec![],
        }),
    }

    // ring spacing (presentation only)
    if let Some(rs) = &a.rings {
        let mut head = vec!["angle from the pole".to_string()];
        head.extend(rs.directions.iter().map(|dr| format!("{:.0}°", dr.hour_deg)));
        let rows: Vec<Spans> = (0..17)
            .filter(|j| rs.directions.iter().any(|dr| dr.gaps.iter().any(|g| (g.0 - 10.0 * *j as f64).abs() < 0.1)))
            .map(|j| {
                let a0 = 10.0 * j as f64;
                std::iter::once(t(format!("{:.0}° to {:.0}°", a0, a0 + 10.0)))
                    .chain(rs.directions.iter().map(|dr| match dr.gaps.iter().find(|g| (g.0 - a0).abs() < 0.1) {
                        Some(g) => d(format!("{:.0} px", g.1)),
                        None => t("-"),
                    }))
                    .collect()
            })
            .collect();
        let mut blocks = vec![Block::Table(head, rows, None)];
        blocks.push(Block::Sentence(vec![t("Every row is the same 10° on the sky; the columns are 8 directions around the pole, 45° of hour angle apart. The pixel gap changes with the distance from the pole and around the same ring: that is the projection of the camera, not the sky.")]));
        if let (Some(pm), Some(p90)) = (rs.pairs_median_pct, rs.pairs_p90_pct) {
            blocks.push(Block::Sentence(vec![
                t("Measured: the same two stars, at the same distance on the sky over the run (spread under 0.3°), change their pixel distance by "),
                m(format!("{} %", num(pm, 1))),
                t(" (median of the pairs) and up to "),
                m(format!("{} %", num(p90, 1))),
                t(" (90 % of the pairs) as they cross the frame."),
            ]));
        }
        if !rs.equirect_scale.is_empty() {
            blocks.push(Block::Table(
                vec!["altitude".into(), "px per degree along the ring (W / 360 / cos alt)".into(), "px per degree across (H / 180)".into()],
                rs.equirect_scale.iter().map(|e| vec![t(format!("{:.0}°", e.0)), d(format!("{:.2}", e.1)), d(format!("{:.2}", e.2))]).collect(),
                None,
            ));
        }
        blocks.push(Block::Sentence(vec![t("The same 10° rings: uneven in the frame, even when laid out by angle (the declination layout).")]));
        out.push(Section { title: "Ring spacing".into(), what: "Rings every 10° from the fitted pole, and the pixel gap between neighbouring rings.".into(), blocks, details: vec![] });
    }

    // 4. pole and latitude
    let which = match a.sky.south {
        Some(true) => "south celestial pole",
        Some(false) => "north celestial pole",
        None => "celestial pole",
    };
    let mut rows = vec![
        (
            "Pole in view".into(),
            if a.no_verdict.is_empty() {
                vec![d(which), t(if a.track.is_some() { " (from the sense of rotation)" } else if a.sky.south.is_some() { " (as stated with --pole)" } else { ": north or south not known from one photo" })]
            } else {
                vec![d("not established"), t(" (no verdict: the fitted axis is not taken as a pole)")]
            },
        ),
        ("Pole pixel".into(), vec![d(format!("({}, {}) px", num(a.pole_px.0, 1), num(a.pole_px.1, 1)))]),
    ];
    let equirect = a.cam.level();
    let mut blocks = vec![];
    let mut details = vec![];
    if let Some(e) = &a.lat_est {
        let pa = 90.0 - e.deg.abs();
        if equirect {
            rows.push(("Pole altitude".into(), vec![d(deg(e.deg.abs(), 3))]));
        } else {
            rows.push(("Pole angle from the lens axis".into(), vec![d(deg(pa, 3))]));
        }
        blocks.push(Block::Rows(rows));
        let nm = a.lat.not_measurable.clone();
        let formula = Block::Formula(if equirect {
            vec![vec![v("latitude"), t(" = altitude of the pole = "), d(lat_text(e.deg, e.sign_known, 3))]]
        } else {
            vec![
                vec![t("camera pointed straight up: "), v("latitude"), t(" = 90° − "), v("pole angle")],
                vec![v("latitude"), t(" = 90° − "), d(deg(pa, 3)), t(" = "), d(lat_text(e.deg, e.sign_known, 3))],
            ]
        });
        if nm.is_none() {
            blocks.push(formula);
        }
        let mut lr = vec![(
            if equirect { "Latitude from the stars".to_string() } else { "Latitude from the stars (camera pointed straight up)".to_string() },
            match a.lat.total_sd {
                Some(u) => vec![d(lat_text(e.deg, e.sign_known, 3)), t(" ± "), d(deg(u, 2)), t(format!(" (resampling {} and the method choices below)", deg(e.sd_deg, 3)))],
                None => vec![d(lat_text(e.deg, e.sign_known, 3)), t(" ± "), d(deg(e.sd_deg, 3)), t(format!(" (1 sd, {} resamples)", e.resamples))],
            },
        )];
        let lc = &a.lat;
        if let Some((lo, hi)) = lc.rule_range.map(|(a, b)| if a.abs() <= b.abs() { (a, b) } else { (b, a) }) {
            lr.push((
                "Lens-rule spread".into(),
                vec![d(format!("{} to {}", lat_text(lo, e.sign_known, 2), lat_text(hi, e.sign_known, 2))), t(format!(" ({})", lc.rules.iter().map(|r| format!("{} {}", r.0, deg(r.1.abs(), 2))).collect::<Vec<_>>().join(", ")))],
            ));
        }
        if let (Some(h), Some(fr)) = (lc.center_held, lc.center_free) {
            lr.push(("Centre held on the circle / fitted".into(), vec![d(lat_text(h, e.sign_known, 3)), t(" / "), d(lat_text(fr, e.sign_known, 3))]));
        }
        if let Some(fl) = lc.free_lens {
            lr.push(("Lens fitted freely instead".into(), vec![d(lat_text(fl, e.sign_known, 3)), t(" (the lens above is held from a file)")]));
        }
        if let Some(tp) = &lc.track_poles {
            lr.push((
                "Per-track pole".into(),
                vec![
                    d(format!("{} tracks", tp.tracks)),
                    t(format!(" of at least {}° of turn, one small circle each: median pole ", num(tp.min_turn_deg, 1))),
                    d(format!("{}° from the lens axis", num(tp.angle_deg, 2))),
                    t(", "),
                    d(format!("{}° from the pole of the rotation fit", num(tp.offset_deg, 2))),
                    t(format!("; scatter (median deviation) {}°, {} % of the tracks more than 3 times that off; pole angle against the track's distance from the lens axis {}°/° (near 0 when the lens rule fits)", num(tp.mad_deg, 2), num(tp.outlier_share * 100.0, 0), num(tp.slope, 3))),
                ],
            ));
        }
        if let Some(fc) = &lc.frame_centre {
            lr.push((
                "Centre held at the frame centre".into(),
                vec![
                    d(lat_text(fc.lat_deg * if e.deg < 0.0 { -1.0 } else { 1.0 }, e.sign_known, 2)),
                    t(format!(" with a miss of {} px against {} px with the centre fitted ({} % of the frame away)", num(fc.median_px, 3), num(fc.free_median_px, 3), num(fc.centre_moved_share * 100.0, 0))),
                ],
            ));
        }
        if !lc.trims.is_empty() {
            lr.push(("Refit trim".into(), vec![d(lc.trims.iter().map(|t| format!("{} {}", t.0, lat_text(t.1, e.sign_known, 2))).collect::<Vec<_>>().join(", ")), t(" (default: a limit per ring)")]));
        }
        if let Some(r) = &lc.released {
            blocks.push(Block::Sentence(vec![t(format!("Latitude given because {r}."))]));
        }
        if let Some(w) = &lc.move_warning {
            blocks.push(Block::Sentence(vec![d(w.clone())]));
        }
        if let Some(w) = &lc.up_warning {
            blocks.push(Block::Sentence(vec![d(w.clone())]));
        }
        if let Some(u) = lc.total_sd {
            lr.push(("Stated ±".into(), vec![t("the resampling sd and half the spread of the method choices, added in quadrature: "), d(deg(u, 2))]));
        }
        if let (Some(tf), Some(tt)) = (lc.turn_fit_deg, lc.turn_timing_deg) {
            lr.push((
                "Turn per frame".into(),
                vec![t("held at "), g(format!("{}°", num(tt, 4))), t(format!(" from {} s between frames; the fit alone gives ", num(lc.interval_s.unwrap_or(0.0), 1))), d(format!("{}°", num(tf, 4)))],
            ));
        }
        if let Some(l) = a.lat_given {
            lr.push(("Latitude given".into(), vec![g(lat_text(l, true, 3))]));
            let diff = if e.sign_known { e.deg - l } else { e.deg.abs() - l.abs() };
            lr.push(("Difference".into(), vec![d(deg(diff.abs(), 3)), t(" = "), d(format!("{} km", num(diff.abs() * KM_PER_DEG, 1))), t(" (1° = 111.2 km)")]));
        }
        lr.push(("Zenith used".into(), vec![t(a.sky.zenith_from.clone())]));
        let hz = a.horizon.as_ref().filter(|h| h.good());
        // the horizon latitude goes through the same quality gate as the fit
        let fit_bad = nm.as_ref().is_some_and(|w| w.starts_with("the fit is not good enough"));
        if let (Some(why), Some(hz), false) = (&nm, hz, fit_bad) {
            blocks.push(Block::Rows(vec![(
                "Latitude from the horizon".into(),
                vec![d(crate::horizon::lat_text(hz.lat_deg, hz.sign_known, 3)), t(" ± "), d(deg(hz.lat_sd_deg, 3)), t(" (see Horizon)")],
            )]));
            blocks.push(Block::Sentence(vec![t(format!("The camera-up rule (90° − pole angle) does not apply here: {why}."))]));
            lr[0].0 = "If the camera pointed straight up".into();
            details.push(Block::Rows(lr));
        } else if let Some(why) = &nm {
            if why.starts_with("the fit is not good enough") || why.starts_with("the lens rules") || why.starts_with("the resampled pairs") || why.starts_with("the pole moves") || why.starts_with("the camera moved") {
                blocks.push(Block::Sentence(vec![d(format!("Latitude: not measurable: {why}."))]));
            } else {
                blocks.push(Block::Sentence(vec![d("Latitude: not measurable from this framing (the camera does not point straight up).")]));
                blocks.push(Block::Sentence(vec![t(format!("Why: {why}."))]));
                blocks.push(Block::Sentence(vec![t(
                    "A camera aimed at the pole gives the direction of the pole, but not its height above the horizon, unless the horizon is in view.",
                )]));
            }
            if let Some(l) = a.lat_given {
                blocks.push(Block::Rows(vec![("Latitude given".into(), vec![g(lat_text(l, true, 3))])]));
            }
            lr[0].0 = "If the camera pointed straight up".into();
            details.push(Block::Rows(lr));
        } else {
            blocks.push(Block::Rows(lr));
        }
        if let Some(sw) = &a.lat.sign_warning {
            blocks.push(Block::Sentence(vec![d(sw.clone())]));
        }
        if !equirect && nm.is_none() {
            blocks.push(Block::Sentence(vec![t("Assumes the camera points straight up. A tilt of t degrees moves the latitude by up to t degrees. The ± covers resampling of the pairs only.")]));
        }
        if let (Some(wn), None) = (&lc.warning, &nm) {
            blocks.push(Block::Sentence(vec![d(wn.clone())]));
        }
        details.push(Block::Rows(vec![
            ("Bootstrap".into(), vec![t(e.method.clone())]),
            ("95 % range of |latitude|".into(), vec![d(format!("{} to {}", deg(e.lo_deg, 3), deg(e.hi_deg, 3)))]),
        ]));
    } else {
        blocks.push(Block::Rows(rows));
    }
    if let Some(tr) = &a.track {
        let step = a.detect.map_or(5, |x| x.step);
        details.push(Block::Rows(vec![
            ("Axis angles u, w".into(), vec![d(format!("{} rad, {} rad", num(tr.u, 5), num(tr.w, 5)))]),
            ("Turn".into(), vec![d(format!("{} rad per {step} frames = {} per frame", num(tr.a, 6), deg((tr.a / step as f64).abs().to_degrees(), 4)))]),
            ("Fit miss".into(), vec![d(format!("median {} px, mean {} px, p75 {} px, p90 {} px", num(tr.median_px, 3), num(tr.resid.iter().sum::<f64>() / tr.resid.len().max(1) as f64, 3), num(tr.p75_px, 3), num(tr.p90_px, 3)))]),
        ]));
    }
    out.push(Section {
        title: "The pole and the latitude".into(),
        what: if equirect {
            "The pole is the fixed point the sky turns about. In a level 360 frame its altitude is the latitude."
        } else {
            "The pole is the fixed point the sky turns about. With the camera pointed straight up, its angle from the lens axis gives the latitude."
        }
        .into(),
        blocks,
        details,
    });
    // horizon and two-pole latitudes stand on the same fit: shown only when it passes the quality gate
    let fit_ok = !a.lat.not_measurable.as_ref().is_some_and(|w| w.starts_with("the fit is not good enough"));
    if let Some(sec) = crate::horizon::section(a).filter(|_| fit_ok) {
        out.push(sec);
    }
    if let Some(sec) = crate::twopole::section(a).filter(|_| fit_ok && a.two_pole.as_ref().is_some_and(|t| t.active || t.off_reason.is_some())) {
        out.push(sec);
    }

    // 5. rotation test
    if let Some(gt) = &a.gaps {
        let head: Vec<String> = std::iter::once(String::new()).chain(gt.gaps.iter().map(|x| format!("{x} frames"))).collect();
        let row = |name: &str, src: Src, v: &[Option<crate::track::GapResult>]| -> Spans {
            std::iter::once((name.to_string(), src))
                .chain(v.iter().map(|r| match r {
                    Some(r) => (format!("{} px · {} % found", num(r.median_px, 3), num(r.matched * 100.0, 0)), src),
                    None => ("too few".into(), src),
                }))
                .collect()
        };
        out.push(Section {
            title: "One rotation for every star".into(),
            what: "If every star turns about one fixed pole and keeps its distance from the others, one rotation keeps predicting where each star is, even 90 frames later.".into(),
            blocks: vec![
                Block::Table(head, vec![row("footage", Src::Measured, &gt.real), row("fixed sky", Src::Fixed, &gt.fixed), row("drifting sky", Src::Drift, &gt.drift)], None),
                Block::Sentence(vec![t(format!(
                    "Miss: the median distance between the predicted and the found position ({px_unit}). Found: the share of stars with a star within {} px of the prediction. The control stars are those whose whole track stays inside the frame.",
                    num(gt.radius_px, 0)
                ))]),
            ]
            .into_iter()
            .chain(gt.unusable.as_ref().map(|u| Block::Sentence(vec![d(format!("Note: {u}. The verdict rests on the slope test."))])))
            .collect(),
            details: vec![Block::Table(
                vec!["".into(), "gap".into(), "pairs".into(), "p75".into()],
                [("footage", Src::Measured, &gt.real), ("fixed sky", Src::Fixed, &gt.fixed), ("drifting sky", Src::Drift, &gt.drift)]
                    .iter()
                    .flat_map(|(n, s, v)| {
                        gt.gaps.iter().zip(v.iter()).filter_map(move |(gap, r)| r.as_ref().map(|r| vec![(n.to_string(), *s), (gap.to_string(), *s), (sep(r.pairs), *s), (format!("{} px", num(r.p75_px, 3)), *s)]))
                    })
                    .collect(),
                None,
            )],
        });
    }

    // 6. slope
    let s = &a.slope;
    let control_flag: Vec<Block> = a
        .no_verdict
        .iter()
        .filter(|w| w.starts_with("the control skies"))
        .map(|w| Block::Sentence(vec![d(format!("Warning: {w}. The comparison with the controls is not used."))]))
        .collect();
    out.push(Section {
        title: "Trail slope".into(),
        what: "Laid out by declination, a star that keeps its distance from the pole draws a level line. The slope is the tilt of the trails, in degrees of declination per degree turned (°/°).".into(),
        blocks: vec![Block::Rows(vec![
            ("Trails".into(), vec![m(a.trails.as_ref().map_or("the photo".into(), |x| x.text()))]),
            ("Real trails".into(), vec![m(format!("{}°/°", num(s.real.median, 4))), t(" (median)")]),
            ("Simulated fixed sky".into(), vec![(format!("{}°/°", num(s.fixed.median, 4)), Src::Fixed), t(" (every star keeps its declination)")]),
            ("Simulated drifting sky".into(), vec![(format!("{}°/°", num(s.drift.median, 4)), Src::Drift), t(format!(" (declination moves {}° per degree turned)", num(s.drift_rate, 2)))]),
        ])],
        details: vec![Block::Rows(vec![
            ("p90".into(), vec![m(num(s.real.p90, 4)), t(" / "), (num(s.fixed.p90, 4), Src::Fixed), t(" / "), (num(s.drift.p90, 4), Src::Drift)]),
            ("Pixels measured".into(), vec![m(sep(s.real.n)), t(" / "), (sep(s.fixed.n), Src::Fixed), t(" / "), (sep(s.drift.n), Src::Drift)]),
            ("Stack test".into(), vec![t(a.trails.as_ref().map_or("-".into(), |x| format!("{} % of the star-pixel changes between frames are a star leaving a pixel (below 15 %: the footage builds up its own trails)", num(x.leave_share * 100.0, 1))))]),
            ("Layout".into(), vec![t(format!("{} × {} px, top {}, blur sigmas {} and {} px", sep(s.layout_w), sep(s.layout_h), deg(a.sky.dec_top, 0), num(s.sigma_pre, 0), num(s.sigma_tensor, 0)))]),
            ("Controls".into(), vec![t(format!("{} stars, seed {}; {}", s.stars, s.seed, a.sim_note))]),
        ])],
    });
    if let Some(sec) = out.iter_mut().find(|x| x.title == "Trail slope") {
        sec.blocks.extend(control_flag);
    }
    // optional checks, each in its own section, after the footage result
    if let Some(m) = &a.metadata {
        let mut rows: Vec<(String, Spans)> = m.fields.iter().map(|f| (f.name.clone(), vec![g(f.value.clone()), t(format!("  ({})", f.source))])).collect();
        let mut blocks = vec![];
        if let Some((la, src)) = &m.lat {
            let mut v = vec![g(lat_text(*la, true, 4)), t(format!("  ({src})"))];
            if let Some(e) = &a.lat_est {
                let diff = if e.sign_known { e.deg - la } else { e.deg.abs() - la.abs() };
                v.extend([t("; from the stars "), d(lat_text(e.deg, e.sign_known, 3)), t(", difference "), d(deg(diff.abs(), 3)), t(" = "), d(format!("{} km", num(diff.abs() * KM_PER_DEG, 1)))]);
            }
            rows.push(("Latitude in the files".into(), v));
        }
        if let Some((iv, src)) = &m.interval_s {
            let turn = 360.0 * iv / 86164.1;
            let mut v = vec![g(format!("{} s", num(*iv, 2))), t(format!(" ({src}) gives a turn of {} per frame", deg(turn, 4)))];
            if let (Some(tr), Some(dt)) = (&a.track, a.detect) {
                v.extend([t("; the fit gives "), d(deg((tr.a / dt.step as f64).abs().to_degrees(), 4))]);
            }
            rows.push(("Time between frames".into(), v));
        }
        if m.mirrored_flag == Some(true) {
            blocks.push(Block::Sentence(vec![d("The EXIF orientation says the image is mirrored: consider --mirrored.")]));
        }
        if rows.is_empty() {
            rows.push(("Found".into(), vec![t("nothing beyond the pixels")]));
        }
        blocks.insert(0, Block::Rows(rows));
        if !m.ocr.is_empty() {
            blocks.push(Block::Table(vec!["caption region (OCR)".into(), "text read".into()], m.ocr.iter().map(|(r, x)| vec![t(r.clone()), g(x.replace('\n', " | "))]).collect(), None));
        }
        out.push(Section {
            title: "What the files say".into(),
            what: "Read from the files themselves, not from the stars. Shown next to the footage result as a check; not used in it unless you ask for it.".into(),
            blocks,
            details: vec![],
        });
    }
    if let Some(l) = &a.lens_check {
        let c = &l.check;
        let mut rows = vec![
            ("Camera".into(), vec![g(c.camera.clone().or(c.camera_query.clone().map(|q| format!("{q} (not in the database)"))).unwrap_or("-".into()))]),
            ("Lens".into(), vec![g(c.lens.clone().or(c.lens_query.clone().map(|q| format!("{q} (not in the database)"))).unwrap_or("-".into()))]),
            ("Focal length".into(), vec![g(c.focal_mm.map_or("-".into(), |f| format!("{} mm", num(f, 2))))]),
            ("Pixel size".into(), vec![g(c.pixel_um.map_or("-".into(), |p| format!("{} µm", num(p, 3))))]),
        ];
        let stars_rule = match a.cam {
            Cam::Fisheye(f) => f.model.name(),
            _ => "360 frame",
        };
        rows.push((
            "Projection".into(),
            vec![g(c.projection.clone().unwrap_or("-".into())), t("; the stars picked "), d(stars_rule)],
        ));
        if let Some(fd) = c.field_deg {
            let sf = a.fov_deg().unwrap_or(f64::NAN);
            rows.push(("Field across the frame".into(), vec![g(deg(fd, 1)), t("; from the stars "), d(deg(sf, 1)), t(", difference "), d(deg((sf - fd).abs(), 1))]));
        }
        if let Some(la) = l.held_lat {
            let sign = a.lat_est.as_ref().map_or(1.0, |e| if e.deg < 0.0 { -1.0 } else { 1.0 });
            rows.push((
                "Latitude with the lens from the database".into(),
                vec![g(lat_text(la * sign, true, 3)), t(format!(" (median miss {} px); the footage-only result above is unchanged", num(l.held_median_px.unwrap_or(f64::NAN), 3)))],
            ));
        }
        let mut blocks = vec![Block::Rows(rows)];
        for n in &c.notes {
            blocks.push(Block::Sentence(vec![t(n.clone())]));
        }
        if !c.sources.is_empty() {
            blocks.push(Block::Sentence(vec![t(format!("Sources: {}", c.sources.join("; ")))]));
        }
        out.push(Section {
            title: "Check against the lens database".into(),
            what: "What the lens data says, next to the lens the stars picked.".into(),
            blocks,
            details: vec![],
        });
    }
    for n in &a.notes {
        if let Some(last) = out.last_mut() {
            last.details.push(Block::Rows(vec![("Note".into(), vec![t(n.clone())])]));
        }
    }
    if let Some(sid) = &a.starid {
        out.push(crate::starid::section(a, sid));
    }
    out
}

/// The mirror check's report, shown at the top; it changes nothing. (line, true when the pattern says "mirrored")
pub fn mirror_line(a: &Analysis) -> Option<(String, bool)> {
    let mc = a.mirror_check.as_ref()?;
    let n = mc.scores.iter().map(|x| x.2).max().unwrap_or(0);
    let pole = match mc.south {
        Some(true) => "south pole",
        Some(false) => "north pole",
        None => "pole not known",
    };
    let after = if mc.flipped_by_user { " after the flip set with 'mirrored'" } else { "" };
    let note = " Mirroring cannot be seen in the star motion alone; this check compares the pattern of the bright stars with a catalogue and only reports.";
    Some(if !mc.clear {
        (format!("Mirror check: the star pattern did not give a clear answer, so a mirrored file could not be checked.{note}"), false)
    } else if mc.mirrored {
        (
            format!("Mirror check: the star pattern says this footage is mirrored left to right{after} ({pole}, mirrored; {n} stars matched). The analysis below uses the footage as given. Turn on 'mirrored' (--mirrored) to flip it.{note}"),
            true,
        )
    } else {
        (format!("Mirror check: the star pattern says this footage is not mirrored{after} ({pole}; {n} stars matched).{note}"), false)
    })
}

/// The line at the top of the results: what the numbers are derived from.
pub fn badge(a: &Analysis) -> (String, Src) {
    if a.mode == "with_checks" {
        ("Footage result plus independent checks (each in its own section; the footage numbers are unchanged)".into(), Src::Derived)
    } else {
        ("Derived from the footage alone".into(), Src::Measured)
    }
}

/// One neutral verdict built from the numbers, or the reason there is none.
pub fn verdict(a: &Analysis) -> Spans {
    if !a.no_verdict.is_empty() {
        let mut v = vec![d(format!("No verdict: {}.", a.no_verdict.join("; ")))];
        if a.lat.not_measurable.is_some() {
            v.push(t(" Latitude: not measurable."));
        }
        return v;
    }
    let s = &a.slope;
    let (r, f, dr) = (s.real.median, s.fixed.median, s.drift.median);
    let mut o = if r <= s.fixed.p90 && r < dr / 4.0 {
        vec![t("The trails measure like the fixed sky: one fixed pole, fixed separations. ")]
    } else if (r - f).abs() <= (r - dr).abs() {
        vec![t("The trail slope is closer to the fixed sky than to the drifting sky. ")]
    } else {
        vec![t("The trail slope is closer to the drifting sky than to the fixed sky. ")]
    };
    o.extend([t("Slope "), m(format!("{}°/°", num(r, 4))), t(" against "), (format!("{}°/°", num(f, 4)), Src::Fixed), t(" for the fixed sky and "), (format!("{}°/°", num(dr, 4)), Src::Drift), t(" for the drifting sky.")]);
    if let (Some(_), Some(hz)) = (&a.lat.not_measurable, a.horizon.as_ref().filter(|h| h.good())) {
        o.extend([t(" Latitude from the horizon: "), d(crate::horizon::lat_text(hz.lat_deg, hz.sign_known, 2)), t(".")]);
    } else if a.lat.not_measurable.is_some() {
        o.extend([t(" "), d("Latitude: not measurable.")]);
    } else if let Some(wn) = &a.lat.warning {
        o.extend([t(" "), d(wn.clone())]);
    }
    if let Some(gt) = a.gaps.as_ref().filter(|g| g.unusable.is_none()) {
        if let (Some(gap), Some(Some(rr)), Some(Some(dd))) = (gt.gaps.last(), gt.real.last(), gt.drift.last()) {
            o.extend([t(format!(" Over {gap} frames one rotation misses by ")), m(format!("{} px", num(rr.median_px, 2))), t("; the drifting sky misses by "), (format!("{} px", num(dd.median_px, 2)), Src::Drift), t(".")]);
        }
    }
    o
}

/// Plain or coloured (ANSI) text of the results page; `details` adds the technical extras.
pub fn text(a: &Analysis, color: bool, details: bool) -> String {
    let paint = |sp: &(String, Src)| -> String {
        match (color, sp.1.rgb()) {
            (true, Some(c)) => format!("\x1b[38;2;{};{};{}m{}\x1b[0m", c[0], c[1], c[2], sp.0),
            _ => sp.0.clone(),
        }
    };
    let bold = |s: &str| if color { format!("\x1b[1m{s}\x1b[0m") } else { s.to_string() };
    let dim = |s: &str| if color { format!("\x1b[2m{s}\x1b[0m") } else { s.to_string() };
    let line = |sp: &Spans| sp.iter().map(paint).collect::<String>();
    let mut o = String::new();
    o += &format!("{}\n\n", paint(&badge(a)));
    if let Some((l, _)) = mirror_line(a) {
        o += &format!("{}\n\n", bold(&l));
    }
    if color {
        o += &LEGEND.iter().map(|(l, s)| paint(&(format!("■ {l}"), *s))).collect::<Vec<_>>().join("   ");
        o += "\n\n";
    }
    let block = |b: &Block, ind: &str| -> String {
        let mut o = String::new();
        match b {
            Block::Rows(rows) => {
                let wl = rows.iter().map(|r| r.0.chars().count()).max().unwrap_or(0);
                for (l, v) in rows {
                    o += &format!("{ind}{:<wl$}  {}\n", l, line(v));
                }
            }
            Block::Formula(lines) => {
                for l in lines {
                    o += &format!("{ind}│ {}\n", line(l));
                }
            }
            Block::Sentence(sp) => o += &format!("{ind}{}\n", line(sp)),
            Block::Table(head, rows, mark) => {
                let n = head.len();
                let w: Vec<usize> = (0..n).map(|c| rows.iter().map(|r| r.get(c).map_or(0, |x| x.0.chars().count())).chain([head[c].chars().count()]).max().unwrap_or(0)).collect();
                o += &format!("{ind}  {}\n", (0..n).map(|c| format!("{:<w$}", head[c], w = w[c])).collect::<Vec<_>>().join("  "));
                for (i, r) in rows.iter().enumerate() {
                    let cells: Vec<String> = (0..n).map(|c| r.get(c).map_or(" ".repeat(w[c]), |x| paint(&(format!("{:<w$}", x.0, w = w[c]), x.1)))).collect();
                    o += &format!("{ind}{} {}\n", if Some(i) == *mark { "*" } else { " " }, cells.join("  "));
                }
            }
        }
        o
    };
    for (i, s) in sections(a).iter().enumerate() {
        o += &format!("{}\n", bold(&format!("{}. {}", i + 1, s.title)));
        o += &format!("{}\n", dim(&s.what));
        for b in &s.blocks {
            o += &block(b, "   ");
        }
        if details && !s.details.is_empty() {
            o += &format!("   {}\n", dim("details"));
            for b in &s.details {
                o += &block(b, "     ");
            }
        }
        o += "\n";
    }
    o += &format!("{}\n{}\n", bold("Verdict"), line(&verdict(a)));
    o
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// HTML of the results page (styles in `HTML_CSS`).
pub fn html(a: &Analysis) -> String {
    let span = |sp: &(String, Src)| if sp.1 == Src::Text { esc(&sp.0) } else { format!(r#"<span class="{}">{}</span>"#, sp.1.class(), esc(&sp.0)) };
    let line = |sp: &Spans| sp.iter().map(span).collect::<String>();
    let block = |b: &Block| -> String {
        match b {
            Block::Rows(rows) => format!("<table class=\"kv\">{}</table>", rows.iter().map(|(l, v)| format!("<tr><th>{}</th><td>{}</td></tr>", esc(l), line(v))).collect::<String>()),
            Block::Formula(lines) => format!("<pre class=\"formula\">{}</pre>", lines.iter().map(|l| line(l)).collect::<Vec<_>>().join("\n")),
            Block::Sentence(sp) => format!("<p>{}</p>", line(sp)),
            Block::Table(head, rows, mark) => format!(
                "<div class=\"scroll\"><table class=\"grid\"><tr>{}</tr>{}</table></div>",
                head.iter().map(|h| format!("<th>{}</th>", esc(h))).collect::<String>(),
                rows.iter()
                    .enumerate()
                    .map(|(i, r)| format!("<tr{}>{}</tr>", if Some(i) == *mark { " class=\"mark\"" } else { "" }, r.iter().map(|c| format!("<td>{}</td>", span(c))).collect::<String>()))
                    .collect::<String>()
            ),
        }
    };
    let b = badge(a);
    let mut o = format!("<div class=\"results\"><p class=\"badge {}\">{}</p>", b.1.class(), esc(&b.0));
    if let Some((l, _)) = mirror_line(a) {
        o += &format!("<p class=\"badge warn\">{}</p>", esc(&l));
    }
    o += "<p class=\"legend\">";
    o += &LEGEND.iter().map(|(l, s)| format!(r#"<span class="{}">■</span> {}"#, s.class(), esc(l))).collect::<Vec<_>>().join(" &nbsp; ");
    o += r#" &nbsp; <code class="formula-key">formula</code></p>"#;
    for (i, s) in sections(a).iter().enumerate() {
        o += &format!("<section><h3>{}. {}</h3><p class=\"what\">{}</p>", i + 1, esc(&s.title), esc(&s.what));
        for b in &s.blocks {
            o += &block(b);
        }
        if !s.details.is_empty() {
            o += "<details><summary>Details</summary>";
            for b in &s.details {
                o += &block(b);
            }
            o += "</details>";
        }
        o += "</section>";
    }
    o += &format!("<section class=\"verdict\"><h3>Verdict</h3><p>{}</p></section></div>", line(&verdict(a)));
    o
}

pub const HTML_CSS: &str = r#"
.results { background:#16171c; color:#e6e6ea; border-radius:10px; padding:16px 20px; margin:16px 0; }
.results h3 { margin:18px 0 2px; font-size:1.1rem; color:#ffffff; }
.results .what { color:#a9a9b3; margin:0 0 8px; }
.results .legend { font-size:0.9rem; color:#c9c9d1; }
.results .m { color:#6ed2e6; } .results .d { color:#ffa546; } .results .g { color:#9a9aa2; }
.results .v { color:#c3a6ff; font-weight:600; } .results .fx { color:#4f8fd6; } .results .dr { color:#f05f5a; }
.results table { border-collapse:collapse; margin:6px 0; }
.results th, .results td { padding:3px 14px 3px 0; text-align:left; border-bottom:1px solid #2c2d35; font-weight:normal; }
.results table.kv th { color:#a9a9b3; }
.results table.grid th { color:#a9a9b3; }
.results tr.mark td { background:#2a2414; }
.results pre.formula, .results code.formula-key { background:#0d0e12; border:1px solid #2c2d35; border-radius:6px; color:#e6e6ea; font-family:ui-monospace, monospace; }
.results pre.formula { padding:10px 12px; overflow-x:auto; }
.results code.formula-key { padding:1px 6px; }
.results details { margin:6px 0 4px; } .results summary { cursor:pointer; color:#a9a9b3; }
.results .scroll { overflow-x:auto; }
.results .verdict p { font-size:1.05rem; }
.results .badge { font-weight:600; border:1px solid currentColor; border-radius:6px; padding:4px 10px; display:inline-block; }
"#;
