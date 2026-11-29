//! Standalone HTML report: the images next to it, the numbers, and each step in plain words.

use crate::camera::Cam;
use crate::pipeline::{Analysis, Kind};

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// Bar chart as inline SVG: several series of counts over the same bins.
pub fn hist_svg(series: &[(&str, &str, &[usize])], lo: f64, hi: f64, xlabel: &str) -> String {
    let (w, h, ml, mb, mt) = (720.0, 260.0, 56.0, 40.0, 26.0);
    let n = series.iter().map(|s| s.2.len()).max().unwrap_or(1).max(1);
    let frac = |c: &[usize]| -> Vec<f64> {
        let t: usize = c.iter().sum();
        c.iter().map(|&v| if t > 0 { v as f64 / t as f64 } else { 0.0 }).collect()
    };
    let fr: Vec<Vec<f64>> = series.iter().map(|s| frac(s.2)).collect();
    let top = fr.iter().flatten().cloned().fold(0.0, f64::max).max(1e-9);
    let pw = w - ml - 12.0;
    let ph = h - mb - mt;
    let bw = pw / n as f64;
    let mut o = format!(r#"<svg viewBox="0 0 {w} {h}" class="hist" role="img">"#);
    o += &format!(r#"<line x1="{ml}" y1="{}" x2="{}" y2="{}" class="axis"/>"#, mt + ph, ml + pw, mt + ph);
    o += &format!(r#"<line x1="{ml}" y1="{mt}" x2="{ml}" y2="{}" class="axis"/>"#, mt + ph);
    for (k, f) in fr.iter().enumerate() {
        let sub = bw / series.len() as f64;
        for (i, v) in f.iter().enumerate() {
            let bh = v / top * ph;
            o += &format!(
                r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                ml + i as f64 * bw + k as f64 * sub,
                mt + ph - bh,
                (sub - 0.5).max(0.5),
                bh,
                series[k].1
            );
        }
    }
    for t in 0..=5 {
        let x = ml + pw * t as f64 / 5.0;
        o += &format!(r#"<text x="{x:.1}" y="{}" class="tick" text-anchor="middle">{}</text>"#, mt + ph + 16.0, fmt_tick(lo + (hi - lo) * t as f64 / 5.0));
    }
    o += &format!(r#"<text x="{}" y="{}" class="tick" text-anchor="middle">{}</text>"#, ml + pw / 2.0, h - 4.0, esc(xlabel));
    o += &format!(r#"<text x="14" y="{}" class="tick" transform="rotate(-90 14 {})" text-anchor="middle">share of samples</text>"#, mt + ph / 2.0, mt + ph / 2.0);
    let mut lx = ml + 8.0;
    for s in series {
        o += &format!(r#"<rect x="{lx:.0}" y="6" width="12" height="12" fill="{}"/><text x="{:.0}" y="16" class="tick">{}</text>"#, s.1, lx + 16.0, esc(s.0));
        lx += 30.0 + 7.0 * s.0.len() as f64;
    }
    o + "</svg>"
}

fn fmt_tick(v: f64) -> String {
    if v.fract().abs() < 1e-9 { format!("{v:.0}") } else { format!("{v:.2}") }
}

pub fn html(a: &Analysis, imgs: &[String]) -> String {
    let s = &a.slope;
    let numbers = crate::results::html(a);
    let results_css = crate::results::HTML_CSS;
    let resid = hist_svg(&[("residual", "#4f8fd6", &a.resid_hist)], 0.0, 40.0, &format!("residual ({}), values above 40 in the last bin", a.resid_unit));
    let slopes = hist_svg(
        &[("real trails", "#e0a020", &s.real.hist), ("fixed sky", "#4f8fd6", &s.fixed.hist), ("drift 0.25", "#d0506a", &s.drift.hist)],
        0.0,
        0.5,
        "slope: degrees of declination per degree of hour angle",
    );
    let fig = |i: usize, cap: &str| format!(r#"<figure><a href="{0}"><img src="{0}" alt="{1}"></a><figcaption>{1}</figcaption></figure>"#, esc(&imgs[i]), esc(cap));
    let credit = if a.credit.trim().is_empty() { "No credit given.".to_string() } else { esc(&a.credit) };
    let step = a.detect.map_or(5, |d| d.step);
    let input_steps = match a.kind {
        Kind::Photo | Kind::Panorama => format!(
            r#"<h2>1. The pole from one photo</h2>
<p>A single photo has no motion to track. The direction of each streak is measured instead.
The structure tensor gives the direction at every pixel. Points with a clear streak are kept: coherence above 0.6 and a trace above its 60th percentile.
{} points were used.</p>
<pre>Jxx, Jyy, Jxy = Gaussian(sigma 5 px) of gx*gx, gy*gy, gx*gy   (gx, gy: Sobel gradients)
streak angle  = 0.5 atan2(2 Jxy, Jxx - Jyy) + 90 deg
coherence     = sqrt((Jxx - Jyy)^2 + 4 Jxy^2) / (Jxx + Jyy)</pre>
<p>For a trial axis s, a star at direction v moves along s x v. That motion is projected into the image.
The fit turns s until the predicted directions match the measured streak directions (soft-L1 loss on the sine of the angle between them).
Median angle between measured and predicted direction: {:.3} deg.</p>"#,
            a.photo.as_ref().map_or(0, |p| p.points),
            a.photo.as_ref().map_or(0.0, |p| p.median_deg)
        ),
        _ => format!(
            r#"<h2>1. Trail heads</h2>
<p>Each frame is compared with the frame before it. Only pixels that became brighter are kept. In star-trail footage these are the moving ends of the trails, the heads.
The difference is blurred, thresholded at {:.0} (of 255), and split into connected blobs of {} to {} pixels. The centre of each blob is one head.
{} heads were found.</p>
<h2>2. Pairs</h2>
<p>Heads in difference k are matched to the nearest head in difference k + {step} (k = 0, 3, 6, ...). Matches closer than {:.1} px are kept. This gives {} pairs.</p>
<h2>3. One rotation about one fixed axis</h2>
<p>Every pair is explained by one rotation. The first head is turned into a direction on the sky, rotated about the axis s by the angle a, and projected back to a pixel.
The fit moves the parameters until the projected point lands on the second head for all pairs at once.</p>
<pre>s  = (sin u cos w, sin u sin w, cos u)
v' = v cos a + (s x v) sin a + s (s . v)(1 - cos a)          (Rodrigues)
fisheye:   r = hypot(x - cx, y - cy),  θ from the lens rule (table below),  phi = atan2(y - cy, x - cx)
           v = (sin θ cos phi, sin θ sin phi, cos θ)
360 frame:            column to azimuth 0 .. 360 deg, row to altitude +90 .. -90 deg
loss: soft-L1, f_scale 2 px; starts u = 30, 50, 70 deg, w every 45 deg, a = +/-0.01</pre>
<p>Median residual: {:.3} px. 90 % of the pairs are within {:.3} px.</p>"#,
            a.detect.map_or(18.0, |d| d.threshold as f64),
            a.detect.map_or(3, |d| d.area_min),
            a.detect.map_or(200, |d| d.area_max),
            a.heads_total,
            a.detect.map_or(25.0, |d| d.max_dist),
            a.track.as_ref().map_or(0, |t| t.pairs),
            a.track.as_ref().map_or(0.0, |t| t.median_px),
            a.track.as_ref().map_or(0.0, |t| t.p90_px)
        ),
    };
    let lens_sec = lens_section(a);
    let gap_sec = gap_section(a);
    let lens = match a.cam {
        Cam::Fisheye(f) => format!(
            "Lens: {} ({}), centre ({:.2}, {:.2}) px, k {:.2} px, field {:.1} deg across the frame.",
            f.model.name(),
            f.model.formula(),
            f.cx,
            f.cy,
            f.k,
            a.fov_deg().unwrap_or(0.0)
        ),
        Cam::Equirect(_) => "360 frame: no lens values.".to_string(),
        Cam::Panorama(p) => format!("Panorama: {} ({}), horizon row {:.1} px, scale {:.1} px per radian, {:.0} deg across.", p.rule.name(), p.rule.formula(), p.y0, p.f, p.span_deg(a.w)),
    };
    format!(
        r#"<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Star Trails Report</title>
<style>
:root {{ --bg:#fbfaf7; --fg:#1d1d1f; --muted:#5b5b62; --line:#d9d6cf; --card:#ffffff; --code:#f1efe9; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#141417; --fg:#ececf0; --muted:#a3a3ad; --line:#34343a; --card:#1c1c21; --code:#23232a; }} }}
body {{ background:var(--bg); color:var(--fg); font:16px/1.55 system-ui, sans-serif; margin:0; padding:0 16px; }}
main {{ max-width:1100px; margin:0 auto; padding:24px 0 60px; }}
h1 {{ font-size:1.8rem; margin:0 0 4px; }} h2 {{ font-size:1.2rem; margin-top:2rem; border-bottom:1px solid var(--line); padding-bottom:4px; }}
p, li {{ max-width:75ch; }} .muted {{ color:var(--muted); }}
pre {{ background:var(--code); padding:12px; border-radius:6px; overflow-x:auto; font-size:0.85rem; }}
figure {{ margin:16px 0; }} figure img {{ width:100%; height:auto; border:1px solid var(--line); border-radius:4px; background:#000; }}
figcaption {{ color:var(--muted); font-size:0.9rem; }}
.two {{ display:grid; grid-template-columns:1fr 2fr; gap:16px; align-items:start; }}
@media (max-width:760px) {{ .two {{ grid-template-columns:1fr; }} }}
svg.hist {{ width:100%; max-width:720px; background:var(--card); border:1px solid var(--line); border-radius:6px; }}
svg .axis {{ stroke:var(--muted); }} svg .tick {{ fill:var(--muted); font-size:11px; }}
table {{ border-collapse:collapse; }} td, th {{ padding:4px 12px 4px 0; text-align:left; border-bottom:1px solid var(--line); }}
{results_css}</style></head><body><main>
<h1>Star trails: one fixed pole</h1>
<p class="muted">{input}</p>
<p>This report tests whether the trails in the footage are circles about one fixed pole, with every star keeping its separation from the others.
It fits one rotation about one axis to the trails, lays the sky out by declination, and measures the slope of every trail in that layout.</p>

<h2>Results</h2>
{numbers}

<h2>How it was measured</h2>

{input_steps}

<h2>Residuals</h2>
{resid}
{lens_sec}
{gap_sec}
<h2>The pole and the zenith</h2>
<p>{lens} The visible pole is the end of the axis in front of the camera. Its pixel is ({px:.2}, {py:.2}), {pa:.3} deg from the lens axis.
The zenith is {zf}.</p>
<pre>fisheye with latitude: zenith = cos(c) S + sin(c) n,  c = 90 deg - |latitude|
                       n = lens axis made perpendicular to the pole S
360 frame:             latitude = altitude of the pole</pre>

<h2>The input with circles of fixed declination</h2>
<p>The amber lines are circles of fixed declination, 10 deg apart, worked out from the fitted pole. Every trail follows one of them.</p>
{f0}

<h2>The 360 frame</h2>
<p>The same pixels laid out by azimuth (across, north at the left edge, south in the middle) and altitude (up). Each output pixel takes its value from the input by the inverse mapping with bilinear sampling.</p>
{f1}{f2}

<h2>The declination layout</h2>
<p>Hour angle runs across with the meridian in the middle. Declination runs up from -90 deg (the visible pole) at the bottom to {top:.0} deg at the top.
In this layout a star that keeps a fixed declination draws a level line.</p>
<pre>v = cos(p) S + sin(p) (cos(h) e1 + sin(h) e2),   p = dec + 90 deg
e1 = zenith made perpendicular to S,   e2 = S x e1</pre>
{f3}{f4}
{stack_sec}

<h2>Slope test</h2>
<p>The last frame is laid out by declination at {lw} x {lh} px ({dx:.4} deg per px across, {dy:.4} deg per px up). The structure tensor gives the direction of the trails at each pixel.
Pixels with coherence above 0.6 and a trace above its 60th percentile are kept. The top 5 deg are left out.</p>
<pre>slope = |tan(angle)| x (deg per px up) / (deg per px across)     (degrees of declination per degree of hour angle)</pre>
<p>Two control skies go through the same measurement. Both use the fitted lens and pole, {stars} stars and a fixed seed ({seed}); {sim}.
In the fixed sky every star keeps its declination. In the drift sky the declination moves {dr} deg per degree of hour angle from the meridian, away from the celestial equator.</p>
<table><tr><th></th><th>median</th><th>p90</th><th>pixels</th></tr>
<tr><td>real trails</td><td>{rm:.4}</td><td>{rp:.4}</td><td>{rn}</td></tr>
<tr><td>fixed sky</td><td>{fm:.4}</td><td>{fp:.4}</td><td>{fn_}</td></tr>
<tr><td>drift {dr}</td><td>{dm:.4}</td><td>{dp:.4}</td><td>{dn}</td></tr></table>
{slopes}

<h2>Footage credit</h2>
<p>{credit}</p>
<p class="muted">Made with star-trails. Files: {files}, {stem}_results.json.</p>
</main></body></html>
"#,
        input = esc(&a.input),
        px = a.pole_px.0,
        py = a.pole_px.1,
        pa = a.pole_axis_deg,
        zf = esc(&a.sky.zenith_from),
        f0 = fig(0, "Input (last frame) with circles of fixed declination"),
        f1 = fig(1, "360 frame"),
        f2 = fig(2, "360 frame with circles of fixed declination"),
        f3 = fig(3, "Declination layout"),
        f4 = fig(4, "Declination layout with circles of fixed declination"),
        stack_sec = if imgs.len() > 6 {
            format!(
                "<h2>Star trails, stacked here</h2><p>Trails: {}. The stack is the per-pixel maximum of each used frame minus its local mean, so sky glow and clouds fade and the star paths remain.</p>{}{}",
                esc(&a.trails.as_ref().map_or(String::new(), |t| t.text())),
                fig(5, "Star trails, stacked here"),
                fig(6, "Stack with circles of fixed declination")
            )
        } else {
            String::new()
        },
        top = a.sky.dec_top,
        lw = s.layout_w,
        lh = s.layout_h,
        dx = s.deg_per_px_x,
        dy = s.deg_per_px_y,
        stars = s.stars,
        seed = s.seed,
        sim = esc(&a.sim_note),
        dr = s.drift_rate,
        rm = s.real.median,
        rp = s.real.p90,
        rn = s.real.n,
        fm = s.fixed.median,
        fp = s.fixed.p90,
        fn_ = s.fixed.n,
        dm = s.drift.median,
        dp = s.drift.p90,
        dn = s.drift.n,
        files = imgs.iter().map(|i| esc(i)).collect::<Vec<_>>().join(", "),
        stem = esc(&a.stem),
    )
}

const COLS: [&str; 4] = ["#4f8fd6", "#e0a020", "#d0506a", "#5aa870"];

/// Line chart as inline SVG; missing values break the line.
pub fn lines_svg(series: &[(String, &str, Vec<Option<f64>>)], xticks: &[String], xlabel: &str, ylabel: &str) -> String {
    let (w, h, ml, mb, mt) = (720.0, 280.0, 56.0, 40.0, 30.0);
    let n = series.iter().map(|s| s.2.len()).max().unwrap_or(1).max(2);
    let top = series.iter().flat_map(|s| s.2.iter().flatten()).cloned().fold(0.0, f64::max).max(1e-9) * 1.1;
    let (pw, ph) = (w - ml - 12.0, h - mb - mt);
    let x = |i: usize| ml + pw * (i as f64 + 0.5) / n as f64;
    let y = |v: f64| mt + ph - v / top * ph;
    let mut o = format!(r#"<svg viewBox="0 0 {w} {h}" class="hist" role="img">"#);
    o += &format!(r#"<line x1="{ml}" y1="{}" x2="{}" y2="{}" class="axis"/><line x1="{ml}" y1="{mt}" x2="{ml}" y2="{}" class="axis"/>"#, mt + ph, ml + pw, mt + ph, mt + ph);
    for t in 0..=4 {
        let v = top * t as f64 / 4.0;
        o += &format!(r#"<text x="{}" y="{:.1}" class="tick" text-anchor="end">{}</text>"#, ml - 4.0, y(v) + 4.0, fmt_tick((v * 100.0).round() / 100.0));
    }
    for i in 0..n {
        o += &format!(r#"<text x="{:.1}" y="{}" class="tick" text-anchor="middle">{}</text>"#, x(i), mt + ph + 14.0, xticks.get(i).cloned().unwrap_or_default());
    }
    o += &format!(r#"<text x="{}" y="{}" class="tick" text-anchor="middle">{}</text>"#, ml + pw / 2.0, h - 4.0, esc(xlabel));
    o += &format!(r#"<text x="14" y="{}" class="tick" transform="rotate(-90 14 {})" text-anchor="middle">{}</text>"#, mt + ph / 2.0, mt + ph / 2.0, esc(ylabel));
    let mut lx = ml + 8.0;
    for (name, col, v) in series {
        let mut d = String::new();
        let mut pen = false;
        for (i, p) in v.iter().enumerate() {
            match p {
                Some(p) => {
                    d += &format!("{}{:.1},{:.1} ", if pen { "L" } else { "M" }, x(i), y(*p));
                    pen = true;
                }
                None => pen = false,
            }
        }
        o += &format!(r#"<path d="{d}" fill="none" stroke="{col}" stroke-width="2"/>"#);
        o += &format!(r#"<rect x="{lx:.0}" y="8" width="12" height="12" fill="{col}"/><text x="{:.0}" y="18" class="tick">{}</text>"#, lx + 16.0, esc(name));
        lx += 34.0 + 7.0 * name.len() as f64;
    }
    o + "</svg>"
}

fn lens_section(a: &Analysis) -> String {
    if a.lenses.len() < 2 {
        return String::new();
    }
    let ch = a.lens_chosen.unwrap_or(0);
    let rows: String = a
        .lenses
        .iter()
        .enumerate()
        .map(|(i, r)| {
            format!(
                "<tr><td>{}{}</td><td>{}</td><td>{:.3}</td><td>{:.3}</td><td>{:.1}</td><td>{:.1}</td><td>{:.1}</td><td>{:.1}</td><td>{:.2}</td></tr>",
                r.model.name(),
                if i == ch { " (chosen)" } else { "" },
                r.model.formula(),
                r.median,
                r.p75,
                r.cx,
                r.cy,
                r.k,
                r.fov_deg,
                r.pole_from_axis_deg
            )
        })
        .collect();
    let series: Vec<(String, &str, Vec<Option<f64>>)> = a.lenses.iter().zip(COLS).map(|(r, c)| (r.model.name().to_string(), c, r.by_radius.clone())).collect();
    let chart = lines_svg(&series, &(1..=16).map(|i| i.to_string()).collect::<Vec<_>>(), "ring from the centre (1/16 of the image-circle radius each)", &format!("median miss ({})", a.miss_unit));
    let how = if a.photo.is_some() {
        "Each model is fitted to the same streak directions, with the lens scale set by the field of view."
    } else {
        "Each model is fitted to the same head pairs. The equidistant fit starts from the grid of starts; the other models start from it with the frame edge at 87 deg from the lens axis."
    };
    format!(
        r#"<h2>Lens model</h2>
<p>A fisheye lens maps the angle θ from the lens axis to a distance r from the image centre. Four common mappings are compared. {how}
{} The miss is the distance between the predicted and the measured position ({}).</p>
<table><tr><th>model</th><th>r(θ)</th><th>median</th><th>p75</th><th>cx</th><th>cy</th><th>k</th><th>field deg</th><th>pole from axis deg</th></tr>{rows}</table>
<p>The miss against the distance from the centre, in 16 rings. A model that fits the lens keeps the miss flat out to the edge.</p>
{chart}"#,
        if a.lens_auto { format!("The model with the lowest median miss is used for every later step: {}.", a.lenses[ch].model.name()) } else { format!("The user chose the {} model; it is used for every later step.", a.lenses[ch].model.name()) },
        a.miss_unit
    )
}

fn gap_section(a: &Analysis) -> String {
    let Some(g) = &a.gaps else { return String::new() };
    let cell = |r: &Option<crate::track::GapResult>| r.as_ref().map_or("too few pairs".to_string(), |r| format!("{:.3} px<br><span class=\"muted\">{} pairs, {:.0} % matched</span>", r.median_px, r.pairs, r.matched * 100.0));
    let head: String = g.gaps.iter().map(|x| format!("<th>gap {x}</th>")).collect();
    let rows: String = [("footage", &g.real), ("fixed sky", &g.fixed), ("drift 0.25", &g.drift)]
        .iter()
        .map(|(n, v)| format!("<tr><td>{n}</td>{}</tr>", v.iter().map(|r| format!("<td>{}</td>", cell(r))).collect::<String>()))
        .collect();
    let series: Vec<(String, &str, Vec<Option<f64>>)> = [("footage", &g.real), ("fixed sky", &g.fixed), ("drift 0.25", &g.drift)]
        .iter()
        .zip([COLS[1], COLS[0], COLS[2]])
        .map(|((n, v), c)| (n.to_string(), c, v.iter().map(|r| r.as_ref().map(|r| r.median_px)).collect()))
        .collect();
    let chart = lines_svg(&series, &g.gaps.iter().map(|x| x.to_string()).collect::<Vec<_>>(), "frame gap", "median miss (px)");
    format!(
        r#"<h2>Rotation test over long gaps</h2>
<p>The fitted rotation is used to predict where each head is after a longer gap. The nearest head within {:.0} px of the prediction is taken as the match.
The matched pairs are fitted again with one rotation. If the stars keep their separations, one rotation fits at every gap. The two control skies go through the same test.</p>
<table><tr><th></th>{head}</tr>{rows}</table>
{chart}"#,
        g.radius_px
    )
}
