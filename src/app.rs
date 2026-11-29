//! The Star Trails window.

use eframe::egui::{self, Color32, ColorImage, RichText, TextureHandle, TextureOptions};
use egui_plot::{Bar, BarChart, Legend, Line, Plot, Points};
use star_trails::camera::Lens;
use star_trails::imgproc::shrink;
use star_trails::pipeline::{analyze, Analysis, Kind, Opts};
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;

const GOLD: Color32 = Color32::from_rgb(0xe0, 0xa0, 0x20);
const BLUE: Color32 = Color32::from_rgb(0x4f, 0x8f, 0xd6);
const RED: Color32 = Color32::from_rgb(0xd0, 0x50, 0x6a);
const GREY: Color32 = Color32::from_gray(150);
/// Largest texture side shown in the window.
const TEX_PX: usize = 2048;

pub fn run(input: Option<PathBuf>) -> Result<(), String> {
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1500.0, 900.0]).with_min_inner_size([900.0, 600.0]).with_title("Star Trails"),
        ..Default::default()
    };
    eframe::run_native("Star Trails", opts, Box::new(move |cc| {
        cc.egui_ctx.set_theme(egui::Theme::Dark);
        let mut a = App::default();
        if let Some(p) = input {
            a.input = p.display().to_string();
        }
        Ok(Box::new(a))
    }))
    .map_err(|e| e.to_string())
}

#[derive(PartialEq, Clone, Copy)]
enum Tab { Results, Input, Rings, Stack, Pano, Cel, Sphere, Resid, Lens, Gaps, Slopes, Mount }

const TABS: [(Tab, &str); 12] = [
    (Tab::Results, "Results"),
    (Tab::Input, "Input + circles"),
    (Tab::Rings, "Ring spacing"),
    (Tab::Stack, "Star trails, stacked here"),
    (Tab::Pano, "360 frame"),
    (Tab::Cel, "Declination layout"),
    (Tab::Sphere, "Sky sphere"),
    (Tab::Resid, "Residuals"),
    (Tab::Lens, "Lens models"),
    (Tab::Gaps, "Rotation test"),
    (Tab::Slopes, "Slope histograms"),
    (Tab::Mount, "Software mount"),
];

enum Msg {
    Progress(String, f32),
    Done(Arc<Analysis>),
    Log(String),
    Err(String),
    Mount(crate::mount_ui::Source),
}

#[derive(Default)]
struct Tex {
    input: Option<TextureHandle>,
    stack: Option<TextureHandle>,
    pano: Option<TextureHandle>,
    cel: Option<TextureHandle>,
    rings: Option<TextureHandle>,
}

struct App {
    input: String,
    kind: Option<Kind>,
    lens: Option<Lens>,
    dec_top: String,
    masks: String,
    frame_range: String,
    frame_step: String,
    work_dir: String,
    dim_ground: bool,
    interval: String,
    center_on_circle: bool,
    mirrored: bool,
    pole: Option<bool>,
    footage_only: bool,
    identify: bool,
    ocr: bool,
    lensfun: String,
    camera: String,
    lens_name: String,
    focal: String,
    lens_from_db: bool,
    interval_from_metadata: bool,
    lat: String,
    size: String,
    step: String,
    fov: String,
    center: String,
    credit: String,
    out: String,
    log: String,
    progress: Option<(String, f32)>,
    rx: Option<Receiver<Msg>>,
    tx: Option<Sender<Msg>>,
    busy: bool,
    result: Option<Arc<Analysis>>,
    tex: Tex,
    tab: Tab,
    circles: bool,
    picker: Option<Receiver<(u8, PathBuf)>>,
    /// Scroll offset to apply once to the results page.
    results_scroll: Option<f32>,
    play: Option<crate::play_ui::Play>,
    sphere: crate::sphere_ui::SphereTab,
    flip_request: std::cell::Cell<bool>,
    /// Tracked (equatorial mount) footage: converted to the fixed view before the analysis.
    from_mount: bool,
    mount: Option<crate::mount_ui::MountView>,
    mount_busy: bool,
}

impl Default for App {
    fn default() -> Self {
        App {
            input: String::new(),
            kind: None,
            lens: None,
            dec_top: String::new(),
            masks: String::new(),
            frame_range: String::new(),
            frame_step: String::new(),
            work_dir: settings_load("work_dir").unwrap_or_default(),
            dim_ground: false,
            interval: String::new(),
            center_on_circle: false,
            mirrored: false,
            pole: None,
            footage_only: true,
            identify: false,
            ocr: false,
            lensfun: String::new(),
            camera: String::new(),
            lens_name: String::new(),
            focal: String::new(),
            lens_from_db: false,
            interval_from_metadata: false,
            lat: String::new(),
            size: "3200x1600".into(),
            step: String::new(),
            fov: String::new(),
            center: String::new(),
            credit: String::new(),
            out: String::new(),
            log: String::new(),
            progress: None,
            rx: None,
            tx: None,
            busy: false,
            result: None,
            tex: Tex::default(),
            tab: Tab::Results,
            circles: true,
            picker: None,
            results_scroll: None,
            play: None,
            sphere: Default::default(),
            flip_request: Default::default(),
            from_mount: false,
            mount: None,
            mount_busy: false,
        }
    }
}

fn num(s: &str, what: &str) -> Result<Option<f64>, String> {
    let s = s.trim();
    if s.is_empty() {
        return Ok(None);
    }
    s.parse::<f64>().map(Some).map_err(|_| format!("{what}: '{s}' is not a number"))
}

fn pair(s: &str, sep: char, what: &str) -> Result<Option<(f64, f64)>, String> {
    let s = s.trim();
    if s.is_empty() {
        return Ok(None);
    }
    let (a, b) = s.split_once(sep).ok_or(format!("{what}: two numbers separated by '{sep}'"))?;
    Ok(Some((num(a, what)?.ok_or(what)?, num(b, what)?.ok_or(what)?)))
}

fn texture(ctx: &egui::Context, name: &str, img: &image::RgbImage) -> TextureHandle {
    let f = (img.width() as usize).max(img.height() as usize).div_ceil(TEX_PX).max(1);
    let s = shrink(img, f);
    let ci = ColorImage::from_rgb([s.width() as usize, s.height() as usize], s.as_raw());
    ctx.load_texture(name, ci, TextureOptions::LINEAR)
}

/// Image scaled to fit the space left, aspect kept.
/// Image scaled into `max`, centred across; returns where it was drawn.
fn show_image(ui: &mut egui::Ui, t: &TextureHandle, max: egui::Vec2) -> egui::Rect {
    let [w, h] = t.size();
    let s = (max.x / w as f32).min(max.y / h as f32).max(0.01);
    let size = egui::vec2(w as f32 * s, h as f32 * s);
    let (rect, _) = ui.allocate_exact_size(egui::vec2(max.x, size.y), egui::Sense::hover());
    let r = egui::Rect::from_center_size(rect.center(), size);
    ui.painter().image(t.id(), r, egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)), Color32::WHITE);
    r
}

impl App {
    fn opts(&self) -> Result<Opts, String> {
        let size = pair(&self.size.to_ascii_lowercase(), 'x', "size")?.unwrap_or((3200.0, 1600.0));
        if size.0 < 16.0 || size.1 < 16.0 {
            return Err("size: at least 16x16".into());
        }
        Ok(Opts {
            kind: self.kind,
            lat: num(&self.lat, "latitude")?,
            size: (size.0 as usize, size.1 as usize),
            step: if self.step.trim().is_empty() { None } else { Some(self.step.trim().parse::<usize>().ok().filter(|s| *s >= 1).ok_or("step: a whole number from 1")?) },
            fov: num(&self.fov, "field of view")?,
            center: pair(&self.center, ',', "centre")?,
            lens: self.lens,
            dec_top: num(&self.dec_top, "top declination")?,
            masks: star_trails::pipeline::parse_masks(&self.masks)?,
            frames: star_trails::pipeline::parse_range(&self.frame_range)?,
            frame_step: if self.frame_step.trim().is_empty() { 1 } else { self.frame_step.trim().parse::<usize>().ok().filter(|s| *s >= 1).ok_or("frame step: a whole number from 1")? },
            work_dir: (!self.work_dir.trim().is_empty()).then(|| PathBuf::from(self.work_dir.trim())),
            dim_ground: self.dim_ground,
            center_on_circle: self.center_on_circle,
            mirrored: self.mirrored,
            pole: self.pole,
            with_checks: !self.footage_only,
            ocr: !self.footage_only && self.ocr,
            lensfun: (!self.footage_only && !self.lensfun.trim().is_empty()).then(|| PathBuf::from(self.lensfun.trim())),
            allsky_csv: None,
            camera: (!self.footage_only && !self.camera.trim().is_empty()).then(|| self.camera.trim().to_string()),
            lens_name: (!self.footage_only && !self.lens_name.trim().is_empty()).then(|| self.lens_name.trim().to_string()),
            focal: if self.footage_only { None } else { num(&self.focal, "focal length")? },
            lens_from_db: !self.footage_only && self.lens_from_db,
            interval_from_metadata: !self.footage_only && self.interval_from_metadata,
            identify: !self.footage_only && self.identify,
            height: None,
            interval: num(&self.interval, "interval")?.filter(|x| *x > 0.0),
            credit: self.credit.clone(),
            ..Opts::default()
        })
    }

    fn start(&mut self, ctx: &egui::Context) {
        if self.busy {
            return;
        }
        settings_save("work_dir", self.work_dir.trim());
        let o = match self.opts() {
            Ok(o) => o,
            Err(e) => {
                self.log += &format!("Stopped: {e}\n");
                return;
            }
        };
        if self.input.trim().is_empty() {
            self.log += "Pick a folder of frames, an image or a video first.\n";
            return;
        }
        let (tx, rx) = channel();
        self.rx = Some(rx);
        self.tx = Some(tx.clone());
        self.busy = true;
        self.result = None;
        self.play = None;
        self.mount = None;
        self.tex = Tex::default();
        self.log += &format!("Run: {}\n", self.input);
        let path = PathBuf::from(self.input.trim());
        let from_mount = self.from_mount;
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let send = |m: Msg| {
                let _ = tx.send(m);
                ctx.request_repaint();
            };
            let prog = |m: &str, f: f32| {
                let _ = tx.send(Msg::Progress(m.to_string(), f));
                ctx.request_repaint();
            };
            let r = if from_mount {
                let mo = star_trails::mount::MountOpts { lens: o.lens.unwrap_or(Lens::Rectilinear), fov: o.fov, interval: o.interval, mirror: o.mirrored, frames: o.frames, ..Default::default() };
                star_trails::mount::from_mount(&path, &o, &mo, &prog).and_then(|fm| {
                    send(Msg::Log(fm.fit.lines().join("\n") + "\n" + &fm.compare_lines().join("\n") + "\n"));
                    send(Msg::Mount(crate::mount_ui::Source::from_mount(&fm)));
                    fm.analysis
                })
            } else {
                analyze(&path, &o, &prog)
            };
            match r {
                Ok(a) => send(Msg::Done(Arc::new(a))),
                Err(e) => send(Msg::Err(e)),
            }
        });
    }

    fn export(&mut self) {
        let Some(a) = self.result.clone() else { return };
        let Some(tx) = self.tx.clone() else { return };
        let out = self.out.trim().to_string();
        let mount = self.mount.as_ref().map(|m| m.source.clone());
        std::thread::spawn(move || {
            let dir = if out.is_empty() { rfd::FileDialog::new().pick_folder() } else { Some(PathBuf::from(out)) };
            let Some(dir) = dir else { return };
            let mut m: String = match a.write(&dir) {
                Ok(v) => v.iter().map(|p| format!("saved {}\n", p.display())).collect(),
                Err(e) => format!("Stopped: {e}\n"),
            };
            if let Some(src) = mount {
                let stem = a.stem.trim_end_matches("_fixed_view").to_string();
                m += &match src.write(&dir, &stem) {
                    Ok(v) => v.iter().map(|p| format!("saved {}\n", p.display())).collect::<String>(),
                    Err(e) => format!("Stopped: {e}\n"),
                };
            }
            let _ = tx.send(Msg::Log(m));
        });
    }

    fn poll(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.rx else { return };
        let mut done = false;
        while let Ok(m) = rx.try_recv() {
            match m {
                Msg::Progress(s, f) => self.progress = Some((s, f)),
                Msg::Log(s) => self.log += &s,
                Msg::Mount(src) => {
                    self.mount = Some(crate::mount_ui::MountView::new(src, ctx));
                    if self.mount_busy {
                        self.progress = None;
                    }
                    self.mount_busy = false;
                }
                Msg::Err(e) => {
                    self.log += &format!("Stopped: {e}\n");
                    done = !self.mount_busy;
                    if self.mount_busy {
                        self.progress = None;
                    }
                    self.mount_busy = false;
                }
                Msg::Done(a) => {
                    self.log += &star_trails::results::text(&a, false, false);
                    self.tab = Tab::Results;
                    self.play = Some(crate::play_ui::Play::new(star_trails::playback::Player::new(&a), a.view_frame, ctx));
                    self.tex = Tex {
                        input: Some(texture(ctx, "input", &a.input_img)),
                        stack: a.stack.as_ref().map(|s| texture(ctx, "stack", s)),
                        pano: Some(texture(ctx, "pano", &a.pano)),
                        cel: Some(texture(ctx, "cel", &a.cel)),
                        rings: a.ring_img.as_ref().map(|r| texture(ctx, "rings", r)),
                    };
                    self.result = Some(a);
                    done = true;
                }
            }
        }
        if done {
            self.progress = None;
            self.busy = false;
        }
    }

    fn pick(&mut self, what: u8) {
        if self.picker.is_some() {
            return;
        }
        let (tx, rx) = channel();
        self.picker = Some(rx);
        std::thread::spawn(move || {
            let d = rfd::FileDialog::new();
            let p = match what {
                0 => d
                    .add_filter("Images and videos", &["png", "jpg", "jpeg", "tif", "tiff", "mp4", "mov", "mkv", "avi", "webm", "m4v", "mts", "m2ts", "wmv", "mpg"])
                    .add_filter("All files", &["*"])
                    .pick_file(),
                _ => d.pick_folder(),
            };
            if let Some(p) = p {
                let _ = tx.send((what, p));
            }
        });
    }

    fn controls(&mut self, ui: &mut egui::Ui) {
        ui.heading("Star Trails");
        ui.checkbox(&mut self.footage_only, RichText::new("Footage only (no outside sources)").strong());
        if !self.footage_only {
            egui::CollapsingHeader::new("Independent checks").default_open(true).show(ui, |ui| {
                ui.checkbox(&mut self.identify, "check against catalog stars");
                ui.checkbox(&mut self.ocr, "read the burned-in caption (OCR, needs tesseract)");
                ui.checkbox(&mut self.interval_from_metadata, "hold the turn to the frame times in the files");
                ui.checkbox(&mut self.lens_from_db, "also fit with the lens held to the database");
                egui::Grid::new("checks").num_columns(2).show(ui, |ui| {
                    for (l, v, hnt) in [
                        ("lensfun folder", &mut self.lensfun, "folder of lensfun XML files"),
                        ("Camera", &mut self.camera, "make and model; blank: from the files"),
                        ("Lens name", &mut self.lens_name, "blank: from the files"),
                        ("Focal (mm)", &mut self.focal, "blank: from the files"),
                    ] {
                        let r = ui.label(l);
                        ui.add(egui::TextEdit::singleline(v).hint_text(hnt).desired_width(220.0)).labelled_by(r.id);
                        ui.end_row();
                    }
                });
            });
        }
        ui.label(RichText::new("Footage: a folder of frames, one image, or a video. Drop it on the window or pick it.").color(GREY));
        ui.add_space(6.0);
        let field = |ui: &mut egui::Ui, l: &str, v: &mut String, hint: &str| {
            let r = ui.label(l);
            ui.add(egui::TextEdit::singleline(v).hint_text(hint).desired_width(260.0)).labelled_by(r.id);
            ui.end_row();
        };
        egui::Grid::new("controls").num_columns(2).spacing([8.0, 6.0]).show(ui, |ui| {
            field(ui, "Input", &mut self.input, "folder, image or video");
            ui.label("");
            ui.horizontal(|ui| {
                if ui.button("Folder of frames...").clicked() {
                    self.pick(1);
                }
                if ui.button("File...").clicked() {
                    self.pick(0);
                }
            });
            ui.end_row();
            let r = ui.label("Kind");
            egui::ComboBox::from_id_salt("kind")
                .selected_text(if self.from_mount { "tracked (equatorial mount)" } else { self.kind.map_or("auto", |k| k.name()) })
                .show_ui(ui, |ui| {
                    let mut fixed = false;
                    fixed |= ui.selectable_value(&mut self.kind, None, "auto").clicked();
                    fixed |= ui.selectable_value(&mut self.kind, Some(Kind::Fisheye), "fisheye (fulldome)").clicked();
                    fixed |= ui.selectable_value(&mut self.kind, Some(Kind::Equirect), "equirect (360)").clicked();
                    fixed |= ui.selectable_value(&mut self.kind, Some(Kind::Photo), "photo (one stacked image)").clicked();
                    fixed |= ui.selectable_value(&mut self.kind, Some(Kind::Panorama), "panorama (stitched)").clicked();
                    if ui.selectable_label(self.from_mount, "tracked (equatorial mount) footage").clicked() {
                        self.from_mount = true;
                        self.kind = None;
                    } else if fixed {
                        self.from_mount = false;
                    }
                })
                .response
                .labelled_by(r.id);
            ui.end_row();
            let r = ui.label("Lens");
            egui::ComboBox::from_id_salt("lens")
                .selected_text(self.lens.map_or("auto", |l| l.name()))
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.lens, None, "auto (lowest median miss)");
                    for l in Lens::ALL {
                        ui.selectable_value(&mut self.lens, Some(l), l.name());
                    }
                })
                .response
                .labelled_by(r.id);
            ui.end_row();
            field(ui, "Latitude (deg, S negative)", &mut self.lat, "blank: measure it from the stars (camera pointed straight up)");
            field(ui, "Output size", &mut self.size, "W x H");
            field(ui, "Pair step (frames)", &mut self.step, "blank: up to 5, from the star motion");
            field(ui, "Top declination (deg)", &mut self.dec_top, "blank: top of the covered sky");
            field(ui, "Masks x,y,w,h", &mut self.masks, "regions to ignore, ';' between; blank: none");
            field(ui, "Frames", &mut self.frame_range, "first..last, e.g. 10..300; blank: all");
            field(ui, "Frame step", &mut self.frame_step, "use every Nth frame; blank: every frame");
            field(ui, "Work folder", &mut self.work_dir, "video frames are unpacked here; blank: system temp");
            field(ui, "Interval (s)", &mut self.interval, "seconds between frames; blank: turn from the fit");
            ui.label("Lens centre");
            ui.checkbox(&mut self.center_on_circle, "hold on the image circle");
            ui.end_row();
            ui.label("Footage");
            ui.checkbox(&mut self.mirrored, "mirrored (flip left to right)");
            ui.end_row();
            ui.label("Layouts");
            ui.checkbox(&mut self.dim_ground, "dim the ground (below the horizon)");
            ui.end_row();
            let r = ui.label("Photo: pole in view");
            egui::ComboBox::from_id_salt("pole")
                .selected_text(match self.pole {
                    None => "not known",
                    Some(false) => "north",
                    Some(true) => "south",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.pole, None, "not known");
                    ui.selectable_value(&mut self.pole, Some(false), "north");
                    ui.selectable_value(&mut self.pole, Some(true), "south");
                })
                .response
                .labelled_by(r.id);
            ui.end_row();
            field(ui, "Photo: field (deg)", &mut self.fov, "across the shorter side; blank: image circle = 180");
            field(ui, "Photo: centre x,y", &mut self.center, "blank: image circle or frame centre");
            let r = ui.label("Footage credit");
            ui.add(egui::TextEdit::multiline(&mut self.credit).desired_rows(2).desired_width(260.0)).labelled_by(r.id);
            ui.end_row();
            field(ui, "Export folder", &mut self.out, "blank: ask");
        });
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            let busy = self.busy;
            if ui.add_enabled(!busy, egui::Button::new(RichText::new("Run").strong())).clicked() {
                self.start(ui.ctx());
            }
            if ui.add_enabled(self.result.is_some() && !busy, egui::Button::new("Export")).clicked() {
                self.export();
            }
        });
        if let Some((m, f)) = &self.progress {
            ui.add(egui::ProgressBar::new(*f).text(m.as_str()).animate(true));
        }
        ui.separator();
        egui::ScrollArea::vertical().stick_to_bottom(true).show(ui, |ui| {
            ui.add(egui::TextEdit::multiline(&mut self.log.as_str()).font(egui::FontId::monospace(12.0)).desired_width(f32::INFINITY));
        });
    }

    fn hist(&self, ui: &mut egui::Ui) {
        let Some(a) = &self.result else { return };
        let tot: usize = a.resid_hist.iter().sum::<usize>().max(1);
        let bars: Vec<Bar> = a.resid_hist.iter().enumerate().map(|(i, &c)| Bar::new(i as f64 + 0.5, c as f64 / tot as f64).width(0.9)).collect();
        ui.label(format!("Residual of each pair ({}); values above 40 are in the last bin.", a.resid_unit));
        Plot::new("resid").x_axis_label(format!("residual ({})", a.resid_unit)).y_axis_label("share of pairs").legend(Legend::default()).show(ui, |p| {
            p.bar_chart(BarChart::new("residual", bars).color(BLUE));
        });
    }

    /// One of the three views: the still of the analysis, or the playback frame, with the overlay and the controls.
    fn view_tab(&mut self, ui: &mut egui::Ui, view: star_trails::playback::View) {
        use star_trails::playback::View;
        let ctx = ui.ctx().clone();
        if let Some(p) = &mut self.play {
            p.tick(&ctx, view);
        }
        let still = match view {
            View::Input => self.tex.input.clone(),
            View::Pano => self.tex.pano.clone(),
            View::Cel => self.tex.cel.clone(),
        };
        let multi = self.result.as_ref().is_some_and(|a| a.frame_paths.len() > 1);
        let ctrl = if multi { 64.0 } else { 0.0 };
        let max = egui::vec2(ui.available_width(), (ui.available_height() - ctrl).max(50.0));
        if view == View::Cel {
            ui.label(RichText::new("The same 10° rings as in the Ring spacing tab: uneven in the frame, even when laid out by angle from the pole.").color(GREY));
        }
        let tex = self.play.as_ref().and_then(|p| p.texture(view).cloned()).or(still);
        if let Some(t) = tex {
            let r = show_image(ui, &t, max);
            if let Some(p) = &self.play {
                p.overlay(ui, r, view, self.circles);
            }
            // the rings' angle from the pole, at the left of each straight line
            if let (View::Cel, Some(a), true) = (view, &self.result, self.circles) {
                let pa = ui.painter_at(r);
                for dd in a.sky.circle_decs() {
                    let fy = ((a.sky.dec_top - dd) / (a.sky.dec_top + 90.0)) as f32;
                    let pos = egui::pos2(r.left() + 4.0, r.top() + fy * r.height() - 2.0);
                    pa.text(pos, egui::Align2::LEFT_BOTTOM, format!("{:.0}°", dd + 90.0), egui::FontId::proportional(12.0), Color32::from_rgb(255, 184, 28));
                }
                // the 10° steps of the Ring spacing directions: equal segments here
                let mut rows: Vec<f32> = vec![1.0];
                rows.extend(a.sky.circle_decs().into_iter().map(|dd| ((a.sky.dec_top - dd) / (a.sky.dec_top + 90.0)) as f32));
                for k in 0..8 {
                    let fx = (((k as f64 * 45.0).to_radians() + std::f64::consts::PI) / std::f64::consts::TAU) as f32;
                    let x = r.left() + fx * r.width();
                    for (n, w2) in rows.windows(2).enumerate() {
                        let col = if n % 2 == 0 { Color32::from_rgb(110, 210, 230) } else { Color32::from_rgb(40, 110, 255) };
                        let (y0, y1) = (r.top() + w2[0] * r.height(), r.top() + w2[1] * r.height());
                        pa.line_segment([egui::pos2(x, y0), egui::pos2(x, y1)], egui::Stroke::new(2.0, col));
                        for y in [y0, y1] {
                            pa.line_segment([egui::pos2(x - 4.0, y), egui::pos2(x + 4.0, y)], egui::Stroke::new(1.5, col));
                        }
                    }
                }
            }
        }
        if let (Some(p), true) = (&mut self.play, multi) {
            ui.separator();
            p.controls(ui);
        }
    }

    fn results_tab(&mut self, ui: &mut egui::Ui) {
        let scroll = self.results_scroll.take();
        use star_trails::results::{sections, verdict, Block, Spans, Src, LEGEND};
        let Some(a) = &self.result else { return };
        let col = |s: Src| s.rgb().map_or(Color32::from_gray(225), |c| Color32::from_rgb(c[0], c[1], c[2]));
        let job = |sp: &Spans, mono: bool, size: f32| {
            let mut j = egui::text::LayoutJob::default();
            for (txt, s) in sp {
                let font = if mono { egui::FontId::monospace(size) } else { egui::FontId::proportional(size) };
                j.append(txt, 0.0, egui::TextFormat { font_id: font, color: col(*s), ..Default::default() });
            }
            j
        };
        let block = |ui: &mut egui::Ui, b: &Block, id: String| match b {
            Block::Rows(rows) => {
                egui::Grid::new(id).num_columns(2).spacing([18.0, 5.0]).show(ui, |ui| {
                    for (l, v) in rows {
                        ui.label(RichText::new(l).color(GREY));
                        ui.add(egui::Label::new(job(v, false, 15.0)).wrap());
                        ui.end_row();
                    }
                });
            }
            Block::Formula(lines) => {
                egui::Frame::new().fill(Color32::from_rgb(13, 14, 18)).stroke(egui::Stroke::new(1.0, Color32::from_gray(50))).corner_radius(6.0).inner_margin(10.0).show(ui, |ui| {
                    for l in lines {
                        ui.label(job(l, true, 14.0));
                    }
                });
            }
            Block::Sentence(sp) => {
                ui.add(egui::Label::new(job(sp, false, 15.0)).wrap());
            }
            Block::Table(head, rows, mark) => {
                egui::Grid::new(id).striped(true).spacing([16.0, 4.0]).show(ui, |ui| {
                    for h in head {
                        ui.label(RichText::new(h).color(GREY));
                    }
                    ui.end_row();
                    for (i, r) in rows.iter().enumerate() {
                        for c in r {
                            let mut rt = RichText::new(&c.0).color(col(c.1)).size(14.5);
                            if Some(i) == *mark {
                                rt = rt.strong();
                            }
                            ui.label(rt);
                        }
                        ui.end_row();
                    }
                });
            }
        };
        let mut area = egui::ScrollArea::vertical().auto_shrink([false, false]);
        if let Some(y) = scroll {
            area = area.vertical_scroll_offset(y);
        }
        area.show(ui, |ui| {
            let b = star_trails::results::badge(a);
            ui.label(RichText::new(b.0).strong().size(16.0).color(col(b.1)));
            if let Some((l, mirrored)) = star_trails::results::mirror_line(a) {
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new(l).color(Color32::from_rgb(255, 184, 28)));
                    if mirrored && !a.mirrored && ui.button("Flip and re-run").clicked() {
                        self.flip_request.set(true);
                    }
                });
            }
            ui.horizontal_wrapped(|ui| {
                for (l, s) in LEGEND {
                    ui.label(RichText::new("■").monospace().color(col(s)));
                    ui.label(RichText::new(l).color(Color32::from_gray(200)));
                    ui.add_space(10.0);
                }
                ui.label(RichText::new(" formula ").monospace().background_color(Color32::from_rgb(13, 14, 18)));
            });
            ui.separator();
            for (i, s) in sections(a).iter().enumerate() {
                ui.add_space(8.0);
                ui.label(RichText::new(format!("{}. {}", i + 1, s.title)).size(19.0).strong().color(Color32::WHITE));
                ui.add(egui::Label::new(RichText::new(&s.what).color(Color32::from_gray(170))).wrap());
                ui.add_space(4.0);
                for (k, b) in s.blocks.iter().enumerate() {
                    block(ui, b, format!("r{i}_{k}"));
                    ui.add_space(4.0);
                }
                if !s.details.is_empty() {
                    egui::CollapsingHeader::new(RichText::new("Details").color(GREY)).id_salt(("details", i)).show(ui, |ui| {
                        for (k, b) in s.details.iter().enumerate() {
                            block(ui, b, format!("d{i}_{k}"));
                            ui.add_space(4.0);
                        }
                    });
                }
                ui.separator();
            }
            ui.label(RichText::new("Verdict").size(19.0).strong().color(Color32::WHITE));
            ui.add(egui::Label::new(job(&verdict(a), false, 16.0)).wrap());
            ui.add_space(20.0);
        });
    }

    fn rings_tab(&self, ui: &mut egui::Ui) {
        let Some(a) = &self.result else { return };
        let Some(rs) = &a.rings else {
            ui.label("No ring spacing for this run.");
            return;
        };
        ui.label(RichText::new("Rings every 10° from the fitted pole: the same 10° on the sky everywhere. The numbers (cyan) are the pixel gaps between neighbouring rings along 8 directions. They change with the distance from the pole and around the same ring: that is the camera's projection, not the sky.").color(GREY));
        let avail = ui.available_size();
        let img_h = (avail.y * 0.62).max(120.0);
        if let Some(t) = &self.tex.rings {
            show_image(ui, t, egui::vec2(avail.x, img_h));
        }
        let pairs_line = match (rs.pairs_median_pct, rs.pairs_p90_pct) {
            (Some(m), Some(p)) => format!("Measured: the same two stars, the same distance on the sky; the pixel distance changes by {m:.1} % (median of the pairs) and up to {p:.1} % (90 % of the pairs) as they cross the frame."),
            _ => "Measured: too few long star tracks for the pair check.".to_string(),
        };
        ui.label(pairs_line);
        let ph = (ui.available_height() - 10.0).max(80.0);
        ui.columns(2, |cols| {
            Plot::new("ring_gaps").height(ph).x_axis_label("angle from the pole (deg)").y_axis_label("pixel gap per 10° step (px)").legend(Legend::default()).show(&mut cols[0], |p| {
                for (k, d) in rs.directions.iter().enumerate() {
                    let pts: Vec<[f64; 2]> = d.gaps.iter().map(|g| [g.0 + 5.0, g.1]).collect();
                    p.line(Line::new(format!("{:.0}°", d.hour_deg), pts).color(Color32::from_rgb((60 + 25 * k) as u8, (210 - 15 * k) as u8, 230)).width(1.8));
                }
                if let Some(mean) = {
                    let v: Vec<f64> = rs.directions.iter().flat_map(|d| d.gaps.iter().map(|g| g.1)).collect();
                    (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64)
                } {
                    let xs: Vec<f64> = rs.directions.iter().flat_map(|d| d.gaps.iter().map(|g| g.0)).collect();
                    let (lo, hi) = (xs.iter().cloned().fold(f64::INFINITY, f64::min), xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max) + 10.0);
                    p.line(Line::new("equal on the sky", vec![[lo, mean], [hi, mean]]).color(Color32::from_gray(160)).style(egui_plot::LineStyle::dashed_loose()));
                }
            });
            Plot::new("ring_pairs").height(ph).x_axis_label("frame").y_axis_label("pixel distance / its median").legend(Legend::default()).show(&mut cols[1], |p| {
                for (k, pr) in rs.pairs.iter().enumerate() {
                    let pts: Vec<[f64; 2]> = pr.series.iter().map(|s| [s.0 as f64, s.1]).collect();
                    p.line(Line::new(format!("pair {} ({:.0}° apart)", k + 1, pr.sep_deg), pts).width(1.5));
                }
            });
        });
    }

    fn lens_tab(&self, ui: &mut egui::Ui) {
        let Some(a) = &self.result else { return };
        if a.lenses.len() < 2 {
            ui.label("The lens comparison runs for fisheye footage and fisheye photos with the lens set to auto.");
            return;
        }
        ui.add(egui::Label::new(RichText::new(a.lens_lines().join("\n")).monospace().size(12.5)).wrap_mode(egui::TextWrapMode::Extend));
        ui.separator();
        let cols = [BLUE, GOLD, RED, Color32::from_rgb(0x5a, 0xa8, 0x70)];
        Plot::new("lens").x_axis_label("ring from the centre (1/16 of the image-circle radius)").y_axis_label(format!("median miss ({})", a.miss_unit)).legend(Legend::default()).show(ui, |p| {
            for (r, c) in a.lenses.iter().zip(cols) {
                let pts: Vec<[f64; 2]> = r.by_radius.iter().enumerate().filter_map(|(i, v)| v.map(|v| [i as f64 + 1.0, v])).collect();
                p.line(Line::new(r.model.name(), pts.clone()).color(c).width(2.0));
                p.points(Points::new(r.model.name(), pts).color(c).radius(3.0));
            }
        });
    }

    fn gap_tab(&self, ui: &mut egui::Ui) {
        let Some(a) = &self.result else { return };
        let Some(g) = &a.gaps else {
            ui.label("The rotation test runs for video input.");
            return;
        };
        ui.add(egui::Label::new(RichText::new(a.gap_lines().join("\n")).monospace().size(12.5)).wrap_mode(egui::TextWrapMode::Extend));
        ui.separator();
        Plot::new("gaps").x_axis_label("frame gap").y_axis_label("median miss (px)").legend(Legend::default()).show(ui, |p| {
            for (name, v, c) in [("footage", &g.real, GOLD), ("fixed sky", &g.fixed, BLUE), ("drift 0.25", &g.drift, RED)] {
                let pts: Vec<[f64; 2]> = g.gaps.iter().zip(v).filter_map(|(x, r)| r.as_ref().map(|r| [*x as f64, r.median_px])).collect();
                p.line(Line::new(name, pts.clone()).color(c).width(2.0));
                p.points(Points::new(name, pts).color(c).radius(4.0));
            }
        });
    }

    fn mount_tab(&mut self, ui: &mut egui::Ui) {
        if let Some(m) = &mut self.mount {
            m.ui(ui);
            return;
        }
        if self.mount_busy {
            ui.label("Turning the frames back...");
            return;
        }
        ui.label("A fixed camera and an equatorial mount record the same sky, one rotation per frame about the celestial pole apart. \
                  The software mount turns every frame back about the fitted pole by the fitted turn per frame, so the stars hold still and the ground turns.");
        let ok = self.result.as_ref().is_some_and(|a| a.track.is_some());
        if !ok {
            ui.label("It needs a fitted clip (a folder of frames or a video).");
            return;
        }
        if ui.button(RichText::new("Turn the frames back (software mount)").strong()).clicked() {
            let (Some(a), Some(tx)) = (self.result.clone(), self.tx.clone()) else { return };
            self.mount_busy = true;
            let ctx = ui.ctx().clone();
            std::thread::spawn(move || {
                let r = star_trails::mount::software_mount(&a, &|m, f| {
                    let _ = tx.send(Msg::Progress(m.to_string(), f));
                    ctx.request_repaint();
                });
                let _ = tx.send(match r {
                    Ok(s) => Msg::Mount(crate::mount_ui::Source::Soft(Arc::new(s))),
                    Err(e) => Msg::Err(e),
                });
                ctx.request_repaint();
            });
        }
    }

    fn slopes(&self, ui: &mut egui::Ui) {
        let Some(a) = &self.result else { return };
        let s = &a.slope;
        ui.label(format!(
            "Slope of the trails in the declination layout (degrees of declination per degree of hour angle). Medians: real {:.4}, fixed sky {:.4}, drift {:.2} sky {:.4}.",
            s.real.median, s.fixed.median, s.drift_rate, s.drift.median
        ));
        let series = [("real trails", GOLD, &s.real.hist, 0.0), ("fixed sky", BLUE, &s.fixed.hist, 1.0), ("drift 0.25", RED, &s.drift.hist, 2.0)];
        Plot::new("slopes").x_axis_label("slope").y_axis_label("share of pixels").legend(Legend::default()).show(ui, |p| {
            for (name, col, h, k) in series {
                let tot: usize = h.iter().sum::<usize>().max(1);
                let bars: Vec<Bar> = h.iter().enumerate().map(|(i, &c)| Bar::new(i as f64 * 0.02 + 0.0035 + k * 0.0065, c as f64 / tot as f64).width(0.0062)).collect();
                p.bar_chart(BarChart::new(name, bars).color(col));
            }
        });
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        // "Flip and re-run" from the mirror check line: set mirrored and run again
        if self.flip_request.take() && !self.busy {
            self.mirrored = true;
            self.start(&ctx);
        }
        self.poll(&ctx);
        if let Some(rx) = &self.picker {
            match rx.try_recv() {
                Ok((_, p)) => {
                    self.input = p.display().to_string();
                    self.picker = None;
                }
                Err(std::sync::mpsc::TryRecvError::Disconnected) => self.picker = None,
                Err(_) => ctx.request_repaint_after(std::time::Duration::from_millis(100)),
            }
        }
        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().map(|f| f.path().to_path_buf()).collect());
        if let Some(p) = dropped.first() {
            self.input = p.display().to_string();
        }
        egui::Panel::left("controls").resizable(true).default_size(430.0).show(ui, |ui| {
            ui.add_space(6.0);
            self.controls(ui);
        });
        egui::CentralPanel::default_margins().show(ui, |ui| {
            ui.horizontal(|ui| {
                for (t, l) in TABS {
                    ui.selectable_value(&mut self.tab, t, l);
                }
                if matches!(self.tab, Tab::Input | Tab::Stack | Tab::Pano | Tab::Cel) {
                    ui.separator();
                    ui.checkbox(&mut self.circles, "circles of fixed declination");
                }
            });
            ui.separator();
            if self.result.is_none() {
                ui.centered_and_justified(|ui| {
                    ui.label(RichText::new(if self.busy { "Working..." } else { "Drop a folder of frames, an image or a video here, then press Run." }).size(18.0).color(GREY));
                });
                return;
            }
            match self.tab {
                Tab::Input => self.view_tab(ui, star_trails::playback::View::Input),
                Tab::Pano => self.view_tab(ui, star_trails::playback::View::Pano),
                Tab::Cel => self.view_tab(ui, star_trails::playback::View::Cel),
                Tab::Stack => {
                    if let Some(x) = self.tex.stack.clone() {
                        ui.label(RichText::new("Per-pixel maximum of each used frame minus its local mean: the trails, built here from the footage.").color(GREY));
                        let r = show_image(ui, &x, ui.available_size());
                        if let Some(p) = &self.play {
                            p.overlay(ui, r, star_trails::playback::View::Input, self.circles);
                        }
                    } else {
                        ui.label("A stack is built for video input.");
                    }
                }
                Tab::Resid => self.hist(ui),
                Tab::Lens => self.lens_tab(ui),
                Tab::Gaps => self.gap_tab(ui),
                Tab::Slopes => self.slopes(ui),
                Tab::Results => self.results_tab(ui),
                Tab::Mount => self.mount_tab(ui),
                Tab::Rings => self.rings_tab(ui),
                Tab::Sphere => {
                    if let Some(a) = &self.result {
                        self.sphere.ui(ui, a, self.play.as_mut());
                    }
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Offscreen screenshots of three tabs (wgpu, no window):
    /// STAR_TRAILS_INPUT=<frames> STAR_TRAILS_SHOTS=<dir> [STAR_TRAILS_LAT=deg STAR_TRAILS_DEC_TOP=deg STAR_TRAILS_PPP=2] cargo test --release screenshots -- --ignored
    #[test]
    #[ignore]
    fn screenshots() {
        let input = std::env::var("STAR_TRAILS_INPUT").expect("set STAR_TRAILS_INPUT");
        let dir = PathBuf::from(std::env::var("STAR_TRAILS_SHOTS").expect("set STAR_TRAILS_SHOTS"));
        std::fs::create_dir_all(&dir).unwrap();
        let ppp: f32 = std::env::var("STAR_TRAILS_PPP").ok().and_then(|v| v.parse().ok()).unwrap_or(1.0);
        let mut h = egui_kittest::Harness::builder().with_size(egui::vec2(1500.0, 900.0)).with_pixels_per_point(ppp).wgpu().build_eframe(|cc| {
            cc.egui_ctx.set_theme(egui::Theme::Dark);
            App {
                input,
                lat: std::env::var("STAR_TRAILS_LAT").unwrap_or_default(),
                dec_top: std::env::var("STAR_TRAILS_DEC_TOP").unwrap_or_default(),
                size: "1600x800".into(),
                credit: std::env::var("STAR_TRAILS_CREDIT").unwrap_or_default(),
                frame_range: std::env::var("STAR_TRAILS_FRAMES").unwrap_or_default(),
                frame_step: std::env::var("STAR_TRAILS_FRAME_STEP").unwrap_or_default(),
                work_dir: std::env::var("STAR_TRAILS_WORK_DIR").unwrap_or_default(),
                ..App::default()
            }
        });
        h.step();
        let ctx = h.ctx.clone();
        h.state_mut().start(&ctx);
        while h.state().busy {
            std::thread::sleep(std::time::Duration::from_millis(200));
            h.step();
        }
        assert!(h.state().result.is_some(), "{}", h.state().log);
        h.state_mut().results_scroll = std::env::var("STAR_TRAILS_RESULTS_SCROLL").ok().and_then(|v| v.parse().ok()).or(Some(560.0));
        for (tab, name) in [
            (Tab::Input, "gui_input_circles.png"),
            (Tab::Rings, "gui_ring_spacing.png"),
            (Tab::Pano, "gui_360_frame.png"),
            (Tab::Cel, "gui_declination_layout.png"),
            (Tab::Resid, "gui_residuals.png"),
            (Tab::Gaps, "gui_rotation_test.png"),
            (Tab::Slopes, "gui_slope_histograms.png"),
            (Tab::Lens, "gui_lens_models.png"),
            (Tab::Results, "gui_results.png"),
        ] {
            h.state_mut().tab = tab;
            h.step();
            h.step();
            h.step();
            h.render().unwrap().save(dir.join(name)).unwrap();
        }
        if h.state().tex.stack.is_some() {
            h.state_mut().tab = Tab::Stack;
            h.step();
            h.step();
            h.render().unwrap().save(dir.join("gui_stack.png")).unwrap();
        }
        // software mount: turned back here, the result shown in its tab
        if std::env::var("STAR_TRAILS_SHOT_MOUNT").is_ok() {
            let a = h.state().result.clone().unwrap();
            if let Ok(sm) = star_trails::mount::software_mount(&a, &|_, _| {}) {
                let ctx = h.ctx.clone();
                let s = h.state_mut();
                s.mount = Some(crate::mount_ui::MountView::new(crate::mount_ui::Source::Soft(Arc::new(sm)), &ctx));
                s.tab = Tab::Mount;
                // the frames load on a worker thread
                for _ in 0..150 {
                    h.step();
                    std::thread::sleep(std::time::Duration::from_millis(20));
                }
                h.render().unwrap().save(dir.join("gui_software_mount.png")).unwrap();
            }
        }
        for (outside, name) in [(false, "gui_sky_sphere.png"), (true, "gui_sky_sphere_outside.png")] {
            {
                let s = h.state_mut();
                s.tab = Tab::Sphere;
                s.sphere.look.outside = outside;
                s.sphere.look.az = std::env::var("STAR_TRAILS_SPHERE_AZ").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(150.0).to_radians();
                s.sphere.look.alt = 35f64.to_radians();
                s.sphere.look.fov = if outside { 55f64.to_radians() } else { 100f64.to_radians() };
            }
            h.step();
            h.step();
            h.step();
            h.render().unwrap().save(dir.join(name)).unwrap();
        }
        // playback stills: a raw frame with the heads, then the trails building up in the declination layout
        for (tab, trails, name) in [(Tab::Input, false, "gui_playback.png"), (Tab::Cel, true, "gui_playback_trails.png")] {
            let view = if tab == Tab::Input { star_trails::playback::View::Input } else { star_trails::playback::View::Cel };
            {
                let s = h.state_mut();
                s.tab = tab;
                let p = s.play.as_mut().unwrap();
                p.active = true;
                p.trails = trails;
                p.to_middle();
            }
            for _ in 0..600 {
                h.step();
                if h.state().play.as_ref().unwrap().shown(view) {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(100));
            }
            h.step();
            h.render().unwrap().save(dir.join(name)).unwrap();
        }
    }
}

/// Settings kept between sessions: a small JSON file in the user's config folder.
fn settings_path() -> Option<PathBuf> {
    let base = std::env::var_os("XDG_CONFIG_HOME").map(PathBuf::from).or_else(|| std::env::var_os("APPDATA").map(PathBuf::from)).or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".config")))?;
    Some(base.join("star-trails").join("settings.json"))
}

fn settings_load(key: &str) -> Option<String> {
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(settings_path()?).ok()?).ok()?;
    j[key].as_str().map(|s| s.to_string())
}

fn settings_save(key: &str, value: &str) {
    let Some(p) = settings_path() else { return };
    let mut j: serde_json::Value = std::fs::read_to_string(&p).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(serde_json::json!({}));
    j[key] = serde_json::Value::String(value.to_string());
    if let Some(d) = p.parent() {
        let _ = std::fs::create_dir_all(d);
    }
    let _ = std::fs::write(&p, serde_json::to_string_pretty(&j).unwrap_or_default());
}
