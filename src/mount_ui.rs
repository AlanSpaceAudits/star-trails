//! The "Software mount" tab: the frames as filmed next to the converted frames (fixed camera turned back about
//! the pole, or tracked footage with the camera rotation undone), with playback, the numbers and the two stacks.

use eframe::egui::{self, Color32, ColorImage, RichText, TextureHandle, TextureOptions};
use star_trails::mount::{FromMount, MountFit, SoftMount, Turned};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::time::Instant;

/// What the tab shows and what Export writes.
#[derive(Clone)]
pub enum Source {
    Soft(Arc<SoftMount>),
    Fixed(Arc<MountFit>, Arc<image::RgbImage>),
}

impl Source {
    pub fn from_mount(f: &FromMount) -> Source {
        Source::Fixed(Arc::new(f.fit.clone()), Arc::new(f.stack.clone()))
    }
    fn turned(&self) -> Option<Turned> {
        match self {
            Source::Soft(s) => Some(s.turned.clone()),
            Source::Fixed(f, _) => f.turned.clone(),
        }
    }
    pub fn lines(&self) -> Vec<String> {
        match self {
            Source::Soft(s) => s.lines(),
            Source::Fixed(f, _) => f.lines(),
        }
    }
    /// Stacks, numbers and videos into `dir`.
    pub fn write(&self, dir: &Path, stem: &str) -> Result<Vec<PathBuf>, String> {
        let q = |_: &str, _: f32| {};
        match self {
            Source::Soft(s) => s.write(dir, stem, true, &q),
            Source::Fixed(f, st) => {
                std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
                let p = dir.join(format!("{stem}_fixed_view_trails.png"));
                st.save(&p).map_err(|e| e.to_string())?;
                let j = dir.join(format!("{stem}_mount_conversion.json"));
                std::fs::write(&j, serde_json::to_string_pretty(f.as_ref()).unwrap()).map_err(|e| e.to_string())?;
                let mut out = vec![p, j];
                if let Some(t) = &f.turned {
                    let (a, b) = (dir.join(format!("{stem}_fixed_view.mp4")), dir.join(format!("{stem}_mount_to_fixed_side_by_side.mp4")));
                    t.write_videos(&a, &b, 25.0, &q)?;
                    out.extend([a, b]);
                }
                Ok(out)
            }
        }
    }
}

fn to_color(im: &image::RgbImage) -> ColorImage {
    ColorImage::from_rgb([im.width() as usize, im.height() as usize], im.as_raw())
}

pub struct MountView {
    pub source: Source,
    turned: Option<Turned>,
    list: Vec<usize>,
    pos: usize,
    playing: bool,
    fps: f32,
    show_stacks: bool,
    stacks: Option<(TextureHandle, TextureHandle)>,
    tx: Option<Sender<usize>>,
    rx: Option<Receiver<(usize, ColorImage)>>,
    tex: Option<(usize, TextureHandle)>,
    asked: Option<usize>,
    last: Instant,
}

impl MountView {
    pub fn new(source: Source, ctx: &egui::Context) -> MountView {
        let turned = source.turned();
        let list = turned.as_ref().map_or(vec![], |t| t.list());
        let (mut tx, mut rx) = (None, None);
        if let Some(t) = turned.clone() {
            let (qtx, qrx) = channel::<usize>();
            let (otx, orx) = channel();
            let c = ctx.clone();
            std::thread::spawn(move || {
                let (dw, dh) = t.size(900);
                let rays = t.rays(dw, dh);
                while let Ok(mut i) = qrx.recv() {
                    while let Ok(n) = qrx.try_recv() {
                        i = n;
                    }
                    if let Ok(im) = t.pair(&rays, dw, dh, i) {
                        let _ = otx.send((i, to_color(&im)));
                        c.request_repaint();
                    }
                }
            });
            (tx, rx) = (Some(qtx), Some(orx));
        }
        let stacks = match &source {
            Source::Soft(s) => Some((
                ctx.load_texture("mount_fixed_stack", to_color(&s.stack_fixed), TextureOptions::LINEAR),
                ctx.load_texture("mount_stack", to_color(&s.stack_mount), TextureOptions::LINEAR),
            )),
            Source::Fixed(_, st) => {
                let t = ctx.load_texture("fixed_view_stack", to_color(st), TextureOptions::LINEAR);
                Some((t.clone(), t))
            }
        };
        let pos = list.len() / 2;
        MountView { source, turned, list, pos, playing: false, fps: 10.0, show_stacks: false, stacks, tx, rx, tex: None, asked: None, last: Instant::now() }
    }

    pub fn ui(&mut self, ui: &mut egui::Ui) {
        if let Some(rx) = &self.rx {
            while let Ok((i, img)) = rx.try_recv() {
                self.tex = Some((i, ui.ctx().load_texture("mount_play", img, TextureOptions::LINEAR)));
            }
        }
        for l in self.source.lines() {
            ui.label(RichText::new(l).monospace().size(12.5));
        }
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.show_stacks, false, "playback");
            ui.selectable_value(&mut self.show_stacks, true, "stacks");
            if !self.show_stacks && !self.list.is_empty() {
                ui.separator();
                if ui.button(if self.playing { "Pause" } else { "Play" }).clicked() {
                    self.playing = !self.playing;
                    self.last = Instant::now();
                }
                let n = self.list.len();
                ui.add(egui::Slider::new(&mut self.pos, 0..=n - 1).show_value(false));
                ui.label(RichText::new(format!("frame {} of {}", self.pos + 1, n)).monospace());
                ui.label("fps");
                ui.add(egui::DragValue::new(&mut self.fps).range(1.0..=60.0).speed(0.5));
            }
        });
        let (l, r) = match self.turned.as_ref() {
            Some(t) => (t.left, t.right),
            None => ("", ""),
        };
        if self.show_stacks {
            if let Some((a, b)) = &self.stacks {
                let (la, lb) = match &self.source {
                    Source::Soft(_) => ("stack, fixed camera (trails)", "stack, turned back (points)"),
                    Source::Fixed(..) => ("trails of the fixed view", ""),
                };
                ui.label(RichText::new(format!("{la}   |   {lb}")).color(Color32::from_gray(160)));
                let w = ui.available_width() / 2.0 - 4.0;
                let h = ui.available_height().max(50.0);
                ui.horizontal(|ui| {
                    for (t, show) in [(a, true), (b, !matches!(self.source, Source::Fixed(..)))] {
                        if show {
                            let [tw, th] = t.size();
                            let s = (w / tw as f32).min(h / th as f32);
                            ui.image((t.id(), egui::vec2(tw as f32 * s, th as f32 * s)));
                        }
                    }
                });
            }
            return;
        }
        ui.label(RichText::new(format!("{l}   |   {r}")).color(Color32::from_gray(160)));
        let ctx = ui.ctx().clone();
        if self.playing && !self.list.is_empty() && self.tex.as_ref().is_some_and(|t| t.0 == self.list[self.pos]) {
            let dt = 1.0 / self.fps.max(0.5);
            if self.last.elapsed().as_secs_f32() >= dt {
                self.pos = (self.pos + 1) % self.list.len();
                self.last = Instant::now();
            }
            ctx.request_repaint_after(std::time::Duration::from_millis(15));
        }
        if let (Some(tx), Some(&i)) = (&self.tx, self.list.get(self.pos)) {
            if self.asked != Some(i) {
                self.asked = Some(i);
                let _ = tx.send(i);
            }
        }
        if let Some((_, t)) = &self.tex {
            let [tw, th] = t.size();
            let max = ui.available_size();
            let s = (max.x / tw as f32).min(max.y / th as f32).max(0.01);
            ui.image((t.id(), egui::vec2(tw as f32 * s, th as f32 * s)));
        }
    }
}
