//! Playback in the window: a worker thread lays each frame out in the chosen view (inverse maps made once per view,
//! frames read from disk, a few cached ahead); the circles and the star heads are drawn on top by the painter.

use eframe::egui::{self, Color32, ColorImage, RichText, TextureHandle, TextureOptions};
use star_trails::imgproc::percentile;
use star_trails::playback::{Player, View, ViewMap};
use star_trails::track::highpass;
use std::collections::HashMap;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::time::Instant;

/// Longest side of a displayed frame.
pub const DISPLAY_PX: usize = 2048;
const AMBER: Color32 = Color32::from_rgb(255, 184, 28);
const HEAD: Color32 = Color32::from_rgb(0x6e, 0xd2, 0xe6);

struct Req {
    view: View,
    pos: usize,
    trails: bool,
    list: Arc<Vec<usize>>,
    ahead: usize,
}

struct Out {
    view: View,
    pos: usize,
    trails: bool,
    img: ColorImage,
}

fn to_color(im: &image::RgbImage) -> ColorImage {
    ColorImage::from_rgb([im.width() as usize, im.height() as usize], im.as_raw())
}

/// Running trail stack in display space: maximum of the high-pass of each frame up to `upto` (position in the list).
struct Trail {
    view: View,
    list: Arc<Vec<usize>>,
    upto: usize,
    buf: Vec<u8>,
}

fn worker(p: Player, rx: Receiver<Req>, tx: Sender<Out>, ctx: egui::Context) {
    let mut maps: HashMap<View, Arc<ViewMap>> = HashMap::new();
    let mut cache: HashMap<(View, usize), image::RgbImage> = HashMap::new();
    let mut trail: Option<Trail> = None;
    while let Ok(mut r) = rx.recv() {
        while let Ok(n) = rx.try_recv() {
            r = n;
        }
        let m = maps
            .entry(r.view)
            .or_insert_with(|| {
                let (w, h) = p.size(r.view, DISPLAY_PX);
                Arc::new(p.map(r.view, w, h))
            })
            .clone();
        let Some(&idx) = r.list.get(r.pos) else { continue };
        let frame = |i: usize, cache: &mut HashMap<(View, usize), image::RgbImage>| -> Option<image::RgbImage> {
            if let Some(im) = cache.get(&(r.view, i)) {
                return Some(im.clone());
            }
            p.render(&m, i).ok()
        };
        let img = if r.trails {
            let fresh = !matches!(&trail, Some(t) if t.view == r.view && Arc::ptr_eq(&t.list, &r.list) && t.upto <= r.pos);
            if fresh {
                trail = Some(Trail { view: r.view, list: r.list.clone(), upto: 0, buf: vec![0; m.w * m.h] });
            }
            let t = trail.as_mut().unwrap();
            let start = if fresh { 0 } else { t.upto + 1 };
            let rad = ((6.0 * m.w.max(m.h) as f64 / 1024.0).round() as usize).max(2);
            let todo: Vec<usize> = r.list[start.min(r.pos + 1)..=r.pos].to_vec();
            for chunk in todo.chunks(8) {
                use rayon::prelude::*;
                let hps: Vec<Vec<u8>> = chunk
                    .par_iter()
                    .filter_map(|&i| p.render(&m, i).ok())
                    .map(|im| {
                        let g: Vec<u8> = im.as_raw().chunks(3).map(|c| ((c[0] as u32 * 77 + c[1] as u32 * 150 + c[2] as u32 * 29) >> 8) as u8).collect();
                        highpass(&g, m.w, m.h, rad)
                    })
                    .collect();
                for hp in hps {
                    t.buf.iter_mut().zip(&hp).for_each(|(b, v)| *b = (*b).max(*v));
                }
            }
            t.upto = r.pos;
            let nz: Vec<f64> = t.buf.iter().filter(|&&v| v > 0).map(|&v| v as f64).collect();
            let gain = 255.0 / percentile(&nz, 99.9).max(8.0);
            let px: Vec<u8> = t.buf.iter().flat_map(|&v| {
                let g = (v as f64 * gain).min(255.0) as u8;
                [g, g, g]
            }).collect();
            image::RgbImage::from_raw(m.w as u32, m.h as u32, px)
        } else {
            frame(idx, &mut cache)
        };
        if let Some(img) = img {
            let _ = tx.send(Out { view: r.view, pos: r.pos, trails: r.trails, img: to_color(&img) });
            ctx.request_repaint();
        }
        // frames ahead, while no newer request waits
        if !r.trails && r.ahead > 0 {
            cache.retain(|(v, i), _| *v == r.view && r.list[r.pos..].iter().take(r.ahead + 2).any(|x| x == i));
            let next: Vec<usize> = r.list.iter().skip(r.pos + 1).take(r.ahead).copied().filter(|i| !cache.contains_key(&(r.view, *i))).collect();
            use rayon::prelude::*;
            let got: Vec<(usize, image::RgbImage)> = next.par_iter().filter_map(|&i| p.render(&m, i).ok().map(|im| (i, im))).collect();
            for (i, im) in got {
                cache.insert((r.view, i), im);
            }
        }
    }
}

pub struct Play {
    pub player: Player,
    tx: Sender<Req>,
    rx: Receiver<Out>,
    /// Playback has been started or scrubbed; until then the still images of the analysis are shown.
    pub active: bool,
    pub playing: bool,
    pub pos: usize,
    pub all: bool,
    pub fps: f32,
    pub looping: bool,
    pub trails: bool,
    pub heads: bool,
    list: Arc<Vec<usize>>,
    last_step: Instant,
    tex: Option<(View, usize, bool, TextureHandle)>,
    /// The pixels of the last frame received (view, playhead, trails), for the sky sphere.
    pub last: Option<(View, usize, bool, Arc<ColorImage>)>,
    /// Frame the playback started on: the reference of the software mount on the sky sphere.
    pub ref_frame: usize,
    asked: Option<(View, usize, bool)>,
    circles: HashMap<View, Vec<Vec<Option<(f32, f32)>>>>,
}

impl Play {
    pub fn new(player: Player, view_frame: usize, ctx: &egui::Context) -> Play {
        let (tx, wrx) = channel();
        let (wtx, rx) = channel();
        let (p2, c2) = (player.clone(), ctx.clone());
        std::thread::spawn(move || worker(p2, wrx, wtx, c2));
        let list = Arc::new(player.list(false));
        let pos = list.iter().position(|&i| i == view_frame).unwrap_or(list.len() / 2);
        let circles = [View::Input, View::Pano, View::Cel].into_iter().map(|v| (v, player.circles(v))).collect();
        Play {
            player,
            tx,
            rx,
            active: false,
            playing: false,
            pos,
            all: false,
            fps: 10.0,
            looping: true,
            trails: false,
            heads: true,
            list,
            last_step: Instant::now(),
            tex: None,
            last: None,
            ref_frame: view_frame,
            asked: None,
            circles,
        }
    }

    fn ask(&mut self, view: View) {
        let key = (view, self.pos, self.trails);
        if self.asked == Some(key) {
            return;
        }
        self.asked = Some(key);
        let _ = self.tx.send(Req { view, pos: self.pos, trails: self.trails, list: self.list.clone(), ahead: if self.playing { 6 } else { 0 } });
    }

    /// Receives frames and moves the playhead.
    pub fn tick(&mut self, ctx: &egui::Context, view: View) {
        while let Ok(o) = self.rx.try_recv() {
            let img = Arc::new(o.img);
            let tex = ctx.load_texture("play", (*img).clone(), TextureOptions::LINEAR);
            self.last = Some((o.view, o.pos, o.trails, img));
            self.tex = Some((o.view, o.pos, o.trails, tex));
        }
        if !self.active {
            return;
        }
        if self.playing && self.shown(view) {
            let dt = 1.0 / self.fps.max(0.5);
            let el = self.last_step.elapsed().as_secs_f32();
            if el >= dt {
                if self.pos + 1 < self.list.len() {
                    self.pos += 1;
                } else if self.looping {
                    self.pos = 0;
                } else {
                    self.playing = false;
                }
                self.last_step = Instant::now();
            } else {
                ctx.request_repaint_after(std::time::Duration::from_secs_f32(dt - el));
            }
        }
        self.ask(view);
        if self.playing {
            ctx.request_repaint_after(std::time::Duration::from_millis(15));
        }
    }

    /// Moves the playhead to the middle of the list.
    #[cfg(test)]
    pub fn to_middle(&mut self) {
        self.pos = self.list.len() / 2;
    }

    /// Frame index at the playhead.
    pub fn frame(&self) -> usize {
        self.list.get(self.pos).copied().unwrap_or(0)
    }

    /// True when the frame at the playhead is on screen for this view.
    pub fn shown(&self, view: View) -> bool {
        matches!(&self.tex, Some((v, p, t, _)) if *v == view && *p == self.pos && *t == self.trails)
    }

    /// The current frame texture of a view, when playback is on and it has arrived.
    pub fn texture(&self, view: View) -> Option<&TextureHandle> {
        if !self.active {
            return None;
        }
        self.tex.as_ref().filter(|t| t.0 == view).map(|t| &t.3)
    }

    /// Circles (and the heads of the current frame) drawn over the image rectangle.
    pub fn overlay(&self, ui: &egui::Ui, rect: egui::Rect, view: View, circles: bool) {
        let p = ui.painter_at(rect);
        let at = |x: f32, y: f32| egui::pos2(rect.left() + x * rect.width(), rect.top() + y * rect.height());
        if circles {
            for l in &self.circles[&view] {
                let mut seg: Vec<egui::Pos2> = vec![];
                let mut last: Option<(f32, f32)> = None;
                for q in l {
                    match q {
                        Some(q) if last.is_none_or(|a| (a.0 - q.0).abs() < 0.5) => seg.push(at(q.0, q.1)),
                        _ => {
                            if seg.len() > 1 {
                                p.add(egui::Shape::line(std::mem::take(&mut seg), egui::Stroke::new(1.6, AMBER)));
                            }
                            seg.clear();
                            if let Some(q) = q {
                                seg.push(at(q.0, q.1));
                            }
                        }
                    }
                    last = *q;
                }
                if seg.len() > 1 {
                    p.add(egui::Shape::line(seg, egui::Stroke::new(1.6, AMBER)));
                }
            }
        }
        if self.active && self.heads && !self.trails {
            if let Some(&idx) = self.list.get(self.pos) {
                for (x, y) in self.player.heads_at(view, idx) {
                    p.circle_stroke(at(x, y), 4.0, egui::Stroke::new(1.2, HEAD));
                }
            }
        }
    }

    /// Controls under the image.
    pub fn controls(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            let lbl = if self.playing { "Pause" } else { "Play" };
            if ui.button(lbl).clicked() {
                self.active = true;
                self.playing = !self.playing;
                self.last_step = Instant::now();
            }
            let n = self.list.len().max(1);
            let mut pos = self.pos;
            let r = ui.add(egui::Slider::new(&mut pos, 0..=n - 1).show_value(false));
            if r.changed() {
                self.active = true;
                self.pos = pos;
            }
            let idx = self.list.get(self.pos).copied().unwrap_or(0);
            let name = self.player.frames.get(idx).and_then(|f| f.file_name()).and_then(|f| f.to_str()).unwrap_or("");
            ui.label(RichText::new(format!(
                "frame {} of {} ({name}{})",
                self.pos + 1,
                n,
                if self.player.used[idx] { "" } else { ", not used" }
            ))
            .monospace());
            ui.separator();
            ui.label("fps");
            ui.add(egui::DragValue::new(&mut self.fps).range(1.0..=60.0).speed(0.5));
            for x in [5.0, 10.0, 25.0, 50.0] {
                if ui.selectable_label(self.fps == x, format!("{x}")).clicked() {
                    self.fps = x;
                }
            }
            ui.checkbox(&mut self.looping, "loop");
            if ui.checkbox(&mut self.trails, "trails").changed() {
                self.active = true;
            }
            ui.checkbox(&mut self.heads, "star heads");
            if ui.checkbox(&mut self.all, "all frames").changed() {
                let cur = self.list.get(self.pos).copied().unwrap_or(0);
                self.list = Arc::new(self.player.list(self.all));
                self.pos = self.list.iter().position(|&i| i >= cur).unwrap_or(0);
                self.asked = None;
            }
            if self.active && ui.button("show the still").clicked() {
                self.active = false;
                self.playing = false;
            }
        });
    }
}
