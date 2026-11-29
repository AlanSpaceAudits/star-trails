//! The "Sky sphere" tab: the footage painted on a sphere about the observer, seen from inside (drag to look around,
//! scroll to zoom) or from outside, with the axis, the circles of fixed declination, the equator and the horizon.

use crate::play_ui::{Play, DISPLAY_PX};
use eframe::egui::{self, Color32, ColorImage, RichText, TextureHandle, TextureOptions};
use star_trails::pipeline::{scale_cam, Analysis};
use star_trails::playback::View;
use star_trails::sphere::{self, Kind, Look, Scene};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Source {
    /// The trail stack of the analysis.
    Stack,
    /// The frame at the playhead (or the running trails), from the playback.
    Playback,
}

pub struct SphereTab {
    pub look: Look,
    pub source: Source,
    pub overlay: bool,
    pub mount: bool,
    tex: Option<TextureHandle>,
    key: Option<String>,
}

impl Default for SphereTab {
    fn default() -> SphereTab {
        SphereTab { look: Look::default(), source: Source::Stack, overlay: true, mount: false, tex: None, key: None }
    }
}

const GREY: Color32 = Color32::from_gray(150);

impl SphereTab {
    fn max_fov(&self) -> f64 {
        if self.look.dome && !self.look.outside { 360f64.to_radians() } else { 150f64.to_radians() }
    }

    pub fn ui(&mut self, ui: &mut egui::Ui, a: &Analysis, play: Option<&mut Play>) {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.look.outside, false, "inside (observer at the centre)");
            ui.selectable_value(&mut self.look.outside, true, "outside");
            ui.add_enabled_ui(!self.look.outside, |ui| {
                ui.selectable_value(&mut self.look.dome, true, "dome").on_hover_text("equidistant fisheye about the look direction: the footage and the circles bend with the sphere, field up to 360°");
                ui.selectable_value(&mut self.look.dome, false, "camera view").on_hover_text("pinhole camera: straight lines stay straight, field below 180°");
            });
            ui.separator();
            ui.selectable_value(&mut self.source, Source::Stack, "stacked trails");
            ui.selectable_value(&mut self.source, Source::Playback, "playback");
            ui.separator();
            ui.checkbox(&mut self.overlay, "axis, declination circles, equator, horizon");
            ui.add_enabled_ui(self.source == Source::Playback, |ui| ui.checkbox(&mut self.mount, "software mount (stars fixed)"));
            ui.separator();
            self.look.fov = self.look.fov.min(self.max_fov());
            let mut fov = self.look.fov.to_degrees();
            ui.label("field");
            if ui.add(egui::Slider::new(&mut fov, 20.0..=self.max_fov().to_degrees()).suffix("°")).changed() {
                self.look.fov = fov.to_radians();
            }
        });
        ui.label(RichText::new("Each pixel of the footage at its direction on the sky: pixel, then its angle from the lens axis by the fitted lens rule, then a unit vector. Drag to look around, scroll to zoom.").color(GREY));
        let ctx = ui.ctx().clone();
        let multi = a.frame_paths.len() > 1;
        let ctrl = if self.source == Source::Playback && multi { 64.0 } else { 0.0 };
        let avail = egui::vec2(ui.available_width(), (ui.available_height() - ctrl).max(80.0));
        // render size: the panel, at most 1280 px wide
        let s = (1280.0 / avail.x).min(1.0);
        let (w, h) = (((avail.x * s) as usize).max(64), ((avail.y * s) as usize).max(48));
        // source image and its camera
        let mut play = play;
        let src: Option<(image::RgbImage, star_trails::camera::Cam, String, Option<(star_trails::camera::V3, f64)>)> = match self.source {
            Source::Stack => a.stack.as_ref().map(|st| (st.clone(), scale_cam(&a.cam, st.width() as f64 / a.w as f64, st.width() as usize, st.height() as usize), "stack".to_string(), None)),
            Source::Playback => {
                let p = play.as_deref_mut();
                match p {
                    Some(p) => {
                        p.active = true;
                        p.tick(&ctx, View::Input);
                        let frame = p.frame();
                        let mount = if self.mount && !p.trails { a.track.as_ref().map(|t| sphere::mount_turn(t.s, t.a, a.detect.map_or(1, |d| d.step), frame, p.ref_frame)) } else { None };
                        p.last.as_ref().filter(|l| l.0 == View::Input).map(|l| {
                            let ci: &ColorImage = &l.3;
                            let (iw, ih) = (ci.size[0], ci.size[1]);
                            let raw: Vec<u8> = ci.pixels.iter().flat_map(|c| [c.r(), c.g(), c.b()]).collect();
                            let img = image::RgbImage::from_raw(iw as u32, ih as u32, raw).unwrap();
                            (img, scale_cam(&a.cam, iw as f64 / a.w as f64, iw, ih), format!("play {} {} {}", l.1, l.2, frame), mount)
                        })
                    }
                    None => None,
                }
            }
        };
        let Some((img, cam, skey, mount)) = src else {
            ui.label(if self.source == Source::Stack { "A stack is built for video input; use playback." } else { "Waiting for the first frame..." });
            return;
        };
        let _ = DISPLAY_PX;
        let key = format!("{skey} {w}x{h} {:.4} {:.4} {:.4} {} {} {:?}", self.look.az, self.look.alt, self.look.fov, self.look.outside, self.look.dome, mount.map(|m| m.1));
        if self.key.as_deref() != Some(&key) {
            let out = sphere::render(&Scene { img: &img, cam, sky: &a.sky, mount }, &self.look, w, h);
            let ci = ColorImage::from_rgb([w, h], out.as_raw());
            self.tex = Some(ctx.load_texture("sphere", ci, TextureOptions::LINEAR));
            self.key = Some(key);
        }
        let Some(tex) = &self.tex else { return };
        let r = ui.add(egui::Image::new((tex.id(), avail)).sense(egui::Sense::click_and_drag()));
        let rect = r.rect;
        if r.dragged() {
            let d = r.drag_delta();
            let k = self.look.fov / rect.width() as f64;
            let sgn = 1.0;
            self.look.az -= sgn * d.x as f64 * k;
            self.look.alt = (self.look.alt + sgn * d.y as f64 * k).clamp(-89.9f64.to_radians(), 89.9f64.to_radians());
        }
        if r.hovered() {
            let sc = ui.input(|i| i.smooth_scroll_delta.y);
            if sc != 0.0 {
                self.look.fov = (self.look.fov * (-sc as f64 / 400.0).exp()).clamp(20f64.to_radians(), self.max_fov());
            }
        }
        let p = ui.painter_at(rect);
        let at = |q: (f32, f32)| egui::pos2(rect.left() + q.0 / w as f32 * rect.width(), rect.top() + q.1 / h as f32 * rect.height());
        if self.overlay {
            let hz = a.horizon.as_ref().is_some_and(|z| z.good());
            for (k, front, pts) in sphere::polylines(&a.sky, &self.look, w, h, hz) {
                let (c, wd) = match k {
                    Kind::Axis => (Color32::from_rgb(255, 184, 28), 2.5),
                    Kind::Equator => (Color32::from_gray(235), 1.6),
                    Kind::Declination => (Color32::from_rgb(140, 150, 165), 1.0),
                    Kind::Horizon => (Color32::from_rgb(220, 60, 200), 1.8),
                };
                let c = if front { c } else { c.gamma_multiply(0.35) };
                p.add(egui::Shape::line(pts.into_iter().map(at).collect(), egui::Stroke::new(wd, c)));
            }
            // the two ends of the axis
            for (v, name) in [(a.sky.pole, end_name(a.no_verdict.is_empty(), a.sky.south, true)), (star_trails::camera::scale(a.sky.pole, -1.0), end_name(a.no_verdict.is_empty(), a.sky.south, false))] {
                if let Some((x, y, front)) = sphere::project(&a.sky, &self.look, w, h, v) {
                    if front {
                        let q = at((x, y));
                        p.circle_filled(q, 4.0, Color32::from_rgb(255, 184, 28));
                        p.text(q + egui::vec2(6.0, -6.0), egui::Align2::LEFT_BOTTOM, name, egui::FontId::proportional(13.0), Color32::from_rgb(255, 184, 28));
                    }
                }
            }
        }
        if self.look.outside {
            if let Some((x, y, _)) = sphere::project(&a.sky, &self.look, w, h, [0.0, 0.0, 0.0]) {
                let q = at((x, y));
                p.circle_filled(q, 5.0, Color32::from_rgb(110, 210, 230));
                p.text(q + egui::vec2(7.0, 0.0), egui::Align2::LEFT_CENTER, "observer", egui::FontId::proportional(13.0), Color32::from_rgb(110, 210, 230));
            }
        }
        if let (Source::Playback, true, Some(pl)) = (self.source, multi, play) {
            ui.separator();
            pl.controls(ui);
        }
    }
}

fn end_name(established: bool, south: Option<bool>, visible: bool) -> &'static str {
    if !established {
        return "fitted axis (pole not established)";
    }
    match (south, visible) {
        (Some(true), true) | (Some(false), false) => "south celestial pole",
        (Some(false), true) | (Some(true), false) => "north celestial pole",
        _ => "celestial pole",
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn no_verdict_names_no_pole() {
        for south in [None, Some(false), Some(true)] {
            for visible in [false, true] {
                assert!(!super::end_name(false, south, visible).contains("celestial"));
            }
        }
        assert_eq!(super::end_name(true, Some(true), true), "south celestial pole");
    }
}
