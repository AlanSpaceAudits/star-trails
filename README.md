# Star Trails

Star Trails reads star-trail footage and tests one model: every star turns about one fixed pole and keeps its separation from the other stars.

It reads:

- a folder of frames (png, jpg, tif) from a fixed camera,
- a video file (with `ffmpeg` on the PATH),
- one finished, stacked trail photo.

The camera can be a fulldome or fisheye lens, or a 360 camera that gives equirectangular frames (twice as wide as high).

From the footage you get:

- the lens of a fisheye camera: the lens model (equidistant, equisolid, stereographic or orthographic), centre and scale (and so the field of view),
- the rotation axis and the turn per frame,
- a rotation test over long frame gaps (5, 30 and 90 frames) for the footage and two control skies,
- the visible pole: its pixel and its angle from the lens axis,
- for a 360 camera: the latitude (the altitude of the pole),
- the input with circles of fixed declination drawn on it,
- a 360 frame (azimuth across, altitude up),
- a declination layout (hour angle across, declination up), where a star that keeps its declination draws a level line,
- a slope test of the trails in the declination layout, next to two control skies that go through the same measurement,
- a JSON file with every number and an HTML report with the images, the numbers and each step.

## Download and run

Download the program for your system from the Releases page:

| System | File |
|---|---|
| Windows | `star-trails-windows-x86_64.exe` |
| Linux | `star-trails-linux-x86_64` |
| macOS (Apple silicon) | `star-trails-macos-arm64` |
| macOS (Intel) | `star-trails-macos-x86_64` |

On Linux and macOS, make the file executable first: `chmod +x star-trails-*`.
On macOS, the first start needs a right-click on the file and then Open.

Or build it yourself with Rust (https://rustup.rs):

```
cargo build --release
```

The program is then `target/release/star-trails`.

On Linux the build needs only Rust and a C compiler. The window needs a desktop with X11 or Wayland, `libxkbcommon` and an OpenGL driver.
The file dialogs use `xdg-desktop-portal`.

For a video file the program calls `ffmpeg` to write the frames to a temporary folder. Without ffmpeg, give a folder of frames.

## The window

Start the program with no arguments, or with `star-trails gui`.

1. Drop a folder of frames, an image or a video on the window, or press "Folder of frames..." or "File...".
2. Leave Kind on auto, or choose fisheye, equirect or photo.
3. For a fisheye camera, type the latitude of the camera (south negative). It sets the zenith for the 360 frame. Without it, the lens axis is taken as the zenith.
4. Press Run. The work runs in the background and the bar shows each step.
5. Press Export to write the images, the JSON and the HTML report to a folder.

The tabs show the input with circles of fixed declination, the 360 frame, the declination layout, the residuals of the fit,
the lens models, the rotation test, the slope histograms and the numbers. The Lens field picks the lens model (auto by default).
The checkbox on the 360 and declination tabs turns the circles on and off.

## The command line

```
star-trails analyze INPUT [--kind fisheye|equirect|photo] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                          [--lens auto|equidistant|equisolid|stereographic|orthographic] [--dec-top DEG]
                          [--fov DEG] [--center X,Y] [--credit TEXT]
```

| Option | Meaning |
|---|---|
| `--kind` | Blank: one image is a photo; frames twice as wide as high are equirect; other frames are fisheye. |
| `--lat` | Latitude of the camera in degrees, south negative. Fisheye: sets the zenith. Equirect: the latitude is measured. |
| `--out` | Output folder. Default: `star_trails_out` next to the input. |
| `--size` | Size of the 360 frame and the declination layout. Default `3200x1600`. |
| `--step` | Frame gap of the head pairs. Default 5. |
| `--lens` | Fisheye lens model. Default `auto`: all four models are fitted and the lowest median miss is used. |
| `--dec-top` | Declination at the top of the layouts. Default: the top of the covered sky, rounded up to 10 deg. |
| `--fov`, `--center` | Photo mode, fisheye: field across the shorter side of the frame, and the lens centre in pixels. |
| `--credit` | Footage credit printed in the report. |

The command prints the key numbers and writes:

- `NAME_input_circles.png`
- `NAME_360.png`, `NAME_360_circles.png`
- `NAME_declination.png`, `NAME_declination_circles.png`
- `NAME_results.json`
- `NAME_star_trails_report.html`

`--kind photo` on a folder uses the last frame as the photo.

## The method

### Camera models

All directions are unit vectors in the camera frame.

Fisheye, centre (cx, cy), scale k in pixels. The distance r from the centre depends on the angle theta from the lens axis:

| Model | r(theta) | theta(r) |
|---|---|---|
| equidistant | k theta | r / k |
| equisolid | 2k sin(theta/2) | 2 asin(r / 2k) |
| stereographic | 2k tan(theta/2) | 2 atan(r / 2k) |
| orthographic | k sin(theta), theta up to 90 deg | asin(r / k) |

```
r     = hypot(x - cx, y - cy),   phi = atan2(y - cy, x - cx)
v     = (sin theta cos phi, sin theta sin phi, cos theta)
```

360 frame: the column gives the azimuth from 0 to 360 deg, the row gives the altitude from +90 to -90 deg. The zenith is up in the frame.

### Video

1. Heads. Each frame minus the frame before it, negative values set to 0, blurred (3 x 3 Gaussian), thresholded, split into 8-connected blobs. The centre of each blob is a trail head.
   Frames larger than 1536 px are first averaged in blocks of 2 x 2 (or more) to a grid of at most 2048 px.
   On a 1024 px grid: threshold 18 of 255, blobs of 3 to 200 px, pairs closer than 25 px.
   On a 2048 px grid: threshold 14, blobs of 8 to 800 px, pairs closer than 50 px.
2. Pairs. Heads of difference k matched to the nearest head of difference k + 5, for k = 0, 3, 6, ...
3. Fit. One rotation about one fixed axis explains every pair:

```
s  = (sin u cos w, sin u sin w, cos u)
v' = v cos a + (s x v) sin a + s (s . v)(1 - cos a)
```

   The first head of a pair goes to a direction, is turned by a about s, and goes back to a pixel. The fit minimises the pixel distance to the second head.
   Fisheye: 6 parameters (cx, cy, k, u, w, a). 360 frame: 3 parameters (u, w, a).
   Loss: soft-L1 with f_scale 2 px. Starts: u = 30, 50, 70 deg; w every 45 deg; a = +0.01 and -0.01. The start with the lowest cost wins.
   The solver is a port of `scipy.optimize.least_squares` (trust region reflective, exact solver).
4. Lens model. The equidistant fit runs from the grid of starts. The other three models start from it, with the frame edge at 87 deg from the lens axis and u shifted by 0, +0.2 and -0.2 rad.
   With `--lens auto` the model with the lowest median miss is used for every later step: the reprojections, the circles, the slope test, the control skies and the zenith.
   The report lists the median miss of each model and the miss in 16 rings from the centre (1/16 of the image-circle radius each). A model that fits the lens keeps the miss flat out to the edge.
5. Rotation test. The fitted rotation predicts where each head is after 5, 30 and 90 frames (scaled down for clips shorter than 231 frames).
   The nearest head within 40 px (on a 2048 px grid) is the match, and the matched pairs are fitted again with one rotation.
   The two control skies go through the same test.

The visible pole is the end of the axis in front of the camera (above the horizon for a 360 frame).
The sense of rotation tells which pole it is: the sky turns by a positive angle about the axis that points to the south celestial pole.

### One photo

There is no motion to track. The structure tensor gives the direction of the streaks:

```
Jxx, Jyy, Jxy = Gaussian(sigma 5 px) of gx gx, gy gy, gx gy        (gx, gy: Sobel gradients)
angle         = 0.5 atan2(2 Jxy, Jxx - Jyy) + 90 deg
coherence     = sqrt((Jxx - Jyy)² + 4 Jxy²) / (Jxx + Jyy)
```

Points with coherence above 0.6 and a trace above its 60th percentile are kept (up to 20,000).
For a trial axis s, a star at direction v moves along s x v. That direction is projected into the image.
The fit turns s until the predicted directions match the measured ones.
The fisheye lens comes from `--fov` and `--center`, or from the image circle (taken as 180 deg), or from the frame (180 deg across the shorter side).
With `--lens auto` each of the four models is tried and the lowest median angle miss is used.

### Zenith and latitude

360 frame: the zenith is known, so the latitude is the altitude of the pole.

Fisheye with a latitude: the zenith is the pole turned toward the lens axis by 90 deg - |latitude|, in the plane of the pole and the axis.
Fisheye without a latitude: the lens axis is the zenith.

### Reprojections

360 frame: north at the left edge, south in the middle, altitude up.
Declination layout, with S the visible pole:

```
v  = cos(p) S + sin(p) (cos(h) e1 + sin(h) e2),   p = dec + 90 deg
e1 = zenith made perpendicular to S,   e2 = S x e1
```

Hour angle runs across with the meridian in the middle. Declination runs from -90 deg (the visible pole) at the bottom to the top of the covered sky, in steps of 10 deg.
Each output pixel takes its value from the input by the inverse mapping and bilinear sampling.

### Slope test

The last frame is laid out by declination at 1600 x 800 px (blur sigmas 1 and 5 px), or 3200 x 1600 px for frames of 3000 px and more (sigmas 2 and 10 px).
The structure tensor gives the trail direction at each pixel.
Pixels with coherence above 0.6 and a trace above its 60th percentile are kept; the top 5 deg are left out.

```
slope = |tan(angle)| x (deg per px up) / (deg per px across)
```

The slope is in degrees of declination per degree of hour angle.
Two control skies go through the same measurement: 400 synthetic stars with the fitted lens, pole and turning rate, seed 7.
In the fixed sky every star keeps its declination. In the drift sky the declination moves 0.25 deg per degree of hour angle from the meridian, away from the celestial equator.

## Check against the Python reference

The core was checked against a Python and OpenCV reference on the ESO La Silla fulldome preview (230 frames, 1024 x 1024),
with `--lens equidistant --lat -29.26 --size 1600x800`.

| Number | Reference | star-trails |
|---|---|---|
| Pairs | 32,331 | 32,331 |
| Median residual | 1.131 px | 1.131 px |
| p90 residual | 17.426 px | 17.426 px |
| cx, cy | 538.96, 524.22 px | 539.18, 524.14 px |
| k | 343.31 px/rad | 343.43 px/rad |
| Field across the frame | 170.9 deg | 170.8 deg |
| Slope, real trails: median, p90 | 0.0197, 0.0562 | 0.0198, 0.0566 |
| Slope, fixed sky: median | 0.0007 | 0.0005 |
| Slope, drift 0.25: median | 0.2413 | 0.2403 |

The gray conversion, the blur, the components and their order, and the remap follow OpenCV.
In 5 of the 32,331 pairs, two heads are at exactly the same distance, and the program picks a different one than SciPy's k-d tree.
That moves the lens centre by 0.2 px. With the reference pairs, the program gives cx 538.959, cy 524.218, k 343.311, the reference values.
With the reference lens and pole, the real-trail slope is 0.019677 (median) and 0.056183 (p90).
The control skies use a different anti-aliased line drawing than OpenCV, which moves their medians by 0.0002 (fixed) and 0.001 (drift).

ESO 4K master (231 frames, 4096 x 4096, detected on the 2048 px grid), `--lat -29.26 --dec-top 60`:

| Number | Reference | star-trails |
|---|---|---|
| Pairs | 80,662 | 80,643 |
| Median miss, equisolid | 0.605 px | 0.604 px |
| Median miss, equidistant | 0.858 px | 0.858 px |
| Median miss, orthographic | 1.098 px | 1.098 px |
| Median miss, stereographic | 1.445 px | 1.445 px |
| Equisolid cx, cy, k | 2059.5, 2031.8, 1422.7 px | 2059.3, 2031.8, 1422.8 px |
| Pole from the lens axis | 60.82 deg | 60.83 deg |
| Slope, real trails: median, p90 | 0.0061, 0.0207 | 0.0061, 0.0208 |
| Slope, fixed sky / drift 0.25: median | 0.0003 / 0.2466 | 0.0003 / 0.2461 |
| Rotation test, footage, gaps 5 / 30 / 90 | 0.24 / 0.40 / 2.89 px | 0.240 / 0.399 / 2.892 px |
| Rotation test, drift 0.25, gaps 5 / 30 / 90 | 1.51 / 8.7 / 24.5 px | 1.509 / 8.708 / 24.485 px |

The latitude of La Silla (29.26 deg S) puts the pole 60.74 deg from the zenith; the equisolid fit puts it 60.83 deg from the lens axis.
The pixel figures of the fit and the rotation test are on the 2048 px detection grid.

## Tests

```
cargo test --release
```

The tests cover the Rodrigues rotation, the camera round trips, a synthetic fisheye video fitted back to its lens and axis,
a synthetic 360 video fitted back to its pole and latitude, a synthetic photo fitted back to its pole,
the slope of a fixed sky (about 0) and of a drifting sky (about 0.25), and the NumPy random generator.

Screenshots of the window, rendered offscreen:

```
STAR_TRAILS_INPUT=<frames> STAR_TRAILS_SHOTS=<folder> cargo test --release screenshots -- --ignored
```

## Footage

Test footage: ESO/B. Tafreshi (twanight.org). (2015). *Circular star trails* [Fulldome video]. European Southern Observatory. CC BY 4.0.
