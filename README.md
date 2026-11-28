# Star Trails

Star Trails reads star-trail footage and tests one model: every star turns about one fixed pole and keeps its separation from the other stars.

It reads:

- a folder of frames (png, jpg, tif) from a fixed camera,
- a video file (with `ffmpeg` on the PATH),
- one finished, stacked trail photo.

The camera can be a fulldome or fisheye lens, or a 360 camera that gives equirectangular frames (twice as wide as high).

From the footage you get:

- the lens of a fisheye camera: centre and scale (and so the field of view),
- the rotation axis and the turn per frame,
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

The tabs show the input with circles of fixed declination, the 360 frame, the declination layout, the residuals of the fit, the slope histograms and the numbers.
The checkbox on the 360 and declination tabs turns the circles on and off.

## The command line

```
star-trails analyze INPUT [--kind fisheye|equirect|photo] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                          [--fov DEG] [--center X,Y] [--credit TEXT]
```

| Option | Meaning |
|---|---|
| `--kind` | Blank: one image is a photo; frames twice as wide as high are equirect; other frames are fisheye. |
| `--lat` | Latitude of the camera in degrees, south negative. Fisheye: sets the zenith. Equirect: the latitude is measured. |
| `--out` | Output folder. Default: `star_trails_out` next to the input. |
| `--size` | Size of the 360 frame and the declination layout. Default `3200x1600`. |
| `--step` | Frame gap of the head pairs. Default 5. |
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

Fisheye, equidistant, centre (cx, cy), k pixels per radian:

```
theta = hypot(x - cx, y - cy) / k
phi   = atan2(y - cy, x - cx)
v     = (sin theta cos phi, sin theta sin phi, cos theta)
```

360 frame: the column gives the azimuth from 0 to 360 deg, the row gives the altitude from +90 to -90 deg. The zenith is up in the frame.

### Video

1. Heads. Each frame minus the frame before it, negative values set to 0, blurred, thresholded, split into 8-connected blobs. The centre of each blob is a trail head.
   At 1024 px: 3 x 3 Gaussian blur, threshold 18 of 255, blobs of 3 to 200 px.
   For a frame s times larger: blur sigma 0.8 s, threshold 18 / sqrt(s), blobs of 3 s to 200 s² px.
2. Pairs. Heads of difference k matched to the nearest head of difference k + 5, for k = 0, 3, 6, ...; pairs closer than 25 s px are kept.
3. Fit. One rotation about one fixed axis explains every pair:

```
s  = (sin u cos w, sin u sin w, cos u)
v' = v cos a + (s x v) sin a + s (s . v)(1 - cos a)
```

   The first head of a pair goes to a direction, is turned by a about s, and goes back to a pixel. The fit minimises the pixel distance to the second head.
   Fisheye: 6 parameters (cx, cy, k, u, w, a). 360 frame: 3 parameters (u, w, a).
   Loss: soft-L1 with f_scale 2 px. Starts: u = 30, 50, 70 deg; w every 45 deg; a = +0.01 and -0.01. The start with the lowest cost wins.
   The solver is a port of `scipy.optimize.least_squares` (trust region reflective, exact solver).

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

The last frame is laid out by declination at 1600 x 800 px. The structure tensor gives the trail direction at each pixel.
Pixels with coherence above 0.6 and a trace above its 60th percentile are kept; the top 5 deg are left out.

```
slope = |tan(angle)| x (deg per px up) / (deg per px across)
```

The slope is in degrees of declination per degree of hour angle.
Two control skies go through the same measurement: 400 synthetic stars with the fitted lens, pole and turning rate, seed 7.
In the fixed sky every star keeps its declination. In the drift sky the declination moves 0.25 deg per degree of hour angle from the meridian, away from the celestial equator.

## Check against the Python reference

The core was checked against a Python and OpenCV reference on the ESO La Silla fulldome preview (230 frames, 1024 x 1024).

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
