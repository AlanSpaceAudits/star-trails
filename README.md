<p align="center">
  <img src="docs/images/banner.png" alt="Star Trails, an Aether Cosmology Research Group project" width="100%">
</p>

<p align="center">
  <a href="https://github.com/AlanSpaceAudits/star-trails/releases/latest"><img src="https://img.shields.io/github/v/release/AlanSpaceAudits/star-trails?label=download&color=38bdf0" alt="Latest release"></a>
  <a href="https://github.com/AlanSpaceAudits/star-trails/actions/workflows/ci.yml"><img src="https://github.com/AlanSpaceAudits/star-trails/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/platforms-Windows%20%7C%20Linux%20%7C%20macOS-6ed2e6" alt="Windows, Linux, macOS">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-ffa546" alt="MIT license"></a>
</p>

# Star Trails

Star Trails measures star-trail footage and answers one question: **does every star turn about one fixed pole and keep its distance from every other star?**

Drop in footage from a camera fixed to the ground. Star Trails finds the stars, fits the lens and the pole from the motion of the stars alone,
lays the same pixels out again in a 360 frame and in a declination layout, and measures the tilt of every trail.
Two simulated skies with a known answer go through the same steps, so every result comes with its own check.
From the pole alone it also measures **the latitude of the camera**: no GPS, no star catalogue, only the motion of the stars.

It reads:

- **fisheye or fulldome video** (a folder of frames or a video file),
- **360 equirectangular video or photos** (frames twice as wide as high),
- **one finished, stacked trail photo**.

It runs on **Windows, Linux and macOS**, as a window or from the terminal.

<p align="center">
  <img src="docs/images/gui_results.png" alt="Star Trails results page: the lens, the pole and the latitude measured from the stars" width="100%">
  <br><sub>The Results page: the lens rule with a worked example, the pole, and the latitude from the stars. Cyan is measured, amber is worked out from measurements, grey is given by you.</sub>
</p>

<p align="center">
  <img src="docs/images/gui_input_circles.png" alt="Star Trails window: the footage with the fitted circles of fixed declination" width="100%">
  <br><sub>The window: ESO 4K fulldome footage with the fitted circles of fixed declination (amber).</sub>
</p>

## Quick start

1. Download the program for your system from the [latest release](https://github.com/AlanSpaceAudits/star-trails/releases/latest).
2. Start it. Drop a folder of frames, a video or a photo on the window.
3. Press **Run**. Leave the latitude blank to measure it from the stars, or type it (south negative) to compare.
4. Read the Results page, then look through the other tabs. Press **Export** to save the images, the numbers and an HTML report.

From the terminal:

```
star-trails analyze my_frames/ --out results/
star-trails analyze my_frames/ --lat -29.26 --out results/     # also compare with a known latitude
```

## What you get

<table>
<tr>
<td width="50%"><img src="docs/images/sample_fisheye_circles.jpg" alt="Fisheye footage with fitted circles"><br><sub><b>The footage with fitted circles.</b> Each amber circle is one fixed declination, 10° apart, worked out from the fit. Every trail follows one.</sub></td>
<td width="50%"><img src="docs/images/gui_lens_models.png" alt="Lens model comparison"><br><sub><b>The lens, picked by the stars.</b> Four lens models fitted to the same star pairs. The one with the lowest, flattest miss is used.</sub></td>
</tr>
</table>

<p align="center">
  <img src="docs/images/sample_360_circles.jpg" alt="The same pixels in a 360 frame" width="100%">
  <br><sub><b>The same pixels in a 360 frame</b> (azimuth across, altitude up). The fixed circles bunch toward the pole and spread away from it. That is the flattening of a sphere of directions onto a flat frame.</sub>
</p>

<p align="center">
  <img src="docs/images/sample_declination_circles.jpg" alt="The same pixels laid out by declination" width="100%">
  <br><sub><b>The same pixels laid out by declination</b> (angle around the pole across, distance from the pole up). A star that keeps its distance from the pole draws a level line.</sub>
</p>

<table>
<tr>
<td width="50%"><img src="docs/images/gui_declination_layout.png" alt="Declination layout tab"><br><sub><b>Declination layout tab.</b> The amber lines are fixed declinations every 10°.</sub></td>
<td width="50%"><img src="docs/images/gui_slope_histograms.png" alt="Slope test tab"><br><sub><b>Slope test.</b> The tilt of the real trails next to a fixed sky and a drifting sky, measured the same way.</sub></td>
</tr>
</table>

## Sample result: ESO La Silla, 4K master

231 frames, 4096 × 4096 px, one fixed fisheye camera at La Silla Observatory, Chile (29.26° S). One run, about 30 seconds.

| Measurement | Result |
|---|---|
| Star-head pairs fitted | 80,643 |
| Lens picked by the stars | equisolid (median miss 0.60 px; equidistant 0.86, orthographic 1.10, stereographic 1.45) |
| Pole from the lens axis | 60.83°. The latitude is not used in the fit. |
| **Latitude from the stars** (camera pointed straight up) | **29.17° S ± 0.09°** (1 sd, 50 resamples of the pairs). La Silla is at 29.26° S: 0.09° apart, about 10 km. |
| One rotation over 5 / 30 / 90 frames, footage | 0.24 / 0.40 / 2.89 px |
| Same test, simulated fixed sky | 0.00 / 0.01 / 0.01 px |
| Same test, simulated drifting sky | 1.51 / 8.71 / 24.5 px (65% of stars found at 90 frames) |
| Trail slope, real trails (median) | 0.006° of declination per degree turned |
| Trail slope, simulated fixed sky | 0.000 |
| Trail slope, simulated drifting sky | 0.246 |

The real trails measure like the fixed sky, 40 times below the drifting sky.

## How it works

Eight steps. Each step uses only the footage.

1. **Every pixel is a direction.** A lens rule turns the distance r from the image centre into the angle θ from the lens axis.
   The four common fisheye rules are equidistant (r = kθ), equisolid (r = 2k sin θ/2), stereographic (r = 2k tan θ/2) and orthographic (r = k sin θ).
   A 360 frame needs no lens rule: the column is the azimuth and the row is the altitude.
   No lens data is needed: the centre, the scale and the rule are all measured in step 4.
2. **Find the stars in each frame.** Each frame minus the frame before it leaves only the newest piece of every trail. The centre of each piece is a star head.
   Frames with a sudden or large change in brightness (twilight, the Moon, a change of exposure) are left out, and so are spots that show a head in many frames (captions, lights).
3. **Build the trails when the footage does not.** Some cameras save each exposure on its own, so a frame shows dots, not trails.
   The program then builds its own trail image: the per-pixel maximum of every used frame after its local background is taken off.
   It checks this by itself: if the last frame already holds the trails, that frame is used.
4. **Fit one rotation for every star.** Each head is matched to the nearest head 5 frames later. One rotation about one fixed axis
   (the Rodrigues formula) is fitted to all pairs at once, together with the lens centre and scale, once for each lens rule.
   The rule with the lowest miss wins. The visible end of the axis is the celestial pole.
5. **Lay the same pixels out again.** For each output pixel, the program finds its direction on the sky and reads the footage pixel that saw it:
   a 360 frame (azimuth, altitude) and a declination layout (angle around the pole, distance from the pole).
6. **Measure each trail's tilt.** In the declination layout a trail at fixed declination is level.
   The structure tensor measures the direction of the streaks at every pixel and gives the slope in degrees of declination per degree turned.
7. **Read the latitude off the pole.** With the camera pointed straight up, the lens axis is the zenith, so the pole's angle from the lens axis is 90° minus the latitude.
   The sense of rotation tells north from south. A bootstrap of the fit gives the spread.
8. **Check the method on known skies.** A simulated fixed sky and a simulated drifting sky, with the same lens, pole and turning rate,
   go through steps 4 to 6. The rotation test also repeats step 3 over gaps of 30 and 90 frames, where any drift builds up.

The full formulas and settings are below, in [The method in detail](#the-method-in-detail).

## Footage that does not build up trails

Many all-sky and weather cameras save one exposure per frame, so each frame shows the stars as dots.
Star Trails finds the stars in these frames the same way and builds the trails itself by stacking.
The results page says which case it found: "trails: built by stacking N frames" or "trails: already in the footage".
The stack is in its own tab, "Star trails, stacked here", and in the outputs as `NAME_stack.png`.

Such footage often also holds frames from daylight, dusk, dawn or moonlight, short exposures and a burned-in caption.
For this footage the program keeps the frames with the most star dots and a dark sky, and the results list each rule and how many frames it left out.
It also finds the lens image circle (the ring where the picture ends) and keeps only the stars inside it.
For more control, give `--frames A..B` to use part of the clip and `--mask X,Y,W,H` (repeatable) to leave out a caption, the ground or a building.
When the time between frames is known, `--interval SECONDS` holds the turn per frame at the sky's turn (360° in 86,164.1 s); the results show the fitted turn next to it.

A video is unpacked to the system temporary folder. On some Linux systems that folder is in memory; for a long clip set `TMPDIR` to a folder on disk.

### When the latitude can be measured

Latitude = 90° − (angle of the pole from the lens axis) needs a camera that points straight up.
The results say "Latitude: not measurable from this framing (the camera does not point straight up)" and give the reason when:

- the lens rule is rectilinear or Brown (a normal lens cannot reach the horizon), or the field across the frame is under 120°,
- the pole lies at the edge of the frame (not in the two-pole mode, see [Near the equator](#near-the-equator)),
- one photo has no image circle and no `--fov`, so the lens field is not measured,
- the lens rules, or the fits with the centre held and fitted, give latitudes more than 3° apart.

A camera aimed at the pole gives the direction of the pole, but not its height above the horizon, unless the horizon is in view.
The pole angle from the lens axis is still shown, and the camera-up latitude is kept under Details.

### Mirrored footage

The motion alone cannot show a mirror: a mirrored southern sky turns like a northern one.
When a typed latitude and the sense of rotation point to different hemispheres, the results say "the footage may be mirrored, or the latitude sign is wrong".
Use `--mirrored` (or the checkbox) to flip the frames.

### How firmly the footage fixes the latitude

The ± of the latitude covers only the resampling of the star pairs. Two more checks are shown:

- the latitudes of all lens rules whose median miss is within 10 % of the best,
- the latitude with the lens centre held on the image circle and with it fitted from the stars.

When either range is wider than 1° (and not over 3°), the results say in amber: "The footage does not pin the lens down; the latitude range is A to B."
All latitudes assume the camera points straight up. A tilt of t degrees moves the latitude by up to t degrees.

## Near the equator

Near the equator both celestial poles sit near the horizon, on opposite sides, and a fisheye pointed up sees both.
Every trail is a circle about one axis. The axis has two ends: the south pole on one horizon and the north pole on the other.
Trails near the celestial equator run straight across the zenith.

The results give both ends of the axis: the pixel and the angle from the lens axis of each, or how far outside the field it is.
The sense of rotation tells which end is south: seen from the camera, the sky turns clockwise about the south pole (unless the footage is mirrored).
A photo has no sense of rotation, so its two ends are named by their side of the frame.

When the far end is in view, or less than 10° outside the field, the two-pole mode is on:

- Each end is fitted again from its own half of the sky, with the lens held. Each end gives the latitude:
  north end: latitude = 90° − (angle of the north end from the lens axis);
  south end: latitude = −(90° − angle of the south end from the lens axis).
  The results give both latitudes, their mean and their difference.
- The two ends of one axis are opposite, so their angles from the lens axis add to 180° for any camera direction.
  In the split fit the sum differs from 180° by the difference of the two latitudes.
  A sum away from 180° shows that the two halves of the sky do not agree on one axis under the lens rule, centre and scale used.
- A camera tilt toward one pole moves the lens axis along the pole line. Both ends then give the same latitude, off by the tilt.
  The star motion alone cannot tell this tilt from the latitude: that needs the horizon or a level.
- A latitude less than 1° from 0 is reported as "Equator: both poles on the horizon".
- The declination layout runs from the visible end (bottom, −90°) to the far end (top, +90°).
  The circles about the visible end are amber, the circles about the far end blue, and the celestial equator white.

For one photo the lens field must be measured (an image circle) or given (`--fov`). Otherwise the place of the far end, and the latitude, are not known.
In a stacked photo the bright trails can hide the step at the edge of the image circle; the circle is then found from the outer edge of the lit disk.
The JSON output holds both ends and the split fit under `two_pole`.

## The horizon

The camera-up rule needs a camera that points straight up. The horizon gives the zenith whatever way the camera points.

1. **Sky and ground.** In the trail image, a sky pixel holds a streak that runs the way a star at that pixel moves about the fitted pole.
   The ground holds none. The structure tensor gives the streak direction at each pixel.
2. **Edge points.** Around a first guess of the zenith (the lens axis of a wide lens, else the image-up direction), the sky is cut into sectors of 2° of azimuth.
   In each sector, from the bottom up, the edge point is the first place with ground for 5° below it and sky above it.
   The bright trail pixels set its exact place. A sector gives no point where the picture ends below the sky:
   the edge of the image circle or of the frame is never taken as horizon.
3. **The horizon plane.** Every pair of edge points 20° or more apart gives a plane through the camera.
   The plane with the most edge points within 0.5° of it wins; an edge point more than 1.5° below it counts against it.
   A one-sided fit then refines it: points above the plane (hills, trees, buildings) lose weight fast, points below it slowly.
   The search runs a second time about the zenith found. The normal of the plane is the zenith.
4. **Tilt and latitude.** The tilt is the angle of the lens axis from the zenith, with the azimuth it leans toward.
   The latitude is the altitude of the pole above the horizon plane: latitude = 90° − angle(zenith, north pole).
   It does not need the camera to point up, so it also works for a normal lens aimed at the pole.
   The spread is a bootstrap of the edge points (50 resamples) with the spread of the pole added.

The Horizon section of the results gives the number of edge points, the azimuth covered by clear horizon (edge points within 1° of the plane),
how high the terrain sits, the quality, the tilt, the latitude from the horizon and the camera-up latitude next to it.
The input view and the 360 frame show the edge points (green on the horizon, grey raised by terrain) and the fitted horizon (magenta).
When the clear horizon covers less than 40° of azimuth, has fewer than 15 points, holds under 40 % of the edge points up to 10° above it,
lies more than 0.5° (RMS) off the plane, or the bootstrap spread is over 1°, the results say "Horizon: not enough clear horizon to measure the tilt".
A clear horizon over 180° or more of azimuth, with 70 % of those edge points on it and an RMS under 0.3°, is marked high quality (sea or flat plain).
With a good horizon and no `--lat`, the 360 frame and the
declination layout use the zenith of the horizon. When the camera-up rule does not apply to the framing, a good horizon gives the latitude.

Limits:

- Terrain only raises the edge, so the plane follows the lowest edge points. Where hills, trees or buildings stand all round, the plane follows their lowest parts.
  A sea or a flat plain all round gives a high-quality horizon.
- Across a narrow view (a normal lens) a broad, smooth hill cannot be told from a tilted horizon.
- The edge is found where trails reach it. Haze and extinction near the horizon thin the trails and lift the edge.
- `--height M` gives the camera height above a sea or flat-plain horizon. The dip of the horizon, 1.76′ × √h (terrestrial refraction included), is then taken off.
- Refraction lifts the stars near the horizon by about 34′ (Bennett 1982: R = cot(h + 7.31 / (h + 4.4)) arcminutes, h in degrees).
  The results give its value at the altitude of the pole. It is not taken off the latitudes, so the horizon and camera-up latitudes compare on the same footing.

The JSON output holds the edge points, the zenith and every number above under `horizon`.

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
3. Leave the latitude blank to measure it from the stars (the camera is taken as pointed straight up, so the lens axis is the zenith).
   Type it (south negative) to set the zenith from it and to see both latitudes and their difference.
4. Press Run. The work runs in the background and the bar shows each step.
5. Press Export to write the images, the JSON and the HTML report to a folder.

The Results tab comes first. It reads from top to bottom: the footage, the stars found, the lens (with a worked example of θ for one pixel),
the pole and the latitude, the rotation test, the trail slope and a verdict built from the numbers. Technical extras sit under each "Details".
The other tabs show the input with circles of fixed declination, the 360 frame, the declination layout, the residuals of the fit,
the lens models, the rotation test and the slope histograms. The Lens field picks the lens model (auto by default).
The checkbox above the image tabs turns the circles on and off.

The Input, 360 frame and declination tabs play the footage. The circles stay on top, so each star can be watched moving along its circle.
Under the image: play and pause, a frame slider, the speed in frames per second, loop, "trails" (each star draws its own trail as the clip plays),
"star heads" (rings on the stars found in the current frame) and "all frames" (also the frames left out of the analysis).
Before playback starts, each tab shows a still: a dark frame used in the analysis, or the stack.

<p align="center">
  <img src="docs/images/gui_playback.png" alt="Playback of the ESO footage with the circles of fixed declination and the star heads of the current frame" width="100%">
  <br><sub>Playback: frame 116 of the ESO 4K footage, the circles of fixed declination (amber) and the star heads found in this frame (cyan rings).</sub>
</p>

## The command line

```
star-trails analyze INPUT [--kind fisheye|equirect|photo] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                          [--lens auto|equidistant|equisolid|stereographic|orthographic] [--dec-top DEG]
                          [--mask X,Y,W,H]... [--frames A..B] [--center-from circle|fit] [--interval SECONDS]
                          [--height M] [--fov DEG] [--center X,Y] [--credit TEXT] [--details] [--video]
```

| Option | Meaning |
|---|---|
| `--kind` | Blank: one image is a photo; frames twice as wide as high are equirect; other frames are fisheye. |
| `--lat` | Latitude of the camera in degrees, south negative. Blank: measured from the stars. Given: sets the zenith (fisheye) and is shown next to the latitude from the stars. |
| `--out` | Output folder. Default: `star_trails_out` next to the input. |
| `--size` | Size of the 360 frame and the declination layout. Default `3200x1600`. |
| `--step` | Frame gap of the head pairs. Default: the largest gap up to 5 with gap x (median star motion per frame) under half the pair distance. |
| `--lens` | Lens rule: `equidistant`, `equisolid`, `stereographic`, `orthographic`, `rectilinear`, `polynomial` or `brown`. Default `auto` (see Camera models). |
| `--mirrored` | The footage is mirrored left to right (some all-sky cameras save the sky as seen from below). Every frame is flipped first. |
| `--dec-top` | Declination at the top of the layouts. Default: the top of the covered sky, rounded up to 10 deg. |
| `--fov`, `--center` | Photo mode, fisheye: field across the shorter side of the frame, and the lens centre in pixels. |
| `--credit` | Footage credit printed in the report. |
| `--details` | Also print the technical extras of each section. |
| `--mask` | A region to leave out, x, y, width and height in frame pixels. Repeat it for more regions. |
| `--frames` | Use only frames A to B, counted from 1. |
| `--center-from` | Fisheye lens centre: `fit` (default; fitted from the stars, started at the image circle) or `circle` (held on the image circle). |
| `--interval` | Seconds between frames. Holds the turn per frame at 360° × interval / 86,164.1 s. |
| `--height` | Camera height above a sea or flat-plain horizon, in metres. The horizon dip, 1.76′ × √h, is taken off in the horizon fit. |
| `--video` | Also write playback videos of the three views with the circles (needs `ffmpeg`): `NAME_fisheye_play.mp4`, `NAME_360_play.mp4`, `NAME_declination_play.mp4`. |

The command prints the results page (in colour in a terminal) and writes:

- `NAME_input_circles.png`
- `NAME_360.png`, `NAME_360_circles.png`
- `NAME_declination.png`, `NAME_declination_circles.png`
- `NAME_stack.png`, `NAME_stack_circles.png` (video input)
- `NAME_results.json`
- `NAME_star_trails_report.html`

`--kind photo` on a folder uses the last frame as the photo.

## The method in detail

### Camera models

All directions are unit vectors in the camera frame.

Any lens with a centre (cx, cy) and a scale k in pixels. The distance r from the centre depends on the angle θ from the lens axis:

| Rule | r(θ) | θ(r) | How θ(r) is solved | Lens parameters |
|---|---|---|---|---|
| equidistant | kθ | r / k | closed form | 3 |
| equisolid | 2k sin(θ/2) | 2 asin(r / 2k) | closed form | 3 |
| stereographic | 2k tan(θ/2) | 2 atan(r / 2k) | closed form | 3 |
| orthographic | k sin θ, θ up to 90° | asin(r / k) | closed form | 3 |
| rectilinear (normal lens) | k tan θ, θ below 90° | atan(r / k) | closed form | 3 |
| polynomial (Kannala-Brandt) | k(θ + k1 θ³ + k2 θ⁵) | θ + k1 θ³ + k2 θ⁵ = r / k | Newton iteration | 5 |
| Brown (normal lens with radial distortion) | k u(1 + p1 u² + p2 u⁴), u = tan θ | u(1 + p1 u² + p2 u⁴) = r / k, θ = atan u | Newton iteration | 5 |

The lens parameters are cx, cy, k and the extras (k1, k2 or p1, p2), all fitted from the stars.
With `--lens auto` every rule is fitted and the lowest median miss wins, but each extra lens parameter has to lower the miss by 5 % to count.
The fit starts at the image circle when one is found, else at the frame centre with the frame edge at 90°, and on a wide frame also at fields of 60, 90 and 120°.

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
   Frames left out: a change in mean brightness against the frame before of more than 8 median deviations (at least 2 gray levels),
   a mean more than 6 median deviations (at least 20 gray levels) above the clip's median, or more than 20 % of the pixels saturated.
   For footage that does not build up trails also: fewer than half the star dots of the clearest frames (star dots: blobs of 2 to 40 px
   above 20 in the high-pass image, in a disk of 0.35 of the frame around its centre), then a sky background (the median of that disk)
   more than 6 median deviations (at least 20 gray levels) above the darkest tenth of the frames left.
   Footage builds up its own trails when under 15 % of the changes of the star pixels between frames are a star leaving a pixel.
   Image circle (fisheye): the strongest bright-to-dark step on 720 rays out from the centre of the median of up to 31 used frames,
   fitted with a circle and trimmed four times; it counts when the edge points fit within 5 % of the radius.
   Heads beyond 0.95 of its radius are left out, the fit starts at its centre with its edge at 90° from the lens axis,
   and with `--center-from circle` the centre is held on it.
   Heads at a spot (a cell of 4 px on a 1024 px grid) that shows a head in more than 30 % of the frame differences are left out.
   Trails: the stack is the per-pixel maximum over the used frames of (frame minus its mean over a box of 13 px on a 1024 px grid), clipped at 0.
   When the footage does not build up its own trails, the stack is used for the 360 frame, the declination layout and the slope test.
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

Latitude from the stars, always reported:

```
fisheye, camera pointed straight up:  latitude = 90° − (angle of the pole from the lens axis)
360 frame, level:                     latitude = altitude of the pole
sign:                                 the sky turns by a positive angle about the axis to the south celestial pole,
                                      so a visible south pole means a south latitude
```

For one photo the sense of rotation is not known, so the sign comes from a typed latitude, or the latitude is given without N or S.
The spread is a bootstrap: 50 resamples of the pairs (or the streak points of a photo), drawn with replacement, fixed seed.
For video the lens rule stays fixed and the lens centre, scale and pole are fitted again for each resample; for a photo the lens stays fixed and the pole is fitted again.
The report gives the standard deviation and the 95 % range. With a typed latitude it also gives the difference in degrees and km (1° = 111.2 km).

Zenith: 360 frame: up in the frame. Fisheye with a typed latitude: the pole turned toward the lens axis by 90° − |latitude|, in the plane of the pole and the axis.
Fisheye without a latitude: the lens axis (camera pointed straight up).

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

ESO 4K master (231 frames, 4096 x 4096, detected on the 2048 px grid), `--lat -29.26 --dec-top 60`.
Without `--lat` the latitude from the stars is 29.173° S ± 0.087° (95 % range 28.988° to 29.336°); the other numbers are the same.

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
a synthetic 360 video fitted back to its pole and latitude, a synthetic fisheye video on the zenith that gives back its latitude (35° S),
a synthetic photo fitted back to its pole,
synthetic equator footage and photos (latitude 0, 5° N and 5° S, and a camera tilt of 2° toward the north pole) fitted back to both ends of the axis,
synthetic fisheye trail images (tilts of 0, 2 and 5° in four directions, a flat horizon with three hills) and a normal lens aimed at the pole,
fitted back to their zenith, tilt and latitude from the horizon, and a fisheye whose image circle ends above the horizon (no horizon found),
the slope of a fixed sky (about 0) and of a drifting sky (about 0.25), the control skies of a northern sky on a wide frame
(one rotation fits at every gap), and the NumPy random generator.

Screenshots of the window, rendered offscreen:

```
STAR_TRAILS_INPUT=<frames> STAR_TRAILS_SHOTS=<folder> cargo test --release screenshots -- --ignored
```

## Footage credit

The sample images and the checks above use ESO footage:
ESO/B. Tafreshi (twanight.org). (2015). *Circular star trails* [La Silla fulldome video, 4K master]. European Southern Observatory. CC BY 4.0.
https://www.eso.org/public/videos/bt_lasilla_fd/

## About

<img src="docs/images/acrg_logo.png" width="96" align="left" alt="Aether Cosmology Research Group logo">

Star Trails is a project of the **Aether Cosmology Research Group**.
The method follows the analysis shown in the group's video *Star Trails in 360*.

Released under the MIT license. See [LICENSE](LICENSE).
<br clear="left">
