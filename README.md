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

## What footage works

Star Trails is made for clear footage from a fixed camera:

- stars clearly visible over a good part of the frame, with little cloud, moonlight or twilight,
- a camera that does not move, zoom or pan, and no cuts inside the chosen frames (`--frames` picks one part),
- enough frames for the stars to move clearly, with no stabilising or warping in the edit,
- for a latitude from the stars: a wide fisheye or 360 frame, with the camera pointed straight up,
- for a latitude from the horizon: at least 90° of clear horizon.

Unsuitable footage may get no verdict or no latitude. Cloudy clips and normal lenses that face away from the pole are common cases.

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
| Star-head pairs fitted | 47,646 (mutual matches that continue with the same motion; 47,195 kept in the refit) |
| Lens picked by the stars | polynomial (median miss 0.209 px; equisolid 0.211, equidistant 0.47, brown 0.66, orthographic 0.68, stereographic 0.98; the information criterion keeps the two extra parameters) |
| Pole from the lens axis | 61.36°. The latitude is not used in the fit. |
| **Latitude from the stars** (camera pointed straight up) | **28.64° S ± 0.02°** (resampling and the method choices). La Silla is at 29.26° S: 0.62° apart, about 69 km. The optional catalog-star check puts the lens axis at 28.60° S, so the difference is the tilt of the camera, not the method. |
| One rotation over 5 / 30 / 90 frames, footage | 0.24 / 0.29 / 0.55 px |
| Same test, simulated fixed sky | 0.00 / 0.00 / 0.00 px |
| Same test, simulated drifting sky | 1.38 / 9.28 / 17.4 px (90% of stars found at 90 frames; only stars inside the frame are tried) |
| Trail slope, real trails (median) | 0.005° of declination per degree turned |
| Trail slope, simulated fixed sky | 0.000 |
| Trail slope, simulated drifting sky | 0.246 |

The real trails measure like the fixed sky, 50 times below the drifting sky.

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
4. **Fit one rotation for every star.** Each head is matched to the nearest head 5 frames later, when the match is mutual and the same motion
   lands on a head again 5 frames after that. One rotation about one fixed axis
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

### No verdict and no latitude from a poor fit

A result that misleads is worse than none. The results say "No verdict: the fit is not good enough (reason)", and give no latitude
(from the camera-up rule, the horizon or the two ends of the axis), when:

- the fit misses by a median of more than 2 px (3 px on a 2048 px detection grid),
- fewer than 500 star pairs are left,
- the lens rules within 10 % of the best miss give poles more than 10° apart,
- the pole lies at the frame edge and no image circle was found.

There is also no fixed-or-drifting verdict when the slope of the real trails could not be measured,
or when a slope control does not behave as a control (the fixed sky's slope is not near 0, the drifting sky's not near 0.25, or too few of their pixels remain).
Each comparison stands on its own controls: when the controls of the rotation test do not behave (too few of their stars, or a drift that cannot miss,
as in a narrow field the drifting stars leave), only the rotation test is left out, with the note "rotation test not usable in this field",
and the verdict rests on the slope test. The rotation test counts a star only while it is in the frame: a head whose predicted place
leaves the frame is not tried, for the footage and the controls alike.

### When the latitude can be measured

Latitude = 90° − (angle of the pole from the lens axis) needs a camera that points straight up.
The results say "Latitude: not measurable from this framing (the camera does not point straight up)" and give the reason when:

- the lens rule is rectilinear or Brown (a normal lens cannot reach the horizon), or the field across the frame is under 120°,
- the lens rule is stereographic: it maps every circle on the sky to a circle in the image, so a turn of the sky is a Möbius map of the image with two fixed points (the pole and the far end). With the centre free, a one-parameter family of centres and scales gives the same motion, each with its own pole angle. With the centre held on the image circle (`--center-from circle`) the scale is fixed and the latitude can be read: on synthetic stereographic footage at 30° S, 30.03° S held, against a gate with the centre free,
- the pole lies at the edge of the frame (not in the two-pole mode, see [Near the equator](#near-the-equator)),
- one photo has no image circle and no `--fov`, so the lens field is not measured,
- the method choices give latitudes more than 2° apart: the lens rules within 10 % of the best miss, the centre held on the image circle and fitted, and the refit trim (a limit per ring, one limit for all pairs, none),
- the resampled pairs give a spread over 1° (1 sd): the 95 % range is then wider than 4°.

A camera aimed at the pole gives the direction of the pole, but not its height above the horizon, unless the horizon is in view.
The pole angle from the lens axis is still shown, and the camera-up latitude is kept under Details.

### Mirrored footage

The motion alone cannot show a mirror, on any model: a mirrored southern sky turns like a northern one, and every number from the
motion is the same for both except the hemisphere label. Only a pattern on the sky with a handedness can tell them apart.

**Mirror check** (on by default, in both modes). After the fit, the pattern of the bright stars is compared with a star catalogue
under four hypotheses (north or south pole, mirrored or not), the vote and match of the catalog check without its lens fits.
It only reports, at the top of the results:
"Mirror check: the star pattern says this footage is mirrored left to right (south pole, mirrored; N stars matched). The analysis below uses the footage as given. Turn on 'mirrored' (--mirrored) to flip it."
It changes nothing: the footage-only results stay as the footage gives them. In the window a "Flip and re-run" button sets "mirrored" and runs again;
on the command line the hint names the flag. The verdict needs at least 50 matched stars and 3 times as many as the next hypothesis: a chance alignment of many heads gives tens of matches. In an earlier check on the dev and holdout pools (119 clips) 94 verdicts were clear, and every one named the pole the site can see. Holdout influenced v0.2.7, so it is a regression check, not independent evidence. The dev cameras set to `--mirrored` by hand (ASK027, ASK036, ASK056, ASK070) all came out mirrored, apart from two weak ASK036 nights that came out unclear. When the vote is not clear the line says so.
The JSON holds `mirror_check`: the verdict, the matched stars of each hypothesis, the brightest matched stars and the seconds it took.
`--no-mirror-check` skips it.

When a typed latitude and the sense of rotation point to different hemispheres, the results say "the footage may be mirrored, or the latitude sign is wrong".
Use `--mirrored` (or the checkbox) to flip the frames.

### Check against catalog stars

The results above come from the footage alone. As a separate check, `--with-checks --identify` (window: untick "Footage only (no outside sources)", tick "Check against catalog stars")
matches the stars of the footage to a star catalogue. It is off by default; with footage only the catalogue is not read. It does not change the footage-only results. It reports, in its own section:

- whether the image is mirrored and which celestial pole is in view,
- the number of matched stars and the names of the brightest ones,
- a lens fitted from the known star directions, for every lens rule, with the miss in pixels and arcminutes,
- the footage-only values next to the values from the stars, with the difference: pole in view, lens rule, centre, scale, pole angle from the lens axis,
  and the latitude for a camera pointed straight up (the Dec of the lens axis).

With a time and a site the check also gives the camera in the horizon frame (Kapali et al., 2025, Sec. 3.1, Fig. 6, Sec. 4.2.2): the local sidereal time
(Greenwich mean sidereal time of Aoki et al., 1982, plus the east longitude) puts the zenith on the sky, z = (cos φ cos LST, cos φ sin LST, sin φ);
the catalog attitude takes it into the lens frame. The results give the tilt of the lens axis from the zenith and the azimuth it leans toward, the yaw
(azimuth of image-up), the tilt toward the pole (the error it puts into the camera-up latitude), and the horizon tilt from the footage next to it.
The site comes from `--lat` and `--lon` or the files (GPS, FITS SITELAT/SITELONG); the time from the frame times of the files (FITS DATE-OBS, file names)
or `--time` (UTC of the first frame, with the interval from `--interval` or the files). With a time the planets Mercury to Saturn are placed from
approximate Keplerian elements (Standish, JPL), and footage stars at a planet are left out of the match before the attitude is fitted again (Kapali et al., 2025, Sec. 4.2.1).
The catalog lens fit also tries the four-term Kannala-Brandt rule (r = k θ(1 + k1 θ² + k2 θ⁴ + k3 θ⁶ + k4 θ⁸), Kapali et al., 2025, Eq. 1), once more with
the vertical image scale free (separate Fx and Fy, Sec. 4.1.1), and reports the mean miss of the matched stars (the mean Euclidean error of Sec. 6).

When the stars show a mirrored image and `--mirrored` was not given, the results show a warning that suggests `--mirrored`. The frames are not flipped automatically.

How it works:

1. **Stars of the footage.** Footage that builds up trails: the heads of every frame are turned back to one reference frame with the fitted rotation, and each star gives one cluster.
   Footage without trails: the dots of the reference frame, followed in 8 other frames. A dot at the same pixel in half of the other frames is a fixed spot and is left out.
2. **Four hypotheses.** North or south celestial pole, image mirrored or not. A mirror is the same as a catalogue with the right ascension negated.
3. **Vote.** The 40 brightest stars, placed by their distance from the fitted pole and their angle around it, vote for the angle that lines them up with the catalogue stars around the pole of the hypothesis.
   The scale of the distance from the pole is searched from 0.70 to 1.44, so a lens fit that is off still lines up.
4. **Fit and match.** The camera attitude and the lens are fitted to the matched stars, every star is matched again, and the fit is repeated with a tighter gate (down to 2.5 px on a 1024 px grid).
   A match must hold in the other frames as well. Footage without trails: the turn of the sky at each other frame is fitted on its own, since the time between frames need not be even.
5. **Verdict.** The hypothesis with the most matched stars wins when it has at least 8 and at least twice as many as the next.
   A mirrored image turns the sense of rotation around: the result also says whether the winning hypothesis fits the sense of rotation of the fit.

Catalog: the Yale Bright Star Catalogue, 5th revised edition (Hoffleit, D., & Warren, W. H. (1991). *The Bright Star Catalogue* (5th rev. ed.). NASA HEASARC / CDS catalogue V/50),
stars to V 5.5 (2,887 stars) in `data/bsc5_v55.csv`. Proper motion is applied and the positions are precessed to the current year (IAU 1976 precession; Lieske, J. H., et al. (1977). *Astronomy and Astrophysics*, 58, 1-16).
The catalogue is in the public domain.

### How firmly the footage fixes the latitude

The stated ± adds two parts in quadrature: the spread of 50 resamples of the star pairs (1 sd), and half the spread of the latitudes
from the method choices. The method choices are shown one by one:

- the latitudes of all lens rules whose median miss is within 10 % of the best,
- the latitude with the lens centre held on the image circle and with it fitted from the stars,
- the latitude with the refit trim off and with one limit for all pairs (the default is a limit per ring),
- the latitude of the per-track pole (below).

Over 2° between the method choices, or over 1° (1 sd) from the resampling, and no latitude is given.

The per-track pole (below) is a second, independent pole. When it lies within 0.6° of the pole of the rotation fit, with a scatter of
at most 3° over 40 tracks or more, and the camera is seen to point up (the edge of the sky with trails measured all round, with a
cosine amplitude of at most 5°), these reasons no longer hold the latitude back: a field under 120°, method choices up to 5° apart,
a resampling spread up to 1.5°. The results then say which reasons were outweighed. When the per-track pole lies more than 1° from the
rotation-fit pole, no latitude is given whatever else passes. The limits come from an audit of the dev pool (each held-back clip against
the error its latitude would have had); the condition that the camera is seen to point up keeps tilted cameras out, which every motion
test passes.

A camera that does not point straight up sees the edge of the sky further from the lens axis on one side.
In 12 sectors around the lens axis the 95th percentile of the angle of the star heads from the axis is taken, and a cosine is fitted.
When its amplitude is over 5° (the two sides more than 10° apart) the results say "The camera may not point straight up".
Terrain on one side does the same, so this is a warning, not a gate. On synthetic footage the amplitude is 2.2° level, 3.3° at a 6° tilt and 7.2° at a 12° tilt.

**Per-track pole** (Kapali et al., 2025, Sec. 4.2.1, Fig. 13). A second pole that shares neither the pair model nor the refit trim with the
rotation fit. The heads are linked into tracks (mutual nearest heads one step apart whose motion continues one step later); tracks that cover at least
7.5° of turn (half an hour) are kept. Each track's heads go to unit vectors through the chosen lens, and a small circle is fitted to them on the sphere:
the start is the normal of the plane through the points (smallest eigenvector of their covariance), then the centre that makes the angle to every point
the same, by least squares. The pole is the component-wise median of the centres. The results give the number of tracks, the median pole's offset from
the pole of the rotation fit, the scatter (median deviation), the share of tracks more than 3 times that off (reflections, satellites, aircraft), and the slope
of the per-track pole angle against the track's distance from the lens axis: near 0 when the lens rule fits, a slope when it stretches or squeezes the edge.
On VERITAS: 340 tracks, 0.11° from the rotation-fit pole, slope 0.008°/°; on ASK056 (28 Nov): 131 tracks, 0.03°, slope -0.001°/°.

**Scenes.** Every frame is reduced to a 96 px gray thumbnail. A run of frame differences above 5 times the clip's median (runs under 10 frames
apart joined) is a cut or a crossfade when the median background of up to 30 frames before differs from the one after (correlation under 0.9);
a light that comes and goes leaves the ground the same. `shots` splits a clip there. In the analysis the scenes give the place to cut when the camera
moved: on a 360 video (Arches, frames 203..3317, three views joined by crossfades) the pole of the thirds of the clip lies 89° apart and the run stops with
"The camera moved or the scene changed at frame 374 and 1133 and 2093; run each part separately (--frames): 203..320, 374..1103, 1133..2063, 2093..3317".
A fixed camera whose light changes (twilight, cloud) keeps one pole and runs as one clip.

**A camera that moved during the clip** (Kapali et al., 2025, Sec. 3.2, 5). The pole and the turn are fitted again on each third of the frames with the lens held.
When the pole pixels of the thirds lie further apart than 3 times the spread of the resampled pole for a third of the pairs, the results say
"The camera may have moved during the clip", give the frames, and give no latitude.

When either range is wider than 1° (and not over 3°), the results say in amber: "The footage does not pin the lens down; the latitude range is A to B."
All latitudes assume the camera points straight up. A tilt of t degrees moves the latitude by up to t degrees.

### Nights of one camera

`star-trails analyze FOLDER --batch` runs every video in the folder (one per night of one fixed camera) and lists the latitude of each
night with its ±, then the median and the spread (`OUT/batch_summary.csv`, each night's outputs in `OUT/NAME`).
One fixed camera should give the same latitude every night: nights more than 2° apart are flagged.

After the first pass the nights are ranked by pairs over median miss, and every other night is run again with the lens of the best night held
(`--lens-from`, below; Kapali et al., 2025, Sec. 2, 4.2.1, 5: intrinsics fitted once and held, a poor night still gives an estimate).
The spread then uses the held-lens latitudes, so it shows the camera, not lens noise. With the same lens, a pole that moves between two nights by more
than 3 times the spread of the two resampled poles is flagged: the camera moved. `batch_summary.csv` gives, per night and lens (own or held):
latitude, ±, pairs, median miss, pole pixel, its spread, the mean miss of the catalog stars when that check ran, and why a night has no latitude.

### A lens from an earlier run

`--lens-from RESULTS.json` holds the lens of an earlier run of the same camera (its centre, scale, rule and the rule's parameters, from `camera`
in the results JSON). Only the pole and the turn are fitted; the latitude of the free lens fit is shown next to it.

### Minutes between frames

When the stars move more than half the pair distance between frames (still sequences a few minutes apart), the pair distance is raised three times
(at most a quarter of the frame). After the first fit each head is matched to the head where the fit predicts it one step later (within 3 times the
median miss, mutual), and the fit is made again (Kapali et al., 2025, Sec. 4.2.1: cadences up to 15 minutes).

### Altitude and azimuth of every pixel

`--altaz-map` writes `NAME_altitude.npy` and `NAME_azimuth.npy` (float32, one value per input pixel, degrees, azimuth from north toward east,
NaN outside the covered sky) and `NAME_altaz.json` with the lens and the zenith used (the horizon zenith when it is good, else the lens axis):
a sky map from the footage alone, as the lookup tables of Kapali et al. (2025, Sec. 4).

## Footage only, and optional checks

By default every result comes from the footage alone: the pixels, and nothing else.
The window has the switch "Footage only (no outside sources)", on by default; the command line has `--footage-only` (the default) and `--with-checks`.
The results page says at the top "Derived from the footage alone" or "Footage result plus independent checks".
Values you type (`--lat`, `--interval`, `--mirrored`, `--mask`, `--frames`, `--lens`) are allowed in both modes and are shown as given by you.

Three independent routes to the same quantities:

1. **The footage alone** (default, the headline result): lens, pole, latitude, rotation and slope tests from the star motion.
2. **The lens database** (`--with-checks`, then `--camera`, `--lens-name`, `--focal` or what the files say, and `--lensfun DIR`):
   the projection and field the lens data expect, next to what the stars picked. `--lens-from-db` also fits with the lens held to the database
   and shows that latitude in its own section; the footage result stays as it is.
3. **Catalog stars** (`--identify`): the footage stars matched to the Yale Bright Star Catalogue (see Check against catalog stars).

The optional routes are cross-checks and calibration aids. They are never mixed into the footage result unless you ask for it.

### What the files say

With `--with-checks` the program also reads what the input carries and shows it in its own section, "What the files say":

- photos: EXIF date and time with its offset, GPS latitude, longitude and altitude, camera, lens, focal length, exposure, ISO and orientation (a mirrored orientation gives a warning),
- video: the format and stream tags from `ffprobe` (creation time, QuickTime location, encoder, frame rate),
- FITS frames (`.fits`, `.fit`): DATE-OBS, EXPTIME, SITELAT and SITELONG (or OBSLAT, OBSLONG, LAT-OBS), INSTRUME, XPIXSZ, FOCALLEN, XBINNING,
- dates and times in the file names (for example `image-20261127-231500.jpg`),
- `--ocr`: the burned-in caption, read with the `tesseract` command when it is installed, from the regions where the fixed-spot filter found changing text.
  The raw text is shown next to anything parsed from it; dates, times and "Lat ... Long ..." are parsed only when they are clear.

A latitude found there is shown next to the latitude from the stars, with the difference in degrees and km. Frame times give the time between frames
and the turn per frame it implies (360° × interval / 86,164.1 s), next to the fitted turn. `--interval-from-metadata` holds the turn to it, like `--interval`.
FITS frames can also be the input; they are read directly (8, 16 and 32-bit integer and float images).

### Lens data

- **lensfun** (https://github.com/lensfun/lensfun): give the folder of its XML files with `--lensfun DIR` (the `data/db` folder of the lensfun source,
  or the folder a lensfun package installs). The lensfun data are licensed CC BY-SA 3.0 and are not bundled.
- **All-sky cameras and lenses**: `data/allsky_lenses.csv` ships with the program. It lists sensors (pixel size, pixel count) and lenses
  (focal length, projection, field) of common all-sky cameras, each with the source page it comes from; a blank field means no source gave it.
  `--allsky-table CSV` adds your own table with the same columns:
  `make,model,kind,pixel_um,sensor_w_px,sensor_h_px,focal_mm,projection,fov_deg,image_circle_mm,source_url,notes`.

The expected scale is k = focal length / pixel size (the pixel size is scaled when the frame is smaller than the sensor),
and the expected field follows from the lens rule.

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

## Panoramas

`--kind panorama` reads a stitched horizontal star-trail panorama (one image; on a folder or a video the last frame).
The column gives the azimuth: azimuth = (x − x0) / f, with x0 the middle column.
The row gives the altitude through a vertical rule, with u = (horizon row − y) / f:

| Vertical rule | Altitude |
|---|---|
| equirectangular | altitude = u |
| cylindrical | altitude = atan u |
| Mercator | altitude = 2 atan(exp u) − 90° |

For each rule the scale f, the horizon row and the pole are fitted to the streak directions (structure tensor, as for one photo).
Texture that is not sky (rock, foliage, borders, text) has directions unrelated to the turn: the fit is made again twice on the points
that miss by less than 3 × the median (at least 2°), and the results give how many points were kept.
The rule with the lowest median miss is used; the results list all three.
The image need not span 360°. `--mask X,Y,W,H` leaves out a stitching seam, a watermark or a border.

The rows are taken as level. The streaks fix the axis in the image, but not a tilt about it:
a tilt about the line between the poles raises one pole and lowers the other by the same angle, the same as a change of latitude.
The horizon check measures that tilt when enough clear horizon is in view, and then gives the zenith.

The results give both ends of the axis with their altitudes and columns, the same two ends fitted from each half of the sky
with their azimuth separation (180° when both halves agree on one axis), and the columns where the celestial equator crosses the horizon.

| Panorama | Rule, median miss | Ends of the axis | Each half alone | Latitude | Listed |
|---|---|---|---|---|---|
| Lake Turkana, Kenya (J. C. Casado, 2013; watermark masked) | equirectangular, 2.05° | ±1.82° | +1.14° / −2.14°, 179.62° apart | 1.82° ± 0.04° | about 2° N |
| Equatorial Kenya (L. Zimmerman, 2002) | cylindrical, 1.41° | ±0.19° | +0.08° / −0.28°, 179.70° apart | 0.19° ± 0.03° | about 0° |

The hemisphere is not known from one image.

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
   It also includes the latitude change when the edge points rise or fall by 1° from one end of the clear arc to the other.

The Horizon section of the results gives the number of edge points, the azimuth covered by clear horizon (edge points within 1° of the plane),
how high the terrain sits, the quality, the tilt, the latitude from the horizon and the camera-up latitude next to it.
The input view and the 360 frame show the edge points (green on the horizon, grey raised by terrain) and the fitted horizon (magenta).
When the clear horizon covers less than 90° of azimuth, has fewer than 15 points, holds under 40 % of the edge points up to 10° above it,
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

## Fixed camera and equatorial mount

A camera fixed to the ground and a camera on an equatorial (star-tracking) mount record the same sky.
The two records differ by one rotation per frame about the celestial pole. Star Trails converts each into the other.

Both conversions turn directions with the Rodrigues formula, for a unit axis s and an angle a:

```
v' = v cos a + (s × v) sin a + s (s · v)(1 − cos a)
```

A pixel becomes a direction through the lens rule, the direction is turned, and the turned direction becomes a pixel again through the same lens rule.
The output is built backwards: for each output pixel the program finds the source pixel and reads it with bilinear sampling.

### Fixed camera to mount (software equatorial mount)

For fixed-camera footage, after the normal fit (lens, pole axis s, turn per frame a), frame i is turned back by −a (i − i_ref) about s.
The output pixel with direction v reads frame i at the direction R(s, a (i − i_ref)) v, with i_ref the middle used frame.
The stars hold still and draw points; the ground turns.

- `--software-mount` (window: the "Software mount" tab, button "Turn the frames back") writes `NAME_mount_view.mp4`,
  `NAME_mount_side_by_side.mp4` (fixed camera on the left, software mount on the right), the stacks `NAME_mount_fixed_stack.png`
  and `NAME_mount_stack.png`, and `NAME_mount.json`.
- The stacks are the per-pixel maximum of the frame differences (each frame minus the used frame before it: the newest piece of every trail),
  on a grid of at most 1024 px, with and without the turn. The results give the share of lit pixels (above 40) and a sharpness
  (mean squared Laplacian after a blur of 1 px).
- The turn per frame is also refined: the turn that lights the fewest pixels in the turned-back stack (scan from 0.90 to 1.10 times the fit,
  then a finer scan and the vertex of a parabola). It is shown next to the fitted turn.

ESO La Silla, 4K master (231 frames, stacks on a 1024 px grid):

| | Result |
|---|---|
| Turn per frame from the fit | 0.002716 rad (0.1556°) |
| Turn per frame with the fewest lit pixels | 0.002717 rad (+0.0 %) |
| Lit pixels, fixed stack | 25.04 % |
| Lit pixels, turned back | 0.86 % |
| Sharpness, fixed / turned back | 68.7 / 12.0 |

### Mount to fixed camera

For footage from a tracking mount the stars hold still and the ground moves. The program measures the camera rotation of every frame
from the ground and undoes it, so the ground holds still and the stars draw trails. Then it runs the normal analysis on the converted footage.

1. **Tracks.** Shi-Tomasi corners, spread over the frame, are followed from frame to frame with pyramidal Lucas-Kanade (KLT, 3 levels, 15 px window).
   A track is kept only when it tracks back to within 0.5 px of where it started.
2. **Cuts.** A jump in the brightness histogram, or most tracks lost at once, is a scene cut. The longest shot without a cut is converted; the results list the shots.
3. **Ground and sky.** Keyframes are chosen so that the faster tracks move about 4 px between them. Between two keyframes the stars hold still (under 1 px)
   and the ground moves. `--ground X,Y,W,H` (repeatable) gives the ground by hand instead.
4. **Rotation per frame.** Each pixel is a direction through the lens. The rotation R between two frames (3 degrees of freedom, about the lens centre)
   comes from the ground tracks with RANSAC (two-track samples, 1.5 px gate) and Horn's quaternion fit on the inliers.
   Ground that does not fit (near rocks with parallax, moving lights, bad tracks) is left out and counted.
   Every frame is fitted against the keyframe before it, and the keyframes are chained, so the ground direction v_ref of the reference frame is seen at R_i v_ref in frame i.
5. **Lens.** The default rule is rectilinear (`--lens` for another). `--fov` gives the field across the shorter side;
   without it the field is fitted: the field that makes long-baseline ground pairs fit one rotation best.
6. **The mount.** A perfect mount turns the camera about one fixed axis, its polar axis, at the sidereal rate: R_i = R(n, ω (i − i_ref)).
   The program fits n and ω to all frames (the rotation vector of R_i is n ω (i − i_ref)), and reports the axis (the polar alignment of the mount),
   the rate, the miss of the one-axis model and the spread of the rate between keyframes. A pan, a tilt or a change of rate of a motion-control head
   shows as a large miss or spread: the results then say "not one rotation about one fixed axis at a steady rate".
   With `--interval` the rate is compared with 360° × interval / 86,164.1 s; without it the interval that makes the rate sidereal is shown.
7. **The fixed view.** The output pixel with direction v reads frame i at R_i v. Parts of the view that frame i does not cover stay black.
   For very slow footage the trail analysis of the fixed view uses every k-th frame, so a star moves at least about 0.5 px between the frames it compares.
   It keeps the lens rule of the conversion and fits its own centre and scale.

`--from-mount` (window: Kind "tracked (equatorial mount) footage") writes `NAME_fixed_view.mp4`, `NAME_mount_to_fixed_side_by_side.mp4`,
`NAME_fixed_view_trails.png` (the trails of all converted frames), `NAME_mount_conversion.json`, and the normal outputs of the analysis of the fixed view (`NAME_fixed_view_...`).
The results also put the mount axis next to the pole of the trails of the fixed view.

Real tracked footage, a Milky Way clip of 443 frames at 460 x 258 px:

| | Result |
|---|---|
| Shots | one (no cut found) |
| Camera motion | tracked (stars still, ground moves) |
| Field, fitted to the ground motion | 62.6° across the shorter side (rectilinear) |
| Ground pairs that fit one rotation per frame | 99.1 % |
| One fixed axis | 0.0974° per frame, 43.0° in all; axis 140.7° from the lens axis (its other end 39.3° from it) |
| Miss of the one-axis model | rms 0.198° (0.73 px), rate spread 2.7 % between keyframes |
| At the sidereal rate | 23.3 s between frames |

The fixed view holds the ground still and the stars turn. At this size too few stars are found in the fixed view for the trail fit
(about 700 star positions), so the trail analysis stops there.

`star-trails shots VIDEO --out DIR` cuts a compilation into shots, says for each shot whether the camera was fixed (ground still, stars move),
tracked (stars still, ground moves) or panning (stars and ground move together), and converts the tracked shots.
On a 16 min compilation of Milky Way clips (29,983 frames read at 960 px) it found 81 shots: 11 tracked, 31 panning, 36 fixed, 3 too short or with too few features.
10 tracked shots were converted (one lost its ground at once); 6 of them fit one fixed axis at a steady rate (one-axis miss 0.25 to 1.06 px),
4 do not (miss 2.2 to 3.6 px, or a rate that changes between keyframes).

### Synthetic check

`star-trails mount-test OUTDIR` renders star dots and a textured far ground through a lens, with the camera fixed or on a mount that turns at the sidereal rate
(150 frames, 30 s apart, 0.002188 rad per frame), and runs both conversions:

| Case | A: turn per frame (true 0.002188 rad): fit / fewest lit | A: lit pixels, fixed / turned back | B: polar axis error | B: rate / true | B: one-axis miss | B: pole of the trails of the fixed view |
|---|---|---|---|---|---|---|
| Rectilinear 50°, 35° N | 0.002191 / 0.002184 | 1.90 % / 0.03 % | 0.27° (field given), 0.41° (field fitted: 50.84°) | 0.9991 | 0.09 px | 0.30° from the true pole |
| Rectilinear 50°, 30° S | 0.002194 / 0.002191 | 0.96 % / 0.02 % | 0.17° (field given), 0.14° (field fitted: 50.18°) | 1.0031 | 0.17 px | 0.56° from the true pole |
| Equisolid 180°, 35° N | 0.002189 / 0.002189 | 8.50 % / 0.14 % | 0.11° | 0.9968 | 0.06 px | 0.15° from the true pole |
| Equisolid 180°, 30° S | 0.002190 / 0.002190 | 8.26 % / 0.13 % | 0.12° | 0.9964 | 0.05 px | 0.13° from the true pole |

Each case classifies the tracked footage as "tracked (stars still, ground moves)". The fitted axis points to the north celestial pole in every case,
below the horizon at 30° S, since the ground turns right-handed about it.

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

## Ring spacing

The "Ring spacing" tab (after "Input + circles") draws rings every 10° from the fitted pole on the frame (or the trail stack), each labelled with
its angle from the pole, and writes the pixel gap between neighbouring rings along 8 directions around the pole. Every ring step is the same 10°
on the sky; the pixel gap changes with the distance from the pole and around the same ring. A chart gives the gap against the angle from the pole,
one line per direction, with a dashed line for equal on the sky; for a 360 frame the results also give the scale along the rings (W / 360 / cos alt)
and across them (H / 180).

A measured check uses no model: pairs of tracked stars that keep their distance on the sky over the run (spread under 0.3°). Their pixel distance,
divided by its median, is drawn against the frame. On the ESO 4K fisheye it changes by 10.3 % (median of the pairs) and up to 17.0 % (90 % of the pairs)
as the stars cross the frame; on the Arches 360 video (Delicate Arch, frames 203..1110, every 2nd) by 23.9 % and up to 31.0 %.
The declination layout shows the same rings as evenly spaced straight lines with the same labels: uneven in the frame, even when laid out by angle.
The tab changes no measured number. The HTML report, `--details` and `NAME_ring_spacing.png` carry the same rings and numbers.

<table><tr>
<td width="50%"><img src="docs/images/gui_ring_spacing.png" alt="Ring spacing, fisheye"><br><sub><b>Fisheye (ESO La Silla).</b> The gaps between 10° rings and the star pairs.</sub></td>
<td width="50%"><img src="docs/images/gui_ring_spacing_360.png" alt="Ring spacing, 360 frame"><br><sub><b>360 frame (Arches, Delicate Arch).</b> The gaps peak where the rings pass high in altitude.</sub></td>
</tr></table>

## Sky sphere

The "Sky sphere" tab paints every footage pixel at its direction on a unit sphere about the observer, and shows it
from the inside (drag to look around, scroll or the slider for the field) or from the outside,
with a marker for the observer at the centre. The inside view is a dome (an equidistant fisheye, up to 360°)
or a camera view (a pinhole, up to 150°). The mapping is the inverse of the fitted lens:

```
r      = √((x − cx)² + (y − cy)²)            distance of the pixel from the lens centre
θ      = rule⁻¹(r / k)                        angle from the lens axis (closed form, or Newton for polynomial and Brown)
φ      = atan2(y − cy, x − cx)                angle around the axis
v      = (sin θ cos φ, sin θ sin φ, cos θ)    unit vector in the lens frame
```

The view is laid out with the zenith in use (the horizon zenith when it is good, else the lens axis) as up and north from the pole,
so the pole sits where it is on the sky. Overlays: the fitted rotation axis through both poles (amber), the circles of fixed
declination every 15° (grey), the celestial equator (white) and the horizon when it is measured (magenta).
The source is the trail stack or the playback (frames or the running trails): played on the sphere, the trails grow as circles about the axis.
With "software mount" each frame is turned back about the axis by the fitted turn, so the stars stay fixed and the ground turns.

`--sphere-video` writes `NAME_sky_sphere.mp4` (1920 × 1080, 25 fps): 20 s looking around from the inside (one turn in azimuth,
the view rising and falling between 20° and 70° of altitude, 90° field), then 4 s of the sphere from the outside.

<table><tr>
<td width="50%"><img src="docs/images/gui_sky_sphere.png" alt="Sky sphere, inside"><br><sub><b>Inside.</b> ESO La Silla: the trails circle the south celestial pole on the dome; the ridge cuts the sky.</sub></td>
<td width="50%"><img src="docs/images/gui_sky_sphere_outside.png" alt="Sky sphere, outside"><br><sub><b>Outside.</b> The same sphere from outside, with the axis through both poles and the observer at the centre.</sub></td>
</tr></table>

## The window

Start the program with no arguments, or with `star-trails gui`.

1. Drop a folder of frames, an image or a video on the window, or press "Folder of frames..." or "File...".
2. Leave Kind on auto, or choose fisheye, equirect, photo or panorama. Choose "tracked (equatorial mount) footage" for footage from a tracking mount.
   Tick "mirrored" to flip the frames; the mirror check at the top of the results says when the star pattern points to a mirrored file, with a "Flip and re-run" button.
3. Leave the latitude blank to measure it from the stars (the camera is taken as pointed straight up, so the lens axis is the zenith).
   Type it (south negative) to set the zenith from it and to see both latitudes and their difference.
4. Press Run. The work runs in the background and the bar shows each step.
5. Press Export to write the images, the JSON and the HTML report to a folder.

The Results tab comes first. It reads from top to bottom: the footage, the stars found, the lens (with a worked example of θ for one pixel),
the pole and the latitude, the rotation test, the trail slope and a verdict built from the numbers. Technical extras sit under each "Details".
The other tabs show the input with circles of fixed declination, the stack, the 360 frame, the declination layout, the sky sphere, the residuals of the fit,
the lens models, the rotation test, the slope histograms and the software mount (the frames as filmed next to the converted frames, with playback and the two stacks). The Lens field picks the lens model (auto by default).
The checkbox above the image tabs turns the circles on and off.

The Input, 360 frame and declination tabs play the footage. The circles stay on top, so each star can be watched moving along its circle.
Under the image: play and pause, a frame slider, the speed in frames per second, loop, "trails" (each star draws its own trail as the clip plays),
"star heads" (rings on the stars found in the current frame) and "all frames" (also the frames left out of the analysis).
Before playback starts, each tab shows a still: a dark frame used in the analysis, or the stack.

<p align="center">
  <img src="docs/images/gui_playback.png" alt="Playback of the ESO footage with the circles of fixed declination and the star heads of the current frame" width="100%">
  <br><sub>Playback: frame 116 of the ESO 4K footage, the circles of fixed declination (amber) and the star heads found in this frame (cyan rings).</sub>
</p>

### Every tab

ESO La Silla 4K footage, rendered offscreen at twice the pixel density.

<table>
<tr><td width="50%"><img src="docs/images/gui_results.png" alt="Results tab"><br><sub><b>Results.</b> The numbers from top to bottom, with the verdict.</sub></td><td width="50%"><img src="docs/images/gui_input_circles.png" alt="Input + circles tab"><br><sub><b>Input + circles.</b> One frame with the circles of fixed declination.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_stack.png" alt="Star trails, stacked here tab"><br><sub><b>Star trails, stacked here.</b> The trail stack built from the frames.</sub></td><td width="50%"><img src="docs/images/gui_360_frame.png" alt="360 frame tab"><br><sub><b>360 frame.</b> The same pixels by azimuth and altitude.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_declination_layout.png" alt="Declination layout tab"><br><sub><b>Declination layout.</b> The same pixels by angle around the pole and distance from it.</sub></td><td width="50%"><img src="docs/images/gui_sky_sphere.png" alt="Sky sphere, inside tab"><br><sub><b>Sky sphere, inside.</b> The footage on a sphere about the observer.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_sky_sphere_outside.png" alt="Sky sphere, outside tab"><br><sub><b>Sky sphere, outside.</b> The same sphere from outside, with the axis.</sub></td><td width="50%"><img src="docs/images/gui_residuals.png" alt="Residuals tab"><br><sub><b>Residuals.</b> How far each predicted star position lands from where it was seen.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_lens_models.png" alt="Lens models tab"><br><sub><b>Lens models.</b> Each lens rule fitted to the same pairs, and its miss in rings.</sub></td><td width="50%"><img src="docs/images/gui_rotation_test.png" alt="Rotation test tab"><br><sub><b>Rotation test.</b> One rotation predicting stars 5, 30 and 90 frames later, with the controls.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_slope_histograms.png" alt="Slope histograms tab"><br><sub><b>Slope histograms.</b> The tilt of the real trails next to the fixed and the drifting sky.</sub></td><td width="50%"><img src="docs/images/gui_software_mount.png" alt="Software mount tab"><br><sub><b>Software mount.</b> The frames as filmed next to the frames turned back about the pole.</sub></td></tr>
<tr><td width="50%"><img src="docs/images/gui_playback_trails.png" alt="Playback with trails tab"><br><sub><b>Playback with trails.</b> Each star drawing its trail in the declination layout.</sub></td></tr>
</table>

## The command line

```
star-trails analyze INPUT [--kind fisheye|equirect|photo|panorama] [--pole north|south] [--lat DEG] [--out DIR] [--size WxH] [--step N]
                          [--lens auto|equidistant|equisolid|stereographic|orthographic] [--dec-top DEG]
                          [--mask X,Y,W,H]... [--frames A..B] [--center-from circle|fit] [--interval SECONDS]
                          [--height M] [--fov DEG] [--center X,Y] [--credit TEXT] [--details] [--video] [--video-size WxH] [--mirrored]
                          [--footage-only | --with-checks [--ocr] [--lensfun DIR] [--allsky-table CSV] [--camera NAME]
                           [--lens-name NAME] [--focal MM] [--lens-from-db] [--interval-from-metadata] [--identify]]
```

| Option | Meaning |
|---|---|
| `--kind` | Blank: one image is a photo; a video tagged as spherical (equirectangular projection in its stream side data, as YouTube 360 files are) is equirect whatever its ratio; untagged frames between 1.8 and 2.1 times as wide as high are equirect, with a note naming the ratio; other frames are fisheye. The results say which kind was used and why. `panorama`: a stitched horizontal panorama (see Panoramas). A kind that is given always wins over the frame shape. |
| `--lat` | Latitude of the camera in degrees, south negative. Blank: measured from the stars. Given: sets the zenith (fisheye) and is shown next to the latitude from the stars. |
| `--out` | Output folder. Default: `star_trails_out` next to the input. |
| `--size` | Size of the 360 frame and the declination layout. Default `3200x1600`. |
| `--step` | Frame gap of the head pairs. Default: the largest gap up to 5 with gap x (median star motion per frame) under half the pair distance. |
| `--lens` | Lens rule: `equidistant`, `equisolid`, `stereographic`, `orthographic`, `rectilinear`, `polynomial` or `brown`. Default `auto` (see Camera models). |
| `--work-dir` | Folder where the frames of a video are unpacked (window: "Work folder", remembered between sessions). Blank: the system temp folder. Before unpacking, the room needed (frames × width × height × about 1.5 bytes) is compared with the free space; when it is short the run stops with "Needs about X GB in FOLDER, Y GB free" and nothing is written. The frames are deleted when the run ends (`--keep-frames` keeps them); leftover folders of runs that ended without cleaning up are removed at the next start. |
| `--frame-step` | Use every Nth frame (window: "Frame step"). With a video only the frames of `--frames` and the step are unpacked (an ffmpeg select filter), named by their frame number in the video; the interval is multiplied by N. The progress shows the frames written of those expected and the time left. Closing the window stops its ffmpeg and removes the frames it was writing. |
| `--mirrored` | The footage is mirrored left to right (some all-sky cameras save the sky as seen from below). Every frame is flipped first. |
| `--video-size` | Largest size of the videos the app writes (playback with `--video`, mount views, side by sides). Default `1920x1080`: frames are scaled down only, with the aspect ratio kept; a side by side fits 1920 px wide. The analysis always uses the full input resolution. Works with every command. |
| `--pole` | One photo: `north` or `south`, the celestial pole in view. A photo has no sense of rotation, so without it the pole is not named; `--lat` never names it. |
| `--footage-only`, `--with-checks` | Footage only, no outside sources (the default), or allow checks against outside sources. The footage-only results are the same either way. |
| `--identify` | With `--with-checks`: check against catalog stars (see Check against catalog stars). |
| `--dec-top` | Declination at the top of the layouts. Default: the top of the covered sky, rounded up to 10 deg. |
| `--fov`, `--center` | Photo mode, fisheye: field across the shorter side of the frame, and the lens centre in pixels. |
| `--credit` | Footage credit printed in the report. |
| `--details` | Also print the technical extras of each section. |
| `--mask` | A region to leave out, x, y, width and height in frame pixels. Repeat it for more regions. |
| `--frames` | Use only frames A to B, counted from 1. |
| `--center-from` | Fisheye lens centre: `fit` (default; fitted from the stars, started at the image circle) or `circle` (held on the image circle). |
| `--interval` | Seconds between frames. Holds the turn per frame at 360° × interval / 86,164.1 s. |
| `--footage-only` | The default: nothing but the pixels is used. |
| `--with-checks` | Also read what the files say and allow the checks below; each is shown in its own section. |
| `--ocr` | Read the burned-in caption with `tesseract`. |
| `--lensfun`, `--allsky-table` | Lens data: a lensfun XML folder; an extra all-sky table. |
| `--camera`, `--lens-name`, `--focal` | Camera, lens and focal length for the lens data (default: what the files say). |
| `--lens-from-db` | Also fit with the lens rule and scale held to the lens data; shown in its own section. |
| `--interval-from-metadata` | Hold the turn per frame to the frame times in the files. |
| `--height` | Camera height above a sea or flat-plain horizon, in metres. The horizon dip, 1.76′ × √h, is taken off in the horizon fit. |
| `--software-mount` | Also turn every frame back about the fitted pole (see Fixed camera and equatorial mount). |
| `--from-mount` | The footage comes from a tracking mount: convert it to the fixed view first, then analyse it. With `--ground X,Y,W,H` (repeatable) and `--mount-width N` (the width a video is read at, default 1280). |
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
With `--lens auto` every rule is fitted and the rule with the lowest information criterion wins: 4n ln(median miss) + (extra lens parameters) × ln(2n), for n pairs (the Bayesian information criterion of 2n residuals, with the scale of the misses taken from the median miss). An extra parameter counts when it lowers the miss by more than chance does with that many pairs.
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
   Stars that move little against their own size leave weak differences between neighbouring frames.
   When the differences find fewer than a quarter of the star dots of the used frames, each frame is compared with the frame 2, 4 or 8 before it,
   as long as that finds more heads (footage that builds up its own trails is left as it is). The results note the gap used.
   With fewer than 20 star pairs the fit stops and says so: the stars are too few, too faint or move too little in the footage.
   Frames left out: a change in mean brightness against the frame before of more than 8 median deviations (at least 2 gray levels),
   a mean more than 6 median deviations (at least 20 gray levels) above the clip's median, or more than 20 % of the pixels saturated.
   For footage that does not build up trails also: fewer than half the star dots of the clearest frames (star dots: blobs of 2 to 40 px
   above 20 in the high-pass image, in a disk of 0.35 of the frame around its centre), then a sky background (the median of that disk)
   more than 6 median deviations (at least 20 gray levels) above the darkest tenth of the frames left.
   Footage builds up its own trails when under 15 % of the changes of the star pixels between frames are a star leaving a pixel.
   Image circle (fisheye): the strongest bright-to-dark step on 720 rays out from the centre of the median of the 15 brightest frames
   (twilight or day frames, where the lens edge stands out) when the clip has frames 20 gray levels above its median, else of up to 31 used frames,
   fitted with a circle and trimmed four times; it counts when the edge points fit within 5 % of the radius.
   Heads beyond 0.95 of its radius are left out, the fit starts at its centre with its edge at 90° from the lens axis,
   and with `--center-from circle` the centre is held on it.
   Heads at a spot (a cell of 4 px on a 1024 px grid) that shows a head in more than 30 % of the frame differences are left out.
   Trails: the stack is the per-pixel maximum over the used frames of (frame minus its mean over a box of 13 px on a 1024 px grid), clipped at 0.
   When the footage does not build up its own trails, the stack is used for the 360 frame, the declination layout and the slope test.
2. Pairs. Heads of difference k matched to the nearest head of difference k + 5, for k = 0, 3, 6, ...
   A pair is kept only when the match is mutual (the head at k is also the nearest to the head at k + 5) and a star moves smoothly:
   a head of difference k + 10 lies within 1 px + 0.3 × (the step) of the head at k + 5 plus the same step again.
   A random neighbour seldom passes. On the VERITAS clip this halves the median miss (0.72 to 0.35 px), the refit drops 4 % of the pairs
   instead of 32 %, and the fitted lens centre lands 2 px from the centre found from catalog stars (22 px before).
3. Fit. One rotation about one fixed axis explains every pair:

```
s  = (sin u cos w, sin u sin w, cos u)
v' = v cos a + (s x v) sin a + s (s . v)(1 - cos a)
```

   The first head of a pair goes to a direction, is turned by a about s, and goes back to a pixel. The fit minimises the pixel distance to the second head.
   Fisheye: 6 parameters (cx, cy, k, u, w, a). 360 frame: 3 parameters (u, w, a).
   Loss: soft-L1 with f_scale 2 px. Starts: u = 30, 50, 70 deg; w every 45 deg; a = +0.01 and -0.01. The start with the lowest cost wins.
   The solver is a port of `scipy.optimize.least_squares` (trust region reflective, exact solver).
   Mismatched pairs (a head paired with the wrong star) still pull a soft-L1 fit: they lower the fitted turn and move the pole away from the equator.
   So the fit is then made again twice, each time on the pairs that miss by less than 3 × the median miss of the pairs at a similar
   distance from the centre (8 rings; at least 1.5 px). The limit is set per ring because the noise of a head, and its motion in pixels,
   change from the centre to the edge: one limit for all would drop good pairs from the noisier rings first.
   On synthetic star pairs with 10 % mismatches this takes the latitude error from up to +0.48° to within ±0.12°; without mismatches the error was already near 0.
   With noise that grows toward the edge (4 × at the 90° circle) the errors are +0.5° to +1.3° without the refit, +0.4° to +1.0° with one limit for all
   pairs, and +0.05° to +0.64° with the limit per ring (`examples/latitude_bias.rs`).
   A fisheye fit is kept only with its centre within one span of the pairs' extent and its scale between 0.02 and 20 spans;
   the scale enters as |k|. A lens rule without such a fit is left out of the comparison.
4. Lens model. The equidistant fit runs from the grid of starts. The other models start from it: once with the equidistant solution itself (scale matched at 60°, extra parameters 0), and with the frame edge at 87 deg from the lens axis and u shifted by 0, +0.2 and -0.2 rad.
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
The lens comes from `--fov` and `--center`, or from the image circle (taken as 180 deg). With neither, the scale and the lens centre are
fitted from the streaks too, starting from 180 deg across the shorter side and the frame centre.
The fit starts from a grid of axes and from where the streak normals meet: every streak point votes along the line through it
perpendicular to the streak, and trails that circle one point send their lines through it. Up to two peaks are used, one for each
end of the axis. One axis then explains the streaks on both sides, so trails that curve the opposite way below the far pole help fix it.
With `--lens auto` each rule without extra parameters is tried and the lowest median angle miss is used.
When the median angle miss is over 2.5°, the circles do not follow the streaks: the results say "No verdict: the fit is not good enough".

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

The tables below are from v0.2.2 and earlier, before the refit without mismatched pairs (v0.2.3); they show that the port gives the reference
numbers for the same method. From v0.2.3 the fit is made again without mismatched pairs, so the lens, pole and latitude numbers differ.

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

ESO 4K master (231 frames, 4096 x 4096, detected on the 2048 px grid), `--lat -29.26 --dec-top 60`, v0.2.2.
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

The tests (59) cover the Rodrigues rotation, the camera round trips, a synthetic fisheye video fitted back to its lens and axis,
a synthetic 360 video fitted back to its pole and latitude, a synthetic fisheye video on the zenith that gives back its latitude (35° S),
a synthetic photo fitted back to its pole,
synthetic equator footage and photos (latitude 0, 5° N and 5° S, and a camera tilt of 2° toward the north pole) fitted back to both ends of the axis,
synthetic fisheye trail images (tilts of 0, 2 and 5° in four directions, a flat horizon with three hills) and a normal lens aimed at the pole,
fitted back to their zenith, tilt and latitude from the horizon, and a fisheye whose image circle ends above the horizon (no horizon found),
the slope of a fixed sky (about 0) and of a drifting sky (about 0.25), the control skies of a northern sky on a wide frame
(one rotation fits at every gap), and the NumPy random generator.
The star check is tested on synthetic footage of catalogue stars: both poles, mirrored and not, several lens rules, with and without trails;
each gives back the right pole and mirror and a lens miss under 1 px; the mirror check alone decides the same four cases.
Further tests: the control skies and their per-comparison gates (a 60° rectilinear field), smooth-motion pairing, the frame gap for slow stars,
the per-track small circle and its pole, a camera that tips mid-clip, sparse cadence, the per-track release rule, the three panorama rules,
a wide photo without lens data, the four-term polynomial, the planets (the Sun at J2000), the horizon-frame attitude and sidereal time,
the `.npy` header, `--lens-from`, the batch summary, the mirror-check margin, explicit kinds and the pole of one photo.

Screenshots of the window, rendered offscreen:

```
STAR_TRAILS_INPUT=<frames> STAR_TRAILS_SHOTS=<folder> cargo test --release screenshots -- --ignored
```

## Validation of v0.2.7

The dev and holdout figures below come from an earlier v0.2.7 release-candidate build. Its commit was not recorded. They are not results of this release. The full pool was not run again on the release build.

| Build | Set | Clips with a latitude | Median signed error | Median absolute error | Within 3° | Wrong hemisphere |
|---|---|---|---|---|---|---|
| v0.2.7 release candidate | dev | 45 of 84 | +0.25° | 1.50° | 38 of 45 | 0 |
| v0.2.7 release candidate | holdout | 9 of 35 | -0.21° | 1.75° | 5 of 9 | 0 |

- From v0.2.6 to the release candidate, dev coverage rose from 37 to 45 of 84 clips. The dev median absolute error rose from 1.34° to 1.50°. Holdout coverage stayed at 9 of 35.
- The earlier tag rule was not met. It required more coverage, with no worse median absolute error and no smaller share within 3°, on dev and holdout. The owner chose to release.
- Holdout influenced the development of v0.2.7. It is a regression check, not independent evidence. The edge-tilt condition of the per-track rule was added after holdout results were seen. Holdout results were also looked at for the 90° horizon arc limit and for a lens-centre cap that was removed before release.
- A clip in the wrong hemisphere counts as a clip with a latitude, and its signed error is included.
- These figures score the latitude from the stars. They do not test the latitude from the horizon, the 90° arc limit or the held-centre check. Neither the 90° limit nor the held-centre check was tested on the CTIO clip.

## References

The methods below are used in the code. Each entry names where it is used.

- Aoki, S., Guinot, B., Kaplan, G. H., Kinoshita, H., McCarthy, D. D., & Seidelmann, P. K. (1982). The new definition of universal time. *Astronomy and Astrophysics*, 105, 359-361. (Greenwich mean sidereal time, catalog check with time and site.)
- Bennett, G. G. (1982). The calculation of astronomical refraction in marine navigation. *Journal of Navigation*, 35(2), 255-259. (Refraction at the pole's altitude, horizon section.)
- Bigün, J., & Granlund, G. H. (1987). Optimal orientation detection of linear symmetry. *Proceedings of the First International Conference on Computer Vision*, 433-438. (Structure tensor: streak direction in photos and the slope test.)
- Branch, M. A., Coleman, T. F., & Li, Y. (1999). A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems. *SIAM Journal on Scientific Computing*, 21(1), 1-23. (Trust-region least squares, ported from SciPy's `least_squares`.)
- Brown, D. C. (1966). Decentering distortion of lenses. *Photogrammetric Engineering*, 32(3), 444-462. (Brown lens rule.)
- Efron, B. (1979). Bootstrap methods: Another look at the jackknife. *The Annals of Statistics*, 7(1), 1-26. (Resampled spread of the pole and the latitude.)
- Fischler, M. A., & Bolles, R. C. (1981). Random sample consensus: A paradigm for model fitting with applications to image analysis and automated cartography. *Communications of the ACM*, 24(6), 381-395. (RANSAC: horizon plane, mount-to-fixed rotations.)
- Hoffleit, D., & Warren, W. H., Jr. (1991). *The Bright Star Catalogue* (5th rev. ed.). NASA Astronomical Data Center. (Catalog star check.)
- Kapali, S., Henderson, M. P., Riccobono, J., Migliozzi, M. A., & Kerr, R. B. (2025). Auto-Cal: Automated and continuous geo-referencing of all-sky imagers using fisheye lens modeling and star tracks. arXiv:2508.17146. (Per-track small-circle pole, Sec. 4.2.1 and Fig. 13; a lens held from an earlier fit, Sec. 2 and 4.1.1; nights of one camera with the best lens held and a moved camera flagged, Sec. 3.2, 4.2.1 and 5; mean Euclidean error, Sec. 6; sparse cadence, Sec. 4.2.1; median filter before dots, Sec. 4.2.1; altitude and azimuth maps, Sec. 4; camera tilt and yaw in the horizon frame from catalog stars, time and site, Sec. 3.1, 4.2.2 and Fig. 6; four-term Kannala-Brandt rule, Eq. 1, and separate Fx and Fy, Sec. 4.1.1; planets left out, Sec. 4.2.1.)
- Kannala, J., & Brandt, S. S. (2006). A generic camera model and calibration method for conventional, wide-angle, and fish-eye lenses. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 28(8), 1335-1340. (Polynomial lens rule.)
- Lieske, J. H., Lederle, T., Fricke, W., & Morando, B. (1977). Expressions for the precession quantities based upon the IAU (1976) system of astronomical constants. *Astronomy and Astrophysics*, 58, 1-16. (Precession of catalog positions.)
- Standish, E. M. *Keplerian elements for approximate positions of the major planets*. JPL Solar System Dynamics. https://ssd.jpl.nasa.gov/planets/approx_pos.html (Planet positions, catalog check with time.)
- Lucas, B. D., & Kanade, T. (1981). An iterative image registration technique with an application to stereo vision. *Proceedings of the 7th International Joint Conference on Artificial Intelligence*, 674-679. (Feature tracking on the ground, mount to fixed.)
- Rodrigues, O. (1840). Des lois géométriques qui régissent les déplacements d'un système solide dans l'espace. *Journal de Mathématiques Pures et Appliquées*, 5, 380-440. (Rotation of a direction about an axis.)
- Schwarz, G. (1978). Estimating the dimension of a model. *The Annals of Statistics*, 6(2), 461-464. (Information criterion for the choice of lens rule.)
- Shi, J., & Tomasi, C. (1994). Good features to track. *Proceedings of the IEEE Conference on Computer Vision and Pattern Recognition*, 593-600. (Feature selection on the ground, mount to fixed.)
- Lensfun contributors. *Lensfun: Lens correction database* [Data and software]. https://github.com/lensfun/lensfun (CC BY-SA 3.0 data; optional lens database check.)

### Related work

These papers calibrate all-sky cameras by matching catalog stars. Star Trails' optional catalog check works the same way; its default footage-only route uses the star motion alone.

- Antuña-Sánchez, J. C., Román, R., Bosch, J. L., et al. (2022). ORION software tool for the geometrical calibration of all-sky cameras. *PLoS ONE*, 17(3), e0265959. https://doi.org/10.1371/journal.pone.0265959
- Kapali, S., Henderson, M. P., Riccobono, J., Migliozzi, M. A., & Kerr, R. B. (2025). Auto-Cal: Automated and continuous geo-referencing of all-sky imagers using fisheye lens modeling and star tracks. arXiv:2508.17146.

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
