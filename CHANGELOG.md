# Changelog

All releases of Star Trails. Dates are UTC.

## v0.2.7 (2026-11-30)

- Per-track pole as a second check on the latitude: when it lies within 0.6° of the pole of the rotation fit (scatter at most 3°, 40 tracks or more)
  and the camera is seen to point up (edge of the sky with trails measured all round, amplitude at most 5°), a field under 120°,
  a spread of the method choices up to 5° or a resampling spread up to 1.5° no longer hold the latitude back.
  A per-track pole more than 1° from the rotation-fit pole holds the latitude back whatever else passes.
- Work folder for the unpacked frames (`--work-dir`, window field remembered between sessions), a check of the free space before unpacking,
  frames always deleted at the end (`--keep-frames` keeps them), leftover folders of ended runs removed at start; `--frame-step N` (window: "Frame step").
- Only the chosen frames of a video are unpacked (`--frames`, `--frame-step`), named by their frame number; progress shows frames written and the time left; closing the window stops its ffmpeg and removes its frames.
- A video tagged as spherical (equirectangular) is read as a 360 frame whatever its ratio (a 3840 × 2048 YouTube 360 file was taken for a fisheye); untagged ratios 1.8 to 2.1 too, with a note; the results give the kind and why.
- Scenes: cuts and crossfades between views found from runs of frame differences where the ground changes; `shots` splits there.
  A camera that moved or a scene change in a 360 video (the pole of the thirds of the clip apart) stops the run and names the parts to run separately.
- `--dim-ground` (window: "dim the ground"): the ground below the horizon dimmed in the 360 frame and the declination layout.
- Ring spacing tab: rings every 10° from the pole with the pixel gap between them along 8 directions, a chart of the gaps, and the pixel distance of tracked star pairs over the run; in the report, `--details` and `NAME_ring_spacing.png`.
- README complete for every feature, with screenshots of every tab at 2x; this changelog.

## v0.2.6 (2026-11-29)

Methods of Kapali et al. (2025), Auto-Cal:

- Per-track pole: heads linked into tracks of at least 7.5° of turn, one small circle each on the sphere, median of the centres;
  scatter, offset from the rotation-fit pole and the slope against the distance from the lens axis (a lens-rule check). Its latitude joins the method choices.
- A camera that moved during the clip: pole and turn fitted again on each third of the frames with the lens held; a jump beyond the resampling spread gates the latitude.
- `--lens-from RESULTS.json`: the lens of an earlier run held; only the pole and the turn are fitted.
- `--batch`: the best night's lens held for the other nights, one lens for the spread; a pole that moves between nights is flagged; more columns in `batch_summary.csv`.
- Mean miss next to the median (pairs; matched catalog stars).
- Sparse cadence: a larger pair distance when stars move far between frames, and pairs matched again by the predicted position.
- 3 × 3 median before star dots are counted and found.
- `--altaz-map`: altitude and azimuth of every input pixel as float32 `.npy`, with the lens and the zenith used.
- Catalog check (with `--with-checks`): camera tilt, its azimuth and the yaw in the horizon frame from catalog stars, a time and a site
  (`--lon`, `--time`); four-term Kannala-Brandt rule and a fitted aspect in the catalog lens fit; planets left out of the match when the time is known.

## v0.2.5 (2026-11-29)

- Sky sphere tab: the footage painted on a sphere about the observer, seen from inside or outside, with the axis, circles of fixed
  declination, the equator and the horizon; playback, running trails and software mount on the sphere. `--sphere-video` writes a look-around video.
- One photo: the pole starts from where the streak normals meet (both ends of the axis), the scale and the centre are fitted when nothing fixes them,
  and a median streak miss over 2.5° gives no latitude.

## v0.2.4 (2026-11-29)

- Stated ± of the latitude adds the spread of the method choices (lens rules within 10 %, centre held or fitted, refit trim) to the resampling spread;
  no latitude when the method choices are over 2° apart or the resampling spread is over 1° (1 sd).
- Lens rule chosen by an information criterion (BIC) instead of a fixed penalty per parameter.
- "The camera may not point straight up" warning from the edge of the sky with trails.
- `--batch` for the nights of one camera.
- Controls gated per comparison: failing rotation-test controls (a narrow field the drifting stars leave) drop only the rotation test;
  the rotation test counts a star only while it is inside the frame.
- Mirror check (on by default, report only): the pattern of the bright stars against a catalogue says whether the footage looks mirrored;
  "Flip and re-run" in the window, `--mirrored` named on the command line, `--no-mirror-check` to skip it.
- Panorama fit made again without non-sky texture.

## v0.2.3 (2026-11-29)

- Pairs: mutual nearest heads whose motion continues one step later; each lens rule also starts from the equidistant solution (removed the lean of the latitude toward the equator).
- Rectilinear, polynomial (Kannala-Brandt) and Brown lens rules; framing check for the latitude; `--mirrored`; automatic pair step.
- Quality gate for the verdict and the latitude; refit without mismatched pairs (per ring); bounds on the lens centre and scale; control skies that must behave.
- Footage-only and with-checks modes; metadata (EXIF, FITS, file names, OCR), lens database check, catalog star check (Yale Bright Star Catalogue).
- Both ends of the axis (two-pole mode) and the horizon from the footage (zenith, tilt, latitude, `--height`).
- Panorama input kind (equirectangular, cylindrical, Mercator rules); explicit `--kind` wins over the frame shape; `--pole` for one photo.
- Software equatorial mount and mount-to-fixed conversions (`--software-mount`, `--from-mount`, `mount-test`, `shots`).
- Wider frame gap for slow stars; written videos fit 1920 × 1080 (`--video-size`).

## v0.2.2 (2026-11-28)

- Image circle, star-dot and background frame selection, centre held on the circle, `--interval`, latitude checks and warnings.

## v0.2.1 (2026-11-28)

- Trail stack for footage without trails, bright-frame and fixed-spot filters, masks, frame range; playback in the window and `--video`.

## v0.2.0 (2026-11-28)

- Latitude from the stars with a bootstrap spread; structured results page in the window, the terminal and the report.

## v0.1.0 (2026-11-28)

- Core pipeline and command line: star heads by frame differencing, one rotation about one axis fitted with the lens, reprojections (360 frame, declination layout), slope test against fixed and drifting control skies.
- Fisheye lens models with an automatic choice, long-gap rotation test, 2048 px detection grid for large frames.
- Window with tabs, worker thread, export and an offscreen screenshot test.
