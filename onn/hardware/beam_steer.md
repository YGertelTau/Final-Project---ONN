# beam_steer

## Purpose

Steer the SLM's first diffraction order onto a target on the camera (by default the
sensor centre) with a **blazed grating**, then hold it there. Built from the first
steering trial on 2026-12-06, where the beam arrived off axis.

Uses [`meadowlark.py`](meadowlark.py) for the SLM and [`zelux`](zelux.md) for the
camera. The algorithm part only needs objects with `write_pattern()` and `snap()`, so
it also runs on simulated hardware.

## How it works

A blazed grating (a linear phase ramp with `fx`, `fy` cycles per SLM pixel) tilts the
reflected beam by θ ≈ λ·f / 8 µm. On the camera the steered spot moves linearly with
the grating frequency:

```
p = A · (fx, fy) + c        p = spot position on the camera (x, y) in pixels
```

- **`scan`** shows gratings along ±x and ±y (periods 64 → 6 px) and, for each one,
  finds the light that *appeared* relative to a flat-SLM frame. Taking the difference
  isolates the steered order from the 0th order and stray light. Then:
  - **Tracking:** each direction runs from weak to strong gratings, and each new spot
    must lie near the position extrapolated from the previous ones. When the +1 order
    leaves the sensor, the direction stops. Without tracking, the scan latched onto
    the −1 order on the other side, which is ~1/3 as bright here, and the fit was
    wrong (first run on 2026-12-10).
  - **Not used:** spots touching the sensor edge, faint fragments of a spot sliding off
    it (< 20 % of the direction's median brightness), and spots within 60 px of the
    0th order (they overlap it, which biases the centroid).
  - **Sign check:** the two directions of an axis must move in opposite directions. If
    they move the same way, the dimmer one followed the −1 order, and its points are
    kept with f negated.
  - **Fit:** a least-squares fit with iterated outlier rejection gives A and c, saved
    to JSON.
- **`centre`** computes the grating for the target from the calibration, then corrects
  it with **damped** feedback (60 % steps). It follows the blob nearest the predicted
  position, so other orders and stray spots are ignored. The final grating stays on
  the SLM.

## CLI

```bash
python onn\hardware\beam_steer.py scan                                         # -> scratch/beam_steer/steering_calibration.json
python onn\hardware\beam_steer.py centre --hold
python onn\hardware\beam_steer.py centre --target 400 700 --hold               # other target
python onn\hardware\beam_steer.py show   --f -0.10075 0.0633 --hold            # just show a grating
python onn\hardware\beam_steer.py selftest
```

- `--hold` keeps the grating on the SLM until Enter. `--hold-file PATH` holds it
  until that file exists, for scripted or remote use.
- `--exposure` sets the camera exposure in µs (default 40, the minimum).
- Opening the SLM takes ~1 min (LUT load), so every command takes at least that long.
- The calibration depends on the setup: rerun `scan` whenever the SLM, camera or
  beam moves. Its default place is `scratch/beam_steer/steering_calibration.json`
  (gitignored; `--calib` for another file). `slm_lut` reads it from there to check
  where the 1st order is.
- `centre` stops with an error if the spot is not within 1 px of the target after 10
  steps (usually a saturated spot), instead of returning an unfinished result.
- After a successful `centre`, the final grating is saved as a mask,
  `scratch/slm_masks/steer_centre_<YYYYMMDD>.npy` (or `steer_x<X>y<Y>_…` with `--target`),
  so [`slm_masks`](slm_masks.md) can show it together with a data mask.

## Python API

```python
from beam_steer import blazed, scan, centre, SteeringCalibration, STEERING_CAL

with MeadowlarkSLM() as slm, ZeluxCamera(exposure_us=40) as cam:
    cal, log = scan(slm, cam)                 # fit p = A·f + c
    cal.save(STEERING_CAL)                   # scratch/beam_steer/steering_calibration.json
    f, pos, hist = centre(slm, cam, cal)      # grating left on the SLM
    # ... measure while the grating is displayed ...
```

`blazed(fx, fy)` returns the 10-bit pattern (1200×1920). `grating_frequency(gray)`
inverts it. `blobs(img, bayer_phase, ref=None)` lists bright spots on the red Bayer
sites (signal-weighted centroid, sum, peak, saturated pixels, edge flag).

## First trial (2026-12-06)

The beam's 0th order landed in the sensor's top-left corner (≈ 96, 30). Results:

- **Scale:** ≈ 5,270 camera px per cycle/SLM px on both axes, with the camera axes
  rotated a few degrees from the SLM's. Without a lens, that puts the camera ≈ 23 cm
  from the SLM.
- **Sign:** negative `fx` moves the spot right on the camera; positive `fy` moves it
  down.
- **Centred:** the spot reached (720.5, 540.1), 0.5 px from the sensor centre, with
  `f = (-0.10075, +0.0633)`, periods ≈ 9.9 px (x) and 15.8 px (y).
- **Overshoot:** undamped feedback swung back and forth (the spot is saturated, so
  each measured position is slightly off); 60 % steps converged in 2 iterations.

## Calibration on 2026-12-10

0th order at (415, 294). `scan` gave A = [[−5204, −211], [−184, 5188]], c = (416.1,
293.2): **5,200 camera px per cycle/SLM px on both axes, rotated +2.0°, mirrored** (+fx
moves the spot left on the camera). Fit RMS 1.2 px over 25 points. Only the 6 px
grating was rejected (its spot merged with another).

## Known issues

- **Saturation:** even at 40 µs the spots are saturated. Positions are still
  usable; intensities aren't. Put an **ND filter (OD ~2–3)** in front of the camera
  before any intensity measurement.
- **Several orders on the sensor:** besides the steered +1 order, the 0th order and
  weaker orders (−1, +2 …) also reach the sensor. Likely causes:
  - the LUT is for 635 nm, not our 633 nm
  - phase quantization at short periods
  - pixel crosstalk (fringing)
  - the flat (unmodulated) part of each pixel

  Reducing them is open: a calibrated 633 nm LUT, longer periods (move the optics so
  less steering is needed), and possibly blocking unwanted orders with an iris in a
  Fourier plane.
- **The grating disappears when the program exits:** the SDK window closes and the
  SLM shows whatever the Windows desktop puts on that display. Keep the process
  running (`--hold`) for as long as the beam must stay steered.
- **Range:** the SLM steers by ~1° (8 px period) to ~2° (4 px). Larger offsets need
  mechanical alignment.

## Self-test

`python onn\hardware\beam_steer.py selftest` checks pattern round trips, then runs `scan` and
`centre` on a simulated SLM and camera (0th, +1, −1 and +2 orders plus a stray spot,
rotated axes, 0th order near a corner as in the lab). It checks that the calibration
is recovered within 2 %, that the stray spot and the other orders are never taken for
the steered one, and that centring converges within 1 px.
