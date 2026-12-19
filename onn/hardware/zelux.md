# zelux

## Purpose

Camera tooling for the lab's **Thorlabs Zelux CS165CU1** (serial 35287):

- `zelux.py`: `ZeluxCamera`, a thin adapter around the Thorlabs Scientific Camera SDK
  (software-triggered single frames, exposure/gain/ROI, metadata, safe close), plus
  `FakeCamera` (re-exported from `onn/sim_table/bench.py`) with the same interface for
  testing without hardware.
- `spots.py`: the background-subtracted signal of one spot (`spot_signal`, with a
  saturation guard) and the peak pixel in spot windows (`peak_in_windows`). The LUT
  measurement ([`slm_lut/slm_lut_measure.py`](slm_lut_measure.py)) uses both. Spot finding
  is `beam_steer.blobs`.

Tested on the camera on 2026-12-06 (no laser on the sensor yet).

## The camera

| | |
|---|---|
| Model | CS165CU1: **colour** (Bayer RGGB, `FILTER_ARRAY_PHASE.BAYER_RED`, red at (0, 0)) |
| Sensor | 1440 × 1080, 3.45 µm pixels, 10-bit; **reads at most 1022** (= saturated) |
| Exposure | 40 µs … 26.8 s |
| Gain | 0 … 480 (raw index; `gain_db` converts). Use 0 for measurements. |
| Hot-pixel correction | Not supported on this model (SDK error 1004) |

**Colour sensor, red laser.** The frames are returned raw: no demosaicing, no white
balance, so the values stay linear in intensity. At 633 nm essentially only the red
sites (1 in 4 pixels) see the beam. The spot tools use only the red sites by default
(`color='R'`); `red_plane()` gives a half-resolution red image with 6.9 µm pixels.

## Setup

1. Install **ThorCam** (gives the USB driver and the native SDK DLLs, in
   `C:\Program Files\Thorlabs\Scientific Imaging\ThorCam`). Installed: 3.7.0.6.
2. Install the Python SDK into the venv from the zip ThorCam ships (it is not on PyPI):
   ```powershell
   # unzip "C:\Program Files\Thorlabs\Scientific Imaging\Scientific Camera Support\Scientific_Camera_Interfaces.zip"
   uv pip install --python .venv "<unzipped>\Scientific Camera Interfaces\SDK\Python Toolkit\thorlabs_tsi_camera_python_sdk_package.zip"
   ```
   `ZeluxCamera` loads the native DLLs from ThorCam's folder, so nothing needs copying.

## Gotchas (measured)

- **Close ThorCam first.** With ThorCam running, the SDK still discovers and opens the
  camera and reads its settings, but every frame times out: ThorCam holds the image
  stream.
- **ThorCam's settings persist in the camera** (e.g. it left black level 0).
  `ZeluxCamera` always sets exposure, gain and black level (default 5, so dark noise
  isn't clipped at 0; a dark frame then reads ~5 counts).
- **Frame time:** a software-triggered full frame takes **~81 ms** round trip (a 240×200
  ROI ~58 ms), although the sensor's frame time is 28.8 ms. Budget about 2 min for a
  1024-point LUT calibration.
- Exposure can be changed while armed; changing the ROI re-arms (done for you). ROI
  origins must be even so the Bayer phase stays the same.
- **Ambient light** was ~8 counts/ms on the red sites with the room lights on. Shield the
  camera or keep exposures short; `spot_signal` removes the local background.
- Always close (context manager): the README of Thorlabs' SDK warns that undisposed
  cameras can crash Python at exit.

## Python API

```python
from zelux import ZeluxCamera
from spots import spot_signal, peak_in_windows
from beam_steer import blobs                 # spot finding

with ZeluxCamera(exposure_us=2000) as cam:
    img = cam.snap()                         # uint16 (1080, 1440), raw Bayer
    found = blobs(img, cam.bayer_phase)      # brightest first: x, y, sum, saturated, edge
    x, y = found[0]["x"], found[0]["y"]
    s = spot_signal(img, x, y, half=10, bayer_phase=cam.bayer_phase)  # raises if saturated
    peak = peak_in_windows(img, [(x, y)], half=10, bayer_phase=cam.bayer_phase)
```

- `snap(n_avg)`: one frame, or the float mean of `n_avg` frames.
- `spot_signal(img, x, y, half)`: sum over the red sites in a (2·half+1)² window, minus
  the median of a ring 1.5–2 × half from the spot. Raises `SaturationError` if any
  pixel in the window reads ≥ `max_count − 1` (1022: the camera's ceiling), and
  `on_saturation='warn'|'ignore'` relaxes that. Keep other spots more than 2·half away.
- Exposure for a LUT sweep is set by `slm_lut/slm_lut_measure.py` (`set_exposure`).

## Self-test

```bash
python onn/processing/spots.py
```

Uses `FakeCamera` (Gaussian spots, Bayer response R 1.0 / G 0.08 / B 0.02, dark offset,
read noise, ceiling 1022 like the real camera). It checks the Bayer masks, the linearity
of `spot_signal` with exposure, saturation detection (including a pixel at exactly
1022) and `peak_in_windows`.

## Not done yet

- Nothing measured with the laser on the camera yet.
- Not wrapped as an slmsuite camera (`slmsuite.hardware.cameras.camera.Camera`). The trigger is
  wavefront correction: then wrap it and use slmsuite's `FourierSLM` for that calibration only
  (see the [SLM README](../../equipment_setup/slm/README.md#slmsuite-what-we-use-what-still-overlaps-when-to-migrate-decided-2026-12-13)).

## Live view

`ZeluxCamera(..., live_view=True)` (a tool's `--live-view`) opens `live_view.py` in its own
process and, after each `snap()`, writes the frame's red plane to `scratch/live/latest.npz`
(`publish()`; failures are ignored, so a preview never breaks a measurement). The viewer
only reads that file and never opens the camera: the measuring program stays its only
owner. To add it to a new tool: a `--live-view` flag passed to `ZeluxCamera(live_view=...)`.
Any array can be shown the same way with `zelux.publish(img)`.
The display is auto-scaled per frame (like ThorCam), so a dim frame still looks bright: read
the true brightness from the title (`max …/1023`, saturated pixels).

## Coordinates

Positions are (x, y) = (column, row) in camera pixels, origin at the **top-left** of the
image as ThorCam shows it, **y grows down**. This is not our choice: the SDK reads rows out
from the top (its ROI is upper-left/lower-right corners), and numpy `[row, col]`,
scipy.ndimage and matplotlib use the same. Every tool, `--target` and the saved JSON files
(steering calibration, alignment) use it. Which way is physically up depends on the mount.
