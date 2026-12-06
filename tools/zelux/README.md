# zelux

## Purpose

Camera tooling for the lab's **Thorlabs Zelux CS165CU1** (serial 35287):

- `zelux.py`: `ZeluxCamera`, a thin adapter around the Thorlabs Scientific Camera SDK
  (software-triggered single frames, exposure/gain/ROI, metadata, safe close), plus
  `FakeCamera` with the same interface for testing without hardware, and Bayer helpers.
- `spots.py`: find diffraction-order spots, measure the background-subtracted signal
  of one spot, pick an unsaturated exposure, and `spot_meter()`, which is a ready-made
  `measure_fn` for [`slm_lut.run_calibration`](../slm_lut).

Tested on the camera on 2026-12-06 (no laser on the sensor yet).

## The camera

| | |
|---|---|
| Model | CS165CU1: **colour** (Bayer RGGB, `FILTER_ARRAY_PHASE.BAYER_RED`, red at (0, 0)) |
| Sensor | 1440 × 1080, 3.45 µm pixels, 10-bit (0–1023) |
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
from spots import find_spots, centroid, spot_signal, spot_meter, auto_exposure

with ZeluxCamera(exposure_us=2000) as cam:
    img = cam.snap()                         # uint16 (1080, 1440), raw Bayer
    spots = find_spots(img, n=3, bayer_phase=cam.bayer_phase)   # [(x, y, peak), …]
    auto_exposure(cam, spots, target=0.6)    # brightest pixel in the windows ≈ 60 %
    x1, y1, _ = spots[1]
    meter = spot_meter(cam, x1, y1, half=10) # () -> background-subtracted signal
    # with MeadowlarkSLM() as slm, slm.linear_lut():
    #     run_calibration(slm, meter, out_csv="Raw0.csv", meta=cam.info())
```

- `snap(n_avg)`: one frame, or the float mean of `n_avg` frames.
- `spot_signal(img, x, y, half)`: sum over the red sites in a (2·half+1)² window, minus
  the median of a ring 1.5–2 × half from the spot. Raises `SaturationError` if any
  pixel in the window is at full scale (`on_saturation='warn'|'ignore'` to relax).
  Keep other spots more than 2·half away.
- `auto_exposure(cam, spots)`: iterates the exposure until the brightest pixel in the
  spot windows is ≈ `target` × full scale. For a calibration, run it on the pattern
  where the measured order is brightest.

## Self-test

```bash
cd tools/zelux
python spots.py
```

Uses `FakeCamera` (Gaussian spots, Bayer response R 1.0 / G 0.08 / B 0.02, dark offset,
read noise): checks the Bayer masks, spot positions (±2 px) and centroids (< 0.5 px),
linearity of `spot_signal` with exposure, saturation detection, auto exposure and
`spot_meter`.

## Not done yet

- Nothing measured with the laser on the camera yet.
- Not wrapped as an slmsuite camera (`slmsuite.hardware.cameras.camera.Camera`); do
  that if we adopt slmsuite's Fourier or wavefront calibration.
