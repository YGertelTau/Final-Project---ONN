# Command cheat sheet

Commands for running the tools yourself from **PowerShell on the lab PC**. Each tool's
README has the details; this page is the quick version. Run everything from the repo
root (`C:\Users\molab\Final-Project---ONN`).

## Before you start (once per PowerShell window)

There is **no Python on the system PATH**. `python` there is only a Microsoft Store
placeholder that prints "Python was not found …". The lab's Python lives in the
project's `.venv` and is only on PATH after activating it.

**Once per user account** (no admin needed). Windows blocks the activation script
otherwise ("running scripts is disabled on this system"):

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

**On the lab PC this is automatic:** the PowerShell profile
(`Documents\WindowsPowerShell\Microsoft.PowerShell_profile.ps1`, set up 2026-12-10)
runs the lines below in every new window, from any folder, and adds `onn` to jump to the
repo. On another account or PC, run them by hand each time, or copy that profile:

**Every new PowerShell window:**

```powershell
cd C:\Users\molab\Final-Project---ONN
.\.venv\Scripts\Activate.ps1      # prompt starts with (.venv); now `python` is the lab's
$env:PYTHONUTF8 = "1"             # otherwise help texts with θ, µ, ° crash the console
```

**Once after the 2026-12 reorganization** (the tools became the `onn` package), with the venv
active. Without it, every tool fails with `No module named 'onn'`:

```powershell
uv pip install -e .               # or: python -m pip install -e .
```

Without activating, write `.\.venv\Scripts\python.exe` wherever this page says `python`.
Optional: turn off the Store placeholder in **Settings → Apps → Advanced app settings →
App execution aliases** (*python.exe*, *python3.exe*), so a missing venv gives a clear
"not recognized" instead.

### Hardware checklist

Only needed for `zelux`, `slm_lut` (measurement) and `beam_steer`.

- **Close Blink and ThorCam.** Only one program can use the SLM or the camera. With
  ThorCam open, every camera frame times out.
- **Sit at the PC, not on Remote Desktop.** Remote Desktop removes the SLM's display;
  the SLM then can't be opened.
- **Laser on, beam on the camera**, and an ND filter in front of the camera if you need
  intensities (without one, the spots saturate even at 40 µs).
- **Opening the SLM takes about 1 minute** (it loads the LUT). That's normal; the tools
  print `opening the SLM ...` / `loading LUT ... (~30 s)` / `LUT loaded` meanwhile.
- **See what the camera sees:** add `--live-view` to `beam_steer` (scan/centre) or `slm_lut`
  (align/measure/validate). A window shows the latest frame (red plane, auto-scaled;
  true max count and saturated pixels in the title) and stays open after the run.
- **A program that holds a grating** (`--hold`) keeps the SLM until you press Enter in
  its window, or until its stop file exists:
  `New-Item scratch\beam_steer\STOP`.
- **Stuck program** (e.g. after closing the window mid-run):
  `Get-Process python | Stop-Process`. Check the LUT afterwards (see `slm_lut`).

---

## Simulation notebooks: wavefront → system H → image

No hardware needed. For point-and-click, open `notebooks/explorer.ipynb`: SLM phase mask and
beam → free space z1 → iris / lens / Fourier filter → free space z2 → sensor, all chosen from
dropdowns and sliders, with every plane shown. For your own code, start from `notebooks/wavefront_lab.ipynb`. API:
[`onn/simulation/systems.md`](onn/simulation/systems.md).

Once per venv, so notebooks use the venv's Python even when Jupyter is started without
activating it (otherwise: `No module named 'onn'` in the notebook):
`python -m ipykernel install --sys-prefix`.

```powershell
jupyter lab notebooks                      # opens the browser on this PC
jupyter lab notebooks --no-browser --port 8888   # from SSH: tunnel 8888, open the printed link (remote_notebooks.md)
pytest                                     # all selftests (~1.5 min), after changing anything under onn\
```

Inside a notebook, `%autoreload 2` picks up edits to `onn\` code on the next cell run. Copy
the template to `scratch\` before you make it your own.

---

## fourier_spatial: tilt angle ↔ spot position (x = f·sin θ)

```powershell
python onn\processing\fourier_spatial.py angle    -f 200 -l 633 --unit deg 0.5 1 1.5   # angles -> mm
python onn\processing\fourier_spatial.py position -f 200 -l 633 --unit deg 5 -5        # mm -> angles
python onn\processing\fourier_spatial.py angle    -f 200 --json 1.5                     # JSON output
python onn\processing\fourier_spatial.py selftest
```

## source_placement: which table hole for a beam source at tilt θ

```powershell
python onn\simulation\source_placement.py tol  1.4325 --tol 0.1 -p 25          # nearest hole within ±0.1°
python onn\simulation\source_placement.py dist 1.4325 -d 1000 --dist-tol 50 -p 25 # best hole ~1 m away
python onn\simulation\source_placement.py tol  1.4325 --tol 0.1 -p 25 --off-side 3 --off-back 7
python onn\simulation\source_placement.py selftest
```

`-p` is the hole pitch: 25 (metric table) or 25.4 (imperial). `--off-side/--off-back`:
where the lens strike point sits relative to its nearest hole, in mm.
Always read `angle_error_deg`: small angles need long distances on a 25 mm grid. At
~400 mm no hole gives 1.43°, and `dist` then returns the least-bad hole (here 0°).

## complex_encoding: complex field on the phase-only SLM

API only (import it from Python). From the shell, just the self-test:

```powershell
python onn\processing\complex_encoding.py selftest
```

## zelux: the Thorlabs camera

```powershell
python onn\processing\spots.py          # self-test (no hardware)
python onn\hardware\live_view.py selftest
python onn\hardware\live_view.py      # live window by hand: shows each frame a --live-view tool takes
```

Grab one frame, save it, and list the bright spots (`scratch\` is gitignored):

```powershell
New-Item -ItemType Directory -Force scratch | Out-Null
@'
import numpy as np, matplotlib.pyplot as plt
from onn.hardware.zelux import ZeluxCamera
from onn.processing.spots import blobs, red_plane
with ZeluxCamera(exposure_us=40) as cam:      # exposure in microseconds
    img = cam.snap()
    print(cam.info())
np.save("scratch/frame.npy", img)
plt.imsave("scratch/frame.png", red_plane(img), cmap="gray", vmin=0, vmax=1023)
print("max", img.max(), "| saturated pixels", int((img >= 1022).sum()))
for b in blobs(img, cam.bayer_phase)[:5]:
    print(f"spot at ({b['x']:.1f}, {b['y']:.1f}): sum {b['sum']:.0f}, saturated pixels {b['saturated']}")
'@ | python -
```

The PNG shows only the red pixels (half resolution, 720×540), which are the ones the
red laser reaches.

## slm_lut: custom LUT calibration

Needs an **ND filter** in front of the camera, and the 0th and +1 orders of the stripe
grating on the sensor. Every step switches LUTs (~30 s each) and puts the previous LUT
back afterwards.

```powershell
python onn\hardware\slm_lut.py align                # where are the 0th / +1 orders, which exposure
python onn\hardware\slm_lut.py align --hold         # ... and keep the grating up (Enter releases)
python onn\hardware\slm_lut.py measure              # ~5 min: sweep under the linear LUT, fit both orders
python onn\hardware\slm_lut.py validate scratch\slm_lut\<date-time>\Raw0.lut   # ~5 min: is it linear?
```

- **`measure`** prints the folder it wrote: `Raw0.csv` / `Raw0_0th.csv` (raw), `Raw0.lut`
  (the new LUT, from the +1 order), `sweep.png`. Look at the plot, and check that it
  reports "landmarks ... agree".
- **`validate`** prints PASS/FAIL and saves `validation.png`.
- **Options:**
  - `--settle-ms 100`: check that the settle time is long enough
  - `--horizontal`: stripes the other way, if the +1 order is off the sensor
  - `--target 0.4`: more exposure margin
  - `--live-view`: show each camera frame in a window
  - `--steering ""`: don't check the +1 position against the beam_steer calibration.

Use a LUT in the tools (until it's made the default):

```powershell
$env:ONN_SLM_LUT = "C:\Users\molab\Final-Project---ONN\equipment_setup\slm\lut\slm8125_at633.lut"
python onn\hardware\beam_steer.py centre --hold
Remove-Item Env:ONN_SLM_LUT                         # back to the factory LUT
python onn\hardware\beam_steer.py show --f -0.0602 0.0454 --lut <path> --hold   # one command only
```

Refit or compare without hardware:

```powershell
python onn\hardware\slm_lut.py fit scratch\slm_lut\<date-time>\Raw0.csv --order 1st --compare scratch\slm_lut\<date-time>\Raw0_0th.csv --plot
python onn\hardware\slm_lut.py selftest
```

Check which LUT the SLM has loaded (prints the LUT path, temperature; takes ~1 min):

```powershell
@'
from onn.hardware.meadowlark import MeadowlarkSLM
with MeadowlarkSLM() as slm:        # loads the default LUT on open
    print(slm.lut_name(), slm.temperature())
'@ | python -
```

## beam_steer: steer the 1st order onto the camera

```powershell
python onn\hardware\beam_steer.py selftest
python onn\hardware\beam_steer.py scan
python onn\hardware\beam_steer.py centre --hold
python onn\hardware\beam_steer.py centre --target 400 700 --hold   # camera px, origin top-left, y down (as in ThorCam)
python onn\hardware\beam_steer.py show   --f -0.0602 0.0454 --hold     # a known grating, no camera
```

- The calibration lives in `scratch\beam_steer\steering_calibration.json` (the default
  `--calib`; `slm_lut` reads it from there too). `scan` creates the folder.
- **Rerun `scan`** whenever the SLM, the camera or the beam has moved. `centre` reports an
  error if the spot isn't where the calibration expects it, or if it can't get the
  spot within 1 px of the target in 10 steps.
- `centre` prints the grating it ended on (`fx`, `fy`), so you can show it again later
  with `show --f FX FY`. It also saves it as a mask,
  `scratch\slm_masks\steer_centre_<YYYYMMDD>.npy`, for `slm_masks`.
- `--hold` keeps the grating until Enter. `--hold-file PATH` holds until that file
  exists, e.g. `--hold-file scratch\beam_steer\STOP`, then release with
  `New-Item scratch\beam_steer\STOP`. While holding, `centre` releases the camera, so
  you can grab frames meanwhile.
- `--exposure` sets the camera exposure in µs (default 40, the minimum).
- `--live-view` (scan/centre) shows each camera frame in a window.

## slm_masks: steering + data mask on the SLM together

```powershell
python onn\hardware\slm_masks.py selftest
python onn\hardware\slm_masks.py steer_centre_20261213                          # steering alone
python onn\hardware\slm_masks.py steer_centre_20261213 data_vortex_20261213     # steering + data
```

- Masks are full-frame `.npy` files in `scratch\slm_masks\`, given by bare name (or path).
  Real arrays are phase in radians and are added. One complex array (amplitude ≤ 1) is
  Bolduc-encoded with the sum of the others as carrier.
- After showing, the SLM stays open at a `masks>` prompt: type names for a new set, `r` to
  re-read the same files (after regenerating them), `q` to quit. Saves the ~1 min LUT load.
- `--hold-file PATH` holds without the prompt, for scripted use.
- Make masks from Python with slmsuite's toolbox on `mask_grid()` and `save_mask("data_<what>_<YYYYMMDD>", arr)`.
  Phases follow slmsuite's convention (see `onn/hardware/slm_masks.md`).

---

## Troubleshooting

| Message | Cause, fix |
|---|---|
| `Python was not found; run without arguments to install from the Microsoft Store` | The venv isn't active: `.\.venv\Scripts\Activate.ps1` (see "Before you start"). |
| `… Activate.ps1 cannot be loaded because running scripts is disabled on this system` | Once: `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`. |
| `UnicodeEncodeError: 'charmap' codec …` | Console encoding. `$env:PYTHONUTF8 = "1"`. |
| `camera frame timed out … Is ThorCam running?` | Close ThorCam (or the other Python program using the camera). |
| `no Thorlabs camera found` | USB cable; ThorCam installed? Device Manager should list "Thorlabs Camera Zelux". |
| `SLM display not found: the SDK fell back to simulation mode` | You're on Remote Desktop, or the SLM's HDMI display is off. Work at the PC. |
| `Load_lut(...) returned …; controller reports …` | The LUT didn't load. Close Blink; check the file exists. |
| `need >= 3 detected points to fit … Is the laser on` | No spot on the camera: laser, beam path, or the beam is off the sensor. |
| `no spot within 150 px of the predicted …` | Laser off, or the setup moved: rerun `scan`. |
| `not centred after 10 steps …` | Usually a saturated spot (add ND / lower exposure), or the setup moved: rerun `scan`. |
| `saturated pixel in spot window` | Lower the exposure or add an ND filter. |
| Program seems frozen right after start | Normal for ~1 min while the SLM loads its LUT. |
