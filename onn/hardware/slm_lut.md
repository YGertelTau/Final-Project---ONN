# slm_lut

## Purpose

Generate calibration patterns, run the measurement, process the raw intensities, and
produce a Meadowlark `.lut` file for the lab's 1920×1200 10-bit HDMI SLM (serial 8125).
Implements the **diffractive calibration method** from the Meadowlark user manual §5.

Three layers:

- **Algorithm** (`slm_lut.py`: `calibration_pattern`, `phase_from_intensity`,
  `build_lut`, `write_lut`, `read_lut`, `read_raw_csv`): pure NumPy/SciPy.
- **Orchestration** (`slm_lut.py`: `run_calibration`): loops over
  patterns on any SLM object and any detector callable; no hardware imports.
- **Hardware adapter** (`meadowlark.py`: `MeadowlarkSLM`): ctypes wrapper of the Blink
  SDK that handles the quirks in [`equipment_setup/slm`](../../equipment_setup/slm/README.md).
  Tested on the SLM on 2026-12-06 (SDK, LUT switching and patterns; the optical
  effect hasn't been checked yet).
- **Camera measurement** (`slm_lut_measure.py`): the Zelux camera as the detector. It finds
  the orders (the manual's "Load Alignment"), sets the ROI and exposure, runs the
  sweep, checks power drift, and saves both orders. Used by the `align`, `measure` and
  `validate` commands.

## Optical setup (manual §5)

```
Laser → HWP → SLM → lens (f = 100–150 mm) → detector at focal plane
```

Binary stripe grating, `stripe_px` pixels per stripe (period `d = 2·stripe_px·8 µm`).
The 1st order lands at

```
x₁ = f · tan(asin(λ/d)) ≈ f·λ/d
stripe_px = 4 → d = 64 µm → x₁ ≈ 1.0 mm at f = 100 mm, λ = 633 nm
```

Place the detector (or camera ROI) at x₁ for the 1st order, or on axis for the 0th.

**Stripe width:** the manual (p. 39) recommends **4 pixels per stripe** (`stripe_px=4`,
8 px period); DiffractiveLUT also defaults to 4. Meadowlark's example programs use other
values (8 in the C++ one, 128 in the MATLAB one), but the manual's text is the reference.
The manual also says to match the grating frequency to the holograms used in the experiments.

## 0th vs 1st order

| Order | I(ΔΨ) | π landmark | 2π landmark |
|-------|--------|------------|-------------|
| 1st   | sin²(ΔΨ/2) | first peak | first null after it |
| 0th   | cos²(ΔΨ/2) | first null | first peak after it |

Both give the same phase information.

## End-to-end workflow (camera as detector)

What the manual (§5) asks for, and which command does it:

| Manual §5 | Here |
|---|---|
| Load Alignment: put the detector on the 1st order | `align` |
| Linear LUT, stripe sweep 1023 → 0, read the detector, save `Raw0.csv` | `measure` |
| DiffractiveLUT post-processing → `.lut` | `measure` fits automatically; `fit` to refit |
| Validate LUT (Figure 26: linear 0–2π) | `validate` |
| Use the LUT | `$env:ONN_SLM_LUT` or `--lut` (see below) |

**Before you start:**
- An **ND filter** in front of the camera (OD ≈ 2–3); otherwise `measure` stops with
  "add an ND filter".
- Laser on and warmed up; Blink and ThorCam closed; working at the PC, not over Remote
  Desktop.
- The 0th order and the +1 order of the stripe grating on the sensor. With 4 px
  stripes and today's optics the +1 order is ~650 px from the 0th order (5,200 camera
  px per cycle/px × 1/8).
- Calibrate in the experiment's geometry (angle of incidence, power), as the manual
  recommends.

```powershell
python onn\hardware\slm_lut.py align            # optional: where are the orders, which exposure
python onn\hardware\slm_lut.py measure          # ~5 min: 2 LUT loads + 1024 patterns
python onn\hardware\slm_lut.py validate scratch\slm_lut\<date-time>\Raw0.lut   # ~5 min
```

**What each command does:**
1. **`align`** shows a flat SLM, then stripe gratings, and reports:
   - the 0th order: the brightest spot on the flat frame
   - the +1 order: the light a grating adds, at least 100 px away from the 0th order
   - an exposure that keeps both unsaturated.

   If the beam_steer calibration exists, the +1 order must be within 80 px of
   where it predicts, and a warning appears above 30 px. `--hold` keeps the grating up
   for adjusting an iris or the ND filter.
2. **`measure`**:
   - Loads the linear LUT and repeats the alignment (the order positions don't depend
     on the LUT; the brightness does).
   - Sets a camera ROI around both orders.
   - Runs a coarse sweep (step 32) to find each order's brightest pattern, and sets the
     exposure so the brightest pixel is at half of full scale. It sets it for both
     orders, because the 0th order at ΔG = 0 is ~2.5× brighter than the +1 order's
     maximum.
   - Sweeps all 1024 patterns, about 2 min.
   - Measures the reference patterns before and after the sweep, and warns if the power
     drifted by more than 5 %.
   - Restores the previous LUT.
   - Fits both orders and writes the results to `scratch\slm_lut\<date-time>\`:

     | File | Contents |
     |---|---|
     | `Raw0.csv`, `Raw0_0th.csv` | raw +1 / 0th order data with a metadata header |
     | `Raw0.lut`, `Raw0_0th.lut` | the fitted LUTs |
     | `sweep.png` | both curves with the fitted π / 2π marks |
     | `alignment.json` | positions, exposure, ROI |

   The **two orders are a cross-check**: they come from the same frames, so their π and
   2π landmarks should agree within a few gray levels. If they don't, look at
   `sweep.png` for stray light in one of the windows.
3. **`validate LUT`** loads that LUT, repeats the sweep and checks that the phase is
   linear, ΔΨ = 2π·ΔG/1023 (manual Figure 26). It reports:
   - the RMS and maximum phase error
   - where π lands (ideal ΔG = 511.5)
   - the 2π null residual: the manual notes that fringing between pixels keeps this
     null above the 0 null.

   **PASS:** 1st order RMS ≤ 0.1 rad and π within 20 gray levels. Saves `validation.png`.
   It restores the previous LUT afterwards.
4. **Use it**:
   - Copy the validated LUT to `equipment_setup\slm\lut\slm8125_at633.lut` and commit
     it, with its CSVs and plots in `results\`.
   - Then select it per window with
     `$env:ONN_SLM_LUT = "C:\Users\molab\Final-Project---ONN\equipment_setup\slm\lut\slm8125_at633.lut"`.
     Every tool that opens the SLM, `MeadowlarkSLM()`, then loads it and says so.
     Alternatively, `beam_steer ... --lut PATH` selects it for one command.
   - Making it the permanent default, in `meadowlark.FACTORY_LUT`, Blink's
     `Preferences.ini` or with `Store_lut`, is a separate decision.

Timing: each LUT load takes ~30 s, a frame with ROI ~60 ms, so `measure` and `validate`
take about 5 min each. **Settle time:** 40 ms default (Meadowlark's MATLAB example);
check it by repeating `measure --settle-ms 100` once. The curves should be identical.

### From Python

```python
from meadowlark import MeadowlarkSLM
from zelux import ZeluxCamera
import measure
with MeadowlarkSLM() as slm, ZeluxCamera() as cam, slm.linear_lut():
    res = measure.measure_sweep(slm, cam, {"wavelength_nm": 633})
# res["dg"], res["I1"], res["I0"], res["paths"], res["header"]
```

Any other detector still works with `run_calibration(slm, measure_fn, ...)` directly.

## Algorithm

The SLM shows a binary grating: reference stripes at `gray_ref = 1023`, variable
stripes stepping 1023 → 0. The orders encode `ΔΨ = φ(V_ref) − φ(V_var)`, with one
data point per `ΔG = gray_ref − gray_var`.

The full sweep spans **more than 2π** on this SLM (the factory LUT only uses drive
voltages 2569–4091), so the intensity oscillates over several cycles.
`phase_from_intensity`:

1. Lightly smooths the curve (Savitzky–Golay, `smooth=9` points).
2. Finds the π and 2π landmarks (table above) and checks that each half-cycle swings
   far above the noise.
3. Drops everything after the 2π landmark.
4. Rescales each half-cycle between its own min and max, so detector background or
   imperfect contrast doesn't bias the phase. Then `arccos` gives ΔΨ ∈ [0, π] for the
   first half and `2π − arccos` for the second.
5. Forces the result to be non-decreasing, ending exactly at 2π.

`build_lut` inverts ΔΨ(ΔG). For output gray `k`, it finds ΔG_k with
`ΔΨ(ΔG_k) = 2π·(1023 − k)/1023` and sets `V_k = round(4·(gray_ref − ΔG_k))`.
The voltages are interpolated, not limited to multiples of 4. The LUT increases with
gray (gray 1023 → reference voltage 4092), like the factory LUT.

## Python API

```python
from slm_lut import (calibration_pattern, run_calibration,
                     read_raw_csv, phase_from_intensity, build_lut, write_lut, read_lut,
                     fit_lut, validate_linearity)

frame = calibration_pattern(gray_var=512, stripe_px=4, vertical=True)  # uint16 (1200, 1920)

dg, I = read_raw_csv("Raw0.csv")
dg_used, phase = phase_from_intensity(dg, I, order="1st")   # first 2π only
voltages = build_lut(dg_used, phase)
write_lut(voltages, "slm8125_at633.lut")
g, v = read_lut("slm8125_at633.lut")
```

`run_calibration(slm, measure_fn, gray_ref=1023, gray_step=1, stripe_px=4,
vertical=True, settle_ms=40, n_avg=1, out_csv=None, meta=None, require_linear_lut=True)`
needs `slm.write_pattern(uint16 array)`. `slm.lut_name()` and `slm.temperature()` are
optional but checked/recorded when present. `gray_step=4` gives 256 points, like
Meadowlark's examples.

## CLI

```bash
python onn\hardware\slm_lut.py align   [--hold]                       # SLM + camera
python onn\hardware\slm_lut.py measure [--settle-ms 40] [--gray-step 1] [--stripe-px 4] [--horizontal]
                          [--target 0.5] [--exposure 40] [--no-roi] [--out-dir DIR]
python onn\hardware\slm_lut.py validate LUT [same options]
python onn\hardware\slm_lut.py fit Raw0.csv --order 1st [--compare Raw0_0th.csv] [--out X.lut] [--plot]
python onn\hardware\slm_lut.py fit Raw0.csv --order 0th --smooth 0      # no smoothing
python onn\hardware\slm_lut.py selftest                                 # no hardware
```

- **`fit`** writes the LUT next to the CSV as `<stem>.lut` unless `--out` is given;
  `--plot` saves `<stem>_calibration.png` there too.
- **`--compare`** fits a second CSV with the other order and reports `landmark_diff`.
- **`--steering PATH`** chooses the beam_steer calibration used to check the +1
  position; `--steering ""` turns the check off.
- **Exit codes:** `validate` returns 0 (pass), 2 (fail) or 1 (error).

| Field (fit) | Meaning |
|-------|---------|
| `points` | number of data rows in the CSV |
| `dg_at_pi` / `dg_at_2pi` | ΔG where the phase reaches π / 2π |
| `voltage_min/max` | range of drive voltages in the new LUT |
| `out` | path of the written .lut file |
| `landmark_diff` | with `--compare`: largest π/2π difference between the two orders |

## Raw0.csv format

`# key: value` metadata lines (ignored by the reader), then two columns:

```
# date: 2026-12-06 14:00:00
# lut: 19x12_10bit_linearVoltage.lut
# settle_ms: 40
# delta_gray,intensity
0,0.001
1,0.003
...
```

`delta_gray` must be in **10-bit** units (`gray_ref − gray_var`). Meadowlark's 8-bit
`Raw0.csv` files (0–255) must be multiplied by 4 first.

## Self-test

`selftest` uses a synthetic LC response with a ~4π stroke, background, noise and a
nonlinear phase curve, for both orders. It checks:
- **The fit:** the LUT reproduces a linear phase (RMS < 0.05 rad), also from a
  256-point sweep, and data short of π or 2π is rejected.
- **The loop:** the full `run_calibration` loop with a fake SLM, including the refusal
  when the linear LUT isn't loaded, and the `.lut` round trip.
- **Validation:** `validate_linearity` passes a correct LUT and fails the raw linear LUT
  and a LUT that only reaches 1.5π.

It then runs `slm_lut_measure.py`'s test against a simulated SLM with LUT state and a simulated
camera, with 0th, ±1 and stray spots. That test checks:
- The orders are found, the exposure is set, and the ROI is reset afterwards.
- Both orders give the same landmarks, and their LUTs linearise the LC.
- A sweep under the new LUT validates, and one under the linear LUT doesn't.
- The steering prediction is used.
- Clear errors appear for too much light ("ND filter") and for no light.

## LUT offset (less phase ripple, slower)

The manual (p. 41) calibrates from the highest voltage down to 2π by default (fastest,
most ripple). A **LUT offset** shifts the range to lower voltages. Here that means
measuring with a lower reference gray, `gray_ref = 1023 − offset/4` (the manual's
"Ref < 1023, variable Ref → 0" column), and fitting with the same `--gray-ref`.
Keep more than one wave of modulation in the shifted range.

## Limitations

- One wave only (DiffractiveLUT's "Num Waves" 1.5/2 is not implemented).
- Global LUT only (no regional 8×8 LUT; the manual says it gains ~1 %).
- `meadowlark.py`: each LUT load takes **~29 s** (opening the SDK ~7 s), so give
  scripts generous time limits. `linear_lut()` / `using_lut(path)` restore the LUT that
  was loaded before. A script killed inside them can leave the controller on the other
  LUT; reopening `MeadowlarkSLM()` loads the default again.
- `measure` uses one ±1 order only (the other is off the sensor here), and only the
  red Bayer sites (red laser).
- `Load_lut` is verified by reading back `GetLUTFileName`, because its return
  convention isn't documented. Whether that name reflects the controller's actual
  state (rather than the SDK's own record) hasn't been checked optically.
- The SLM reports its display name only as `'Display 1'`, so it can't be found by name;
  `display=0` works with the current monitor setup.
- `run_calibration` has no retry on measurement failures; wrap `measure_fn` externally.
- Always inspect the `--plot` output: if a stray order reaches the detector, the
  landmarks can be wrong.
