# slm_lut

## Purpose

Generate calibration patterns, run the measurement, process the raw intensities, and
produce a Meadowlark `.lut` file for the lab's 1920×1200 10-bit HDMI SLM (serial 8125).
Implements the **diffractive calibration method** from the Meadowlark user manual §5.

Three layers:

- **Algorithm** (`slm_lut.py`: `calibration_pattern`, `phase_from_intensity`,
  `build_lut`, `write_lut`, `read_lut`, `read_raw_csv`): pure NumPy/SciPy.
- **Orchestration** (`slm_lut.py`: `run_calibration`, `measure_settle`): loops over
  patterns on any SLM object and any detector callable; no hardware imports.
- **Hardware adapter** (`meadowlark.py`: `MeadowlarkSLM`): ctypes wrapper of the Blink
  SDK that handles the quirks in [`equipment_setup/slm`](../../equipment_setup/slm/README.md).
  Tested on the SLM on 2026-12-06 (SDK, LUT switching and patterns; the optical
  effect hasn't been checked yet).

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

## End-to-end workflow

1. **Align the detector** to the 1st- or 0th-order spot (see above).
2. **Measure the settle time** once with `measure_settle(slm, measure_fn)` (needs a
   detector faster than the LC; a photodiode or a short-exposure camera). Until then
   use the default 40 ms from Meadowlark's MATLAB example. The manual recommends 10 ms,
   but that is shorter than one 60 Hz HDMI frame (16.7 ms).
3. **Run the measurement** with the linear LUT loaded:
   ```python
   from meadowlark import MeadowlarkSLM
   from slm_lut import run_calibration
   with MeadowlarkSLM() as slm, slm.linear_lut():   # factory LUT restored afterwards
       run_calibration(slm, measure_fn, out_csv="Raw0.csv",
                       meta={"wavelength_nm": 633, "aoi_deg": 5})
   ```
   `run_calibration` refuses to run unless `slm.lut_name()` contains "linear", and
   records the LUT, temperature, timing and stripe settings in the CSV header.
4. **Fit the LUT**: `python slm_lut.py fit Raw0.csv --order 1st --out slm8125_at633.lut --plot`.
5. **Install the new LUT** (`Load_lut` or `Preferences.ini`) and check it with
   `GetLUTFileName`.
6. **Validate**: rerun `run_calibration(..., require_linear_lut=False)` with the new
   LUT loaded; ΔΨ(ΔG) should come out linear. Also display a phase ramp and inspect
   the far-field spot.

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
from slm_lut import (calibration_pattern, run_calibration, measure_settle,
                     read_raw_csv, phase_from_intensity, build_lut, write_lut, read_lut)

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
python slm_lut.py fit Raw0.csv --order 1st --out slm8125_at633.lut --plot
python slm_lut.py fit Raw0.csv --order 0th --smooth 0      # no smoothing
python slm_lut.py selftest
```

Without `--out`, the LUT is written next to the CSV as `<stem>.lut`; `--plot` saves
`<stem>_calibration.png` there too.

| Field | Meaning |
|-------|---------|
| `points` | number of data rows in the CSV |
| `dg_at_pi` / `dg_at_2pi` | ΔG where the phase reaches π / 2π |
| `voltage_min/max` | range of drive voltages in the new LUT |
| `out` | path of the written .lut file |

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
nonlinear phase curve, for both orders. It checks that the LUT reproduces a linear
phase (RMS < 0.05 rad). It also checks a 256-point sweep, that data short of π or 2π
is rejected, the full `run_calibration` loop with a fake SLM (including the refusal
when the linear LUT isn't loaded), and the `.lut` round trip.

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
  scripts generous time limits. A script killed during `linear_lut()` can leave the
  controller on the linear LUT; reopening `MeadowlarkSLM()` restores the factory LUT.
- `Load_lut` is verified by reading back `GetLUTFileName`, because its return
  convention isn't documented. Whether that name reflects the controller's actual
  state (rather than the SDK's own record) hasn't been checked optically.
- The SLM reports its display name only as `'Display 1'`, so it can't be found by name;
  `display=0` works with the current monitor setup.
- `run_calibration` has no retry on measurement failures; wrap `measure_fn` externally.
- Always inspect the `--plot` output: if a stray order reaches the detector, the
  landmarks can be wrong.
