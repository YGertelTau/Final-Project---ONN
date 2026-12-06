# slm_lut

## Purpose

Generate calibration patterns, process raw intensity measurements, and produce a
Meadowlark `.lut` file for the lab's 1920×1200 10-bit HDMI SLM (serial 8125).
Implements the **diffractive calibration method** from the Meadowlark user manual §5.

The tool is split into two layers:

- **Algorithm layer** (`calibration_pattern`, `phase_from_intensity`, `build_lut`,
  `write_lut`, `read_lut`): pure NumPy/SciPy, no hardware dependencies.
- **Orchestration layer** (`run_calibration`): loops through patterns on a user-supplied
  SLM object and calls a user-supplied measurement function; no camera or SDK imports.

## Optical setup (manual §5)

```
Laser → HWP → SLM → lens (f = 100–150 mm) → detector at focal plane
```

Binary stripe grating: 4 px per period, alternating vertical stripes.  With an 8 µm
pixel pitch and λ = 633 nm the 1st diffraction order lands at

```
x₁ = f · sin(λ / d)   d = 4 · 8 µm = 32 µm
x₁ ≈ 1.9 mm  at f = 100 mm
```

Place the detector (or camera ROI) at x₁ for the 1st order, or at x = 0 for the 0th.
An iris is not strictly required — just position the detector at the target spot.

**Before measuring:** load `lut/19x12_10bit_linearVoltage.lut` so that gray n drives
the LC with raw voltage 4n, exposing the uncompensated LC response.

## 0th vs 1st order

| Order | I(ΔΨ) | Phase landmark at π | Phase landmark at 2π |
|-------|--------|---------------------|----------------------|
| 1st   | sin²(ΔΨ/2) | first peak | first null after peak |
| 0th   | cos²(ΔΨ/2) | first null | first peak after null |

Both give the same phase information.  The choice depends on where it is easier to
place the detector in the setup.

## End-to-end workflow

1. **Install the linear LUT** on the SLM: `equipment_setup/slm/lut/19x12_10bit_linearVoltage.lut`.
   This bypasses the factory LUT so you can measure the raw LC phase response.
2. **Align the detector** to the 1st- or 0th-order spot in the lens focal plane
   (see "Optical setup" above).
3. **Run the measurement loop** with `run_calibration(slm, measure_fn, out_csv='Raw0.csv')`.
   The SLM object is anything that exposes `write_pattern(uint16_array)` — e.g. a thin
   Meadowlark SDK wrapper (see `equipment_setup/slm/README.md` §SDK quirks).  The
   detector is anything you can wrap in a zero-arg function returning a float.
4. **Fit the LUT**: `python slm_lut.py fit Raw0.csv --order 1st --out slm8125_at633.lut --plot`.
5. **Install the new LUT** and reload the SDK so every subsequent pattern is linearised.
6. **Validate**: display a linear phase ramp and inspect the far-field spot; compare
   to the factory LUT with `read_lut`.

## Algorithm (why it works)

During calibration the SLM shows a binary stripe grating: half the columns at
reference gray `gray_ref = 1023`, half at a variable gray stepping from 1023 → 0.
Both halves drive the LC to different phases φ(V_ref) and φ(V_var); the detected
diffraction orders encode the phase difference `ΔΨ = φ(V_ref) − φ(V_var)`.

The data array has one row per `ΔG = gray_ref − gray_var`, from 0 (equal grays,
ΔΨ=0) to 1023 (max separation, ΔΨ→2π).  The intensity in a single order follows:

```
1st order:  I₁(ΔΨ) ∝ sin²(ΔΨ / 2)
0th order:  I₀(ΔΨ) ∝ cos²(ΔΨ / 2)
```

Invert for `cos(ΔΨ)`, take `arccos` to get the wrapped phase in [0, π], then
unfold using the first peak/null as the π landmark.  That gives ΔΨ(ΔG), a
monotone curve from 0 to 2π.

To build the LUT, invert ΔΨ(ΔG).  For each output gray level `k`, find the drive
voltage `V_k` such that `ΔΨ(1023 − V_k/4) = 2π·(1023 − k)/1023`.  The resulting
LUT is monotonically increasing: gray 0 → lowest voltage (minimum LC phase),
gray 1023 → highest voltage (maximum LC phase, 2π above the minimum).  This
matches the direction of the factory LUT (`slm8125_at635.lut`).

## Python API

```python
from slm_lut import (calibration_pattern, phase_from_intensity,
                     build_lut, write_lut, read_lut, run_calibration)

# Generate one calibration frame (loop gray_var 1023 → 0 externally)
frame = calibration_pattern(gray_var=512)   # uint16, shape (1200, 1920)

# Orchestrated measurement loop (SLM + detector plugged in here)
# slm must have .write_pattern(uint16_array); measure_fn() -> float
dg, intensities = run_calibration(slm, measure_fn, out_csv="Raw0.csv")

# Process a saved CSV
import numpy as np
data = np.loadtxt("Raw0.csv", delimiter=",", comments="#")
phase = phase_from_intensity(data[:, 0], data[:, 1], order="1st")
voltages = build_lut(data[:, 0], phase)
write_lut(voltages, "slm8125_at633.lut")

# Validate the new LUT
g, v = read_lut("slm8125_at633.lut")
```

## CLI

```bash
# Process Raw0.csv → slm8125_at633.lut, with diagnostic plot
python slm_lut.py fit Raw0.csv --order 1st --out slm8125_at633.lut --plot

# 0th-order measurement with a 50-unit voltage offset
python slm_lut.py fit Raw0.csv --order 0th --offset 50

# Self-test
python slm_lut.py selftest
```

Output columns (or `--json` for structured output):

| Field | Meaning |
|-------|---------|
| `dg_at_pi` | ΔG value where the phase crosses π |
| `dg_at_2pi` | ΔG value where the phase crosses 2π |
| `voltage_min/max` | range of drive voltages in the new LUT |
| `out` | path of the written .lut file |

## Raw0.csv format

Two columns, no mandatory header (comment lines starting with `#` are skipped):

```
# delta_gray,intensity
0,0.001
1,0.003
...
1023,0.002
```

`delta_gray` = `gray_ref − gray_var` = `1023 − gray_var` (0 at equal grays, 1023 at
maximum phase difference).

## Limitations

- Assumes a single-region (global) LUT — no regional 8×8 calibration.
- Expects the data to span at least one full 2π cycle.
- `run_calibration` has no retry on measurement failures; wrap `measure_fn` externally.
- Phase fitting uses a single-peak detection; it may mis-identify ΔG_π if the signal
  is very noisy or the iris lets in multiple orders.  Inspect the `--plot` output.
