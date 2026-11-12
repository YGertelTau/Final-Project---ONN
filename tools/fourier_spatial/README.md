# fourier_spatial

## Purpose
Map an angular difference between two plane-wave components at the input of a
4f system to their spatial separation at the Fourier plane of a lens with
focal length `f`.

## Theory
A thin lens performs an optical Fourier transform of the field at its front
focal plane. A plane wave tilted by angle `θ` is focused to a point at

```
x = f · tan(θ)
```

in the back focal (Fourier) plane. Two components separated by an angular
difference `Δθ` (symmetric about a center angle `θ₀`) are therefore separated
by

```
Δx = f · [ tan(θ₀ + Δθ/2) − tan(θ₀ − Δθ/2) ]
```

which reduces to the paraxial `Δx ≈ f · Δθ` for small on-axis angles. In
spatial-frequency terms, `f_x = sin(θ)/λ`, and the lens maps `f_x ↦ λ·f·f_x`.

Assumptions: thin ideal lens, paraxial regime, monochromatic plane-wave
components, input at the front focal plane. See
[`docs/theory/fourier_optics_primer.md`](../../docs/theory/fourier_optics_primer.md)
for when this geometric result breaks down and a numerical FT is needed.

## Usage

CLI:
```bash
python fourier_spatial.py <wavelength_nm> <angular_diff> <focal_length_mm> [--unit deg|rad|mrad] [--center <angle>]
```

Example:
```bash
python fourier_spatial.py 633 0.5 200 --unit deg
# -> delta_x (exact)    = 1.74534 mm
#    delta_x (paraxial) = 1.74533 mm
#    delta_fx           = 13.7861 1/mm
```

Python API:
```python
from fourier_spatial import angular_to_spatial_mm
r = angular_to_spatial_mm(wavelength_nm=633, angular_diff=0.5,
                          focal_length_mm=200, angle_unit="deg")
r["delta_x_mm"]           # exact f·tan mapping
r["delta_x_paraxial_mm"]  # f·Δθ
r["delta_fx_per_mm"]      # spatial-frequency separation
```

## Inputs / Outputs

| Input | Unit | Notes |
|---|---|---|
| `wavelength_nm` | nm | monochromatic |
| `angular_diff` | deg / rad / mrad | selected via `angle_unit` |
| `focal_length_mm` | mm | thin-lens focal length |
| `center_angle` | same as `angular_diff` | mean of the two components (default 0) |

| Output (dict key) | Unit |
|---|---|
| `delta_x_mm` | mm |
| `delta_x_paraxial_mm` | mm |
| `delta_fx_per_mm` | cycles / mm |

## Results

- [`results/sweep_633nm_f200mm.csv`](results/sweep_633nm_f200mm.csv) — Δθ = 0.5° → 3° in 0.5° steps at λ = 633 nm, f = 200 mm. Response is near-linear in this range; paraxial matches exact to within ~2 µm at 3°.

## Limitations
- Delta-function focal spots only — no PSF / finite-aperture diffraction.
- Thin-lens, paraxial, ideal (no aberrations).
- Switch to a numerical Fourier transform of the aperture field when you need
  spot size, resolvability of close spots, apodization effects, or aberrations.
