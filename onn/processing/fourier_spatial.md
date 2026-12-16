# fourier_spatial

## Purpose
Small, reusable primitive: convert a plane-wave tilt angle at the lens input to
its spot position at the Fourier (back focal) plane, and back. Intended to be
imported by larger tools (multi-beam layouts on the SLM, separations, fit
checks, ...).

## Theory (paraxial Fourier optics)
Under Fresnel propagation a lens of focal length `f` produces the Fourier
transform of its input field at the back focal plane:

```
U_f(x) ∝ FT{U_in}(f_x = x / (λ f))
```

A plane wave tilted by `θ` has spatial frequency `f_x = sin(θ)/λ`, so it
focuses to

```
x = λ · f · f_x = f · sin(θ)          θ = asin(x / f)   (|x| < f)
```

- `λ` cancels in the position; it is only needed to report `f_x`.
- Beams that cross the lens off-axis (height `R`) are **not** shifted at the
  Fourier plane — the offset only adds a linear phase in the pupil. So every
  laser hitting the lens at `(R, 0)` lands at `f·sin θ` regardless of `R`.
- `paraxial_error_mm = f·(tanθ − sinθ) ≈ f·θ³/2` is the gap to the
  non-paraxial geometric (thin-lens chief-ray) position. Compare it to your
  tolerance (e.g. 0.1 mm). At f = 200 mm across a 15 mm SLM (|x| ≤ 7.5 mm)
  it is ≤ ~5 µm; it grows as `x³/f²`, so it matters only for short `f`.

See [`docs/theory/fourier_optics_primer.md`](../../docs/theory/fourier_optics_primer.md).

## Python API (radians, mm)
```python
import math
from fourier_spatial import (angle_to_position_mm, position_to_angle_rad,
                             spatial_freq_per_mm, paraxial_error_mm)

x = angle_to_position_mm(math.radians(1.5), f_mm=200)   # 5.2354 mm
t = position_to_angle_rad(5.0, f_mm=200)                # rad
spatial_freq_per_mm(t, wavelength_nm=633)               # cycles/mm
paraxial_error_mm(t, f_mm=200)                          # mm
```

## CLI
```bash
python onn\processing\fourier_spatial.py angle    -f 200 [-l 633] [--unit deg|rad|mrad] [--json] 1.5 -1.5 0
python onn\processing\fourier_spatial.py position -f 200 [-l 633] [--unit deg|rad|mrad] [--json] 5 -5 0
python onn\processing\fourier_spatial.py selftest
```
Each value gives one row: `theta_<unit>`, `x_mm`, `paraxial_error_mm`, plus `fx_per_mm` if
`-l` is given. With `--json`, the rows are printed as a list of dicts.

## Results
- [`results/sweep_633nm_f200mm.csv`](results/sweep_633nm_f200mm.csv): symmetric pair, Δθ from
  0.5° to 3° at f = 200 mm. It was made with the earlier f·tan pair formula (see the note in
  the `.md`).

## Limitations
- Ideal thin lens, monochromatic plane waves, input at the front focal plane.
- Point spots only. Spot size (PSF), aperture and aberrations need a numerical FT.
