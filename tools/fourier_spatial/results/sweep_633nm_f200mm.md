# Sweep: Δθ = 0.5° → 3° @ λ = 633 nm, f = 200 mm

## Setup
Two plane-wave components separated by `Δθ`, symmetric about the optical axis,
focused by an ideal thin lens of focal length 200 mm. Wavelength 633 nm.
Swept `Δθ` from 0.5° to 3° in 0.5° steps using `fourier_spatial.py`.

> **Note:** this table was made with the earlier f·tan pair formula. The tool now uses the
> paraxial Fourier mapping `x = f·sinθ`. For a pair, that gives a Δx smaller than the
> "exact" column below by at most 3.6 µm (at Δθ = 3°). The conclusions don't change.

## Data
See [`sweep_633nm_f200mm.csv`](sweep_633nm_f200mm.csv).

| Δθ (°) | Δx exact (mm) | Δx paraxial (mm) | Δf_x (1/mm) |
|---|---|---|---|
| 0.5 | 1.7453 | 1.7453 | 13.79 |
| 1.0 | 3.4907 | 3.4907 | 27.57 |
| 1.5 | 5.2363 | 5.2360 | 41.36 |
| 2.0 | 6.9820 | 6.9813 | 55.14 |
| 2.5 | 8.7280 | 8.7266 | 68.93 |
| 3.0 | 10.4744 | 10.4720 | 82.71 |

## Takeaway
Response is essentially linear across this angular range. The paraxial
approximation `f·Δθ` tracks the exact `f·tan` result to within ~2 µm even at
3°, so for design budgeting at these angles the linear form is sufficient.
