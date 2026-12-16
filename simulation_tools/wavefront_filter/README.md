# wavefront_filter

Low-pass filter a complex wavefront (predict what a finite-aperture system will
pass through), and small helpers to synthesize test wavefronts.

## What it does

`lowpass_filter(field, cutoff_cyc_per_px, kind=...)` applies an FFT → iris →
iFFT. The iris is centred on DC in the Fourier plane. Two shapes:

- `"circular"` — hard iris, passes |f| ≤ cutoff exactly.
- `"gaussian"` — soft stop, `exp(-ρ² / (2·cutoff²))`; cutoff is the Gaussian σ.

Spatial frequency is in **cycles per pixel**. A cutoff of 0.1 preserves features
that oscillate no faster than once every 10 pixels.

## Linking cutoff to physical aperture

In a 4f system with focal length `f`, pixel pitch `dx`, wavelength `λ`, an iris
of radius `R` at the Fourier plane passes spatial frequencies

```
cycles/pixel  ≤  R · dx / (λ · f)
```

Use this to pick `cutoff_cyc_per_px` for the system you want to simulate.

## Wavefront helpers

- `phase_gradient(shape, kx, ky)` — linear phase ramp (tilted plane wave),
  spectrum at `(kx, ky)` cycles/pixel from DC.
- `gaussian_amp(shape, sigma_px, center=None)` — Gaussian amplitude in [0, 1].
- `make_field(amp, phase)` — compose `a · exp(iφ)`.

## Example

```python
import numpy as np
from wavefront_filter import phase_gradient, gaussian_amp, make_field, lowpass_filter

shape = (256, 256)
field = make_field(gaussian_amp(shape, sigma_px=40),
                   phase_gradient(shape, kx_cyc_per_px=0.03))
after = lowpass_filter(field, cutoff_cyc_per_px=0.05, kind="circular")
```

## Run

```powershell
python simulation_tools\wavefront_filter\wavefront_filter.py      # selftest
jupyter notebook simulation_tools\wavefront_filter\wavefront_filter.ipynb
```

The notebook is a thin driver for iterative exploration — build a wavefront,
sweep cutoffs, visualise the spectrum and the filtered field.
