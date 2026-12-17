# systems: wavefront simulation in system-theory terms

A field `u(x,y) = A(x,y)·e^{jφ(x,y)}` ([`Field`](../processing/field.py)) goes through an
optical system, and the system is linear and shift-invariant:

```
u_out = h * u_in          impulse response h(x,y)        convolve_h(u, h)
U_out = H · U_in          transfer function H(fx,fy)     filter_H(u, H)
```

Every system is a function `Field -> Field`, so a setup is a composition of calls. Fields carry
their pitch `dx_mm` and wavelength, and frequencies are in **cycles/mm**, so an iris in the
simulation is the same size as the iris on the table.

These are the functions. To build a setup part by part (`System(FreeSpace(f), Lens(f, D), ...)`) and compare it with its ideal
model, use the classes in [`elements.md`](elements.md), which wrap these functions.

## Building blocks

| Kind | Function | What it is |
|---|---|---|
| canvas | `grid(shape, dx_mm)` | unit plane wave; `g.X`, `g.Y` [mm], `g.FX`, `g.FY` [cycles/mm] |
| A(x,y) | `gaussian(g, w_mm)`, `disk(g, r_mm)` | amplitudes |
| φ(x,y) | `tilt(g, fx, fy)`, `quadratic(g, f_mm)`, `vortex(g, ℓ)` | phases [rad] |
| field | `from_amp_phase(g, A, φ)`, `from_slm(phase)` | `A·e^{jφ}`; `from_slm` uses the SLM pitch |
| H | `circ(g, cutoff, fx0, fy0)`, `gauss(g, σ, …)`, `rect(…)` | ideal / soft / slit stops; multiply to cascade |
| H | `iris_at_fourier(g, R_mm, f_mm)` | a real iris of radius R at the focal plane of lens f: `circ` with cutoff `R/(λf)` |
| H | `free_space(g, z_mm)` | angular-spectrum propagator |
| system | `propagate(u, z)`, `lens(u, f)` | free space; thin-lens phase |
| system | `fourier_lens(u, f)` | 2f: the focal-plane field `U(x/λf, y/λf)/(jλf)`, pitch `λf/(N·dx)` |
| system | `fourier_lens_on(u, f, shape, dx)` | the same, sampled on any grid (a camera) |
| system | `four_f(u, f1, f2, pupil=H)` | 4f imaging: inverted, magnified by `f2/f1`, filtered by `H` |
| view | `show(u, …)`, `show_H(H, g)` | \|A\|, φ, I and spectrum [dB] in mm and cycles/mm ([`view.py`](view.py)) |
| UI | `explore()`, `run(g, mask, …, elem, …, z1_mm, z2_mm)` | SLM (φ, A) → z1 → iris / lens / H → z2 → sensor, from dropdowns ([`explorer.py`](explorer.py), `notebooks/explorer.ipynb`); add options to `MASKS` / `AMPLITUDES` / `ELEMENTS` |

```python
from onn.processing.field import grid, from_amp_phase, gaussian, tilt
from onn.simulation.systems import four_f, iris_at_fourier
from onn.simulation.view import show

g = grid((512, 512), dx_mm=0.008)                         # SLM pitch
u = from_amp_phase(g, gaussian(g, 1.0), tilt(g, fx=10))   # 10 cycles/mm tilt
out = four_f(u, 200, 200, pupil=iris_at_fourier(u, radius_mm=1.0, f_mm=200))
show(u, out, titles=["in", "out"], f_max=30)
```

## Linking cycles/mm to the table

- Tilt angle θ ↔ `fx = sinθ/λ` ([`fourier_spatial`](../processing/fourier_spatial.md)).
- At the focal plane of a lens f, position x ↔ `fx = x/(λf)`. An iris of radius R passes
  `|f| ≤ R/(λf)`. The earlier pixel-based tool wrote this as `cycles/pixel ≤ R·dx/(λf)`.
- With `dx_mm = 1`, everything reads in pixels and cycles/pixel
  ([`blazed_lowpass.py`](../../notebooks/examples/blazed_lowpass.py) does this).

## The simulated bench

[`bench.py`](bench.py) puts the lab in front of this model. `elements.SLM` takes the same
`write_pattern` / `set_phase` calls as the real SLM. `bench_scene(slm, f_mm)` images it onto
the Zelux grid with `fourier_lens_on` (a matrix DFT sampled at the camera pitch), and
`FakeCamera` adds Bayer, noise and saturation. Hardware scripts run on it unchanged:
`beam_steer`'s selftest calibrates against it and must recover the gain `λf/(pitch·pitch)`.
`phase_depth < 1` models a LUT short of 2π, which brings back the 0th and −1 orders.
[`notebooks/bolduc_on_bench.ipynb`](../../notebooks/bolduc_on_bench.ipynb) walks through it.

## Limits

- **Periodic frame.** FFTs wrap light that leaves one edge back in on the other. Zero-pad with
  `field.pad(u, shape)` when light spreads, as in long propagation. A grating whose period
  does not tile the frame leaks a few percent at the edges
  ([results](../../notebooks/examples/results/metrics.md)).
- **Sampling.** `lens(u, f)` aliases once `|x| > λf/(2dx)`. Use `fourier_lens` or `four_f`,
  which never sample the lens phase.
- **Scalar, monochromatic, thin elements.** There is no polarization, no bandwidth and no
  thick optics.

`python onn\simulation\systems.py` runs the checks: low-pass pass/block, Parseval,
Gaussian-beam w(z), the 2f spot at `f·sinθ` (against `fourier_spatial`), 4f inversion and
magnification, and Bolduc encoding through an off-axis iris (against `complex_encoding`).
