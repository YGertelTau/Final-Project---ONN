# elements and ideal: plug-and-play optical systems

Build a setup part by part, the way it sits on the table, and compare it with the
closed-form model from the whiteboard. Start in
[`notebooks/system_builder.ipynb`](../../notebooks/system_builder.ipynb).

## Three kinds of thing

| Kind | What it is | Where |
|---|---|---|
| **Field** | the light: `u = A·e^{jφ}` on a mm grid. Intensity `u.I`, power `u.power` and spectrum `u.spectrum()` are derived from it | [`processing/field.py`](../processing/field.py) |
| **Mask** | data: a phase array (radians) you design and send to an SLM, real or simulated | [`processing/masks.py`](../processing/masks.py), plus `bolduc_phase` and `grating_carrier` in [`complex_encoding.py`](../processing/complex_encoding.py) |
| **Element** | something that acts on light: a callable `Field -> Field` | [`elements.py`](elements.py) (physical), [`ideal.py`](ideal.py) (closed form) |

A mask becomes light only through an element: `slm.set_phase(mask)` and then `slm(u)`. The
same `set_phase` call drives the real SLM (`MeadowlarkHDMI`).

## Physical parts ([`elements.py`](elements.py))

| Part | Models |
|---|---|
| `FreeSpace(z)` | propagation by z: the exact scalar solution (angular spectrum). Warns when light can travel past the frame edge |
| `Lens(f, aperture_mm=None)` | a thin lens, clipped to its clear aperture. Warns when its phase aliases on the grid |
| `Aperture(radius_mm, x0, y0)`, `Slit(half_width_mm)` | an iris, a slit |
| `Mask(fn, **p)` | any thin element with transmittance `t = fn(grid, **p)` |
| `SLM(shape, pitch_um, phase_depth)` | `write_pattern` / `set_phase` like the hardware; applies e^{jφ}; `phase_depth < 1` is a short LUT |
| `System(*parts)` | the parts in the order light meets them. It is itself an element, so systems nest. `.trace(u)` gives every plane, `.show(u)` plots them, and `.parts` is a list you can edit |
| `Camera(shape, pitch_um, gain)` | `.capture(u)` gives counts on the Zelux grid, clipped at 10 bits. It ends the path, so it is not an element |

Elements are defined in physical units and take the grid from the field they receive, so the
same part works at any sampling.

## Ideal models ([`ideal.py`](ideal.py))

Each is exact under its stated assumptions, and each has a practical counterpart to compare
against:

| Ideal model | Assumes | Build the real one as |
|---|---|---|
| `IdealFilter(H_fn, **p)` | a perfect LSI system, `U·H`; with `rect`, h is the sinc low-pass | 4f with a stop in the Fourier plane |
| `IdealFourierTransform(f, shape=, dx_mm=)` | an infinite thin lens; input in its front focal plane | `System(FreeSpace(f), Lens(f, D), FreeSpace(f))` |
| `Ideal4f(f1, f2, pupil, **p)` | infinite lenses; the output is inverted and magnified by f2/f1 | `FreeSpace(f1), Lens(f1), FreeSpace(f1), stop, FreeSpace(f2), Lens(f2), FreeSpace(f2)` |
| `Fresnel(z)` | paraxial light (λ·f_max ≪ 1) | `FreeSpace(z)` |
| `Fraunhofer(z, shape=, dx_mm=)` | far field, z ≫ D²/λ | `FreeSpace(z)` |

`compare(practical, ideal, u)` runs both, fits out the constant phase, and returns
`{overlap, rel_rms, power_ratio}` with a plot of both outputs and their difference. A 2f or 4f
built from parts matches its ideal model (overlap > 0.999) until a lens aperture clips the
light. The selftests check exactly that.

## Why one propagator
Angular spectrum, Rayleigh–Sommerfeld and Kirchhoff describe the same scalar physics, so
`FreeSpace` is the only physical propagator. Fresnel and Fraunhofer are approximations of
it, so they live with the ideal models, where comparing them against `FreeSpace` shows when
they hold.

The 2f "Fourier lens" is not a part. It is a lens at the right distances, and its closed form
is `IdealFourierTransform`. That model is also the efficient way to land exactly on a camera
grid (`shape`, `dx_mm`).

## Sampling, the usual traps
- **The FFT frame is periodic.** A finite beam that travels needs room around it: build a
  larger grid, or `pad`. `FreeSpace` warns when it doesn't have that room.
- **A lens phase aliases** beyond r = λf/(2·dx), which is 7.9 mm for f = 200 mm at 8 µm.
  `Lens` warns.
- **A hard, pixelated edge** (an aperture or pinhole) contains detail up to the Nyquist
  frequency. Approximations then look worse than they are for a real part; use a soft edge
  when comparing them.

## Adding a part
- **Thin** (it acts where it sits): subclass `Mask` and define `transmittance(g)`.
- **Anything else:** subclass `Element` and define `__call__(u)`.
- **A closed-form model** goes in `ideal.py` with its assumptions in the docstring.
- Add a check to the module's `_selftest`, against an analytic result or the practical
  counterpart.
