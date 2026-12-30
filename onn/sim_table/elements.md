# elements and ideal: parts and ideal models of sim-table

Arguments and examples for every part: [reference](../../docs/sim_table_reference.md). New to sim-table? Read the [guide](../../docs/simulation_guide.md) first; it has
the concepts, conventions and recipes. The worked example is
[`notebooks/system_builder.ipynb`](../../notebooks/system_builder.ipynb).

Field, mask, part, system and ideal model are defined in [guide §3](../../docs/simulation_guide.md#3-the-concepts).

## Physical parts ([`elements.py`](elements.py))

| Part | Models |
|---|---|
| `FreeSpace(z)` | propagation by z: the exact scalar solution (angular spectrum). Warns when light can travel past the frame edge |
| `Lens(f, aperture_mm=None)` | a thin lens, clipped to its clear aperture. Warns when its phase aliases on the grid |
| `Aperture(radius_mm, x0, y0)`, `Slit(half_width_mm)` | an iris, a slit |
| `Mask(fn, **p)` | any thin element with transmittance `t = fn(grid, **p)` |
| `SLM(shape, pitch_um, phase_depth, incidence_deg)` | `write_pattern` / `set_phase` like the hardware, with the same gray ↔ phase, so lab masks plug in ([reference §4](../../docs/sim_table_reference.md#4-lab-masks-and-gray-bitmaps-on-the-simulated-slm)); applies e^{jφ}; `phase_depth < 1` is a short LUT; `incidence_deg` is an oblique beam, its pattern seen shortened by cos θ across the reflected axis |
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
| `Incoherent(system, inverted=True)` | a lamp instead of a laser: intensities add, `I_out = PSF ∗ I_in`; one wavelength, a shift-invariant system | the average of the coherent images over random object phases |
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

Sampling traps (padding, lens aliasing, hard edges) and how to add a part or model:
[guide §7–8](../../docs/simulation_guide.md#7-pitfalls).
