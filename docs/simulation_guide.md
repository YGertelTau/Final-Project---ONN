# sim-table: the simulation guide

**sim-table** is our virtual optical table: you put the parts of a setup in a row and see
what the light does at every plane, before or alongside building it on the real table. It
lives in `onn/sim_table/` and uses the field and mask code in `onn/processing/`, which the
lab code shares.

Start here. Every function and class, with its arguments and an example, is in the
[reference](sim_table_reference.md).

**The convention:**
- **The library is Python files.** Every part, model and helper is in `onn/` as a `.py`
  file with a selftest.
- **Notebooks only assemble and run simulations.** They import from `onn`, build a setup, run
  it and look at the results.
- **A part drafted in a notebook moves to `onn/`** (with a selftest) before anyone else
  relies on it.

## 1. Start (once per PC, then 2 commands)

```powershell
cd <the repo>
.\.venv\Scripts\Activate.ps1       # every new window
jupyter lab notebooks              # opens the browser
```

First time on a PC: `uv venv .venv`, `uv pip install -e ".[lab]"`,
`python -m ipykernel install --sys-prefix` (see `COMMANDS.md`).

## 2. Your first simulation

```python
from onn.processing.field import grid, from_amp_phase, gaussian, tilt
from onn.sim_table.elements import FreeSpace, Lens, Aperture, System, Camera

g    = grid((1024, 1024), dx_mm=0.008)                         # the canvas: 8 mm, 8 µm pixels, λ = 633 nm
beam = from_amp_phase(g, gaussian(g, w_mm=0.5), tilt(g, angle_x_deg=0.1))   # A·e^{jφ}: a beam 0.1° off axis (2.8 cycles/mm)
setup = System(FreeSpace(100), Lens(200, aperture_mm=3), FreeSpace(200))
setup.show(beam, x_max_mm=2)                                   # every plane: |A|, φ, I, spectrum
img = Camera(gain=1e6).capture(setup(beam))                    # counts on the Zelux grid (peak ~450)
```

The beam lands 200 mm after the lens, at x = λ·f·fx = 0.35 mm. Swap any part and rerun.

## 3. The concepts

```
 Field  ──►  [ part ] ──► [ part ] ──► ... ──►  Field  ──►  Camera  ──►  image (counts)
  the light     System(part, part, ...)            the light     not a part: ends the path
                  ▲
          SLM.set_phase( mask )        a mask is data: a phase array you design
```

| Concept | What it is | Where | Example |
|---|---|---|---|
| **Field** | the light, u = A·e^{jφ} on a grid that knows its pitch and wavelength. `u.A`, `u.phase`, `u.I` (intensity), `u.power`, `u.spectrum()` | `onn/processing/field.py` | `from_amp_phase(g, A, phi)` |
| **Mask** | data: a phase array in radians, the thing you send to an SLM (simulated or real) | `onn/processing/masks.py`, `complex_encoding.py` | `masks.blazed(g, period_px=16)` |
| **Part** (element) | something on the table that acts on light: a callable `Field -> Field` | `onn/sim_table/elements.py` | `Lens(200, aperture_mm=3)` |
| **System** | parts in the order light meets them; it is itself a part, so systems nest | `elements.py` | `System(FreeSpace(f), Lens(f), FreeSpace(f))` |
| **Ideal model** | the closed-form, textbook version of a subsystem, for comparison | `onn/sim_table/ideal.py` | `Ideal4f(f, pupil=iris_at_fourier, ...)` |
| **Camera** | samples intensity on the camera's pixel grid, in counts | `elements.py` | `Camera().capture(u)` |

**The parts:**
- `FreeSpace(z)`: propagation, exact.
- `Lens(f, aperture_mm)`: a thin lens with a finite size.
- `Aperture(radius_mm)`: an iris. `Slit(half_width_mm)`: a slit.
- `SLM(shape, phase_depth=1.0)`: takes `set_phase(mask)`, the same call as the real SLM.
  `phase_depth` < 1 models a calibration error (the SLM falls short of 2π). A mask's own
  `depth=` argument is a design choice instead.
- `Mask(fn, **p)`: any thin element.

**The ideal models:**
- `IdealFilter(H)`: U·H.
- `IdealFourierTransform(f_mm, shape=None, dx_mm=None)`: the 2f system; give `shape`/`dx_mm`
  to land on a chosen grid.
- `Ideal4f(f1, f2, pupil)`.
- `Incoherent(system)`: the same imaging system under a lamp; intensities add, not fields.
- `Fresnel(z)` and `Fraunhofer(z)`: the two approximations.

`compare(practical, ideal, u)` runs a model next to the parts that build it and reports how
close they are. It works on the practical output's grid, resampling the ideal output if
needed. When the setup has parts the model doesn't cover (an SLM in front), put them in
both: `compare(System(slm, ...parts...), System(slm, IdealFourierTransform(f)), u)`.

There is one physical propagator, `FreeSpace`. Fresnel and Fraunhofer are approximations of
it, and a "Fourier lens" is a lens at the right distances, so those are ideal models rather
than parts.

## 4. Conventions (all in one place)

| What | Convention |
|---|---|
| Lengths | mm (`*_mm`); SLM and camera pixel pitches in µm (`pitch_um`) |
| Spatial frequency | cycles/mm. A tilt by θ is fx = sinθ/λ; a point x in a lens's focal plane is fx = x/(λf) |
| Wavelength | nm, default 633 (`onn/lab_constants.py`, with the SLM and camera numbers) |
| Arrays | (rows, cols) = (y, x) |
| Origin | pixel (rows//2, cols//2) is x = y = 0; plots have y up |
| Phase | radians. `tilt(g, fx)` = 2π·fx·x sends light to +fx (`tilt(g, angle_x_deg=θ)`: fx = sinθ/λ); `Lens(f > 0)` converges |
| Periods of masks | in grid pixels (`period_px`); on the SLM grid that means SLM pixels |
| Spectrum | `u.spectrum()` is the continuous Fourier transform, centred, in cycles/mm |
| Power | `u.power` = ∫\|u\|² dx dy; lossless parts conserve it |
| Camera | counts = gain · I · pixel area, clipped at 1023 (10 bit) |

## 5. Which tool for what

| You want to | Use |
|---|---|
| look around: try masks, irises, distances with sliders | `notebooks/explorer.ipynb` |
| model a specific setup part by part, and compare it with the textbook | `notebooks/system_builder.ipynb` (copy it to `scratch/`) |
| test a lab script (beam steering, LUT) against simulated optics | `onn/sim_table/bench.py` + `FakeCamera`; `notebooks/bolduc_on_bench.ipynb` |
| reference for parts and ideal models | [elements.md](../onn/sim_table/elements.md), or `help(Lens)` / `Lens?` in a notebook |
| the optics theory behind it | [fourier_optics_primer.md](theory/fourier_optics_primer.md) |

## 6. Recipes

**My mask on the table, seen by the camera** (2f: SLM at the front focal plane, camera at the back)
```python
from onn.processing.field import grid, from_amp_phase, gaussian
from onn.processing import masks
from onn.processing.spots import blobs
from onn.sim_table.elements import SLM, FreeSpace, Lens, System, Camera
from onn.sim_table.view import show_frame

g = grid((1024, 1024), dx_mm=0.008)               # the simulation frame, at the SLM pitch
slm = SLM(shape=(1024, 1024))                      # the part of the SLM the frame covers
slm.set_phase(masks.blazed(g, period_px=16))       # same call as the real SLM
lit = from_amp_phase(g, gaussian(g, 0.5))          # the beam on the SLM
on_table = System(slm, FreeSpace(200), Lens(200, aperture_mm=3), FreeSpace(200))
out = on_table(lit)
gain = 600 / Camera(gain=1, max_count=float("inf")).capture(out).max()   # peak at 600 counts
frame = Camera(gain=gain).capture(out)
show_frame(frame, 1023, spots=blobs(frame, rel_threshold=0.01))  # as the lab sees it; orders circled
```

**Real vs textbook: how far is my 4f from the ideal one?**
```python
from onn.sim_table.ideal import Ideal4f, compare
from onn.sim_table.ops import iris_at_fourier

f = 200
real = System(FreeSpace(f), Lens(f, 3), FreeSpace(f), Aperture(1.0), FreeSpace(f), Lens(f, 3), FreeSpace(f))
model = Ideal4f(f, pupil=iris_at_fourier, radius_mm=1.0, f_mm=f)
print(compare(real, model, lit))        # {overlap, rel_rms, power_ratio}; plots both + difference
```

**Where will an order land?** A grating of period p (mm) sends order m to fx = m/p, which
lands at x = λ·f·m/p in the focal plane of lens f. For angles, use `onn.processing.fourier_spatial`:
`angle_to_position_mm(theta_rad, f_mm)` and `spatial_freq_per_mm(theta_rad, wavelength_nm)`.

**Find the spots in a frame.** The same code runs on a real camera frame and a simulated one:
```python
from onn.processing.spots import blobs
spots = blobs(frame, min_signal=20)     # brightest first: x, y (camera px), sum, peak, saturated
ghosts = blobs(frame, min_signal=5, rel_threshold=0.01)   # also weak orders (0th, −1 of a short LUT)
```
- **Weak spots are dropped by default.** `blobs` keeps only spots above
  `rel_threshold = 0.3` of the brightest. Lower it to see weak or ghost orders.
- **Only red pixels are used,** because the real Zelux has a Bayer filter. So `sum` and
  `area` cover about a quarter of the pixels, also on a simulated frame. Positions are
  still in full-sensor pixels.

**Pick a grid**
- **Pitch:** the SLM pitch (8 µm) when an SLM is in the setup, since the SLM requires it.
  Otherwise fine enough for the finest detail and for every lens:
  `dx < λf/(2·r_lens)`.
- **Size:** big enough that the light never reaches the frame edge on its way. `FreeSpace`
  warns when it would.
- **Sizing up:** a 1024² grid at 8 µm (8 mm) covers most 200 mm setups. FFTs are fast; a
  2048² grid is still interactive.
- **Lens apertures:** a lens aperture bigger than half the frame is clipped by the frame.
  `Lens` warns. Use a bigger grid if the light actually gets that far out.

## 7. Pitfalls

- **Light wraps around the frame.** FFT propagation is periodic: light leaving one edge comes
  back on the other.
  - That is right only for a truly periodic field (an infinite grating).
  - For a beam, use a bigger grid. `FreeSpace` warns; heed it.
- **Lens aliasing.** A lens phase can't be sampled beyond r = λf/(2·dx), which is 7.9 mm
  for f = 200 mm at 8 µm. `Lens` warns.
- **Hard edges are pixelated.** A hard aperture edge contains detail up to the grid's Nyquist
  frequency, which no real part has. Use a soft edge when comparing approximations.
- **A lens focuses at f only for a wide beam.** A Gaussian beam focuses at
  f/(1 + (f/z_R)²), with z_R = πw²/λ. That is a real effect, not a bug.
- **The SLM must match the grid.** `SLM` needs the field on its pitch, and light outside its
  area is lost.
- **Scalar, monochromatic, thin parts only.** No polarization, no bandwidth, no thick
  lenses or aberrations.
- **Autoreload has limits.** It picks up edits to functions. After changing a class's
  structure, restart the kernel.

## 8. Extending sim-table

**Where it goes:**

| Kind | Where |
|---|---|
| A mask | a function `fn(g, ...) -> phase array` in `onn/processing/masks.py` |
| A thin part (acts where it sits: u·t) | subclass `Mask` in `elements.py` and define `transmittance(g)` |
| Any other part | subclass `Element` in `elements.py` and define `__call__(u)` |
| A closed-form model | `ideal.py`, with its assumptions in the docstring |

**Every addition needs a check in the module's `_selftest()`.** Check it against an analytic
result, or against the practical counterpart. `pytest` runs every selftest and every
code block of this guide; after an API
change, also execute the notebooks (`COMMANDS.md`).

**Explorer dropdowns:** a new entry in `MASKS` / `AMPLITUDES` / `ELEMENTS` in
`onn/sim_table/explorer.py`.

## Map of the code

```
onn/processing/field.py      Field, grid, generators (gaussian, disk, tilt, vortex, quadratic), pad, resample
onn/processing/masks.py      phase masks: blazed, binary, sinusoidal, vortex, lens_phase
onn/processing/complex_encoding.py   Bolduc encoding of amplitude + phase on a phase-only SLM
onn/sim_table/ops.py         the function layer the parts wrap (internal; ops.md)
onn/sim_table/elements.py    parts: FreeSpace, Lens, Aperture, Slit, Mask, SLM, System, Camera
onn/sim_table/ideal.py       ideal models: IdealFilter, IdealFourierTransform, Ideal4f, Incoherent, Fresnel, Fraunhofer; compare
onn/sim_table/view.py        show, show_H
onn/sim_table/explorer.py    the dropdown UI
onn/sim_table/bench.py       the simulated lab bench for hardware scripts
```
