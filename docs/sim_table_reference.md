# sim-table reference

Every public function and class, with its arguments, what it returns, and an example. For
concepts, conventions and pitfalls, see the [guide](simulation_guide.md).

**How an entry reads.** Each entry is laid out like a numpy docstring:
- **Parameters:** `name` : type, unit or shape. What it means.
- **Returns:** the type, dtype, shape and units, and what the object is for.
- **Raises / Warns:** the errors and warnings it can give.
- **Side effects:** listed only when there are any. If none are listed, the function changes
  nothing: its inputs are left unchanged and it returns a new object.

All examples run in order as one script; `pytest` runs them.

## Kinds of objects

These kinds come up in every entry. Most functions return a plain numpy array, not a
`Field`. The kind tells you where that array can go.

| Kind | What it is | Made by | Goes into |
|---|---|---|---|
| **Field** | Light: a complex 2-D array `u` plus its pitch `dx_mm` and `wavelength_nm`. A `Field` object. | `grid`, `from_amp_phase`, `from_slm`, every part | parts, `System`, `show`, `compare`, `Camera.capture` |
| **grid** | A Field used only for its geometry: its shape, pitch, wavelength and coordinates. Its values are ignored. Any Field works as a grid. | `grid(shape, dx_mm)` | the generators (`gaussian`, `tilt`, `masks.*`, `circ`, …) as `g` |
| **amplitude array** | Real `float64` ndarray of shape `g.shape`, unitless, usually in [0, 1]. Sampled on g's grid, with x = 0 at column cols//2 and y = 0 at row rows//2. | `gaussian`, `disk` | the `A` argument of `from_amp_phase` / `from_slm`; `field * A` |
| **phase array** | Real `float64` ndarray of shape `g.shape`, in **radians**. It may hold any values: whatever shows it wraps it mod 2π. | `tilt`, `quadratic`, `vortex`, `masks.*`, `bolduc_phase` | the `phi` of `from_amp_phase`; `SLM.set_phase`, real or simulated |
| **transmittance** | A real or complex ndarray of shape `g.shape`, or a scalar: u_out = u · t. | `disk`, `np.exp(1j*phase)`, `part.transmittance(g)` | `field * t`; the `fn` of `Mask` |
| **H array** | A transfer function H(fx, fy): a real or complex ndarray of shape `g.shape` on g's **frequency** grid. Centred: DC is at (rows//2, cols//2). | `circ`, `gauss`, `rect`, `iris_at_fourier`, `free_space` | `filter_H`, `four_f`, `show_H`; as a function (not an array) to `IdealFilter`, `Ideal4f` |
| **gray array** | Integer ndarray of SLM gray levels, 0..1023 (10 bit), of shape `SLM.shape`. What the real SLM driver displays. | `SLM.set_phase`; lab scripts (`beam_steer.blazed`, `slm_lut.calibration_pattern`) | `SLM.write_pattern`, real or simulated |
| **part** | A callable `part(u) -> Field` that returns a new Field. | `FreeSpace`, `Lens`, …, `System`, the ideal models | `System(...)`, `compare` |
| **camera frame** | A 2-D ndarray of counts on the camera's pixel grid. | `Camera.capture`, `FakeCamera.snap`, the real Zelux | `show_frame`, `blobs`, `spot_signal` |

**Units:** lengths are in mm, spatial frequency in cycles/mm, wavelengths in nm, and pixel
pitches in µm. A "px" argument counts grid pixels, which on the SLM grid are SLM pixels.
**Axes:** arrays are (rows, cols) = (y, x).

## Imports and data every example assumes

Run once:

```python
import numpy as np
from onn import lab_constants as lab
from onn.processing.field import (Field, grid, from_amp_phase, from_slm, gaussian, disk, tilt,
                                  quadratic, vortex, pad, resample, fft2c, ifft2c)
from onn.processing import masks
from onn.processing.complex_encoding import bolduc_phase, grating_carrier, first_order_field, inverse_sinc
from onn.processing.fourier_spatial import (angle_to_position_mm, position_to_angle_rad,
                                            spatial_freq_per_mm, paraxial_error_mm)
from onn.processing.spots import (blobs, nearest_blob, spot_signal, peak_in_windows, bayer_mask,
                                  red_plane, SaturationError)
from onn.sim_table.elements import Element, FreeSpace, Lens, Aperture, Slit, Mask, SLM, System, Camera, gray_to_phase
from onn.sim_table.ideal import IdealFilter, IdealFourierTransform, Ideal4f, Incoherent, Fresnel, Fraunhofer, compare
from onn.sim_table.ops import (filter_H, convolve_h, circ, gauss, rect, iris_at_fourier, free_space,
                               propagate, lens, fourier_lens, fourier_lens_on, four_f)
from onn.sim_table.view import show, show_H, show_frame
from onn.sim_table.bench import bench_scene, steering_gain_px, FakeCamera
from onn.sim_table.explorer import explore, run, edge_fraction, plot_orders, MASKS, AMPLITUDES, ELEMENTS
from onn.sim_table.explorer import (light_center_w, brightest_spot, view_limits, camera_limits,
                                    fraction_in, lens_is_sampled)

g = grid((256, 256), dx_mm=0.008)          # a grid: 256×256 samples, 8 µm pitch (2 mm frame)
u = from_amp_phase(g, gaussian(g, 0.3))     # a Field: Gaussian beam, 1/e² radius 0.3 mm, flat phase
```

**Contents:**
1. Fields (`onn.processing.field`)
2. Phase masks (`onn.processing.masks`, `onn.processing.complex_encoding`)
3. Physical parts (`onn.sim_table.elements`)
4. Lab masks and gray bitmaps on the simulated SLM
5. Ideal models (`onn.sim_table.ideal`)
6. Transfer functions and operations (`onn.sim_table.ops`)
7. Plots (`onn.sim_table.view`)
8. Explorer (`onn.sim_table.explorer`)
9. Bench (`onn.sim_table.bench`)
10. Angles and positions (`onn.processing.fourier_spatial`)
11. Spots in camera frames (`onn.processing.spots`)
12. Lab constants (`onn.lab_constants`)

---

## 1. Fields: `onn.processing.field`

### `Field(u, dx_mm, wavelength_nm=633.0)`
A scalar optical field u(x, y) = A·e^{jφ} on a square-pitched grid. It is a dataclass.

**Parameters**
- `u` : array-like, 2-D, shape (rows, cols). The complex samples. They are converted to a
  `complex128` ndarray. An array that is already complex is kept, not copied.
- `dx_mm` : float, mm, > 0. The sample pitch, the same on both axes.
- `wavelength_nm` : float, nm, > 0.

**Raises**
- `ValueError`: `u` is not 2-D, or `dx_mm` / `wavelength_nm` is not positive.

**Attributes and methods.** All are read-only and computed on each access; none changes the
field.

| Member | Type | Value |
|---|---|---|
| `.u` | complex ndarray (rows, cols) | the samples (assignable) |
| `.shape` | tuple (rows, cols) | `u.shape` |
| `.dx_mm`, `.wavelength_nm` | float | as given |
| `.wavelength_mm` | float | λ in mm |
| `.A` | float ndarray, shape | \|u\| |
| `.phase` | float ndarray, shape | arg u in (−π, π] |
| `.I` | float ndarray, shape | \|u\|² |
| `.power` | float | Σ\|u\|²·dx² (≈ ∫\|u\|² dx dy), conserved by lossless parts |
| `.x_mm`, `.y_mm` | float ndarray, (cols,) and (rows,) | coordinates in mm; 0 at index n//2 |
| `.X`, `.Y` | float ndarray, shape, read-only view | 2-D coordinates |
| `.fx`, `.fy` | float ndarray, (cols,) and (rows,) | spatial frequencies in cycles/mm; 0 at index n//2 |
| `.FX`, `.FY` | float ndarray, shape, read-only view | 2-D frequencies |
| `.extent` | 4-tuple of float, mm | `(left, right, bottom, top)` for `imshow(..., origin="lower")` |
| `.f_extent` | 4-tuple of float, cycles/mm | the same, for the spectrum |
| `.spectrum()` | complex ndarray, shape | U(fx, fy) = dx²·FFT(u), centred: the continuous FT, in (field units)·mm² |
| `.with_u(arr)` | Field | a new Field on the same pitch and wavelength with samples `arr` (no shape check; not copied) |
| `u * t`, `t * u` | Field | new Field `u·t`. `t` is a scalar, an array that broadcasts to the shape, or a Field (its `.u` is used; its grid is not checked) |
| `u + v` | Field | superposition; `ValueError` if the shapes or pitches differ |
| `repr(u)` | str | shape, pitch, wavelength and power, without the samples |

```python
f = Field(np.ones((64, 64)), dx_mm=0.01)
f.power, f.I.max(), f.fx[32], (f * 0.5).power
```

### `grid(shape, dx_mm, wavelength_nm=633.0)`
A unit plane wave, used as the grid (canvas) for the generators.

**Parameters**
- `shape` : tuple (rows, cols) of int.
- `dx_mm` : float, mm. The pitch.
- `wavelength_nm` : float, nm.

**Returns**
- Field: `u` = 1 + 0j everywhere.

```python
g2 = grid((512, 1024), dx_mm=0.004, wavelength_nm=532)
```

### `from_amp_phase(g, A=1.0, phi=0.0)`
Builds the field A·e^{jφ} on g's grid. This is how amplitude and phase arrays become light.

**Parameters**
- `g` : Field. Only its shape, pitch and wavelength are used.
- `A` : real scalar, or a real array that broadcasts to `g.shape`. The amplitude; a
  negative value means a π phase.
- `phi` : real scalar, or a real array that broadcasts to `g.shape`. The phase in radians.

**Returns**
- Field: a new Field on g's grid, `u = A·exp(j·phi)`.

```python
beam = from_amp_phase(g, gaussian(g, 0.3), tilt(g, fx=5))
```

### `from_slm(phase, A=1.0, pitch_um=8.0, wavelength_nm=633.0)`
The field just after a phase-only SLM, with its grid taken from the phase array.

**Parameters**
- `phase` : real array, 2-D. The phase in radians. It sets the shape.
- `A` : real scalar or array of `phase.shape`. The illumination amplitude.
- `pitch_um` : float, µm. Becomes `dx_mm = pitch_um/1000`.
- `wavelength_nm` : float, nm.

**Returns**
- Field: shape `phase.shape`, pitch `pitch_um/1000`, `u = A·exp(j·phase)`.

```python
s = from_slm(masks.blazed(g, 16), A=gaussian(g, 0.3))
```

### `gaussian(g, w_mm, x0_mm=0.0, y0_mm=0.0)`
A Gaussian beam profile.

**Parameters**
- `g` : Field (grid).
- `w_mm` : float, mm. The 1/e² *intensity* radius (the amplitude falls to 1/e at w).
- `x0_mm`, `y0_mm` : float, mm. The centre.

**Returns**
- Amplitude array: `float64`, shape `g.shape`, values in (0, 1], peak 1 at (x0, y0). It is
  not a Field: pass it as `A` to `from_amp_phase`, or multiply a field by it.

```python
A = gaussian(g, 0.3, x0_mm=0.2)
```

### `disk(g, radius_mm, x0_mm=0.0, y0_mm=0.0)`
A hard-edged circle.

**Parameters**
- `g` : Field (grid).
- `radius_mm` : float, mm.
- `x0_mm`, `y0_mm` : float, mm. The centre.

**Returns**
- Amplitude array: `float64`, shape `g.shape`, exactly 1.0 where r ≤ radius and 0.0
  elsewhere. Use it as an amplitude, or as a transmittance (`field * disk(...)` is an iris).

```python
A = disk(g, 0.5)
```

### `tilt(g, fx=0.0, fy=0.0, *, angle_x_deg=0.0, angle_y_deg=0.0)`
A linear phase: a plane wave travelling at an angle.

**Parameters**
- `g` : Field (grid).
- `fx`, `fy` : float, cycles/mm. Where the spectrum moves to.
- `angle_x_deg`, `angle_y_deg` : float, degrees from the z axis, towards +x / +y. The lab way
  to say the same thing: adds sinθ/λ to `fx` / `fy` (0.5° at 633 nm is 13.8 cycles/mm).

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, 2π(fx·x + fy·y). It is not wrapped and
  is 0 at the origin. Plots show it wrapped, as stripes 1/fx apart.

```python
phi = tilt(g, fx=5, fy=-2)
phi = tilt(g, angle_x_deg=0.2)      # beam 0.2° off axis towards +x
```

### `quadratic(g, f_mm)`
The phase of a thin lens.

**Parameters**
- `g` : Field (grid).
- `f_mm` : float, mm. Positive converges, negative diverges.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, −π(x²+y²)/(λf). Not wrapped; 0 at the
  origin.

```python
phi = quadratic(g, 200)
```

### `vortex(g, charge=1)`
A helical phase.

**Parameters**
- `g` : Field (grid).
- `charge` : int ℓ. The topological charge.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, ℓ·atan2(y, x), in (−ℓπ, ℓπ]. It is 0 at
  the origin pixel.

```python
phi = vortex(g, 2)
```

### `pad(field, shape)`
Zero-pads, or crops, around the centre.

**Parameters**
- `field` : Field.
- `shape` : tuple (rows, cols). Each axis may be larger (pad) or smaller (crop).

**Returns**
- Field: a new Field (a copy) with the same pitch. The origin pixel stays the origin
  pixel; a padded area is 0.

```python
big = pad(u, (512, 512))
```

### `resample(field, shape, dx_mm, center_mm=(0.0, 0.0))`
The field on another grid, by bilinear interpolation of its real and imaginary parts.

**Parameters**
- `field` : Field.
- `shape` : tuple (rows, cols). The new shape.
- `dx_mm` : float, mm. The new pitch.
- `center_mm` : (x, y) in mm. The point of the old frame that lands on the new grid's
  origin pixel.

**Returns**
- Field: shape `shape`, pitch `dx_mm`, the same wavelength. Points outside the old frame
  are 0.

Bilinear interpolation smears a phase that changes by more than ~1 rad per old pixel, and
it doesn't average over the new pixel's area.

```python
fine = resample(u, (300, 300), 0.004)
```

### `fft2c(a)`, `ifft2c(a)`
Centred FFT and inverse FFT on plain arrays.

**Parameters**
- `a` : ndarray, 2-D, real or complex.

**Returns**
- `complex128` ndarray of the same shape. The origin is at index n//2 in and out. `fft2c` is
  not scaled (a sum); `ifft2c` includes 1/N. For physical units, use `Field.spectrum()`.

```python
A_f = fft2c(u.u); back = ifft2c(A_f)
```

---

## 2. Phase masks: `onn.processing.masks`, `onn.processing.complex_encoding`

A mask is a phase array: data, not light. Send it to `SLM.set_phase` (simulated or real),
or use it as `phi` in `from_amp_phase`. The gratings run along x. `period_px` is in pixels of
`g`, and may be fractional. `depth` is the fraction of the full modulation (2π for blazed,
π for binary and sinusoidal). The sawtooth is measured from x = 0, the centre pixel.

### `masks.flat(g)`
**Returns** a phase array of `float64` zeros, shape `g.shape`.
```python
phi = masks.flat(g)
```

### `masks.blazed(g, period_px, depth=1.0)`
A sawtooth grating. At depth 1 it sends all the light into the +1 order, at fx = 1/(period·dx).

**Parameters**
- `g` : Field (grid).
- `period_px` : float > 0, pixels of g.
- `depth` : float. 1 = a full 2π ramp.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, in [0, 2π·depth). Rising along +x.

```python
phi = masks.blazed(g, period_px=16, depth=0.9)
```

### `masks.binary(g, period_px, depth=1.0)`
A square wave. At depth 1 it gives the ±1 orders (8/π² of the power) and no 0th order.

**Parameters:** as for `blazed`.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians. Each value is 0 or π·depth, in 50 %
  duty.

```python
phi = masks.binary(g, 16)
```

### `masks.sinusoidal(g, period_px, depth=1.0)`
A sinusoidal phase grating. Order m carries J_m(π·depth)² of the power.

**Parameters:** as for `blazed`.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, π·depth·sin(2πx/(period·dx)), in
  [−π·depth, π·depth].

```python
phi = masks.sinusoidal(g, 16, depth=0.5)
```

### `masks.vortex(g, charge=1)`, `masks.lens_phase(g, f_mm)`
The same functions as `vortex` and `quadratic` in §1, listed here with the masks.
```python
phi = masks.vortex(g, 1) + masks.lens_phase(g, 500)
```

### `masks.zones(g, radii_mm)`
Concentric rings of phase 0, π, 0, π, … from the centre out: a binary annular pupil filter,
such as a super-oscillatory one.

**Parameters**
- `g` : Field (grid), in the plane where the filter sits.
- `radii_mm` : sequence of float, mm, increasing. The phase flips at each radius. The last zone
  has no outer edge: put an `Aperture` before the filter.

**Returns**
- Phase array: `float64`, shape `g.shape`, radians, 0 or π.

```python
phi = masks.zones(g, [0.2, 0.4, 0.6])
rings = Mask(lambda g: np.exp(1j * masks.zones(g, [0.2, 0.4, 0.6])))    # as a part
```

### `masks.from_image(g, path, width_mm)`
The amplitude transmittance of a physical mask (an object: pinhole, slit, target) from a
picture of it. Not a phase mask; it is here because it is data you design.

**Parameters**
- `g` : Field (grid). Any pitch, also finer than the SLM's.
- `path` : str or Path. A png/jpg/bmp (read as grayscale) or a 2-D `.npy` array in 0..1.
- `width_mm` : float, mm. The physical width of the whole picture.

**Returns**
- Amplitude array: `float64`, shape `g.shape`, in [0, 1]. White = 1 (open), black = 0. The
  picture is centred on g, upright (its top row at +y) and linearly interpolated; outside it
  the value is 0 (opaque). For a picture with dark holes on white, use `1 - from_image(...)`.

```python
import tempfile, os
path = os.path.join(tempfile.mkdtemp(), "pinhole.npy")
np.save(path, (np.hypot(*np.mgrid[-50:50, -50:50]) < 20).astype(float))   # stands in for a picture
obj = Mask(masks.from_image, path=path, width_mm=1.0)    # a part: u · t(x, y)
u_after = obj(from_amp_phase(g, 1.0))
```

### `bolduc_phase(field=None, *, amp=None, phase=None, period_px=None, angle_rad=0.0, carrier=None, normalize=True)`
A phase-only pattern whose +1 diffraction order carries a complex field (Bolduc 2013
encoding). Pick the +1 order with an iris in the Fourier plane.

**Parameters**
- `field` : complex ndarray, 2-D. The target a·e^{jφ}. Give either this, or `amp` and/or
  `phase`.
- `amp` : real ndarray ≥ 0. The target amplitude; 1 if omitted.
- `phase` : real ndarray, radians. The target phase; 0 if omitted.
- `period_px` : float > 0. The period of the carrier grating, in pixels. Give either this
  (plus `angle_rad`) or `carrier`.
- `angle_rad` : float. The direction of the grating; 0 = along x.
- `carrier` : real ndarray, radians, the same shape. A full carrier phase, e.g. a steering
  mask.
- `normalize` : bool. True scales the amplitude to a peak of 1. With False, the amplitude
  must already be ≤ 1, which keeps one scale across several patterns.

**Returns**
- Phase array: `float64`, the shape of the target, radians, in [0, 2π).

**Raises**
- `ValueError`: both or neither of `field` and `amp`/`phase` given; shapes differ; a
  negative amplitude; both or neither of `period_px` and `carrier`; an amplitude that is 0
  everywhere; max amplitude > 1 with `normalize=False`.

```python
target = gaussian(g, 0.3) * np.exp(1j * vortex(g, 1))
phi = bolduc_phase(target, period_px=8)
```

### `grating_carrier(shape, period_px, angle_rad=0.0)`
A linear phase ramp on a pixel grid (no Field needed).

**Parameters**
- `shape` : tuple (rows, cols).
- `period_px` : float > 0.
- `angle_rad` : float. 0 = along x.

**Returns**
- Phase array: `float64`, shape `shape`, radians, 2π(x·cosθ + y·sinθ)/period, with x and y
  as pixel indices. Not wrapped; 0 at **pixel (0, 0)**, not at the centre.

**Raises**
- `ValueError`: `period_px` ≤ 0.

```python
c = grating_carrier(g.shape, 16, angle_rad=np.pi / 4)
```

### `first_order_field(slm_phase, period_px, angle_rad=0.0, radius_frac=0.5)`
A quick check of a Bolduc pattern: an ideal 4f with an iris around the +1 order, shifted
back onto the axis.

**Parameters**
- `slm_phase` : real ndarray, 2-D, radians.
- `period_px`, `angle_rad` : the carrier used to encode.
- `radius_frac` : float. The iris radius, as a fraction of the carrier frequency.

**Returns**
- complex ndarray (not a Field), shape `slm_phase.shape`. Approximately the target divided
  by its peak, low-passed by the iris. A grating that doesn't tile the frame leaks a few %
  at the frame's edge.

```python
rec = first_order_field(phi, 8)
```

### `inverse_sinc(a)`
Solves sin(x)/x = a for x in [−π, 0]. The encoding uses it.

**Parameters**
- `a` : real scalar or array, in [0, 1].

**Returns**
- `float64` ndarray of the same shape.

**Raises**
- `ValueError`: any value outside [0, 1].

```python
x = inverse_sinc(np.array([0.5, 1.0]))
```

---

## 3. Physical parts: `onn.sim_table.elements`

Every part is a callable `part(u) -> Field`. It takes its grid from the incoming field and
returns a **new** Field; the input is left unchanged. Chain parts with `System`.
`repr(part)` shows its parameters.

### `FreeSpace(z_mm)`
Exact scalar propagation by a distance z (angular spectrum).

**Parameters**
- `z_mm` : float, mm. A negative value propagates backwards.

**Call** `FreeSpace(z)(u)`
- **Returns:** Field on the same grid. Evanescent components are dropped. If z = 0, `u`
  itself is returned.
- **Warns:** `UserWarning` when more than 1 % of the light can reach the frame edge and wrap
  around to the other side. Pad the field (`pad`).

```python
v = FreeSpace(50)(u)
```

### `Lens(f_mm, aperture_mm=None)`
A thin lens, optionally with a finite clear aperture.

**Parameters**
- `f_mm` : float, mm. Positive converges.
- `aperture_mm` : float, mm, or None. The clear **radius**, not the catalogue diameter (a Ø1"
  lens is about 11.4); None = unlimited.

**Call** `Lens(f)(u)`
- **Returns:** Field `u · exp(−jπr²/(λf)) · disk(aperture)`.
- **Warns:** `UserWarning` if the lens phase aliases on this grid (r > λ|f|/(2dx)); if the
  aperture is wider than the frame.

**Method** `.transmittance(g)`: complex ndarray, shape `g.shape`.

```python
v = Lens(200, aperture_mm=0.8)(u)
```

### `Aperture(radius_mm, x0_mm=0.0, y0_mm=0.0)`
A circular iris.

**Parameters**
- `radius_mm` : float, mm.
- `x0_mm`, `y0_mm` : float, mm. The centre.

**Call:** returns Field `u · disk(...)`. The edge is hard (pixelated).

**Method** `.transmittance(g)`: `float64` 0/1 ndarray, shape `g.shape`.

```python
v = Aperture(0.2, x0_mm=0.1)(u)
```

### `Slit(half_width_mm, x0_mm=0.0)`
A slit along y.

**Parameters**
- `half_width_mm` : float, mm.
- `x0_mm` : float, mm. The centre.

**Call:** returns Field `u` where |x − x0| ≤ half_width, and 0 elsewhere.

```python
v = Slit(0.05)(u)
```

### `Mask(fn=None, **params)`
Any thin element: u_out = u · t, where t = fn(g, **params).

**Parameters**
- `fn` : a callable `fn(g, **params)` that returns a transmittance (a scalar, or a real or
  complex array that broadcasts to `g.shape`). Leave it out only in a subclass that defines
  `transmittance(g)`.
- `**params` : keyword arguments passed to `fn`.

**Call:** returns Field `u · fn(u, **params)`.

**Method** `.transmittance(g)`: `fn(g, **params)`.

```python
v = Mask(disk, radius_mm=0.2)(u)
phase_plate = Mask(lambda g, a: np.exp(1j * a * g.X ** 2), a=50.0)
v = phase_plate(u)
```

### `SLM(shape=(1200, 1920), pitch_um=8.0, phase_depth=1.0, incidence_deg=0.0)`
A phase-only SLM. It takes the same calls as the real one, and it is a part.

**Parameters**
- `shape` : tuple (rows, cols). The SLM's pixels.
- `pitch_um` : float, µm.
- `phase_depth` : float. The fraction of 2π the LUT really reaches; < 1 models a short LUT.
- `incidence_deg` : float, degrees. The beam meets the SLM at this angle in the x–z plane and
  leaves along the specular reflection, the axis of the parts after it. The field is across
  that axis, where the SLM's x looks shorter by cos θ, so a grating of period p has frequency
  1/(p·cos θ). In and out at the same angle, a round beam stays round. Not modelled: the
  ±w·sin θ depth across the beam and the LC's angle-dependent retardance.

**Attributes**
- `.pattern` : `uint16` ndarray, `shape`. The gray levels shown (0..1023); starts all 0.
- `.phase` : `float64` ndarray, `shape`, radians. The phase the pattern shows. Gray k gives
  `SLM_GRAY_SIGN·2π·phase_depth·(k+1)/1024`, the real SLM's convention (§4). The values
  are in [−2π, 0) and equal the set phase **mod 2π**, not as numbers.
- `.shape`, `.pitch_um`, `.phase_depth`, `.incidence_deg` : as given (assignable).

**Methods**
- `.set_phase(phase, settle=False)`. Shows a phase array.
  - `phase` : real array of shape `shape`, radians, any range (it is wrapped).
  - `settle` is ignored; it is there so calls match the real driver.
  - Returns None.
  - **Side effect:** replaces `.pattern` with the gray the real `MeadowlarkHDMI.set_phase`
    would send. It is the same rounding, bit for bit.
- `.write_pattern(gray)`. Shows a gray array.
  - `gray` : integer array of shape `shape`, 0..1023.
  - Returns None.
  - **Side effect:** sets `.pattern`, a `uint16` copy.
  - **Raises** `ValueError`: wrong shape, or a level outside 0..1023 (as the real SLM).
- `.transmittance(g)`: complex ndarray, shape `g.shape`, `exp(j·phase)`. The SLM is centred
  on g and cropped or zero-padded to g's shape; outside the SLM it is 0 (that light is
  lost). Each field pixel shows the SLM pixel it lies on, so g may be finer than the SLM
  (e.g. 4 µm, for an object with features below 8 µm). With `incidence_deg`, x is read along
  x/cos θ.
  - **Raises** `ValueError`: g's pitch is coarser than the SLM pitch.

**Call** `slm(u)`
- **Returns:** Field `u · transmittance(u)`.
- **Raises:** `ValueError` if `u.dx_mm` > `pitch_um/1000`.

```python
slm = SLM(shape=(256, 256), phase_depth=0.9)
slm.set_phase(masks.blazed(g, 16))
v = slm(u)
```

### `gray_to_phase(gray, depth=1.0)`
The phase (radians) that gray levels show: `SLM_GRAY_SIGN·2π·depth·(k+1)/1024`. `SLM.phase` uses
it, and so does the real SLM (`onn.hardware.meadowlark_slmsuite` re-exports it), so
`set_phase(gray_to_phase(k))` sends exactly the grays `k`.

**Returns:** `float64` ndarray, the shape of `gray`.

```python
ph = gray_to_phase(np.array([0, 511, 1023]))      # −2π/1024, −π, −2π
```

### `System(*parts)`
Parts in the order light meets them. A System is itself a part, so systems nest.

**Parameters**
- `*parts` : parts (callables Field → Field).

**Attributes**
- `.parts` : list. Edit it in place to swap, add or remove a part.

**Call** `sys(u)`
- **Returns:** Field, the output of the last part. With no parts, `u` itself.

**Methods**
- `.trace(u)`
  - **Returns:** list of `(label, Field)` tuples, `len(parts) + 1` long: `("input", u)`,
    then `("after <repr of part>", field)` for each part.
- `.show(u, x_max_mm=None, f_max=None, panel_in=3.0)`
  - Plots every plane of `trace` with `show`.
  - **Returns:** a matplotlib Figure.

```python
f = 100
setup = System(FreeSpace(f), Lens(f, aperture_mm=0.8), FreeSpace(f))
out = setup(u)
planes = setup.trace(u)
setup.parts[1] = Lens(f, aperture_mm=0.5)
```

### `Camera(shape=(1080, 1440), pitch_um=3.45, gain=1.0, max_count=1023, center_mm=(0.0, 0.0))`
Samples a field's intensity on camera pixels. It is not a part: it ends the light path.

**Parameters**
- `shape` : tuple (rows, cols). The sensor's pixels.
- `pitch_um` : float, µm.
- `gain` : float. counts = gain · I · (pixel area in mm²). With gain = 1, the total counts
  equal `u.power` while nothing saturates.
- `max_count` : float. Counts are clipped at this value.
- `center_mm` : (x, y) in mm. The field point that the sensor's centre pixel sees.

**Methods**
- `.capture(u)`
  - **Returns:** a camera frame: `float64` ndarray of shape `shape`, counts in
    [0, max_count]. It is **not** rounded to integers.
  - The intensity is point-sampled (bilinear). There is no noise, Bayer filter or
    integration over the pixel area: for those, see `FakeCamera` in §9.
- `.pixel_of(x_mm, y_mm)`
  - **Returns:** a tuple `(col, row)` of floats: the pixel that sees field point (x, y).

```python
cam = Camera(gain=5e7)
img = cam.capture(u)
col, row = cam.pixel_of(0.0, 0.0)
```

### `Element`
The base class of all parts. Subclass it and define `__call__(self, u) -> Field` for a
part that isn't a thin mask; for a thin one, subclass `Mask` and define `transmittance(g)`.
`repr` lists the instance attributes whose names don't start with `_`.

```python
class Attenuator(Element):
    def __init__(self, t):
        self.t = t
    def __call__(self, u):
        return u * self.t

v = Attenuator(0.5)(u)
```

---

## 4. Lab masks and gray bitmaps on the simulated SLM

**Yes: anything made for the real SLM runs on `SLM` unchanged.** The simulated SLM takes the
same calls as the real one, with the same gray ↔ phase convention and the same rounding.
`set_phase` gives the same gray as the real `MeadowlarkHDMI.set_phase`, bit for bit, and a
gray array shows the same phase. A selftest (`onn/hardware/slm_masks.py`) checks this
against the real driver's code.

| What you have from the lab | Format | In the sim |
|---|---|---|
| A phase mask (`save_mask`, `scratch/slm_masks/*.npy`, or a slmsuite `toolbox.phase.*` on `mask_grid()`) | real `float32`/`float64` radians, (1200, 1920) | `slm.set_phase(np.load(path))` |
| A complex mask (`save_mask` of a complex array) | `complex64`, (1200, 1920), \|a\| ≤ 1 | Encode it on the steering phase first, as `slm_masks.compose` does: `slm.set_phase(bolduc_phase(c, carrier=steer, normalize=False))` |
| A gray bitmap (`beam_steer.blazed`, `slm_lut.calibration_pattern`, anything given to `MeadowlarkSLM.write_pattern`) | integer 0..1023, (1200, 1920) | `slm.write_pattern(gray)` |

**Things to know:**
- **Size.** Full-frame lab masks need `SLM()` at its default `shape`, (1200, 1920). The field
  must be on the SLM pitch (8 µm) or finer. It can be smaller than the SLM: the SLM is centred on the
  field, and only the central window the field covers is simulated. That keeps it fast.
- **The gray sign.** `lab_constants.SLM_GRAY_SIGN = −1`: more gray means less phase delay
  (slmsuite's convention). This is **provisional**: it is not yet confirmed on the bench
  (see `onn/hardware/slm_masks.md`, "Sign of the phase"). The real driver and the sim both
  read it, so a bench result changes both in one place. Phases passed to `set_phase` are not
  affected by the sign; only raw gray bitmaps are.
- **Image files.** The repo has no image-file path; the real SLM is sent numpy gray arrays.
  An image made for Meadowlark's own software has to become a (1200, 1920) integer array in
  0..1023 before `write_pattern`. This scaling is unchecked: an 8-bit image that spans
  0–2π would need ×4.

```python
sim_slm = SLM()                                              # full Meadowlark frame, 8 µm
lab_grid = grid(lab.SLM_SHAPE, lab.SLM_PITCH_UM * 1e-3)      # the SLM's own grid
steer = masks.blazed(lab_grid, 8)                             # stands in for np.load("scratch/slm_masks/steer_....npy")
sim_slm.set_phase(steer)                                      # a phase mask, as on the real SLM

beam = from_amp_phase(grid((512, 512), 0.008), gaussian(grid((512, 512), 0.008), 0.6))
after = sim_slm(beam)                                         # only the central 512×512 is simulated

gray = (np.arange(1920) * 1024 // 8 % 1024).astype(np.uint16)[None, :].repeat(1200, 0)
sim_slm.write_pattern(gray)                                   # a gray bitmap, as on MeadowlarkSLM

c = 0.8 * np.exp(1j * vortex(lab_grid, 1))                    # a complex lab mask
sim_slm.set_phase(bolduc_phase(c, carrier=steer, normalize=False))
```

---

## 5. Ideal models: `onn.sim_table.ideal`

Closed-form shortcuts, exact under the assumptions each one states. They are parts
(callable Field → Field), so they go in a System and in `compare`. Each entry names the
practical System it stands for.

### `IdealFilter(H_fn, **params)`
A perfect LSI system: U_out = H·U_in.

**Parameters**
- `H_fn` : a callable `H_fn(g, **params)` that returns an H array, e.g. `circ`, `gauss`,
  `rect`, `iris_at_fourier`, or your own function.
- `**params` : keyword arguments for `H_fn`.

**Call:** returns Field on the same grid, `F⁻¹{H·F{u}}`. H is rebuilt for each field's
grid.

**Practical counterpart:** a 4f with a stop in the Fourier plane. With `rect`, h is the sinc
low-pass.

```python
v = IdealFilter(circ, cutoff=5.0)(u)
v = IdealFilter(rect, half_width_x=5.0)(u)
```

### `IdealFourierTransform(f_mm, shape=None, dx_mm=None, center_mm=(0.0, 0.0))`
The 2f system with an infinite lens: u_f(x, y) = U(x/λf, y/λf)/(jλf).

**Parameters**
- `f_mm` : float, mm.
- `shape` : tuple (rows, cols), or None. The output grid; None = the natural FFT grid.
- `dx_mm` : float, mm, or None. The output pitch when `shape` is given; None = the input
  pitch.
- `center_mm` : (x, y) in mm. The focal-plane point at the output's centre pixel (with
  `shape`).

**Call**
- **Returns:** Field. Without `shape`: square, N = max(input shape) (the input is padded to
  square), pitch λf/(N·dx). With `shape`: exactly that grid (a matrix DFT).

**Practical counterpart:** `System(FreeSpace(f), Lens(f, D), FreeSpace(f))`.

```python
spot = IdealFourierTransform(100, shape=(64, 64), dx_mm=0.004)(u)
```

### `Ideal4f(f1_mm, f2_mm=None, pupil=None, **params)`
4f imaging with infinite lenses and a pupil in the shared Fourier plane.

**Parameters**
- `f1_mm` : float, mm.
- `f2_mm` : float, mm, or None (= f1).
- `pupil` : a callable `pupil(g, **params)` that returns an H array, or None (fully open).
  It is evaluated on the *input* grid.
- `**params` : keyword arguments for `pupil`.

**Call:** returns Field of the same shape, pitch `dx·f2/f1`. The image is inverted
(x → −x) and scaled by f1/f2 in amplitude, so the power is kept.

**Practical counterpart:** FreeSpace(f1), Lens(f1), FreeSpace(f1), stop, FreeSpace(f2),
Lens(f2), FreeSpace(f2).

```python
v = Ideal4f(100, pupil=iris_at_fourier, radius_mm=0.3, f_mm=100)(u)
```

### `Incoherent(system, inverted=True)`
An imaging system lit by an incoherent source (a lamp): object points don't interfere, so the
image is the object's intensity convolved with the PSF, I_out = |s|² ∗ I_in.

**Parameters**
- `system` : a part or System that images, coherent on its own: `Ideal4f`, or two
  `IdealFourierTransform` with parts between them. It must be shift-invariant, keep the grid's
  shape, and have output pitch \|M\|·dx.
- `inverted` : bool. True for a 4f or a single lens (x → −x), False for an upright image.

**Call** `Incoherent(system)(u)`
- `u` : Field. Only `u.I`, the object's intensity, is used; its phase is ignored.
- **Returns:** Field on the system's output grid. Its `.I` is the image and its phase is 0.
  It works in `show` and `Camera.capture`, but it isn't a wave: don't propagate it, and
  ignore its spectrum panel.
- The scale: each grid pixel is an independent emitter of amplitude `u.A`. Compare
  intensities only between runs on the same grid.
- **Raises** `ValueError`: the system changes the grid's shape.

One wavelength per call (the field's own). For the PSF itself, pass a single lit pixel.

**Practical counterpart:** the average of `system(u · e^{jφ}).I` over random phases φ, one per
pixel.

```python
pts = from_amp_phase(g, disk(g, 0.004, x0_mm=-0.06) + disk(g, 0.004, x0_mm=0.06))
img = Incoherent(Ideal4f(100, pupil=iris_at_fourier, radius_mm=0.3, f_mm=100))(pts)
```

### `Fresnel(z_mm)`
The paraxial approximation of `FreeSpace(z)`.

**Parameters**
- `z_mm` : float, mm.

**Call:** returns Field on the same grid, using
H = e^{jkz}·exp(−jπλz(fx²+fy²)). It gives no wrap warning.

```python
v = Fresnel(50)(u)
```

### `Fraunhofer(z_mm, shape=None, dx_mm=None)`
The far field at a distance z. Valid when z ≫ D²/λ.

**Parameters**
- `z_mm` : float, mm.
- `shape`, `dx_mm` : the output grid, as in `IdealFourierTransform`.

**Call:** returns Field on the grid `IdealFourierTransform(z_mm, shape, dx_mm)` gives
(natural pitch λz/(N·dx)), including the quadratic phase e^{jπr²/λz}.

```python
far = Fraunhofer(1000)(u)
```

### `compare(practical, ideal, u, plot=True, **show_kw)`
Runs a practical and an ideal model on the same input and measures how far apart they are.

**Parameters**
- `practical`, `ideal` : parts.
- `u` : Field. The input to both.
- `plot` : bool. If True, plots practical, ideal (scaled by c) and their difference.
- `**show_kw` : `x_max_mm`, `f_max`, `panel_in` for the plot.

**Returns**
- dict of floats, computed on the practical output's grid. The ideal output is padded, or
  resampled if its pitch differs. c is the best complex scale fitted between them.

| Key | Meaning |
|---|---|
| `overlap` | \|⟨a,b⟩\|²/(\|a\|²\|b\|²), in [0, 1]; 1 = the same shape, up to a constant scale and phase |
| `rel_rms` | \|a − c·b\|/\|a\|, with the best complex scale c |
| `power_ratio` | power(ideal) / power(practical) |

**Side effects:** with `plot=True`, it creates a matplotlib figure.

```python
r = compare(System(FreeSpace(100), Lens(100), FreeSpace(100)),
            IdealFourierTransform(100, shape=g.shape, dx_mm=g.dx_mm), u, plot=False)
r["overlap"]
```

---

## 6. Transfer functions and operations: `onn.sim_table.ops`

The function layer the parts wrap. The H builders are what you pass to `IdealFilter` and
`Ideal4f`. The other functions are for one-off operations; for a setup, prefer the parts.
All H builders return an H array of shape `g.shape`, centred, on g's frequency grid.

### `circ(g, cutoff, fx0=0.0, fy0=0.0)`
A hard circular stop.

**Parameters**
- `g` : Field (grid).
- `cutoff` : float, cycles/mm. The radius.
- `fx0`, `fy0` : float, cycles/mm. The centre.

**Returns**
- `float64` H array: 1.0 for |f − f0| ≤ cutoff, else 0.0.

```python
H = circ(g, 5.0, fx0=10.0)
```

### `gauss(g, sigma, fx0=0.0, fy0=0.0)`
A soft stop.

**Parameters**
- `sigma` : float, cycles/mm.
- the others as `circ`.

**Returns**
- `float64` H array: exp(−|f − f0|²/(2σ²)), with a peak of 1.

```python
H = gauss(g, 5.0)
```

### `rect(g, half_width_x, half_width_y=None, fx0=0.0, fy0=0.0)`
A rectangular stop.

**Parameters**
- `half_width_x` : float, cycles/mm.
- `half_width_y` : float, cycles/mm, or None (= x). Give a huge value for a slit.

**Returns**
- `float64` 0/1 H array.

```python
H = rect(g, 5.0, 1e9)
```

### `iris_at_fourier(g, radius_mm, f_mm, x0_mm=0.0, y0_mm=0.0)`
A real iris in the focal plane of lens f, expressed as an H array.

**Parameters**
- `radius_mm` : float, mm. The iris radius.
- `f_mm` : float, mm. The lens.
- `x0_mm`, `y0_mm` : float, mm. The iris centre in the focal plane.

**Returns**
- `float64` 0/1 H array: `circ(g, R/(λf), x0/(λf), y0/(λf))`.

```python
H = iris_at_fourier(g, radius_mm=0.3, f_mm=100)
```

### `free_space(g, z_mm)`
The angular-spectrum transfer function for a distance z.

**Parameters**
- `z_mm` : float, mm.

**Returns**
- `complex128` H array: exp(j2πz·√(1/λ² − fx² − fy²)), and 0 for evanescent frequencies.

```python
H = free_space(g, 50)
```

### `filter_H(field, H)`
Applies a transfer function.

**Parameters**
- `field` : Field.
- `H` : H array of shape `field.shape`.

**Returns**
- Field on the same grid, F⁻¹{F{u}·H}.

**Raises**
- `ValueError`: `H.shape` ≠ `field.shape`.

```python
v = filter_H(u, circ(u, 5.0) * gauss(u, 8.0))     # stops cascade by multiplying
```

### `convolve_h(field, h)`
Convolves with an impulse response, as the continuous convolution ∫u(x′)h(x−x′)dx′.

**Parameters**
- `field` : Field.
- `h` : ndarray of shape `field.shape` on the spatial grid, with its origin at the centre
  pixel, in 1/mm².

**Returns**
- Field on the same grid.

**Raises**
- `ValueError`: shape mismatch.

```python
h = gaussian(g, 0.02) / (np.pi * 0.02 ** 2 / 2)    # unit-area kernel
v = convolve_h(u, h)
```

### `propagate(field, z_mm)`
Returns Field: `filter_H(field, free_space(field, z_mm))`. This is `FreeSpace(z)` without
the wrap warning.
```python
v = propagate(u, 50)
```

### `lens(field, f_mm)`
Returns Field: `field · exp(−jπr²/(λf))`. This is `Lens(f)` without an aperture or warnings.
```python
v = lens(u, 200)
```

### `fourier_lens(field, f_mm)`
Returns Field: the 2f focal-plane field. The input is padded to square N = max(shape); the
output pitch is λf/(N·dx). The same as `IdealFourierTransform(f)`.
```python
v = fourier_lens(u, 100)
```

### `fourier_lens_on(field, f_mm, shape, dx_mm, center_mm=(0.0, 0.0))`
The same, sampled on any output grid (a matrix DFT, exact). This is
`IdealFourierTransform(f, shape, dx_mm, center_mm)`.

**Parameters**
- `shape` : tuple (rows, cols). The output grid.
- `dx_mm` : float, mm. The output pitch.
- `center_mm` : (x, y) in mm. The focal-plane point at the output's centre pixel.

**Returns**
- Field: shape `shape`, pitch `dx_mm`.

Cost grows with input size × output size; keep the input to a few hundred pixels across.

```python
v = fourier_lens_on(u, 100, (64, 64), 0.004)
```

### `four_f(field, f1_mm, f2_mm=None, pupil=None)`
Ideal 4f imaging. `Ideal4f` is the same with a pupil *function*.

**Parameters**
- `pupil` : H **array** of the input's shape, or None.

**Returns**
- Field: the same shape, pitch `dx·f2/f1`, inverted.

**Raises**
- `ValueError`: the pupil's shape ≠ the field's shape.

```python
v = four_f(u, 100, 200, pupil=circ(u, 5.0))
```

---

## 7. Plots: `onn.sim_table.view`

### `show(*fields, titles=None, x_max_mm=None, f_max=None, panel_in=3.0, limits_mm=None)`
One row per field, four panels: |A|, φ (blank where |A| < 0.1 % of its peak), I, and the
spectrum |U|² in dB (normalized, floor −60 dB).

**Parameters**
- `*fields` : Fields.
- `titles` : list of str, one per field, or None.
- `x_max_mm` : float, mm, or None. Zooms the space panels to ±x_max on both axes.
- `f_max` : float, cycles/mm, or None. Zooms the spectrum to ±f_max.
- `panel_in` : float, inches per panel.
- `limits_mm` : list with one `(x0, x1, y0, y1)` (mm) or None per field, or None. Zooms each
  row's space panels by itself, overriding `x_max_mm`.

**Raises**
- `ValueError`: `limits_mm` doesn't have one entry per field.

**Returns**
- matplotlib Figure. In a notebook it is displayed when the cell ends.

```python
fig = show(u, FreeSpace(50)(u), titles=["z=0", "z=50"], x_max_mm=0.8, f_max=10)
```

### `show_H(H, g, f_max=None, title="H", panel_in=3.0)`
Plots |H| and arg H (blank where |H| is ~0).

**Parameters**
- `H` : H array.
- `g` : the Field whose frequency grid H is on.
- `f_max` : float, cycles/mm, or None.
- `title` : str.

**Returns**
- matplotlib Figure.

```python
fig = show_H(circ(g, 10.0), g, f_max=30)
```

### `show_frame(img, max_count=None, spots=None, title="", panel_in=4.0)`
Shows a camera frame as the lab sees it: pixel axes with row 0 at the **top**, so y points
down, unlike `show`. It works the same on `Camera.capture`, `FakeCamera.snap` and real Zelux
frames.

**Parameters**
- `img` : 2-D camera frame, in counts.
- `max_count` : float or None. If given, fixes the colour scale to 0..max_count and marks
  saturated pixels (≥ max_count − 1, what the Zelux reads at full scale) in cyan. None
  scales the colours to the frame.
- `spots` : list of blob dicts (`blobs` output), or None. Each is circled and numbered in
  list order (0 = brightest).
- `title` : str. The frame's maximum and the saturated pixel count are appended.
- `panel_in` : float, inches of figure height.

**Returns**
- matplotlib Figure.

Weak orders are invisible on a linear colour scale; pass `spots=blobs(img,
rel_threshold=0.01)` to see them marked.

```python
cam = Camera(shape=(200, 300), gain=5e7)
frame = cam.capture(u)
fig = show_frame(frame, cam.max_count, spots=blobs(frame, min_signal=5), title="sim")
```

---

## 8. Explorer: `onn.sim_table.explorer`

### `explore(shape=(1200, 1920), dx_mm=0.008)`
The dropdown and slider UI for SLM → z1 → element → z2 → sensor.

**Parameters**
- `shape`, `dx_mm` : the SLM grid. The default is the whole SLM (15.36 × 9.6 mm).

**The view.** The whole SLM is simulated, and the plots follow the light: each row shows
±`view size` × w around it (default 3, never past the frame), with w the beam's 1/e² radius. The
sensor row shows the real camera's area (4.97 × 3.73 mm).

**The defaults** are the lab's: the beam at the SLM (`BEAM_W_MM`, an estimate) and stock
Thorlabs lens diameters. "pad ×" is `run`'s `pad_factor`.

**Returns**
- An `ipywidgets.VBox`. Put `explore()` last in a cell to display it. Each change reruns
  `run`, plots, and prints the equivalent `run(...)` call and any warnings.

### `run(g, mask, mask_p, amp, amp_p, elem, elem_p, z1_mm=0.0, z2_mm=0.0, pad_factor=1)`
The explorer's chain in code: `System(FreeSpace(z1), element, FreeSpace(z2))` applied to
`from_amp_phase(g, A, φ)`.

**Parameters**
- `g` : Field (grid). The SLM-plane grid.
- `mask`, `amp`, `elem` : str. Keys of `MASKS`, `AMPLITUDES` and `ELEMENTS`.
- `mask_p`, `amp_p`, `elem_p` : dict. The keyword arguments of the chosen entry.
- `z1_mm`, `z2_mm` : float, mm.
- `pad_factor` : int ≥ 1. The SLM field is zero-padded to `pad_factor × g.shape` first.

**Returns**
- tuple of 4 Fields, `(u_slm, u_before, u_after, u_sensor)`, all of shape
  `pad_factor × g.shape`.

**Raises**
- `KeyError`: an unknown name.
- `TypeError`: a wrong parameter name.

**Warns:** as the parts do.

```python
stages = run(g, "blazed", {"period_px": 16, "depth": 1.0}, "gaussian", {"w_mm": 0.3},
             "lens", {"f_mm": 200.0, "aperture_mm": 2.0}, z1_mm=100, z2_mm=200, pad_factor=2)
```

### `MASKS`, `AMPLITUDES`, `ELEMENTS`
dict: `name → (function, {param: (default, min, max, step)})`, or `(default, {label: value})`
for a parameter picked from a dropdown (the lens sizes).
- `MASKS` and `AMPLITUDES` functions take `(g, **params)` and return a phase or amplitude
  array.
- `ELEMENTS` functions take `(**params)` and return a part.
- An int default and an int step give an integer slider.

```python
list(ELEMENTS)
```

### `edge_fraction(u, border=0.05)`
**Returns** a float in [0, 1]: the fraction of the power in the outer `border` fraction of
the frame on each side. A large value means light has probably wrapped around.
```python
edge_fraction(stages[3])
```

### `light_center_w(u)`, `brightest_spot(u)`
**Return** `((x, y), w)` in mm. `light_center_w`: the centroid of all the light and its size.
`brightest_spot`: the highest peak and the size of the spot around it. Both give w = the 1/e²
radius for a Gaussian beam.
```python
(x, y), w = brightest_spot(stages[3])
```

### `view_limits(center, half, extent, min_half=0.0)`, `camera_limits()`
**Return** `(x0, x1, y0, y1)` in mm, for `show(limits_mm=...)`: ±`half` around `center`, cut at
`extent`; and the real camera's area.
```python
fig = show(stages[3], limits_mm=[view_limits((x, y), 3 * w, stages[3].extent)])
```

### `fraction_in(u, limits)`
**Returns** the fraction of the power inside `(x0, x1, y0, y1)`.
```python
fraction_in(stages[3], camera_limits())
```

### `lens_is_sampled(u, f_mm)`
**Returns** True when < 0.1 % of the light `u` at a lens is where the lens phase aliases on this
grid or the frame ends. The explorer then hides `Lens`'s warnings.
```python
lens_is_sampled(stages[1], 200.0)
```

### `plot_orders(fields, titles, f_max=None)`
Plots the power along the fy = 0 cut of each spectrum, each normalized to its own total;
this shows the diffraction orders.

**Parameters**
- `fields` : list of Fields.
- `titles` : list of str.
- `f_max` : float, cycles/mm, or None.

**Returns**
- matplotlib Figure.

```python
fig = plot_orders([stages[0], stages[3]], ["SLM", "sensor"], f_max=40)
```

---

## 9. Bench: `onn.sim_table.bench`

### `bench_scene(slm, f_mm=230.0, beam_w_mm=1.0, axis_px=None, flux=12.0, window_px=384, cam_pitch_um=3.45)`
The camera scene for `FakeCamera` (below): a Gaussian beam on the SLM, then an
ideal lens f, then the camera in its focal plane. Hardware scripts run against it
unchanged.

**Parameters**
- `slm` : `SLM` (§3). It is read at **every** call of the scene, so later `set_phase` /
  `write_pattern` calls show up.
- `f_mm` : float, mm.
- `beam_w_mm` : float, mm. The 1/e² radius, centred on the SLM.
- `axis_px` : (x, y) camera pixels, or None (= the sensor centre). Where the 0th order
  lands.
- `flux` : float. Counts/µs at the 0th-order peak with a flat SLM.
- `window_px` : int. The SLM pixels simulated around the beam; keep it above
  ~6·beam_w/pitch.
- `cam_pitch_um` : float, µm.

**Returns**
- A function `scene(shape)`. It takes `shape` (rows, cols) of the camera, and returns a
  `float64` ndarray of that shape: intensity in counts/µs. `FakeCamera(scene,
  exposure_us=...)` turns it into `uint16` frames with Bayer, noise and saturation.

```python
bslm = SLM(shape=(256, 256))
scene = bench_scene(bslm, f_mm=230, beam_w_mm=0.3, window_px=256)
img_b = scene((120, 160))
```

### `steering_gain_px(f_mm=230.0, cam_pitch_um=3.45, slm_pitch_um=None, wavelength_nm=None)`
**Returns** a float: camera pixels moved per (cycle/SLM pixel) of grating frequency,
λf/(pitch_slm·pitch_cam). None uses `lab_constants`. With `SLM_GRAY_SIGN = −1`, the
simulated steering matrix of `beam_steer` is ≈ −this·I.
```python
steering_gain_px(230)
```

### `FakeCamera(scene_fn, shape=(1080, 1440), exposure_us=1000, dark=5.0, read_noise=1.5, rgb_response=(1.0, 0.08, 0.02), seed=0)`
The simulated Zelux, with the real camera's interface (`snap`, `exposure_us`, `roi`, `shape`,
`max_count`, `bayer_phase`, `info`), so lab scripts run on it unchanged.
`onn.hardware.zelux` re-exports it.

**Parameters**
- `scene_fn` : function `scene(shape)` → counts/µs per pixel, e.g. `bench_scene(...)`.
- `rgb_response` : the red / green / blue sites' response (a Bayer RGGB mosaic).
- `dark`, `read_noise` : counts. `seed` : the noise generator's seed.

**Methods**
- `.snap(n_avg=1)` : a `uint16` frame of `shape`, clipped at `max_count − 1` (1022, like the
  real camera); the float mean of `n_avg` frames when `n_avg > 1`.
- `.roi` : `(x0, y0, x1, y1)` inclusive, even origin, or None for the full sensor.

```python
fcam = FakeCamera(scene, shape=(120, 160), exposure_us=40)
frame = fcam.snap()
```

---

## 10. Angles and positions: `onn.processing.fourier_spatial`

All take and return Python floats.

| Function | Returns | Raises `ValueError` when |
|---|---|---|
| `angle_to_position_mm(theta_rad, f_mm)` | x = f·sinθ in mm, in the focal plane | f ≤ 0 |
| `position_to_angle_rad(x_mm, f_mm)` | θ = asin(x/f) in rad | f ≤ 0, or \|x\| ≥ f |
| `spatial_freq_per_mm(theta_rad, wavelength_nm)` | fx = sinθ/λ in cycles/mm | λ ≤ 0 |
| `paraxial_error_mm(theta_rad, f_mm)` | f·(tanθ − sinθ) in mm: how far the paraxial picture is off | never |

```python
x = angle_to_position_mm(np.radians(1.0), 200); fx = spatial_freq_per_mm(np.radians(1.0), 633)
position_to_angle_rad(x, 200), paraxial_error_mm(np.radians(1.0), 200)
```

---

## 11. Spots in camera frames: `onn.processing.spots`

The same code runs on real Zelux frames and on simulated ones. By default it reads only the
red Bayer sites (every 2nd pixel on each axis). Positions are returned in full-sensor
pixels (x = column, y = row).

### `blobs(img, bayer_phase=0, ref=None, min_signal=50, rel_threshold=0.3, max_count=1023)`
Finds bright spots.

**Parameters**
- `img` : 2-D camera frame (uint16 or float).
- `bayer_phase` : int 0–3. The sensor's Bayer layout (the camera's `bayer_phase`).
- `ref` : a frame of the same shape, or None. Only light above the reference counts;
  otherwise the median is subtracted.
- `min_signal` : float, counts. Return nothing if the peak is below this.
- `rel_threshold` : float in (0, 1]. Drops pixels below this fraction of the peak; lower it
  to find weak orders.
- `max_count` : the full-scale count, used to flag saturation.

**Returns**
- list of dict, brightest (by `sum`) first; empty if nothing is found. Keys:
  - `x`, `y` : float. The signal-weighted centroid, in pixels.
  - `sum` : float. The total signal.
  - `peak` : float. The highest raw value.
  - `area` : int. The number of red sites.
  - `saturated` : int. Sites at ≥ max_count − 1.
  - `edge` : bool. The blob touches the border (its centroid is biased).

```python
frame = Camera(gain=5e7).capture(u)
spots = blobs(frame, min_signal=20, rel_threshold=0.01)
```

### `nearest_blob(found, p, max_dist=None)`
**Parameters**
- `found` : the list from `blobs`.
- `p` : (x, y) in pixels.
- `max_dist` : float, pixels, or None.

**Returns**
- The closest blob dict, or None (none found, or none within `max_dist`).

```python
b = nearest_blob(spots, (720, 540), max_dist=20)
```

### `spot_signal(img, x, y, half=10, bayer_phase=0, color="R", max_count=1023, on_saturation="raise")`
The background-subtracted sum in a square window around a spot.

**Parameters**
- `img` : 2-D frame.
- `x`, `y` : the centre in pixels.
- `half` : int. The window is (2·half+1)² pixels.
- `color` : `"R"`, `"G"` or `"B"`. Which sites to sum.
- `on_saturation` : `"raise"`, `"warn"` or `"ignore"`.

The background is the median of a ring 1.5–2·half from the spot, per pixel.

**Returns**
- float, in counts.

**Raises / Warns**
- `SaturationError` (`"raise"`) or `UserWarning` (`"warn"`) when a pixel in the window is at
  ≥ max_count − 1.

```python
s = spot_signal(frame, b["x"], b["y"], half=10)
```

### `peak_in_windows(img, spots, half=10, bayer_phase=0, color="R")`
**Parameters**
- `spots` : a list of `(x, y, ...)` tuples.
- the others as `spot_signal`.

**Returns**
- int: the highest raw value of the chosen colour inside any of the windows.

```python
peak_in_windows(frame, [(b["x"], b["y"])])
```

### `bayer_mask(shape, color="R", phase=0)`, `red_plane(img, phase=0)`
- `bayer_mask` returns a `bool` ndarray of `shape`, True on that colour's sites.
  **Raises** `ValueError` for a colour other than R, G or B.
- `red_plane` returns a view of `img`: the red sites only, shape ≈ (rows/2, cols/2), pitch
  6.9 µm.

```python
m = bayer_mask(frame.shape); r = red_plane(frame)
```

### `SaturationError`
A subclass of `RuntimeError`, raised by `spot_signal`.

---

## 12. Lab constants: `onn.lab_constants`

| Name | Value | Meaning |
|---|---|---|
| `SLM_SHAPE` | (1200, 1920) | (rows, cols) |
| `SLM_PITCH_UM` | 8.0 | µm |
| `SLM_BITS` | 10 | gray levels 0..1023 |
| `SLM_GRAY_SIGN` | −1 | gray k shows phase SLM_GRAY_SIGN·2π(k+1)/1024 (provisional, §4) |
| `CAMERA_SHAPE` | (1080, 1440) | (rows, cols) |
| `CAMERA_PITCH_UM` | 3.45 | µm, raw sensor; the red plane is 6.9 |
| `CAMERA_MAX_COUNT` | 1023 | 10 bit |
| `WAVELENGTH_NM` | 633.0 | HeNe |
| `BEAM_W_MM` | 1.5 | mm, 1/e² radius of the beam at the SLM (estimate, not measured) |
| `LENS_DIAMETERS_MM` | 12.7, 25.4, 50.8 | dict, name → diameter in mm (Thorlabs Ø1/2", Ø1", Ø2") |
| `LENS_CLEAR_FRACTION` | 0.9 | clear aperture / diameter |

```python
g_slm = grid(lab.SLM_SHAPE, lab.SLM_PITCH_UM * 1e-3)
```
