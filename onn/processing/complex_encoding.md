# complex_encoding

## Purpose
Display a **complex field** (amplitude and phase) with a **phase-only SLM**. The field
appears in the +1 diffraction order of a blazed grating. Use it wherever the optical neural network needs
amplitude-valued inputs or weights, not just phase.

## Theory
Source: E. Bolduc, N. Bent, E. Santamato, E. Karimi, R. W. Boyd, "Exact solution to
simultaneous intensity and phase encryption with a single phase-only hologram",
*Opt. Lett.* **38**, 3546 (2013), [doi:10.1364/OL.38.003546](https://doi.org/10.1364/OL.38.003546)
([authors' PDF](https://www.hajim.rochester.edu/optics/sites/boyd/assets/pdf/publications/Bolduc_OL_13.pdf)).
The code was checked against the paper's Eqs. (2)–(4); the formulas and conventions match.

For a target `a·exp(iφ)` with `0 ≤ a ≤ 1`, the SLM shows

```
Ψ = M · mod(F + carrier, 2π)
M = 1 + sinc⁻¹(a)/π        sinc(x) = sin(x)/x,  sinc⁻¹: [0,1] → [−π, 0]
F = φ − π·M
```

Here sinc is the **unnormalized** `sin(x)/x` on the branch `[−π, 0]`, as in the paper.
Expanding `exp(iΨ)` in grating harmonics, the +1 order coefficient is
`−sinc(πM − π)·exp(i(F + πM))` (paper Eq. 3). Substituting M and F gives exactly
`−a·exp(iφ)`. The paper calls this exact "in the limit of infinitely many pixels". With few
pixels per period, the result is approximate (see [Choosing the grating period](#choosing-the-grating-period)). The grating **depth** `M` sets the amplitude, the **offset** `F` sets
the phase. Where `a = 0`, `M = 0` and the SLM is flat, so that light goes to the zero order.
The power you lose is the power not sent into the +1 order. Put an iris around the +1
order in the Fourier plane, then image or propagate from there.

## Python API (radians, pixels)
```python
from complex_encoding import bolduc_phase, first_order_field, inverse_sinc

psi = bolduc_phase(field, period_px=8)                    # complex field in
psi = bolduc_phase(amp=a, phase=phi, period_px=8, angle_rad=0.0)
psi = bolduc_phase(field, carrier=my_carrier)             # any carrier phase array
psi = bolduc_phase(field, period_px=8, normalize=False)   # keep amplitude scale (needs max ≤ 1)

rec = first_order_field(psi, period_px=8)                 # ideal 4f + iris simulation
```

- `bolduc_phase` returns `Ψ` in radians in `[0, 2π)`, the same shape as the field (rows, cols).
  `angle_rad = 0` puts the +1 order along +x (columns).
- `normalize=True` (default) scales the amplitude so its maximum is 1, which is the most efficient choice.
  Use `normalize=False` when several patterns must keep the same relative scale, for example
  a sequence of network inputs. The amplitude must then already be in `[0, 1]`.
- The phase is **never** rescaled. It is used exactly as given.

### With slmsuite
slmsuite converts radians to gray levels (wavelength, phase LUT, bit depth), so pass the
result to `set_phase` directly:

```python
from slmsuite.holography import toolbox
from complex_encoding import bolduc_phase

vec = toolbox.convert_vector((1/8, 0), from_units="freq", to_units="norm", hardware=slm)
carrier = toolbox.phase.blaze(slm, vec)          # same as period_px=8, up to a constant phase
slm.set_phase(bolduc_phase(field, carrier=carrier), settle=True)
```

`set_phase` also adds slmsuite's wavefront correction, if one is loaded. That is fine here:
a smooth phase added to `Ψ` multiplies every order by the same correction.
The encoding does assume the SLM gives a linear 0–2π phase response, so load a gamma
or LUT calibration if you have one.

**Efficiency changes from pattern to pattern.** The power in the +1 order depends on the
amplitude pattern. The paper normalizes each measurement by the measured first-order power
of each hologram. For the optical network this matters whenever outputs from different
patterns are compared. Either keep a fixed amplitude scale (`normalize=False`) or track and
correct the efficiency.

**Cheaper approximation (not implemented).** The paper also proposes `M = A`, `F = Φ − πA`, an
improvement on Davis et al. that avoids sinc⁻¹. Its phase is right but its amplitude is off
by up to 0.161. That approximation isn't needed here: the exact sinc⁻¹ is a lookup table, so it
costs about the same.

## CLI
```bash
python onn\processing\complex_encoding.py selftest
```
The selftest checks four things:
- `sinc⁻¹` is accurate to 1e-12.
- The analytic +1 coefficient equals `−a·e^{iφ}` for single values.
- A smooth random field survives SLM → 4f filter → field with overlap > 0.99.
- The `amp`/`phase` and `carrier` interfaces give the same pattern.

## Choosing the grating period
Simulated overlap |⟨target, recovered⟩| for a smooth random field:

| period (px) | 4 | 6 | 10 | 16 |
|---|---|---|---|---|
| narrow-band field | 0.978 | 0.989 | 0.999 | 0.9998 |
| 2× wider band | 0.971 | 0.989 | 0.999 | 0.9995 |
| 4× wider band | 0.982 | 0.993 | 0.983 | 0.745 |

- **Too short:** the sawtooth has only a few pixels per period, and pixel sampling costs about 1–3%.
- **Too long:** the +1 order sits close to the zero order. The iris (half the grating
  frequency) then cuts off the field's own bandwidth. Pick the period so the field's spectrum
  fits inside the gap between orders.
- About 8–10 px is a good default.

## Limitations
- This is scalar, thin-element theory. It ignores pixel crosstalk (fringing field) and assumes an
  exact 2π phase stroke.
- `first_order_field` uses an FFT with periodic boundaries. If the grating does not tile the
  frame, the edge leaks a few percent. That is a simulation artifact, not part of the encoding.
- Efficiency scales with `a²`. Weak amplitudes cost power, and that power goes to the zero order.
- **Open observation, not yet a conclusion.** One preliminary run on the work-in-progress setup
  (2026-12-13, factory 635 nm LUT, 633 nm beam, period ≈ 13 px) measured the +1 power relative to
  `a = 1` as 0.30 / 0.11 / 0.033 / 0.013 at `a` = 0.75 / 0.5 / 0.25 / 0. The ideal is
  0.56 / 0.25 / 0.063 / 0. The cause is open. The setup (alignment, stray orders, the measurement
  window) is as likely as the SLM's phase response; a non-linear LUT at 633 nm is one candidate.
  Repeat it once the optics settle, and with the custom 633 nm LUT, before trusting amplitudes
  quantitatively.
