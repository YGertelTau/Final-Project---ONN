# slm_masks

## Purpose

Show several masks on the SLM **at the same time**: typically the steering grating that
[`beam_steer centre`](../beam_steer) found, plus a mask that encodes data onto the
wavefront. The SLM stays open at a prompt, so you can swap or regenerate masks without
the ~1 min LUT load each time.

## How superposition works

The SLM is phase-only. Two phase masks applied one after the other multiply the field:
`exp(iφ₁)·exp(iφ₂) = exp(i(φ₁+φ₂))`. So superposing masks means **adding their phases**,
wrapping mod 2π, and sending that one pattern. You never average or overlay gray images.
slmsuite (`set_phase`) and Meadowlark's ImageGen (`WFC` argument) do the same.

The **LUT** (gray → voltage) is a property of the SLM, not of a mask. It maps the summed
pattern once, so it works independently of which masks you combine.

## Convention: phases follow slmsuite

The repo doesn't convert phase to gray itself. [`MeadowlarkHDMI`](../slm_lut/meadowlark_slmsuite.py)
wraps our tested `MeadowlarkSLM` as a slmsuite `SLM`, and slmsuite's `set_phase` does the
wrap and the gray conversion. So any phase from `slmsuite.holography.toolbox` (blaze, lens,
Laguerre-Gauss, Zernike, holograms) displays correctly. The sign is one setting,
`MeadowlarkHDMI._gamma_sign`. It is slmsuite's default −1 (gray up = phase delay down) until the
lens test below confirms or flips it.

- `gray_to_phase(gray)` is the phase that `set_phase` shows as exactly those gray levels.
  `beam_steer` works in gray, and `centre` saves its grating this way.
- `mask_grid()` is the SLM's coordinate grid (8 µm, 633 nm) without hardware. Pass it as
  `grid` to toolbox functions in notebooks while the loader holds the SLM.

New patterns come from slmsuite's toolbox. Repo code covers only what slmsuite lacks: the
hardware adapter, the steering calibration and the Bolduc encoding.

**Exception: complex (amplitude) data.** A phase-only SLM shows amplitude through the
Bolduc encoding ([`complex_encoding`](../complex_encoding)), which needs a grating
*inside* the encoding: `Ψ = M·mod(F + carrier, 2π)`. The steering grating serves as that
carrier, and the field appears in the steered +1 order. Adding a grating on top of a
Bolduc pattern would be wrong, so the tool decides by the file's dtype:

| mask dtype | meaning | combined how |
|---|---|---|
| real (float) | phase, radians | added |
| complex | field, amplitude ≤ 1 | Bolduc-encoded, carrier = sum of the real masks |

At most one complex mask per load, and it needs at least one real mask (the carrier).
The amplitude is **not** rescaled (`normalize=False`), so the scale stays the same across
a sequence of inputs. Above 1 is an error.

## Masks and naming

Masks are full-frame `(1200, 1920)` `.npy` files in `scratch/slm_masks/` (gitignored,
since they depend on the setup). They're named `<kind>_<what>_<YYYYMMDD>.npy`:

- `steer_centre_20261213.npy`: written by `beam_steer centre`. A re-centre on the same day
  overwrites it.
- `data_vortex_20261213.npy`: your data masks.
- later possibly `lens_…`, `corr_…`

Make them from a notebook or script:

```python
import sys; sys.path.insert(0, "../tools/slm_masks")   # relative to the notebook
import numpy as np
from slmsuite.holography import toolbox
from slm_masks import save_mask, mask_grid

grid = mask_grid()
save_mask("data_vortex_20261213", toolbox.phase.laguerre_gaussian(grid, l=1))
save_mask("lens_f500mm_20261213", toolbox.phase.lens(grid, f=500e3 / grid.wav_um))  # f in units of λ

# a region: a vortex only in a 600 px window (x, w, y, h), zero elsewhere (MPLC regions);
# shift=True centres the pattern on the window instead of on the SLM
canvas = np.zeros(grid.shape)
toolbox.imprint(canvas, [100, 600, 300, 600], toolbox.phase.laguerre_gaussian, grid,
                shift=True, l=2)
save_mask("data_region1_20261213", canvas)
```

`save_mask` checks the shape and stores float32 radians (or complex64).

## CLI

```bash
python slm_masks.py steer_centre_20261213 data_vortex_20261213
python slm_masks.py steer_centre_20261213 data_vortex_20261213 --hold-file STOP   # scripted
python slm_masks.py selftest
```

Names are bare names in `scratch/slm_masks/` (`.npy` optional) or paths. All files are
checked *before* the SLM opens. Then the `masks>` prompt takes:

- `<names...>`: show a new set
- `r`: re-read the same files and show them again, after you regenerate a mask
- `q` (or Ctrl+C): quit, which releases the SLM

A bad file at the prompt prints an error and keeps the previous pattern. Each load prints
the masks, the LUT and the SLM temperature.

## Sign test (once, on the bench)

Show a converging lens with focal length equal to the SLM → camera distance (≈ 0.23 m, no
lens between). If the spot focuses, `_gamma_sign = -1` is right. If it blows up, set
`_gamma_sign = +1` in `meadowlark_slmsuite.py`. Saved steering masks stay valid because
`gray_to_phase` follows the setting, but re-save any other masks after flipping.

```python
import sys; sys.path[:0] = ["tools/slm_lut"]
from slmsuite.holography import toolbox
from meadowlark_slmsuite import MeadowlarkHDMI
with MeadowlarkHDMI() as slm:
    slm.set_phase(toolbox.phase.lens(slm, f=0.23e6 / slm.wav_um), settle=True)
    input("look at the camera, Enter to release")
```

## Lab workflow

1. `beam_steer scan` (when the setup moved), then `beam_steer centre`. This writes
   `steer_centre_<date>.npy`.
2. Generate the data mask in a notebook and save it with `save_mask`.
3. `slm_masks steer_centre_<date> data_<what>_<date>`. Edit the mask, press `r`, look
   again.

## Self-test

`python slm_masks.py selftest` checks four things:

- A saved steering mask reproduces `blazed()` exactly (float32 round trip through slmsuite's `set_phase`).
- A slmsuite blaze shows as the expected gray ramp, which checks the sign convention in the code.
- Real masks add mod 2π.
- A complex mask is Bolduc-encoded on the steering carrier, and an ideal 4f filter
  recovers the field (overlap > 0.99).
- Bad shapes, two complex masks, a complex mask without a carrier, and amplitude > 1 are
  all rejected.
