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
pattern once, so it works independently of which masks you combine. Every tool here uses
the same convention: 0 rad = gray 0, 2π = gray 1024 (wrapped); see
`meadowlark.phase_to_gray`.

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
import sys; sys.path.insert(0, "tools/slm_masks")
import numpy as np
from slm_masks import save_mask, SLM_SHAPE

yy, xx = np.indices(SLM_SHAPE)
save_mask("data_vortex_20261213", np.arctan2(yy - 600, xx - 960))   # charge-1 vortex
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

## Lab workflow

1. `beam_steer scan` (when the setup moved), then `beam_steer centre`. This writes
   `steer_centre_<date>.npy`.
2. Generate the data mask in a notebook and save it with `save_mask`.
3. `slm_masks steer_centre_<date> data_<what>_<date>`. Edit the mask, press `r`, look
   again.

## Self-test

`python slm_masks.py selftest` checks four things:

- A saved steering mask reproduces `blazed()` exactly (float32 round trip).
- Real masks add mod 2π.
- A complex mask is Bolduc-encoded on the steering carrier, and an ideal 4f filter
  recovers the field (overlap > 0.99).
- Bad shapes, two complex masks, a complex mask without a carrier, and amplitude > 1 are
  all rejected.
