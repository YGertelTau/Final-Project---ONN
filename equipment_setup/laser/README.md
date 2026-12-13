# Lasers

The lab's light sources. **In use: HRS015B.**

> The manuals here are Thorlabs and NKT Photonics material, copied for reference. **Keep this
> repository private.**

## HRS015B: stabilized HeNe (in use)

From the manual's specifications ([`HRS015B/HRS015B manual.pdf`](HRS015B/HRS015B%20manual.pdf), p. 18):

| | |
|---|---|
| Model | Thorlabs HRS015B, frequency/intensity-stabilized HeNe |
| Wavelength | 632.992 nm |
| Power | >1.2 mW stabilized (1.2–2.7 mW unstabilized) |
| Polarization | Linear, >1000:1 |
| Mode | TEM00, >99% |
| Beam diameter | 0.65 ± 0.05 mm |
| Divergence | 1.4 ± 0.2 mrad |
| Noise (30 Hz–10 MHz) | <1% rms |
| Intensity stability (intensity mode) | <0.1% over 1 min, <0.3% over 8 h |
| Warm-up | <15 min to lock (typ.). Full spec after 30–40 min |

Notes for the setup:

- **In the lab:** the laser sits off the ONN table and is shared with another setup, so only
  part of its power reaches us.
- **Back reflections destabilize the lock.** No surface may send light straight back into the
  laser: tilt optics slightly, or add an isolator.
- **Polarization:** already linear, so no polarizer is needed. Turn it horizontal for the SLM with
  a λ/2 or by rotating the head.
- **Beam size:** 0.65 mm is too small for the design (~3 mm at the SLM), so a beam expander is
  needed.
- Use **intensity-stabilized mode** for measurements: the output power then stays constant.

## SuperK: supercontinuum (not in use)

NKT Photonics SuperK COMPACT source with the SuperK VARIA tunable filter. Product guides in
[`SuperK/`](SuperK).
