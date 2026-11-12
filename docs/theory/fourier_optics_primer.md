# Fourier Optics Primer — Geometric Mapping vs. Numerical FT

This note captures when the closed-form `x = f · tan(θ)` mapping used by
[`tools/fourier_spatial`](../../tools/fourier_spatial) is enough, and when
you need to actually compute a Fourier transform of the input field.

## The closed-form result is Fourier optics

A thin lens performs an optical Fourier transform of the field at its front
focal plane. A plane wave of tilt `θ` corresponds to a transverse spatial
frequency

```
f_x = sin(θ) / λ
```

and the lens maps that spatial frequency to the back-focal-plane position

```
x = λ · f · f_x  =  f · sin(θ)  ≈  f · tan(θ)   (thin-lens model)
                              ≈  f · θ         (paraxial)
```

So `f · tan(θ)` is **not** a geometric shortcut competing with Fourier
optics — it *is* the Fourier-optics result for a pure plane wave, obtained
by stationary phase / delta-function spectrum. For two tilted plane waves
the closed form is exact (within the thin-lens / paraxial model) and a
numerical FFT would reproduce the same peak positions at much higher cost.

## When a numerical FT earns its keep

A numerical FT of the pupil field is needed when a delta-function model
hides the physics you care about:

- **Finite aperture → finite spot size.** Each focal "point" is actually a
  PSF (Airy / sinc) of width ~`λ · f / D`. Resolvability of close spots
  needs this PSF, which comes from FT of the aperture.
- **Non-uniform input fields** (Gaussian beams, apodization, SLM pixel
  structure, truncation): the Fourier plane shows the beam's spectrum,
  not just a point.
- **Aberrations, defocus, non-ideal lenses**: phase errors across the
  pupil that shift and blur the spot.
- **Near-field / non-paraxial regimes**, or large angles where
  `sin θ ≠ tan θ ≠ θ` meaningfully diverge.

## Rule of thumb for this project

- "Where do the diffraction orders / tilted plane waves land?" →
  closed-form `f · tan(Δθ)` (see `fourier_spatial`).
- "Are two spots separated by more than their width?" / "What's the
  intensity pattern on the detector?" → numerical FT of the actual
  pupil / SLM field.
