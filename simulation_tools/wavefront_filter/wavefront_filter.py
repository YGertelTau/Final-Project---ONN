"""
Low-pass filter a complex wavefront, and simple wavefront generators to feed it.

The filter simulates a Fourier-plane iris (or soft Gaussian stop): it approximates
what a finite-aperture optical chain will pass through, given an input field at the
input plane. Spatial frequency is in cycles per pixel, so a cutoff of 0.1 keeps
features that oscillate no faster than once every 10 pixels.

Linking cutoff to physical aperture: at a 4f system with focal length f, pixel
pitch dx, wavelength λ, an iris of radius R in the Fourier plane passes
cycles/pixel <= R*dx / (λ*f).

Arrays are (rows, cols) = (y, x).
"""

import numpy as np


def phase_gradient(shape, kx_cyc_per_px, ky_cyc_per_px=0.0):
    """Linear phase ramp 2π(kx·x + ky·y) in radians on a (rows, cols) pixel grid.

    A plane wave tilted so its spectrum sits at (kx, ky) cycles per pixel from DC.
    """
    rows, cols = shape
    y, x = np.mgrid[0:rows, 0:cols]
    return 2 * np.pi * (kx_cyc_per_px * x + ky_cyc_per_px * y)


def gaussian_amp(shape, sigma_px, center=None):
    """Gaussian amplitude profile in [0, 1], peak 1 at center (default: middle)."""
    rows, cols = shape
    cy, cx = ((rows - 1) / 2, (cols - 1) / 2) if center is None else center
    y, x = np.mgrid[0:rows, 0:cols]
    return np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2 * sigma_px ** 2))


def make_field(amp, phase):
    """Compose complex field a·exp(iφ). Scalars broadcast."""
    return np.asarray(amp, dtype=float) * np.exp(1j * np.asarray(phase, dtype=float))


def lowpass_filter(field, cutoff_cyc_per_px, *, kind="circular"):
    """
    FFT low-pass of a complex wavefront. Iris of radius `cutoff_cyc_per_px`
    (in cycles/pixel) centred on DC in the Fourier plane.

    kind="circular" : hard iris (1 inside, 0 outside).
    kind="gaussian" : soft iris, exp(-ρ² / (2·cutoff²)); cutoff is the Gaussian σ.
    """
    field = np.asarray(field, dtype=complex)
    rows, cols = field.shape
    fy = np.fft.fftfreq(rows)[:, None]
    fx = np.fft.fftfreq(cols)[None, :]
    rho2 = fx * fx + fy * fy
    if kind == "circular":
        mask = rho2 <= cutoff_cyc_per_px ** 2
    elif kind == "gaussian":
        mask = np.exp(-rho2 / (2 * cutoff_cyc_per_px ** 2))
    else:
        raise ValueError(f"unknown kind {kind!r}; use 'circular' or 'gaussian'")
    return np.fft.ifft2(np.fft.fft2(field) * mask)


def _selftest():
    shape = (128, 128)

    # A tilt whose carrier frequency lies inside the iris must pass through unchanged
    # (up to numerical noise). Pick kx so the delta lands on an FFT bin exactly.
    kx = 4 / shape[1]  # 4 cycles across the frame -> bin 4
    tilt = make_field(1.0, phase_gradient(shape, kx))
    passed = lowpass_filter(tilt, cutoff_cyc_per_px=2 * kx, kind="circular")
    assert np.max(np.abs(passed - tilt)) < 1e-10, "tilt inside iris should pass"

    # Same tilt, iris below its carrier: must be attenuated to zero.
    blocked = lowpass_filter(tilt, cutoff_cyc_per_px=kx / 2, kind="circular")
    assert np.max(np.abs(blocked)) < 1e-10, "tilt outside iris should be rejected"

    # Soft Gaussian filter preserves a uniform DC field (mask[0,0] = 1).
    dc = make_field(np.ones(shape), np.zeros(shape))
    out = lowpass_filter(dc, cutoff_cyc_per_px=0.05, kind="gaussian")
    assert np.max(np.abs(out - dc)) < 1e-10, "gaussian filter must preserve DC"

    # Parseval: energy of filtered field <= energy of input (never grows).
    rng = np.random.default_rng(0)
    rand_field = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    e_in = np.sum(np.abs(rand_field) ** 2)
    e_out = np.sum(np.abs(lowpass_filter(rand_field, 0.1, kind="circular")) ** 2)
    assert e_out <= e_in + 1e-8, "filtering must not add energy"

    # Shape preservation.
    for kind in ("circular", "gaussian"):
        assert lowpass_filter(dc, 0.1, kind=kind).shape == shape

    print("selftest OK")


if __name__ == "__main__":
    _selftest()
