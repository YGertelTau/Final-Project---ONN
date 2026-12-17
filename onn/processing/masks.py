"""
Phase masks: the data you design and send to an SLM, real or simulated.

A mask is a phase array in radians on a grid (any Field, usually `grid(SLM_SHAPE, pitch)`).
Periods are in grid pixels, so on the SLM grid they are SLM pixels:

    g = grid(SLM_SHAPE, SLM_PITCH_UM * 1e-3)
    slm.set_phase(blazed(g, period_px=16))      # elements.SLM, or the real MeadowlarkHDMI

Gratings run along x; depth is the fraction of the full modulation (2π for blazed, π for
binary and sinusoidal), so depth < 1 models an SLM that doesn't reach it.
More masks: complex_encoding.bolduc_phase (amplitude + phase), complex_encoding.grating_carrier.
"""

import numpy as np

from onn.processing.field import quadratic as lens_phase  # noqa: F401  (−π r²/(λf))
from onn.processing.field import vortex  # noqa: F401  (ℓ·atan2(y, x))


def _saw(g, period_px):
    """x / period wrapped to [0, 1): the sawtooth every grating is built from."""
    return np.mod(g.X / (period_px * g.dx_mm), 1.0)


def flat(g):
    return np.zeros(g.shape)


def blazed(g, period_px, depth=1.0):
    """Sawtooth 0 → 2π·depth: all light into the +1 order at 1/period when depth = 1."""
    return depth * 2 * np.pi * _saw(g, period_px)


def binary(g, period_px, depth=1.0):
    """0 / π·depth square wave: ±1 orders (and no 0th order at depth = 1)."""
    return depth * np.pi * (_saw(g, period_px) >= 0.5)


def sinusoidal(g, period_px, depth=1.0):
    """π·depth·sin(2πx/period): orders weighted by Bessel functions J_m(π·depth)."""
    return depth * np.pi * np.sin(2 * np.pi * _saw(g, period_px))


def _selftest():
    from onn.processing.field import from_amp_phase, grid
    g = grid((64, 128), 0.008)

    def orders(phi):  # power fraction per order along fy = 0 (the grating tiles the frame)
        P = np.abs(from_amp_phase(g, 1.0, phi).spectrum()[32]) ** 2
        return P / P.sum()

    P = orders(blazed(g, 16))
    assert P[64 + 8] > 0.999                     # +1 order at 128/16 = 8 bins
    P = orders(binary(g, 16))
    assert P[64] < 1e-12 and np.isclose(P[56] + P[72], 8 / np.pi ** 2, atol=0.02)
    from scipy.special import j0
    assert np.isclose(orders(sinusoidal(g, 16))[64], j0(np.pi) ** 2, atol=1e-3)
    assert np.allclose(flat(g), 0)
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
