"""
Phase masks: the data you design and send to an SLM, real or simulated.

A mask is a phase array in radians on a grid (any Field, usually `grid(SLM_SHAPE, pitch)`).
Periods are in grid pixels, so on the SLM grid they are SLM pixels:

    g = grid(SLM_SHAPE, SLM_PITCH_UM * 1e-3)
    slm.set_phase(blazed(g, period_px=16))      # elements.SLM, or the real MeadowlarkHDMI

Gratings run along x; depth is the fraction of the full modulation (2π for blazed, π for
binary and sinusoidal), so depth < 1 models an SLM that doesn't reach it.
More masks: complex_encoding.bolduc_phase (amplitude + phase), complex_encoding.grating_carrier.
from_image(g, path, width_mm): the amplitude transmittance of a physical mask (an object).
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


def zones(g, radii_mm):
    """Concentric rings of phase 0, π, 0, π, ... from the centre out, flipping at each radius in
    radii_mm: a binary annular (e.g. super-oscillatory) pupil filter. It has no outer edge; the
    aperture stop sets that."""
    r2 = g.X ** 2 + g.Y ** 2
    return np.pi * (sum(r2 > r ** 2 for r in radii_mm) % 2)


def from_image(g, path, width_mm):
    """
    Amplitude transmittance of a physical mask from a picture of it: white = 1 (open),
    black = 0, gray between. The picture (png/jpg/bmp, or a 2-D .npy array in 0..1) is
    scaled so it is width_mm wide, centred on g, upright (its top row at +y), and opaque
    around it. Pixels are interpolated linearly, so g may be finer or coarser than the
    picture. As a part: Mask(from_image, path=..., width_mm=...). Dark-holes-on-white picture: use 1 - from_image(...) inside the picture's area.
    """
    from scipy.ndimage import map_coordinates
    if str(path).endswith(".npy"):
        img = np.load(path).astype(float)
    else:
        from PIL import Image
        img = np.asarray(Image.open(path).convert("L"), float) / 255
    rows, cols = img.shape
    px = width_mm / cols
    c = g.X / px + cols / 2 - 0.5
    r = rows / 2 - 0.5 - g.Y / px
    inside = (r >= -0.5) & (r <= rows - 0.5) & (c >= -0.5) & (c <= cols - 0.5)
    return map_coordinates(img, [r, c], order=1, mode="nearest") * inside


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

    # zones on a disk of radius 1: on the axis of the far field the 0 rings add their area and
    # the π rings subtract it, U(0) = π·(2r1² − 2r2² + 2r3² − 1)
    from onn.processing.field import disk
    gz = grid((512, 512), 0.004)
    U0 = from_amp_phase(gz, disk(gz, 1.0), zones(gz, [0.3, 0.6, 0.85])).spectrum()[256, 256]
    assert np.isclose(U0, np.pi * (2 * 0.3 ** 2 - 2 * 0.6 ** 2 + 2 * 0.85 ** 2 - 1), atol=0.005)

    # from_image: a 20×40 picture, open in its top-left quarter, 0.64 mm wide → that quarter
    # is at x < 0, y > 0 and covers 0.32 × 0.16 mm
    import tempfile, os
    from PIL import Image
    pic = np.zeros((20, 40), np.uint8)
    pic[:10, :20] = 255
    with tempfile.TemporaryDirectory() as d:
        Image.fromarray(pic).save(os.path.join(d, "m.png"))
        g_obj = grid((256, 256), 0.004)
        t = from_image(g_obj, os.path.join(d, "m.png"), 0.64)
    assert np.isclose(t.sum() * 0.004 ** 2, 0.32 * 0.16, rtol=0.05)
    assert t[(g_obj.X < -0.01) & (g_obj.X > -0.31) & (g_obj.Y > 0.01) & (g_obj.Y < 0.15)].min() > 0.99
    assert t[(g_obj.X > 0.01) | (g_obj.Y < -0.01)].max() < 1e-12
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
