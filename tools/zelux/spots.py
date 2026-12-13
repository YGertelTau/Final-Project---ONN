"""
Spot measurement on camera frames: the background-subtracted signal in a window around
a spot (what slm_lut/measure.py records during a LUT sweep), with a saturation guard.
Spot finding lives in beam_steer.blobs.

Work on raw Bayer frames from zelux.ZeluxCamera (or zelux.FakeCamera).  By default only
the red sites are used (color='R'), which is right for a red laser.
"""

import numpy as np

from zelux import bayer_mask, red_plane


class SaturationError(RuntimeError):
    pass


def _window(img, x, y, half, bayer_phase, color):
    H, W = img.shape
    x0, x1 = max(0, int(x) - half), min(W, int(x) + half + 1)
    y0, y1 = max(0, int(y) - half), min(H, int(y) + half + 1)
    win = img[y0:y1, x0:x1]
    if color is None or bayer_phase is None:
        mask = np.ones(win.shape, bool)
    else:
        mask = bayer_mask(img.shape, color, bayer_phase)[y0:y1, x0:x1]
    return win, mask, (x0, y0)


def _ring(img, x, y, half, bayer_phase, color):
    """Pixels of the chosen colour in a square ring between 1.5·half and 2·half from the
    spot, clear of the spot's tail (keep other spots further than 2·half away)."""
    inner = int(round(1.5 * half))
    outer, omask, (ox, oy) = _window(img, x, y, 2 * half, bayer_phase, color)
    yy, xx = np.mgrid[0:outer.shape[0], 0:outer.shape[1]]
    inside = (np.abs(xx + ox - int(x)) <= inner) & (np.abs(yy + oy - int(y)) <= inner)
    return outer[omask & ~inside].astype(float)


def spot_signal(img, x, y, half=10, bayer_phase=0, color="R", max_count=1023,
                on_saturation="raise"):
    """
    Sum of the chosen colour's pixels in the window around (x, y), minus the local
    background (median of a ring 1.5–2× half from the spot, per pixel).

    on_saturation: 'raise' (SaturationError), 'warn' or 'ignore'.  A saturated pixel
    makes the sum non-linear, which would corrupt a LUT calibration.  The Zelux reads
    at most max_count − 1 (1022 for 10 bit, seen 2026-12-10), so that counts as saturated.
    """
    win, mask, _ = _window(img, x, y, half, bayer_phase, color)
    vals = win[mask].astype(float)
    if on_saturation != "ignore" and vals.max() >= max_count - 1:
        msg = f"saturated pixel in spot window at ({x}, {y}); lower the exposure"
        if on_saturation == "raise":
            raise SaturationError(msg)
        import warnings
        warnings.warn(msg)
    bg = np.median(_ring(img, x, y, half, bayer_phase, color))
    return float((vals - bg).sum())


def peak_in_windows(img, spots, half=10, bayer_phase=0, color="R"):
    """Highest raw pixel value of the chosen colour inside any of the spot windows."""
    peak = 0
    for x, y, *_ in spots:
        win, mask, _ = _window(img, x, y, half, bayer_phase, color)
        peak = max(peak, int(win[mask].max()))
    return peak


# ---------------------------------------------------------------------------
# Self-test (no hardware)
# ---------------------------------------------------------------------------

def _gauss_scene(spots, sigma=4.0):
    def scene(shape):
        yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
        out = np.zeros(shape)
        for x, y, a in spots:
            out += a * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma ** 2))
        return out
    return scene


def _selftest():
    from zelux import FakeCamera

    # bayer masks partition the sensor, red plane picks (0,0) for BAYER_RED
    for ph in range(4):
        m = [bayer_mask((6, 8), c, ph) for c in "RGB"]
        assert np.array_equal(m[0].astype(int) + m[1] + m[2], np.ones((6, 8), int))
        assert m[0].sum() == 12 and m[1].sum() == 24
    a = np.arange(16).reshape(4, 4)
    assert np.array_equal(red_plane(a, 0), a[0::2, 0::2])
    assert np.array_equal(red_plane(a, 1), a[1::2, 1::2])

    # three orders: 0th bright in the middle, ±1st weaker
    truth = [(400, 300, 0.20), (500, 300, 0.08), (300, 300, 0.07)]
    cam = FakeCamera(_gauss_scene(truth), shape=(600, 800), exposure_us=1000)

    # spot_signal is linear in exposure (background removed) while unsaturated
    cam.exposure_us = 200
    s1 = spot_signal(cam.snap(4), 500, 300)
    cam.exposure_us = 400
    s2 = spot_signal(cam.snap(4), 500, 300)
    assert abs(s2 / s1 - 2) < 0.05, (s1, s2)

    # saturation is detected, also at 1022: the real camera's ceiling, which the
    # simulated one shares
    cam.exposure_us = 20000
    img = cam.snap()
    assert img.max() == 1022
    try:
        spot_signal(img, 400, 300)
        assert False, "should raise"
    except SaturationError:
        pass
    frame = np.full((40, 40), 5, np.uint16)
    frame[20, 20] = 1022
    try:
        spot_signal(frame, 20, 20, half=5)
        assert False, "1022 must count as saturated"
    except SaturationError:
        pass
    frame[20, 20] = 1021
    spot_signal(frame, 20, 20, half=5)

    # peak_in_windows sees the brightest red pixel in the given windows only
    cam.exposure_us = 1000
    img = cam.snap()
    assert peak_in_windows(img, [(500, 300)]) < peak_in_windows(img, [(400, 300)])

    print("selftest OK")


if __name__ == "__main__":
    _selftest()
