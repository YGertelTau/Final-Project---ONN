"""
Spot analysis on camera frames, the same code for real and simulated frames:
  - Bayer helpers: bayer_mask, red_plane (the Zelux CS165CU1 is a colour sensor)
  - blobs / nearest_blob: find bright spots (beam_steer, slm_lut_measure)
  - spot_signal / peak_in_windows: background-subtracted signal in a window around a spot
    (what slm_lut_measure records during a LUT sweep), with a saturation guard

Work on raw Bayer frames from onn.hardware.zelux.ZeluxCamera (or sim_table.bench.FakeCamera).  By default only
the red sites are used (color='R'), which is right for a red laser.
"""

import numpy as np
from scipy import ndimage

# FILTER_ARRAY_PHASE (tl_color_enums) → (row, col) of the RED site in each 2×2 cell
_RED_SITE = {0: (0, 0),   # BAYER_RED:          R G / G B
             1: (1, 1),   # BAYER_BLUE:         B G / G R
             2: (0, 1),   # GREEN_LEFT_OF_RED:  G R / B G
             3: (1, 0)}   # GREEN_LEFT_OF_BLUE: G B / R G


def bayer_mask(shape, color="R", phase=0):
    """Boolean mask of the sites of one colour ('R', 'G' or 'B') for a Bayer phase."""
    r0, c0 = _RED_SITE[int(phase)]
    rows = (np.arange(shape[0])[:, None] - r0) % 2
    cols = (np.arange(shape[1])[None, :] - c0) % 2
    if color == "R":
        return (rows == 0) & (cols == 0)
    if color == "B":
        return (rows == 1) & (cols == 1)
    if color == "G":
        return rows != cols
    raise ValueError("color must be 'R', 'G' or 'B'")


def red_plane(img, phase=0):
    """The red sites only, as a half-resolution image (pixel pitch 6.9 µm)."""
    r0, c0 = _RED_SITE[int(phase)]
    return img[r0::2, c0::2]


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
# Blob detection on raw Bayer frames
# ---------------------------------------------------------------------------

def _red(img, bayer_phase):
    """Red plane as float, the offset of its first site, and its pixel step."""
    if bayer_phase is None:
        return img.astype(float), (0, 0), 1
    return red_plane(img, bayer_phase).astype(float), _RED_SITE[int(bayer_phase)], 2


def blobs(img, bayer_phase=0, ref=None, min_signal=50, rel_threshold=0.3, max_count=1023):
    """
    Bright blobs on the red sites, brightest (by summed signal) first.

    ref : optional reference frame; then only light that increased relative to it is
          considered (difference image), which isolates the order a grating created.

    Each blob is a dict: x, y (signal-weighted centroid, full-sensor px), sum, peak,
    area (red sites), saturated (red sites at full scale), edge (touches the sensor
    border: the centroid of a clipped spot is biased).
    """
    r, (r0, c0), s = _red(img, bayer_phase)
    if ref is not None:
        v = r - _red(ref, bayer_phase)[0]
    else:
        v = r - np.median(r)
    if v.max() < min_signal:
        return []
    mask = v > max(min_signal, rel_threshold * v.max())
    lab, n = ndimage.label(mask)
    out = []
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        m = lab[sl] == i
        w = np.where(m, v[sl], 0.0)
        tot = w.sum()
        yy, xx = np.indices(w.shape)
        cy = (yy * w).sum() / tot + sl[0].start
        cx = (xx * w).sum() / tot + sl[1].start
        out.append(dict(x=float(s * cx + c0), y=float(s * cy + r0), sum=float(tot),
                        peak=float(r[sl][m].max()), area=int(m.sum()),
                        saturated=int((r[sl][m] >= max_count - 1).sum()),
                        edge=bool(sl[0].start == 0 or sl[1].start == 0 or
                                  sl[0].stop == r.shape[0] or sl[1].stop == r.shape[1])))
    return sorted(out, key=lambda b: -b["sum"])


def nearest_blob(found, p, max_dist=None):
    """The blob closest to p (x, y), or None if none is within max_dist."""
    if not found:
        return None
    d = [np.hypot(b["x"] - p[0], b["y"] - p[1]) for b in found]
    i = int(np.argmin(d))
    if max_dist is not None and d[i] > max_dist:
        return None
    return found[i]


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
    from onn.sim_table.bench import FakeCamera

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
