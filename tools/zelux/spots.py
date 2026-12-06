"""
Spot tools for camera-based measurements: find diffraction-order spots, measure the
intensity in a window around a spot (a drop-in measure_fn for slm_lut.run_calibration),
and pick an exposure that stays unsaturated.

Work on raw Bayer frames from zelux.ZeluxCamera (or zelux.FakeCamera).  By default only
the red sites are used (color='R'), which is right for a red laser.
"""

import numpy as np
from scipy import ndimage

from zelux import bayer_mask, red_plane


class SaturationError(RuntimeError):
    pass


def find_spots(img, n=3, bayer_phase=0, color="R", min_separation_px=20, smooth_px=2,
               threshold=0.05):
    """
    Locate the n brightest spots.  Returns a list of (x, y, peak) in full-sensor pixel
    coordinates, brightest first.

    The search runs on the colour plane (half resolution for 'R'), lightly smoothed;
    peaks closer than min_separation_px (full-res) to a brighter one are dropped, as are
    peaks below threshold × (brightest − background).
    """
    plane = red_plane(img, bayer_phase).astype(float) if color == "R" else img.astype(float)
    scale = 2 if color == "R" else 1
    if bayer_phase is None:
        scale = 1
    r0, c0 = (0, 0)
    if color == "R" and bayer_phase is not None:
        from zelux import _RED_SITE
        r0, c0 = _RED_SITE[int(bayer_phase)]
    s = ndimage.gaussian_filter(plane, smooth_px / scale) if smooth_px else plane
    bg = np.median(s)
    sep = max(1, int(round(min_separation_px / scale)))
    local_max = (s == ndimage.maximum_filter(s, size=2 * sep + 1))
    cand = np.argwhere(local_max & (s > bg + threshold * (s.max() - bg)))
    cand = sorted(cand, key=lambda rc: -s[rc[0], rc[1]])
    spots = []
    for r, c in cand:
        x, y = c * scale + c0, r * scale + r0
        if all((x - sx) ** 2 + (y - sy) ** 2 >= min_separation_px ** 2 for sx, sy, _ in spots):
            spots.append((int(x), int(y), float(plane[r, c])))
        if len(spots) == n:
            break
    return spots


def centroid(img, x, y, half=10, bayer_phase=0, color="R"):
    """Background-subtracted centroid (x, y) of the spot in a (2·half+1)² window."""
    win, mask, (x0, y0) = _window(img, x, y, half, bayer_phase, color)
    v = np.where(mask, win.astype(float), np.nan)
    v = np.clip(v - np.nanmedian(_ring(img, x, y, half, bayer_phase, color)), 0, None)
    v = np.nan_to_num(v)
    tot = v.sum()
    if tot <= 0:
        return float(x), float(y)
    yy, xx = np.mgrid[0:win.shape[0], 0:win.shape[1]]
    return float(x0 + (v * xx).sum() / tot), float(y0 + (v * yy).sum() / tot)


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
    makes the sum non-linear, which would corrupt a LUT calibration.
    """
    win, mask, _ = _window(img, x, y, half, bayer_phase, color)
    vals = win[mask].astype(float)
    if on_saturation != "ignore" and vals.max() >= max_count:
        msg = f"saturated pixel in spot window at ({x}, {y}); lower the exposure"
        if on_saturation == "raise":
            raise SaturationError(msg)
        import warnings
        warnings.warn(msg)
    bg = np.median(_ring(img, x, y, half, bayer_phase, color))
    return float((vals - bg).sum())


def spot_meter(cam, x, y, half=10, color="R", n_avg=1, on_saturation="raise"):
    """
    measure_fn for slm_lut.run_calibration: () -> background-subtracted spot signal.

        meter = spot_meter(cam, x1, y1)
        run_calibration(slm, meter, ...)
    """
    def measure():
        img = cam.snap(n_avg)
        return spot_signal(img, x, y, half, cam.bayer_phase, color, cam.max_count,
                           on_saturation)
    return measure


def peak_in_windows(img, spots, half=10, bayer_phase=0, color="R"):
    """Highest raw pixel value of the chosen colour inside any of the spot windows."""
    peak = 0
    for x, y, *_ in spots:
        win, mask, _ = _window(img, x, y, half, bayer_phase, color)
        peak = max(peak, int(win[mask].max()))
    return peak


def auto_exposure(cam, spots=None, half=10, target=0.6, color="R", max_iter=8,
                  min_us=40, max_us=1_000_000):
    """
    Set cam.exposure_us so the brightest pixel (inside the spot windows, or anywhere if
    spots is None) is about target × full scale.  Returns the exposure set.

    For a calibration sweep, call it on the pattern where the measured order is
    brightest, and keep target ≤ 0.6 for margin.
    """
    full = cam.max_count
    for _ in range(max_iter):
        img = cam.snap()
        if spots is None:
            plane = red_plane(img, cam.bayer_phase) if color == "R" else img
            peak = int(plane.max())
        else:
            peak = peak_in_windows(img, spots, half, cam.bayer_phase, color)
        dark = float(np.percentile(img, 5))
        signal = max(peak - dark, 1.0)
        if peak >= full:            # saturated: we don't know how much, cut hard
            new = cam.exposure_us / 4
        else:
            new = cam.exposure_us * (target * full - dark) / signal
        new = float(np.clip(new, min_us, max_us))
        if abs(new - cam.exposure_us) / cam.exposure_us < 0.05 and peak < full:
            break
        cam.exposure_us = new
    return cam.exposure_us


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
    img = cam.snap()
    spots = find_spots(img, n=3, bayer_phase=0)
    assert len(spots) == 3, spots
    for (tx, ty, _), (sx, sy, _) in zip(truth, spots):
        assert abs(tx - sx) <= 2 and abs(ty - sy) <= 2, (truth, spots)
    cx, cy = centroid(img, *spots[0][:2])
    assert abs(cx - 400) < 0.5 and abs(cy - 300) < 0.5, (cx, cy)

    # spot_signal is linear in exposure (background removed) while unsaturated
    cam.exposure_us = 200
    s1 = spot_signal(cam.snap(4), 500, 300)
    cam.exposure_us = 400
    s2 = spot_signal(cam.snap(4), 500, 300)
    assert abs(s2 / s1 - 2) < 0.05, (s1, s2)

    # saturation is detected
    cam.exposure_us = 20000
    try:
        spot_signal(cam.snap(), 400, 300)
        assert False, "should raise"
    except SaturationError:
        pass

    # auto exposure lands near the target and unsaturated
    cam.exposure_us = 20000
    auto_exposure(cam, spots=spots, target=0.6)
    peak = peak_in_windows(cam.snap(), spots)
    assert 0.5 * 1023 < peak < 0.7 * 1023, peak

    # spot_meter tracks a changing scene (simulated grating contrast)
    level = {"a": 0.0}
    def scene(shape):
        return _gauss_scene([(500, 300, 0.1 * level["a"])])(shape)
    cam2 = FakeCamera(scene, shape=(600, 800), exposure_us=1000)
    meter = spot_meter(cam2, 500, 300)
    vals = []
    for a in (0.0, 0.5, 1.0):
        level["a"] = a
        vals.append(meter())
    assert abs(vals[0]) < 0.02 * vals[2] and abs(vals[1] / vals[2] - 0.5) < 0.05, vals

    print("selftest OK")


if __name__ == "__main__":
    _selftest()
