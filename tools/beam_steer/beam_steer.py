"""
Steer the SLM's first diffraction order onto a camera target with a blazed grating.

A blazed grating (linear phase ramp, fx/fy cycles per SLM pixel) tilts the reflected
beam by θ ≈ λ·f / pitch.  On the camera the steered spot moves linearly with the grating
frequency, so a 2×2 affine model

    p = A · (fx, fy) + c          p = spot position on the camera (x, y), pixels

maps gratings to spots.  `scan` measures A and c; `centre` uses them to put the spot
on a target and then corrects with damped feedback.

The 0th order (unmodulated light) and the other orders (−1, ±2 …) never follow the
grating the same way, so the steered order is found as:
  - scan:   light that appears relative to a flat-SLM reference frame (difference image)
  - centre: the blob nearest the position the model predicts

Arrays are (rows, cols) = (y, x).  SLM gray levels are 10-bit (0–1023 ↔ 0–2π through
the LUT).  Camera coordinates are full-sensor pixels.
"""

import json
import os
import sys
import time

import numpy as np
from scipy import ndimage

_HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(_HERE, "..", "zelux") not in sys.path:
    sys.path.insert(0, os.path.join(_HERE, "..", "zelux"))
from zelux import _RED_SITE, red_plane  # noqa: E402  (the camera SDK loads only on open)

SLM_SHAPE = (1200, 1920)
# default calibration file; slm_lut/measure.py reads the same one
STEERING_CAL = os.path.normpath(os.path.join(_HERE, "..", "..", "scratch", "beam_steer",
                                             "steering_calibration.json"))


# ---------------------------------------------------------------------------
# Patterns
# ---------------------------------------------------------------------------

def blazed(fx, fy, shape=SLM_SHAPE):
    """2-D blazed grating, fx/fy in cycles per SLM pixel (signed), as 10-bit gray."""
    yy, xx = np.indices(shape, sparse=True)
    frac = np.mod(fx * xx + fy * yy, 1.0)
    return np.minimum((frac * 1024).astype(np.uint16), 1023)


def grating_frequency(gray):
    """Inverse of blazed(): the (fx, fy) of a linear-ramp pattern (exact for blazed())."""
    z = np.exp(2j * np.pi * np.asarray(gray, dtype=float) / 1024)
    fx = np.angle(np.mean(z[:, 1:] * np.conj(z[:, :-1]))) / (2 * np.pi)
    fy = np.angle(np.mean(z[1:, :] * np.conj(z[:-1, :]))) / (2 * np.pi)
    return fx, fy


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
# Calibration
# ---------------------------------------------------------------------------

class SteeringCalibration:
    """p = A·f + c, with A (2×2, camera px per cycle/SLM px) and c (camera px)."""

    def __init__(self, A, c, meta=None, points=None):
        self.A = np.asarray(A, dtype=float)
        self.c = np.asarray(c, dtype=float)
        self.meta = dict(meta or {})
        self.points = points or []

    def predict(self, f):
        return self.A @ np.asarray(f, dtype=float) + self.c

    def grating_for(self, p):
        return np.linalg.solve(self.A, np.asarray(p, dtype=float) - self.c)

    @property
    def px_per_cycle(self):
        """Mean scale (camera px per cycle/SLM px) and axis rotation (deg)."""
        sx, sy = np.linalg.norm(self.A[:, 0]), np.linalg.norm(self.A[:, 1])
        rot = np.degrees(np.arctan2(self.A[1, 0], self.A[0, 0]))
        rot = (rot + 90) % 180 - 90          # rotation of the axis lines, sign of x aside
        return (sx + sy) / 2, rot

    @property
    def mirrored(self):
        """True if the camera sees the SLM mirrored (det A < 0)."""
        return bool(np.linalg.det(self.A) < 0)

    @classmethod
    def fit(cls, fs, ps, meta=None, reject=3.0):
        """
        Least-squares affine fit with iterated outlier rejection: points further than
        reject × the median residual (at least 1 px) are dropped, and dropped points
        that fit again are readmitted, until the set is stable.  The returned A, c are
        fitted on exactly the points marked used.
        """
        F = np.asarray(fs, dtype=float)
        P = np.asarray(ps, dtype=float)
        if len(F) < 3:
            raise ValueError(f"need >= 3 detected points to fit, got {len(F)}. "
                             "Is the laser on and the beam on the sensor?")
        Xall = np.column_stack([F, np.ones(len(F))])

        def solve(k):
            s, *_ = np.linalg.lstsq(Xall[k], P[k], rcond=None)
            return s, np.hypot(*(Xall @ s - P).T)

        keep = np.ones(len(F), bool)
        sol, res = solve(keep)
        for _ in range(20):
            new = res <= reject * max(np.median(res[keep]), 1.0)
            if new.sum() < 3 or np.array_equal(new, keep):
                break
            keep = new
            sol, res = solve(keep)
        A, c = sol[:2].T, sol[2]
        if abs(np.linalg.det(A)) < 1e-6 * np.abs(A).max() ** 2:
            raise ValueError("points don't span both directions (scan both fx and fy)")
        meta = dict(meta or {})
        meta.update(rms_px=float(np.sqrt(np.mean(res[keep] ** 2))),
                    n_points=int(keep.sum()), n_rejected=int((~keep).sum()))
        pts = [dict(fx=float(f[0]), fy=float(f[1]), x=float(p[0]), y=float(p[1]), used=bool(k))
               for f, p, k in zip(F, P, keep)]
        return cls(A, c, meta, pts)

    def save(self, path):
        with open(path, "w") as fh:
            json.dump(dict(A=self.A.tolist(), c=self.c.tolist(), meta=self.meta,
                           points=self.points), fh, indent=1)

    @classmethod
    def load(cls, path):
        with open(path) as fh:
            d = json.load(fh)
        return cls(d["A"], d["c"], d.get("meta"), d.get("points"))


# ---------------------------------------------------------------------------
# Measurement routines (any slm with write_pattern, any camera with snap)
# ---------------------------------------------------------------------------

def _frame(slm, cam, pattern, settle_s):
    slm.write_pattern(pattern)
    time.sleep(settle_s)
    return cam.snap()


def _line_predict(ray, t):
    """Extrapolate a ray of (t, x, y) points, linear in t, to t."""
    T = np.array([r[0] for r in ray])
    P = np.array([(r[1], r[2]) for r in ray])
    X = np.column_stack([T, np.ones(len(T))])
    sol, *_ = np.linalg.lstsq(X, P, rcond=None)
    return sol[0] * t + sol[1], sol[0]          # prediction, velocity (px per unit t)


def scan(slm, cam, periods=(64, 48, 32, 24, 16, 12, 10, 8, 6), settle_s=0.15,
         min_shift_px=60, track_tol=0.15, min_sum_frac=0.2, verbose=True):
    """
    Show blazed gratings along ±x and ±y, follow the light each one creates relative
    to a flat SLM, and fit the steering calibration.

    Each direction ("ray") runs from weak to strong gratings.  The spot moves linearly
    with the grating frequency, so after the first points each new spot must lie near
    the extrapolated position (within track_tol × its distance from the 0th order, at
    least 30 px); when it isn't found, the spot has left the sensor and that ray stops.
    Without this, the scan would pick up the −1 order (on the other side) once the +1
    order is gone.

    If the two rays of one axis move the same way, one of them followed the −1 order
    from the start (its +1 order was off the sensor already).  The dimmer one is that
    ray (a blazed grating puts more light into +1); its points are kept with f negated,
    since the −1 order of f sits where the +1 order of −f would.

    Spots touching the sensor edge and spots closer than min_shift_px to the 0th order
    (overlapping it, so their centroid is biased) are not used.
    Returns (SteeringCalibration, log).  The flat-SLM 0th order is recorded in
    meta['zero_order'] (may be clipped by the sensor edge).
    """
    shape = getattr(slm, "shape", SLM_SHAPE)
    flat = _frame(slm, cam, np.zeros(shape, np.uint16), settle_s)
    zb = blobs(flat, cam.bayer_phase, max_count=cam.max_count)
    zero = np.array([zb[0]["x"], zb[0]["y"]]) if zb else None
    if verbose:
        print(f"flat SLM: 0th order {'not on the sensor' if zero is None else f'at ({zero[0]:.0f}, {zero[1]:.0f})'}")
    log, rays = [], {}
    for axis in ("x", "y"):
        for sign in (+1, -1):
            ray = []                      # (t, x, y, sum)
            for P in sorted(periods, reverse=True):
                t = 1.0 / P
                f = (sign * t, 0.0) if axis == "x" else (0.0, sign * t)
                img = _frame(slm, cam, blazed(*f, shape=shape), settle_s)
                cands = [b for b in blobs(img, cam.bayer_phase, ref=flat, max_count=cam.max_count)
                         if not b["edge"]]
                pred = None
                if len(ray) >= 2:
                    pred, _ = _line_predict(ray, t)
                elif len(ray) == 1 and zero is not None:
                    pred = zero + (np.array(ray[0][1:3]) - zero) * t / ray[0][0]
                if pred is None:
                    b = cands[0] if cands else None          # brightest new light
                else:
                    ref_pt = zero if zero is not None else np.array(ray[0][1:3])
                    tol = max(30.0, track_tol * np.hypot(*(pred - ref_pt)))
                    b = nearest_blob(cands, pred, tol)
                # a spot sliding off the sensor leaves a faint fragment whose centroid
                # is biased: treat it as gone
                faint = bool(b is not None and len(ray) > 0 and
                             b["sum"] < min_sum_frac * np.median([r[3] for r in ray]))
                shift_ok = b is not None and not faint and (
                    zero is None or np.hypot(b["x"] - zero[0], b["y"] - zero[1]) >= min_shift_px)
                if shift_ok:
                    ray.append((t, b["x"], b["y"], b["sum"]))
                log.append(dict(fx=f[0], fy=f[1], blob=b, predicted=None if pred is None else pred.tolist(),
                                used=bool(shift_ok)))
                ends = (b is None and pred is not None) or faint
                if verbose:
                    where = "-" if b is None else f"({b['x']:7.1f}, {b['y']:7.1f}) sum {b['sum']:9.0f} sat {b['saturated']}"
                    note = ("  (spot left the sensor: ray ends)" if ends else
                            "  (too close to 0th order)" if not shift_ok and b is not None else "")
                    print(f"  f = ({f[0]:+.4f}, {f[1]:+.4f}): {where}{note}")
                if ends:
                    break
            rays[(axis, sign)] = ray

    # the two rays of an axis must move in opposite directions
    flips = []
    for axis in ("x", "y"):
        rp, rm = rays[(axis, +1)], rays[(axis, -1)]
        if len(rp) >= 2 and len(rm) >= 2:
            vp, vm = _line_predict(rp, 0)[1], _line_predict(rm, 0)[1]
            if np.dot(vp, vm) > 0:
                dim = (axis, +1) if np.median([r[3] for r in rp]) < np.median([r[3] for r in rm]) else (axis, -1)
                flips.append(dim)
                if verbose:
                    print(f"note: the {dim[0]}{'+' if dim[1] > 0 else '-'} ray followed the -1 order; "
                          "its points are used with f negated")
        elif len(rp) + len(rm) > 0 and verbose:
            print(f"warning: only one direction of the {axis} axis was seen; its sign can't be "
                  "cross-checked (move the 0th order away from the sensor edge)")
    fs, ps = [], []
    for (axis, sign), ray in rays.items():
        s = -sign if (axis, sign) in flips else sign
        for t, x, y, _ in ray:
            fs.append((s * t, 0.0) if axis == "x" else (0.0, s * t))
            ps.append((x, y))

    meta = dict(date=time.strftime("%Y-%m-%d %H:%M:%S"),
                zero_order=None if zero is None else zero.tolist(),
                flipped_rays=[f"{a}{'+' if s > 0 else '-'}" for a, s in flips],
                camera=cam.info() if hasattr(cam, "info") else None,
                slm_lut=slm.lut_name() if hasattr(slm, "lut_name") else None)
    cal = SteeringCalibration.fit(fs, ps, meta)
    if verbose:
        s, rot = cal.px_per_cycle
        print(f"fit: {s:.0f} camera px per cycle/SLM px, axes rotated {rot:+.1f} deg"
              f"{', mirrored' if cal.mirrored else ''}, "
              f"rms {cal.meta['rms_px']:.1f} px over {cal.meta['n_points']} points "
              f"({cal.meta['n_rejected']} rejected)")
    return cal, log


def centre(slm, cam, cal, target=None, tol_px=1.0, gain=0.6, max_iter=10, settle_s=0.15,
           search_px=150, verbose=True):
    """
    Put the steered order on target (default: sensor centre) with damped feedback.

    gain < 1 damps the correction: the measured position of a saturated or clipped
    spot is biased, and full steps overshoot.  Returns (f, position, history); the
    final grating is left on the SLM.  Raises RuntimeError if the spot is not within
    tol_px after max_iter measurements.
    """
    shape = getattr(slm, "shape", SLM_SHAPE)
    if target is None:
        target = (cam.shape[1] / 2, cam.shape[0] / 2)
    target = np.asarray(target, dtype=float)
    f = cal.grating_for(target)
    hist = []
    p = None
    for it in range(max_iter):
        img = _frame(slm, cam, blazed(*f, shape=shape), settle_s)
        pred = cal.predict(f)
        b = nearest_blob(blobs(img, cam.bayer_phase, max_count=cam.max_count), pred, search_px)
        if b is None:
            raise RuntimeError(f"no spot within {search_px} px of the predicted {pred.round(1)}; "
                               "is the laser on? If the setup moved, rerun scan")
        p = np.array([b["x"], b["y"]])
        err = target - p
        hist.append(dict(fx=float(f[0]), fy=float(f[1]), x=float(p[0]), y=float(p[1]),
                         error_px=float(np.hypot(*err)), saturated=b["saturated"]))
        if verbose:
            print(f"  iter {it}: f = ({f[0]:+.5f}, {f[1]:+.5f}) -> ({p[0]:.1f}, {p[1]:.1f}), "
                  f"error {np.hypot(*err):.1f} px{', SATURATED' if b['saturated'] else ''}")
        if np.hypot(*err) <= tol_px:
            return f, p, hist
        f = f + gain * np.linalg.solve(cal.A, err)
    raise RuntimeError(f"not centred after {max_iter} steps: last error "
                       f"{hist[-1]['error_px']:.1f} px at ({p[0]:.1f}, {p[1]:.1f}); the spot may "
                       "be saturated, or the setup moved (rerun scan)")


# ---------------------------------------------------------------------------
# Self-test with a simulated SLM + camera
# ---------------------------------------------------------------------------

class _FakeSLM:
    shape = SLM_SHAPE

    def __init__(self):
        self.pattern = np.zeros(self.shape, np.uint16)

    def write_pattern(self, p):
        self.pattern = p


def _fake_optics(slm, A, c, sigma=6.0, flux=12.0, stray=(1300.0, 900.0), w_minus=0.3):
    """Camera scene: 0th order at c, +1 order at A·f + c, −1 order (w_minus; ~0.3 in
    the lab on 2026-12-10) and a weak +2 order, plus a fixed stray spot.
    Flux in counts/µs at the peak."""
    def scene(shape):
        fx, fy = grating_frequency(slm.pattern)
        f = np.array([fx, fy])
        on = np.hypot(fx, fy) > 1e-6
        spots = [(c, 1.0 if not on else 0.08)]
        if on:
            spots += [(A @ f + c, 0.85), (A @ -f + c, w_minus), (A @ (2 * f) + c, 0.02)]
        spots.append((np.array(stray), 0.5))
        yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
        out = np.zeros(shape)
        for (x, y), w in spots:
            if -50 < x < shape[1] + 50 and -50 < y < shape[0] + 50:
                out += flux * w * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma ** 2))
        return out
    return scene


def _selftest():
    import tempfile
    from zelux import FakeCamera

    # pattern round trip
    for f in [(0.1, -0.05), (-1 / 512, 0.0), (0.0, 1 / 6), (-0.10075, 0.0633)]:
        g = blazed(*f)
        assert g.dtype == np.uint16 and g.min() >= 0 and g.max() <= 1023
        est = grating_frequency(g)
        assert np.allclose(est, f, atol=1e-6), (f, est)

    # lab-like optics (rotated axes, strong −1 order), with the 0th order where it was
    # on 2026-12-10 (interior: +1 order leaves the sensor in some directions) and on
    # 2026-12-06 (corner: the −y ray only ever sees the −1 order; the +x ray sees its
    # +1 order once, just inside the edge, then ends)
    A_true = np.array([[-5270.0, -370.0], [-213.0, 5190.0]])
    for c_true, expect_flips in [((414.0, 294.0), set()), ((96.0, 30.0), {"y-"})]:
        c_true = np.array(c_true)
        slm = _FakeSLM()
        cam = FakeCamera(_fake_optics(slm, A_true, c_true), shape=(1080, 1440), exposure_us=40)
        cal, log = scan(slm, cam, settle_s=0, verbose=False)
        assert np.allclose(cal.A, A_true, rtol=0.02, atol=60), (c_true, cal.A)
        assert np.hypot(*(cal.c - c_true)) < 5, (c_true, cal.c)
        assert cal.meta["rms_px"] < 2, cal.meta
        assert set(cal.meta["flipped_rays"]) == expect_flips, cal.meta["flipped_rays"]
        # every used point is the +1 order (or, for a flipped ray, the −1 order), never
        # the stray spot or another order
        for e in log:
            if e["used"]:
                f = np.array([e["fx"], e["fy"]])
                ray = ("x" if f[0] else "y") + ("+" if f.sum() > 0 else "-")
                m = -1 if ray in cal.meta["flipped_rays"] else 1
                p = A_true @ (m * f) + c_true
                assert np.hypot(e["blob"]["x"] - p[0], e["blob"]["y"] - p[1]) < 3, (c_true, e)

    # centring converges to the target, also off-centre targets
    for target in [(720, 540), (400, 700)]:
        f, p, hist = centre(slm, cam, cal, target=target, tol_px=1.0, settle_s=0, verbose=False)
        assert np.hypot(*(p - np.array(target))) <= 1.0, (target, hist)
        assert len(hist) <= 6, hist

    # not converging is an error, not a silent result (calibration 5 % off: ~20 px miss)
    bad = SteeringCalibration(cal.A * 1.05, cal.c)
    try:
        centre(slm, cam, bad, target=(400, 700), max_iter=1, settle_s=0, verbose=False)
        assert False, "should raise when not centred"
    except RuntimeError as e:
        assert "not centred" in str(e)

    # save / load
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "cal.json")
        cal.save(path)
        cal2 = SteeringCalibration.load(path)
        assert np.allclose(cal2.A, cal.A) and np.allclose(cal2.c, cal.c)

    # fit refuses degenerate data (x only)
    try:
        SteeringCalibration.fit([(0.01, 0), (0.02, 0), (0.03, 0)], [(10, 0), (20, 0), (30, 0)])
        assert False, "should raise"
    except ValueError:
        pass

    print("selftest OK")


# ---------------------------------------------------------------------------
# CLI (real hardware)
# ---------------------------------------------------------------------------

def _hold(slm, hold_file):
    """Keep the current pattern on the SLM until Enter / Ctrl+C, or until hold_file exists."""
    if hold_file:
        if os.path.exists(hold_file):
            os.remove(hold_file)
        print(f"holding the pattern until {hold_file} exists ...", flush=True)
        while not os.path.exists(hold_file):
            time.sleep(0.5)
    else:
        try:
            input("holding the pattern; press Enter to release ...")
        except (EOFError, KeyboardInterrupt):
            pass


if __name__ == "__main__":
    import argparse

    here = _HERE
    p = argparse.ArgumentParser(description="Steer the SLM's 1st order onto the camera.")
    p.add_argument("mode", choices=["scan", "centre", "show", "selftest"])
    p.add_argument("--calib", default=STEERING_CAL,
                   help="calibration file written by scan, read by centre "
                        "(default scratch/beam_steer/steering_calibration.json)")
    p.add_argument("--target", type=float, nargs=2, metavar=("X", "Y"),
                   help="centre: camera target in px (default: sensor centre)")
    p.add_argument("--f", type=float, nargs=2, metavar=("FX", "FY"),
                   help="show: grating frequencies in cycles per SLM pixel")
    p.add_argument("--exposure", type=float, default=40, help="camera exposure, µs (default 40)")
    p.add_argument("--hold", action="store_true",
                   help="centre/show: keep the grating on the SLM until Enter")
    p.add_argument("--hold-file", help="… or until this file exists (for scripted use)")
    p.add_argument("--live-view", action="store_true",
                   help="scan/centre: show each camera frame in a separate window")
    p.add_argument("--lut", default="default",
                   help="LUT to load on the SLM (default: $ONN_SLM_LUT, else the factory LUT)")
    a = p.parse_args()

    if a.mode == "selftest":
        _selftest()
        raise SystemExit(0)

    sys.path.insert(0, os.path.join(here, "..", "slm_lut"))
    from meadowlark import MeadowlarkSLM

    if a.mode == "show":
        if a.f is None:
            p.error("show needs --f FX FY")
        with MeadowlarkSLM(lut=a.lut) as slm:
            slm.write_pattern(blazed(*a.f))
            print(f"showing blazed grating f = ({a.f[0]:+.5f}, {a.f[1]:+.5f})")
            _hold(slm, a.hold_file)
        raise SystemExit(0)

    from zelux import ZeluxCamera
    if a.mode == "centre" and not os.path.exists(a.calib):
        p.error(f"no calibration file {a.calib}; run scan first")
    with MeadowlarkSLM(lut=a.lut) as slm, ZeluxCamera(exposure_us=a.exposure, live_view=a.live_view) as cam:
        try:
            if a.mode == "scan":
                cal, _ = scan(slm, cam)
                if getattr(cam, "dropped_frames", 0):
                    print(f"note: {cam.dropped_frames} camera frame(s) timed out and were retried")
                os.makedirs(os.path.dirname(os.path.abspath(a.calib)), exist_ok=True)
                cal.save(a.calib)
                print(f"saved {a.calib}")
                raise SystemExit(0)
            cal = SteeringCalibration.load(a.calib)
            f, pos, hist = centre(slm, cam, cal, target=a.target)
        except (ValueError, RuntimeError) as e:
            print(f"error: {e}", file=sys.stderr)
            raise SystemExit(1)
        res = dict(fx=float(f[0]), fy=float(f[1]), position=pos.tolist(),
                   iterations=len(hist), date=time.strftime("%Y-%m-%d %H:%M:%S"))
        print(json.dumps(res))
        # the steering mask slm_masks loads; a same-day re-centre overwrites it (latest wins)
        sys.path.insert(0, os.path.join(here, "..", "slm_masks"))
        from slm_masks import gray_to_phase, save_mask
        where = "centre" if a.target is None else f"x{a.target[0]:g}y{a.target[1]:g}"
        path = save_mask(f"steer_{where}_{time.strftime('%Y%m%d')}", gray_to_phase(blazed(*f)))
        print(f"saved steering mask {path}")
        if a.hold or a.hold_file:
            cam.close()          # release the camera for other programs; only the SLM is held
            _hold(slm, a.hold_file)
