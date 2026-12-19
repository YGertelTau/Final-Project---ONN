"""
Camera-based LUT calibration measurement: the hardware glue between
meadowlark.MeadowlarkSLM, zelux.ZeluxCamera and slm_lut.run_calibration
(manual §5 steps "Load Alignment" and 6: "read your detector").

One sweep records two orders from the same camera frames:
  +1 order  → Raw0.csv       (the manual's preferred order; fit with --order 1st)
   0 order  → Raw0_0th.csv   (independent cross-check; fit with --order 0th)

Steps of measure_sweep():
  1. locate_orders: show a flat SLM and stripe gratings, find the 0th order (brightest
     spot on the flat frame) and the +1 order (light the grating creates, away from
     the 0th order; checked against the beam_steer calibration when there is one).
  2. camera ROI around both orders (faster frames).
  3. set_exposure: coarse sweep to find each order's brightest pattern, then an
     exposure that keeps both below half of full scale. Saturation at the minimum
     exposure → "add an ND filter".
  4. drift reference, full sweep (slm_lut.run_calibration), drift check.
  5. CSVs with a metadata header, alignment.json.

Use through the CLI:  python slm_lut.py align | measure | validate LUT
"""

import json
import os
import time

import numpy as np

from onn.hardware.beam_steer import SteeringCalibration, STEERING_CAL, _frame as _show
from onn.hardware.meadowlark import MeadowlarkSLM
from onn.hardware.slm_lut import calibration_pattern, run_calibration, write_raw_csv
from onn.paths import SCRATCH
from onn.processing.spots import blobs, spot_signal, peak_in_windows, SaturationError

OUT_ROOT = str(SCRATCH / "slm_lut")

DEFAULTS = dict(stripe_px=4, vertical=True, gray_ref=1023, gray_step=1, settle_ms=40,
                n_avg=1, wavelength_nm=633, exposure_us=40, min_exposure_us=40,
                max_exposure_us=200_000, target=0.5, use_roi=True, steering=STEERING_CAL,
                coarse_step=32, max_drift_pct=5.0)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _slm_shape(slm):
    return tuple(getattr(slm, "shape", None) or (slm.height, slm.width))


def _pattern(slm, gray_var, cfg):
    return calibration_pattern(int(gray_var), cfg["gray_ref"], _slm_shape(slm),
                               cfg["stripe_px"], cfg["vertical"])


def _set_exposure(cam, us, cfg):
    """Set the exposure within limits; returns the value actually set."""
    us = float(np.clip(us, cfg["min_exposure_us"], cfg["max_exposure_us"]))
    try:
        cam.exposure_us = us
    except ValueError:                       # outside the camera's own range: keep old
        pass
    return float(cam.exposure_us)


def _half_from_area(area_red_sites):
    """Spot window half-size from a blob's area (red sites, each 2×2 full px)."""
    r_full = np.sqrt(4.0 * area_red_sites / np.pi)
    return int(np.clip(np.ceil(2 * r_full) + 2, 6, 40))


def _say(verbose, *msg):
    if verbose:
        print(*msg, flush=True)


# ---------------------------------------------------------------------------
# 1. locate the orders ("Load Alignment")
# ---------------------------------------------------------------------------

def locate_orders(slm, cam, cfg, verbose=True):
    """
    Find the 0th order and the +1 order of the stripe grating on the full sensor.

    Returns dict: p0, p1 (x, y full-sensor px), half (spot window), gray_bright (the
    coarse variable gray with the most +1 light under the current LUT), predicted /
    offset_px (from the beam_steer calibration, if any), saturated (bool).
    """
    _say(verbose, "locating the 0th and +1 orders ...")
    cam.roi = None
    settle = max(cfg["settle_ms"], 40) / 1000
    flat_pat = _pattern(slm, cfg["gray_ref"], cfg)          # uniform: ref everywhere

    # exposure for the flat frame: 0th order between ~20 % and 90 % of full scale
    for _ in range(12):
        flat = _show(slm, cam, flat_pat, settle)
        peak = float(flat.max())
        if peak >= cam.max_count - 1 and cam.exposure_us > cfg["min_exposure_us"]:
            _set_exposure(cam, cam.exposure_us / 4, cfg)
        elif peak < 0.2 * cam.max_count and cam.exposure_us < cfg["max_exposure_us"]:
            _set_exposure(cam, cam.exposure_us * min(8.0, 0.5 * cam.max_count / max(peak, 1)), cfg)
        else:
            break
    zero = [b for b in blobs(flat, cam.bayer_phase, max_count=cam.max_count) if not b["edge"]]
    if not zero:
        raise RuntimeError("no light on the camera with a flat SLM: is the laser on and "
                           "the 0th order on the sensor?")
    b0 = zero[0]
    p0 = np.array([b0["x"], b0["y"]])

    # where the +1 order should be, from the steering calibration (displacement A·f)
    f = np.array([1.0 / (2 * cfg["stripe_px"]), 0.0])
    if not cfg["vertical"]:
        f = f[::-1]
    predicted = None
    if cfg.get("steering") and os.path.exists(cfg["steering"]):
        A = SteeringCalibration.load(cfg["steering"]).A
        predicted = [p0 + A @ f, p0 - A @ f]                # ±1, either may be on sensor

    best = None
    for g in range(cfg["gray_ref"] - 128, -1, -128):
        img = _show(slm, cam, _pattern(slm, g, cfg), settle)
        for b in blobs(img, cam.bayer_phase, ref=flat, max_count=cam.max_count):
            p = np.array([b["x"], b["y"]])
            if np.hypot(*(p - p0)) < 100:                  # the 0th order itself
                continue
            if predicted is not None and min(np.hypot(*(p - q)) for q in predicted) > 80:
                continue                                    # not a ±1 order
            if best is None or b["sum"] > best[0]["sum"]:
                best = (b, g)
    if best is None:
        where = "" if predicted is None else \
            " near " + " or ".join(f"({q[0]:.0f}, {q[1]:.0f})" for q in predicted)
        raise RuntimeError(f"no 1st order found{where}: is it on the sensor? "
                           "(--horizontal uses horizontal stripes, the orders then move in y)")
    b1, g_bright = best
    if b1["edge"]:
        raise RuntimeError(f"the 1st order at ({b1['x']:.0f}, {b1['y']:.0f}) touches the "
                           "sensor edge: move the camera or use --horizontal")
    p1 = np.array([b1["x"], b1["y"]])
    out = dict(p0=p0.tolist(), p1=p1.tolist(), gray_bright=int(g_bright),
               half=max(_half_from_area(b0["area"]), _half_from_area(b1["area"])),
               saturated=bool(b0["saturated"] or b1["saturated"]),
               exposure_us=float(cam.exposure_us), predicted=None, offset_px=None)
    if predicted is not None:
        q = min(predicted, key=lambda q: np.hypot(*(p1 - q)))
        out["predicted"], out["offset_px"] = q.tolist(), float(np.hypot(*(p1 - q)))
    _say(verbose, f"0th order at ({p0[0]:.1f}, {p0[1]:.1f}), +1 order at "
                  f"({p1[0]:.1f}, {p1[1]:.1f}), window half {out['half']} px")
    if out["offset_px"] is not None:
        _say(verbose, f"  steering calibration predicted ({out['predicted'][0]:.0f}, "
                      f"{out['predicted'][1]:.0f}): {out['offset_px']:.0f} px off")
        if out["offset_px"] > 30:
            print("  warning: > 30 px from the steering calibration's prediction; check "
                  "that this is the 1st order (or rerun beam_steer scan)", flush=True)
    return out


# ---------------------------------------------------------------------------
# 2./3. ROI and exposure
# ---------------------------------------------------------------------------

def set_roi(cam, loc, verbose=True):
    """ROI around both orders (with room for the background ring); returns its origin."""
    m = 2 * loc["half"] + 6
    xs = [loc["p0"][0], loc["p1"][0]]
    ys = [loc["p0"][1], loc["p1"][1]]
    cam.roi = None
    H, W = cam.shape                            # full sensor
    x0, y0 = int(max(0, min(xs) - m)) & ~1, int(max(0, min(ys) - m)) & ~1
    x1, y1 = int(min(W - 1, max(xs) + m)), int(min(H - 1, max(ys) + m))
    try:
        cam.roi = (x0, y0, x1, y1)
        r = cam.roi
        _say(verbose, f"camera ROI ({r[0]}, {r[1]}) - ({r[2]}, {r[3]})")
        return int(r[0]), int(r[1])
    except Exception as e:                      # keep full frames if the ROI is refused
        print(f"  warning: ROI not set ({e}); using full frames", flush=True)
        cam.roi = None
        return 0, 0


def _local(loc, origin):
    return ([loc["p0"][0] - origin[0], loc["p0"][1] - origin[1]],
            [loc["p1"][0] - origin[0], loc["p1"][1] - origin[1]])


def set_exposure(slm, cam, loc, origin, cfg, verbose=True):
    """
    Coarse sweep (gray step cfg['coarse_step']) to find the patterns where each order is
    brightest, then the exposure that puts the brighter of the two at cfg['target'] of
    full scale.  Adds gray_bright_1st / gray_bright_0th to loc; returns the exposure.
    """
    _say(verbose, "finding the exposure (coarse sweep) ...")
    settle = cfg["settle_ms"] / 1000
    q0, q1 = _local(loc, origin)
    h = loc["half"]
    grays = list(range(cfg["gray_ref"], -1, -cfg["coarse_step"]))
    full = cam.max_count
    for _ in range(8):
        frames = [_show(slm, cam, _pattern(slm, g, cfg), settle) for g in grays]
        p0s = [peak_in_windows(im, [q0], h, cam.bayer_phase) for im in frames]
        p1s = [peak_in_windows(im, [q1], h, cam.bayer_phase) for im in frames]
        top = max(max(p0s), max(p1s))
        if top < full - 1:
            break
        if cam.exposure_us <= cfg["min_exposure_us"] + 1e-6:
            raise RuntimeError(
                f"the spots saturate at the minimum exposure ({cfg['min_exposure_us']:g} µs): "
                "add an ND filter in front of the camera (OD ≈ 2–3)")
        _set_exposure(cam, cam.exposure_us / 4, cfg)
    else:
        raise RuntimeError("could not find an unsaturated exposure")
    dark = float(np.percentile(frames[0], 5))
    i0, i1 = int(np.argmax(p0s)), int(np.argmax(p1s))
    loc["gray_bright_0th"], loc["gray_bright_1st"] = grays[i0], grays[i1]
    for _ in range(4):
        new = cam.exposure_us * (cfg["target"] * full - dark) / max(top - dark, 1.0)
        exp = _set_exposure(cam, new, cfg)
        f0 = _show(slm, cam, _pattern(slm, grays[i0], cfg), settle)
        f1 = _show(slm, cam, _pattern(slm, grays[i1], cfg), settle)
        top = max(peak_in_windows(f0, [q0], h, cam.bayer_phase),
                  peak_in_windows(f1, [q1], h, cam.bayer_phase))
        if top < 0.8 * full and abs(top - dark - cfg["target"] * (full - dark)) < 0.15 * full:
            break
        if top >= full - 1 and exp <= cfg["min_exposure_us"] + 1e-6:
            raise RuntimeError("the spots saturate at the minimum exposure: add an ND filter")
    _say(verbose, f"exposure {cam.exposure_us:.1f} µs: brightest pixel {top:.0f} / {full} "
                  f"(0th order brightest at gray {grays[i0]}, +1 at gray {grays[i1]})")
    if top - dark < 0.1 * full:
        print("  warning: weak signal (brightest pixel < 10 % of full scale)", flush=True)
    return cam.exposure_us


# ---------------------------------------------------------------------------
# 4. the sweep
# ---------------------------------------------------------------------------

class TwoOrderMeter:
    """measure_fn for run_calibration: returns the +1-order signal and keeps the
    0th-order signal from the same frame in self.zeroth."""

    def __init__(self, cam, q0, q1, half, n_avg=1):
        self.cam, self.q0, self.q1, self.half, self.n_avg = cam, q0, q1, half, n_avg
        self.zeroth = []

    def both(self):
        img = self.cam.snap(self.n_avg)
        kw = dict(half=self.half, bayer_phase=self.cam.bayer_phase,
                  max_count=self.cam.max_count, on_saturation="raise")
        return (spot_signal(img, *self.q0, **kw), spot_signal(img, *self.q1, **kw))

    def __call__(self):
        s0, s1 = self.both()
        self.zeroth.append(s0)
        return s1


def measure_sweep(slm, cam, cfg=None, out_dir=None, require_linear_lut=True, verbose=True):
    """
    Locate, expose, sweep and save.  Call with the LUT to measure under already loaded
    (slm.linear_lut() for a calibration, slm.using_lut(new) for a validation).

    Returns dict: dg, I1, I0 (arrays), loc, header, paths.
    """
    cfg = {**DEFAULTS, **(cfg or {})}
    t_start = time.time()
    out_dir = out_dir or os.path.join(OUT_ROOT, time.strftime("%Y%m%d-%H%M%S"))
    os.makedirs(out_dir, exist_ok=True)
    try:
        loc = locate_orders(slm, cam, cfg, verbose)
        origin = set_roi(cam, loc, verbose) if cfg["use_roi"] else (0, 0)
        set_exposure(slm, cam, loc, origin, cfg, verbose)
        q0, q1 = _local(loc, origin)
        meter = TwoOrderMeter(cam, q0, q1, loc["half"], cfg["n_avg"])
        settle = cfg["settle_ms"] / 1000

        def reference():                     # 0th order at ΔG = 0, +1 at its brightest
            slm.write_pattern(_pattern(slm, cfg["gray_ref"], cfg))
            time.sleep(settle)
            s0 = meter.both()[0]
            slm.write_pattern(_pattern(slm, loc["gray_bright_1st"], cfg))
            time.sleep(settle)
            return s0, meter.both()[1]

        ref_before = reference()
        n = len(range(0, cfg["gray_ref"] + 1, cfg["gray_step"]))
        _say(verbose, f"sweeping {n} patterns (settle {cfg['settle_ms']} ms) ...")
        t0 = time.time()
        try:
            dg, I1 = run_calibration(slm, meter, gray_ref=cfg["gray_ref"],
                                     gray_step=cfg["gray_step"], shape=_slm_shape(slm),
                                     stripe_px=cfg["stripe_px"], vertical=cfg["vertical"],
                                     settle_ms=cfg["settle_ms"], n_avg=1,
                                     require_linear_lut=require_linear_lut, verbose=verbose)
        except SaturationError as e:
            raise RuntimeError(f"{e} during the sweep: the coarse search missed the "
                               "brightest pattern; rerun with a lower --target") from e
        sweep_s = time.time() - t0
        try:
            ref_after = reference()
        except (SaturationError, TimeoutError) as e:   # the sweep itself is good: keep it
            print(f"  warning: drift check failed ({e}); saving the sweep without it", flush=True)
            ref_after = (float("nan"), float("nan"))
        drift = [100 * (a / b - 1) if b else float("nan") for a, b in zip(ref_after, ref_before)]
        I0 = np.array(meter.zeroth)
    finally:
        try:
            cam.roi = None
        except Exception:
            pass

    worst = max(abs(d) for d in drift)
    _say(verbose, f"sweep took {sweep_s:.0f} s; power drift: 0th {drift[0]:+.1f} %, "
                  f"+1 {drift[1]:+.1f} %")
    if worst > cfg["max_drift_pct"]:
        print(f"  warning: drift {worst:.1f} % > {cfg['max_drift_pct']:g} %: laser or "
              "alignment not stable; let the laser warm up and measure again", flush=True)

    lut = slm.lut_name() if hasattr(slm, "lut_name") else None
    header = {
        "date": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t_start)),
        "lut": lut,
        "wavelength_nm": cfg["wavelength_nm"],
        "gray_ref": cfg["gray_ref"], "gray_step": cfg["gray_step"],
        "stripe_px": cfg["stripe_px"], "vertical": cfg["vertical"],
        "settle_ms": cfg["settle_ms"], "n_avg": cfg["n_avg"],
        "exposure_us": float(cam.exposure_us),
        "p0": [round(v, 1) for v in loc["p0"]], "p1": [round(v, 1) for v in loc["p1"]],
        "window_half_px": loc["half"], "roi_origin": list(origin),
        "drift_pct_0th": round(drift[0], 2), "drift_pct_1st": round(drift[1], 2),
        "sweep_s": round(sweep_s, 1),
    }
    if hasattr(slm, "temperature"):
        header["temperature_C"] = slm.temperature()
    if getattr(cam, "dropped_frames", 0):
        header["dropped_frames"] = cam.dropped_frames
    paths = dict(csv_1st=os.path.join(out_dir, "Raw0.csv"),
                 csv_0th=os.path.join(out_dir, "Raw0_0th.csv"),
                 alignment=os.path.join(out_dir, "alignment.json"))
    write_raw_csv(paths["csv_1st"], dg, I1, {**header, "order": "+1"})
    write_raw_csv(paths["csv_0th"], dg, I0, {**header, "order": "0"})
    with open(paths["alignment"], "w") as f:
        json.dump({**loc, "roi_origin": list(origin), "exposure_us": float(cam.exposure_us),
                   "date": header["date"], "lut": lut}, f, indent=2)
    _say(verbose, f"saved {paths['csv_1st']}\n      {paths['csv_0th']}")
    return dict(dg=dg, I1=I1, I0=I0, loc=loc, header=header, paths=paths, out_dir=out_dir)


# ---------------------------------------------------------------------------
# plots (no display needed)
# ---------------------------------------------------------------------------

def plot_sweep(dg, I1, I0, path, title, fits=None):
    """Raw curves of both orders (normalised), with the fitted landmarks if given."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 4))
    for I, lab in ((I1, "+1 order"), (I0, "0th order")):
        I = np.asarray(I, float)
        ax.plot(dg, (I - I.min()) / max(np.ptp(I), 1e-12), lw=0.8, label=lab)
    for name, (dpi, d2pi) in (fits or {}).items():
        ax.axvline(dpi, ls="--", lw=0.7, color="C0" if name == "1st" else "C1")
        ax.axvline(d2pi, ls=":", lw=0.7, color="C0" if name == "1st" else "C1",
                   label=f"{name}: π at {dpi:.0f}, 2π at {d2pi:.0f}")
    ax.set_xlabel("ΔG = gray_ref − gray_var")
    ax.set_ylabel("normalised signal")
    ax.set_title(title)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_validation(results, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for (order, r), col in zip(results.items(), ("C0", "C1")):
        axes[0].plot(r["dg"], r["phase"] / np.pi, color=col, lw=0.9,
                     label=f"{order}: rms {r['rms_rad']:.3f} rad, π at {r['dg_at_pi']:.0f}")
        axes[1].plot(r["dg"], r["error"], color=col, lw=0.8, label=order)
    first = next(iter(results.values()))
    axes[0].plot(first["dg"], first["expected"] / np.pi, "k--", lw=0.8, label="ideal")
    axes[0].set_ylabel("ΔΨ / π")
    axes[1].set_ylabel("phase error (rad)")
    for ax in axes:
        ax.set_xlabel("ΔG")
        ax.legend(fontsize=8)
    axes[0].set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
# simulation for the self-test
# ---------------------------------------------------------------------------

def _ideal_lut():
    """The exact linearising LUT for slm_lut's synthetic LC (stands in for 'factory')."""
    from onn.hardware.slm_lut import _lc_phase
    V = np.linspace(0, 4092, 40001)
    rel = _lc_phase(V) - _lc_phase(4092.0)               # decreasing in V
    target = 2 * np.pi * (1 - np.arange(1024) / 1023)
    return np.round(np.interp(target, rel[::-1], V[::-1])).astype(int)


class _FakeLutSLM:
    """Fake SLM with LUT state: lut_name/load_lut/using_lut/linear_lut/write_pattern."""

    FACTORY, LINEAR = "fake_factory.lut", "fake_linearVoltage.lut"

    def __init__(self, shape=(8, 64)):
        self.shape = shape
        self.pattern = np.full(shape, 1023, np.uint16)
        self.load_lut(self.FACTORY)

    def lut_name(self):
        return self._name

    def temperature(self):
        return 27.5

    def load_lut(self, path):
        from onn.hardware.slm_lut import read_lut
        base = os.path.basename(path)
        if base == self.FACTORY:
            self.volts = _ideal_lut()
        elif "linear" in base.lower():
            self.volts = 4 * np.arange(1024)
        else:
            self.volts = read_lut(path)[1]
        self._name = path

    using_lut = MeadowlarkSLM.using_lut      # the real context manager, on the fake's load_lut

    def linear_lut(self):
        return self.using_lut(self.LINEAR)

    def write_pattern(self, p):
        self.pattern = p


def _fake_optics(slm, stripe_px=4, p0=(90.0, 120.0), d=(150.0, 4.0), sigma=3.0,
                 flux=20.0, leak=0.04, stray=(300.0, 30.0)):
    """Scene: 0th order at p0, ±1 at p0 ± d (−1 off the left edge), fixed stray spot.
    The LC phase difference between the stripes follows slm_lut's synthetic LC under
    the SLM's current LUT.  flux: counts/µs at the 0th-order peak with a flat SLM."""
    from onn.hardware.slm_lut import _lc_phase

    def scene(shape):
        pat = slm.pattern
        ref = int(pat[0, 0])
        var = int(pat[0, stripe_px]) if pat[0, stripe_px] != ref else int(pat[stripe_px, 0])
        dpsi = _lc_phase(slm.volts[var]) - _lc_phase(slm.volts[ref])
        w0 = leak + (1 - leak) * np.cos(dpsi / 2) ** 2
        w1 = (1 - leak) * (4 / np.pi ** 2) * np.sin(dpsi / 2) ** 2
        spots = [(p0, w0), ((p0[0] + d[0], p0[1] + d[1]), w1),
                 ((p0[0] - d[0], p0[1] - d[1]), w1), (stray, 0.05)]
        yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
        out = np.zeros(shape)
        for (x, y), w in spots:
            out += flux * w * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sigma ** 2))
        return out
    return scene


def _selftest():
    import tempfile
    from onn.sim_table.bench import FakeCamera
    from onn.hardware.slm_lut import (fit_lut, read_raw_csv, write_lut, validate_linearity,
                         _lut_phase_error)

    cfg = dict(settle_ms=0, min_exposure_us=1, exposure_us=1000, steering=None)
    with tempfile.TemporaryDirectory() as td:
        slm = _FakeLutSLM()
        cam = FakeCamera(_fake_optics(slm), shape=(240, 320), exposure_us=1000)

        # calibration sweep under the linear LUT; factory LUT restored afterwards
        with slm.linear_lut():
            res = measure_sweep(slm, cam, cfg, out_dir=os.path.join(td, "cal"), verbose=False)
        assert slm.lut_name() == _FakeLutSLM.FACTORY
        loc = res["loc"]
        assert np.hypot(loc["p0"][0] - 90, loc["p0"][1] - 120) < 1.5, loc
        assert np.hypot(loc["p1"][0] - 240, loc["p1"][1] - 124) < 1.5, loc
        assert cam.roi == (0, 0, 319, 239), "ROI must be reset after the sweep"
        assert res["header"]["lut"] == _FakeLutSLM.LINEAR
        assert 1 <= res["header"]["exposure_us"] < 1000
        assert abs(res["header"]["drift_pct_1st"]) < 2

        # a camera that drops out in the final drift check: the sweep is still saved
        class _DropoutCam(FakeCamera):
            n, fail_after = 0, None
            def snap(self, n_avg=1):
                self.n += 1
                if self.fail_after is not None and self.n > self.fail_after:
                    raise TimeoutError("frame timed out")
                return super().snap(n_avg)
        count = _DropoutCam(_fake_optics(slm), shape=(240, 320), exposure_us=1000)
        with slm.linear_lut():
            measure_sweep(slm, count, cfg, out_dir=os.path.join(td, "count"), verbose=False)
        drop = _DropoutCam(_fake_optics(slm), shape=(240, 320), exposure_us=1000)
        drop.fail_after = count.n - 2                   # the last reference takes 2 frames
        with slm.linear_lut():
            kept = measure_sweep(slm, drop, cfg, out_dir=os.path.join(td, "drop"), verbose=False)
        assert np.array_equal(read_raw_csv(kept["paths"]["csv_1st"])[1], kept["I1"])
        assert np.isnan(kept["header"]["drift_pct_1st"])

        # both orders give the same LUT; it linearises the LC
        fits = {}
        for order, key in (("1st", "csv_1st"), ("0th", "csv_0th")):
            fits[order] = fit_lut(*read_raw_csv(res["paths"][key]), order=order)
            err = _lut_phase_error(fits[order]["voltages"])
            assert np.sqrt(np.mean(err ** 2)) < 0.05, (order, np.sqrt(np.mean(err ** 2)))
        for k in ("dg_at_pi", "dg_at_2pi"):
            assert abs(fits["1st"][k] - fits["0th"][k]) < 8, (k, fits["1st"][k], fits["0th"][k])
        luts = {o: f["voltages"] for o, f in fits.items()}

        # validation under the new LUT passes; under the linear LUT it fails
        lut_path = os.path.join(td, "new.lut")
        write_lut(luts["1st"], lut_path)
        with slm.using_lut(lut_path):
            v = measure_sweep(slm, cam, cfg, out_dir=os.path.join(td, "val"),
                              require_linear_lut=False, verbose=False)
        r = validate_linearity(v["dg"], v["I1"], "1st")
        assert r["passed"] and r["rms_rad"] < 0.08, (r["rms_rad"], r["dg_at_pi"])
        assert validate_linearity(v["dg"], v["I0"], "0th")["passed"]
        with slm.linear_lut():
            v = measure_sweep(slm, cam, cfg, out_dir=os.path.join(td, "val2"),
                              require_linear_lut=False, verbose=False)
        try:
            assert not validate_linearity(v["dg"], v["I1"], "1st")["passed"]
        except ValueError:
            pass

        # +1 order 20 px from the right edge: the ROI stays on the sensor, both orders found
        class _StrictRoiCam(FakeCamera):         # like the real SDK: off-sensor ROI = error
            @FakeCamera.roi.setter
            def roi(self, roi):
                if roi is not None and (roi[2] >= self._shape[1] or roi[3] >= self._shape[0]):
                    raise ValueError(f"ROI {roi} outside the sensor")
                FakeCamera.roi.fset(self, roi)
        edge = _StrictRoiCam(_fake_optics(slm, p0=(150.0, 120.0), d=(150.0, 4.0)),
                             shape=(240, 320), exposure_us=1000)
        loc = locate_orders(slm, edge, {**DEFAULTS, **cfg}, verbose=False)
        origin = set_roi(edge, loc, verbose=False)
        x0, y0, x1, y1 = edge.roi
        assert x1 <= 319 and y1 <= 239 and (x0, y0) == origin and x1 - x0 < 319, edge.roi

        # the steering calibration's prediction is used to pick the +1 order
        cal = SteeringCalibration(A=[[1200.0, 0.0], [32.0, 1200.0]], c=[0, 0])
        cal.save(os.path.join(td, "steer.json"))
        loc = locate_orders(slm, cam, {**DEFAULTS, **cfg, "steering":
                                       os.path.join(td, "steer.json")}, verbose=False)
        assert loc["offset_px"] < 2, loc

        # too much light at the minimum exposure → ND filter message
        bright = FakeCamera(_fake_optics(slm, flux=5000.0), shape=(240, 320), exposure_us=40)
        try:
            with slm.linear_lut():
                measure_sweep(slm, bright, {**cfg, "min_exposure_us": 40},
                              out_dir=os.path.join(td, "nd"), verbose=False)
            assert False, "should ask for an ND filter"
        except RuntimeError as e:
            assert "ND filter" in str(e), e

        # no light → clear error
        dark = FakeCamera(lambda s: np.zeros(s), shape=(240, 320), exposure_us=1000)
        try:
            locate_orders(slm, dark, {**DEFAULTS, **cfg}, verbose=False)
            assert False
        except RuntimeError as e:
            assert "laser" in str(e)
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
