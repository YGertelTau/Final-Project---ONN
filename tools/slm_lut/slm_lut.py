"""
Custom LUT creation for the Meadowlark 1920×1200 10-bit HDMI SLM.
Implements the diffractive calibration method from user manual §5 (pp. 38–44).

Workflow
--------
1.  Load the linear voltage LUT on the SLM (19x12_10bit_linearVoltage.lut) so that
    gray level n drives the LC with raw voltage 4n, exposing the raw LC response.
    (meadowlark.MeadowlarkSLM.linear_lut() does this and restores the factory LUT.)
2.  Display binary stripe gratings: reference stripes fixed at gray_ref (1023),
    variable stripes stepping gray_ref → 0.  After each pattern wait for the frame
    to be shown and the LC to settle, then record the detector reading.
    Use run_calibration() for this step, passing any detector as a callable.
3.  Save the measurements as Raw0.csv (delta_gray, intensity) plus a metadata header.
4.  Fit the phase curve:   dg, phase = phase_from_intensity(delta_gray, intensities, order)
5.  Build the LUT:         voltages = build_lut(dg, phase)
6.  Write it:              write_lut(voltages, path)

The binary grating diffracts into orders 0, ±1, ±2 …  Place a single detector at
either the 1st-order spot or the 0th-order (straight-through beam).  The 1st order
sits at x₁ = f·tan(asin(λ/d)) ≈ f·λ/d in the lens focal plane, with grating period
d = 2·stripe_px·pitch (e.g. stripe_px = 4, pitch = 8 µm → d = 64 µm → x₁ ≈ 1.0 mm at
f = 100 mm, λ = 633 nm).  The two orders give complementary intensity curves:
  1st order: I ∝ sin²(ΔΨ/2)   null at 0, peak at ΔΨ = π, null again at 2π
  0th order: I ∝ cos²(ΔΨ/2)   peak at 0, null at ΔΨ = π, peak again at 2π
The full 1023 → 0 sweep of this SLM spans well over 2π (the factory LUT only uses
drive voltages 2569–4091), so the data shows several cycles.  Only the first full
cycle (up to the 2π landmark) is used.

Arrays are (rows, cols) = (y, x).  Gray levels are 10-bit (0–1023).
Drive voltages are 12-bit (0–4095), related to the linear-LUT gray by V = 4·gray.
"""

import time
import warnings
import numpy as np
from scipy.signal import find_peaks, savgol_filter

TWO_PI = 2 * np.pi


# ---------------------------------------------------------------------------
# Pattern generation
# ---------------------------------------------------------------------------

def calibration_pattern(gray_var, gray_ref=1023, shape=(1200, 1920), stripe_px=4,
                        vertical=True):
    """
    One frame of the calibration grating: stripes alternating between gray_ref and
    gray_var, each stripe_px pixels wide (grating period = 2·stripe_px).

    vertical=True  → vertical stripes (gray varies along columns, orders spread in x).
    vertical=False → horizontal stripes (gray varies along rows, orders spread in y).

    Returns a uint16 array of shape (rows, cols), stripe 0 = reference.
    """
    if not (0 <= gray_var <= 1023):
        raise ValueError(f"gray_var {gray_var} out of range [0, 1023]")
    if not (0 <= gray_ref <= 1023):
        raise ValueError(f"gray_ref {gray_ref} out of range [0, 1023]")
    if int(stripe_px) != stripe_px or stripe_px < 1:
        raise ValueError("stripe_px must be a positive integer")
    rows, cols = shape
    n = cols if vertical else rows
    idx = np.arange(n)
    line = np.where((idx // stripe_px) % 2 == 0, gray_ref, gray_var).astype(np.uint16)
    if vertical:
        return np.broadcast_to(line, (rows, cols)).copy()
    return np.broadcast_to(line[:, None], (rows, cols)).copy()


# ---------------------------------------------------------------------------
# Measurement loop
# ---------------------------------------------------------------------------

def run_calibration(slm, measure_fn, gray_ref=1023, gray_step=1, shape=(1200, 1920),
                    stripe_px=4, vertical=True, settle_ms=40, n_avg=1,
                    out_csv=None, meta=None, require_linear_lut=True):
    """
    Run the calibration loop and return (delta_gray, intensities).

    Parameters
    ----------
    slm         : object with slm.write_pattern(uint16 array (rows, cols)).
                  Optional: slm.lut_name() -> str and slm.temperature() -> float,
                  which are checked/recorded (meadowlark.MeadowlarkSLM has both).
    measure_fn  : callable() -> float, reads the detector (photodiode, power meter,
                  camera ROI sum, …).
    gray_step   : ΔG step (1 → 1024 points; 4 → 256 points like Meadowlark's examples).
    settle_ms   : wait after each pattern before reading.  Write_image returns at once
                  and HDMI shows a new frame at most every 16.7 ms; Meadowlark's MATLAB
                  example waits 40 ms.  Measure it with measure_settle().
    n_avg       : readings averaged per point.
    out_csv     : path for Raw0.csv; None = don't write.
    meta        : dict of extra metadata for the CSV header (wavelength, power, …).
    require_linear_lut : refuse to run unless slm.lut_name() contains "linear".

    Returns
    -------
    delta_gray  : int array, 0 … gray_ref in steps of gray_step.
    intensities : float array, same length.
    """
    lut = None
    if hasattr(slm, "lut_name"):
        lut = slm.lut_name()
        if require_linear_lut and "linear" not in lut.lower():
            raise RuntimeError(
                f"SLM LUT is {lut!r}, not the linear LUT; the calibration would measure "
                "the already-corrected response.  Load the linear LUT first "
                "(MeadowlarkSLM.linear_lut()) or pass require_linear_lut=False."
            )
    elif require_linear_lut:
        warnings.warn("slm has no lut_name(); cannot verify that the linear LUT is loaded")

    header = {
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "lut": lut,
        "gray_ref": gray_ref,
        "gray_step": gray_step,
        "stripe_px": stripe_px,
        "vertical": vertical,
        "settle_ms": settle_ms,
        "n_avg": n_avg,
    }
    if hasattr(slm, "temperature"):
        header["temperature_start_C"] = slm.temperature()
    header.update(meta or {})

    delta_grays = np.arange(0, gray_ref + 1, gray_step, dtype=int)
    intensities = np.empty(len(delta_grays), dtype=float)
    dt = settle_ms / 1000.0
    for i, dg in enumerate(delta_grays):
        pat = calibration_pattern(gray_ref - dg, gray_ref=gray_ref, shape=shape,
                                  stripe_px=stripe_px, vertical=vertical)
        slm.write_pattern(pat)
        time.sleep(dt)
        intensities[i] = np.mean([measure_fn() for _ in range(n_avg)])

    if hasattr(slm, "temperature"):
        header["temperature_end_C"] = slm.temperature()
    if out_csv is not None:
        write_raw_csv(out_csv, delta_grays, intensities, header)
    return delta_grays, intensities


def measure_settle(slm, measure_fn, gray_a=1023, gray_b=0, shape=(1200, 1920),
                   stripe_px=4, vertical=True, duration_ms=300, pre_ms=500):
    """
    Measure the pattern settle time: show grating A, wait pre_ms, switch to grating B
    and sample measure_fn as fast as it allows for duration_ms.

    Returns (t_ms, intensities): times since write_pattern(B) was called.  The
    settle time is where the trace reaches its final level; the time resolution is
    limited by how fast measure_fn is (a power meter may be too slow; prefer a
    photodiode/scope or a camera with a short exposure).
    """
    pat_a = calibration_pattern(gray_a, 1023, shape, stripe_px, vertical)
    pat_b = calibration_pattern(gray_b, 1023, shape, stripe_px, vertical)
    slm.write_pattern(pat_a)
    time.sleep(pre_ms / 1000.0)
    t, vals = [], []
    t0 = time.perf_counter()
    slm.write_pattern(pat_b)
    while (now := time.perf_counter() - t0) < duration_ms / 1000.0:
        vals.append(measure_fn())
        t.append(now * 1000.0)
    return np.array(t), np.array(vals)


def write_raw_csv(path, delta_gray, intensities, header=None):
    """Write Raw0.csv: '# key: value' metadata lines, then 'delta_gray,intensity' rows."""
    with open(path, "w") as f:
        for k, v in (header or {}).items():
            f.write(f"# {k}: {v}\n")
        f.write("# delta_gray,intensity\n")
        for dg, i in zip(delta_gray, intensities):
            f.write(f"{int(dg)},{float(i)!r}\n")


def read_raw_csv(path):
    """Read a Raw0.csv (ours or Meadowlark's).  Returns (delta_gray, intensities)."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue  # header-like text row
    if not rows:
        raise ValueError(f"no numeric data found in {path}")
    data = np.array(rows)
    return data[:, 0], data[:, 1]


# ---------------------------------------------------------------------------
# Phase extraction
# ---------------------------------------------------------------------------

def _smooth(I, window):
    if window and window >= 3 and len(I) > window + 2:
        window = int(window) | 1  # must be odd
        return savgol_filter(I, window, 2)
    return I


def find_landmarks(intensities, order="1st", prominence=0.2):
    """
    Indices of the π and 2π landmarks in an intensity curve.

    1st order: π = first peak, 2π = first null after it.
    0th order: π = first null, 2π = first peak after it.
    prominence is a fraction of the curve's full range.
    """
    I = np.asarray(intensities, dtype=float)
    prom = prominence * (I.max() - I.min())
    if prom <= 0:
        raise ValueError("intensity curve is flat")
    peaks, _ = find_peaks(I, prominence=prom)
    nulls, _ = find_peaks(-I, prominence=prom)
    first, second = (peaks, nulls) if order == "1st" else (nulls, peaks)
    if len(first) == 0:
        raise ValueError("no π landmark found: the data does not reach ΔΨ = π")
    i_pi = int(first[0])
    later = second[second > i_pi]
    if len(later) == 0:
        raise ValueError(
            "no 2π landmark found after the π landmark: the data does not span a "
            "full 2π cycle (check the stroke at this wavelength / polarization)"
        )
    return i_pi, int(later[0])


def phase_from_intensity(delta_gray, intensities, order="1st", smooth=9,
                         prominence=0.2):
    """
    Convert measured intensities to the phase curve ΔΨ(ΔG) over the first 2π.

    Each half-cycle (0→π and π→2π) is rescaled between its own minimum and maximum,
    so a background offset, detector dark level or imperfect contrast does not bias
    the phase.  The result is forced to be non-decreasing and ends exactly at 2π.

    Parameters
    ----------
    delta_gray  : 1-D array, increasing (ΔG = gray_ref − gray_var, 10-bit units).
    intensities : 1-D array, same length, raw detector readings (any scale/offset).
    order       : '1st' or '0th'.
    smooth      : Savitzky–Golay window (points) applied before fitting; 0 = off.
    prominence  : landmark prominence as a fraction of the intensity range.

    Returns
    -------
    dg    : ΔG values up to and including the 2π landmark.
    phase : ΔΨ at those points, radians, non-decreasing, phase[-1] = 2π.
    """
    if order not in ("1st", "0th"):
        raise ValueError(f"order must be '1st' or '0th', got {order!r}")
    dg = np.asarray(delta_gray, dtype=float)
    I = np.asarray(intensities, dtype=float)
    if dg.shape != I.shape or dg.ndim != 1:
        raise ValueError("delta_gray and intensities must be 1-D arrays of equal length")
    if np.any(np.diff(dg) <= 0):
        raise ValueError("delta_gray must be strictly increasing")

    S = _smooth(I, smooth)
    i_pi, i_2pi = find_landmarks(S, order, prominence)

    # Guard against noise being taken for landmarks (e.g. data that never reaches π):
    # each half-cycle must swing far above the point-to-point noise (robust MAD).
    d = np.diff(I)
    sigma = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)
    for name, seg in (("0→π", S[: i_pi + 1]), ("π→2π", S[i_pi: i_2pi + 1])):
        if seg.max() - seg.min() < 10 * sigma:
            raise ValueError(
                f"{name} half-cycle swing ({seg.max() - seg.min():.3g}) is not well above "
                f"the noise ({sigma:.3g}); the data may not span a full 2π cycle"
            )

    def wrapped(seg):
        lo, hi = seg.min(), seg.max()
        if hi <= lo:
            raise ValueError("flat half-cycle between landmarks")
        x = np.clip((seg - lo) / (hi - lo), 0.0, 1.0)
        # 1st order: x = sin²(ΔΨ/2) → cos ΔΨ = 1 − 2x;  0th: x = cos²(ΔΨ/2)
        c = 1.0 - 2.0 * x if order == "1st" else 2.0 * x - 1.0
        return np.arccos(c)  # ∈ [0, π]

    rising = wrapped(S[: i_pi + 1])                          # 0 → π
    falling = TWO_PI - wrapped(S[i_pi: i_2pi + 1])[1:]       # π → 2π
    phase = np.concatenate([rising, falling])
    phase = np.clip(np.maximum.accumulate(phase), 0.0, TWO_PI)
    phase[i_pi] = max(phase[i_pi], np.pi)  # landmark is π by definition
    phase = np.maximum.accumulate(phase)
    phase[-1] = TWO_PI
    return dg[: i_2pi + 1], phase


# ---------------------------------------------------------------------------
# LUT construction
# ---------------------------------------------------------------------------

def build_lut(delta_gray, phase, gray_ref=1023):
    """
    Invert the measured phase curve to produce a Meadowlark .lut voltage array.

    For output gray level k (0…1023) the LUT drives the LC so that its phase,
    relative to the phase at gray 1023, is ΔΨ = 2π·(1023 − k)/1023.  Gray 1023 maps
    to the reference voltage (4·gray_ref) and gray 0 to the voltage 2π away, so the
    LUT increases with gray, like the factory LUT (slm8125_at635.lut).

    The voltage is interpolated, not rounded to the 4-step measurement grid:
    V_k = round(4·(gray_ref − ΔG_k)).

    Parameters
    ----------
    delta_gray, phase : output of phase_from_intensity (phase non-decreasing, 0 → 2π).
    gray_ref          : reference gray used during the measurement.

    Returns a 1024-element uint16 array of 12-bit drive voltages.
    """
    dg = np.asarray(delta_gray, dtype=float)
    ph = np.asarray(phase, dtype=float)
    if dg.shape != ph.shape or dg.ndim != 1 or len(dg) < 2:
        raise ValueError("delta_gray and phase must be 1-D arrays of equal length ≥ 2")
    if np.any(np.diff(ph) < 0):
        raise ValueError("phase must be non-decreasing (use phase_from_intensity output)")
    if ph[-1] < TWO_PI - 1e-6:
        raise ValueError(f"phase only reaches {ph[-1]:.4f} rad; need 2π")

    # np.interp needs strictly increasing xp: break ties in plateaus by a negligible ramp
    xp = ph + np.arange(len(ph)) * 1e-12
    k = np.arange(1024, dtype=float)
    target = TWO_PI * (1.0 - k / 1023.0)
    dg_k = np.interp(target, xp, dg)
    voltages = np.clip(np.round(4.0 * (gray_ref - dg_k)), 0, 4095)
    return voltages.astype(np.uint16)


def fit_lut(delta_gray, intensities, order="1st", smooth=9, gray_ref=1023):
    """
    phase_from_intensity + build_lut in one call.  Returns a dict: dg, phase, voltages,
    dg_at_pi, dg_at_2pi (the landmarks: compare them between the 0th- and 1st-order
    fits of one sweep; voltages are a poor comparison, because where the LC response
    is flat, large voltage differences mean almost no phase difference).
    """
    dg_used, phase = phase_from_intensity(delta_gray, intensities, order=order, smooth=smooth)
    volts = build_lut(dg_used, phase, gray_ref=gray_ref)
    dg_pi = float(np.interp(np.pi, phase + np.arange(len(phase)) * 1e-12, dg_used))
    return dict(dg=dg_used, phase=phase, voltages=volts, dg_at_pi=dg_pi,
                dg_at_2pi=float(dg_used[-1]))


# ---------------------------------------------------------------------------
# Validation (manual p. 43, Figure 26)
# ---------------------------------------------------------------------------

def validate_linearity(delta_gray, intensities, order="1st", smooth=9, max_rms_rad=0.1,
                       max_pi_shift=20):
    """
    Check a sweep measured WITH a calibrated LUT loaded (run_calibration(...,
    require_linear_lut=False)): the phase should then rise linearly, ΔΨ = 2π·ΔG/1023,
    giving one wave over the sweep (1st order: null, peak at ΔG ≈ 511.5, null).

    Each half-cycle is normalised by its own min/max, the same convention the fit uses,
    so a 2π null that isn't fully dark (inter-pixel fringing, as the manual notes) is
    not counted as a phase error; `contrast_2pi` reports it separately.

    Returns a dict: dg, phase (measured), expected, error (rad), rms_rad, max_abs_rad,
    dg_at_pi, contrast_2pi (intensity at the 2π end relative to the peak, after
    subtracting the 0 null), passed (rms ≤ max_rms_rad and π within max_pi_shift gray
    levels of 511.5).
    """
    if order not in ("1st", "0th"):
        raise ValueError(f"order must be '1st' or '0th', got {order!r}")
    dg = np.asarray(delta_gray, dtype=float)
    I = np.asarray(intensities, dtype=float)
    if dg.shape != I.shape or dg.ndim != 1 or len(dg) < 16:
        raise ValueError("need 1-D delta_gray and intensities of equal length (≥ 16)")
    S = _smooth(I, smooth)
    sig = S if order == "1st" else -S
    i_pi = int(np.argmax(sig))                       # one wave → a single extremum
    if i_pi in (0, len(S) - 1):
        raise ValueError("no interior π landmark: the sweep is not one wave")
    # The top of sin² is flat, so noise moves the argmax by ~±15 gray levels: locate
    # the landmark with a least-squares parabola through the whole top (contiguous
    # points within 15 % of the swing from the extremum), then split there.
    lo = min(sig[0], sig[-1])
    top = sig >= sig[i_pi] - 0.15 * (sig[i_pi] - lo)
    a = b = i_pi
    while a > 0 and top[a - 1]:
        a -= 1
    while b < len(sig) - 1 and top[b + 1]:
        b += 1
    dg_pi = float(dg[i_pi])
    if b - a >= 4:
        c2, c1, _ = np.polyfit(dg[a: b + 1] - dg[i_pi], sig[a: b + 1], 2)
        if c2 < 0:
            dg_pi = float(np.clip(dg[i_pi] - c1 / (2 * c2), dg[a], dg[b]))
    i_pi = int(np.argmin(np.abs(dg - dg_pi)))
    if i_pi in (0, len(S) - 1):
        raise ValueError("no interior π landmark: the sweep is not one wave")

    def half(seg):
        lo, hi = seg.min(), seg.max()
        x = np.clip((seg - lo) / max(hi - lo, 1e-12), 0.0, 1.0)
        c = 1.0 - 2.0 * x if order == "1st" else 2.0 * x - 1.0
        return np.arccos(c)

    phase = np.concatenate([half(S[: i_pi + 1]), TWO_PI - half(S[i_pi:])[1:]])
    expected = TWO_PI * dg / 1023.0
    err = phase - expected
    rms, mx = float(np.sqrt(np.mean(err ** 2))), float(np.abs(err).max())
    # how far the 2π end falls short of returning to the ΔΨ = 0 level, as a fraction
    # of the 0 → π swing (0 = perfect; 1st order: residual light in the 2π null)
    contrast_2pi = float((sig[-1] - sig[0]) / (sig[i_pi] - sig[0]))
    return dict(dg=dg, phase=phase, expected=expected, error=err, rms_rad=rms,
                max_abs_rad=mx, dg_at_pi=dg_pi, contrast_2pi=contrast_2pi,
                passed=bool(rms <= max_rms_rad and abs(dg_pi - 511.5) <= max_pi_shift))


# ---------------------------------------------------------------------------
# LUT file I/O
# ---------------------------------------------------------------------------

def write_lut(voltages, path):
    """
    Write a Meadowlark .lut file: tab-separated gray<TAB>voltage, 1024 rows, no header.
    """
    voltages = np.asarray(voltages)
    if voltages.shape != (1024,):
        raise ValueError(f"voltages must have shape (1024,), got {voltages.shape}")
    with open(path, "w") as f:
        for gray, v in enumerate(voltages):
            f.write(f"{gray}\t{int(v)}\n")


def read_lut(path):
    """
    Read a Meadowlark .lut file.  Returns (gray_levels, voltages) as int ndarrays.
    """
    grays, volts = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 2:
                raise ValueError(f"Unexpected line format in LUT: {line!r}")
            grays.append(int(parts[0]))
            volts.append(int(parts[1]))
    if len(grays) != 1024:
        raise ValueError(f"LUT must have 1024 rows, found {len(grays)}")
    return np.array(grays, dtype=int), np.array(volts, dtype=int)


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------

def _lc_phase(V):
    """Synthetic LC response: phase (rad) vs 12-bit drive voltage, decreasing,
    nonlinear, ~4π total stroke (so the sweep spans almost 2 cycles)."""
    return 4.5 * np.pi / (1.0 + (np.asarray(V, dtype=float) / 1500.0) ** 2)


def _synthetic(order, gray_ref=1023, gray_step=1, background=0.05, scale=3.7,
               noise=0.003, seed=0):
    rng = np.random.default_rng(seed)
    dg = np.arange(0, gray_ref + 1, gray_step)
    dpsi = _lc_phase(4 * (gray_ref - dg)) - _lc_phase(4 * gray_ref)
    shape = np.sin(dpsi / 2) ** 2 if order == "1st" else np.cos(dpsi / 2) ** 2
    I = scale * (background + (1 - background) * shape + noise * rng.standard_normal(len(dg)))
    return dg, I


def _lut_phase_error(voltages, gray_ref=1023):
    """Phase each LUT entry produces on the synthetic LC, minus the linear target."""
    k = np.arange(1024)
    produced = _lc_phase(voltages) - _lc_phase(4 * gray_ref)
    return produced - TWO_PI * (1 - k / 1023)


def _selftest():
    import tempfile, os

    # --- calibration_pattern ---
    pat = calibration_pattern(0, gray_ref=1023, shape=(10, 16), stripe_px=2)
    assert pat.shape == (10, 16) and pat.dtype == np.uint16
    for j in range(16):
        expected = 1023 if (j // 2) % 2 == 0 else 0
        assert np.all(pat[:, j] == expected), f"col {j}"
    hpat = calibration_pattern(5, gray_ref=1000, shape=(12, 6), stripe_px=3, vertical=False)
    for r in range(12):
        expected = 1000 if (r // 3) % 2 == 0 else 5
        assert np.all(hpat[r, :] == expected), f"row {r}"
    assert np.all(calibration_pattern(1023, shape=(4, 8)) == 1023)

    # --- realistic data: background, noise, stroke ≈ 4π, both orders ---
    for order in ("1st", "0th"):
        dg, I = _synthetic(order)
        dg_used, ph = phase_from_intensity(dg, I, order=order)
        assert ph[-1] == TWO_PI and np.all(np.diff(ph) >= 0)
        # true 2π point of the model
        true_dpsi = _lc_phase(4 * (1023 - dg)) - _lc_phase(4 * 1023)
        dg_2pi_true = np.interp(TWO_PI, true_dpsi, dg)
        assert abs(dg_used[-1] - dg_2pi_true) < 8, \
            f"{order}: 2π at ΔG={dg_used[-1]}, true {dg_2pi_true:.1f}"
        v = build_lut(dg_used, ph)
        assert v.dtype == np.uint16 and np.all(np.diff(v.astype(int)) >= 0)
        err = _lut_phase_error(v)
        rms, mx = np.sqrt(np.mean(err ** 2)), np.abs(err).max()
        assert rms < 0.05 and mx < 0.2, f"{order}: LUT phase error rms {rms:.3f}, max {mx:.3f}"
        # LUT uses only the voltages inside the first 2π, like the factory LUT
        assert v[-1] >= 4088 and v[0] > 0

    # --- 256-point sweep (gray_step 4) also works ---
    dg, I = _synthetic("1st", gray_step=4)
    err = _lut_phase_error(build_lut(*phase_from_intensity(dg, I, "1st")))
    assert np.sqrt(np.mean(err ** 2)) < 0.08, "gray_step=4 fit too poor"

    # --- noiseless: near-exact ---
    dg, I = _synthetic("1st", noise=0.0)
    err = _lut_phase_error(build_lut(*phase_from_intensity(dg, I, "1st", smooth=0)))
    assert np.abs(err).max() < 0.03, f"noiseless max err {np.abs(err).max():.4f}"

    # --- voltages are not quantised to multiples of 4 ---
    v = build_lut(*phase_from_intensity(*_synthetic("1st"), order="1st"))
    assert np.any(v % 4 != 0)

    # --- data that doesn't reach 2π raises ---
    dg, I = _synthetic("1st")
    for cut in (60, 250):  # before π, between π and 2π
        try:
            phase_from_intensity(dg[:cut], I[:cut], "1st")
            assert False, f"cut {cut} should have raised"
        except ValueError:
            pass
    for bad in (dict(order="2nd"),):
        try:
            phase_from_intensity(dg, I, **bad)
            assert False
        except ValueError:
            pass
    try:
        build_lut([0, 1, 2], [0, 1, 2])
        assert False, "short phase should raise"
    except ValueError:
        pass
    try:
        build_lut([0, 1, 2], [0, 7, 6.3])
        assert False, "decreasing phase should raise"
    except ValueError:
        pass

    # --- run_calibration end-to-end with a fake SLM + detector ---
    class FakeSLM:
        def __init__(self, lut):
            self._lut, self.pat = lut, None
        def lut_name(self):
            return self._lut
        def temperature(self):
            return 29.0
        def write_pattern(self, p):
            self.pat = p

    slm = FakeSLM("19x12_10bit_linearVoltage.lut")
    def detector():
        ref, var = int(slm.pat[0, 0]), int(slm.pat[0, 4])
        d = _lc_phase(4 * var) - _lc_phase(4 * ref)
        return 0.1 + np.sin(d / 2) ** 2

    with tempfile.TemporaryDirectory() as td:
        csv = os.path.join(td, "Raw0.csv")
        dg, I = run_calibration(slm, detector, shape=(4, 16), settle_ms=0,
                                out_csv=csv, meta={"wavelength_nm": 633})
        dg2, I2 = read_raw_csv(csv)
        assert np.array_equal(dg2, dg) and np.allclose(I2, I)
        text = open(csv).read()
        assert "# lut: 19x12_10bit_linearVoltage.lut" in text and "wavelength_nm: 633" in text
        err = _lut_phase_error(build_lut(*phase_from_intensity(dg2, I2, "1st")))
        assert np.abs(err).max() < 0.05, f"end-to-end max err {np.abs(err).max():.4f}"

        # wrong LUT loaded → refuses
        try:
            run_calibration(FakeSLM("slm8125_at635.lut"), detector, shape=(4, 16), settle_ms=0)
            assert False, "should refuse non-linear LUT"
        except RuntimeError:
            pass

        # --- write_lut / read_lut roundtrip ---
        path = os.path.join(td, "x.lut")
        write_lut(v, path)
        g2, v2 = read_lut(path)
        assert np.array_equal(g2, np.arange(1024)) and np.array_equal(v2, v.astype(int))

    # --- validate_linearity: a fitted LUT passes, wrong LUTs fail ---
    def sweep_with_lut(volts, order, noise=0.003, seed=1):
        rng = np.random.default_rng(seed)
        dg = np.arange(1024)
        dpsi = _lc_phase(volts[1023 - dg]) - _lc_phase(volts[1023])
        shape = np.sin(dpsi / 2) ** 2 if order == "1st" else np.cos(dpsi / 2) ** 2
        return dg, 3.0 * (0.05 + 0.95 * shape + noise * rng.standard_normal(1024))

    for order in ("1st", "0th"):
        good = build_lut(*phase_from_intensity(*_synthetic(order), order=order))
        r = validate_linearity(*sweep_with_lut(good, order), order=order)
        assert r["passed"] and r["rms_rad"] < 0.06, (order, r["rms_rad"], r["dg_at_pi"])
        assert abs(r["dg_at_pi"] - 511.5) < 8 and abs(r["contrast_2pi"]) < 0.05, r["dg_at_pi"]
        linear = 4 * np.arange(1024)                 # raw LC: ~2 waves → must fail
        try:
            assert not validate_linearity(*sweep_with_lut(linear, order), order=order)["passed"]
        except ValueError:
            pass
        # a LUT that gives only 1.5π instead of 2π (e.g. fitted on the wrong landmark)
        dg_u, ph_u = phase_from_intensity(*_synthetic(order), order=order)
        short = build_lut(dg_u, np.minimum(ph_u * 4 / 3, TWO_PI))
        assert not validate_linearity(*sweep_with_lut(short, order), order=order)["passed"]

    print("selftest OK")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _cli():
    import argparse
    import json
    import os
    import pathlib
    import sys

    p = argparse.ArgumentParser(
        description="Meadowlark SLM custom LUT (diffractive method, manual §5): "
                    "align → measure → fit → validate.")
    p.add_argument("mode", choices=["align", "measure", "fit", "validate", "selftest"],
                   help="align: find the orders on the camera; measure: sweep under the "
                        "linear LUT and fit; fit: Raw0.csv → .lut; validate: sweep under "
                        "a LUT and check it is linear; selftest: no hardware.")
    p.add_argument("path", nargs="?",
                   help="fit: Raw0.csv; validate: the .lut file to check")
    g = p.add_argument_group("fit")
    g.add_argument("--order", choices=["1st", "0th"], default="1st",
                   help="order the CSV was measured on (default 1st)")
    g.add_argument("--smooth", type=int, default=9,
                   help="Savitzky-Golay window in points; 0 = off (default 9)")
    g.add_argument("--out", default=None, help="output .lut (default: <csv stem>.lut)")
    g.add_argument("--compare", metavar="CSV",
                   help="second CSV of the same sweep, other order (Raw0_0th.csv): "
                        "report how far apart the two fits put π and 2π")
    g.add_argument("--plot", action="store_true", help="save and show diagnostic plots")
    g.add_argument("--json", action="store_true", help="print the summary as JSON")
    h = p.add_argument_group("align / measure / validate (SLM + camera)")
    h.add_argument("--gray-ref", type=int, default=1023, help="reference gray (default 1023)")
    h.add_argument("--stripe-px", type=int, default=4, help="pixels per stripe (default 4)")
    h.add_argument("--horizontal", action="store_true",
                   help="horizontal stripes (orders move in y) instead of vertical")
    h.add_argument("--gray-step", type=int, default=1, help="ΔG step (default 1: 1024 points)")
    h.add_argument("--settle-ms", type=float, default=40, help="wait per pattern (default 40)")
    h.add_argument("--exposure", type=float, default=40, help="starting exposure, µs")
    h.add_argument("--target", type=float, default=0.5,
                   help="brightest pixel as a fraction of full scale (default 0.5)")
    h.add_argument("--wavelength-nm", type=float, default=633)
    h.add_argument("--no-roi", action="store_true", help="full camera frames (slower)")
    h.add_argument("--steering", default=None,
                   help="beam_steer calibration used to check the 1st order's position "
                        "(default scratch/beam_steer/steering_calibration.json if present)")
    h.add_argument("--out-dir", help="measure/validate: folder for the results "
                                     "(default scratch/slm_lut/<date-time>[_validate])")
    h.add_argument("--hold", action="store_true",
                   help="align: keep the alignment grating on the SLM until Enter")

    a = p.parse_intermixed_args()

    if a.mode == "selftest":
        _selftest()
        here = os.path.dirname(os.path.abspath(__file__))
        sys.path.insert(0, here)
        import measure
        measure._selftest()
        return 0

    if a.mode == "fit":
        return _cli_fit(p, a, json, pathlib)

    # --- hardware modes ---------------------------------------------------
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    import measure as M
    from meadowlark import MeadowlarkSLM
    from zelux import ZeluxCamera

    cfg = dict(gray_ref=a.gray_ref, stripe_px=a.stripe_px, vertical=not a.horizontal,
               gray_step=a.gray_step, settle_ms=a.settle_ms, exposure_us=a.exposure,
               target=a.target, wavelength_nm=a.wavelength_nm, use_roi=not a.no_roi)
    if a.steering is not None:
        cfg["steering"] = a.steering
    cfg = {**M.DEFAULTS, **cfg}
    stamp = time.strftime("%Y%m%d-%H%M%S")

    if a.mode == "validate":
        if not a.path or not os.path.isfile(a.path):
            p.error("validate needs the .lut file to check")
        lut_path = os.path.abspath(a.path)
        read_lut(lut_path)                                  # fail early on a bad file
        out_dir = a.out_dir or os.path.join(M.OUT_ROOT, f"{stamp}_validate_"
                                            f"{pathlib.Path(lut_path).stem}")

    print("opening the SLM (loads a LUT, ~30 s) and the camera ...", flush=True)
    try:
        with MeadowlarkSLM() as slm, ZeluxCamera(exposure_us=a.exposure) as cam:
            if a.mode == "align":
                loc = M.locate_orders(slm, cam, cfg)
                M.set_exposure(slm, cam, loc, (0, 0), cfg)
                loc.update(exposure_us=float(cam.exposure_us), lut=slm.lut_name(),
                           date=time.strftime("%Y-%m-%d %H:%M:%S"))
                os.makedirs(M.OUT_ROOT, exist_ok=True)
                path = os.path.join(M.OUT_ROOT, "alignment.json")
                with open(path, "w") as f:
                    json.dump(loc, f, indent=2)
                print(f"saved {path}")
                if a.hold:
                    from beam_steer import _hold
                    cam.close()
                    slm.write_pattern(M._pattern(slm, loc["gray_bright_1st"], cfg))
                    print(f"showing the stripe grating (variable gray "
                          f"{loc['gray_bright_1st']}, brightest +1 order)")
                    _hold(slm, None)
                return 0
            if a.mode == "measure":
                print("loading the linear LUT (~30 s) ...", flush=True)
                with slm.linear_lut():
                    res = M.measure_sweep(slm, cam, cfg, out_dir=a.out_dir or
                                          os.path.join(M.OUT_ROOT, stamp))
                    print("restoring the previous LUT (~30 s) ...", flush=True)
            else:
                print(f"loading {lut_path} (~30 s) ...", flush=True)
                with slm.using_lut(lut_path):
                    res = M.measure_sweep(slm, cam, cfg, out_dir=out_dir,
                                          require_linear_lut=False)
                    print("restoring the previous LUT (~30 s) ...", flush=True)
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1

    out_dir = res["out_dir"]
    if a.mode == "measure":
        fits, lines = {}, []
        for order, key in (("1st", "csv_1st"), ("0th", "csv_0th")):
            try:
                fits[order] = fit_lut(res["dg"], res["I1"] if order == "1st" else res["I0"],
                                      order=order)
            except ValueError as e:
                lines.append(f"  {order} order: fit failed: {e}")
                continue
            lut_out = os.path.join(out_dir, "Raw0.lut" if order == "1st" else "Raw0_0th.lut")
            write_lut(fits[order]["voltages"], lut_out)
            f = fits[order]
            lines.append(f"  {order} order: π at ΔG {f['dg_at_pi']:.0f}, 2π at "
                         f"{f['dg_at_2pi']:.0f}, voltages {f['voltages'].min()}-"
                         f"{f['voltages'].max()} -> {lut_out}")
        print("\n".join(lines))
        if len(fits) == 2:
            d = max(abs(fits["1st"][k] - fits["0th"][k]) for k in ("dg_at_pi", "dg_at_2pi"))
            ok = "agree" if d <= 8 else "DISAGREE: check the plot for stray light"
            print(f"  0th vs 1st order landmarks differ by up to {d:.0f} gray levels ({ok})")
        png = os.path.join(out_dir, "sweep.png")
        M.plot_sweep(res["dg"], res["I1"], res["I0"], png, f"linear LUT sweep {stamp}",
                     {o: (f["dg_at_pi"], f["dg_at_2pi"]) for o, f in fits.items()})
        print(f"plot: {png}")
        if "1st" in fits:
            print("next, check the new LUT:\n  python tools\\slm_lut\\slm_lut.py validate "
                  f"{os.path.relpath(os.path.join(out_dir, 'Raw0.lut'))}")
        return 0 if "1st" in fits else 1

    # validate
    results = {}
    for order, I in (("1st", res["I1"]), ("0th", res["I0"])):
        try:
            results[order] = validate_linearity(res["dg"], I, order=order)
        except ValueError as e:
            print(f"  {order} order: {e}")
    for order, r in results.items():
        print(f"  {order} order: phase error rms {r['rms_rad']:.3f} rad (max "
              f"{r['max_abs_rad']:.2f}), π at ΔG {r['dg_at_pi']:.1f} (ideal 511.5), "
              f"2π null residual {100 * r['contrast_2pi']:.1f} % -> "
              f"{'PASS' if r['passed'] else 'FAIL'}")
    if results:
        png = os.path.join(out_dir, "validation.png")
        M.plot_validation(results, png, f"{pathlib.Path(lut_path).name}")
        print(f"plot: {png}")
    passed = "1st" in results and results["1st"]["passed"]
    print("LUT " + ("PASSES" if passed else "FAILS") + " the linearity check "
          "(1st order: rms ≤ 0.1 rad, π within 20 gray levels of 511.5)")
    return 0 if passed else 2


def _cli_fit(p, a, json, pathlib):
    if a.path is None:
        p.error("fit requires a CSV file argument")
    csv_path = pathlib.Path(a.path)
    if not csv_path.exists():
        p.error(f"file not found: {a.path}")
    try:
        dg_all, I_all = read_raw_csv(csv_path)
        f = fit_lut(dg_all, I_all, order=a.order, smooth=a.smooth, gray_ref=a.gray_ref)
        other = None
        if a.compare:
            o2 = "0th" if a.order == "1st" else "1st"
            other = fit_lut(*read_raw_csv(a.compare), order=o2, smooth=a.smooth,
                            gray_ref=a.gray_ref)
    except (ValueError, OSError) as e:
        p.error(str(e))
    dg_used, phase, voltages = f["dg"], f["phase"], f["voltages"]

    out_path = pathlib.Path(a.out) if a.out else csv_path.with_suffix(".lut")
    write_lut(voltages, out_path)

    summary = {
        "csv": str(csv_path),
        "order": a.order,
        "points": len(dg_all),
        "dg_at_pi": round(f["dg_at_pi"], 1),
        "dg_at_2pi": f["dg_at_2pi"],
        "voltage_min": int(voltages.min()),
        "voltage_max": int(voltages.max()),
        "out": str(out_path),
    }
    if other is not None:
        summary["compare_dg_at_pi"] = round(other["dg_at_pi"], 1)
        summary["compare_dg_at_2pi"] = other["dg_at_2pi"]
        summary["landmark_diff"] = round(max(abs(f[k] - other[k])
                                             for k in ("dg_at_pi", "dg_at_2pi")), 1)
    if a.json:
        print(json.dumps(summary, indent=2))
    else:
        for k, v in summary.items():
            print(f"  {k:<18} {v}")

    if a.plot:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        ax = axes[0]
        I_norm = (I_all - I_all.min()) / (I_all.max() - I_all.min())
        ax.plot(dg_all, I_norm, lw=0.8, label=f"I ({a.order} order, normalised)")
        ax.plot(dg_used, phase / TWO_PI, label="ΔΨ / 2π (used range)")
        ax.axvline(f["dg_at_pi"], color="gray", ls="--", lw=0.8, label="ΔΨ = π")
        ax.axvline(dg_used[-1], color="gray", ls=":", lw=0.8, label="ΔΨ = 2π")
        ax.set_xlabel("ΔG (delta gray)")
        ax.set_ylabel("normalised")
        ax.set_title("Intensity & phase")
        ax.legend(fontsize=8)
        ax2 = axes[1]
        ax2.plot(np.arange(1024), voltages)
        ax2.set_xlabel("output gray level")
        ax2.set_ylabel("drive voltage (0–4095)")
        ax2.set_title("New LUT")
        plt.tight_layout()
        png = csv_path.with_name(csv_path.stem + "_calibration.png")
        fig.savefig(png, dpi=150)
        print(f"plot saved to {png}")
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(_cli())
