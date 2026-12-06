"""
Custom LUT creation for the Meadowlark 1920×1200 10-bit HDMI SLM.
Implements the diffractive calibration method from user manual §5 (pp. 38–44).

Workflow
--------
1.  Load the linear voltage LUT on the SLM (19x12_10bit_linearVoltage.lut) so that
    gray level n drives the LC with raw voltage 4n, exposing the raw LC response.
2.  Display 1024 binary stripe gratings (reference half fixed at gray 1023, variable
    half stepping from 1023 → 0, 4 px per stripe period).  After each pattern wait
    ≥ 10 ms for the LC to settle, then record the detector reading.
    Use run_calibration() for this step, passing any detector as a callable.
3.  Save the measurements as Raw0.csv (delta_gray, intensity).
4.  Fit the phase curve:   phase_from_intensity(delta_gray, intensities, order)
5.  Build the LUT:         build_lut(delta_gray, phase)
6.  Write it:              write_lut(voltages, path)

The binary grating diffracts into orders 0, ±1, ±2 …  Place a single detector at
either the 1st-order spot (iris at f·sin(λ/d) ≈ 1.9 mm off-axis for d = 32 µm,
f = 100 mm, λ = 633 nm) or the 0th-order (straight-through beam).  The two orders
give complementary intensity curves:
  1st order: I ∝ sin²(ΔΨ/2)   starts at 0, peaks at ΔΨ = π, returns to 0 at 2π
  0th order: I ∝ cos²(ΔΨ/2)   starts at max, dips to 0 at ΔΨ = π, back at 2π

Arrays are (rows, cols) = (y, x).  Gray levels are 10-bit (0–1023).
Drive voltages are 12-bit (0–4095), related to the linear-LUT gray by V = 4·gray.
"""

import time
import numpy as np
from scipy.signal import find_peaks


# ---------------------------------------------------------------------------
# Pattern generation
# ---------------------------------------------------------------------------

def calibration_pattern(gray_var, gray_ref=1023, shape=(1200, 1920), period_px=4):
    """
    One frame of the calibration grating: vertical stripes alternating between
    gray_ref (reference half) and gray_var (variable half), period = period_px cols.

    Returns uint16 array of shape (rows, cols).  The caller loops gray_var from
    1023 → 0, writes each frame to the SLM, waits ≥ 10 ms, then reads the detector.
    """
    if not (0 <= gray_var <= 1023):
        raise ValueError(f"gray_var {gray_var} out of range [0, 1023]")
    if not (0 <= gray_ref <= 1023):
        raise ValueError(f"gray_ref {gray_ref} out of range [0, 1023]")
    if period_px < 2 or period_px % 2 != 0:
        raise ValueError("period_px must be a positive even integer")
    rows, cols = shape
    half = period_px // 2
    j = np.arange(cols, dtype=np.uint16)
    stripe = np.where((j // half) % 2 == 0, np.uint16(gray_ref), np.uint16(gray_var))
    return np.broadcast_to(stripe, (rows, cols)).copy()


# ---------------------------------------------------------------------------
# Measurement loop
# ---------------------------------------------------------------------------

def run_calibration(slm, measure_fn, gray_ref=1023, shape=(1200, 1920),
                    period_px=4, settle_ms=10, out_csv=None):
    """
    Run the full 1024-pattern calibration loop and return (delta_gray, intensities).

    Parameters
    ----------
    slm         : object with slm.write_pattern(uint16_array) method.
    measure_fn  : callable() -> float — read the detector (any source: photodiode,
                  camera ROI sum, power meter, …).
    settle_ms   : ms to wait after each pattern before reading (default 10).
    out_csv     : path to write Raw0.csv; None = don't write.

    Returns
    -------
    delta_gray  : int array, shape (1024,), values 0…1023.
    intensities : float array, shape (1024,).
    """
    delta_grays = np.arange(1024, dtype=int)
    intensities = np.empty(1024, dtype=float)
    dt = settle_ms / 1000.0
    for i, dg in enumerate(delta_grays):
        gray_var = gray_ref - dg
        pat = calibration_pattern(gray_var, gray_ref=gray_ref,
                                  shape=shape, period_px=period_px)
        slm.write_pattern(pat)
        time.sleep(dt)
        intensities[i] = measure_fn()
    if out_csv is not None:
        _write_csv(out_csv, delta_grays, intensities)
    return delta_grays, intensities


def _write_csv(path, delta_gray, intensities):
    with open(path, "w") as f:
        f.write("# delta_gray,intensity\n")
        for dg, i in zip(delta_gray, intensities):
            f.write(f"{dg},{i}\n")


# ---------------------------------------------------------------------------
# Phase extraction
# ---------------------------------------------------------------------------

def phase_from_intensity(delta_gray, intensities, order="1st"):
    """
    Convert measured intensities to an unwrapped phase curve ΔΨ(ΔG) in radians.

    Parameters
    ----------
    delta_gray  : 1-D array-like, values 0…1023 (ΔG = gray_ref − gray_var).
    intensities : 1-D array-like, same length, raw detector readings (any scale).
    order       : '1st' or '0th'.

    Returns
    -------
    phase : ndarray, same length, unwrapped phase in [0, 2π], radians.

    Raises
    ------
    ValueError  : if the phase landmark at π cannot be found in the data.
    """
    if order not in ("1st", "0th"):
        raise ValueError(f"order must be '1st' or '0th', got {order!r}")
    dg = np.asarray(delta_gray, dtype=float)
    I = np.asarray(intensities, dtype=float)
    if dg.shape != I.shape or dg.ndim != 1:
        raise ValueError("delta_gray and intensities must be 1-D arrays of equal length")

    # Normalise to [0, 1]
    I_max = I.max()
    if I_max == 0:
        raise ValueError("intensities are all zero")
    I = I / I_max

    # cos(ΔΨ) from the intensity formula
    if order == "1st":
        cos_dpsi = 1.0 - 2.0 * I          # I = sin²(ΔΨ/2)
    else:
        cos_dpsi = 2.0 * I - 1.0          # I = cos²(ΔΨ/2)

    dpsi_wrapped = np.arccos(np.clip(cos_dpsi, -1.0, 1.0))  # ∈ [0, π]

    # Find the index where ΔΨ = π (the unfolding landmark)
    if order == "1st":
        peaks, _ = find_peaks(I, prominence=0.1)
        if len(peaks) == 0:
            idx_pi = int(np.argmax(I))
        else:
            idx_pi = int(peaks[0])
    else:
        # 0th order: find first minimum (I dips to 0 at ΔΨ = π)
        # Invert and find peaks of −I
        troughs, _ = find_peaks(-I, prominence=0.1)
        if len(troughs) == 0:
            idx_pi = int(np.argmin(I))
        else:
            idx_pi = int(troughs[0])

    dg_pi = dg[idx_pi]
    if idx_pi == 0 or idx_pi == len(dg) - 1:
        raise ValueError(
            f"Phase landmark at π found at the edge (ΔG = {dg_pi:.0f}). "
            "Data may not span a full 2π cycle."
        )

    # Unwrap: for ΔG ≤ ΔG_π → ΔΨ increases to π; beyond → ΔΨ increases from π to 2π
    phase = np.where(dg <= dg_pi, dpsi_wrapped, 2 * np.pi - dpsi_wrapped)
    return phase


# ---------------------------------------------------------------------------
# LUT construction
# ---------------------------------------------------------------------------

def build_lut(delta_gray, phase, lut_offset=0, num_waves=1):
    """
    Invert the measured phase curve to produce a Meadowlark .lut voltage array.

    For output gray level k (0…1023) the LUT drives the LC to produce phase
    k/1023 * num_waves * 2π.  The result is a 1024-element uint16 array of
    12-bit drive voltages (0–4095).

    Parameters
    ----------
    delta_gray : 1-D array, values 0…1023 (ΔG, same as from phase_from_intensity).
    phase      : 1-D array, unwrapped phase in radians (from phase_from_intensity).
    lut_offset : integer voltage offset added to every output entry before clamping.
                 Raising it trades dynamic range for less phase ripple near zero.
    num_waves  : number of 2π waves covered (default 1).
    """
    dg = np.asarray(delta_gray, dtype=float)
    ph = np.asarray(phase, dtype=float)
    target_max = num_waves * 2 * np.pi
    if ph.max() < target_max - 1e-6:
        raise ValueError(
            f"Phase data only reaches {ph.max():.4f} rad; need {target_max:.4f} rad "
            f"({num_waves} wave(s))."
        )

    # For output gray level k we want the LC phase to equal k·2π/1023 (relative
    # to the minimum phase reached in the calibration data).  The raw LC phase at
    # drive voltage V, relative to that minimum, is  2π − ΔΨ(1023 − V/4).
    # Setting equal and solving:   ΔΨ(1023 − V_k/4) = 2π·(1023 − k)/1023.
    # So interpolate ΔΨ⁻¹ at that target and recover V.
    k = np.arange(1024, dtype=float)
    target_dpsi = target_max * (1.0 - k / 1023.0)
    dg_lookup = np.interp(target_dpsi, ph, dg)
    gray_var = np.clip(np.round(1023.0 - dg_lookup), 0, 1023).astype(int)
    voltages = np.clip(4 * gray_var + lut_offset, 0, 4095).astype(np.uint16)
    return voltages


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

def _selftest():
    import tempfile, os

    # --- calibration_pattern ---
    pat = calibration_pattern(0, gray_ref=1023, shape=(10, 16), period_px=4)
    assert pat.shape == (10, 16) and pat.dtype == np.uint16
    # columns 0,1 → ref; 2,3 → var; 4,5 → ref; ...
    for j in range(16):
        half = 4 // 2
        expected = 1023 if (j // half) % 2 == 0 else 0
        assert np.all(pat[:, j] == expected), f"col {j}: expected {expected}, got {pat[0,j]}"
    # all values must be ref or var
    assert set(np.unique(pat)).issubset({0, 1023})

    # pattern with same ref and var
    flat = calibration_pattern(1023, gray_ref=1023, shape=(4, 8), period_px=4)
    assert np.all(flat == 1023)

    # --- phase_from_intensity, 1st order ---
    dg = np.arange(1024)
    # synthetic: I = sin²(ΔΨ/2) with ΔΨ = 2π·dg/1023 → reaches exactly 2π at dg=1023
    I1 = np.sin(np.pi * dg / 1023) ** 2
    ph1 = phase_from_intensity(dg, I1, order="1st")
    expected_ph = 2 * np.pi * dg / 1023
    # exclude endpoints where the formula is exact only in continuous limit
    err1 = np.abs(ph1[1:-1] - expected_ph[1:-1]).max()
    assert err1 < 0.05, f"1st-order max phase error: {err1:.4f} rad"

    # --- phase_from_intensity, 0th order ---
    I0 = np.cos(np.pi * dg / 1023) ** 2
    ph0 = phase_from_intensity(dg, I0, order="0th")
    err0 = np.abs(ph0[1:-1] - expected_ph[1:-1]).max()
    assert err0 < 0.05, f"0th-order max phase error: {err0:.4f} rad"

    # bad order raises
    try:
        phase_from_intensity(dg, I1, order="2nd")
        assert False, "should have raised"
    except ValueError:
        pass

    # --- build_lut ---
    voltages = build_lut(dg, ph1)
    assert voltages.shape == (1024,) and voltages.dtype == np.uint16
    assert 0 <= int(voltages.min()) and int(voltages.max()) <= 4095
    # Monotonically increasing: gray 0 → low voltage (min LC phase),
    # gray 1023 → high voltage (max LC phase = 2π above min).  Matches factory LUT.
    assert int(voltages[0]) < int(voltages[-1]), \
        f"LUT should be increasing: voltages[0]={voltages[0]}, [-1]={voltages[-1]}"
    # Monotonic (allow equal values at the saturation ends from rounding)
    diffs = np.diff(voltages.astype(int))
    assert diffs.min() >= 0, f"LUT not monotonic; min diff = {diffs.min()}"

    # lut_offset shifts voltages uniformly
    volt_off = build_lut(dg, ph1, lut_offset=100)
    # offset entries that aren't clamped at 4095
    unclamped = voltages < 4096 - 100
    if unclamped.any():
        assert np.all(volt_off[unclamped] == np.clip(voltages[unclamped].astype(int) + 100, 0, 4095)), \
            "lut_offset not applied correctly"

    # too-short phase raises
    try:
        build_lut(dg[:100], ph1[:100])
        assert False, "should have raised"
    except ValueError:
        pass

    # --- write_lut / read_lut roundtrip ---
    with tempfile.NamedTemporaryFile(suffix=".lut", delete=False, mode="w") as tmp:
        tmppath = tmp.name
    try:
        write_lut(voltages, tmppath)
        g2, v2 = read_lut(tmppath)
        assert np.array_equal(g2, np.arange(1024))
        assert np.array_equal(v2, voltages.astype(int))
    finally:
        os.unlink(tmppath)

    print("selftest OK")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import argparse
    import json
    import sys

    p = argparse.ArgumentParser(
        description="Meadowlark SLM custom LUT creation (diffractive calibration method)."
    )
    p.add_argument("mode", choices=["fit", "selftest"],
                   help="'fit' processes a Raw0.csv into a .lut file; 'selftest' runs unit tests.")
    p.add_argument("csv", nargs="?", help="[fit] path to Raw0.csv (delta_gray, intensity).")
    p.add_argument("--order", choices=["1st", "0th"], default="1st",
                   help="diffraction order used during measurement (default: 1st).")
    p.add_argument("--offset", type=int, default=0,
                   help="LUT voltage offset (reduces phase ripple; default 0).")
    p.add_argument("--waves", type=float, default=1.0,
                   help="number of 2π phase waves to calibrate (default 1).")
    p.add_argument("--out", default=None,
                   help="output .lut path (default: <csv_stem>_lut.lut).")
    p.add_argument("--plot", action="store_true",
                   help="show and save diagnostic plots (requires matplotlib).")
    p.add_argument("--json", action="store_true",
                   help="[fit] print summary as JSON.")

    a = p.parse_intermixed_args()

    if a.mode == "selftest":
        _selftest()
        raise SystemExit(0)

    # --- fit ---
    if a.csv is None:
        p.error("fit requires a CSV file argument")

    import pathlib
    csv_path = pathlib.Path(a.csv)
    if not csv_path.exists():
        p.error(f"file not found: {a.csv}")

    # Load CSV; skip comment/blank lines; expect two numeric columns
    rows_data = []
    with open(csv_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                rows_data.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue  # skip header-like text rows

    if len(rows_data) == 0:
        p.error(f"no numeric data found in {a.csv}")

    delta_gray_arr = np.array([r[0] for r in rows_data])
    intensities_arr = np.array([r[1] for r in rows_data])

    try:
        phase = phase_from_intensity(delta_gray_arr, intensities_arr, order=a.order)
    except ValueError as e:
        p.error(str(e))

    try:
        voltages = build_lut(delta_gray_arr, phase, lut_offset=a.offset,
                             num_waves=a.waves)
    except ValueError as e:
        p.error(str(e))

    out_path = a.out if a.out else csv_path.stem + "_lut.lut"
    write_lut(voltages, out_path)

    # Find π and 2π landmarks for the summary
    # π is where phase crosses π from below
    idx_pi = int(np.argmin(np.abs(phase - np.pi)))
    idx_2pi = int(np.argmin(np.abs(phase - 2 * np.pi)))
    summary = {
        "csv": str(csv_path),
        "order": a.order,
        "lut_offset": a.offset,
        "num_waves": a.waves,
        "dg_at_pi": float(delta_gray_arr[idx_pi]),
        "dg_at_2pi": float(delta_gray_arr[idx_2pi]),
        "voltage_min": int(voltages.min()),
        "voltage_max": int(voltages.max()),
        "out": str(out_path),
    }

    if a.json:
        print(json.dumps(summary, indent=2))
    else:
        col = 22
        for k, v in summary.items():
            print(f"  {k:<{col}} {v}")

    if a.plot:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        ax = axes[0]
        I_norm = intensities_arr / intensities_arr.max()
        ax.plot(delta_gray_arr, I_norm, label=f"I ({a.order} order, normalised)")
        ax.plot(delta_gray_arr, phase / (2 * np.pi), label="ΔΨ / 2π")
        ax.axvline(delta_gray_arr[idx_pi], color="gray", ls="--", lw=0.8, label="ΔΨ=π")
        ax.axvline(delta_gray_arr[idx_2pi], color="gray", ls=":", lw=0.8, label="ΔΨ=2π")
        ax.set_xlabel("ΔG  (delta gray)")
        ax.set_ylabel("normalised")
        ax.set_title("Intensity & unwrapped phase")
        ax.legend(fontsize=8)

        ax2 = axes[1]
        ax2.plot(np.arange(1024), voltages)
        ax2.set_xlabel("output gray level")
        ax2.set_ylabel("drive voltage (0–4095)")
        ax2.set_title("New LUT")

        plt.tight_layout()
        stem = csv_path.stem
        fig.savefig(stem + "_calibration.png", dpi=150)
        plt.show()
        print(f"plot saved to {stem}_calibration.png")
