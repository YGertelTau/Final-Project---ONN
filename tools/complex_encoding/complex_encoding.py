"""
Complex-field encoding on a phase-only SLM.
Bolduc, Bent, Santamato, Karimi & Boyd, Opt. Lett. 38, 3546 (2013), doi:10.1364/OL.38.003546.

To put a target field  a·exp(iφ)  (0 ≤ a ≤ 1) into the first diffraction order of a
blazed grating, the SLM displays

    Ψ = M · mod(F + carrier, 2π)
    M = 1 + sinc⁻¹(a)/π          sinc(x) = sin(x)/x,  sinc⁻¹ : [0, 1] -> [-π, 0]
    F = φ − π·M

(paper Eqs. 2 and 4; the carrier there is 2πm/Λ along the pixel column index m).
The first-order coefficient is −sinc(πM − π)·exp(i(F + πM))  (paper Eq. 3), which is exactly
−a·exp(iφ)  (exact in the limit of many pixels per grating period):
the grating depth M sets the amplitude, F sets the phase. Where a = 0, M = 0 and
the SLM is flat (all light goes to the zero order). Filter the +1 order with an
iris in the Fourier plane to get the encoded field.

sinc⁻¹ is solved exactly (lookup table + Newton). The phase φ is used as given, never
rescaled. The output is phase in radians in [0, 2π). Converting to gray levels (LUT, bit
depth, wavelength) is slmsuite's job: pass the result to `slm.set_phase(...)`.

Arrays are (rows, cols) = (y, x). Carrier angle 0 is along +x (columns).
"""

import numpy as np

_X_LUT = np.linspace(-np.pi, 0.0, 4097)
_SINC_LUT = np.sinc(_X_LUT / np.pi)  # np.sinc(t) = sin(πt)/(πt); increasing on this range


def inverse_sinc(a):
    """Solve sin(x)/x = a for x in [-π, 0], for a in [0, 1]. Elementwise, max error ~1e-12."""
    a = np.asarray(a, dtype=float)
    if np.any((a < 0) | (a > 1)):
        raise ValueError("inverse_sinc needs 0 <= a <= 1")
    x = np.interp(a, _SINC_LUT, _X_LUT)
    # Newton polish. f'(x) = (x cos x − sin x)/x², which is 0 at x = 0 (a = 1), so skip there.
    for _ in range(3):
        safe = x < -1e-6
        xs = np.where(safe, x, -1.0)
        f = np.sin(xs) / xs - a
        df = (xs * np.cos(xs) - np.sin(xs)) / xs**2
        x = np.where(safe, np.clip(xs - f / df, -np.pi, 0.0), x)
    return x


def grating_carrier(shape, period_px, angle_rad=0.0):
    """Linear phase ramp 2π·(x·cosθ + y·sinθ)/period on a (rows, cols) pixel grid, in radians."""
    if period_px <= 0:
        raise ValueError("period_px must be positive")
    rows, cols = shape
    y, x = np.mgrid[0:rows, 0:cols]
    return 2 * np.pi * (x * np.cos(angle_rad) + y * np.sin(angle_rad)) / period_px


def bolduc_phase(field=None, *, amp=None, phase=None, period_px=None, angle_rad=0.0,
                 carrier=None, normalize=True):
    """
    Phase-only SLM pattern (radians, in [0, 2π)) whose +1 order carries the given field.

    Give either `field` (complex) or `amp` and/or `phase` (real arrays; missing amp = 1,
    missing phase = 0). Give either `period_px` (+ `angle_rad`) or a full `carrier`
    phase array, e.g. `slmsuite.holography.toolbox.phase.blaze(slm, vector)`.

    normalize=True scales the amplitude so its maximum is 1 (the most efficient choice).
    With normalize=False the amplitude must already be in [0, 1], so you can keep a fixed
    scale across several patterns.
    """
    if field is not None:
        if amp is not None or phase is not None:
            raise ValueError("pass either field or amp/phase, not both")
        field = np.asarray(field)
        a, phi = np.abs(field).astype(float), np.angle(field)
    else:
        if amp is None and phase is None:
            raise ValueError("pass field, amp or phase")
        ref = amp if amp is not None else phase
        a = np.ones(np.shape(ref)) if amp is None else np.asarray(amp, dtype=float)
        phi = np.zeros(np.shape(ref)) if phase is None else np.asarray(phase, dtype=float)
        if a.shape != phi.shape:
            raise ValueError(f"amp shape {a.shape} != phase shape {phi.shape}")
        if np.any(a < 0):
            raise ValueError("amplitude must be non-negative (put the sign into the phase)")

    if normalize:
        peak = a.max()
        if peak == 0:
            raise ValueError("amplitude is zero everywhere")
        a = a / peak
    elif a.max() > 1 + 1e-6:  # float32 inputs (saved masks) round |a| = 1 up by ~6e-8
        raise ValueError(f"max amplitude {a.max():.4g} > 1 with normalize=False")
    a = np.clip(a, 0.0, 1.0)

    if carrier is None:
        if period_px is None:
            raise ValueError("pass period_px or carrier")
        carrier = grating_carrier(a.shape, period_px, angle_rad)
    else:
        if period_px is not None:
            raise ValueError("pass period_px or carrier, not both")
        carrier = np.asarray(carrier, dtype=float)
        if carrier.shape != a.shape:
            raise ValueError(f"carrier shape {carrier.shape} != field shape {a.shape}")

    M = 1.0 + inverse_sinc(a) / np.pi
    F = phi - np.pi * M
    return M * np.mod(F + carrier, 2 * np.pi)


def first_order_field(slm_phase, period_px, angle_rad=0.0, radius_frac=0.5):
    """
    Simulate an ideal 4f system with an iris around the +1 order: the field you get after
    filtering, shifted back to the optical axis. For an encoded field a·exp(iφ) this returns
    ≈ a·exp(iφ), low-passed by the iris (radius = radius_frac / period, in cycles/px).
    The constant −1 from the encoding is removed.

    The FFT treats the frame as periodic. If the grating does not tile the frame (rows/cols
    not a multiple of the period, or a diagonal angle), the wrap-around edge leaks a few
    percent of the energy. That is an artifact of this simulation, not of the encoding.
    For a clean check, pick a period that divides the frame, or pad the field with zeros.
    """
    rows, cols = slm_phase.shape
    spectrum = np.fft.fft2(np.exp(1j * slm_phase))
    fy = np.fft.fftfreq(rows)[:, None]
    fx = np.fft.fftfreq(cols)[None, :]
    f0x, f0y = np.cos(angle_rad) / period_px, np.sin(angle_rad) / period_px
    iris = (fx - f0x) ** 2 + (fy - f0y) ** 2 <= (radius_frac / period_px) ** 2
    out = np.fft.ifft2(spectrum * iris)
    return -out * np.exp(-1j * grating_carrier(slm_phase.shape, period_px, angle_rad))


def _selftest():
    rng = np.random.default_rng(0)

    a = np.linspace(0, 1, 10001)
    x = inverse_sinc(a)
    assert np.all((x >= -np.pi) & (x <= 0))
    assert np.max(np.abs(np.sinc(x / np.pi) - a)) < 1e-12
    assert np.isclose(inverse_sinc(1.0), 0.0) and np.isclose(inverse_sinc(0.0), -np.pi)

    # Analytic check: one period of the grating. The first Fourier coefficient must be −a·exp(iφ).
    n = 4096
    t = 2 * np.pi * np.arange(n) / n
    for a0, phi0 in [(1.0, 0.0), (0.5, 1.0), (0.1, -2.5), (0.0, 0.3), (0.83, 3.0)]:
        M = 1 + inverse_sinc(a0) / np.pi
        psi = M * np.mod(phi0 - np.pi * M + t, 2 * np.pi)
        c1 = np.mean(np.exp(1j * psi) * np.exp(-1j * t))
        assert abs(c1 - (-a0 * np.exp(1j * phi0))) < 2e-3, (a0, phi0, c1)

    # End to end: smooth random complex field -> SLM phase -> 4f filter -> same field.
    # first_order_field uses an FFT (periodic boundaries), so the grating must tile the frame:
    # period 8 divides 256 and 320, and the angles are axis-aligned.
    rows, cols, period = 256, 320, 8.0
    lowpass = np.zeros((rows, cols))
    lowpass[:6, :6] = 1
    target = np.fft.ifft2(np.fft.fft2(rng.normal(size=(rows, cols)) + 1j * rng.normal(size=(rows, cols))) * lowpass)
    target /= np.abs(target).max()
    for angle in (0.0, np.pi / 2, np.pi):
        psi = bolduc_phase(target, period_px=period, angle_rad=angle, normalize=False)
        assert psi.min() >= 0 and psi.max() < 2 * np.pi
        rec = first_order_field(psi, period, angle)
        overlap = abs(np.vdot(target, rec)) / (np.linalg.norm(target) * np.linalg.norm(rec))
        assert overlap > 0.99, (angle, overlap)
        rel_rms = np.linalg.norm(rec - target) / np.linalg.norm(target)
        assert rel_rms < 0.1, (angle, rel_rms)

    # amp/phase interface and the carrier array give the same pattern.
    p1 = bolduc_phase(amp=np.abs(target), phase=np.angle(target), period_px=period)
    p2 = bolduc_phase(target, carrier=grating_carrier(target.shape, period))
    assert np.allclose(p1, p2)
    # Zero amplitude -> flat SLM.
    assert np.all(bolduc_phase(amp=np.zeros((4, 4)) + np.eye(4), period_px=5)[~np.eye(4, dtype=bool)] == 0)
    print("selftest OK")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["selftest"]:
        _selftest()
    else:
        print("usage: python complex_encoding.py selftest   (import the module for the API)")
