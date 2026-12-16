"""
Optical systems as linear shift-invariant (LSI) systems acting on a Field.

    u_out = h * u_in            (convolution with the impulse response h(x,y))
    U_out = H · U_in            (product with the transfer function H(fx,fy))

Every system here is a function Field -> Field, so a setup is just a composition:

    out = four_f(u, f1_mm=200, f2_mm=100, pupil=circ(u, 2.0) * gauss(u, 5.0))

Transfer functions are plain arrays on a field's centred frequency grid (cycles/mm), built
by the H functions below; multiply them to cascade filters and plot them with view.show_H.

FFTs treat the frame as periodic: light leaving one edge re-enters on the other. Pad with
field.pad(...) when an output must not wrap (propagation over long distances, fourier_lens).
"""

from functools import lru_cache

import numpy as np

from onn.processing.field import Field, fft2c, ifft2c, pad


# ---------------------------------------------------------------------------
# The two LSI forms
# ---------------------------------------------------------------------------

def filter_H(field, H):
    """F⁻¹{ U · H }. H is an array on field's frequency grid (from the H functions)."""
    H = np.asarray(H)
    if H.shape != field.shape:
        raise ValueError(f"H shape {H.shape} != field shape {field.shape}")
    return field.with_u(ifft2c(fft2c(field.u) * H))


def convolve_h(field, h):
    """u * h, h an array on field's spatial grid (origin at the centre pixel), as the
    continuous convolution ∫u(x')h(x−x')dx'."""
    h = np.asarray(h)
    if h.shape != field.shape:
        raise ValueError(f"h shape {h.shape} != field shape {field.shape}")
    return filter_H(field, fft2c(h) * field.dx_mm ** 2)


# ---------------------------------------------------------------------------
# Transfer functions H(fx, fy), cycles/mm
# ---------------------------------------------------------------------------

def circ(g, cutoff, fx0=0.0, fy0=0.0):
    """Ideal low-pass (hard iris): 1 for |f − f0| ≤ cutoff, else 0."""
    return ((g.FX - fx0) ** 2 + (g.FY - fy0) ** 2 <= cutoff ** 2).astype(float)


def gauss(g, sigma, fx0=0.0, fy0=0.0):
    """Soft iris exp(−|f − f0|²/(2σ²)); peak 1 at f0."""
    return np.exp(-((g.FX - fx0) ** 2 + (g.FY - fy0) ** 2) / (2 * sigma ** 2))


def rect(g, half_width_x, half_width_y=None, fx0=0.0, fy0=0.0):
    """Rectangular stop (slit when one half-width is large)."""
    hy = half_width_x if half_width_y is None else half_width_y
    return ((np.abs(g.FX - fx0) <= half_width_x) & (np.abs(g.FY - fy0) <= hy)).astype(float)


def iris_at_fourier(g, radius_mm, f_mm, x0_mm=0.0, y0_mm=0.0):
    """A real iris of radius R at the back focal plane of a lens f: passes |f| ≤ R/(λf)
    (a point x in that plane carries frequency x/(λf))."""
    s = 1.0 / (g.wavelength_mm * f_mm)
    return circ(g, radius_mm * s, x0_mm * s, y0_mm * s)


def free_space(g, z_mm):
    """Angular-spectrum propagator exp(j2πz·√(1/λ² − fx² − fy²)); evanescent waves → 0."""
    kz2 = 1.0 / g.wavelength_mm ** 2 - g.FX ** 2 - g.FY ** 2
    return np.where(kz2 > 0, np.exp(2j * np.pi * z_mm * np.sqrt(np.maximum(kz2, 0))), 0)


# ---------------------------------------------------------------------------
# Optical elements
# ---------------------------------------------------------------------------

def propagate(field, z_mm):
    """Free-space propagation by z (exact scalar diffraction on this grid)."""
    return filter_H(field, free_space(field, z_mm))


def lens(field, f_mm):
    """Thin lens: multiply by exp(−jπ(x²+y²)/(λf)). Sample the quadratic phase finely
    enough: |x|max < λf/(2dx), or it aliases (fourier_lens avoids the issue)."""
    return field * np.exp(-1j * np.pi * (field.X ** 2 + field.Y ** 2) / (field.wavelength_mm * f_mm))


def fourier_lens(field, f_mm):
    """
    Front focal plane → back focal plane of a lens f (the 2f system):
        u_f(x, y) = 1/(jλf) · U(x/(λf), y/(λf))
    The output grid has pitch dx' = λf/(N·dx), N the (square) frame size; a non-square
    field is zero-padded to square first.
    """
    n = max(field.shape)
    if field.shape != (n, n):
        field = pad(field, (n, n))
    lam_f = field.wavelength_mm * f_mm
    return Field(field.spectrum() / (1j * lam_f), lam_f / (n * field.dx_mm), field.wavelength_nm)


@lru_cache(maxsize=8)
def _dft_kernel(n_in, dx_in, n_out, dx_out, c_out, lam_f):
    """exp(−j2π·x_out·x_in/(λf)) for centred 1-D grids; cached because a simulated camera
    reuses the same pair every frame."""
    x_in = (np.arange(n_in) - n_in // 2) * dx_in
    x_out = (np.arange(n_out) - n_out // 2) * dx_out + c_out
    return np.exp(-2j * np.pi * np.outer(x_out, x_in) / lam_f)


def fourier_lens_on(field, f_mm, shape, dx_mm, center_mm=(0.0, 0.0)):
    """
    Like fourier_lens, but sampled on any output grid, e.g. a camera's (shape, pixel pitch),
    with the grid centre at center_mm = (x, y) in the focal plane. A matrix DFT: exact, and
    cheap while the field is a few hundred pixels across.
    """
    lam_f = field.wavelength_mm * f_mm
    ey = _dft_kernel(field.shape[0], field.dx_mm, shape[0], dx_mm, center_mm[1], lam_f)
    ex = _dft_kernel(field.shape[1], field.dx_mm, shape[1], dx_mm, center_mm[0], lam_f)
    u = ey @ field.u @ ex.T * field.dx_mm ** 2 / (1j * lam_f)
    return Field(u, dx_mm, field.wavelength_nm)


def _invert(u):
    """u(x, y) -> u(−x, −y) about the centre pixel (n//2)."""
    for ax, n in enumerate(u.shape):
        u = np.take(u, (2 * (n // 2) - np.arange(n)) % n, axis=ax)
    return u


def four_f(field, f1_mm, f2_mm=None, pupil=None):
    """
    4f imaging system with an optional pupil (transfer function) in the shared Fourier plane:
        u_out(x) = (f1/f2) · (h * u)(−x·f1/f2),   H = pupil
    The image is inverted and magnified by M = f2/f1 (output pitch dx·M); the 1/M amplitude
    keeps the power. The pupil is in cycles/mm on the INPUT grid: build it from `field`, e.g.
    iris_at_fourier(field, R_mm, f1_mm) for a real iris.
    """
    f2_mm = f1_mm if f2_mm is None else f2_mm
    out = filter_H(field, pupil) if pupil is not None else field
    m = f2_mm / f1_mm
    return Field(_invert(out.u) / m, field.dx_mm * m, field.wavelength_nm)


def _selftest():
    from onn.processing.field import from_amp_phase, gaussian, grid, tilt
    from onn.processing.fourier_spatial import angle_to_position_mm, spatial_freq_per_mm

    # --- low-pass (ported from wavefront_filter): pass, block, DC, energy ---
    g = grid((128, 128), dx_mm=0.01)
    df = g.fx[1] - g.fx[0]
    t = from_amp_phase(g, 1.0, tilt(g, 4 * df))                # on bin 4
    assert np.max(np.abs(filter_H(t, circ(t, 8 * df)).u - t.u)) < 1e-10, "inside the iris passes"
    assert np.max(np.abs(filter_H(t, circ(t, 2 * df)).u)) < 1e-10, "outside the iris is blocked"
    assert np.allclose(filter_H(g, gauss(g, 5.0)).u, g.u), "soft iris keeps DC"
    rng = np.random.default_rng(0)
    r = g.with_u(rng.standard_normal(g.shape) + 1j * rng.standard_normal(g.shape))
    assert filter_H(r, circ(r, 20)).power <= r.power + 1e-9, "filtering never adds energy"
    # an off-centre iris picks the matching tilt
    assert np.allclose(filter_H(t, circ(t, df, fx0=4 * df)).u, t.u)

    # --- convolve_h ≡ filter_H with H = F{h} ---
    h = gaussian(g, 0.05)
    a = convolve_h(r, h)
    b = filter_H(r, np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(h))) * g.dx_mm ** 2)
    assert np.allclose(a.u, b.u)
    delta = np.zeros(g.shape)
    delta[64, 64] = 1 / g.dx_mm ** 2                            # unit-area impulse
    assert np.allclose(convolve_h(r, delta).u, r.u), "δ is the identity"

    # --- free space: Gaussian beam radius w(z) = w0·√(1 + (z/zR)²) ---
    w0, z = 0.2, 300.0
    beam = from_amp_phase(grid((512, 512), dx_mm=0.01), gaussian(grid((512, 512), 0.01), w0))
    zr = np.pi * w0 ** 2 / beam.wavelength_mm
    out = propagate(beam, z)
    w = 2 * np.sqrt((out.I * out.X ** 2).sum() / out.I.sum())
    assert abs(w / (w0 * np.sqrt(1 + (z / zr) ** 2)) - 1) < 0.01, w
    assert abs(out.power / beam.power - 1) < 1e-9, "propagation is lossless"
    assert np.allclose(propagate(propagate(beam, z), -z).u, beam.u), "−z undoes +z"

    # --- 2f: a tilt θ focuses to x = f·sinθ (fourier_spatial agrees) ---
    f_mm, theta = 200.0, 0.004
    g2 = grid((256, 256), dx_mm=0.008)
    plane = from_amp_phase(g2, gaussian(g2, 0.6), tilt(g2, spatial_freq_per_mm(theta, g2.wavelength_nm)))
    foc = fourier_lens(plane, f_mm)
    ix = np.argmax(foc.I.max(axis=0))
    assert abs(foc.x_mm[ix] - angle_to_position_mm(theta, f_mm)) <= foc.dx_mm, (foc.x_mm[ix],)
    assert abs(foc.power / plane.power - 1) < 1e-9, "the lens is lossless"
    assert fourier_lens(grid((4, 6), 0.01), f_mm).shape == (6, 6), "non-square is padded"
    # on the same grid the matrix DFT is the FFT; a shifted window sees the spot move
    on = fourier_lens_on(plane, f_mm, foc.shape, foc.dx_mm)
    assert np.allclose(on.u, foc.u)
    part = fourier_lens_on(plane, f_mm, (32, 48), foc.dx_mm, center_mm=(foc.x_mm[ix], 0.0))
    assert np.allclose(part.u, foc.u[128 - 16:128 + 16, ix - 24:ix + 24])

    # --- open 4f: inverted, magnified image, same power ---
    blob = from_amp_phase(g2, gaussian(g2, 0.1, x0_mm=0.3, y0_mm=-0.2))
    img = four_f(blob, 100.0, 200.0)
    iy, ix = np.unravel_index(np.argmax(img.I), img.shape)
    assert np.isclose(img.x_mm[ix], -0.6, atol=img.dx_mm) and np.isclose(img.y_mm[iy], 0.4, atol=img.dx_mm)
    assert abs(img.power / blob.power - 1) < 1e-9
    assert np.allclose(four_f(four_f(blob, 100.0), 100.0).u, blob.u), "two 4f's = identity"

    # --- Bolduc encoding through a 4f with an iris on the +1 order (cf. first_order_field) ---
    from onn.processing.complex_encoding import bolduc_phase, first_order_field, grating_carrier
    from onn.processing.field import from_slm
    period = 8
    g3 = grid((128, 128), dx_mm=0.008)
    target = gaussian(g3, 0.25) * np.exp(1j * tilt(g3, 3 * (g3.fx[1] - g3.fx[0])))
    slm_phase = bolduc_phase(target, period_px=period)
    s = from_slm(slm_phase)
    f0 = 1 / (period * s.dx_mm)
    first = filter_H(s, circ(s, 0.5 * f0, fx0=f0))
    first = first * -np.exp(-1j * grating_carrier(s.shape, period))   # undo the carrier and the −1
    assert np.allclose(first.u, first_order_field(slm_phase, period)), "matches complex_encoding"
    # the +1 order carries the target field (same metric as complex_encoding's selftest)
    overlap = abs(np.vdot(target, first.u)) / (np.linalg.norm(target) * np.linalg.norm(first.u))
    assert overlap > 0.99 and np.linalg.norm(first.u - target) / np.linalg.norm(target) < 0.1

    print("selftest OK")


if __name__ == "__main__":
    _selftest()
