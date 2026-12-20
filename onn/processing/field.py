"""
A scalar optical field  u(x,y) = A(x,y)·exp(jφ(x,y))  sampled on a physical grid.

The same object describes a simulated wavefront and a measured or displayed one (an SLM
phase, a camera frame), so algorithms written against it move between simulation and
the lab unchanged.

Conventions
  - arrays are (rows, cols) = (y, x); pitch dx_mm is the same on both axes
  - the origin (x = 0, y = 0) is pixel (rows//2, cols//2), the fftshift centre, so the
    spatial grid and the frequency grid are both centred
  - spatial frequency is in cycles/mm; a plane wave tilted by θ has fx = sinθ/λ
  - spectrum() is the continuous Fourier transform U(fx,fy) ≈ dx²·FFT{u}, centred

    g   = grid((512, 512), dx_mm=0.008)              # plane wave, |u| = 1
    u   = from_amp_phase(g, gaussian(g, w_mm=1.0), tilt(g, fx=5.0))
    u.A, u.phase, u.I, u.spectrum(), u.X, u.FX ...
"""

from dataclasses import dataclass, replace

import numpy as np

from onn.lab_constants import SLM_PITCH_UM, WAVELENGTH_NM


@dataclass
class Field:
    u: np.ndarray
    dx_mm: float
    wavelength_nm: float = WAVELENGTH_NM

    def __post_init__(self):
        self.u = np.asarray(self.u, dtype=complex)
        if self.u.ndim != 2:
            raise ValueError(f"field must be 2-D, got shape {self.u.shape}")
        if self.dx_mm <= 0 or self.wavelength_nm <= 0:
            raise ValueError("dx_mm and wavelength_nm must be positive")

    # --- the field -------------------------------------------------------
    @property
    def shape(self):
        return self.u.shape

    @property
    def A(self):
        return np.abs(self.u)

    @property
    def phase(self):
        return np.angle(self.u)

    @property
    def I(self):  # noqa: E743  (optics notation)
        return np.abs(self.u) ** 2

    @property
    def power(self):
        """∫|u|² dx dy (arbitrary units, but conserved by lossless systems)."""
        return float(self.I.sum() * self.dx_mm ** 2)

    @property
    def wavelength_mm(self):
        return self.wavelength_nm * 1e-6

    def __repr__(self):  # the samples would flood a notebook
        return (f"Field(shape={self.shape}, dx_mm={self.dx_mm:g}, wavelength_nm={self.wavelength_nm:g}, "
                f"power={self.power:.4g})")

    def with_u(self, u):
        """Same grid, new samples."""
        return replace(self, u=u)

    def __mul__(self, t):
        """Transmittance: field · t(x,y), t an array, scalar or another Field."""
        return self.with_u(self.u * (t.u if isinstance(t, Field) else t))

    __rmul__ = __mul__

    def __add__(self, other):
        """Superposition of two fields on the same grid."""
        if self.shape != other.shape or self.dx_mm != other.dx_mm:
            raise ValueError("fields are on different grids")
        return self.with_u(self.u + other.u)

    # --- coordinates -----------------------------------------------------
    @property
    def x_mm(self):
        n = self.shape[1]
        return (np.arange(n) - n // 2) * self.dx_mm

    @property
    def y_mm(self):
        n = self.shape[0]
        return (np.arange(n) - n // 2) * self.dx_mm

    @property
    def X(self):
        return np.broadcast_to(self.x_mm[None, :], self.shape)

    @property
    def Y(self):
        return np.broadcast_to(self.y_mm[:, None], self.shape)

    @property
    def fx(self):
        """Spatial frequencies along x, cycles/mm, centred (index cols//2 is DC)."""
        return np.fft.fftshift(np.fft.fftfreq(self.shape[1], self.dx_mm))

    @property
    def fy(self):
        return np.fft.fftshift(np.fft.fftfreq(self.shape[0], self.dx_mm))

    @property
    def FX(self):
        return np.broadcast_to(self.fx[None, :], self.shape)

    @property
    def FY(self):
        return np.broadcast_to(self.fy[:, None], self.shape)

    @property
    def extent(self):
        """imshow extent in mm (pixel edges), y up."""
        x, y, h = self.x_mm, self.y_mm, self.dx_mm / 2
        return (x[0] - h, x[-1] + h, y[0] - h, y[-1] + h)

    @property
    def f_extent(self):
        """imshow extent of the spectrum in cycles/mm."""
        fx, fy = self.fx, self.fy
        hx, hy = (fx[1] - fx[0]) / 2, (fy[1] - fy[0]) / 2
        return (fx[0] - hx, fx[-1] + hx, fy[0] - hy, fy[-1] + hy)

    # --- spectrum --------------------------------------------------------
    def spectrum(self):
        """U(fx, fy), centred, scaled as the continuous Fourier transform."""
        return fft2c(self.u) * self.dx_mm ** 2


def fft2c(a):
    """Centred FFT: origin at index n//2 in and out."""
    return np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(a)))


def ifft2c(a):
    return np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(a)))


# ---------------------------------------------------------------------------
# Generators: grids, amplitudes A(x,y), phases φ(x,y)
# ---------------------------------------------------------------------------

def grid(shape, dx_mm, wavelength_nm=WAVELENGTH_NM):
    """A unit plane wave on a (rows, cols) grid: the canvas every generator takes."""
    return Field(np.ones(shape, complex), dx_mm, wavelength_nm)


def from_amp_phase(g, A=1.0, phi=0.0):
    """u = A·exp(jφ) on g's grid. A and φ are arrays of g.shape or scalars."""
    return g.with_u(np.broadcast_to(np.asarray(A, float) * np.exp(1j * np.asarray(phi, float)),
                                    g.shape).copy())


def from_slm(phase, A=1.0, pitch_um=SLM_PITCH_UM, wavelength_nm=WAVELENGTH_NM):
    """The field right after a phase-only SLM showing `phase` (radians), lit by amplitude A."""
    phase = np.asarray(phase, float)
    return from_amp_phase(grid(phase.shape, pitch_um * 1e-3, wavelength_nm), A, phase)


def gaussian(g, w_mm, x0_mm=0.0, y0_mm=0.0):
    """Gaussian beam amplitude exp(-r²/w²), w = 1/e² intensity radius; peak 1."""
    return np.exp(-((g.X - x0_mm) ** 2 + (g.Y - y0_mm) ** 2) / w_mm ** 2)


def disk(g, radius_mm, x0_mm=0.0, y0_mm=0.0):
    """Circular aperture: 1 inside, 0 outside."""
    return ((g.X - x0_mm) ** 2 + (g.Y - y0_mm) ** 2 <= radius_mm ** 2).astype(float)


def tilt(g, fx=0.0, fy=0.0, *, angle_x_deg=0.0, angle_y_deg=0.0):
    """Linear phase 2π(fx·x + fy·y): moves the spectrum to (fx, fy) cycles/mm.
    angle_x_deg / angle_y_deg: the same as a propagation angle from the z axis, towards +x / +y
    (fx = sinθ/λ); they add to fx / fy."""
    fx = fx + np.sin(np.radians(angle_x_deg)) / g.wavelength_mm
    fy = fy + np.sin(np.radians(angle_y_deg)) / g.wavelength_mm
    return 2 * np.pi * (fx * g.X + fy * g.Y)


def quadratic(g, f_mm):
    """Thin-lens phase −π(x²+y²)/(λf): converging for f > 0."""
    return -np.pi * (g.X ** 2 + g.Y ** 2) / (g.wavelength_mm * f_mm)


def vortex(g, charge=1):
    """Helical phase ℓ·atan2(y, x)."""
    return charge * np.arctan2(g.Y, g.X)


def pad(field, shape):
    """Zero-pad (or crop) to `shape`, keeping the origin at the centre pixel. Padding
    keeps FFT-based systems from wrapping light around the frame edge."""
    out = np.zeros(shape, complex)
    src, dst = [], []
    for n_in, n_out in zip(field.shape, shape):
        c_in, c_out = n_in // 2, n_out // 2
        lo = min(c_in, c_out)
        hi = min(n_in - c_in, n_out - c_out)
        src.append(slice(c_in - lo, c_in + hi))
        dst.append(slice(c_out - lo, c_out + hi))
    out[tuple(dst)] = field.u[tuple(src)]
    return field.with_u(out)


def resample(field, shape, dx_mm, center_mm=(0.0, 0.0)):
    """The field on another grid (shape, pitch dx_mm, centred at center_mm = (x, y)), by
    bilinear interpolation of the real and imaginary parts; zero outside the source frame.
    shortcut: bilinear smears a phase that turns > ~1 rad per source pixel and doesn't
    integrate over the new pixel; use an exact model's own output grid when one exists."""
    from scipy.ndimage import map_coordinates
    y = (np.arange(shape[0]) - shape[0] // 2) * dx_mm + center_mm[1]
    x = (np.arange(shape[1]) - shape[1] // 2) * dx_mm + center_mm[0]
    rows = y[:, None] / field.dx_mm + field.shape[0] // 2      # source pixel coordinates
    cols = x[None, :] / field.dx_mm + field.shape[1] // 2
    coords = np.broadcast_arrays(rows, cols)
    u = sum(f * map_coordinates(p(field.u), coords, order=1, cval=0.0)
            for f, p in ((1, np.real), (1j, np.imag)))
    return Field(u, dx_mm, field.wavelength_nm)


def _selftest():
    g = grid((64, 96), dx_mm=0.01)
    # origin at the centre pixel, frequencies centred on DC
    assert g.x_mm[48] == 0 and g.y_mm[32] == 0
    assert g.fx[48] == 0 and g.fy[32] == 0
    assert np.isclose(g.fx[49], 1 / (96 * 0.01))

    # a tilt puts the spectrum peak at (fx, fy)
    fx0, fy0 = 5 / (96 * 0.01), -3 / (64 * 0.01)       # on FFT bins
    u = from_amp_phase(g, 1.0, tilt(g, fx0, fy0))
    # the angle form is fx = sinθ/λ
    assert np.allclose(tilt(g, angle_x_deg=0.5), tilt(g, np.sin(np.radians(0.5)) / g.wavelength_mm))
    iy, ix = np.unravel_index(np.argmax(np.abs(u.spectrum())), u.shape)
    assert np.isclose(u.fx[ix], fx0) and np.isclose(u.fy[iy], fy0)

    # continuous-FT scaling: Parseval ∫|u|² = ∫|U|²
    rng = np.random.default_rng(0)
    r = g.with_u(rng.standard_normal(g.shape) + 1j * rng.standard_normal(g.shape))
    df = (r.fx[1] - r.fx[0]) * (r.fy[1] - r.fy[0])
    assert np.isclose(r.power, (np.abs(r.spectrum()) ** 2).sum() * df)

    # pad then crop back is the identity; the centre pixel stays the centre
    p = pad(r, (100, 101))
    assert p.u[50, 50] == r.u[32, 48]
    assert np.array_equal(pad(p, r.shape).u, r.u)

    # transmittance and superposition keep the grid
    assert (u * 2.0).dx_mm == u.dx_mm and np.allclose((u + u).u, 2 * u.u)
    assert np.isclose(gaussian(g, 0.1).max(), 1.0) and disk(g, 0.05).sum() > 0

    # resample onto the same grid is the identity; onto a finer grid a smooth beam keeps
    # its shape (and its peak at the origin)
    b = from_amp_phase(g, gaussian(g, 0.15))
    assert np.allclose(resample(b, b.shape, b.dx_mm).u, b.u)
    fine = resample(b, (100, 100), 0.004)
    assert np.allclose(fine.u, gaussian(fine, 0.15), atol=0.01)

    s = from_slm(np.zeros((4, 6)))
    assert np.isclose(s.dx_mm, SLM_PITCH_UM * 1e-3)
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
