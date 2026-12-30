"""
Ideal models: closed-form shortcuts for whole subsystems, each exact under the assumptions
in its docstring. They are the whiteboard; elements.py is the table. compare() runs both on
the same input and says how far apart they are.

| Ideal model                    | Practical counterpart (elements.py)                              |
|--------------------------------|------------------------------------------------------------------|
| IdealFilter(H_fn, **p)         | 4f with a stop in the Fourier plane (U·H; rect H ↔ sinc h)       |
| IdealFourierTransform(f)       | System(FreeSpace(f), Lens(f, D), FreeSpace(f))                   |
| Ideal4f(f1, f2, pupil, **p)    | FreeSpace(f1), Lens(f1), FreeSpace(f1), stop, FreeSpace(f2), ...  |
| Incoherent(system)             | the same system under a lamp: averaged over random object phases  |
| Fresnel(z)                     | FreeSpace(z): paraxial approximation                             |
| Fraunhofer(z)                  | FreeSpace(z): far-field approximation, z ≫ D²/λ                  |

All are elements (Field -> Field), so they drop into a System like any part.
"""

import numpy as np

from onn.processing.field import Field, pad, resample
from onn.sim_table.elements import Element
from onn.sim_table.ops import _invert, convolve_h, filter_H, four_f, fourier_lens, fourier_lens_on


class IdealFilter(Element):
    """
    A perfect LSI system: U_out = H·U_in, H = H_fn(grid, **params) in cycles/mm, e.g.
    IdealFilter(circ, cutoff=5) or IdealFilter(rect, half_width_x=5) (impulse response
    h = 2B·sinc(2Bx) per axis: the ideal sinc low-pass). Assumes nothing is lost, aberrated
    or clipped between input and output. Physically: a stop in the Fourier plane of a 4f.
    """

    def __init__(self, H_fn, **params):
        self._H_fn, self.H = H_fn, H_fn.__name__
        self.params = params

    def __call__(self, u):
        return filter_H(u, self._H_fn(u, **self.params))


class IdealFourierTransform(Element):
    """
    The 2f system with an infinite thin lens: input in the front focal plane, output
        u_f(x, y) = U(x/(λf), y/(λf)) / (jλf)
    on the pitch λf/(N·dx), or on any grid given shape and dx_mm (e.g. a camera's).
    Assumes a paraxial, aberration-free lens wider than the beam.
    """

    def __init__(self, f_mm, shape=None, dx_mm=None, center_mm=(0.0, 0.0)):
        self.f_mm, self.shape, self.dx_mm, self.center_mm = f_mm, shape, dx_mm, center_mm

    def __call__(self, u):
        if self.shape is None:
            return fourier_lens(u, self.f_mm)
        return fourier_lens_on(u, self.f_mm, self.shape, self.dx_mm or u.dx_mm, self.center_mm)


class Ideal4f(Element):
    """
    4f imaging with infinite lenses f1, f2 and a pupil H in the shared Fourier plane:
    the image of (h * u), inverted and magnified by f2/f1 (output pitch dx·f2/f1).
    pupil: H_fn(grid, **params) on the input's frequency grid, e.g.
    Ideal4f(200, pupil=iris_at_fourier, radius_mm=0.3, f_mm=200) for a real iris.
    """

    def __init__(self, f1_mm, f2_mm=None, pupil=None, **params):
        self.f1_mm, self.f2_mm = f1_mm, f2_mm or f1_mm
        self._pupil = pupil
        if pupil is not None:
            self.pupil, self.params = pupil.__name__, params

    def __call__(self, u):
        H = self._pupil(u, **self.params) if self._pupil is not None else None
        return four_f(u, self.f1_mm, self.f2_mm, H)


class Incoherent(Element):
    """
    An imaging system lit by an incoherent source (a lamp): object points don't interfere, so
    intensities add instead of fields,
        I_out = |s|² * I_in,   s = the system's response to one object pixel (|s|² is the PSF).
    system: any coherent Field -> Field imaging system, e.g. a 4f. Only u.I of the input is
    used. The output is a Field for show / Camera: its .I is the image, its phase (0) means
    nothing, so don't propagate it further.
    Assumes one wavelength, each grid pixel an independent emitter, and a shift-invariant
    system whose output pitch is |M|·dx (Ideal4f, or two IdealFourierTransform), so object
    pixel k images onto pixel −k (inverted=True, a 4f or a single lens) or k (False).
    """

    def __init__(self, system, inverted=True):
        self.system, self.inverted = system, inverted

    def __call__(self, u):
        point = np.zeros(u.shape)
        point[u.shape[0] // 2, u.shape[1] // 2] = 1
        psf = self.system(u.with_u(point))
        if psf.shape != u.shape:
            raise ValueError(f"system output shape {psf.shape} != input shape {u.shape}")
        obj = psf.with_u(_invert(u.I) if self.inverted else u.I)
        image = convolve_h(obj, psf.I / psf.dx_mm ** 2)         # Σ over object pixels
        return image.with_u(np.sqrt(np.maximum(image.u.real, 0)))   # FFT rounding dips below 0


class Fresnel(Element):
    """
    Fresnel (paraxial) propagation by z, transfer-function form on the same grid:
        H = e^{jkz} · exp(−jπλz(fx² + fy²))
    Valid while the light stays close to the axis (λ·f_max ≪ 1); compare with FreeSpace.
    """

    def __init__(self, z_mm):
        self.z_mm = z_mm

    def __call__(self, u):
        lam = u.wavelength_mm
        H = np.exp(2j * np.pi * self.z_mm / lam) * np.exp(-1j * np.pi * lam * self.z_mm * (u.FX ** 2 + u.FY ** 2))
        return filter_H(u, H)


class Fraunhofer(Element):
    """
    The far field at distance z:
        u(x, y) = e^{jkz} e^{jπ(x²+y²)/(λz)} / (jλz) · U(x/(λz), y/(λz))
    on the pitch λz/(N·dx), or on any grid given shape and dx_mm. Valid for z ≫ D²/λ, D the
    size of the lit area.
    """

    def __init__(self, z_mm, shape=None, dx_mm=None):
        self.z_mm, self.shape, self.dx_mm = z_mm, shape, dx_mm

    def __call__(self, u):
        out = IdealFourierTransform(self.z_mm, self.shape, self.dx_mm)(u)
        lam_z = out.wavelength_mm * self.z_mm
        return out * (np.exp(2j * np.pi * self.z_mm / out.wavelength_mm)
                      * np.exp(1j * np.pi * (out.X ** 2 + out.Y ** 2) / lam_z))


def _label(e):
    """A one-line plot title: a System lists its parts' class names."""
    parts = getattr(e, "parts", None)
    return " → ".join(type(p).__name__ for p in parts) if parts is not None else type(e).__name__


def compare(practical, ideal, u, plot=True, **show_kw):
    """
    Run both on u and compare on the practical output's grid (the ideal output is padded,
    or resampled when its pitch differs; give the ideal model shape/dx_mm when it has them).
    The constant phase between them is fitted out. Returns {overlap, rel_rms, power_ratio}:
        overlap   |<a,b>|²/(|a|²|b|²), 1 = same shape
        rel_rms   |a − c·b| / |a| with the best complex scale c
    plot=True shows practical, ideal and the difference (show_kw: x_max_mm, f_max).
    """
    a, b = practical(u), ideal(u)
    if not np.isclose(a.dx_mm, b.dx_mm):
        b = resample(b, a.shape, a.dx_mm)
    elif a.shape != b.shape:
        b = pad(b, a.shape)
    nb = np.vdot(b.u, b.u).real
    c = np.vdot(b.u, a.u) / nb if nb > 0 else 0.0
    diff = a.u - c * b.u
    na = np.vdot(a.u, a.u).real
    out = {"overlap": abs(np.vdot(a.u, b.u)) ** 2 / max(na * nb, 1e-300),
           "rel_rms": float(np.sqrt(np.vdot(diff, diff).real / max(na, 1e-300))),
           "power_ratio": b.power / max(a.power, 1e-300)}
    if plot:
        from onn.sim_table.view import show
        show(a, b * c, a.with_u(diff), titles=[f"practical: {_label(practical)}",
             f"ideal: {_label(ideal)}", f"difference (rel. RMS {out['rel_rms']:.2g})"], **show_kw)
    return out


def _selftest():
    import warnings
    from onn.processing.field import disk, from_amp_phase, gaussian, grid, tilt
    from onn.processing.masks import sinusoidal
    from onn.sim_table.elements import Aperture, FreeSpace, Lens, System
    from onn.sim_table.ops import iris_at_fourier, rect

    f = 200.0
    g = grid((1024, 1024), 0.008)                       # 8 mm frame: room for every plane

    # 2f: free space f, a finite lens, free space f IS the Fourier transform
    u = from_amp_phase(g, gaussian(g, 0.3), tilt(g, 3.0))
    two_f = System(FreeSpace(f), Lens(f, aperture_mm=3.5), FreeSpace(f))
    r = compare(two_f, IdealFourierTransform(f, shape=g.shape, dx_mm=g.dx_mm), u, plot=False)
    assert r["overlap"] > 0.999, r

    # 4f: wide open it images (inverted); an iris at the Fourier plane is the pupil
    # iris_at_fourier, here passing the 0 and ±1 orders of a sinusoidal grating and blocking ±2
    obj = from_amp_phase(g, gaussian(g, 0.5), sinusoidal(g, 16, depth=0.5))
    L = lambda: Lens(f, aperture_mm=3.5)
    half = [FreeSpace(f), L(), FreeSpace(f)]
    open_4f = System(*half, FreeSpace(f), L(), FreeSpace(f))
    r = compare(open_4f, Ideal4f(f), obj, plot=False)
    assert r["overlap"] > 0.99, r
    iris_4f = System(*half, Aperture(1.2), FreeSpace(f), L(), FreeSpace(f))
    r = compare(iris_4f, Ideal4f(f, pupil=iris_at_fourier, radius_mm=1.2, f_mm=f), obj, plot=False)
    assert r["overlap"] > 0.99, r
    assert iris_4f(obj).power < 0.95 * obj.power                  # the iris removed the ±2 orders
    r_wrong = compare(iris_4f, Ideal4f(f), obj, plot=False)
    assert r_wrong["rel_rms"] > 10 * r["rel_rms"], (r, r_wrong)

    # incoherent 4f: the definition is an average of coherent images over random object phases
    c = grid((64, 64), 0.02)
    lens4f = Ideal4f(f, 2 * f, pupil=iris_at_fourier, radius_mm=1.0, f_mm=f)     # M = −2
    bar = from_amp_phase(c, disk(c, 0.15, x0_mm=0.2, y0_mm=-0.1), tilt(c, 3.0))
    rng = np.random.default_rng(0)
    mean = np.mean([lens4f(bar * np.exp(2j * np.pi * rng.random(c.shape))).I for _ in range(2000)], axis=0)
    img = Incoherent(lens4f)(bar)
    assert img.dx_mm == 2 * c.dx_mm
    assert np.linalg.norm(img.I - mean) < 0.05 * np.linalg.norm(mean)
    # ... and an upright system (two 4f's) keeps the object's side
    twice = System(Ideal4f(f), Ideal4f(f))
    assert np.allclose(Incoherent(twice, inverted=False)(bar).I, bar.I)
    # two points at Rayleigh's distance 0.61·λf/R dip by 26.5 % between them; a coherent
    # in-phase pair at the same distance merges into one peak
    p = grid((1024, 1024), 0.008)
    R, half = 2.0, 6                                     # half-distance in px
    f_r = 2 * half * p.dx_mm * R / (0.61 * p.wavelength_mm)
    row = np.zeros(p.shape)
    row[512, [512 - half, 512 + half]] = 1
    rayleigh = Ideal4f(f_r, pupil=iris_at_fourier, radius_mm=R, f_mm=f_r)
    I = Incoherent(rayleigh)(p.with_u(row)).I[512]
    assert abs(I[512] / I[512 - half] - 0.735) < 0.01, I[512] / I[512 - half]
    I = rayleigh(p.with_u(row)).I[512]
    assert I[512] > I[512 - half]

    # Fresnel = FreeSpace for a paraxial beam; it drifts for a wide spectrum far off axis
    small = grid((512, 512), 0.008)
    par = compare(FreeSpace(100), Fresnel(100), from_amp_phase(small, gaussian(small, 0.3)), plot=False)
    assert par["rel_rms"] < 1e-3, par
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                 # it walks off and wraps; same for both
        steep = from_amp_phase(small, gaussian(small, 0.04), tilt(small, 50.0))
        off = compare(FreeSpace(200), Fresnel(200), steep, plot=False)
    assert off["rel_rms"] > 100 * par["rel_rms"] and off["rel_rms"] > 0.01, (par, off)

    # Fraunhofer: a disk of diameter D gives the Airy pattern, first zero at 1.22·λz/D
    fine = grid((512, 512), 0.004)
    D, z = 0.2, 1000.0                                  # z = 16·D²/λ
    far = Fraunhofer(z, shape=(1, 512), dx_mm=0.02)(from_amp_phase(fine, disk(fine, D / 2)))
    I = far.I[0, 256:]
    first_min = np.argmax((I[1:-1] < I[:-2]) & (I[1:-1] < I[2:])) + 1
    r0 = 1.22 * fine.wavelength_mm * z / D
    assert abs(first_min * 0.02 - r0) < 0.03 * r0, (first_min * 0.02, r0)

    # ... and matches FreeSpace in the far field (intensity in the central lobes)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        src = from_amp_phase(g, disk(g, 0.05))          # D = 0.1 mm, z = 200 mm = 13·D²/λ
        a = FreeSpace(200)(src)
    b = Fraunhofer(200, shape=g.shape, dx_mm=g.dx_mm)(src)
    m = (a.X ** 2 + a.Y ** 2) < 3.0 ** 2
    ov = np.dot(a.I[m], b.I[m]) ** 2 / (np.dot(a.I[m], a.I[m]) * np.dot(b.I[m], b.I[m]))
    assert ov > 0.99, ov

    # IdealFilter(rect): the impulse response is a sinc, 2B·sinc(2Bx) (B on the bins it keeps)
    d = grid((256, 256), 0.008)
    delta = np.zeros(d.shape, complex)
    delta[128, 128] = 1 / d.dx_mm ** 2                   # unit-area impulse
    h = IdealFilter(rect, half_width_x=5.0)(d.with_u(delta)).u[128].real
    n_bins = np.count_nonzero(np.abs(d.fx) <= 5.0)
    two_b = n_bins * (d.fx[1] - d.fx[0])                 # effective 2B of the kept bins
    x = d.x_mm
    near = np.abs(x) < 3 / two_b
    assert np.allclose(h[near], two_b ** 2 * np.sinc(two_b * x[near]), atol=0.03 * two_b ** 2)
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
