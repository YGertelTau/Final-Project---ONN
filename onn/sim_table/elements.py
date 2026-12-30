"""
Physical parts of an optical setup. Each is an element: a callable Field -> Field, defined in
physical units, that takes its grid from the field it receives. Compose them with System:

    setup = System(slm, FreeSpace(100), Lens(200, aperture_mm=10), Aperture(0.3), FreeSpace(200))
    u_out = setup(u_in)          # setup.show(u_in) plots every plane
    img   = Camera().capture(u_out)

These model what is on the table. Closed-form shortcuts of whole subsystems (an ideal 2f
Fourier transform, an ideal 4f filter, the Fresnel and Fraunhofer approximations) are in
ideal.py; ideal.compare puts the two side by side.

New part: subclass Mask and define transmittance(g) for anything thin (it acts where it
sits, u·t), or Element with __call__ for anything else. Add a check to _selftest.
"""

import warnings

import numpy as np

from onn.lab_constants import (CAMERA_MAX_COUNT, CAMERA_PITCH_UM, CAMERA_SHAPE, SLM_BITS,
                               SLM_PITCH_UM, SLM_SHAPE, SLM_GRAY_SIGN)
from onn.processing.field import disk, quadratic, resample
from onn.sim_table.ops import _invert, convolve_h, propagate

_LEVELS = 2 ** SLM_BITS


def gray_to_phase(gray, depth=1.0):
    """Phase (radians, slmsuite convention) the SLM shows for these gray levels; the real
    SLM's set_phase maps it back to exactly these grays. depth < 1: a LUT short of 2π."""
    return SLM_GRAY_SIGN * (2 * np.pi * depth / _LEVELS) * (np.asarray(gray, float) + 1)


class Element:
    """Base: a callable Field -> Field whose repr lists its parameters."""

    def __call__(self, u):
        raise NotImplementedError

    def __repr__(self):
        params = ", ".join(f"{k}={v:g}" if isinstance(v, (int, float)) else f"{k}={v!r}"
                           for k, v in vars(self).items() if not k.startswith("_"))
        return f"{type(self).__name__}({params})"


class FreeSpace(Element):
    """
    Propagation by z through free space: the exact scalar solution (angular spectrum, the
    same physics as Rayleigh–Sommerfeld). FFT-based, so the frame is periodic: light that
    spreads past the edge comes back in on the other side. That is right for a periodic field
    (an infinite grating) and an artifact for a finite beam: pad the field. It warns when
    more than 1 % of the spectrum is past the frequency whose light can leave the frame.
    """

    def __init__(self, z_mm):
        self.z_mm = z_mm

    def __call__(self, u):
        if not self.z_mm:
            return u
        # light at frequency f moves λ·z·f sideways: past half the frame it wraps
        f_lim = min(u.shape) * u.dx_mm / (2 * u.wavelength_mm * abs(self.z_mm))
        P = np.abs(u.spectrum()) ** 2
        outside = P[u.FX ** 2 + u.FY ** 2 > f_lim ** 2].sum() / max(P.sum(), 1e-300)
        if outside > 0.01:
            warnings.warn(f"{self!r}: {outside:.0%} of the light can travel past the frame edge "
                          "and wraps around (right only for a periodic field); pad the field",
                          stacklevel=2)
        return propagate(u, self.z_mm)


class Mask(Element):
    """A thin element: u_out = u · t(x, y). Mask(fn, **p) uses t = fn(grid, **p)."""

    def __init__(self, fn=None, **params):
        self._fn, self.params = fn, params
        if fn is not None:
            self.fn = fn.__name__

    def transmittance(self, g):
        return self._fn(g, **self.params)

    def __call__(self, u):
        return u * self.transmittance(u)


class Aperture(Mask):
    """A circular iris: clear inside radius_mm, opaque outside."""

    def __init__(self, radius_mm, x0_mm=0.0, y0_mm=0.0):
        self.radius_mm, self.x0_mm, self.y0_mm = radius_mm, x0_mm, y0_mm

    def transmittance(self, g):
        return disk(g, self.radius_mm, self.x0_mm, self.y0_mm)


class Slit(Mask):
    """A slit along y: clear for |x − x0| ≤ half_width_mm."""

    def __init__(self, half_width_mm, x0_mm=0.0):
        self.half_width_mm, self.x0_mm = half_width_mm, x0_mm

    def transmittance(self, g):
        return (np.abs(g.X - self.x0_mm) <= self.half_width_mm).astype(float)


class Lens(Mask):
    """
    A thin lens of focal length f (> 0 converging), clipped to a clear aperture.
    aperture_mm is its RADIUS, not the catalogue diameter: a Ø1" lens is about 11.4
    (None: unlimited). The quadratic phase must be sampled: its local frequency
    r/(λf) has to stay under 1/(2·dx); it warns when the lens is wider than that.
    """

    def __init__(self, f_mm, aperture_mm=None):
        self.f_mm, self.aperture_mm = f_mm, aperture_mm

    def transmittance(self, g):
        r_max = self.aperture_mm or np.hypot(g.x_mm[0], g.y_mm[0])
        r_ok = g.wavelength_mm * abs(self.f_mm) / (2 * g.dx_mm)
        if r_max > r_ok:
            warnings.warn(f"{self!r}: the lens phase aliases beyond r = {r_ok:.2f} mm on this "
                          "grid; use a finer grid, a smaller aperture or a longer f", stacklevel=3)
        half = min(abs(g.x_mm[0]), abs(g.y_mm[0]))
        if self.aperture_mm and self.aperture_mm > half:
            warnings.warn(f"{self!r}: the aperture is wider than the frame (half-width {half:.2f} mm), "
                          "so the frame clips the lens; use a bigger grid if light reaches it",
                          stacklevel=3)
        t = np.exp(1j * quadratic(g, self.f_mm))
        return t if self.aperture_mm is None else t * disk(g, self.aperture_mm)


class SLM(Mask):
    """
    A phase-only SLM with the hardware's surface: write_pattern(gray) like MeadowlarkSLM,
    set_phase(radians) like MeadowlarkHDMI, and the phase it shows. Gray ↔ phase follows the
    hardware (lab_constants.SLM_GRAY_SIGN), so a gray bitmap made for the real SLM shows the
    same phase here. phase_depth < 1 models a
    LUT that only reaches phase_depth·2π. As an element it applies e^{jφ}, centred on the
    field; light outside the SLM area is lost. The field's pitch must be the SLM's or finer
    (e.g. 4 µm for an object with features below the SLM pixel): each field pixel then shows
    the phase of the SLM pixel it lies on.

    incidence_deg: the beam meets the SLM at this angle, tilted about the y axis (in the x–z
    plane), and leaves along the specular reflection, which is the axis of what follows.
    The field is then in the plane across that axis, where the SLM's x is seen shortened by
    cos θ: the pattern is resampled there (nearest SLM pixel), so a grating's frequency is
    1/(period·cos θ). A round beam stays round (in and out at the same angle).
    shortcut: ignores the ±w·sin θ depth across the beam and the LC's angle-dependent
    retardance (both ≪ 1 % at a few degrees).
    """

    def __init__(self, shape=SLM_SHAPE, pitch_um=SLM_PITCH_UM, phase_depth=1.0, incidence_deg=0.0):
        self.shape = tuple(shape)
        self.pitch_um = pitch_um
        self.phase_depth = phase_depth
        self.incidence_deg = incidence_deg
        self.pattern = np.zeros(self.shape, np.uint16)

    def write_pattern(self, gray):
        gray = np.asarray(gray)
        if gray.shape != self.shape:
            raise ValueError(f"pattern shape {gray.shape} != SLM shape {self.shape}")
        if gray.min() < 0 or gray.max() >= _LEVELS:           # as MeadowlarkSLM.write_pattern
            raise ValueError(f"gray levels must be in 0..{_LEVELS - 1}")
        self.pattern = gray.astype(np.uint16)

    def set_phase(self, phase, settle=False):
        """Radians → gray, wrapped, with the real SLM's gray ↔ phase convention (see phase)."""
        # slmsuite's exact steps (float32 phase, round, −1, wrap), so gray matches the real SLM
        k = np.rint(np.asarray(phase, np.float32) * (SLM_GRAY_SIGN * _LEVELS / (2 * np.pi))) - 1
        self.write_pattern(np.mod(k, _LEVELS).astype(np.uint16))

    @property
    def phase(self):
        """Gray k shows SLM_GRAY_SIGN·2π·phase_depth·(k+1)/1024: the hardware convention."""
        return gray_to_phase(self.pattern, self.phase_depth)

    def transmittance(self, g):
        r = g.dx_mm / (self.pitch_um * 1e-3)
        if r > 1 + 1e-9:
            raise ValueError(f"field pitch {g.dx_mm * 1e3:g} µm > SLM pitch {self.pitch_um:g} µm")
        # the SLM pixel each field pixel lies on (centres aligned); x shortened by cos θ
        stretch = (r, r / np.cos(np.radians(self.incidence_deg)))
        idx = [m // 2 + np.floor((np.arange(n) - n // 2) * s + 0.5).astype(int)
               for n, m, s in zip(g.shape, self.shape, stretch)]
        ok = [(i >= 0) & (i < m) for i, m in zip(idx, self.shape)]
        t = np.zeros(g.shape, complex)       # outside the SLM: no light
        t[np.ix_(*ok)] = np.exp(1j * gray_to_phase(self.pattern[np.ix_(idx[0][ok[0]], idx[1][ok[1]])],
                                                   self.phase_depth))
        return t

    def __repr__(self):
        return (f"SLM(shape={self.shape}, pitch_um={self.pitch_um:g}, phase_depth={self.phase_depth:g}"
                + (f", incidence_deg={self.incidence_deg:g})" if self.incidence_deg else ")"))


class System(Element):
    """
    Parts in the order light meets them. A System is an element, so systems nest.
    `parts` is a plain list: edit it to swap a part.

    light: "coherent" (a laser, the default): fields go through the parts and interfere.
    "incoherent" (a lamp): object points don't interfere, so the PSF acts on intensities,
        I_out = |s|² * I_in,   s = the parts' response to one lit object pixel.
    Then the system must image (its input is the object, its output the image, on the pitch
    |M|·dx, shift-invariant), or it raises. Each pixel is an independent emitter, at the
    field's one wavelength; only u.I counts. The output's .I is the image and its phase (0)
    means nothing, so an incoherent System ends the light path: next is show or Camera.
    """

    def __init__(self, *parts, light="coherent"):
        self.parts, self.light = list(parts), light

    def __call__(self, u):
        if self.light == "incoherent":
            return self._incoherent(u)
        if self.light != "coherent":
            raise ValueError(f'light must be "coherent" or "incoherent", got {self.light!r}')
        return self._coherent(u)

    def _coherent(self, u):
        for p in self.parts:
            u = p(u)
        return u

    def _incoherent(self, u):
        cy, cx = u.shape[0] // 2, u.shape[1] // 2
        ky, kx = u.shape[0] // 8, u.shape[1] // 8

        def response(row, col):              # intensity from one lit object pixel
            point = np.zeros(u.shape)
            point[row, col] = 1
            return self._coherent(u.with_u(point))

        psf = response(cy, cx)
        off = response(cy + ky, cx + kx).I   # a second point tells upright from inverted
        if psf.shape != u.shape:
            raise ValueError(f"incoherent light: output shape {psf.shape} != input shape {u.shape}")
        err = {s: np.abs(off - np.roll(psf.I, (s * ky, s * kx), (0, 1))).sum() for s in (1, -1)}
        side = min(err, key=err.get)
        if err[side] > 0.1 * psf.I.sum():
            raise ValueError("incoherent light: the parts don't image their input shift-invariantly "
                             "onto the pitch |M|·dx (a point an eighth of the frame off centre "
                             "doesn't give the shifted PSF). If FreeSpace warns that light wraps: "
                             "one pixel's light needs N > λf/dx² pixels, or use IdealFourierTransform")
        obj = psf.with_u(u.I if side == 1 else _invert(u.I))
        image = convolve_h(obj, psf.I / psf.dx_mm ** 2)              # Σ over object pixels
        return image.with_u(np.sqrt(np.maximum(image.u.real, 0)))    # FFT rounding dips below 0

    def trace(self, u):
        """[(label, field)] for the input and after every part. With incoherent light only the
        input and the image: the PSF describes the whole system, not the planes inside it."""
        if self.light == "incoherent":
            return [("input", u), ("image", self(u))]
        planes = [("input", u)]
        for p in self.parts:
            u = p(u)
            planes.append((f"after {p!r}", u))
        return planes

    def show(self, u, **kw):
        """view.show of every plane (x_max_mm=, f_max= zoom). Returns the figure."""
        from onn.sim_table.view import show
        labels, fields = zip(*self.trace(u))
        return show(*fields, titles=list(labels), **kw)

    def __repr__(self):
        light = "" if self.light == "coherent" else f"    light={self.light!r},\n"
        return "System(\n" + "".join(f"    {p!r},\n" for p in self.parts) + light + ")"


class Camera:
    """
    A camera: intensity sampled on its pixel grid, in counts, clipped at max_count.
    counts = gain · I · pixel area, so with gain = 1 the total counts equal the field's power
    while nothing saturates. center_mm is the field point the sensor centre sees.
    Not an element: it ends the light path.
    shortcut: point-samples I (bilinear), no pixel integration, Bayer filter or noise;
    bench.FakeCamera + bench.bench_scene model those for the lab scripts.
    """

    def __init__(self, shape=CAMERA_SHAPE, pitch_um=CAMERA_PITCH_UM, gain=1.0,
                 max_count=CAMERA_MAX_COUNT, center_mm=(0.0, 0.0)):
        self.shape, self.pitch_um, self.gain = tuple(shape), pitch_um, gain
        self.max_count, self.center_mm = max_count, center_mm

    def capture(self, u):
        p = self.pitch_um * 1e-3
        I = resample(u.with_u(u.I), self.shape, p, self.center_mm).u.real
        return np.clip(self.gain * I * p ** 2, 0, self.max_count)

    def pixel_of(self, x_mm, y_mm):
        """(col, row) of the pixel that sees field point (x, y)."""
        p = self.pitch_um * 1e-3
        return ((x_mm - self.center_mm[0]) / p + self.shape[1] // 2,
                (y_mm - self.center_mm[1]) / p + self.shape[0] // 2)

    __repr__ = Element.__repr__


def _selftest():
    from onn.processing.field import from_amp_phase, gaussian, grid, tilt
    from onn.processing.masks import blazed

    g = grid((128, 128), SLM_PITCH_UM * 1e-3)
    beam = from_amp_phase(g, gaussian(g, 0.2))

    # thin parts: an iris passes the analytic Gaussian fraction; a Mask(fn) is the same thing
    a = Aperture(0.1)(beam)
    assert np.isclose(a.power / beam.power, 1 - np.exp(-2 * 0.1 ** 2 / 0.2 ** 2), rtol=0.05)
    assert np.allclose(Mask(disk, radius_mm=0.1)(beam).u, a.u)
    assert np.isclose(Slit(1.0)(beam).power, beam.power)
    assert "radius_mm=0.1" in repr(Aperture(0.1))

    # FreeSpace z = 0 is the identity; z then −z returns the field
    assert FreeSpace(0)(beam) is beam
    assert np.allclose(FreeSpace(-20)(FreeSpace(20)(beam)).u, beam.u, atol=1e-9)
    # a wide, short frame: a beam tilted in y wraps through the short side, and is warned
    wide_g = grid((64, 1024), 0.008)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        FreeSpace(30)(from_amp_phase(wide_g, gaussian(wide_g, 0.05), tilt(wide_g, 0, 20.0)))
        assert any("wraps around" in str(x.message) for x in w)

    # a lens focuses a Gaussian beam to its waist at f/(1 + (f/zR)²) (= f only when the
    # Rayleigh range zR = πw²/λ ≫ f; here zR ≈ 790 mm so the focus sits ~38 mm short of f)
    f = 300.0
    big = grid((256, 256), 0.008)
    b = from_amp_phase(big, gaussian(big, 0.4))
    zR = np.pi * 0.4 ** 2 / big.wavelength_mm
    zs = np.arange(240.0, 300.0, 2.0)
    z_peak = zs[np.argmax([System(Lens(f), FreeSpace(z))(b).I.max() for z in zs])]
    assert abs(z_peak - f / (1 + (f / zR) ** 2)) <= 2, z_peak
    with warnings.catch_warnings(record=True) as w:   # f = 20 mm aliases on an 8 µm grid
        warnings.simplefilter("always")
        Lens(20.0)(b)
        assert any("aliases" in str(x.message) for x in w)
        Lens(300.0, aperture_mm=1.5)(b)                  # 2 mm frame: a 1.5 mm radius is clipped
        assert any("wider than the frame" in str(x.message) for x in w)

    # System: nesting equals the flat chain; trace has one plane per part
    flat_sys = System(Aperture(0.3), FreeSpace(50), Lens(200))
    nested = System(System(Aperture(0.3), FreeSpace(50)), Lens(200))
    assert np.allclose(flat_sys(beam).u, nested(beam).u)
    assert len(flat_sys.trace(beam)) == 4

    # incoherent light = the average of coherent images over random object phases, inverted
    # through one 4f and upright through two
    from onn.sim_table.ideal import IdealFourierTransform
    c, ft = grid((128, 128), 0.02), IdealFourierTransform(100.0)
    four_f = [ft, Aperture(0.4), ft]
    bar = from_amp_phase(c, disk(c, 0.15, x0_mm=0.2, y0_mm=-0.1), tilt(c, 3.0))
    rng = np.random.default_rng(0)
    for parts in (four_f, four_f + four_f):
        mean = np.mean([System(*parts)(bar * np.exp(2j * np.pi * rng.random(c.shape))).I
                        for _ in range(1000)], axis=0)
        img = System(*parts, light="incoherent")(bar)
        assert np.linalg.norm(img.I - mean) < 0.05 * np.linalg.norm(mean), len(parts)
    # a real 4f gives the same image, on a frame wide enough for one pixel's light (N > λf/dx²)
    c = grid((256, 256), 0.02)
    bar = from_amp_phase(c, disk(c, 0.15, x0_mm=0.2, y0_mm=-0.1))
    half = [FreeSpace(100), Lens(100), FreeSpace(100)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        img = System(*half, Aperture(0.4), *half, light="incoherent")(bar)
    ideal = System(*four_f, light="incoherent")(bar)
    assert np.linalg.norm(img.I - ideal.I) < 0.03 * np.linalg.norm(ideal.I)
    # two points at Rayleigh's distance 0.61·λf/R dip by 26.5 % between them; the same pair,
    # coherent and in phase, merges into one peak
    p, R, k = grid((1024, 1024), 0.008), 2.0, 6          # k: half the distance, in px
    f_r = 2 * k * p.dx_mm * R / (0.61 * p.wavelength_mm)
    pair = np.zeros(p.shape)
    pair[512, [512 - k, 512 + k]] = 1
    ft = IdealFourierTransform(f_r)
    I = System(ft, Aperture(R), ft, light="incoherent")(p.with_u(pair)).I[512]
    assert abs(I[512] / I[512 - k] - 0.735) < 0.01, I[512] / I[512 - k]
    I = System(ft, Aperture(R), ft)(p.with_u(pair)).I[512]
    assert I[512] > I[512 - k]
    # refused: an image magnified by 2 on an unchanged pitch, and an unknown light
    twice = [FreeSpace(150), Lens(100), Aperture(0.4), FreeSpace(300)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for bad in (System(*twice, light="incoherent"), System(*twice, light="lamp")):
            try:
                bad(c)
            except ValueError:
                continue
            assert False, f"{bad!r} must raise"

    # SLM: set_phase → phase round-trips to a gray level; a short LUT leaves a 0th order;
    # the field must be on the SLM pitch; outside the SLM area there is no light
    slm = SLM(shape=(128, 128))
    phi = blazed(g, 16)
    slm.set_phase(phi)
    err = np.angle(np.exp(1j * (slm.phase - phi)))
    assert np.abs(err).max() <= np.pi / _LEVELS + 1e-12
    flat_u = from_amp_phase(g, 1.0)
    P = np.abs(slm(flat_u).spectrum()) ** 2
    assert P[64, 64] / P.sum() < 1e-6
    slm.phase_depth = 0.8
    P = np.abs(slm(flat_u).spectrum()) ** 2
    assert P[64, 64] / P.sum() > 0.03
    try:
        slm(from_amp_phase(grid((128, 128), 0.01), 1.0))
        assert False, "a field coarser than the SLM must raise"
    except ValueError:
        pass
    # a field at half the SLM pitch: SLM pixels cover 2×2 field pixels, the grating keeps
    # its frequency 1/(16·p)
    slm.phase_depth = 1.0
    g_fine = grid((256, 256), g.dx_mm / 2)
    t = slm.transmittance(g_fine)
    assert np.allclose(t[1:-1:2], t[2::2]) and np.allclose(t[:, 1:-1:2], t[:, 2::2])
    P = (np.abs(slm(from_amp_phase(g_fine, 1.0)).spectrum()) ** 2).sum(axis=0)
    assert np.isclose(g_fine.fx[np.argmax(P)], 1 / (16 * g.dx_mm))
    wide = slm(from_amp_phase(grid((256, 256), g.dx_mm), 1.0))
    assert np.isclose(wide.power, flat_u.power)
    # incidence θ: across the reflected axis the 16 px grating has frequency 1/(16·p·cos θ)
    tilted = SLM(shape=(16, 4096), incidence_deg=30.0)
    g2 = grid((16, 2048), g.dx_mm)
    tilted.set_phase(blazed(grid(tilted.shape, g.dx_mm), 16))
    P = (np.abs(tilted(from_amp_phase(g2, 1.0)).spectrum()) ** 2).sum(axis=0)
    fx_want = 1 / (16 * g.dx_mm * np.cos(np.radians(30)))      # 9.02/mm (7.81 at normal incidence)
    assert abs(g2.fx[np.argmax(P)] - fx_want) <= g2.fx[1] - g2.fx[0], g2.fx[np.argmax(P)]

    # Camera: counts sum to the power (gain 1, no saturation); a tilted beam's focus lands on
    # the predicted pixel, x = λ·f·fx
    fx = 3.0
    g4 = grid((512, 512), 0.008)                   # 4 mm frame: the spot at 0.57 mm stays inside
    spot = System(Lens(f), FreeSpace(f))(from_amp_phase(g4, gaussian(g4, 0.4), tilt(g4, fx)))
    cam = Camera(shape=(400, 700), max_count=np.inf)
    img = cam.capture(spot)
    assert np.isclose(img.sum(), spot.power, rtol=0.02), (img.sum(), spot.power)
    iy, ix = np.unravel_index(np.argmax(img), img.shape)
    px, py = cam.pixel_of(g4.wavelength_mm * f * fx, 0.0)
    assert abs(ix - px) <= 2 and abs(iy - py) <= 1, (ix, iy, px, py)
    assert Camera(gain=1e9, max_count=10).capture(spot).max() == 10       # saturates
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
