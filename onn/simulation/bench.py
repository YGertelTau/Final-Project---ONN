"""
The lab bench in simulation: an SLM followed by a lens and the Zelux camera in its focal plane.

Hardware scripts run unchanged against it, so a lab algorithm can be tested on the physics
before the optical table:

    from onn.hardware.zelux import FakeCamera
    from onn.simulation.bench import SimSLM, bench_scene
    slm = SimSLM(phase_depth=0.9)                    # a 10 % LUT error leaves 0th / −1 orders
    cam = FakeCamera(bench_scene(slm, f_mm=230), exposure_us=40)
    cal, _ = beam_steer.scan(slm, cam, settle_s=0)

SimSLM has the surface the scripts use: `write_pattern(gray)` like MeadowlarkSLM and
`set_phase(phase)` like MeadowlarkHDMI, plus `shape` and `pattern`. bench_scene(...) is the
camera scene: SLM phase → Gaussian illumination → fourier_lens_on the camera grid → |U|²
in counts/µs. FakeCamera adds the Bayer filter, noise and saturation.

Model limits: an ideal thin lens at distance f, the SLM centred on the beam, no tilt or
rotation between SLM and camera axes (the lab has a few degrees), and no stray light.
The default f = 230 mm reproduces the steering gain beam_steer measured in the lab (~5200
camera px per cycle/SLM px).
"""

import numpy as np

from onn.lab_constants import CAMERA_PITCH_UM, SLM_BITS, SLM_SHAPE
from onn.processing.field import from_amp_phase, from_slm, gaussian
from onn.simulation.systems import fourier_lens_on

_LEVELS = 2 ** SLM_BITS


class SimSLM:
    """A phase-only SLM. phase_depth < 1 models a LUT that reaches only phase_depth·2π."""

    def __init__(self, shape=SLM_SHAPE, phase_depth=1.0):
        self.shape = tuple(shape)
        self.phase_depth = phase_depth
        self.pattern = np.zeros(self.shape, np.uint16)

    def write_pattern(self, gray):
        gray = np.asarray(gray)
        if gray.shape != self.shape:
            raise ValueError(f"pattern shape {gray.shape} != SLM shape {self.shape}")
        self.pattern = gray

    def set_phase(self, phase, settle=False):
        """Radians → gray, wrapped (sign convention: gray increases with phase)."""
        frac = np.mod(np.asarray(phase, float), 2 * np.pi) / (2 * np.pi)
        self.write_pattern(np.round(frac * _LEVELS).astype(np.uint16) % _LEVELS)

    @property
    def phase(self):
        return self.pattern * (2 * np.pi * self.phase_depth / _LEVELS)


def bench_scene(slm, f_mm=230.0, beam_w_mm=1.0, axis_px=None, flux=12.0, window_px=384,
                cam_pitch_um=CAMERA_PITCH_UM):
    """
    Camera scene for FakeCamera: the focal-plane intensity of the SLM field, in counts/µs.

    beam_w_mm : 1/e² radius of the Gaussian beam on the SLM (centred)
    axis_px   : camera pixel (x, y) where the optical axis (0th order) lands; default centre
    flux      : counts/µs at the 0th-order peak with a flat SLM
    window_px : SLM pixels simulated around the beam (the rest is dark); keep it above
                ~6·beam_w/pitch so the beam is not clipped
    """
    rows, cols = slm.shape
    h = window_px // 2
    win = (slice(rows // 2 - h, rows // 2 + h), slice(cols // 2 - h, cols // 2 + h))
    g = from_slm(np.zeros((2 * h, 2 * h)))
    A = gaussian(g, beam_w_mm)
    lam_f = g.wavelength_mm * f_mm
    peak0 = (A.sum() * g.dx_mm ** 2 / lam_f) ** 2          # |U(0)|² for a flat SLM
    p = cam_pitch_um * 1e-3

    def scene(shape):
        u = from_amp_phase(g, A, slm.phase[win])
        ax, ay = axis_px if axis_px is not None else (shape[1] // 2, shape[0] // 2)
        # camera pixel (col, row) sits at focal-plane (x, y) = ((col − ax)·p, (row − ay)·p)
        centre = ((shape[1] // 2 - ax) * p, (shape[0] // 2 - ay) * p)
        return flux * fourier_lens_on(u, f_mm, shape, p, centre).I / peak0

    return scene


def steering_gain_px(f_mm=230.0, cam_pitch_um=CAMERA_PITCH_UM, slm_pitch_um=None, wavelength_nm=None):
    """Camera px per (cycle/SLM px) of grating: λf/(pitch_slm·pitch_cam). beam_steer's A ≈ this·I."""
    from onn.lab_constants import SLM_PITCH_UM, WAVELENGTH_NM
    slm_pitch_um = slm_pitch_um or SLM_PITCH_UM
    wavelength_nm = wavelength_nm or WAVELENGTH_NM
    return wavelength_nm * 1e-6 * f_mm / (slm_pitch_um * 1e-3 * cam_pitch_um * 1e-3)


def _selftest():
    slm = SimSLM(shape=(256, 256))
    scene = bench_scene(slm, f_mm=230.0, beam_w_mm=0.4, axis_px=(60, 40), window_px=256)
    shape = (120, 160)

    # flat SLM: the 0th order lands on axis_px with the requested peak flux
    img = scene(shape)
    iy, ix = np.unravel_index(np.argmax(img), shape)
    assert (ix, iy) == (60, 40) and np.isclose(img.max(), 12.0, rtol=1e-6), (ix, iy, img.max())

    # a blazed grating of fx cycles/SLM px moves the spot by steering_gain·fx camera px (+x)
    fx = 4 / 256                                         # tiles the simulated window
    slm.set_phase(2 * np.pi * fx * np.arange(256)[None, :] * np.ones((256, 1)))
    img = scene(shape)
    iy, ix = np.unravel_index(np.argmax(img), shape)
    assert iy == 40 and abs(ix - (60 + steering_gain_px(230.0) * fx)) <= 1, ix

    # a partial LUT depth leaves light in the 0th order
    slm.phase_depth = 0.8
    assert scene(shape)[40, 60] > 0.02 * 12.0
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
