"""
The lab bench in simulation: an SLM followed by a lens and the Zelux camera in its focal plane.

Hardware scripts run unchanged against it, so a lab algorithm can be tested on the physics
before the optical table:

    from onn.sim_table.bench import FakeCamera
    from onn.sim_table.elements import SLM
    from onn.sim_table.bench import bench_scene
    slm = SLM(phase_depth=0.9)                      # a 10 % LUT error leaves 0th / −1 orders
    cam = FakeCamera(bench_scene(slm, f_mm=230), exposure_us=40)
    cal, _ = beam_steer.scan(slm, cam, settle_s=0)

elements.SLM has the surface the scripts use: `write_pattern(gray)` like MeadowlarkSLM and
`set_phase(phase)` like MeadowlarkHDMI, plus `shape` and `pattern`. bench_scene(...) is the
camera scene, built from sim-table's parts: a Gaussian beam → the SLM →
IdealFourierTransform sampled on the camera grid → |U|² in counts/µs. FakeCamera adds the Bayer filter, noise and saturation.

Model limits: an ideal thin lens at distance f, the SLM centred on the beam, no tilt or
rotation between SLM and camera axes (the lab has a few degrees), and no stray light.
The default f = 230 mm reproduces the steering gain beam_steer measured in the lab (~5200
camera px per cycle/SLM px).
"""

import numpy as np

from onn.lab_constants import CAMERA_MAX_COUNT, CAMERA_PITCH_UM, CAMERA_SHAPE
from onn.processing.field import from_amp_phase, gaussian, grid
from onn.processing.spots import bayer_mask
from onn.sim_table.elements import SLM
from onn.sim_table.ideal import IdealFourierTransform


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
    g = grid((window_px, window_px), slm.pitch_um * 1e-3)   # the SLM element crops to this window
    beam = from_amp_phase(g, gaussian(g, beam_w_mm))
    peak0 = (beam.u.real.sum() * g.dx_mm ** 2 / (g.wavelength_mm * f_mm)) ** 2   # |U(0)|², flat SLM
    p = cam_pitch_um * 1e-3

    def scene(shape):
        ax, ay = axis_px if axis_px is not None else (shape[1] // 2, shape[0] // 2)
        # camera pixel (col, row) sits at focal-plane (x, y) = ((col − ax)·p, (row − ay)·p)
        centre = ((shape[1] // 2 - ax) * p, (shape[0] // 2 - ay) * p)
        return flux * IdealFourierTransform(f_mm, shape, p, centre)(slm(beam)).I / peak0

    return scene


def steering_gain_px(f_mm=230.0, cam_pitch_um=CAMERA_PITCH_UM, slm_pitch_um=None, wavelength_nm=None):
    """Camera px per (cycle/SLM px) of grating: λf/(pitch_slm·pitch_cam). beam_steer's A ≈ this·I."""
    from onn.lab_constants import SLM_PITCH_UM, WAVELENGTH_NM
    slm_pitch_um = slm_pitch_um or SLM_PITCH_UM
    wavelength_nm = wavelength_nm or WAVELENGTH_NM
    return wavelength_nm * 1e-6 * f_mm / (slm_pitch_um * 1e-3 * cam_pitch_um * 1e-3)


class FakeCamera:
    """
    Simulated camera with the same interface as ZeluxCamera (snap, exposure_us,
    max_count, bayer_phase, shape, info).  scene_fn(shape) -> photon flux per µs at each
    pixel (float); the red/green/blue response is applied with a Bayer mosaic.
    """

    def __init__(self, scene_fn, shape=CAMERA_SHAPE, exposure_us=1000, dark=5.0,
                 read_noise=1.5, rgb_response=(1.0, 0.08, 0.02), seed=0):
        self.scene_fn, self._shape = scene_fn, shape
        self.exposure_us, self.dark, self.read_noise = exposure_us, dark, read_noise
        self.max_count, self.bit_depth, self.bayer_phase = CAMERA_MAX_COUNT, 10, 0
        self.gain = 0
        self.roi = None
        r, g, b = rgb_response
        self._resp = (r * bayer_mask(shape, "R") + g * bayer_mask(shape, "G")
                      + b * bayer_mask(shape, "B"))
        self._rng = np.random.default_rng(seed)

    @property
    def roi(self):
        return self._roi

    @roi.setter
    def roi(self, roi):
        """Like ZeluxCamera.roi: (x0, y0, x1, y1) inclusive, even origin; None = full."""
        if roi is None:
            roi = (0, 0, self._shape[1] - 1, self._shape[0] - 1)
        x0, y0, x1, y1 = (int(v) for v in roi)
        if x0 % 2 or y0 % 2:
            raise ValueError("ROI origin (x0, y0) must be even to keep the Bayer phase")
        self._roi = (max(0, x0), max(0, y0), min(self._shape[1] - 1, x1),
                     min(self._shape[0] - 1, y1))

    @property
    def shape(self):
        x0, y0, x1, y1 = self._roi
        return y1 - y0 + 1, x1 - x0 + 1

    def snap(self, n_avg=1):
        x0, y0, x1, y1 = self._roi
        crop = (slice(y0, y1 + 1), slice(x0, x1 + 1))
        frames = []
        for _ in range(n_avg):
            sig = (self.scene_fn(self._shape) * self._resp)[crop] * self.exposure_us
            img = self.dark + sig + self.read_noise * self._rng.standard_normal(sig.shape)
            # the real Zelux tops out at max_count − 1 (1022 for 10 bit)
            frames.append(np.clip(np.round(img), 0, self.max_count - 1).astype(np.uint16))
        return frames[0] if n_avg == 1 else np.mean(frames, axis=0)

    def info(self):
        return {"camera": "FakeCamera", "exposure_us": self.exposure_us}

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _selftest():
    slm = SLM(shape=(256, 256))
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
