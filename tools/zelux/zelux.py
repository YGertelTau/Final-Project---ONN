"""
Thorlabs Zelux CS165CU1 camera: adapter around the Thorlabs Scientific Camera SDK
(thorlabs_tsi_sdk, from ThorCam's Scientific_Camera_Interfaces.zip).

The CS165CU1 is the COLOUR model: a Bayer (RGGB) filter sits on the sensor.  Frames
are returned RAW (no demosaicing, no white balance), which keeps pixel values linear in
intensity.  At 633 nm essentially only the red sites see the beam; use red_plane() or
bayer_mask() to select them.

Frames are (rows, cols) = (y, x) uint16 arrays holding 10-bit counts (0–1023).

    from zelux import ZeluxCamera
    with ZeluxCamera(exposure_us=2000) as cam:
        img = cam.snap()
"""

import os
import subprocess
import sys
import time

import numpy as np

THORCAM_DIR = r"C:\Program Files\Thorlabs\Scientific Imaging\ThorCam"
_HERE = os.path.dirname(os.path.abspath(__file__))
# latest frame for live_view.py (scratch/ is gitignored)
LIVE_PATH = os.path.join(_HERE, "..", "..", "scratch", "live", "latest.npz")

# FILTER_ARRAY_PHASE (tl_color_enums) → (row, col) of the RED site in each 2×2 cell
_RED_SITE = {0: (0, 0),   # BAYER_RED:          R G / G B
             1: (1, 1),   # BAYER_BLUE:         B G / G R
             2: (0, 1),   # GREEN_LEFT_OF_RED:  G R / B G
             3: (1, 0)}   # GREEN_LEFT_OF_BLUE: G B / R G


# ---------------------------------------------------------------------------
# Bayer helpers (pure numpy)
# ---------------------------------------------------------------------------

def bayer_mask(shape, color="R", phase=0):
    """Boolean mask of the sites of one colour ('R', 'G' or 'B') for a Bayer phase."""
    r0, c0 = _RED_SITE[int(phase)]
    rows = (np.arange(shape[0])[:, None] - r0) % 2
    cols = (np.arange(shape[1])[None, :] - c0) % 2
    if color == "R":
        return (rows == 0) & (cols == 0)
    if color == "B":
        return (rows == 1) & (cols == 1)
    if color == "G":
        return rows != cols
    raise ValueError("color must be 'R', 'G' or 'B'")


def red_plane(img, phase=0):
    """The red sites only, as a half-resolution image (pixel pitch 6.9 µm)."""
    r0, c0 = _RED_SITE[int(phase)]
    return img[r0::2, c0::2]


# ---------------------------------------------------------------------------
# Live view: the camera owner writes the latest frame to a file; live_view.py only reads it
# ---------------------------------------------------------------------------

def publish(img, path=LIVE_PATH, **meta):
    """Write img (+ meta) as the latest frame for live_view.py.  Never raises: a preview
    must not break a measurement (on Windows the replace fails while the viewer reads)."""
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        tmp = path + ".tmp"
        with open(tmp, "wb") as f:
            np.savez(f, img=np.asarray(img, dtype=np.float32), t=time.time(), **meta)
        os.replace(tmp, path)
    except OSError:
        pass


def start_live_view(path=LIVE_PATH):
    """Open the viewer window in its own process (it stays open after this program ends)."""
    # no inherited stdio: a viewer holding the tool's stdout pipe would hang `tool | grep`
    return subprocess.Popen([sys.executable, os.path.join(_HERE, "live_view.py"), path],
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL)


# ---------------------------------------------------------------------------
# Camera
# ---------------------------------------------------------------------------

class ZeluxCamera:
    """
    Software-triggered single-frame acquisition.

    Parameters
    ----------
    serial      : camera serial number; None = the only camera connected.
    exposure_us : exposure time in µs (40 … 26 843 432).
    gain        : raw gain index (0 … 480; 0 = lowest noise, linear).  See gain_db.
    black_level : sensor offset in counts (default 5, so dark noise isn't clipped at 0).
                  Always set: ThorCam's last setting persists in the camera.
    roi         : (x0, y0, x1, y1) inclusive pixel corners; None = full sensor.
                  x0, y0 must be even so the Bayer phase is unchanged.
    live_view   : open the live_view.py window and publish() each snap's red plane to it.
    """

    def __init__(self, serial=None, exposure_us=1000, gain=0, black_level=5,
                 roi=None, dll_dir=THORCAM_DIR, live_view=False):
        os.add_dll_directory(dll_dir)
        os.environ["PATH"] = dll_dir + os.pathsep + os.environ.get("PATH", "")
        from thorlabs_tsi_sdk.tl_camera import TLCameraSDK

        self._sdk = TLCameraSDK()
        self._cam = None
        self._armed = False
        try:
            found = self._sdk.discover_available_cameras()
            if not found:
                raise RuntimeError("no Thorlabs camera found (USB connected? ThorCam closed?)")
            if serial is None:
                if len(found) > 1:
                    raise RuntimeError(f"several cameras found {found}; pass serial=")
                serial = found[0]
            elif str(serial) not in found:
                raise RuntimeError(f"camera {serial} not found; available: {found}")
            self._cam = self._sdk.open_camera(str(serial))
            c = self._cam
            self.model, self.serial = c.model, c.serial_number
            self.bit_depth = c.bit_depth
            self.max_count = 2 ** self.bit_depth - 1
            self.pixel_um = c.sensor_pixel_width_um
            self.bayer_phase = int(c.color_filter_array_phase) if c.camera_sensor_type == 1 else None
            c.frames_per_trigger_zero_for_unlimited = 1
            c.gain = gain
            if black_level is not None:
                c.black_level = black_level
            self.exposure_us = exposure_us
            self.roi = roi
        except Exception:
            self.close()
            raise
        print(f"camera {self.model} #{self.serial} open", flush=True)
        self.live_view = live_view
        if live_view:
            start_live_view()

    # --- settings -------------------------------------------------------
    @property
    def exposure_us(self):
        return self._cam.exposure_time_us

    @exposure_us.setter
    def exposure_us(self, us):
        lo, hi = self._cam.exposure_time_range_us
        if not lo <= us <= hi:
            raise ValueError(f"exposure {us} µs outside [{lo}, {hi}]")
        self._cam.exposure_time_us = int(us)
        self._update_timeout()

    @property
    def gain(self):
        return self._cam.gain

    @gain.setter
    def gain(self, g):
        self._cam.gain = int(g)

    @property
    def gain_db(self):
        return self._cam.convert_gain_to_decibels(self._cam.gain)

    @property
    def roi(self):
        r = self._cam.roi
        return (r.upper_left_x_pixels, r.upper_left_y_pixels,
                r.lower_right_x_pixels, r.lower_right_y_pixels)

    @roi.setter
    def roi(self, roi):
        from thorlabs_tsi_sdk.tl_camera import ROI
        c = self._cam
        if roi is None:
            roi = (0, 0, c.sensor_width_pixels - 1, c.sensor_height_pixels - 1)
        x0, y0, x1, y1 = (int(v) for v in roi)
        if x0 % 2 or y0 % 2:
            raise ValueError("ROI origin (x0, y0) must be even to keep the Bayer phase")
        self._disarm()
        c.roi = ROI(x0, y0, x1, y1)
        self._update_timeout()

    @property
    def shape(self):
        return self._cam.image_height_pixels, self._cam.image_width_pixels

    def _update_timeout(self):
        # exposure + readout + margin
        ms = self._cam.exposure_time_us / 1000 + self._cam.frame_time_us / 1000 + 1000
        self._cam.image_poll_timeout_ms = int(ms)

    # --- acquisition ----------------------------------------------------
    def _arm(self):
        if not self._armed:
            self._cam.arm(2)
            self._armed = True

    def _disarm(self):
        if self._armed:
            self._cam.disarm()
            self._armed = False

    def snap(self, n_avg=1, retries=2):
        """
        One software-triggered frame (uint16, raw Bayer), or the float mean of n_avg
        frames.  Each frame is exposed after this call, so it shows what the SLM
        displayed at call time (plus whatever changes during the exposure).

        A frame that times out is retried up to `retries` times after re-arming the
        camera (an occasional frame was dropped during a 37-frame scan, 2026-12-10).
        self.dropped_frames counts the retries.
        """
        self._arm()
        frames = []
        for _ in range(n_avg):
            for attempt in range(retries + 1):
                self._cam.issue_software_trigger()
                f = self._cam.get_pending_frame_or_null()
                if f is not None:
                    break
                self.dropped_frames = getattr(self, "dropped_frames", 0) + 1
                self._disarm()
                self._arm()
            else:
                raise TimeoutError(
                    f"camera frame timed out {retries + 1} times. Is ThorCam (or another "
                    "program) running? It can hold the camera's image stream while this SDK "
                    "still opens the camera.")
            frames.append(np.copy(f.image_buffer).reshape(self.shape))
        img = frames[0] if n_avg == 1 else np.mean(frames, axis=0)
        if self.live_view:
            publish(red_plane(img, self.bayer_phase or 0), exposure_us=self.exposure_us,
                    roi=self.roi, max_count=self.max_count)
        return img

    def info(self):
        """Metadata to store with a measurement."""
        return {"camera": f"{self.model} #{self.serial}", "exposure_us": self.exposure_us,
                "gain": self.gain, "gain_db": round(self.gain_db, 2),
                "black_level": self._cam.black_level, "roi": self.roi,
                "bit_depth": self.bit_depth}

    # --- lifetime -------------------------------------------------------
    def close(self):
        """Disarm and dispose camera and SDK (the SDK can crash at exit otherwise)."""
        try:
            if self._cam is not None:
                self._disarm()
                self._cam.dispose()
        finally:
            self._cam = None
            if self._sdk is not None:
                self._sdk.dispose()
                self._sdk = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


class FakeCamera:
    """
    Simulated camera with the same interface as ZeluxCamera (snap, exposure_us,
    max_count, bayer_phase, shape, info).  scene_fn(shape) -> photon flux per µs at each
    pixel (float); the red/green/blue response is applied with a Bayer mosaic.
    """

    def __init__(self, scene_fn, shape=(1080, 1440), exposure_us=1000, dark=5.0,
                 read_noise=1.5, rgb_response=(1.0, 0.08, 0.02), seed=0):
        self.scene_fn, self._shape = scene_fn, shape
        self.exposure_us, self.dark, self.read_noise = exposure_us, dark, read_noise
        self.max_count, self.bit_depth, self.bayer_phase = 1023, 10, 0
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
