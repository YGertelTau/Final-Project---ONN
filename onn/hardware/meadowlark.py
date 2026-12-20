"""
Minimal ctypes adapter for the Meadowlark 1920×1200 HDMI SLM (Blink SDK 1.1.4.124),
providing what slm_lut.run_calibration needs: write_pattern(), lut_name(),
temperature(), plus safe LUT switching.

Follows the SDK quirks in equipment_setup/slm/README.md:
  - DLL loaded from the SDK folder (it needs its sibling DLLs).
  - Refuses to run in the SDK's silent simulation mode (GetSLMFound() != 1).
  - Strings returned by the SDK are 8-bit, despite wchar_t* in the header.
  - Get_SLMTemp returns double.
  - Load_lut(board, path) is verified by reading GetLUTFileName back.
  - 10-bit images go as RGBA with R = bits 9..2, B = bits 1..0 (channel 0 = red).

Tested on the lab SLM on 2026-12-06: open/close, LUT load and read-back, linear_lut()
(restores the factory LUT, also after an exception), write_pattern.  Each Load_lut takes
~29 s; Write_image blocks ~16.8 ms (one 60 Hz frame).  The display index is counted
excluding the primary monitor; the SLM's display name is just 'Display 1'.  Which index is
the SLM depends on the PC's monitors: default_display() ($ONN_SLM_DISPLAY overrides it).

    from meadowlark import MeadowlarkSLM
    with MeadowlarkSLM() as slm:              # loads default_lut() (factory unless $ONN_SLM_LUT)
        with slm.linear_lut():                # linear LUT, previous LUT restored after
            dg, I = run_calibration(slm, measure_fn, out_csv="Raw0.csv")
"""

import contextlib
import ctypes
import os
import time

import numpy as np

BLINK_DIR = r"C:\Program Files\Meadowlark Optics\Blink 1920 HDMI"
SDK_DIR = os.path.join(BLINK_DIR, "SDK")
LUT_DIR = os.path.join(BLINK_DIR, "LUT Files")
FACTORY_LUT = os.path.join(LUT_DIR, "slm8125_at635.lut")
LINEAR_LUT = os.path.join(LUT_DIR, "19x12_10bit_linearVoltage.lut")


def default_lut():
    """
    The LUT the tools load when opening the SLM: $ONN_SLM_LUT if set, else the factory
    LUT.  One setting for every tool, e.g. to try a custom LUT:
        $env:ONN_SLM_LUT = "C:\\...\\equipment_setup\\slm\\lut\\slm8125_at633.lut"
    """
    return os.environ.get("ONN_SLM_LUT") or FACTORY_LUT


# SDK display index of the SLM (counted excluding the primary monitor).  On 2026-12-20 a ghost
# 'MEADOWLARK' display on the Microsoft Basic Display Driver appeared as index 0 and the SLM
# (on the NVIDIA card) became index 1; the ghost was disconnected the same day.  If it comes
# back (the SLM then shows the desktop), set $ONN_SLM_DISPLAY = 1.
SLM_DISPLAY = 0


def default_display():
    """The SDK display index the tools draw on: $ONN_SLM_DISPLAY if set, else SLM_DISPLAY."""
    return int(os.environ.get("ONN_SLM_DISPLAY", SLM_DISPLAY))


class MeadowlarkSLM:
    def __init__(self, display=None, board=0, lut="default", sdk_dir=SDK_DIR):
        """display: SDK display index, None = default_display().
        lut: path to load on open; "default" = default_lut(); None = leave as is."""
        display = default_display() if display is None else display
        self.board, self.display = board, display
        os.add_dll_directory(sdk_dir)
        lib = ctypes.CDLL(os.path.join(sdk_dir, "Blink_C_wrapper.dll"))
        lib.Get_SLMTemp.restype = ctypes.c_double
        lib.Get_SLMVCom.restype = ctypes.c_double
        lib.Load_lut.argtypes = [ctypes.c_int, ctypes.c_char_p]
        lib.Write_image.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_ubyte), ctypes.c_int]
        lib.CloseRenderWindow.restype = None
        self._lib = lib
        self._open = False

        print(f"opening the SLM (display {display}) ...", flush=True)
        lib.Create_SDK()
        self._open = True
        try:
            if lib.GetSLMFound() != 1:
                raise RuntimeError("SLM display not found: the SDK fell back to simulation mode")
            if lib.GetNumCOMsFound() < 1:
                raise RuntimeError("SLM controller USB/COM connection not found")
            self.height, self.width = lib.Get_Height(), lib.Get_Width()
            if lib.Get_Depth(board) != 10:
                raise RuntimeError(f"expected a 10-bit controller, got {lib.Get_Depth(board)}")
            if lib.GetChannel(board) != 0:
                raise RuntimeError("controller channel is not 0 (red); RGBA packing assumes red")
            lib.CreateRenderWindow(display)
            if lut == "default":
                lut = default_lut()
                if lut != FACTORY_LUT:
                    print(f"SLM LUT from ONN_SLM_LUT: {lut}", flush=True)
            if lut is not None:
                self.load_lut(lut)
        except Exception:
            self.close()
            raise

    # --- info -------------------------------------------------------------
    def _string(self, fn, *args):
        buf = ctypes.create_string_buffer(512)
        fn(*args, buf)
        return buf.value.decode("ascii", errors="replace")

    def lut_name(self):
        return self._string(self._lib.GetLUTFileName, self.board)

    def temperature(self):
        return float(self._lib.Get_SLMTemp(self.board))

    # --- LUT --------------------------------------------------------------
    def load_lut(self, path):
        if not os.path.isfile(path):
            raise FileNotFoundError(path)
        print(f"loading LUT {os.path.basename(path)} (~30 s) ...", flush=True)
        t0 = time.time()
        rc = self._lib.Load_lut(self.board, os.fspath(path).encode("ascii"))
        loaded = self.lut_name()
        if os.path.basename(loaded).lower() != os.path.basename(path).lower():
            raise RuntimeError(f"Load_lut({path!r}) returned {rc}; controller reports {loaded!r}")
        print(f"  LUT loaded ({time.time() - t0:.0f} s)", flush=True)

    @contextlib.contextmanager
    def using_lut(self, path, restore=None):
        """
        Context manager: `path` loaded inside the block; afterwards (even after an error)
        `restore`, by default the LUT that was loaded before.  Each switch takes ~30 s.
        """
        prev = restore or self.lut_name()
        self.load_lut(path)
        try:
            yield self
        finally:
            self.load_lut(prev)

    def linear_lut(self, linear=LINEAR_LUT, restore=None):
        """Context manager: linear LUT inside the block, the previous LUT afterwards."""
        return self.using_lut(linear, restore)

    # --- display ----------------------------------------------------------
    def write_pattern(self, gray):
        """Show a (height, width) array of 10-bit gray levels (0–1023)."""
        g = np.asarray(gray)
        if g.shape != (self.height, self.width):
            raise ValueError(f"pattern shape {g.shape} != {(self.height, self.width)}")
        if g.min() < 0 or g.max() > 1023:
            raise ValueError("gray levels must be in 0..1023")
        g = g.astype(np.uint16)
        rgba = np.zeros((self.height, self.width, 4), dtype=np.uint8)
        rgba[..., 0] = g >> 2   # R: bits 9..2
        rgba[..., 2] = g & 3    # B: bits 1..0
        rc = self._lib.Write_image(self.display,
                                   rgba.ctypes.data_as(ctypes.POINTER(ctypes.c_ubyte)), 0)
        return rc

    # --- lifetime ---------------------------------------------------------
    def close(self):
        if self._open:
            self._lib.CloseRenderWindow(self.display)
            self._lib.Delete_SDK()
            self._open = False

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False
