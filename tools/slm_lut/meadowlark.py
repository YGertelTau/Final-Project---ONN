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
excluding the primary monitor; the SLM's display name is just 'Display 1'.

    from meadowlark import MeadowlarkSLM
    with MeadowlarkSLM() as slm:              # loads default_lut() (factory unless $ONN_SLM_LUT)
        with slm.linear_lut():                # linear LUT, previous LUT restored after
            dg, I = run_calibration(slm, measure_fn, out_csv="Raw0.csv")
"""

import ctypes
import os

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


def phase_to_gray(phase_rad):
    """
    Radians -> 10-bit gray, wrapped mod 2π (0 rad = gray 0, same convention as
    beam_steer.blazed).  Rounds to the nearest level, so masks saved from gray
    patterns (2π·gray/1024, even as float32) map back exactly.
    """
    return (np.rint(np.mod(np.asarray(phase_rad, dtype=float) / (2 * np.pi), 1.0) * 1024)
            .astype(np.uint16) % 1024)


class MeadowlarkSLM:
    def __init__(self, display=0, board=0, lut="default", sdk_dir=SDK_DIR):
        """lut: path to load on open; "default" = default_lut(); None = leave as is."""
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

    def list_displays(self):
        n = self._lib.GetNumDisplaysFound()
        return [self._string(self._lib.GetDisplayName, i) for i in range(n)]

    def lut_name(self):
        return self._string(self._lib.GetLUTFileName, self.board)

    def temperature(self):
        return float(self._lib.Get_SLMTemp(self.board))

    # --- LUT --------------------------------------------------------------
    def load_lut(self, path):
        if not os.path.isfile(path):
            raise FileNotFoundError(path)
        rc = self._lib.Load_lut(self.board, os.fspath(path).encode("ascii"))
        loaded = self.lut_name()
        if os.path.basename(loaded).lower() != os.path.basename(path).lower():
            raise RuntimeError(f"Load_lut({path!r}) returned {rc}; controller reports {loaded!r}")

    def using_lut(self, path, restore=None):
        """
        Context manager: `path` loaded inside the block; afterwards (even after an error)
        `restore`, by default the LUT that was loaded before.  Each switch takes ~30 s.
        """
        slm = self

        class _Ctx:
            def __enter__(self):
                self.prev = restore or slm.lut_name()
                slm.load_lut(path)
                return slm

            def __exit__(self, *exc):
                slm.load_lut(self.prev)
                return False

        return _Ctx()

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

    def write_phase(self, phase_rad):
        """Show a (height, width) phase in radians (any range; wrapped mod 2π)."""
        return self.write_pattern(phase_to_gray(phase_rad))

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
