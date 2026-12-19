"""
The lab Meadowlark SLM as a slmsuite SLM, so slmsuite owns the phase -> gray step.

slmsuite's own Meadowlark driver fails with SDK 1.1.4.124 (equipment_setup/slm/README.md),
so this subclass keeps our tested MeadowlarkSLM for the hardware and lets slmsuite do
the rest: set_phase (wrap, sign, gamma LUT, wavefront correction), toolbox patterns and
toolbox.imprint regions.  Phases everywhere in the repo follow slmsuite's convention.

    from onn.hardware.meadowlark_slmsuite import MeadowlarkHDMI, mask_grid, gray_to_phase
    with MeadowlarkHDMI() as slm:                     # loads the default LUT (~30 s)
        slm.set_phase(toolbox.phase.lens(slm, f=...))
    grid = mask_grid()                                # same grid, no hardware (notebooks)
"""

import numpy as np
from slmsuite.hardware.slms.simulated import SimulatedSLM
from slmsuite.hardware.slms.slm import SLM

from onn.hardware.meadowlark import MeadowlarkSLM
from onn.lab_constants import SLM_GRAY_SIGN

RESOLUTION = (1920, 1200)   # slmsuite (width, height)
PITCH_UM = (8, 8)
WAV_UM = 0.633
BITS = 10


class MeadowlarkHDMI(SLM):
    # Increasing gray decreases phase delay (slmsuite default).  Provisional: the factory LUT
    # raises the drive voltage with gray and a nematic LC delays less at higher voltage, but
    # it is not yet confirmed optically (see onn/hardware/slm_masks.md, "Sign of the phase").
    # Shared with the simulated SLM through lab_constants: flip it there.
    _gamma_sign = SLM_GRAY_SIGN

    def __init__(self, lut="default", wav_um=WAV_UM, hw=None, **kwargs):
        """hw: an object with write_pattern(gray) (e.g. a fake for tests); default opens the SLM."""
        self.hw = hw if hw is not None else MeadowlarkSLM(lut=lut)
        try:
            kwargs.setdefault("gpu", False)   # numpy: the lab GPU also drives the SLM display
            super().__init__(RESOLUTION, bitdepth=BITS, wav_um=wav_um, pitch_um=PITCH_UM, **kwargs)
        except Exception:
            self.close()
            raise

    def _set_phase_hw(self, display):
        self.hw.write_pattern(np.asarray(display))

    def lut_name(self):
        return self.hw.lut_name()

    def temperature(self):
        return self.hw.temperature()

    def close(self):
        if hasattr(self.hw, "close"):
            self.hw.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


def gray_to_phase(gray):
    """Phase (radians, slmsuite convention) that set_phase shows as exactly these gray levels."""
    return MeadowlarkHDMI._gamma_sign * 2 * np.pi * (np.asarray(gray, dtype=float) + 1) / 2**BITS


def mask_grid(center_px=None, wav_um=WAV_UM):
    """
    The SLM's coordinate grid for toolbox.phase.* / toolbox.imprint, without hardware.
    center_px: (x, y) SLM pixel for the grid origin, i.e. where lenses and vortices are
    centred; put it on the beam (default: SLM centre).  Same as slm.set_aperture(center=...).
    """
    g = SimulatedSLM(RESOLUTION, pitch_um=PITCH_UM, wav_um=wav_um, bitdepth=BITS, gpu=False)
    if center_px is not None:
        g.set_aperture(center=center_px)
    return g
