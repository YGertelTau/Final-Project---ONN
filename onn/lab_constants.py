"""The lab setup in numbers: the one source of truth that simulation and hardware code share."""

SLM_SHAPE = (1200, 1920)        # Meadowlark HDMI 1920x1200, (rows, cols)
SLM_PITCH_UM = 8.0
SLM_BITS = 10
# Gray level k shows phase SLM_GRAY_SIGN·2π·(k+1)/2**SLM_BITS (slmsuite's convention; −1 = more
# gray, less delay). Provisional, not yet confirmed optically (onn/hardware/slm_masks.md,
# "Sign of the phase"). The real driver and the simulated SLM both read it.
SLM_GRAY_SIGN = -1
WAVELENGTH_NM = 633.0           # HRS015B stabilized HeNe (632.8 nm; tools round to 633)

# 1/e² radius of the beam AT THE SLM. Estimate, not measured: the beam fills most of the Zelux
# without a lens. (It leaves the HRS015B at 0.325 and spreads on the way; no expander.)
BEAM_W_MM = 1.5

# Stock Thorlabs lens sizes (N-BK7 plano-convex, visible doublets)
LENS_DIAMETERS_MM = {'Ø1/2"': 12.7, 'Ø1"': 25.4, 'Ø2"': 50.8}
LENS_CLEAR_FRACTION = 0.9       # clear aperture / diameter (their spec: > 90 %)

CAMERA_SHAPE = (1080, 1440)     # Thorlabs Zelux CS165CU1, (rows, cols)
CAMERA_PITCH_UM = 3.45          # raw sensor pitch; the red Bayer plane is 6.9 µm
CAMERA_MAX_COUNT = 1023         # 10-bit
