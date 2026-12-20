# SLM: Meadowlark 1920×1200 XY Phase (HDMI)

Reference for the lab's spatial light modulator: device facts, how it is configured on the
[lab PC](../lab_pc/README.md), SDK quirks, and how to calibrate it.

*State as of 2026-12-02.*

> The manuals, headers and examples here are Meadowlark Optics material, copied for
> reference. **Keep this repository private.**

## Device

| | |
|---|---|
| Model | Meadowlark 1920×1200 XY Phase Series, HDMI controller |
| Serial number | **8125** |
| Resolution | 1920 × 1200 |
| Bit depth | **10-bit** (1024 gray levels in; 12-bit output values 0–4095 to the panel) |
| Max frame rate | 60 Hz |
| Pixel pitch | 8 µm (slmsuite's default for Meadowlark HDMI SLMs; confirm on the datasheet) |
| Liquid-crystal slow axis | **Horizontal**, so input light must be **linearly polarized horizontally** |
| Factory LUT | `slm8125_at635.lut`, calibrated at **635 nm** |
| Lab wavelength | **633 nm**. The factory LUT is close enough for now; a custom 633 nm LUT is planned. |
| Wavefront correction | **None** supplied (`black.bmp` = no correction) |
| Readings (2026-12-02) | Temperature 29.0 °C, coverglass voltage 2.51 V |

## Folder contents

```
manuals/
  user_manual_1920_hdmi.pdf          full manual: optics, software, SDK, LUT calibration, care
  quick_start_guide_19x12.pdf        hardware assembly and cabling
  sdk_readme.pdf                     SDK notes
  calibration_kit_readme.pdf         DiffractiveLUT / calibration kit notes
lut/
  slm8125_at635.lut                  factory calibration for this SLM (use this)
  19x12_10bit_linearVoltage.lut      linear voltage ramp; only for measuring a new calibration
sdk/
  Blink_C_wrapper.h                  C API of the SDK DLL (see quirks below)
  ImageGen.h                         pattern generator API (gratings, Zernikes, holograms; needs OpenCL)
  BlinkSdkExample.py                 Meadowlark's Python example
  HDMIDiffractiveTest.cpp / .m       example code for collecting raw LUT-calibration data
config/
  blink_preferences_lab_pc.ini       Preferences.ini as configured on the lab PC
  blink_preferences_factory.ini      Preferences.ini as shipped (template, wrong COM/LUT)
  calkit_preferences_default.ini     Cal Kit defaults (DiffractiveLUT.exe)
```

The installer itself (`Blink P1920HDMI + SDK installer 1.1.4.124.msi`) is **not** in the repo. It is kept on the lab PC at
`Desktop\equipment apps\SLM\Installers\`.

## Configuration on the lab PC

- Blink software and SDK: `C:\Program Files\Meadowlark Optics\Blink 1920 HDMI\` (v1.1.4.124).
- Active `Preferences.ini` in that folder (copy in `config/blink_preferences_lab_pc.ini`):
  - `[Board 1] COM Port=COM3`, `Channel=0` (red), `LUT File=...\LUT Files\slm8125_at635.lut`, `Preload LUT=0`.
  - The leftover `[Global]` section (COM9, 1152-row settings) is an installer default and is ignored.
  - A backup of the earlier version, which used the linear LUT, is next to it as `Preferences.ini.bak-20261202-164302`.
- The LUT is loaded into the controller each time the SDK starts (`Create_SDK`). It has **not** been saved to the controller's permanent memory with `Store_lut`.
- **`Preferences.ini` decides which LUT that is.** `Create_SDK` loads whatever LUT the file lists for the COM port, without any notice. If it is left on the linear LUT after a calibration, every later experiment is wrong, with no error. In code, call `Load_lut(0, <path to slm8125_at635.lut>)` explicitly, check the return value, and record `GetLUTFileName` with each dataset.
- Status LED should be **solid green**. It is.

### Display & NVIDIA settings

The SLM receives raw pixel values over HDMI, so **any colour processing corrupts the phase**.

- Windows → Display, for the SLM: **100 % scale**, **HDR off**, **Night light off**, **auto colour management off**. Done.
- NVIDIA Control Panel → Change resolution → select the 1920×1200 display → **Use NVIDIA colour settings**:
  - Output colour format **RGB**
  - Output colour depth **8 bpc**
  - Output dynamic range **Full**

  These are **required but not yet confirmed.** With *Limited* range, the 0–255 values are squeezed to 16–235.
- NVIDIA App: turn the in-game overlay off.
- Place the SLM display *directly to the right* of the primary monitor (currently offset diagonally).
- **Two 'MEADOWLARK' displays (seen 2026-12-20):** Windows lists DISPLAY9 and DISPLAY10, both
  1920×1200 with the Meadowlark EDID. The extra one hung off the Microsoft Basic Display Driver
  and took SDK display 0, so the SLM (on the NVIDIA card) showed the desktop. It was disconnected
  in Settings → Display. The tools use `meadowlark.SLM_DISPLAY` (0), overridden by
  `$env:ONN_SLM_DISPLAY`. Check with Device Manager (one MEADOWLARK monitor, parent NVIDIA).
- If the PC ever boots with the SLM as the primary display: shut down, unplug the SLM, boot, then plug it back in.

## Writing images: 10-bit encoding

The SDK's `Write_image(display, data, is_8_bit)` accepts two formats:

- **8-bit:** a `uint8` array of 1920×1200 values with `is_8_bit=1`. The values go into the 8 most significant bits, so there are 256 phase levels.
- **10-bit:** an RGBA `uint8` array of 1920×1200×4 values with `is_8_bit=0`:
  - **R** = bits 9..2 (the 8 most significant bits)
  - **B** bits 1..0 = bits 1..0 (the 2 least significant bits)
  - G and A unused (G carries a second SLM when two are run from one output)

Gray level 0…1023 maps through the LUT to a phase of 0…2π. The LUT is applied in the controller hardware.

## SDK quirks (v1.1.4.124)

From comparing `sdk/Blink_C_wrapper.h` with actual behaviour, and with slmsuite 0.5.0:

| Issue | Detail |
|---|---|
| Strings are ASCII | `GetDisplayName`, `GetComPort` and `GetLUTFileName` are declared `wchar_t*` but write **8-bit** strings. Use `ctypes.create_string_buffer`. |
| `Load_lut` signature | It is `Load_lut(int board, char* path)`. slmsuite 0.5.0 calls `Load_lut(path)`, which is wrong for this SDK version. |
| `Get_Depth`, `GetMaxFrameRate` | Take a `board` argument (0). |
| Manual vs header | Where they differ, the header is right. `Store_lut(int board)` stores the **currently loaded** LUT; the manual's `Store_LUT(board, path)` is wrong. `CloseRenderWindow` returns `void`, not 1/0. |
| `double` returns | `Get_SLMTemp` and `Get_SLMVCom` return `double`. Set `restype = ctypes.c_double`, or ctypes returns meaningless integers. |
| Silent simulation mode | If no 1920×1200 display is found, `Create_SDK` switches to simulation mode and keeps running. Require `GetSLMFound() == 1`. |
| Display indices | Counted from 0, **excluding the primary monitor**, so adding a monitor can shift the SLM's index. `GetDisplayName` only returns `'Display 1'`, so it can't identify the SLM; check `GetNumDisplaysFound() == 1`. |
| `Load_lut` is slow | Each call takes **~29 s** (measured 2026-12-06); `Create_SDK` ~7 s. A script killed between loading the linear LUT and restoring the factory one leaves the linear LUT active. |
| No timing signal | `Write_image` blocks for about one 60 Hz frame (16.8 ms per call back to back, measured 2026-12-06), but HDMI has no trigger or "LC settled" signal. Use a fixed delay before capturing, covering the liquid-crystal response. **Settle time: not yet measured.** |
| slmsuite 10-bit | slmsuite passes plain gray values, not RGBA, and warns that 10-bit is untested. |
| slmsuite LUT search | Without an explicit `lut_path`, its file-name filter rejects every LUT and fails. Always pass the path. |
| Working directory | Load the DLL from the `SDK` folder (`os.add_dll_directory`), because it depends on sibling DLLs and `Preferences.ini`. |

**Done:** `MeadowlarkHDMI` (`onn/hardware/meadowlark_slmsuite.py`), a slmsuite `SLM` subclass on top of our `MeadowlarkSLM` adapter (correct SDK calls, 10-bit RGBA).

Read-only probe results (2026-12-02): `GetSLMFound=1`, `GetNumCOMsFound=1` (COM3), `Get_Depth=10`, `GetMaxFrameRate=60`, `GetChannel=0`, `GetStaticImageSupported=1`.

Adapter test (2026-12-06, `onn/hardware/meadowlark.py`): `GetNumDisplaysFound=1`, `GetLUTFileName` returns the full LUT path, `Write_image` returns 1, temperature 27.5 °C, VCom 2.52 V. LUT switching linear ↔ factory works and is restored after an exception. The optical effect was not checked.

Meadowlark's own `sdk/BlinkSdkExample.py` doesn't display through `Write_image`. It shows images in a fullscreen OpenCV window placed right of the primary monitor and uses the SDK only for the LUT and temperature. So a fullscreen window (like slmsuite's `ScreenMirrored`) with the SDK for the LUT also works. Showing plain 8-bit gray that way gives 10-bit value 4g + (g mod 4): an error of at most 3/1024 of 2π, but only 8-bit precision.

### slmsuite: what we use, what still overlaps, when to migrate (decided 2026-12-13)

- **Masks and display run on slmsuite.** `set_phase` (wrap, sign, gray conversion), `toolbox`
  patterns, `imprint` regions and `set_aperture` centring all go through `MeadowlarkHDMI`. New
  pattern code should use slmsuite, not copy it.
- **Ours on purpose:**
  - `MeadowlarkSLM`: slmsuite's driver fails with this SDK.
  - Bolduc encoding (`complex_encoding`): not in slmsuite.
  - steering calibration (`beam_steer`)
- **Overlap kept on purpose:** `beam_steer.blazed()` and `complex_encoding.grating_carrier()`
  repeat `toolbox.phase.blaze`. They're ~15 tested lines that other code relies on. Replacing
  them would gain nothing.
- **Parallel calibration path, not migrated:** `beam_steer`, `slm_lut` and `zelux` talk to the
  hardware directly instead of slmsuite's `FourierSLM` and `Camera` classes. So slmsuite's own
  calibrations (Fourier, phase response, wavefront) aren't usable yet. They work and are
  tested, and the optics are still changing, so the move isn't worth it now.
- **Trigger to migrate: when wavefront correction is needed.** The SLM came without a
  correction file, and `FourierSLM.wavefront_calibrate` shouldn't be rewritten here. Then:
  1. Write a small Zelux `Camera` wrapper for slmsuite (same pattern as `MeadowlarkHDMI`).
  2. Use `FourierSLM` for the wavefront calibration only. Its correction phase goes into
     `slm.source["phase"]`, and `set_phase` adds it to every mask automatically.
  3. Keep `beam_steer` and `slm_lut` unless slmsuite's versions prove better on the bench.

### Open questions

- **LUT after `Delete_SDK`:** does the controller keep the LUT, or revert? Not documented. Until known, keep the SDK open for the whole session, or use `Store_lut`.
- **`Store_lut` (decision pending):** storing `slm8125_at635.lut` permanently would make every display path safe, Blink or not. The cost is that a calibration must explicitly load the linear LUT and restore the factory one afterwards. Requires firmware ≥ 1.10; check the return value.
- **Static-image functions:** the header has `CaptureImage`, `RecallFrame`, `EnableLiveHDMI` and `Resync` ("19x12 only"), and `GetStaticImageSupported=1`. They seem to store frames in the controller, which could help speed and timing. Neither the manual nor `sdk_readme.pdf` documents them, so ask Meadowlark support before relying on them.
- **Settle time:** a ~60 ms camera frame can't resolve it directly; instead compare two LUT sweeps, `slm_lut.py measure --settle-ms 40` and `--settle-ms 100`. Identical curves mean 40 ms is enough (a photodiode on a scope could measure it directly). Meadowlark's MATLAB example (`sdk/HDMIDiffractiveTest.m`) waits 40 ms ("HDMI card can't load images faster than every 33 ms"); the C++ one and the manual say 10 ms, which is shorter than one HDMI frame.

## Calibration (custom LUT for 633 nm)

The in-repo implementation of this procedure is [`onn/hardware/slm_lut.md`](../../onn/hardware/slm_lut.md):
`slm_lut.py align` → `measure` → `validate`, with the Zelux camera as the detector
(see its README, "End-to-end workflow").
It provides the stripe-grating pattern generator, a pluggable measurement loop
(any detector that exposes a `measure_fn() -> float`), the phase fit, the
Meadowlark `.lut` writer, and a ctypes SDK adapter (`meadowlark.py`, tested on
the SLM 2026-12-06) that switches to the linear LUT and restores the factory one.  See its README for the Python API and CLI.

From the user manual §5, "Generating a Custom LUT Calibration":

- **Method:** write a binary stripe grating (**4 px per stripe**). Hold one value at **1023** and step the other **1023 → 0**. Measure the intensity of the **0th or +1st order** with a photodiode or power meter, waiting **10 ms** after each pattern.
- **Before measuring, load the linear LUT** (`lut/19x12_10bit_linearVoltage.lut`), so you measure the raw liquid-crystal response.
- **Data format:** save `Raw0.csv` with columns `delta_gray, intensity`, then post-process it with `DiffractiveLUT.exe` (in the Cal Kit folder). Alternatively, fit it yourself: the first null/peak is π and the second is 2π.
- **Automatic mode:** `DiffractiveLUT.exe` can also measure by itself, but only with a **National Instruments DAQ** (e.g. USB-6008) and NI-MAX. We don't have one, so we use the static route with the Thorlabs PM or the camera.
- **Lens:** use a long focal length (≈100–150 mm) so the orders separate; an iris can isolate one order.
- **Match the experiment:** calibrate at the same angle of incidence and similar laser power as in experiments. Recalibrate if the wavelength or angle changes, or if the SLM runs warm under high power.
- **LUT offset:** an optional LUT offset trades speed for less phase ripple. It means calibrating from a lower reference gray (Ref < 1023, variable Ref → 0) and keeping more than one wave of modulation.
- **Regional LUT:** a regional (8×8) LUT gains only about 1 % and adds latency. Use a global LUT.

## Optics checklist

- Horizontal linear polarization, using a half-wave plate (plus a polarizer if the laser's polarization is uncertain).
- Angle of incidence **≤ 15°** in off-axis setups. Larger angles reduce the phase stroke, and the SLM then needs recalibration.
- Use doublets or better, not single lenses. Longer focal lengths give better images.
- Expect a bright 0th order plus a weak grid of pixel-diffraction orders.
- Mechanics: the housing has ±3° tip/tilt micrometers and about 15° rotation, locked by a set screw between the knobs.

## Care

- Keep the aperture cover on when the SLM is not in use.
- Clean with a **methanol-damp** lens tissue, a single gentle wipe or a "drag", and never reuse a tissue.
- **Never use acetone. Never use compressed air or nitrogen**: it destroys the bond wires.

## Status LED

| LED | Meaning |
|---|---|
| Solid green | Normal: HDMI and the SLM panel are in sync |
| Blinking green | No HDMI sync (cable, display disabled) |
| Blinking amber | No sync with the SLM panel: check HDMI, then power down and check the flex cable |
| Amber | FPGA not configured |
| Red at power-up | Internal regulator fault |
| Blinking red | FPGA over 90 °C (clears at 85 °C) |

Meadowlark support: slmsupport@meadowlark.com, +1 303-833-4333.
