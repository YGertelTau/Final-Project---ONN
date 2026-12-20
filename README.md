# Final Project — Optical Neural Network

Tools, analyses, and notes supporting the optical neural network final project
(SLM-based Fourier-optics system).

**Simulating? Start with the [sim-table guide](docs/simulation_guide.md).**

## Layout

```
onn/                  the Python package (pip install -e .[lab]); one module + one <module>.md per tool
  processing/         algorithms that run unchanged on simulated or measured data
                      (fields, Bolduc encoding, spot finding, angle↔position)
  sim_table/          "sim-table", the virtual optical table: parts (lenses, irises, free space,
                      SLM, camera) chained in a System, ideal models to compare, plots, bench
  hardware/           drivers and lab scripts; each script's simulated test (_selftest) lives in it
  lab_constants.py    SLM / camera / laser numbers shared by simulation and hardware
notebooks/            simulations built and run in JupyterLab (no library code): system_builder, explorer, bolduc_on_bench,
                      sim_vs_lab_grating (2f grating sim next to a Zelux capture)
                      imaging_slm_lens (object imaged by a lens on the SLM onto the camera)
                      slm_control (lab: hold the SLM open, switch masks from cells)
docs/simulation_guide.md  start here for simulation
docs/sim_table_reference.md  every sim function/class: arguments + example
docs/theory/          cross-tool write-ups (Fourier optics primer, etc.)
docs/references.md    papers, course material, links
MPLC_design/          planned optical system: drawing, README (light path), PLAN (work plan)
equipment_setup/      lab hardware reference: lab_pc/, slm/, laser/
scratch/              freeform experiments and setup-specific data, e.g. calibrations (gitignored)
COMMANDS.md           command cheat sheet for running the tools from PowerShell
```

Where new code goes: if the same function should run on a camera frame and on a simulated
one, it is `processing/`. If it models the optics, it is `sim_table/`. If it opens a device,
it is `hardware/`, with a `_selftest` that drives it against simulated devices. `pytest` runs
every `_selftest`.

## Tools

To run them from PowerShell on the lab PC, see the **[command cheat sheet](COMMANDS.md)**
(one section per tool, plus a hardware checklist and troubleshooting).

| Tool | Docs | Purpose |
|---|---|---|
| sim-table | [guide](docs/simulation_guide.md) | The virtual optical table. Parts (`FreeSpace`, `Lens` with aperture, `Aperture`, `SLM`, `Camera`) chained in a `System`, ideal models (`IdealFilter`, `Ideal4f`, `Fresnel`, `Fraunhofer`, ...) with `compare`. Reference: [every function and class](docs/sim_table_reference.md). Start in `notebooks/system_builder.ipynb`. |
| `bench` | [`onn/sim_table/bench.py`](onn/sim_table/bench.py) | Simulated SLM → lens → Zelux camera; hardware scripts run against it unchanged (`notebooks/bolduc_on_bench.ipynb`). |
| `fourier_spatial` | [`onn/processing/fourier_spatial.md`](onn/processing/fourier_spatial.md) | Tilt angle ↔ Fourier-plane spot position (`x = f·sinθ`, paraxial Fourier optics). Reusable primitive. |
| `complex_encoding` | [`onn/processing/complex_encoding.md`](onn/processing/complex_encoding.md) | Bolduc encoding: complex field (amplitude + phase) on a phase-only SLM via the +1 grating order. Output feeds `slm.set_phase`. |
| `zelux` | [`onn/hardware/zelux.md`](onn/hardware/zelux.md) | Thorlabs Zelux CS165CU1 camera adapter (raw Bayer frames), the live-view window; the simulated camera `FakeCamera` lives in `onn/sim_table/bench.py`. |
| `spots` | [`onn/processing/spots.py`](onn/processing/spots.py) | Bayer helpers, blob finding and the spot signal with saturation guard; the same code on real and simulated frames. |
| `beam_steer` | [`onn/hardware/beam_steer.md`](onn/hardware/beam_steer.md) | Steers the SLM's 1st order onto a camera target with a blazed grating: scan → affine calibration, damped closed-loop centring, hold. |
| `slm_lut` | [`onn/hardware/slm_lut.md`](onn/hardware/slm_lut.md) | Custom LUT calibration for the Meadowlark 10-bit SLM (diffractive method, user manual §5). Camera workflow `align` → `measure` → `validate` (orders found automatically, exposure, drift, both orders as cross-check), phase fitting, Meadowlark `.lut` writer, Blink SDK adapter. |
| `slm_masks` | [`onn/hardware/slm_masks.md`](onn/hardware/slm_masks.md) | Shows several masks on the SLM at once (steering grating + data mask): phases add, a complex mask is Bolduc-encoded on the steering carrier. Interactive prompt keeps the SLM open between loads. |

## Setup

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# macOS / Linux
source .venv/bin/activate
pip install -e .[lab]          # or: pip install -r requirements.txt
pytest                          # every _selftest, no hardware needed
```

Python 3.10+ recommended.

## Conventions

- `snake_case` modules; each tool's docs sit next to it as `<module>.md`.
- Units live in identifiers (`wavelength_nm`, `focal_length_mm`, `delta_x_mm`).
- Result files are self-describing: `<tool>_<key-params>.<ext>` (e.g., `sweep_633nm_f200mm.csv`).
- Each tool has its own `<module>.md` with theory, usage, and a short writeup for each result file.
- Throwaway work goes in `scratch/` (not tracked).
- SLM phases follow slmsuite's convention: patterns come from `slmsuite.holography.toolbox`, displayed
  through `MeadowlarkHDMI` (`onn/hardware/meadowlark_slmsuite.py`). Write our own code only for what
  slmsuite lacks (hardware adapter, steering calibration, Bolduc encoding). What still overlaps and when
  to migrate calibration to slmsuite: [SLM README](equipment_setup/slm/README.md#slmsuite-what-we-use-what-still-overlaps-when-to-migrate-decided-2026-12-13).
