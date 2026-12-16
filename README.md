# Final Project — Optical Neural Network

Tools, analyses, and notes supporting the optical neural network final project
(SLM-based Fourier-optics system).

## Layout

```
tools/            one folder per tool: code + README + results/
docs/theory/      cross-tool write-ups (Fourier optics primer, etc.)
docs/references.md    papers, course material, links
MPLC_design/      planned optical system: drawing, README (light path), PLAN (work plan)
equipment_setup/  lab hardware reference: lab_pc/ (PC setup, constraints), slm/ (manuals, LUTs, SDK notes), laser/ (HRS015B specs, manuals)
scratch/          freeform experiments and setup-specific data, e.g. calibrations (gitignored)
COMMANDS.md       command cheat sheet for running the tools from PowerShell
```

## Tools

To run them from PowerShell on the lab PC, see the **[command cheat sheet](COMMANDS.md)**
(one section per tool, plus a hardware checklist and troubleshooting).

| Tool | Folder | Purpose |
|---|---|---|
| `fourier_spatial` | [`simulation_tools/fourier_spatial`](simulation_tools/fourier_spatial) | Tilt angle ↔ Fourier-plane spot position (`x = f·sinθ`, paraxial Fourier optics). Reusable primitive. |
| `source_placement` | [`simulation_tools/source_placement`](simulation_tools/source_placement) | Picks the optical-table hole for a beam source to hit the lens at tilt θ (angle-tolerance or distance mode). |
| `complex_encoding` | [`tools/complex_encoding`](tools/complex_encoding) | Bolduc encoding: complex field (amplitude + phase) on a phase-only SLM via the +1 grating order. Output feeds `slm.set_phase`. |
| `zelux` | [`tools/zelux`](tools/zelux) | Thorlabs Zelux CS165CU1 camera adapter (raw Bayer frames), `FakeCamera` for tests, and the spot signal with saturation guard that `slm_lut`'s measurement records. |
| `beam_steer` | [`tools/beam_steer`](tools/beam_steer) | Steers the SLM's 1st order onto a camera target with a blazed grating: scan → affine calibration, damped closed-loop centring, hold. |
| `slm_lut` | [`tools/slm_lut`](tools/slm_lut) | Custom LUT calibration for the Meadowlark 10-bit SLM (diffractive method, user manual §5). Camera workflow `align` → `measure` → `validate` (orders found automatically, exposure, drift, both orders as cross-check), phase fitting, Meadowlark `.lut` writer, Blink SDK adapter. |
| `slm_masks` | [`tools/slm_masks`](tools/slm_masks) | Shows several masks on the SLM at once (steering grating + data mask): phases add, a complex mask is Bolduc-encoded on the steering carrier. Interactive prompt keeps the SLM open between loads. |

## Setup

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# macOS / Linux
source .venv/bin/activate
pip install -r requirements.txt
```

Python 3.10+ recommended.

## Conventions

- `snake_case` folders and files; tool folder name matches its main script.
- Units live in identifiers (`wavelength_nm`, `focal_length_mm`, `delta_x_mm`).
- Result files are self-describing: `<tool>_<key-params>.<ext>` (e.g., `sweep_633nm_f200mm.csv`).
- Each tool has its own `README.md` with theory, usage, and a short writeup for each result file.
- Throwaway work goes in `scratch/` (not tracked).
- SLM phases follow slmsuite's convention: patterns come from `slmsuite.holography.toolbox`, displayed
  through `MeadowlarkHDMI` (`tools/slm_lut/meadowlark_slmsuite.py`). Write our own code only for what
  slmsuite lacks (hardware adapter, steering calibration, Bolduc encoding). What still overlaps and when
  to migrate calibration to slmsuite: [SLM README](equipment_setup/slm/README.md#slmsuite-what-we-use-what-still-overlaps-when-to-migrate-decided-2026-12-13).
