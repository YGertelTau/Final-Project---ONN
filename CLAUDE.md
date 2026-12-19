# CLAUDE.md

Optical neural network lab project: a phase-only SLM (Meadowlark) shapes a 633 nm beam that a
Zelux camera reads. The code lives in one package, `onn`; see `README.md` for the layout and
the tools table, and `COMMANDS.md` for how each tool is run on the lab PC.

## Where code goes
- `onn/processing/`: runs unchanged on simulated and measured data (fields, Bolduc
  encoding, spot finding). Algorithms we transfer to the lab live here.
- `onn/sim_table/` ("sim-table", the virtual optical table; user guide:
  `docs/simulation_guide.md`): the physics standing in for the bench (`ops.py` H/h/propagation/
  lenses, `view.py` plots, `bench.py` simulated SLM + camera, `explorer.py` widget UI).
  Setups are built from parts in `elements.py` (physical) chained in a `System`, and
  compared with the closed-form models in `ideal.py`; see `onn/sim_table/elements.md`.
- `onn/hardware/`: device drivers and lab scripts. Each script's simulated test
  (`_selftest`) lives in the script and drives it against simulated devices.
- `onn/lab_constants.py`: SLM, camera and laser numbers. Use it; don't repeat the numbers.
- Library code (classes, parts, models, helpers) is `.py` files in `onn/` with selftests.
  Notebooks (`notebooks/`) only build and run simulations from it. A part drafted in a
  notebook moves to `onn/` before others rely on it; never a `.py` next to a notebook.
- Personal experiments and calibration data go in `scratch/` (gitignored; `onn.paths.SCRATCH`).
- Simulation and processing code must not import `onn.hardware` (it needs the lab SDKs).

## Conventions
- A field is `Field(u, dx_mm, wavelength_nm)` (`onn/processing/field.py`). Arrays are
  (rows, cols) = (y, x); the origin is pixel n//2; lengths in mm, spatial frequency in
  cycles/mm; `spectrum()` is the centred continuous FT (dx²·FFT). Read the docstring there
  and `docs/simulation_guide.md` (conventions, pitfalls) before writing optics code.
- Every system is `Field -> Field`. Reuse the building blocks in `ops.py` /
  `field.py` (`filter_H`, `propagate`, `lens`, `fourier_lens`, `four_f`, `pad`,
  `grating_carrier` in `complex_encoding.py`) instead of writing new FFT code.
- FFT propagation wraps around the frame: pad (`pad`, or `pad_factor` in the explorer)
  when a finite beam travels.
- One physical propagator (`FreeSpace`, angular spectrum). Approximations (Fresnel,
  Fraunhofer) and closed forms (ideal filter / 2f / 4f) go in `ideal.py`, not as alternative
  propagators; composite optics (2f, 4f) are Systems of parts. New thin part: subclass
  `Mask` with `transmittance(g)`; other parts: subclass `Element`. Phase masks (data) go in
  `onn/processing/masks.py`.
- New explorer options are one entry in `MASKS` / `AMPLITUDES` / `ELEMENTS` in
  `onn/sim_table/explorer.py`, plus a check in its `_selftest`.
- New non-trivial code gets a `_selftest()` in its module that checks against a known
  physical result (an analytic formula, a conserved power, a known position).
- Each tool's documentation is `<module>.md` next to the module.

## Running
Windows, PowerShell. Activate the venv first; `python` is otherwise the system Python,
which doesn't have `onn`:

```powershell
.\.venv\Scripts\Activate.ps1
$env:PYTHONUTF8 = "1"               # θ, µ, ° in output crash the cp1252 console otherwise
pytest                              # every _selftest (~2 min); pytest onn/sim_table for the fast part
jupyter nbconvert --to notebook --execute notebooks\explorer.ipynb --output-dir scratch --output check
```

New setup: `uv venv .venv`, `uv pip install -e ".[lab]"`, `python -m ipykernel install --sys-prefix`.

Run `pytest` after changing anything under `onn/` (it also runs every code block of
`docs/simulation_guide.md` and `docs/sim_table_reference.md`: keep them working; a new
public function or class gets an entry in the reference), and execute the affected notebooks after an
API change (pytest doesn't run notebooks).

## Working with the user on notebooks
- The user runs notebooks in JupyterLab; you can't see their kernel or widgets. Ask for the
  printed `run(...)` line or a saved figure path (`scratch/...png`) to reproduce what they see.
- Prefer editing `onn/*.py` (picked up by `%autoreload 2`) over editing a `.ipynb` the user
  has open: JupyterLab's next save overwrites your edit. If you must edit the notebook, tell
  them to use File → Reload Notebook from Disk.
- Commit notebooks with outputs cleared.

## Hardware
Hardware runs happen only on the lab PC (`C:\Users\molab\Final-Project---ONN`), by the user.
Don't claim a hardware change works from a selftest alone: say what still needs a bench run.
