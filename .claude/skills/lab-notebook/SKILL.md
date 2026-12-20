---
name: lab-notebook
description: Rules for building or changing a sim / bench / sim-vs-lab notebook from existing onn calls only. User-invoked (/lab-notebook).
disable-model-invocation: true
---

The notebook is the user's lab bench: they will open it, change numbers and swap parts
themselves. Write it so that someone who knows `docs/sim_table_reference.md` can read and
change every line, and nothing else is needed.

## Before writing

1. Read `docs/sim_table_reference.md` (the API) and look at one existing notebook
   (`notebooks/sim_vs_lab_grating.ipynb`, `notebooks/system_builder.ipynb`) for the shape.
2. Write the setup back to the user as one line, light path with numbers, and the outputs
   they will get:
   `HeNe → SLM (24 px blazed, 3°) → 300 mm → lens f=300 → 300 mm → Zelux; out: sim frame, lab frame, +1 order offset in px`.
   Ask for any number you would otherwise guess (distances, focal lengths, beam size,
   exposure). Don't invent a value silently: a guessed number goes in the parameter cell
   with `# guess, measure` next to it.
3. Map every step to an existing call from the reference. If a step has none, stop and say
   so: propose the missing function (name, arguments, units) for `onn/` and wait. Don't
   write it inside the notebook.

## What the notebook may contain

- Imports from `onn` only (plus numpy/matplotlib). No `def`, no `class`, no lambdas longer
  than a mask parameter.
- One parameter cell at the top in lab units: mm, degrees, µs, SLM px, nm, with names like
  `Z1_MM`, `THETA_DEG`, `EXPOSURE_US`. Numbers from `onn.lab_constants` are used by name,
  not copied.
- One cell per element or step, in the order light meets them, so a part can be swapped by
  editing one line. Build setups as `System(...)` of parts, not from `ops` functions.
- Plots with `table.show(...)`, `show(...)`, `show_H(...)`, `show_frame(frame, ...)`.
  Plain `show_frame(frame, lab.CAMERA_MAX_COUNT)`, without `spots=`, unless the user asked
  for spot finding.
- Bench cells behind `CAPTURE = False`, saving frames under `SCRATCH`, and a cell that loads
  the saved frames, so the notebook runs off the lab PC. Hardware imports only inside that
  cell.

## What it must not contain

- Analysis the user didn't ask for: no spot detection, fitting, metrics, saturation reports
  or extra comparisons "for completeness". One measured quantity asked for = one printed
  line. Offer more in your reply instead.
- New physics or helpers. A missing piece goes to `onn/` with a `_selftest` and a reference
  entry (CLAUDE.md rules), and only after the user agreed to it.
- Tuning constants with no lab meaning (`rel_threshold=0.01`, `min_signal=1`). If a call
  needs one to work, say why in a comment, or ask.

## When the user asks to roll back or simplify

Remove, don't replace. The result should be shorter than before and use fewer distinct
functions. List what you removed in the reply.

## Finish

- Execute it: `jupyter nbconvert --to notebook --execute notebooks\<name>.ipynb --output-dir scratch --output check`.
- Clear outputs before committing (`jupyter nbconvert --clear-output --inplace`).
- If the user has it open in JupyterLab, edit `onn/*.py` rather than the `.ipynb` where you
  can; if you changed the `.ipynb`, tell them to use File → Reload Notebook from Disk.
- Reply with: the setup line, the parameter cell's names, and what still needs a bench run.
