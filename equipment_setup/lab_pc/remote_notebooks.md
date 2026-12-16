# Remote notebooks: making SLM masks from away from the optical table

*Written 2026-12-13. Decision recorded here, not yet set up. It depends on the SSH port that is
still waiting on TAU IT (see the [SSH plan](ssh_setup_suggestion.md)).*

## Problem

- The lab PC sits above the optical table. Long sessions at it are uncomfortable.
- Remote Desktop (RDP) replaces the physical displays, so the SLM can't be driven while
  someone is connected over RDP. Plain SSH has no desktop either (see the [lab PC notes](README.md)).
- Today, code is edited elsewhere and reaches the PC through `git pull`. That works for code,
  but data masks change much more often than code, and notebooks that do more than change
  parameters don't fit that loop.

Goal: write and run notebooks from a laptop, have the masks land on the lab PC, and show them
on the SLM with [`slm_masks`](../../onn/hardware/slm_masks.md).

## Two options considered

### A. Notebook kernel owns the SLM (not chosen)

```
laptop browser ──(SSH tunnel)──> JupyterLab started on the lab PC's console desktop
                                   └─ kernel: opens MeadowlarkHDMI + camera, calls set_phase
```

- JupyterLab is started **on the logged-in console desktop** (at logon, through Task Scheduler
  with "Run only when user is logged on"). Its kernels are child processes in that session, so
  they can open the SLM's fullscreen window.
- The kernel opens the SLM once (~30 s LUT load) and shows masks directly with
  `slm.set_phase(compose([...]))`. No mask files and no reload step.
- **Pros:** fully remote, fastest iteration, no one needs to be at the table.
- **Cons:** more setup (auto-start on the desktop, auto-login), and the SLM is held by a
  notebook kernel that someone may forget is open. It also needs everything the SSH plan
  needs. Not worth it while an engineer is at the table anyway.

### B. Notebook writes mask files; the engineer at the table reloads (chosen)

```
laptop browser ──(SSH tunnel)──> Jupyter on the lab PC ──save_mask──> scratch/slm_masks/  (lab PC disk)
                                                                            │
                         engineer at the table: slm_masks at the masks> prompt ── r ──> SLM
```

- The Jupyter server runs **on the lab PC**; only the browser runs on the laptop. The kernel
  never touches the SLM, so it doesn't need the console desktop: starting it from SSH is enough.
- The notebook makes masks with slmsuite's toolbox and `save_mask(...)` (see the
  [`slm_masks` README](../../onn/hardware/slm_masks.md#masks-and-naming)). The files land
  directly in the lab PC's `scratch/slm_masks/`.
- `slm_masks` runs in a console window on the lab PC and holds the SLM as it does today. The
  engineer at the table presses `r` to show the regenerated masks, or types a new set of names.
- **Pros:** almost no new code or setup, and the SLM stays under the control of the person who
  can see the optics.
- **Cons:** someone must be at the table to reload. If that becomes a bottleneck, add the
  watch mode listed under open items, or move to option A.

## Rules for option B

1. **The kernel runs on the lab PC, not the laptop.** A kernel writes files where it runs. A
   kernel on the laptop would need a sync step to get the masks across, and pressing `r`
   before a sync finishes silently shows the old mask.
2. **Masks never go through git.** `scratch/` is gitignored, so `git pull` doesn't touch
   masks, and a running `slm_masks` is not affected by a pull either (it loaded its code at
   start; restart it to pick up new code).
3. **Logic lives in `onn/**/*.py`; notebooks set parameters, call functions and plot.** Use
   `%load_ext autoreload` + `%autoreload 2` so pulled tool changes apply without restarting
   the kernel.
4. **Strip notebook outputs before committing** (`nbstripout`, or `jupytext` pairing).
   Otherwise running a tracked notebook on the lab PC changes the file and the next `git pull`
   conflicts. Personal and experimental notebooks go in `scratch/`.
5. **Write results to disk, not only to cell output.** Output produced while no browser is
   connected isn't saved in the notebook. Save frames and a small JSON (masks shown, LUT,
   temperature) under `scratch/`.
6. **The SSH session owns the Jupyter server.** On Windows, processes started from SSH are
   killed when the connection drops. Saved masks are safe; just restart the server and
   re-run the notebook. Move the server to the planned `lab run` (Task Scheduler) once it
   exists if this gets annoying.
7. **One owner per device.** The notebook must not open the SLM while `slm_masks` holds it.
   It may own the camera (ThorCam closed) to grab a frame after each reload, if the camera
   SDK works from the SSH session: to be checked.

## Day-to-day workflow

1. Engineer at the table: `beam_steer centre` if needed, then start
   `python onn\hardware\slm_masks.py steer_centre_<date> data_<what>_<date>`.
2. Remote: `ssh -L 8888:localhost:8888 molab@<lab-pc>`, then in that shell
   `jupyter lab --no-browser --port 8888`, and open the printed `localhost:8888` link on the laptop.
3. Remote: generate the mask in the notebook and `save_mask("data_<what>_<date>", arr)`.
4. Engineer: press `r` (or type new names). Check the camera.
5. Repeat 3–4.

## Open items

- [ ] IT approval for the SSH port (blocks everything here).
- [ ] Check that the Zelux camera SDK works from a kernel started over SSH.
- [ ] Optional: a `--watch` mode in `slm_masks` that reloads when a shown mask file changes,
      plus an atomic `save_mask` (write to a temp file, then `os.replace`). Removes the need
      for someone to press `r`.
- [ ] Add `nbstripout` (or `jupytext`) to the repo setup.
