# Lab PC: setup and constraints

Reference for writing code and workflows **away from the lab PC**. It records what the
machine has, how it is configured, and what code that runs on it must respect.

*State as of 2026-12-02. Update this file whenever the PC changes.*

See also: [`ssh_setup_suggestion.md`](ssh_setup_suggestion.md) (remote-access plan, not yet
implemented) and [`../slm/README.md`](../slm/README.md) (SLM details).

---

## At a glance

| | |
|---|---|
| Machine | ASUS ExpertCenter D701MER, hostname `LAB-208-02-PC` |
| OS | Windows 11 Pro (build 26100), x64 |
| CPU | Intel Core i5-14500: 14 cores / 20 threads |
| RAM | 32 GB |
| GPU (compute + SLM) | NVIDIA GeForce RTX 3050, **6 GB VRAM**, driver 596.49 (supports CUDA ≤ 13.2) |
| GPU (desktop monitor) | Intel UHD Graphics 770 (integrated) |
| Disk | C: 952 GB (≈ 834 GB free) |
| Network | Ethernet, **100 Mbps** (large downloads are slow) |
| Windows account | `molab`, a **standard user**. Installs need a UAC prompt approved at the PC. |

## Displays

| Windows name | Device | Resolution | Driven by | Position |
|---|---|---|---|---|
| `DISPLAY5` (primary) | Philips 27E1N1200A monitor | 1920×1080 @ 60 Hz | Intel UHD 770 | (0, 0) |
| `DISPLAY1` | **Meadowlark SLM** | 1920×1200 @ 60 Hz | RTX 3050 (HDMI) | (1920, 1080) |

- The SLM is a **second monitor**. Code drives it by drawing a fullscreen window on that display.
- The SLM is offset diagonally from the monitor. Meadowlark recommends placing it *directly to the right* of the primary display.
- Plan: move the desktop monitor to the NVIDIA card later. Windows display numbers can change when cables move, so **never hard-code `DISPLAY1`**. Find the display that is 1920×1200.

## Connected devices

| Device | Interface | Status |
|---|---|---|
| Meadowlark 1920×1200 SLM, SN 8125 | HDMI (RTX 3050) + USB serial **COM3** (FTDI FT230X) | Working. See [`../slm`](../slm). |
| Camera: Thorlabs Zelux CS165CU1 (colour), SN 35287 | USB3 | Working (2026-12-06). Driver and SDK from ThorCam. See [`onn/hardware/zelux.md`](../../onn/hardware/zelux.md). |
| Camera: VA Imaging (model TBD) | USB3 / GigE, probably GenICam | **Not connected yet.** Needs the vendor SDK or GenTL `.cti` file. Python: `harvesters` (installed). |
| Power meter: Thorlabs PM100 / PM400 | USB (VISA) | **Not connected yet.** NI-VISA installed; Thorlabs Optical Power Monitor driver **still to install**. Python: `pyvisa`, `ThorlabsPM100` (installed). |
| COM1, COM2 | Motherboard serial | Unused |

## Installed software

| Software | Version | Notes |
|---|---|---|
| Git for Windows | 2.56.1 | `core.autocrlf=true`, `init.defaultBranch=main`, `pull.rebase=false` |
| GitHub CLI (`gh`) | 2.106.0 | Logged in as **YGertelTau** over SSH (key `~/.ssh/id_ed25519`, no passphrase) |
| uv | 0.13.12 | Python and virtual-environment manager |
| Python | 3.12.16 | Managed by uv. There is **no system Python**: `python` on PATH is the Microsoft Store stub. |
| VS Code | 1.148.0 | |
| NI-VISA | 26.5 | Includes NI Package Manager |
| Meadowlark Blink 1920 HDMI + SDK | 1.1.4.124 | `C:\Program Files\Meadowlark Optics\Blink 1920 HDMI` |
| NVIDIA driver / Control Panel / NVIDIA App | 596.49 | |
| FTDI VCP driver | 2.12.36.20 | For the SLM controller's USB serial link |
| Thorlabs ThorCam | 3.7.0.6 | Zelux driver, native camera SDK and docs, `C:\Program Files\Thorlabs\Scientific Imaging` |
| Poppler | 26.09.0 | PDF tools (`pdftotext`, `pdftoppm`), installed with winget |

Git commit identity on this PC: `lab-system`.

## Python environment

The repo is cloned at `C:\Users\molab\Final-Project---ONN`, with a uv virtual environment in `.venv` (gitignored).

```powershell
cd C:\Users\molab\Final-Project---ONN
.venv\Scripts\activate          # or select .venv as the interpreter in VS Code
```

Key packages:

| Package | Version | Purpose |
|---|---|---|
| numpy / scipy / matplotlib | 2.5.5 / 1.18.1 / 3.11.2 | Numerics, plotting |
| slmsuite | 0.5.0 | SLM, camera and hologram framework. See the SLM notes before using its Meadowlark driver. |
| cupy-cuda12x[ctk] | 14.2.0 | GPU arrays. CUDA 12.9 runtime comes from pip wheels; the CUDA Toolkit is **not** installed. |
| pyserial | 3.5 | COM ports |
| pyvisa / ThorlabsPM100 | 1.16.2 / 1.2.2 | Power meter |
| harvesters / genicam | 1.4.3 / 1.6.0 | GenICam cameras |
| opencv-python | 5.1.0 | Image processing |
| h5py, tqdm | 3.16.0 / 4.70.1 | Data files, progress bars |
| thorlabs-tsi-sdk | 0.0.8 | Zelux camera. Not on PyPI: install from ThorCam's zip (see [`onn/hardware/zelux.md`](../../onn/hardware/zelux.md)). |
| pypdf | 7.2.0 | Reading the vendor PDF manuals |
| jupyterlab, ipykernel, ipywidgets | 4.6.6 / 7.4.0 / 8.1.9 | Notebooks |

To recreate the environment:

```powershell
uv python install 3.12
uv venv --python 3.12 .venv
uv pip install --python .venv numpy scipy matplotlib jupyterlab ipykernel ipywidgets slmsuite "cupy-cuda12x[ctk]" pyserial pyvisa ThorlabsPM100 harvesters opencv-python tqdm h5py
```

> `pyproject.toml` in the repo root is deliberately minimal and covers only the `onn` package
> (`pip install -e .[lab]`). The lab environment above is a superset of it.
> CuPy prints `CUDA path could not be detected`. This is harmless, because it uses the pip-installed CUDA libraries.

---

## Constraints for code that will run here

These are the points that matter when you write code elsewhere and run it on this PC.

### Platform
- **Windows x64 only** for anything that touches hardware: the Meadowlark DLLs, the FTDI and VISA drivers and the camera SDK are all Windows builds.
- Use `pathlib`, and never assume POSIX paths or shells. Vendor install paths contain spaces.
- Keep hardware access behind an interface, so the same code runs on a dev laptop with **simulated** devices (slmsuite has simulated SLM and camera classes) and on this PC with real ones.

### The SLM needs a real, interactive desktop
- Code drives the SLM by opening a **fullscreen window** on the SLM display. That only works in a session logged in **at the console** (or through RustDesk or a similar tool that shares the real screen).
- **Remote Desktop (RDP) breaks this.** RDP replaces the physical monitors with a virtual display, so the SLM is no longer reachable.
- **Plain SSH also can't drive it.** It runs in a background session with no desktop. See the [SSH plan](ssh_setup_suggestion.md) for the Task Scheduler workaround.

### One owner per device
- Only **one process** at a time can use the SLM (its window and COM3), the camera or the power meter.
- **Close Blink HDMI** (`BlinkHdmi.exe`) before running scripts, and vice versa.
- **Close ThorCam** before using the camera from Python. With ThorCam open, the SDK still opens the camera but every frame times out.
- Always close devices in `finally` blocks or context managers. A crashed script can leave COM3 or the camera locked until its Python process is killed.

### GPU
- **6 GB VRAM.** A single 1920×1200 complex64 field is about 18 MB, so plenty fit, but large stacks, batched optimisation or padded FFTs can exhaust it.
- Use `cupy` for CUDA 12. There is no PyTorch or JAX here yet. If you add one, pick a CUDA 12 build, and check that it won't pull in a second, conflicting CUDA runtime.
- The same GPU drives the SLM display, so heavy GPU work can delay frame updates.

### SLM timing and data
- **60 Hz** maximum frame rate, and HDMI writes are synchronous. Allow about **10 ms** for the liquid crystal to settle after each frame before measuring (Meadowlark's figure).
- The SLM is **10-bit**, and the SDK expects 10-bit frames packed into RGBA. The quick alternative is 8-bit (256 levels). Details: [`../slm/README.md`](../slm/README.md).
- **slmsuite 0.5.0's Meadowlark driver does not work with the installed SDK (1.1.4.124) as is.** Use or write a thin wrapper.

### Network and installs
- 100 Mbps link: plan for slow `pip`/`uv` installs of large packages such as CUDA wheels.
- `molab` is not an admin. Anything installed system-wide needs someone at the PC to approve the UAC prompt.
- Whether remote access (SSH port, RustDesk) is allowed is **waiting on TAU IT**.

### Git workflow
- Develop elsewhere, push, then `git pull` on this PC. Avoid editing code directly here.
- ⚠️ This PC is authenticated as a **personal GitHub account** (YGertelTau), so anyone using `molab` can push as that account. The plan is to move to read-only deploy keys or a lab organization. See the [SSH plan](ssh_setup_suggestion.md).

---

## Open items

- [ ] Set the SLM's NVIDIA colour settings (RGB, 8 bpc, **Full** range) and confirm them. See [SLM README](../slm/README.md#display--nvidia-settings).
- [ ] Move the SLM display directly to the right of the primary monitor.
- [ ] Decide whether to store the SLM LUT in the controller's permanent memory (`Store_lut`).
- [ ] Write a custom LUT for **633 nm** (the factory LUT is for 635 nm).
- [x] `MeadowlarkHDMI` wrapper for slmsuite: `onn/hardware/meadowlark_slmsuite.py` (wraps our `MeadowlarkSLM`).
- [x] Zelux camera: ThorCam installed, Python adapter in [`onn/hardware/zelux.md`](../../onn/hardware/zelux.md).
- [ ] When wavefront correction is needed: a Zelux camera wrapper for slmsuite, then `FourierSLM.wavefront_calibrate` (not before; see [SLM README](../slm/README.md#slmsuite-what-we-use-what-still-overlaps-when-to-migrate-decided-2026-12-13)).
- [ ] Camera: get the VA Imaging model, then install its SDK or GenTL producer and write an slmsuite camera wrapper.
- [ ] Install the Thorlabs Optical Power Monitor driver; confirm the PM shows up in `pyvisa`.
- [ ] IT approval for RustDesk and an SSH port. Then implement the [SSH plan](ssh_setup_suggestion.md).
- [ ] Decide on GitHub access for the shared PC (deploy keys or org) and log out the personal account.
