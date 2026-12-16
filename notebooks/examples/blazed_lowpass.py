"""
Ideal blazed grating (pure x-tilt, uniform amplitude) through the low-pass filter.

Sweeps circular and gaussian irises over a set of cutoffs, for two carriers:
  - kx = 0.08      cyc/px (0.08*512 = 40.96 periods: does NOT tile the frame)
  - kx = 40/512    cyc/px (exactly 40 periods: tiles the periodic FFT frame)

Saves figures and a summary table to results/ next to this file.

Run from the repo root:
    python notebooks/examples/blazed_lowpass.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from onn.processing.field import from_amp_phase, grid, tilt  # noqa: E402
from onn.simulation.systems import circ, filter_H, gauss  # noqa: E402

HERE = Path(__file__).resolve().parent

SHAPE = (512, 512)
CUTOFFS = [0.02, 0.05, 0.08, 0.10, 0.20]
KINDS = ["circular", "gaussian"]
CARRIERS = {"kx0.08": 0.08, "kx40of512": 40 / 512}
EDGE_PX = 16  # border width used to separate edge artifacts from the interior
RESULTS = HERE / "results"
G = grid(SHAPE, dx_mm=1.0)  # 1 mm "pixels", so cycles/mm here read as cycles/pixel


def lowpass_filter(field, cutoff, kind):
    H = circ(G, cutoff) if kind == "circular" else gauss(G, cutoff)
    return filter_H(G.with_u(field), H).u


def metrics(field_in, field_out):
    e_in = np.sum(np.abs(field_in) ** 2)
    e_out = np.sum(np.abs(field_out) ** 2)
    amp = np.abs(field_out)
    border = np.ones(SHAPE, bool)
    border[EDGE_PX:-EDGE_PX, EDGE_PX:-EDGE_PX] = False
    # Phase residual against the ideal input tilt, weighted where there is light.
    resid = np.angle(field_out * np.conj(field_in))
    w = amp ** 2
    resid_rms = np.sqrt(np.sum(w * resid ** 2) / np.sum(w)) if np.sum(w) > 0 else np.nan
    return {
        "energy_ratio": e_out / e_in,
        "amp_mean": amp.mean(),
        "amp_min": amp.min(),
        "amp_max": amp.max(),
        "amp_dev_interior": np.max(np.abs(amp[~border] - amp[~border].mean())),
        "amp_dev_edge": np.max(np.abs(amp[border] - amp[~border].mean())),
        "phase_resid_rms_rad": resid_rms,
    }


def plot_spectrum(field, kx, tag):
    spec = np.fft.fftshift(np.abs(np.fft.fft2(field)))
    rows, cols = SHAPE
    fx = np.fft.fftshift(np.fft.fftfreq(cols))
    fy = np.fft.fftshift(np.fft.fftfreq(rows))
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    im = ax.imshow(np.log10(spec / spec.max() + 1e-12), extent=[fx[0], fx[-1], fy[-1], fy[0]],
                   cmap="magma", vmin=-8, vmax=0)
    fig.colorbar(im, ax=ax, label="log10 |FFT| (norm.)")
    t = np.linspace(0, 2 * np.pi, 400)
    for c in CUTOFFS:
        ax.plot(c * np.cos(t), c * np.sin(t), lw=1, label=f"iris {c}")
    ax.plot(kx, 0, "c+", ms=12, mew=1.5, label=f"carrier {kx:.6g}")
    ax.set_xlim(-0.25, 0.25)
    ax.set_ylim(0.25, -0.25)
    ax.set_xlabel("fx [cyc/px]")
    ax.set_ylabel("fy [cyc/px]")
    ax.set_title(f"Input spectrum, kx={kx:.6g} (kx*cols={kx * cols:.2f})")
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(RESULTS / f"spectrum_{tag}.png", dpi=120)
    plt.close(fig)


def plot_sweep(field, outs, mets, kx, kind, tag):
    n = len(CUTOFFS)
    fig, axes = plt.subplots(3, n, figsize=(3.2 * n, 9.5))
    for j, c in enumerate(CUTOFFS):
        out, m = outs[c], mets[c]
        amp = np.abs(out)
        a = axes[0, j].imshow(amp, cmap="gray")
        fig.colorbar(a, ax=axes[0, j], fraction=0.046)
        axes[0, j].set_title(f"cut {c}  E={m['energy_ratio']:.3g}\n|amp| [{amp.min():.2g}, {amp.max():.2g}]",
                             fontsize=9)
        p = axes[1, j].imshow(np.angle(out), cmap="twilight", vmin=-np.pi, vmax=np.pi)
        fig.colorbar(p, ax=axes[1, j], fraction=0.046)
        axes[1, j].set_title("phase [rad]", fontsize=9)
        r = axes[2, j].imshow(np.angle(out * np.conj(field)), cmap="RdBu", vmin=-np.pi, vmax=np.pi)
        fig.colorbar(r, ax=axes[2, j], fraction=0.046)
        axes[2, j].set_title(f"phase - input tilt\nrms {m['phase_resid_rms_rad']:.2g} rad", fontsize=9)
        for ax in axes[:, j]:
            ax.set_xticks([])
            ax.set_yticks([])
    fig.suptitle(f"Blazed tilt kx={kx:.6g} cyc/px, {kind} iris", fontsize=12)
    fig.tight_layout()
    fig.savefig(RESULTS / f"sweep_{tag}_{kind}.png", dpi=100)
    plt.close(fig)


def plot_energy(all_mets):
    fig, ax = plt.subplots(figsize=(6, 4))
    for tag, kx in CARRIERS.items():
        for kind, ls in zip(KINDS, ["-", "--"]):
            e = [all_mets[(tag, kind, c)]["energy_ratio"] for c in CUTOFFS]
            ax.plot(CUTOFFS, e, ls, marker="o", label=f"{kind}, kx={kx:.6g}")
    ax.axvline(0.08, color="gray", lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_xlabel("cutoff [cyc/px]")
    ax.set_ylabel("sum|out|^2 / sum|in|^2")
    ax.set_title("Energy throughput vs cutoff")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "energy_ratio.png", dpi=120)
    plt.close(fig)


def main():
    RESULTS.mkdir(exist_ok=True)
    all_mets = {}
    for tag, kx in CARRIERS.items():
        field = from_amp_phase(G, 1.0, tilt(G, kx)).u
        plot_spectrum(field, kx, tag)
        for kind in KINDS:
            outs, mets = {}, {}
            for c in CUTOFFS:
                outs[c] = lowpass_filter(field, c, kind)
                mets[c] = all_mets[(tag, kind, c)] = metrics(field, outs[c])
            plot_sweep(field, outs, mets, kx, kind, tag)
    plot_energy(all_mets)

    cols = ["energy_ratio", "amp_mean", "amp_min", "amp_max",
            "amp_dev_interior", "amp_dev_edge", "phase_resid_rms_rad"]
    lines = ["| kx | kind | cutoff | " + " | ".join(cols) + " |",
             "|" + "---|" * (3 + len(cols))]
    for (tag, kind, c), m in all_mets.items():
        lines.append(f"| {CARRIERS[tag]:.6g} | {kind} | {c} | "
                     + " | ".join(f"{m[k]:.3e}" for k in cols) + " |")
    table = "\n".join(lines)
    (RESULTS / "metrics.md").write_text(
        f"Shape {SHAPE}, edge band {EDGE_PX}px. amp_dev_* = max |amp - interior mean|.\n\n"
        + table + "\n", encoding="utf-8")
    print(table)


if __name__ == "__main__":
    main()
