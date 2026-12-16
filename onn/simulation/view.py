"""
Plots for Fields and transfer functions, in physical units (mm, cycles/mm).

    show(u)                                   # |A|, φ, I and the spectrum of one field
    show(u_in, u_out, titles=["in", "out"])   # one row per field: before / after
    show_H(H, u)                              # |H| and arg H of a transfer function

Axes are math-style (y up, origin at the centre pixel). The phase is blanked where the
amplitude is below 1e-3 of its peak, where it is noise. The spectrum is log |U|²
normalized to its peak; f_max / x_max_mm zoom in.
"""

import matplotlib.pyplot as plt
import numpy as np

_FLOOR_DB = -60


def _zoom(ax, lim):
    if lim is not None:
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)


def _log(p):
    p = p / p.max() if p.max() > 0 else p
    return 10 * np.log10(np.maximum(p, 10 ** (_FLOOR_DB / 10)))


def show(*fields, titles=None, x_max_mm=None, f_max=None, panel_in=3.0):
    """One row per field: amplitude, phase, intensity, spectrum (dB). Returns the figure."""
    titles = titles or [""] * len(fields)
    fig, axes = plt.subplots(len(fields), 4, figsize=(4 * panel_in + 2, panel_in * len(fields)),
                             squeeze=False, constrained_layout=True)
    for row, u, title in zip(axes, fields, titles):
        A = u.A
        phase = np.where(A > 1e-3 * A.max(), u.phase, np.nan)
        panels = [(A, "viridis", "|A|", None), (phase, "twilight", "φ [rad]", (-np.pi, np.pi)),
                  (u.I, "inferno", "I = |A|²", None)]
        for ax, (img, cmap, name, lim) in zip(row, panels):
            im = ax.imshow(img, extent=u.extent, origin="lower", cmap=cmap,
                           vmin=lim and lim[0], vmax=lim and lim[1])
            ax.set_title(f"{title}  {name}".strip())
            ax.set_xlabel("x [mm]")
            ax.set_ylabel("y [mm]")
            _zoom(ax, x_max_mm)
            fig.colorbar(im, ax=ax, shrink=0.8)
        ax = row[3]
        im = ax.imshow(_log(np.abs(u.spectrum()) ** 2), extent=u.f_extent, origin="lower",
                       cmap="magma", vmin=_FLOOR_DB, vmax=0)
        ax.set_title(f"{title}  |U(fx,fy)|² [dB]".strip())
        ax.set_xlabel("fx [cycles/mm]")
        ax.set_ylabel("fy [cycles/mm]")
        _zoom(ax, f_max)
        fig.colorbar(im, ax=ax, shrink=0.8)
    return fig


def show_H(H, g, f_max=None, title="H", panel_in=3.0):
    """|H| and arg H on g's frequency grid. Returns the figure."""
    H = np.asarray(H)
    fig, axes = plt.subplots(1, 2, figsize=(2 * panel_in + 1.5, panel_in), constrained_layout=True)
    mag = np.abs(H)
    arg = np.where(mag > 1e-3 * max(mag.max(), 1e-300), np.angle(H), np.nan)
    for ax, img, cmap, name, lim in [(axes[0], mag, "gray", f"|{title}|", (0, None)),
                                     (axes[1], arg, "twilight", f"arg {title} [rad]", (-np.pi, np.pi))]:
        im = ax.imshow(img, extent=g.f_extent, origin="lower", cmap=cmap, vmin=lim[0], vmax=lim[1])
        ax.set_title(name)
        ax.set_xlabel("fx [cycles/mm]")
        ax.set_ylabel("fy [cycles/mm]")
        _zoom(ax, f_max)
        fig.colorbar(im, ax=ax, shrink=0.8)
    return fig


def _selftest():
    import matplotlib
    matplotlib.use("Agg")
    from onn.processing.field import from_amp_phase, gaussian, grid, vortex
    from onn.simulation.systems import circ

    g = grid((64, 64), dx_mm=0.01)
    u = from_amp_phase(g, gaussian(g, 0.1), vortex(g))
    fig = show(u, u * 0.0, titles=["vortex", "dark"], x_max_mm=0.2, f_max=20)
    assert len(fig.axes) == 16                       # 2 rows × 4 panels, + 8 colorbars
    assert len(show_H(circ(g, 10), g).axes) == 4
    plt.close("all")
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
