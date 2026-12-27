"""
Plots for Fields and transfer functions, in physical units (mm, cycles/mm).

    show(u)                                   # |A|, φ, I and the spectrum of one field
    show(u_in, u_out, titles=["in", "out"])   # one row per field: before / after
    show_H(H, u)                              # |H| and arg H of a transfer function
    show_frame(cam.capture(u), cam.max_count) # a camera frame (simulated or from the Zelux)

Axes are math-style (y up, origin at the centre pixel). The phase is blanked where the
amplitude is below 1e-3 of its peak, where it is noise. The spectrum is log |U|²
normalized to its peak; f_max / x_max_mm zoom in, and limits_mm zooms each row by itself. Camera frames are shown as the lab sees
them: pixel axes, row 0 at the top (so y points down, unlike the field plots).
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


def show(*fields, titles=None, x_max_mm=None, f_max=None, panel_in=3.0,
         limits_mm=None):
    """One row per field: amplitude, phase, intensity, spectrum (dB). Returns the figure.
    limits_mm: one (x0, x1, y0, y1) or None per field; a row's limits override x_max_mm."""
    titles = titles or [""] * len(fields)
    limits_mm = limits_mm or [None] * len(fields)
    if len(limits_mm) != len(fields):
        raise ValueError(f"{len(limits_mm)} limits for {len(fields)} fields")
    fig, axes = plt.subplots(len(fields), 4, figsize=(4 * panel_in + 2, panel_in * len(fields)),
                             squeeze=False, constrained_layout=True)
    for row, u, title, lims in zip(axes, fields, titles, limits_mm):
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
            if lims is not None:
                ax.set_xlim(lims[0], lims[1])
                ax.set_ylim(lims[2], lims[3])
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


def show_frame(img, max_count=None, spots=None, title="", panel_in=4.0):
    """
    A camera frame in counts: Camera.capture, FakeCamera.snap or a real Zelux frame.
    max_count marks saturated pixels (≥ max_count − 1, what the Zelux reads at full scale) in
    cyan and fixes the colour scale to 0..max_count. spots: blobs(...) output, circled and
    numbered in their order. Returns the figure.
    """
    img = np.asarray(img)
    rows, cols = img.shape
    fig, ax = plt.subplots(figsize=(panel_in * cols / rows + 1.2, panel_in), constrained_layout=True)
    im = ax.imshow(img, cmap="inferno", vmin=0, vmax=max_count, interpolation="nearest")
    fig.colorbar(im, ax=ax, shrink=0.8, label="counts")
    info = f"max {img.max():.4g}"
    if max_count is not None:
        ys, xs = np.nonzero(img >= max_count - 1)
        ax.plot(xs, ys, "s", color="cyan", ms=1, ls="none")
        info += f", saturated {len(xs)} px"
    for i, b in enumerate(spots or []):
        r = max(3.0, np.sqrt(4 * b["area"] / np.pi))          # area counts red sites (2×2 px each)
        ax.add_patch(plt.Circle((b["x"], b["y"]), r, fill=False, color="cyan"))
        ax.annotate(str(i), (b["x"] + r, b["y"] - r), color="cyan")
    ax.set_title(f"{title}  ({info})".strip())
    ax.set_xlabel("x = column [px]")
    ax.set_ylabel("y = row [px]")
    return fig


def _selftest():
    import matplotlib
    matplotlib.use("Agg")
    from onn.processing.field import from_amp_phase, gaussian, grid, vortex
    from onn.sim_table.ops import circ

    g = grid((64, 64), dx_mm=0.01)
    u = from_amp_phase(g, gaussian(g, 0.1), vortex(g))
    fig = show(u, u * 0.0, titles=["vortex", "dark"], x_max_mm=0.2, f_max=20)
    assert len(fig.axes) == 16                       # 2 rows × 4 panels, + 8 colorbars
    # per-row limits: the first row off-centre, the second keeps x_max_mm
    fig = show(u, u, x_max_mm=0.2, limits_mm=[(0.0, 0.1, -0.05, 0.05), None])
    assert np.allclose(fig.axes[0].get_xlim(), (0, 0.1)) and np.allclose(fig.axes[4].get_xlim(), (-0.2, 0.2))
    assert len(show_H(circ(g, 10), g).axes) == 4
    # a frame: saturated pixels counted, each spot circled
    img = np.zeros((40, 60))
    img[10, 20] = img[10, 21] = 1023
    fig = show_frame(img, 1023, spots=[dict(x=20.5, y=10, area=1), dict(x=40, y=30, area=4)])
    ax = fig.axes[0]
    assert "saturated 2 px" in ax.get_title() and len(ax.patches) == 2
    assert ax.get_ylim()[0] > ax.get_ylim()[1]          # row 0 at the top, as the lab sees it
    plt.close("all")
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
