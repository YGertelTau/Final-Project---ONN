"""
Wavefront explorer: the SLM → free space → element → free space → sensor chain, with every
choice on a widget.

    u_slm = A(x,y)·exp(jφ(x,y))           illumination A on the SLM showing phase mask φ
      → free space z1 → element (iris / lens / Fourier-plane H) → free space z2 → u_sensor

In a notebook:   from onn.simulation.explorer import explore;  explore()
Same thing in code (the explorer prints this call for its current settings):
    stages = run(g, "blazed", {"period_px": 16, "depth": 1.0}, "gaussian", {"w_mm": 1.0},
                 "lens", {"f_mm": 200.0, "aperture_mm": 2.0}, z1_mm=100, z2_mm=200, pad_factor=2)
    u_slm, u_before, u_after, u_sensor = stages

Every element is a part from elements.py or a model from ideal.py: iris and lens act where
they sit (u·t); "H: ..." and "ideal ..." are closed-form models (ideal.py). The chain itself
is System(FreeSpace(z1), element, FreeSpace(z2)) applied to the SLM field.

To add an option, add an entry to MASKS / AMPLITUDES / ELEMENTS:
    name: (function(**params) or function(g, **params), {param: (default, min, max, step)})
MASKS / AMPLITUDES functions take the grid and return φ / A arrays (masks.py has the phase
masks); ELEMENTS functions take only the parameters and return an element.
An int default and step give an integer slider.
"""

import warnings

import numpy as np
import matplotlib.pyplot as plt

from onn.lab_constants import SLM_PITCH_UM
from onn.processing import masks
from onn.processing.field import disk, from_amp_phase, gaussian, grid, pad
from onn.simulation.elements import Aperture, FreeSpace, Lens, Slit, System
from onn.simulation.ideal import Ideal4f, IdealFilter, IdealFourierTransform
from onn.simulation.systems import circ, gauss, iris_at_fourier, rect
from onn.simulation.view import show

_PERIOD = (16, 2, 128, 1)       # grating period in grid pixels (SLM pixels at the default pitch)
_DEPTH = (1.0, 0.0, 1.5, 0.05)  # fraction of the full modulation (2π for blazed, π for binary)
_F = (200.0, 100.0, 2000.0, 10.0)  # f ≥ 100 mm keeps a lens phase sampled on an 8 µm grid

MASKS = {
    "flat":       (masks.flat, {}),
    "blazed":     (masks.blazed, {"period_px": _PERIOD, "depth": _DEPTH}),
    "binary":     (masks.binary, {"period_px": _PERIOD, "depth": _DEPTH}),
    "sinusoidal": (masks.sinusoidal, {"period_px": _PERIOD, "depth": _DEPTH}),
    "vortex":     (masks.vortex, {"charge": (1, -10, 10, 1)}),
    "lens":       (masks.lens_phase, {"f_mm": _F}),
}

AMPLITUDES = {
    "uniform":  (lambda g: np.ones(g.shape), {}),
    "gaussian": (gaussian, {"w_mm": (1.0, 0.05, 3.0, 0.05)}),
    "aperture": (disk, {"radius_mm": (0.5, 0.05, 2.0, 0.05)}),
}

_CUT = (5.0, 0.5, 60.0, 0.5)    # cycles/mm
_R = (1.0, 0.05, 4.0, 0.05)     # mm
ELEMENTS = {
    "none":            (lambda: System(), {}),
    "iris":            (Aperture, {"radius_mm": _R}),
    "slit (x)":        (Slit, {"half_width_mm": _R}),
    "lens":            (Lens, {"f_mm": _F, "aperture_mm": (4.0, 0.1, 4.0, 0.1)}),
    "H: low-pass":     (lambda cutoff: IdealFilter(circ, cutoff=cutoff), {"cutoff": _CUT}),
    "H: gauss":        (lambda sigma: IdealFilter(gauss, sigma=sigma), {"sigma": _CUT}),
    "H: slit (x)":     (lambda half_width: IdealFilter(rect, half_width_x=half_width, half_width_y=1e9),
                        {"half_width": _CUT}),
    "H: block DC":     (lambda radius: IdealFilter(lambda g, r: 1 - circ(g, r), r=radius),
                        {"radius": (1.0, 0.1, 20.0, 0.1)}),
    "ideal 2f (FT)":   (IdealFourierTransform, {"f_mm": _F}),
    "ideal 4f + iris": (lambda f_mm, radius_mm: Ideal4f(f_mm, pupil=iris_at_fourier,
                                                        radius_mm=radius_mm, f_mm=f_mm),
                        {"f_mm": _F, "radius_mm": _R}),
}


def run(g, mask, mask_p, amp, amp_p, elem, elem_p, z1_mm=0.0, z2_mm=0.0, pad_factor=1):
    """The chain. Returns (u_slm, u_before_element, u_after_element, u_sensor).
    pad_factor > 1 zero-pads around the SLM field, so light leaving the SLM window has room
    to travel instead of wrapping around the frame (FFT propagation is periodic)."""
    u = from_amp_phase(g, AMPLITUDES[amp][0](g, **amp_p), MASKS[mask][0](g, **mask_p))
    if pad_factor > 1:
        u = pad(u, tuple(pad_factor * n for n in g.shape))
    chain = System(FreeSpace(z1_mm), ELEMENTS[elem][0](**elem_p), FreeSpace(z2_mm))
    return tuple(f for _, f in chain.trace(u))


def edge_fraction(u, border=0.05):
    """Power in the outer `border` of the frame: light that probably wrapped around."""
    ny, nx = (max(1, int(border * n)) for n in u.shape)
    inner = u.I[ny:-ny, nx:-nx].sum()
    return 1 - inner / max(u.I.sum(), 1e-300)


def plot_orders(fields, titles, f_max=None):
    """Power along the fy = 0 cut of each spectrum (normalized to its own total). Periodic
    fields have single-pixel orders that the 2-D dB image hides."""
    fig, ax = plt.subplots(figsize=(14, 2.8), constrained_layout=True)
    for u, t in zip(fields, titles):
        P = np.abs(u.spectrum()[u.shape[0] // 2]) ** 2
        ax.plot(u.fx, P / max(P.sum(), 1e-300), label=t)
    ax.set_xlabel("fx [cycles/mm]")
    ax.set_ylabel("power fraction")
    ax.legend()
    if f_max:
        ax.set_xlim(-f_max, f_max)
    return fig


def explore(shape=(512, 512), dx_mm=SLM_PITCH_UM * 1e-3):
    """The widget UI. Put it last in a notebook cell so the cell displays it."""
    import ipywidgets as W
    from IPython.display import clear_output

    g = grid(shape, dx_mm)
    style = {"description_width": "initial"}
    col = W.Layout(width="25%")

    def slider(name, default, lo, hi, step):
        cls = W.IntSlider if isinstance(default, int) and isinstance(step, int) else W.FloatSlider
        return cls(value=default, min=lo, max=hi, step=step, description=name,
                   continuous_update=False, style=style)

    def section(title, table, default):
        """A dropdown plus the sliders of the selected option (the others are hidden)."""
        dd = W.Dropdown(options=list(table), value=default, description=title, style=style)
        params = {k: {p: slider(p, *s) for p, s in spec.items()} for k, (_, spec) in table.items()}
        box = W.VBox(list(params[dd.value].values()))
        dd.observe(lambda _: setattr(box, "children", list(params[dd.value].values())), "value")
        values = lambda: (dd.value, {p: w.value for p, w in params[dd.value].items()})
        widgets = [dd] + [w for ps in params.values() for w in ps.values()]
        return [dd, box], values, widgets

    mask_ui, mask_v, mask_w = section("phase φ", MASKS, "blazed")
    amp_ui, amp_v, amp_w = section("beam A", AMPLITUDES, "gaussian")
    elem_ui, elem_v, elem_w = section("element", ELEMENTS, "lens")
    z1 = slider("z1_mm (SLM → element)", 100.0, 0.0, 1000.0, 1.0)
    z2 = slider("z2_mm (element → sensor)", 200.0, 0.0, 1000.0, 1.0)
    pad_f = W.Dropdown(options=[1, 2, 4], value=2, description="pad ×", style=style)
    x_max = slider("view x_max_mm", 2.0, 0.05, 4 * dx_mm * max(shape), 0.05)
    f_max = slider("view f_max", 40.0, 1.0, 1 / (2 * dx_mm), 1.0)
    controls = W.HBox([
        W.VBox([W.HTML("<b>SLM</b>")] + mask_ui + amp_ui, layout=col),
        W.VBox([W.HTML("<b>free space</b>"), z1, z2, pad_f], layout=col),
        W.VBox([W.HTML("<b>iris / lens / filter</b>")] + elem_ui, layout=col),
        W.VBox([W.HTML("<b>view</b>"), x_max, f_max], layout=col),
    ])
    out = W.Output()

    def render(_=None):
        (m, mp), (a, ap), (e, ep) = mask_v(), amp_v(), elem_v()
        with out:
            clear_output(wait=True)
            with warnings.catch_warnings(record=True) as caught:   # the parts' sampling checks
                warnings.simplefilter("always")
                stages = run(g, m, mp, a, ap, e, ep, z1.value, z2.value, pad_f.value)
            print(f"run(g, {m!r}, {mp}, {a!r}, {ap}, {e!r}, {ep}, "
                  f"z1_mm={z1.value}, z2_mm={z2.value}, pad_factor={pad_f.value})")
            print(f"power at sensor: {stages[3].power / stages[0].power:.4f} of the SLM's")
            for msg in dict.fromkeys(str(c.message) for c in caught):
                print("WARNING:", msg)
            wrap = max(edge_fraction(s) for s in stages[1:])
            if wrap > 0.01:
                print(f"WARNING: {wrap:.1%} of the light reaches the frame edge and wraps "
                      "around: raise pad ×, or shorten z")
            titles = ["SLM", f"after z1 = {z1.value:g} mm", f"after {e}",
                      f"sensor (z2 = {z2.value:g} mm)"]
            show(*stages, titles=titles, x_max_mm=x_max.value, f_max=f_max.value)
            plot_orders([stages[0], stages[3]], [titles[0], titles[3]], f_max.value)
            plt.show()

    for w in mask_w + amp_w + elem_w + [z1, z2, pad_f, x_max, f_max]:
        w.observe(render, "value")
    render()
    return W.VBox([controls, out])


def _selftest():
    import matplotlib
    matplotlib.use("Agg")
    g = grid((256, 256), 0.008)

    # flat field, no element, no distance is the identity
    stages = run(g, "flat", {}, "uniform", {}, "none", {})
    assert all(np.allclose(s.u, 1) for s in stages)

    # ideal blazed grating: all light in +1 at 1/period → a 5 c/mm low-pass blocks it all;
    # depth 0.8 leaves the 0th order (sinc²(0.8) ≈ 5.5%) passing
    p = {"period_px": 16, "depth": 1.0}
    assert run(g, "blazed", p, "uniform", {}, "H: low-pass", {"cutoff": 5.0})[2].power < 1e-20
    u, _, uH, _ = run(g, "blazed", {**p, "depth": 0.8}, "uniform", {}, "H: low-pass", {"cutoff": 5.0})
    assert abs(uH.power / u.power - np.sinc(0.8) ** 2) < 5e-3, uH.power / u.power

    # SLM → z1 → lens f → z2 = f: the focal plane. The grating's +1 order focuses at
    # x = λf/period whatever z1 is, and a closed iris cuts the power
    f = 200.0
    x_expect = g.wavelength_mm * f / (16 * g.dx_mm)
    for z1 in (0.0, 150.0):
        s = run(g, "blazed", p, "gaussian", {"w_mm": 0.5}, "lens",
                {"f_mm": f, "aperture_mm": 2.0}, z1, f, pad_factor=2)[3]
        iy, ix = np.unravel_index(np.argmax(s.I), s.shape)
        assert abs(s.x_mm[ix] - x_expect) < 2 * s.dx_mm and abs(s.y_mm[iy]) < s.dx_mm, (z1, s.x_mm[ix])
        assert edge_fraction(s) < 1e-3
    u, _, a, _ = run(g, "flat", {}, "gaussian", {"w_mm": 0.5}, "iris", {"radius_mm": 0.25})
    assert np.isclose(a.power / u.power, 1 - np.exp(-2 * 0.25 ** 2 / 0.5 ** 2), rtol=0.05)

    # every registry entry runs at its defaults, with padding and propagation
    defaults = lambda spec: {k: s[0] for k, s in spec.items()}
    for m, (_, ms) in MASKS.items():
        for a, (_, as_) in AMPLITUDES.items():
            for e, (_, es) in ELEMENTS.items():
                out = run(g, m, defaults(ms), a, defaults(as_), e, defaults(es), 10.0, 10.0, 2)[3]
                assert out.shape == (512, 512) and np.isfinite(out.u).all()

    plot_orders([u], ["u"], 40)
    try:
        import ipywidgets  # noqa: F401
    except ImportError:
        pass
    else:
        explore((128, 128))
    plt.close("all")
    print("selftest OK")


if __name__ == "__main__":
    _selftest()
