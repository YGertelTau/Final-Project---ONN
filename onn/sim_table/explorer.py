"""
Wavefront explorer: the SLM → free space → element → free space → sensor chain, with every
choice on a widget.

    u_slm = A(x,y)·exp(jφ(x,y))           illumination A on the SLM showing phase mask φ
      → free space z1 → element (iris / lens / Fourier-plane H) → free space z2 → u_sensor

In a notebook:   from onn.sim_table.explorer import explore;  explore()
Same thing in code (the explorer prints this call for its current settings):
    stages = run(g, "blazed", {"period_px": 16, "depth": 1.0}, "gaussian", {"w_mm": 1.0},
                 "lens", {"f_mm": 200.0, "aperture_mm": 2.0}, z1_mm=100, z2_mm=200, pad_factor=2)
    u_slm, u_before, u_after, u_sensor = stages

Every element is a part from elements.py or a model from ideal.py: iris and lens act where
they sit (u·t); "H: ..." and "ideal ..." are closed-form models (ideal.py). The chain itself
is System(FreeSpace(z1), element, FreeSpace(z2)) applied to the SLM field.

To add an option, add an entry to MASKS / AMPLITUDES / ELEMENTS:
    name: (function(**params) or function(g, **params), {param: (default, min, max, step)})
or {param: (default, {label: value})} for a dropdown of fixed choices.
MASKS / AMPLITUDES functions take the grid and return φ / A arrays (masks.py has the phase
masks); ELEMENTS functions take only the parameters and return an element.
An int default and step give an integer slider.

The whole SLM is simulated; the plots zoom to the light (view_limits), so a small beam fills
its panel. The sensor row shows the real camera's area.
"""

import warnings

import numpy as np
import matplotlib.pyplot as plt

from onn.lab_constants import (CAMERA_PITCH_UM, CAMERA_SHAPE, BEAM_W_MM, LENS_CLEAR_FRACTION,
                               LENS_DIAMETERS_MM, SLM_PITCH_UM, SLM_SHAPE)
from onn.processing import masks
from onn.processing.field import disk, from_amp_phase, gaussian, grid, pad
from onn.sim_table.elements import Aperture, FreeSpace, Lens, Slit, System
from onn.sim_table.ideal import Ideal4f, IdealFilter, IdealFourierTransform
from onn.sim_table.ops import circ, gauss, iris_at_fourier, rect
from onn.sim_table.view import show

_PERIOD = (16, 2, 128, 1)       # grating period in grid pixels (SLM pixels at the default pitch)
_DEPTH = (1.0, 0.0, 1.5, 0.05)  # fraction of the full modulation (2π for blazed, π for binary)
_F = (200.0, 100.0, 2000.0, 10.0)  # f ≥ 100 mm keeps a lens phase sampled on an 8 µm grid
_LENS_R = {f"{name} (clear radius {d / 2 * LENS_CLEAR_FRACTION:.1f} mm)": round(d / 2 * LENS_CLEAR_FRACTION, 3)
           for name, d in LENS_DIAMETERS_MM.items()}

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
    "gaussian": (gaussian, {"w_mm": (BEAM_W_MM, 0.05, 3.0, 0.025)}),
    "aperture": (disk, {"radius_mm": (0.5, 0.05, 2.0, 0.05)}),
}

_CUT = (5.0, 0.5, 60.0, 0.5)    # cycles/mm
_R = (1.0, 0.05, 4.0, 0.05)     # mm
ELEMENTS = {
    "none":            (lambda: System(), {}),
    "iris":            (Aperture, {"radius_mm": _R}),
    "slit (x)":        (Slit, {"half_width_mm": _R}),
    "lens":            (Lens, {"f_mm": _F, "aperture_mm": (_LENS_R[list(_LENS_R)[1]], _LENS_R)}),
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


def light_center_w(u):
    """((x, y), w) in mm: the centroid of the light and its size, scaled so that a Gaussian
    beam gives its 1/e² radius (from the radius holding 90 % of the power)."""
    P = max(u.I.sum(), 1e-300)
    x, y = (u.I.sum(axis=0) @ u.x_mm) / P, (u.I.sum(axis=1) @ u.y_mm) / P
    r = np.hypot(u.X - x, u.Y - y)
    power, edges = np.histogram(r, bins=np.arange(0, r.max() + 2 * u.dx_mm, u.dx_mm), weights=u.I)
    r90 = np.interp(0.9 * P, np.r_[0, np.cumsum(power)], edges)
    return (x, y), r90 / np.sqrt(np.log(10) / 2)


def brightest_spot(u):
    """((x, y), w) in mm of the brightest spot: its peak, and the radius of the patch around
    it above 1/e² of the peak (w for a Gaussian spot)."""
    from scipy.ndimage import label
    iy, ix = np.unravel_index(np.argmax(u.I), u.shape)
    patches, _ = label(u.I >= u.I[iy, ix] * np.exp(-2))
    area = (patches == patches[iy, ix]).sum() * u.dx_mm ** 2
    return (u.x_mm[ix], u.y_mm[iy]), np.sqrt(area / np.pi)


def view_limits(center, half, extent, min_half=0.0):
    """(x0, x1, y0, y1): ±half around center, cut at extent (same order)."""
    half = max(half, min_half)
    (x, y), (x0, x1, y0, y1) = center, extent
    return max(x - half, x0), min(x + half, x1), max(y - half, y0), min(y + half, y1)


def camera_limits():
    """The area of the real camera, centred on the axis (mm)."""
    h, w = (n * CAMERA_PITCH_UM * 1e-3 / 2 for n in CAMERA_SHAPE)
    return -w, w, -h, h


def fraction_in(u, limits):
    """Fraction of the power inside (x0, x1, y0, y1)."""
    x0, x1, y0, y1 = limits
    ix, iy = (u.x_mm >= x0) & (u.x_mm <= x1), (u.y_mm >= y0) & (u.y_mm <= y1)
    return u.I[np.ix_(iy, ix)].sum() / max(u.I.sum(), 1e-300)


def lens_is_sampled(u, f_mm):
    """True when < 0.1 % of the light at the lens is where its phase aliases or the frame
    ends, so a real lens wider than that is still simulated correctly."""
    r_ok = min(u.wavelength_mm * f_mm / (2 * u.dx_mm), abs(u.x_mm[0]), abs(u.y_mm[0]))
    return u.I[u.X ** 2 + u.Y ** 2 > r_ok ** 2].sum() < 1e-3 * u.I.sum()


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


def explore(shape=SLM_SHAPE, dx_mm=SLM_PITCH_UM * 1e-3):
    """The widget UI. Put it last in a notebook cell so the cell displays it."""
    import ipywidgets as W
    from IPython.display import clear_output

    g = grid(shape, dx_mm)
    style = {"description_width": "initial"}
    col = W.Layout(width="25%")

    def control(name, default, *spec):
        """A slider for (min, max, step), a dropdown for ({label: value},)."""
        if len(spec) == 1:
            return W.Dropdown(options=list(spec[0].items()), value=default, description=name, style=style)
        lo, hi, step = spec
        cls = W.IntSlider if isinstance(default, int) and isinstance(step, int) else W.FloatSlider
        return cls(value=default, min=lo, max=hi, step=step, description=name,
                   continuous_update=False, style=style)

    def section(title, table, default):
        """A dropdown plus the sliders of the selected option (the others are hidden)."""
        dd = W.Dropdown(options=list(table), value=default, description=title, style=style)
        params = {k: {p: control(p, *s) for p, s in spec.items()} for k, (_, spec) in table.items()}
        box = W.VBox(list(params[dd.value].values()))
        dd.observe(lambda _: setattr(box, "children", list(params[dd.value].values())), "value")
        values = lambda: (dd.value, {p: w.value for p, w in params[dd.value].items()})
        widgets = [dd] + [w for ps in params.values() for w in ps.values()]
        return [dd, box], values, widgets

    mask_ui, mask_v, mask_w = section("phase φ", MASKS, "blazed")
    amp_ui, amp_v, amp_w = section("beam A", AMPLITUDES, "gaussian")
    elem_ui, elem_v, elem_w = section("element", ELEMENTS, "lens")
    z1 = control("z1_mm (SLM → element)", 100.0, 0.0, 1000.0, 1.0)
    z2 = control("z2_mm (element → sensor)", 200.0, 0.0, 1000.0, 1.0)
    pads = [1, 2, 4] if np.prod(shape) <= 1024 ** 2 else [1, 2]     # ×4 of the full SLM takes gigabytes
    pad_f = W.Dropdown(options=pads, value=2, description="pad ×", style=style)
    zoom = control("view size (× beam w)", 3.0, 0.5, 50.0, 0.5)
    f_max = control("view f_max", 40.0, 1.0, 1 / (2 * dx_mm), 1.0)
    controls = W.HBox([
        W.VBox([W.HTML("<b>SLM</b>")] + mask_ui + amp_ui, layout=col),
        W.VBox([W.HTML("<b>free space</b>"), z1, z2, pad_f], layout=col),
        W.VBox([W.HTML("<b>iris / lens / filter</b>")] + elem_ui, layout=col),
        W.VBox([W.HTML("<b>view</b>"), zoom, f_max], layout=col),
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
            center, w = light_center_w(stages[0])
            slm = view_limits(center, zoom.value * w, g.extent)
            print(f"SLM: beam w = {w:.3g} mm, showing {slm[1] - slm[0]:.2f} × {slm[3] - slm[2]:.2f} mm "
                  f"of {g.shape[1] * g.dx_mm:.2f} × {g.shape[0] * g.dx_mm:.2f} mm")
            cam = camera_limits()
            spot, w_spot = brightest_spot(stages[3])
            print(f"sensor: brightest spot at x = {spot[0]:.3f}, y = {spot[1]:.3f} mm, w = {w_spot:.3g} mm; "
                  f"{fraction_in(stages[3], cam):.1%} of the light there is on the camera")
            fine = e != "lens" or lens_is_sampled(stages[1], ep["f_mm"])
            for msg in dict.fromkeys(str(c.message) for c in caught):
                if fine and msg.startswith("Lens("):          # no light where the lens isn't sampled
                    continue
                print("WARNING:", msg)
            wrap = max(edge_fraction(s) for s in stages[1:])
            if wrap > 0.01:
                print(f"WARNING: {wrap:.1%} of the light reaches the frame edge and wraps "
                      "around: raise pad ×, or shorten z")
            titles = ["SLM", f"after z1 = {z1.value:g} mm", f"after {e}",
                      f"sensor (z2 = {z2.value:g} mm)"]
            follow = [view_limits(c, zoom.value * wi, s.extent, 10 * s.dx_mm)
                      for s, (c, wi) in ((s, light_center_w(s)) for s in stages[1:3])]
            show(*stages, titles=titles, limits_mm=[slm, *follow, cam], f_max=f_max.value)
            plot_orders([stages[0], stages[3]], [titles[0], titles[3]], f_max.value)
            plt.show()

    for w in mask_w + amp_w + elem_w + [z1, z2, pad_f, zoom, f_max]:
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

    # the view follows the light: w of a Gaussian, wherever it is; uniform light fills the SLM
    b = from_amp_phase(g, gaussian(g, 0.2, x0_mm=0.3, y0_mm=-0.1))
    for (x, y), w in (light_center_w(b), brightest_spot(b)):
        assert np.allclose((x, y), (0.3, -0.1), atol=g.dx_mm) and abs(w - 0.2) < 0.01, (x, y, w)
    assert np.allclose(view_limits((0.3, -0.1), 0.6, g.extent), (-0.3, 0.9, -0.7, 0.5))
    assert np.allclose(view_limits(*(lambda c, w: (c, 3 * w))(*light_center_w(g)), g.extent), g.extent)
    # the camera sees 4.97 × 3.73 mm; ±w across a Gaussian's x holds erf(√2) = 95.4 % of it
    assert np.allclose(camera_limits(), (-2.484, 2.484, -1.863, 1.863))
    assert abs(fraction_in(b, (0.1, 0.5, -9, 9)) - 0.954) < 0.02
    # a small beam stays where a Ø1" f = 200 mm lens is sampled; uniform light doesn't
    s = grid(SLM_SHAPE, 0.008)
    assert lens_is_sampled(from_amp_phase(s, gaussian(s, BEAM_W_MM)), 200.0)
    assert not lens_is_sampled(s, 200.0)
    assert ELEMENTS["lens"][1]["aperture_mm"][0] == 11.43             # Ø1" · 90 % / 2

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
