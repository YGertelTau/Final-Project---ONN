"""
Show several masks on the SLM at once, e.g. the steering grating + a data mask.

On a phase-only SLM, superposing masks = adding their phases mod 2π; slmsuite's
set_phase (via MeadowlarkHDMI) turns the sum into gray once, and the LUT maps gray to
voltage.  Phases follow slmsuite's convention, so masks made with slmsuite.holography.toolbox
on mask_grid() display correctly.  Masks are full-frame (1200, 1920) .npy files:
  - real dtype:    phase in radians, added
  - complex dtype: a field (amplitude ≤ 1 + phase).  At most one per load; it is
    Bolduc-encoded with the sum of the real masks (the steering grating) as carrier,
    so the field appears in the steered +1 order.

Masks live in scratch/slm_masks/ as <kind>_<what>_<YYYYMMDD>.npy (steer_, data_, ...).
`beam_steer centre` writes steer_centre_<date>.npy.

    python slm_masks.py steer_centre_20261213 data_vortex_20261213
    python slm_masks.py selftest
"""

import os

import numpy as np

from onn.hardware.beam_steer import SLM_SHAPE, _hold, blazed
from onn.hardware.meadowlark_slmsuite import MeadowlarkHDMI, gray_to_phase, mask_grid  # noqa: F401
from onn.paths import SCRATCH
from onn.processing.complex_encoding import bolduc_phase, first_order_field

MASK_DIR = str(SCRATCH / "slm_masks")


def _path(name, mask_dir):
    if os.path.isfile(name):
        return name
    return os.path.join(mask_dir, name if name.endswith(".npy") else name + ".npy")


def save_mask(name, arr, mask_dir=MASK_DIR):
    """Save a full-frame mask: real -> float32 radians, complex -> complex64."""
    arr = np.asarray(arr)
    if arr.shape != SLM_SHAPE:
        raise ValueError(f"mask shape {arr.shape} != SLM {SLM_SHAPE}")
    os.makedirs(mask_dir, exist_ok=True)
    path = _path(name, mask_dir)
    np.save(path, arr.astype(np.complex64 if np.iscomplexobj(arr) else np.float32))
    return path


def load_mask(name, mask_dir=MASK_DIR):
    """Load a mask by path or by bare name in mask_dir (.npy optional)."""
    arr = np.load(_path(name, mask_dir), allow_pickle=False)
    if arr.shape != SLM_SHAPE:
        raise ValueError(f"{name}: shape {arr.shape} != SLM {SLM_SHAPE}")
    if not (np.issubdtype(arr.dtype, np.floating) or np.iscomplexobj(arr)):
        raise ValueError(f"{name}: dtype {arr.dtype}; expected float radians or complex")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name}: contains NaN or inf")
    return arr


def compose(masks):
    """Sum of the real masks (radians); with one complex mask, its Bolduc encoding on that sum."""
    real = [m for m in masks if not np.iscomplexobj(m)]
    cplx = [m for m in masks if np.iscomplexobj(m)]
    if len(cplx) > 1:
        raise ValueError("at most one complex mask per load")
    total = np.sum(np.asarray(real, dtype=float), axis=0) if real else np.zeros(SLM_SHAPE)
    if not cplx:
        return total
    if not real:
        raise ValueError("a complex mask needs a real mask (steering grating) as its carrier")
    # normalize=False: the generator owns the amplitude scale; |a| > 1 raises
    return bolduc_phase(cplx[0], carrier=total, normalize=False)


def show(slm, names, mask_dir=MASK_DIR):
    slm.set_phase(compose([load_mask(n, mask_dir) for n in names]), settle=False)
    print(f"showing {' + '.join(names)} | LUT {os.path.basename(slm.lut_name())} | "
          f"{slm.temperature():.1f} °C", flush=True)


def _loop(slm, names):
    """Keep the SLM open: new names show a new set, r re-reads the same files, q quits."""
    while True:
        try:
            line = input("masks> ").strip()
        except (EOFError, KeyboardInterrupt):
            return
        if line == "q":
            return
        if not line:
            continue
        new = names if line == "r" else line.split()
        try:
            show(slm, new)
            names = new                     # only a set that loaded becomes the one r re-reads
        except (OSError, ValueError) as e:  # keep the session (and the last pattern) alive
            print(f"error: {e}  (previous pattern still shown)", flush=True)


def _selftest():
    import tempfile
    from onn.hardware.beam_steer import grating_frequency
    from slmsuite.holography import toolbox

    class FakeHW:
        def write_pattern(self, gray):
            self.gray = gray.copy()

    hw = FakeHW()
    slm = MeadowlarkHDMI(hw=hw)
    shown = lambda phase: (slm.set_phase(phase, settle=False), hw.gray)[1]  # noqa: E731
    d = tempfile.mkdtemp()
    steer = gray_to_phase(blazed(1 / 8, 0))       # what beam_steer centre saves
    save_mask("steer_t", steer, d)

    # steering alone reproduces blazed() exactly, after a float32 round trip
    assert np.array_equal(shown(compose([load_mask("steer_t", d)])), blazed(1 / 8, 0))

    # a slmsuite blaze shows as a gray ramp of frequency _gamma_sign·f (the convention)
    f = (-0.10075, 0.0633)
    vec = toolbox.convert_vector(np.multiply(MeadowlarkHDMI._gamma_sign, f), "freq", "norm",
                                 hardware=mask_grid())
    got = grating_frequency(shown(toolbox.phase.blaze(mask_grid(), vec)))
    assert np.allclose(got, f, atol=1e-4), got

    # the simulated SLM (sim-table) shows the same gray as the real one for any phase, and
    # reads a real gray bitmap back as the same phase: lab masks plug into the sim unchanged
    from onn.sim_table.elements import SLM as SimSLM
    sim = SimSLM()
    phase = np.random.default_rng(1).uniform(-9, 9, SLM_SHAPE)
    sim.set_phase(phase)
    assert np.array_equal(sim.pattern, shown(phase))
    sim.write_pattern(blazed(1 / 8, 0))
    assert np.allclose(sim.phase, gray_to_phase(blazed(1 / 8, 0)))

    # real masks add mod 2π
    rng = np.random.default_rng(0)
    data = rng.uniform(0, 2 * np.pi, SLM_SHAPE)
    save_mask("data_p", data, d)
    got = shown(compose([load_mask("steer_t", d), load_mask("data_p.npy", d)])).astype(int)
    want = shown(steer + data).astype(int)
    assert np.max(np.abs((got - want + 512) % 1024 - 512)) <= 1

    # complex mask: Bolduc on the steering carrier; the +1 order carries the field
    yy, xx = np.indices(SLM_SHAPE)
    amp = 0.5 + 0.4 * np.cos(2 * np.pi * xx / 400) * np.cos(2 * np.pi * yy / 300)
    field = amp * np.exp(1j * np.sin(2 * np.pi * (xx + yy) / 500))
    save_mask("data_c", field, d)
    psi = compose([load_mask("steer_t", d), load_mask("data_c", d)])
    assert np.allclose(psi, bolduc_phase(load_mask("data_c", d), carrier=load_mask("steer_t", d),
                                     normalize=False))
    # the carrier ramps by _gamma_sign·2π/8 per px, so its +1 order points along ∓x
    rec = first_order_field(psi, period_px=8, angle_rad=0.0 if MeadowlarkHDMI._gamma_sign > 0 else np.pi)
    ov = abs(np.vdot(field, rec)) / (np.linalg.norm(field) * np.linalg.norm(rec))
    assert ov > 0.99, ov

    # error paths
    def raises(fn):
        try:
            fn()
        except ValueError:
            return True
        return False

    np.save(os.path.join(d, "bad_shape.npy"), np.zeros((10, 10)))
    assert raises(lambda: load_mask("bad_shape", d))
    assert raises(lambda: compose([field, field, steer]))
    assert raises(lambda: compose([field]))
    assert raises(lambda: compose([steer, 2 * field]))
    # |a| = 1 exactly survives the complex64 round trip (float32 rounds it to 1 + 6e-8)
    save_mask("data_one", np.exp(1j * rng.uniform(0, 2 * np.pi, SLM_SHAPE)), d)
    compose([steer, load_mask("data_one", d)])

    # prompt: a mistyped name keeps the shown set, so r re-reads that set, not the typo
    import builtins
    class PromptSLM:
        shown = 0
        def set_phase(self, phase, settle=False):
            self.shown += 1
        lut_name = lambda self: "x.lut"  # noqa: E731
        temperature = lambda self: 25.0  # noqa: E731
    ps, lines, real_input = PromptSLM(), iter(["no_such_mask", "r", "q"]), builtins.input
    builtins.input = lambda _: next(lines)
    try:
        _loop(ps, [os.path.join(d, "steer_t.npy")])
    finally:
        builtins.input = real_input
    assert ps.shown == 1, "r must re-show the last good set"
    print(f"selftest passed (complex overlap {ov:.4f})")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description="Show the sum of several masks on the SLM.")
    p.add_argument("masks", nargs="+", help="mask names in scratch/slm_masks (or paths), or 'selftest'")
    p.add_argument("--lut", default="default",
                   help="LUT to load on the SLM (default: $ONN_SLM_LUT, else the factory LUT)")
    p.add_argument("--hold-file", help="hold until this file exists instead of the prompt (scripted use)")
    a = p.parse_args()

    if a.masks == ["selftest"]:
        _selftest()
        raise SystemExit(0)

    masks = [load_mask(n) for n in a.masks]  # fail before the ~1 min SLM open
    compose(masks)
    with MeadowlarkHDMI(lut=a.lut) as slm:
        show(slm, a.masks)
        if a.hold_file:
            _hold(slm, a.hold_file)
        else:
            print("enter mask names to show a new set, r to re-read the same files, q to quit")
            _loop(slm, a.masks)
