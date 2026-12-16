"""
Paraxial Fourier optics: input-plane tilt angle <-> spot position at the Fourier plane.

A lens of focal length f maps the input field to its Fourier transform at the
back focal plane:  U_f(x) ∝ FT{U_in}(f_x = x / (λ f)).
A plane wave tilted by θ has spatial frequency f_x = sin(θ)/λ, so it focuses to

    x = λ · f · f_x = f · sin(θ)        inverse:  θ = asin(x / f)

λ cancels in the position; it only matters for reporting f_x. Where the beam
crosses the lens (off-axis height R) only adds a linear phase in the pupil and
does not shift the spot, so R is not an input.

paraxial_error_mm = f·(tanθ − sinθ) is the gap to the non-paraxial geometric
(thin-lens chief-ray) position; compare it to your own tolerance.

API units: radians and mm. Convert with math.radians / math.degrees.
"""

import math


def angle_to_position_mm(theta_rad: float, f_mm: float) -> float:
    if f_mm <= 0:
        raise ValueError("focal length must be positive")
    return f_mm * math.sin(theta_rad)


def position_to_angle_rad(x_mm: float, f_mm: float) -> float:
    if f_mm <= 0:
        raise ValueError("focal length must be positive")
    if abs(x_mm) >= f_mm:
        raise ValueError(f"|x| = {abs(x_mm)} mm must be < f = {f_mm} mm")
    return math.asin(x_mm / f_mm)


def spatial_freq_per_mm(theta_rad: float, wavelength_nm: float) -> float:
    if wavelength_nm <= 0:
        raise ValueError("wavelength must be positive")
    return math.sin(theta_rad) / (wavelength_nm * 1e-6)


def paraxial_error_mm(theta_rad: float, f_mm: float) -> float:
    return f_mm * (math.tan(theta_rad) - math.sin(theta_rad))


def _selftest():
    f, lam = 200.0, 633.0
    for deg in (-10, -1.5, 0, 0.5, 2.15, 30):
        t = math.radians(deg)
        x = angle_to_position_mm(t, f)
        assert math.isclose(position_to_angle_rad(x, f), t, abs_tol=1e-12)
        assert math.isclose(x, lam * 1e-6 * f * spatial_freq_per_mm(t, lam), abs_tol=1e-12)
    t = 1e-4
    assert math.isclose(angle_to_position_mm(t, f), f * t, rel_tol=1e-8)
    try:
        position_to_angle_rad(f, f)
        raise AssertionError("expected ValueError for |x| >= f")
    except ValueError:
        pass
    print("selftest OK")


if __name__ == "__main__":
    import argparse
    import json

    scale = {"deg": math.pi / 180.0, "rad": 1.0, "mrad": 1e-3}
    p = argparse.ArgumentParser(description="Tilt angle <-> Fourier-plane position (x = f·sinθ).")
    p.add_argument("mode", choices=["angle", "position", "selftest"],
                   help="angle: angles in -> positions; position: positions (mm) in -> angles")
    p.add_argument("values", nargs="*", type=float)
    p.add_argument("-f", "--focal-length-mm", type=float)
    p.add_argument("-l", "--wavelength-nm", type=float, help="optional, adds f_x to output")
    p.add_argument("--unit", choices=scale, default="deg", help="angle unit for input/output")
    p.add_argument("--json", action="store_true")
    a = p.parse_intermixed_args()

    if a.mode == "selftest":
        _selftest()
        raise SystemExit
    if a.focal_length_mm is None or not a.values:
        p.error("angle/position need -f and at least one value")

    f, s = a.focal_length_mm, scale[a.unit]
    rows = []
    for v in a.values:
        try:
            t = v * s if a.mode == "angle" else position_to_angle_rad(v, f)
            row = {f"theta_{a.unit}": t / s,
                   "x_mm": angle_to_position_mm(t, f),
                   "paraxial_error_mm": paraxial_error_mm(t, f)}
            if a.wavelength_nm:
                row["fx_per_mm"] = spatial_freq_per_mm(t, a.wavelength_nm)
        except ValueError as e:
            p.error(str(e))
        rows.append(row)

    if a.json:
        print(json.dumps(rows, indent=2))
    else:
        print("  ".join(f"{k:>18}" for k in rows[0]))
        for r in rows:
            print("  ".join(f"{v:>18.6g}" for v in r.values()))
