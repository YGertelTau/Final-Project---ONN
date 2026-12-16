"""
Pick an optical-table hole for a beam source (last steering mirror) so its beam
hits the lens strike point at a required tilt θ.

Frame (table plane = beam plane): origin at the lens strike point, `back` points
upstream along the optical axis (back > 0), `side` is transverse. The hole grid
is aligned with the optical axis; holes sit at

    (side, back) = (i·p − off_side, j·p − off_back)

where (off_side, off_back) is the strike point's offset from the nearest hole.
A source at (side, back) reaches the origin with tilt θ = atan2(−side, back)
(positive θ = beam heading toward +side), at distance hypot(side, back).

Modes:
  closest_within_tol : nearest hole with |θ_hole − θ| ≤ tol
  best_at_distance   : among holes with |dist − D| ≤ tol_d, smallest angle error

API units: radians and mm. Get θ from fourier_spatial.position_to_angle_rad.
"""

import math


def holes(pitch_mm, max_dist_mm, off_side_mm=0.0, off_back_mm=0.0):
    """Yield every hole upstream of the strike point (back > 0) within max_dist_mm."""
    # ponytail: brute force over the grid (~10^4 holes for 1 m at 25 mm); index it if called in a hot loop
    if pitch_mm <= 0:
        raise ValueError("pitch must be positive")
    n = math.ceil((max_dist_mm + abs(off_side_mm) + abs(off_back_mm)) / pitch_mm) + 1
    for j in range(-n, n + 1):
        back = j * pitch_mm - off_back_mm
        if back <= 0:
            continue
        for i in range(-n, n + 1):
            side = i * pitch_mm - off_side_mm
            dist = math.hypot(side, back)
            if dist <= max_dist_mm:
                yield {"holes_side": i, "holes_back": j, "side_mm": side, "back_mm": back,
                       "dist_mm": dist, "theta_rad": math.atan2(-side, back)}


def _check_theta(theta_rad):
    if abs(theta_rad) >= math.pi / 2:
        raise ValueError("|theta| must be < 90 deg")


def _with_error(h, theta_rad):
    h["angle_error_rad"] = h["theta_rad"] - theta_rad
    return h


def closest_within_tol(theta_rad, tol_rad, pitch_mm, max_dist_mm=1000.0,
                       off_side_mm=0.0, off_back_mm=0.0):
    _check_theta(theta_rad)
    if tol_rad < 0:
        raise ValueError("tolerance must be >= 0")
    ok = (h for h in holes(pitch_mm, max_dist_mm, off_side_mm, off_back_mm)
          if abs(h["theta_rad"] - theta_rad) <= tol_rad)
    best = min(ok, key=lambda h: h["dist_mm"], default=None)
    return best and _with_error(best, theta_rad)


def best_at_distance(theta_rad, dist_mm, dist_tol_mm, pitch_mm,
                     off_side_mm=0.0, off_back_mm=0.0):
    _check_theta(theta_rad)
    if dist_tol_mm < 0:
        raise ValueError("tolerance must be >= 0")
    ok = (h for h in holes(pitch_mm, dist_mm + dist_tol_mm, off_side_mm, off_back_mm)
          if abs(h["dist_mm"] - dist_mm) <= dist_tol_mm)
    best = min(ok, key=lambda h: abs(h["theta_rad"] - theta_rad), default=None)
    return best and _with_error(best, theta_rad)


def _selftest():
    p = 25.0
    h = closest_within_tol(0.0, 0.0, p)
    assert (h["holes_side"], h["holes_back"], h["angle_error_rad"]) == (0, 1, 0.0)

    t = math.atan(1 / 40)
    h = closest_within_tol(t, 1e-12, p, max_dist_mm=1100.0)  # hole is 1000.3 mm away
    assert (h["holes_side"], h["holes_back"]) == (-1, 40), h

    t, tol = math.radians(1.4325), math.radians(0.03)
    h = closest_within_tol(t, tol, p, off_side_mm=3.0, off_back_mm=7.0)
    assert abs(h["angle_error_rad"]) <= tol
    assert not any(abs(c["theta_rad"] - t) <= tol and c["dist_mm"] < h["dist_mm"]
                   for c in holes(p, 1000.0, 3.0, 7.0))

    h = best_at_distance(t, 400.0, 25.0, p)
    assert abs(h["dist_mm"] - 400.0) <= 25.0

    assert closest_within_tol(t, 0.0, p, max_dist_mm=100.0) is None
    assert best_at_distance(t, 10.0, 1.0, p) is None
    print("selftest OK")


if __name__ == "__main__":
    import argparse
    import json

    scale = {"deg": math.pi / 180.0, "rad": 1.0, "mrad": 1e-3}
    ap = argparse.ArgumentParser(description="Choose a table hole for a beam source at tilt theta.")
    ap.add_argument("mode", choices=["tol", "dist", "selftest"],
                    help="tol: nearest hole within angle tolerance; dist: best angle at a given distance")
    ap.add_argument("theta", nargs="?", type=float, help="required tilt (in --unit)")
    ap.add_argument("-p", "--pitch-mm", type=float, help="hole-to-hole distance (25 metric, 25.4 imperial)")
    ap.add_argument("--tol", type=float, help="tol mode: angle tolerance (in --unit)")
    ap.add_argument("--max-dist", type=float, default=1000.0, help="tol mode: search radius, mm")
    ap.add_argument("-d", "--dist-mm", type=float, help="dist mode: wanted source distance, mm")
    ap.add_argument("--dist-tol", type=float, help="dist mode: distance tolerance, mm")
    ap.add_argument("--off-side", type=float, default=0.0, help="strike point offset from nearest hole, mm")
    ap.add_argument("--off-back", type=float, default=0.0, help="strike point offset from nearest hole, mm")
    ap.add_argument("--unit", choices=scale, default="deg")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_intermixed_args()

    if a.mode == "selftest":
        _selftest()
        raise SystemExit
    if a.theta is None or a.pitch_mm is None:
        ap.error("need theta and -p")
    s, off = scale[a.unit], {"off_side_mm": a.off_side, "off_back_mm": a.off_back}
    try:
        if a.mode == "tol":
            if a.tol is None:
                ap.error("tol mode needs --tol")
            h = closest_within_tol(a.theta * s, a.tol * s, a.pitch_mm, a.max_dist, **off)
        else:
            if a.dist_mm is None or a.dist_tol is None:
                ap.error("dist mode needs -d and --dist-tol")
            h = best_at_distance(a.theta * s, a.dist_mm, a.dist_tol, a.pitch_mm, **off)
    except ValueError as e:
        ap.error(str(e))
    if h is None:
        ap.exit(1, "no hole satisfies the constraints; loosen the tolerance or raise --max-dist\n")

    row = {k: v for k, v in h.items() if not k.endswith("_rad")}
    row[f"theta_{a.unit}"] = h["theta_rad"] / s
    row[f"angle_error_{a.unit}"] = h["angle_error_rad"] / s
    if a.json:
        print(json.dumps(row, indent=2))
    else:
        for k, v in row.items():
            print(f"{k:>18} = {v:.6g}" if isinstance(v, float) else f"{k:>18} = {v}")
