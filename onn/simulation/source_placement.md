# source_placement

## Purpose
Pick the optical-table hole where a beam source (the last steering mirror) should go, so its
beam hits the lens strike point at a required tilt θ. Get θ from
[`fourier_spatial`](../processing/fourier_spatial.md) (spot position x on the SLM → θ).

Two modes:
- **tol**: the hole nearest to the lens whose angle error is ≤ the tolerance.
- **dist**: among holes at distance `D ± tol_d`, the one with the smallest angle error. The
  error is reported.

## Geometry
```
            side
             ^
  source o   |            (table plane = beam plane)
          \  |
   back <--\-+---------  optical axis
            \|
             * lens strike point (origin)
```
- The origin is the lens strike point. `back` points upstream (back > 0), and `side` is
  transverse. The hole grid is aligned with the optical axis.
- Holes sit at `(i·p − off_side, j·p − off_back)`. The offsets give where the strike point is
  relative to the nearest hole; measure them on the table.
- A source at `(side, back)` gives `θ = atan2(−side, back)`. Positive θ heads toward +side, so
  that source sits at −side.
- Its distance from the strike point is `hypot(side, back)`.

## Python API (radians, mm)
```python
import math
from source_placement import closest_within_tol, best_at_distance

h = closest_within_tol(math.radians(1.4325), math.radians(0.1), pitch_mm=25)
h = best_at_distance(math.radians(1.4325), dist_mm=400, dist_tol_mm=25, pitch_mm=25)
# dict: holes_side, holes_back, side_mm, back_mm, dist_mm, theta_rad, angle_error_rad
# None if no hole qualifies
```
`holes(pitch_mm, max_dist_mm, off_side_mm, off_back_mm)` yields every candidate hole, for
custom searches.

## CLI
```bash
python onn\simulation\source_placement.py tol  1.4325 --tol 0.1 -p 25 [--max-dist 1000] [--off-side 0 --off-back 0] [--unit deg] [--json]
python onn\simulation\source_placement.py dist 1.4325 -d 400 --dist-tol 25 -p 25
python onn\simulation\source_placement.py selftest
```
`-p` is the hole pitch: 25 mm on a metric table, 25.4 mm on an imperial one.

## Note: grid resolution
The smallest sideways step is one hole, so the angles you can reach near the axis are
`atan(p / back)`. At p = 25 mm, θ ≈ 1.43° needs the source about 1 m away (1 hole sideways,
40 holes back). At 400 mm the only choices are 0° or 3.58°. To reach small angles at short
distances, use the offsets, a mount that slides along a rail, or a fold mirror.

## Limitations
- The grid is assumed to be aligned with the optical axis; rotated grids are not handled.
- Beams are in one plane only (no periscopes or beam-height changes).
- No check that sources for different beams collide.
- The tool ignores the fine-adjustment range of the mirror mount.
