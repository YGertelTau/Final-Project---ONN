"""
Fourier-optics calculation for a 4f system:
angular difference at the input plane -> spatial separation at the Fourier plane.

A plane wave tilted by angle theta at the front focal plane of a lens of focal
length f is focused to a point at transverse position

    x = f * tan(theta)

in the back focal (Fourier) plane. Two plane-wave components separated by an
angular difference delta_theta (about the optical axis) are therefore
separated at the Fourier plane by

    delta_x = f * ( tan(theta0 + delta_theta/2) - tan(theta0 - delta_theta/2) )

For small on-axis angles this reduces to delta_x ~= f * delta_theta.

In terms of spatial frequency, a tilt theta corresponds to f_x = sin(theta)/lambda,
and the lens maps f_x to position x = lambda * f * f_x, so the wavelength enters
only through the spatial-frequency interpretation; the geometric mapping above
is wavelength-independent. Wavelength is kept as an input for completeness and
for reporting the corresponding spatial-frequency shift.
"""

import math


def angular_to_spatial_mm(wavelength_nm: float,
                          angular_diff: float,
                          focal_length_mm: float,
                          angle_unit: str = "deg",
                          center_angle: float = 0.0) -> dict:
    """
    Parameters
    ----------
    wavelength_nm : float
        Wavelength in nanometers (used to report spatial-frequency shift).
    angular_diff : float
        Angular difference between the two plane-wave components at the input.
    focal_length_mm : float
        Focal length of the Fourier-transforming lens, in mm.
    angle_unit : {"deg", "rad", "mrad"}
        Unit of `angular_diff` and `center_angle`. Default degrees.
    center_angle : float
        Mean angle of the two components relative to the optical axis.
        Default 0 (symmetric about axis).

    Returns
    -------
    dict with keys:
        delta_x_mm        : spatial separation at the Fourier plane (mm)
        delta_x_paraxial  : f * delta_theta approximation (mm)
        delta_fx_per_mm   : corresponding spatial-frequency separation (1/mm)
    """
    if focal_length_mm <= 0:
        raise ValueError("focal length must be positive")
    if wavelength_nm <= 0:
        raise ValueError("wavelength must be positive")

    scale = {"deg": math.pi / 180.0, "rad": 1.0, "mrad": 1e-3}
    if angle_unit not in scale:
        raise ValueError(f"unknown angle_unit: {angle_unit!r}")
    s = scale[angle_unit]
    dtheta = angular_diff * s
    theta0 = center_angle * s

    delta_x = focal_length_mm * (math.tan(theta0 + dtheta / 2.0)
                                 - math.tan(theta0 - dtheta / 2.0))
    delta_x_paraxial = focal_length_mm * dtheta

    lambda_mm = wavelength_nm * 1e-6
    # spatial-frequency separation (1/mm) between the two plane waves
    delta_fx = (math.sin(theta0 + dtheta / 2.0)
                - math.sin(theta0 - dtheta / 2.0)) / lambda_mm

    return {
        "delta_x_mm": delta_x,
        "delta_x_paraxial_mm": delta_x_paraxial,
        "delta_fx_per_mm": delta_fx,
    }


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("wavelength_nm", type=float, help="wavelength in nm")
    p.add_argument("angular_diff", type=float, help="angular difference")
    p.add_argument("focal_length_mm", type=float, help="lens focal length in mm")
    p.add_argument("--unit", choices=["deg", "rad", "mrad"], default="deg")
    p.add_argument("--center", type=float, default=0.0,
                   help="mean angle relative to axis (same unit as angular_diff)")
    a = p.parse_args()

    r = angular_to_spatial_mm(a.wavelength_nm, a.angular_diff,
                              a.focal_length_mm, a.unit, a.center)
    print(f"lambda = {a.wavelength_nm} nm, "
          f"d_theta = {a.angular_diff} {a.unit}, "
          f"f = {a.focal_length_mm} mm, "
          f"center = {a.center} {a.unit}")
    print(f"  delta_x (exact)    = {r['delta_x_mm']:.6g} mm")
    print(f"  delta_x (paraxial) = {r['delta_x_paraxial_mm']:.6g} mm")
    print(f"  delta_fx           = {r['delta_fx_per_mm']:.6g} 1/mm")
