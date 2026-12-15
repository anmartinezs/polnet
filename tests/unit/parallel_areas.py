"""Parallel-surface areas of the closed membrane shapes: a test fixture.

The analytic oracle of the leaflet count ratio: the areas of the two
parallel surfaces of a sphere, an ellipsoid or a torus.

All lengths are in A.
"""

import math

import numpy as np


def _ellipsoid_area_and_curvature_integrals(axes, n_theta=1200, n_phi=2400):
    """Return the area and curvature integrals of an axis-aligned ellipsoid.

    The result is (A, int H dA, int K dA), by quadrature.
    """
    a, b, c = (float(x) for x in axes)
    theta = (np.arange(n_theta) + 0.5) * math.pi / n_theta  # midpoint rule
    phi = (np.arange(n_phi) + 0.5) * 2.0 * math.pi / n_phi
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    x = a * np.sin(th) * np.cos(ph)
    y = b * np.sin(th) * np.sin(ph)
    z = c * np.cos(th)
    # area element |r_theta x r_phi|
    r_th = np.stack(
        [
            a * np.cos(th) * np.cos(ph),
            b * np.cos(th) * np.sin(ph),
            -c * np.sin(th),
        ],
        -1,
    )
    r_ph = np.stack(
        [
            -a * np.sin(th) * np.sin(ph),
            b * np.sin(th) * np.cos(ph),
            np.zeros_like(th),
        ],
        -1,
    )
    dA = (
        np.linalg.norm(np.cross(r_th, r_ph), axis=-1)
        * (math.pi / n_theta)
        * (2.0 * math.pi / n_phi)
    )
    n = np.sqrt(x**2 / a**4 + y**2 / b**4 + z**2 / c**4)
    K = 1.0 / (a**2 * b**2 * c**2 * n**4)
    H = np.abs(x**2 + y**2 + z**2 - a**2 - b**2 - c**2) / (
        2.0 * a**2 * b**2 * c**2 * n**3
    )
    return float(dA.sum()), float((H * dA).sum()), float((K * dA).sum())


def parallel_area(shape_geometry: dict, t: float) -> float:
    """Area of a closed shape's parallel surface at signed distance ``t``."""
    kind = shape_geometry["type"]
    if kind == "sphere":
        return 4.0 * math.pi * (float(shape_geometry["radius_A"]) + t) ** 2
    if kind == "toroid":
        return (
            4.0
            * math.pi**2
            * float(shape_geometry["major_radius_A"])
            * (float(shape_geometry["midsurface_minor_radius_A"]) + t)
        )
    if kind == "ellipsoid":
        area, h_int, k_int = _ellipsoid_area_and_curvature_integrals(
            shape_geometry["semi_axes_A"]
        )
        return area + 2.0 * t * h_int + t * t * k_int
    raise NotImplementedError(kind)
