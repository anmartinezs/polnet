"""Shared utility modules for the polnet package.

The package has four modules: :mod:`~polnet.utils.affine` (rotations and
quaternions), :mod:`~polnet.utils.lio` (MRC, VTK and table I/O),
:mod:`~polnet.utils.poly` (operations on ``vtkPolyData``) and
:mod:`~polnet.utils.utils` (general helpers). Importing the package imports
the four, so ``polnet.utils.lio`` is reachable after ``import polnet``.

The public functions and constants of :mod:`~polnet.utils.utils` are also
names of the package: ``polnet.utils.lin_map`` is
``polnet.utils.utils.lin_map``.
"""

from . import affine, lio, poly, utils
from .utils import (
    ENCLOSED_VOL_FIELD_STR,
    MAX_TRIES_EXP,
    PI_2,
    VTK_RAY_TOLERANCE,
    clean_dir,
    gen_bounded_exp,
    gen_uni_s2_sample,
    git_sha,
    insert_svol_tomo,
    iso_surface,
    lin_map,
    nn_iterp,
    numpy_to_vti,
    point_to_poly,
    points_distance,
    poly_filter_triangles,
    poly_forget_volume,
    poly_record_volume,
    poly_recorded_volume,
    poly_threshold,
    trilin_interp,
    vol_cube,
    wrap_angle,
)

__all__ = [
    "affine",
    "lio",
    "poly",
    "utils",
    "ENCLOSED_VOL_FIELD_STR",
    "MAX_TRIES_EXP",
    "PI_2",
    "VTK_RAY_TOLERANCE",
    "clean_dir",
    "gen_bounded_exp",
    "gen_uni_s2_sample",
    "git_sha",
    "insert_svol_tomo",
    "iso_surface",
    "lin_map",
    "nn_iterp",
    "numpy_to_vti",
    "point_to_poly",
    "points_distance",
    "poly_filter_triangles",
    "poly_forget_volume",
    "poly_record_volume",
    "poly_recorded_volume",
    "poly_threshold",
    "trilin_interp",
    "vol_cube",
    "wrap_angle",
]
