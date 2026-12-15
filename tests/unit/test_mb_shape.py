"""Unit tests for ``Mb.shape``, the shape field of a membrane draw.

Every generator exposes the shape field of its mid-surface on the VOI
grid: float32 ``(X, Y, Z)``, node = voxel centre ``i * v_size``, negative
inside, zero on the mid-plane. The ``mask`` / ``surf`` of the default
build (``full_draw=True``) are built beside it. Fixed-geometry keys
(``MB_CENTER_A``, ``MB_AXES_A``, ``MB_RADII_A``, ``MB_ROT_Q``,
``MB_RADIUS_A``) override the random draw so the shape can be checked
against the exact implicit; without them the geometry is drawn at random.
"""

import math
import random

import numpy as np
import pytest
import vtk
from vtk.util import numpy_support

from polnet.sample.membranes.mb import Mb, MbSetResult
from polnet.sample.membranes.mb_ellipsoid import EllipGen
from polnet.sample.membranes.mb_sphere import SphGen
from polnet.sample.membranes.mb_toroid import TorGen
from polnet.utils.affine import quat_to_mat

SHAPE = (40, 36, 32)
V_SIZE = 10.0
CENTRE = (190.0, 170.0, 150.0)


def _grid():
    x, y, z = np.meshgrid(
        *(V_SIZE * np.arange(n) for n in SHAPE), indexing="ij"
    )
    return np.stack([x.ravel(), y.ravel(), z.ravel()], 1)


def _unrotated(points, rot_q):
    """tomo_rotate maps output node p to input R^T (p - c) + c."""
    rot = quat_to_mat(
        np.asarray(rot_q, dtype=np.float64) / np.linalg.norm(rot_q)
    )
    centre = 0.5 * (np.asarray(SHAPE) - 1) * V_SIZE
    return (points - centre) @ rot + centre


def _surf_points(mb):
    pts = numpy_support.vtk_to_numpy(mb.vtp.GetPoints().GetData()).astype(
        np.float64
    )
    return pts * V_SIZE  # the surf is in voxel units


def _shape_at(shape, points):
    from scipy.ndimage import map_coordinates

    return map_coordinates(
        shape.astype(np.float64), (points / V_SIZE).T, order=1
    )


class TestShapeContract:
    def test_sphere_shape_is_the_signed_radial_distance(self):
        gen = SphGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            75.0,
            200.0,
            center=CENTRE,
            radius=120.0,
        )
        mb = gen.build(SHAPE, V_SIZE)
        assert mb.shape is not None
        assert mb.shape.dtype == np.float32 and mb.shape.shape == SHAPE
        assert not mb.shape.flags.writeable
        r = np.linalg.norm(_grid() - np.asarray(CENTRE), axis=1).reshape(SHAPE)
        np.testing.assert_allclose(mb.shape, r - 120.0, atol=1e-3)
        assert mb.shape[19, 17, 15] < 0.0  # the centre is inside
        assert mb.shape[0, 0, 0] > 0.0
        # the mask is the band |x - c| in [R - t/2, R + t/2]
        assert mb.mask.dtype == bool and 0 < mb.mask.sum() < mb.mask.size
        assert (
            mb.geometry["type"] == "sphere"
            and mb.geometry["radius_A"] == 120.0
        )
        assert mb.geometry["center_A"] == list(CENTRE)

    def test_ellipsoid_shape_is_the_rotated_implicit(self):
        axes = (120.0, 80.0, 60.0)
        rot_q = (0.8, 0.3, -0.4, 0.2)
        gen = EllipGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            0.75,
            45.0,
            center=CENTRE,
            axes=axes,
            rot_q=rot_q,
        )
        mb = gen.build(SHAPE, V_SIZE)
        assert mb.shape.dtype == np.float32 and mb.shape.shape == SHAPE
        local = _unrotated(_grid(), rot_q)
        expected = (
            ((local - np.asarray(CENTRE)) / np.asarray(axes)) ** 2
        ).sum(1).reshape(SHAPE) - 1.0
        # exact everywhere (to float32 rounding): rotated analytically, not
        # resampled, so no spurious pockets at the box corners either
        np.testing.assert_allclose(mb.shape, expected, rtol=1e-5, atol=1e-4)
        assert np.array_equal(mb.shape < 0, expected < 0)
        # the surf (spline-resampled field) is the zero set of the
        # shape field, to the resampling error (~1e-3 in implicit units)
        assert (
            np.percentile(np.abs(_shape_at(mb.shape, _surf_points(mb))), 95)
            < 0.02
        )
        g = mb.geometry
        assert g["type"] == "ellipsoid" and g["semi_axes_A"] == list(axes)
        np.testing.assert_allclose(
            g["rotation_center_A"], 0.5 * (np.asarray(SHAPE) - 1) * V_SIZE
        )

    def test_toroid_shape_is_the_rotated_implicit_at_level_one(self):
        rot_q = (0.6, -0.5, 0.3, 0.55)
        gen = TorGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            45.0,
            300.0,
            center=CENTRE,
            radii=(110.0, 45.0),
            rot_q=rot_q,
        )
        mb = gen.build(SHAPE, V_SIZE)
        local = _unrotated(_grid(), rot_q)
        rho = np.sqrt(
            (local[:, 0] - CENTRE[0]) ** 2 + (local[:, 1] - CENTRE[1]) ** 2
        )
        # voxel-unit implicit: (a - rho)^2 + z^2 - b^2, level 1 = mid-surface
        q = (
            (110.0 - rho) ** 2 + (local[:, 2] - CENTRE[2]) ** 2 - 45.0**2
        ) / V_SIZE**2
        expected = q.reshape(SHAPE) - 1.0
        np.testing.assert_allclose(mb.shape, expected, rtol=1e-5, atol=1e-4)
        assert np.array_equal(mb.shape < 0, expected < 0)
        # the surf comes from the cubic-spline resampled implicit,
        # which is not polynomial here: ~0.05 implicit units (~0.06 A)
        assert (
            np.percentile(np.abs(_shape_at(mb.shape, _surf_points(mb))), 95)
            < 0.1
        )
        # the tube radius of that level, recorded for the analytic oracle
        assert mb.geometry["midsurface_minor_radius_A"] == pytest.approx(
            math.sqrt(4.5**2 + 1.0) * V_SIZE
        )
        # negative inside the tube: the tube's core circle
        core = np.asarray(CENTRE) + np.array([110.0, 0.0, 0.0])
        rot = quat_to_mat(np.asarray(rot_q) / np.linalg.norm(rot_q))
        centre = 0.5 * (np.asarray(SHAPE) - 1) * V_SIZE
        core_world = rot @ (core - centre) + centre
        assert _shape_at(mb.shape, core_world[None, :])[0] < 0.0


class TestDrawAndSet:
    def test_fixed_keys_come_from_params(self):
        gen = EllipGen.from_params(
            {
                "MB_CENTER_A": CENTRE,
                "MB_AXES_A": (100.0, 90.0, 80.0),
                "MB_ROT_Q": (1.0, 0.0, 0.0, 0.0),
            }
        )
        random.seed(1)
        mb = gen.build(SHAPE, V_SIZE)
        assert mb.geometry["semi_axes_A"] == [100.0, 90.0, 80.0]
        assert mb.geometry["center_A"] == list(CENTRE)
        gen = TorGen.from_params(
            {
                "MB_CENTER_A": CENTRE,
                "MB_RADII_A": (120.0, 40.0),
                "MB_ROT_Q": (1, 0, 0, 0),
            }
        )
        mb = gen.build(SHAPE, V_SIZE)
        assert (
            mb.geometry["major_radius_A"],
            mb.geometry["minor_radius_A"],
        ) == (120.0, 40.0)
        gen = SphGen.from_params({"MB_CENTER_A": CENTRE, "MB_RADIUS_A": 90.0})
        mb = gen.build(SHAPE, V_SIZE)
        assert mb.geometry["radius_A"] == 90.0

    def test_random_draw_is_the_same_sequence(self):
        """Without fixed keys, the draw consumes ``random`` exactly as
        the monolithic ``_build`` did: the same seed gives the same
        geometry through ``_draw`` and through ``_build``."""
        gen = SphGen((25, 35), (0.001, 0.002), 0.0, 75.0, 200.0)
        random.seed(7)
        drawn = gen._draw(SHAPE, V_SIZE)
        random.seed(7)
        mb = gen._build(SHAPE, V_SIZE)
        assert mb.geometry["radius_A"] == drawn["radius"]
        assert mb.geometry["center_A"] == [float(c) for c in drawn["center"]]
        assert mb.thick == drawn["thick"]

    def test_generate_set_transports_one_shape_per_membrane(self):
        random.seed(3)
        np.random.seed(3)
        gen = SphGen((25, 35), (0.002, 0.004), 0.0, 60.0, 90.0)
        voi = np.ones(SHAPE, dtype=bool)
        result = gen.generate_set(voi=voi, v_size=V_SIZE, max_mbtries=20)
        assert isinstance(result, MbSetResult)
        assert result.num_mbs >= 1
        assert len(result.shapes) == result.num_mbs
        for shape in result.shapes:
            assert shape.dtype == np.float32 and shape.shape == SHAPE
        # built without shapes, the result carries an empty tuple
        assert MbSetResult(voi, voi, vtk.vtkPolyData(), 0, 0.0).shapes == ()


class TestMbShapeValidation:
    def test_mismatched_shape_field_raises(self):
        with pytest.raises(ValueError, match="shape field"):
            Mb(
                (10, 10, 10),
                10.0,
                30.0,
                np.zeros((10, 10, 10), dtype=bool),
                vtk.vtkPolyData(),
                shape=np.zeros((5, 5, 5), dtype=np.float32),
            )

    def test_shape_is_optional(self):
        mb = Mb(
            (10, 10, 10),
            10.0,
            30.0,
            np.zeros((10, 10, 10), dtype=bool),
            vtk.vtkPolyData(),
        )
        assert mb.shape is None and mb.geometry is None
