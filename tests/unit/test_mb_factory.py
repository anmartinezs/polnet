"""Unit tests for MbFactory registry and dispatch."""

import pytest

from polnet.sample.membranes.mb_factory import MbFactory
from polnet.sample.membranes.mb_curvatubes import CurvatubesGen
from polnet.sample.membranes.mb_sphere import SphGen
from polnet.sample.membranes.mb_ellipsoid import EllipGen
from polnet.sample.membranes.mb_toroid import TorGen


class TestDispatch:
    def test_create_sphere_returns_sphgen(self, sphere_params):
        gen = MbFactory.create("sphere", sphere_params)
        assert isinstance(gen, SphGen)

    def test_create_ellipsoid_returns_ellipgen(self, ellipsoid_params):
        gen = MbFactory.create("ellipsoid", ellipsoid_params)
        assert isinstance(gen, EllipGen)

    def test_create_toroid_returns_torgen(self, toroid_params):
        gen = MbFactory.create("toroid", toroid_params)
        assert isinstance(gen, TorGen)

    def test_create_unknown_type_raises_value_error(self):
        with pytest.raises(ValueError, match="not registered"):
            MbFactory.create("nonexistent", {})

    def test_create_curvatubes_returns_curvatubesgen(self):
        gen = MbFactory.create("curvatubes", {})
        assert isinstance(gen, CurvatubesGen)


class TestRegistry:
    def test_registry_is_extensible(self):
        """A class decorated with ``MbFactory.register`` is listed at once."""

        @MbFactory.register("_test_dummy_")
        class _DummyGen(SphGen):
            pass

        gen = MbFactory.create("_test_dummy_", {})
        assert isinstance(gen, _DummyGen)


class TestFromParams:
    """Verify that from_params applies defaults correctly."""

    def test_sphere_empty_params_uses_defaults(self):
        gen = MbFactory.create("sphere", {})
        assert isinstance(gen, SphGen)
        # Default min_rad is 75.0
        assert gen._min_radius == 75.0

    def test_sphere_custom_min_rad(self):
        gen = MbFactory.create("sphere", {"MB_MIN_RAD": 120.0})
        assert gen._min_radius == 120.0

    def test_ellipsoid_custom_max_ecc(self):
        gen = MbFactory.create("ellipsoid", {"MB_MAX_ECC": 0.5})
        assert gen._max_ecc == 0.5

    def test_sphere_over_tolerance_stored(self, sphere_params):
        sphere_params["MB_OVER_TOL"] = 0.1
        gen = MbFactory.create("sphere", sphere_params)
        assert gen.over_tolerance == pytest.approx(0.1)


# ---------------------------------------------------------------------------
# Membrane schema validation
# ---------------------------------------------------------------------------


class TestMbFactoryLegacySchema:
    def test_rejects_legacy_mb_den_cf_rg(self, sphere_params):
        sphere_params["MB_DEN_CF_RG"] = (0.3, 0.5)
        with pytest.raises(ValueError, match="MB_DEN_CF_RG"):
            MbFactory.create("sphere", sphere_params)

    def test_rejects_legacy_mb_layer_s_rg(self, sphere_params):
        sphere_params["MB_LAYER_S_RG"] = (0.5, 2.0)
        with pytest.raises(ValueError, match="MB_LAYER_S_RG"):
            MbFactory.create("sphere", sphere_params)


class TestCurvatubesUpscale:
    """The shape route of a VOI the solver cannot hold.

    Isotropic trilinear upsampling in the adapter (``CT_UPSCALE``).
    """

    def test_upscale_reproduces_a_linear_field_and_crops_to_the_target(self):
        import numpy as np
        from polnet.sample.membranes.mb_curvatubes import (
            solve_shape_for,
            upscale_phase_field,
        )

        target = (20, 30, 14)
        factor = 3.3333333333
        solve = solve_shape_for(target, factor)
        # even (the solver wants even grids) and never one node short with a
        # decimal factor
        assert solve == (8, 10, 6) and all(
            n % 2 == 0 and int(n * factor) >= t for n, t in zip(solve, target)
        )
        assert solve_shape_for((1000, 1000, 500), factor) == (302, 302, 152)
        assert solve_shape_for((300, 300, 150), 2.0) == (150, 150, 76)
        z, x, y = np.meshgrid(
            *(np.arange(n, dtype=np.float32) for n in solve), indexing="ij"
        )
        u = (0.5 * z - 0.25 * x + 0.125 * y).astype(np.float32)
        out = upscale_phase_field(u, factor, target)
        assert out.shape == target and out.dtype == np.float32
        # a linear field is reproduced exactly by a trilinear interpolant away
        # from the (clamped) borders; the output node i sits at (i + 1/2) /
        # factor - 1/2 of the input, the same factor on every axis
        size = tuple(
            int(np.floor(n * factor)) for n in solve
        )  # torch: floor(n * factor), no epsilon
        start = [(s - t) // 2 for s, t in zip(size, target)]
        zz, xx, yy = np.meshgrid(
            *(
                (np.arange(t) + s + 0.5) / factor - 0.5
                for s, t in zip(start, target)
            ),
            indexing="ij",
        )
        expected = 0.5 * zz - 0.25 * xx + 0.125 * yy
        inside = (
            (zz >= 0)
            & (zz <= solve[0] - 1)
            & (xx >= 0)
            & (xx <= solve[1] - 1)
            & (yy >= 0)
            & (yy <= solve[2] - 1)
        )
        assert inside.sum() > 0.5 * inside.size
        np.testing.assert_allclose(out[inside], expected[inside], atol=2e-5)
        # the factor must enlarge, and must reach the target
        with pytest.raises(ValueError):
            upscale_phase_field(u, 0.5, target)
        with pytest.raises(ValueError):
            upscale_phase_field(u, 2.0, target)
        # a factor of one leaves the field as it is
        np.testing.assert_array_equal(upscale_phase_field(u, 1.0, solve), u)

    def test_from_params_reads_ct_upscale(self):
        from polnet.sample.membranes.mb_curvatubes import CurvatubesGen

        assert CurvatubesGen.from_params({})._upscale == 1.0
        assert (
            CurvatubesGen.from_params({"CT_UPSCALE": 3.3333})._upscale
            == 3.3333
        )
        with pytest.raises(ValueError):
            CurvatubesGen.from_params({"CT_UPSCALE": 0.9})
