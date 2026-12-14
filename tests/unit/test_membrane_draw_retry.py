"""A membrane draw that misses the VOI is rejected and drawn again.

Without ``MB_MAX_RAD`` a sphere is drawn with a radius of up to 1.7
times the longest side of the volume. A sphere that holds the whole
volume, or one that lies outside it, has no surface on the VOI grid:
the distance field then stopped the run ("shape field has no zero
level set on its grid"). ``_draw_lipid_midsurface`` now rejects such a
draw and draws again, ``MAX_MISSED_DRAWS`` times at most; after that
it raises an error that names the ``.mbs`` file and the key to set.
"""

import logging
import random

import numpy as np
import pytest

from polnet.sample import sample as sample_module
from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.field import marching_cubes
from polnet.sample.membranes.mb import MbError
from polnet.sample.membranes.mb_factory import MbFactory
from polnet.sample.sample import (
    MAX_MISSED_DRAWS,
    _crosses_the_voi,
    _draw_lipid_midsurface,
    _missed_draws_error,
)

SHAPE = (48, 48, 32)
V_SIZE = 10.0
CENTRE = (240.0, 240.0, 160.0)
# the keys of data/in_mbs/sphere.mbs that the sphere generator reads
DRAWN_SPHERE = {"MB_TYPE": "sphere", "MB_MIN_RAD": 75}
FIXED_SPHERE = {**DRAWN_SPHERE, "MB_CENTER_A": CENTRE, "MB_RADIUS_A": 100.0}


def _draw(params, mbs_path="in_mbs/scene.mbs", max_tries=10):
    """Draw the mid-surface of ``params`` in the small test volume."""
    return _draw_lipid_midsurface(
        params["MB_TYPE"], params, SHAPE, V_SIZE, max_tries, mbs_path
    )


class _ScriptedGenerator:
    """Wrap a sphere generator; the first draws follow a script.

    Each letter of ``script`` is one draw: ``m`` a sphere that holds the
    whole volume (a miss), ``e`` an ``MbError``. The draws after the
    script are the real generator's.
    """

    def __init__(self, real, script):
        self._real = real
        self._script = script
        self.calls = 0

    def build(self, voi_shape, v_size, *, full_draw=True):
        """Give the next scripted draw, then the real ones."""
        self.calls += 1
        step = self._script[self.calls - 1 : self.calls]
        if step == "e":
            raise MbError("Generated membrane has zero volume.")
        if step == "m":
            return self._real.build_from_params(
                voi_shape, v_size, center=CENTRE, radius=5000.0, thick=30.0
            )
        return self._real.build(voi_shape, v_size, full_draw=full_draw)


@pytest.fixture(name="scripted")
def _scripted(monkeypatch):
    """Return a function that scripts the draws of the next generator."""
    holder = {}
    real_create = MbFactory.create

    def install(script):
        def create(mb_type, params):
            holder["gen"] = _ScriptedGenerator(
                real_create(mb_type, params), script
            )
            return holder["gen"]

        monkeypatch.setattr(MbFactory, "create", staticmethod(create))
        return holder

    return install


def _rejections(caplog):
    """Return the log records of rejected draws."""
    return [r for r in caplog.records if "draw rejected" in r.getMessage()]


class TestCrossesTheVoi:
    """The sign test equals the mesher's: one node < 0, another >= 0."""

    @pytest.mark.parametrize(
        "values, crosses",
        [
            ([-2.0, -1.0, 1.0, 2.0], True),
            ([-2.0, -1.0, -0.5, 0.0], True),
            ([-3.0, -2.0, -1.0, -0.5], False),
            ([0.5, 1.0, 2.0, 3.0], False),
            ([0.0, 1.0, 2.0, 3.0], False),
            ([0.0, 0.0, 0.0, 0.0], False),
        ],
        ids=[
            "both signs",
            "negative and zero",
            "all negative: the volume is inside",
            "all positive: the volume is outside",
            "zero and positive",
            "all zero",
        ],
    )
    def test_sign_table(self, values, crosses):
        """A field crosses the grid when it changes sign on it."""
        field = np.asarray(values, dtype=np.float32).reshape(2, 2, 1)
        assert _crosses_the_voi(field) is crosses

    def test_it_agrees_with_the_mesher_on_real_draws(self):
        """Sphere draws of 30 seeds: rejected exactly when no mesh."""
        gen = MbFactory.create("sphere", DRAWN_SPHERE)
        outcomes = set()
        for seed in range(30):
            random.seed(seed)
            mb = gen.build(SHAPE, V_SIZE, full_draw=False)
            mesh = marching_cubes(lp.shape_field(mb.shape, V_SIZE), 0.0)
            has_mesh = len(mesh[1]) > 0
            assert _crosses_the_voi(mb.shape) is has_mesh
            outcomes.add(has_mesh)
        assert outcomes == {True, False}


class TestAcceptedDraws:
    """A draw that crosses the volume is taken as before."""

    def test_a_sphere_inside_the_volume_is_accepted_at_once(
        self, scripted, caplog
    ):
        """One draw, no rejection logged."""
        holder = scripted("")
        with caplog.at_level(logging.DEBUG, logger="polnet"):
            mb = _draw(FIXED_SPHERE)
        assert holder["gen"].calls == 1
        assert _crosses_the_voi(mb.shape)
        assert not _rejections(caplog)

    def test_an_accepted_first_draw_leaves_the_random_streams_alone(self):
        """Same field and same generator states as a plain ``build``."""
        gen = MbFactory.create("sphere", DRAWN_SPHERE)
        checked = 0
        for seed in range(12):
            random.seed(seed)
            np.random.seed(seed)
            plain = gen.build(SHAPE, V_SIZE, full_draw=False)
            if not _crosses_the_voi(plain.shape):
                continue
            state = random.getstate()
            np_state = np.random.get_state()[1].copy()

            random.seed(seed)
            np.random.seed(seed)
            mb = _draw(DRAWN_SPHERE)

            np.testing.assert_array_equal(mb.shape, plain.shape)
            assert mb.geometry == plain.geometry
            assert random.getstate() == state
            np.testing.assert_array_equal(np.random.get_state()[1], np_state)
            checked += 1
        assert checked >= 6


class TestRejectedDraws:
    """A draw that misses the volume is drawn again."""

    @pytest.mark.parametrize("n_missed", [1, 2, MAX_MISSED_DRAWS - 1])
    def test_misses_are_drawn_again(self, scripted, caplog, n_missed):
        """The first draw that crosses the volume is returned."""
        holder = scripted("m" * n_missed)
        with caplog.at_level(logging.INFO, logger="polnet"):
            mb = _draw(FIXED_SPHERE)
        assert holder["gen"].calls == n_missed + 1
        assert _crosses_the_voi(mb.shape)
        assert mb.geometry["radius_A"] == 100.0
        assert len(_rejections(caplog)) == n_missed
        assert f"(1 of at most {MAX_MISSED_DRAWS})" in (
            _rejections(caplog)[0].getMessage()
        )

    def test_every_seed_of_the_shipped_sphere_gives_a_surface(self, caplog):
        """Seeds 0 to 39 of ``sphere.mbs`` keys: some need a second draw."""
        with caplog.at_level(logging.INFO, logger="polnet"):
            for seed in range(40):
                random.seed(seed)
                mb = _draw(DRAWN_SPHERE)
                assert _crosses_the_voi(mb.shape), f"seed {seed}"
        assert _rejections(caplog)

    def test_a_miss_is_not_a_failed_draw(self, scripted, caplog):
        """``MbError`` draws and misses have separate counts."""
        holder = scripted("emem")
        with caplog.at_level(logging.WARNING, logger="polnet"):
            mb = _draw(FIXED_SPHERE, max_tries=3)
        assert holder["gen"].calls == 5
        assert mb is not None
        assert not caplog.records

    def test_failed_draws_still_skip_the_membrane(self, scripted, caplog):
        """``max_tries`` ``MbError`` draws: a warning and no membrane."""
        holder = scripted("meme")
        with caplog.at_level(logging.WARNING, logger="polnet"):
            mb = _draw(FIXED_SPHERE, max_tries=2)
        assert holder["gen"].calls == 4
        assert mb is None
        assert "2 generator draws failed" in caplog.records[-1].getMessage()


class TestDrawsRunOut:
    """``MAX_MISSED_DRAWS`` misses stop the run with a clear error."""

    def test_the_constant_is_ten(self):
        """A module constant, not a key of the ``.mbs`` file."""
        assert MAX_MISSED_DRAWS == 10
        assert sample_module.MAX_MISSED_DRAWS == 10

    def test_scripted_misses_raise_after_the_last_one(self, scripted, caplog):
        """No draw beyond the maximum, and the log does not promise one."""
        holder = scripted("m" * (MAX_MISSED_DRAWS + 5))
        with caplog.at_level(logging.INFO, logger="polnet"):
            with pytest.raises(ValueError, match="10 draws of the sphere"):
                _draw(FIXED_SPHERE)
        assert holder["gen"].calls == MAX_MISSED_DRAWS
        logged = [r.getMessage() for r in _rejections(caplog)]
        assert len(logged) == MAX_MISSED_DRAWS
        assert all(text.endswith("; drawing again.") for text in logged[:-1])
        assert logged[-1].endswith(
            "(10 of at most 10), its surface does not cross the volume."
        )

    def test_radius_bounds_above_the_volume_name_mb_max_rad(self):
        """Every drawn sphere holds the volume: set ``MB_MAX_RAD``."""
        params = {**DRAWN_SPHERE, "MB_MIN_RAD": 5000, "MB_MAX_RAD": 6000}
        with pytest.raises(ValueError) as excinfo:
            _draw(params, mbs_path="/data/in_mbs/big.mbs")
        text = str(excinfo.value)
        assert text.startswith("/data/in_mbs/big.mbs: 10 draws of the sphere")
        assert "480 x 480 x 320 A" in text
        assert "Set MB_MAX_RAD in that file to at most half" in text
        assert "(160 A here)" in text
        assert "zero level set" not in text

    @pytest.mark.parametrize(
        "radius, centre",
        [(5000.0, CENTRE), (100.0, (5000.0, 5000.0, 5000.0))],
        ids=["holds the volume", "outside the volume"],
    )
    def test_a_fixed_sphere_names_the_keys_that_fix_it(self, radius, centre):
        """``MB_MAX_RAD`` would change nothing: the size is fixed."""
        params = {
            **DRAWN_SPHERE,
            "MB_CENTER_A": centre,
            "MB_RADIUS_A": radius,
        }
        with pytest.raises(ValueError) as excinfo:
            _draw(params)
        text = str(excinfo.value)
        assert text.startswith("in_mbs/scene.mbs: 10 draws of the sphere")
        assert "Check MB_RADIUS_A and MB_CENTER_A of that file" in text
        assert "MB_MAX_RAD" not in text

    @pytest.mark.parametrize(
        "mb_type, params, expected",
        [
            ("sphere", {}, "Set MB_MAX_RAD in that file"),
            ("toroid", {}, "Set MB_MAX_RAD in that file"),
            ("ellipsoid", {}, "Set MB_MAX_AXIS in that file"),
            ("toroid", {"MB_RADII_A": (900.0, 50.0)}, "Check MB_RADII_A and"),
            (
                "ellipsoid",
                {"MB_AXES_A": (9e3, 9e3, 9e3)},
                "Check MB_AXES_A and",
            ),
        ],
    )
    def test_the_hint_follows_the_type(self, mb_type, params, expected):
        """Each ``MB_TYPE`` has its own size keys."""
        error = _missed_draws_error(mb_type, params, SHAPE, V_SIZE, "a.mbs")
        assert isinstance(error, ValueError)
        assert expected in str(error)
        assert f"of the {mb_type} membrane (MB_TYPE)" in str(error)

    def test_a_type_without_size_keys_gets_no_hint(self):
        """``curvatubes`` draws no size: the message stops at the cause."""
        text = str(
            _missed_draws_error("curvatubes", {}, SHAPE, V_SIZE, "a.mbs")
        )
        assert text.endswith("or lies outside it.")

    def test_without_a_file_the_message_still_reads(self):
        """The Python API may pass parameters that come from no file."""
        text = str(_missed_draws_error("sphere", {}, SHAPE, V_SIZE, None))
        assert text.startswith("The membrane: 10 draws of the sphere")
