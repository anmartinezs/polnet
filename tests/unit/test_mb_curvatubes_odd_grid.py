"""Curvatubes on a grid with an odd axis: a clear error when the blur is on.

The blur filter of the solver has ``2 * (n // 2)`` taps for an axis of
``n`` voxels, so with ``CT_SIGMA_BLUR`` set (its default is 1.0) an odd
axis stopped the run inside the solver ("The size of tensor a (51) must
match the size of tensor b (50)"). The draw now refuses such a grid
first, with a message that names ``sample.voi_shape``. What runs with
an odd axis keeps running: ``CT_SIGMA_BLUR = None`` (no blur) and
``CT_UPSCALE > 1`` (the solver gets an even grid).
"""

import random

import numpy as np
import pytest
import torch

from polnet.sample.membranes.mb import MbError, MbUnavailableError
from polnet.sample.membranes.mb_curvatubes import (
    CurvatubesGen,
    solve_shape_for,
)
from polnet.sample.sample import _draw_lipid_midsurface

EVEN = (12, 10, 8)
ODD_SHAPES = [(13, 10, 8), (12, 11, 8), (12, 10, 9), (13, 11, 9)]
V_SIZE = 10.0
BASE = {"MB_TYPE": "curvatubes", "MB_THICK_RG": (25.0, 35.0)}
MESSAGE = "even number of voxels on every axis of sample.voi_shape"


@pytest.fixture(name="solver_calls")
def _solver_calls(monkeypatch):
    """Replace the optimisation by a random field; return the grids asked."""
    calls = []

    def fake_run(self, voi_shape):  # pylint: disable=unused-argument
        calls.append(tuple(int(n) for n in voi_shape))
        rng = np.random.default_rng(7)
        return rng.uniform(-1.0, 1.0, size=calls[-1]).astype(np.float32)

    monkeypatch.setattr(CurvatubesGen, "_run_curvatubes", fake_run)
    return calls


class TestOddGridWithTheBlur:
    """Refused before the solver, the CUDA check and any random number."""

    @pytest.mark.parametrize("shape", ODD_SHAPES)
    @pytest.mark.parametrize("full_draw", [True, False])
    def test_an_odd_axis_is_refused(self, solver_calls, shape, full_draw):
        """The default blur (``CT_SIGMA_BLUR`` absent, 1.0) is on."""
        gen = CurvatubesGen.from_params(BASE)
        random.seed(5)
        state = random.getstate()

        with pytest.raises(ValueError, match=MESSAGE) as excinfo:
            gen.build(shape, V_SIZE, full_draw=full_draw)

        text = str(excinfo.value)
        assert f"got {list(shape)}" in text
        assert "while CT_SIGMA_BLUR is set" in text
        assert "CT_SIGMA_BLUR = None or CT_UPSCALE > 1" in text
        assert "tensor" not in text
        assert not solver_calls
        assert random.getstate() == state

    def test_the_blur_of_the_shipped_file_is_on(self, solver_calls):
        """``data/in_mbs/curvatubes.mbs`` sets ``CT_SIGMA_BLUR = 3.0``."""
        gen = CurvatubesGen.from_params({**BASE, "CT_SIGMA_BLUR": 3.0})
        with pytest.raises(ValueError, match=MESSAGE):
            gen.build((51, 51, 51), V_SIZE, full_draw=False)
        assert not solver_calls

    def test_upscale_one_written_in_the_file_is_refused_too(
        self, solver_calls
    ):
        """``CT_UPSCALE = 1`` is the default: the VOI grid is solved."""
        gen = CurvatubesGen.from_params({**BASE, "CT_UPSCALE": 1})
        with pytest.raises(ValueError, match=MESSAGE):
            gen.build(ODD_SHAPES[0], V_SIZE, full_draw=False)
        assert not solver_calls

    def test_the_error_is_not_a_failed_draw(self, solver_calls):
        """An ``MbError`` would be drawn again ten times and skipped."""
        gen = CurvatubesGen.from_params(BASE)
        with pytest.raises(ValueError) as excinfo:
            gen.build(ODD_SHAPES[0], V_SIZE, full_draw=False)
        assert not isinstance(excinfo.value, MbError)

        with pytest.raises(ValueError, match=MESSAGE):
            _draw_lipid_midsurface(
                "curvatubes", BASE, ODD_SHAPES[0], V_SIZE, 10
            )
        assert not solver_calls

    def test_it_comes_before_the_cuda_check(self, monkeypatch):
        """Without a GPU the odd grid is still what the user is told."""
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
        gen = CurvatubesGen.from_params(BASE)
        with pytest.raises(ValueError, match=MESSAGE):
            gen.build(ODD_SHAPES[0], V_SIZE, full_draw=False)
        with pytest.raises(MbUnavailableError):
            gen.build(EVEN, V_SIZE, full_draw=False)


class TestGridsThatKeepRunning:
    """No error where the solver runs today."""

    @pytest.mark.parametrize("blur", [1.0, 3.0, None])
    def test_an_even_grid_is_solved_as_it_is(self, solver_calls, blur):
        """Even on every axis: the VOI grid goes to the solver."""
        gen = CurvatubesGen.from_params({**BASE, "CT_SIGMA_BLUR": blur})
        mb = gen.build(EVEN, V_SIZE, full_draw=False)
        assert solver_calls == [EVEN]
        assert mb.shape.shape == EVEN

    @pytest.mark.parametrize("shape", ODD_SHAPES)
    def test_an_odd_grid_without_the_blur_is_solved_as_it_is(
        self, solver_calls, shape
    ):
        """``CT_SIGMA_BLUR = None``: the odd grid goes to the solver."""
        gen = CurvatubesGen.from_params({**BASE, "CT_SIGMA_BLUR": None})
        mb = gen.build(shape, V_SIZE, full_draw=False)
        assert solver_calls == [shape]
        assert mb.shape.shape == shape
        assert mb.geometry["solve_shape"] == list(shape)

    @pytest.mark.parametrize("shape", ODD_SHAPES)
    def test_an_odd_grid_with_upscale_is_solved_on_an_even_one(
        self, solver_calls, shape
    ):
        """``CT_UPSCALE = 2``: the solve grid is even, the field odd."""
        gen = CurvatubesGen.from_params({**BASE, "CT_UPSCALE": 2})
        mb = gen.build(shape, V_SIZE, full_draw=False)
        assert solver_calls == [solve_shape_for(shape, 2.0)]
        assert all(n % 2 == 0 for n in solver_calls[0])
        assert mb.shape.shape == shape


@pytest.mark.skipif(not torch.cuda.is_available(), reason="needs CUDA")
class TestRealSolver:
    """The real optimisation, 20 evaluations on a small grid."""

    QUICK = {**BASE, "CT_MAXEVAL": 20, "CT_INFORM_EVERY": 0}

    def _run(self, params, shape):
        """Run the solver on ``shape`` with all generators seeded."""
        random.seed(1)
        np.random.seed(1)
        torch.manual_seed(1)
        torch.cuda.manual_seed_all(1)
        gen = CurvatubesGen.from_params(params)
        return gen._run_curvatubes(shape)  # pylint: disable=protected-access

    def test_an_odd_grid_without_the_blur_runs(self):
        """What the check lets through is what the solver can do."""
        field = self._run({**self.QUICK, "CT_SIGMA_BLUR": None}, (25, 24, 24))
        assert field.shape == (25, 24, 24)
        assert np.isfinite(field).all()

    def test_an_odd_grid_with_the_blur_is_what_the_solver_cannot_do(self):
        """The failure the check replaces, as the solver words it."""
        with pytest.raises(RuntimeError, match="size of tensor"):
            self._run(self.QUICK, (25, 24, 24))
