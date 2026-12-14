"""``CurvatubesGen.build(full_draw=False)``: the shape-only draw.

The lipid adapter's draw: the full draw without the mask and surface,
from the same random numbers and with the same failures.
"""

import random

import numpy as np
import pytest

import torch

from polnet.sample import sample as sample_module
from polnet.sample.membranes.mb import MbError, MbUnavailableError
from polnet.sample.membranes.mb_curvatubes import CurvatubesGen

SHAPE = (12, 10, 8)
V_SIZE = 10.0


def _phase_field(seed: int, kind: str = "mixed") -> np.ndarray:
    """Return a synthetic phase field in place of the optimisation."""
    rng = np.random.default_rng(seed)
    u = rng.uniform(-1.0, 1.0, size=SHAPE).astype(np.float32)
    if kind == "all_positive":
        return np.abs(u) + np.float32(0.01)
    if kind == "all_negative":
        return -np.abs(u) - np.float32(0.01)
    if kind == "zero_or_positive":
        # no node below zero: the mask shell is not empty (u > 0 is not
        # everywhere) but vtkMarchingCubes at u = 0 (nodes >= 0 are inside) has
        # no mixed cell, so the full draw raises; the shape-only one must too
        u = np.abs(u)
        u.flat[::3] = 0.0
        return u
    return u


def _gen(monkeypatch, kind: str) -> CurvatubesGen:
    gen = CurvatubesGen.from_params({"MB_THICK_RG": (25.0, 35.0)})
    calls = []

    def fake_run(self, voi_shape):
        calls.append(tuple(voi_shape))
        # one draw from the global RNG, as the seeded optimisation does
        return _phase_field(random.randrange(1 << 30), kind)

    monkeypatch.setattr(CurvatubesGen, "_run_curvatubes", fake_run)
    gen._calls = calls
    return gen


def test_shape_only_draw_is_the_full_draw_without_mask_and_surface(
    monkeypatch,
):
    gen = _gen(monkeypatch, "mixed")
    random.seed(1234)
    full = gen.build(SHAPE, V_SIZE)
    state_full = random.getstate()
    random.seed(1234)
    shape_only = gen.build(SHAPE, V_SIZE, full_draw=False)
    assert random.getstate() == state_full  # the same random numbers consumed
    assert gen._calls == [SHAPE, SHAPE]
    assert shape_only.thick == full.thick
    assert np.array_equal(shape_only.shape, full.shape)
    assert shape_only.geometry == full.geometry
    assert full.mask.sum() > 0 and full.vtp.GetNumberOfPoints() > 0
    for name in ("mask", "vtp", "vol"):
        with pytest.raises(ValueError, match="shape-only"):
            getattr(shape_only, name)
    with pytest.raises(ValueError, match="shape-only"):
        shape_only.masking(np.ones(SHAPE, dtype=bool))
    with pytest.raises(ValueError, match="shape-only"):
        shape_only.insert_svol(np.zeros(SHAPE, dtype=bool))


@pytest.mark.parametrize(
    "kind", ["all_positive", "all_negative", "zero_or_positive"]
)
def test_shape_only_draw_fails_exactly_where_the_full_one_does(
    monkeypatch, kind
):
    gen = _gen(monkeypatch, kind)
    random.seed(99)
    with pytest.raises(MbError):
        gen.build(SHAPE, V_SIZE)
    state_full = random.getstate()
    random.seed(99)
    with pytest.raises(MbError):
        gen.build(SHAPE, V_SIZE, full_draw=False)
    assert random.getstate() == state_full


def _count_runs(monkeypatch) -> list:
    """Patch CUDA away and count the calls of the real optimisation."""
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    calls = []
    real_run = CurvatubesGen._run_curvatubes

    def counted(self, voi_shape):
        calls.append(tuple(voi_shape))
        return real_run(self, voi_shape)

    monkeypatch.setattr(CurvatubesGen, "_run_curvatubes", counted)
    return calls


def test_unavailable_is_not_a_failed_draw():
    assert not issubclass(MbUnavailableError, MbError)


@pytest.mark.parametrize("full_draw", [True, False])
def test_without_cuda_the_draw_raises_unavailable(monkeypatch, full_draw):
    calls = _count_runs(monkeypatch)
    gen = CurvatubesGen.from_params({"MB_THICK_RG": (25.0, 35.0)})
    with pytest.raises(MbUnavailableError, match="need a CUDA GPU"):
        gen.build(SHAPE, V_SIZE, full_draw=full_draw)
    assert len(calls) == 1


def test_without_cuda_the_lipid_draw_does_not_retry(monkeypatch):
    calls = _count_runs(monkeypatch)
    with pytest.raises(MbUnavailableError, match="need a CUDA GPU"):
        sample_module._draw_lipid_midsurface(
            "curvatubes", {"MB_THICK_RG": (25.0, 35.0)}, SHAPE, V_SIZE, 10
        )
    assert len(calls) == 1


def test_without_cuda_generate_set_does_not_return_an_empty_set(monkeypatch):
    calls = _count_runs(monkeypatch)
    gen = CurvatubesGen.from_params({"MB_THICK_RG": (25.0, 35.0)})
    with pytest.raises(MbUnavailableError, match="need a CUDA GPU"):
        gen.generate_set(voi=np.ones(SHAPE, dtype=bool), v_size=V_SIZE)
    assert len(calls) == 1
