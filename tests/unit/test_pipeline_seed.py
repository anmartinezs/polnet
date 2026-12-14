"""``pipeline._seed_rngs`` seeds ``random``, ``np.random`` and ``torch``.

``torch`` is the one the ``curvatubes`` generator draws its initial phase
field from on every flow but ``cons``: left unseeded, two runs of one
seed draw two different membranes.
"""

import random

import numpy as np
import pytest
import torch

from polnet.pipeline import _seed_rngs
from polnet.sample.membranes.mb_curvatubes import CurvatubesGen


def _draws() -> tuple[float, float, list[float]]:
    return random.random(), float(np.random.rand()), torch.rand(4).tolist()


def test_one_seed_gives_one_stream_on_the_three_rngs():
    _seed_rngs(42)
    first = _draws()
    _seed_rngs(42)
    assert _draws() == first
    _seed_rngs(43)
    other = _draws()
    assert all(a != b for a, b in zip(other, first))


def test_no_seed_reseeds_the_three_rngs_after_a_seeded_run():
    _seed_rngs(42)
    seeded = _draws()
    _seed_rngs(42)
    _seed_rngs(None)
    assert all(a != b for a, b in zip(_draws(), seeded))


@pytest.mark.skipif(
    not torch.cuda.is_available(), reason="curvatubes needs a CUDA device"
)
@pytest.mark.parametrize("flow", ["averm0", "L2", "cons"])
def test_curvatubes_draw_is_reproducible_from_the_seed(flow):
    """The thickness and the optimised phase field of one draw.

    Both are compared before any ``MbError`` check on the level set.
    """
    gen = CurvatubesGen.from_params(
        {
            "MB_THICK_RG": (25.0, 35.0),
            "CT_FLOW_TYPE": flow,
            "CT_MAXEVAL": 50,
            "CT_INFORM_EVERY": 0,
        }
    )

    def draw(seed: int) -> tuple[float, np.ndarray]:
        _seed_rngs(seed)
        thick, _, u, _ = gen._draw_phase_field((32, 32, 16), 10.0)
        return thick, u

    thick, u = draw(42)
    thick_again, u_again = draw(42)
    assert thick_again == thick
    assert np.array_equal(u_again, u)
    thick_other, u_other = draw(43)
    assert thick_other != thick
    assert not np.array_equal(u_other, u)
