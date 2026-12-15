"""Unit tests for ``polnet.render.engine._load_full_instances``.

Covers a rigid entity whose rows build one
:class:`~polnet.render.density.Instances` with the right row count, atom
count and ``row_index``.
``template_cache.atoms`` is monkeypatched so this stays a pure unit
test -- no registry files, no gemmi parse.
"""

import numpy as np
import pytest

from polnet.motifs.table import MOTIF_DTYPE
from polnet.render import engine
from polnet.templates.atoms import AtomSet


def _two_chain_atom_set() -> AtomSet:
    """Chain A (z = -6, -4, centroid -5); chain B (z = 8, 10, centroid 9).

    Chain B's atoms are farther from the origin than chain A's.
    """
    return AtomSet(
        xyz=np.array(
            [
                [0.0, 0.0, -6.0],
                [0.0, 0.0, -4.0],
                [0.0, 0.0, 8.0],
                [0.0, 0.0, 10.0],
            ],
            dtype=np.float32,
        ),
        z=np.array([6, 6, 6, 6], dtype=np.int8),
        vdw_volume_A3=np.array([1.0, 1.0, 1.0, 1.0], dtype=np.float32),
        chain=np.array([0, 0, 1, 1], dtype=np.int32),
        chain_ids=("A", "B"),
    )


def _motif_row(label, polymer, monomer):
    return (
        label,
        polymer,
        monomer,
        float(monomer),
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
    )


@pytest.fixture(autouse=True)
def _patch_atoms(monkeypatch):
    monkeypatch.setattr(
        engine.template_cache, "atoms", lambda *a, **k: _two_chain_atom_set()
    )


class TestLoadFullInstances:
    def test_builds_one_instances(self):
        label_registry = [
            {"label": 5, "kind": "rigid", "template": "tmpl"},
        ]
        motifs = np.array(
            [_motif_row(5, 0, 0), _motif_row(5, 0, 1)], dtype=MOTIF_DTYPE
        )

        result = engine._load_full_instances(object(), label_registry, motifs)

        assert len(result) == 1
        inst, radius = result[0]
        assert inst.atoms.n_atoms == 4
        np.testing.assert_array_equal(inst.row_index, [0, 1])
        assert radius == pytest.approx(inst.atoms.bounding_radius_A)
