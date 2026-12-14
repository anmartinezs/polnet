"""Lipids displaced by membrane proteins: ``sample/membranes/displacement.py``.

Hand-built atom sets stand in for the registry templates: a "protein" of
heavy atoms on a ring and a two-atom "lipid" (the phosphorus at the local
origin and one tail atom 5 A below it), so which lipids clash is known in
closed form.
"""

import numpy as np
import pytest

from polnet.motifs.table import MOTIF_DTYPE
from polnet.sample.membranes import displacement as dp
from polnet.templates.atoms import AtomSet

R_C = 1.70  # Bondi carbon
R_P = 1.80


def _atom_set(xyz, z):
    xyz = np.asarray(xyz, dtype=np.float32)
    z = np.asarray(z, dtype=np.int8)
    r = np.where(z == 15, R_P, R_C)
    return AtomSet(
        xyz=xyz,
        z=z,
        vdw_volume_A3=(4.0 / 3.0 * np.pi * r**3).astype(np.float32),
    )


ATOMS = {
    # protein: one carbon at its local origin
    "prot": _atom_set([[0.0, 0.0, 0.0]], [6]),
    # lipid conformers: P at the origin, a carbon 5 A down its -z
    "lip_c001": _atom_set([[0.0, 0.0, 0.0], [0.0, 0.0, -5.0]], [15, 6]),
    "lip_c002": _atom_set([[0.0, 0.0, 0.0], [0.0, 0.0, -5.0]], [15, 6]),
}


@pytest.fixture(autouse=True)
def fake_atoms(monkeypatch):
    monkeypatch.setattr(
        dp.template_cache, "atoms", lambda registry, code: ATOMS[code]
    )


def _rows(rows):
    out = np.zeros(len(rows), dtype=MOTIF_DTYPE)
    for k, (label, polymer, monomer, xyz) in enumerate(rows):
        out[k] = (label, polymer, monomer, *xyz, 1.0, 0.0, 0.0, 0.0)
    return out


LIPIDS = [
    {"label": 1, "kind": "lipid", "templates": ["lip_c001", "lip_c002"]},
    {"label": 2, "kind": "lipid", "templates": ["lip_c001", "lip_c002"]},
]


def _scene():
    # protein 3 at the origin, protein 4 at x = 100
    return _rows(
        [
            (3, 0, 0, (0.0, 0.0, 0.0)),
            (4, 0, 0, (100.0, 0.0, 0.0)),
            # membrane 1: P at 2.9 A (clash by the P), tail at 2.9 A (P at
            # 7.9), P at 3.1 A (no clash), far away
            (1, 0, 1, (2.9, 0.0, 0.0)),
            (1, 1, 2, (0.0, 0.0, 7.9)),
            (1, 0, 1, (3.1, 0.0, 0.0)),
            (1, 1, 1, (50.0, 0.0, 0.0)),
            # membrane 2: one lipid near protein 4, one near protein 3
            (2, 0, 2, (100.0, 2.0, 0.0)),
            (2, 1, 1, (0.0, -2.5, 0.0)),
            # a cytosolic row next to a protein: never touched
            (5, 0, 0, (1.0, 1.0, 0.0)),
        ]
    )


PROTEINS = [{"label": 3, "template": "prot"}, {"label": 4, "template": "prot"}]


def test_whole_lipids_within_clash_are_removed():
    motifs = _scene()
    keep, report = dp.remove_displaced_lipids(
        motifs, LIPIDS, PROTEINS, registry=None
    )
    assert keep.tolist() == [
        True,
        True,
        False,
        False,
        True,
        True,
        False,
        False,
        True,
    ]
    assert report["n_removed"] == 4
    assert report["by_protein"] == {3: 3, 4: 1}
    # booked to the membrane the lipid belongs to, per leaflet
    assert report["by_membrane"][1] == {
        "n_removed": 2,
        "n_outer": 1,
        "n_inner": 1,
        "by_protein": {3: 2},
    }
    assert report["by_membrane"][2] == {
        "n_removed": 2,
        "n_outer": 1,
        "n_inner": 1,
        "by_protein": {3: 1, 4: 1},
    }
    assert report["n_candidates"] >= 4


def test_deterministic_and_order_free():
    motifs = _scene()
    keep, report = dp.remove_displaced_lipids(
        motifs, LIPIDS, PROTEINS, registry=None
    )
    perm = np.random.default_rng(0).permutation(len(motifs))
    keep_p, report_p = dp.remove_displaced_lipids(
        motifs[perm], LIPIDS, PROTEINS[::-1], registry=None
    )
    assert np.array_equal(keep_p, keep[perm])
    assert report_p["by_membrane"] == report["by_membrane"]


def test_closest_protein_takes_the_booking():
    motifs = _rows(
        [
            (3, 0, 0, (0.0, 0.0, 0.0)),
            (4, 0, 0, (4.0, 0.0, 0.0)),
            (1, 0, 1, (2.5, 0.0, 0.0)),  # 2.5 A from 3, 1.5 A from 4
        ]
    )
    keep, report = dp.remove_displaced_lipids(
        motifs, LIPIDS[:1], PROTEINS, registry=None
    )
    assert not keep[2]
    assert report["by_protein"] == {3: 0, 4: 1}


def test_tolerance_per_protein_and_vdw():
    motifs = _rows(
        [
            (3, 0, 0, (0.0, 0.0, 0.0)),
            (1, 0, 1, (3.2, 0.0, 0.0)),  # P-C 3.2 A: R_P + R_C - 0.4 = 3.1
            (1, 0, 1, (3.0, 0.0, 0.0)),  # 3.0 A < 3.1
        ]
    )
    keep, _ = dp.remove_displaced_lipids(
        motifs,
        LIPIDS[:1],
        [{"label": 3, "template": "prot", "clash_A": 3.5}],
        registry=None,
    )
    assert keep.tolist() == [True, False, False]
    keep, _ = dp.remove_displaced_lipids(
        motifs,
        LIPIDS[:1],
        [{"label": 3, "template": "prot", "clash_A": "vdw"}],
        registry=None,
    )
    assert keep.tolist() == [True, True, False]
    keep, _ = dp.remove_displaced_lipids(
        motifs, LIPIDS[:1], PROTEINS[:1], registry=None, clash_a=2.0
    )
    assert keep.tolist() == [True, True, True]


def test_rotation_poses_the_tail():
    # a quarter turn about y sends the tail (0, 0, -5) to (-5, 0, 0)
    motifs = _rows(
        [
            (3, 0, 0, (0.0, 0.0, 0.0)),
            (1, 0, 1, (7.0, 0.0, 0.0)),
            (1, 0, 1, (7.0, 0.0, 0.0)),
        ]
    )
    c, s = np.cos(np.pi / 4), np.sin(np.pi / 4)
    motifs[1]["q1"], motifs[1]["q3"] = c, s
    keep, _ = dp.remove_displaced_lipids(
        motifs, LIPIDS[:1], PROTEINS[:1], registry=None
    )
    assert keep.tolist() == [True, False, True]


def test_nothing_to_do():
    motifs = _scene()
    keep, report = dp.remove_displaced_lipids(
        motifs, LIPIDS, [], registry=None
    )
    assert keep.all() and report["n_removed"] == 0
    with pytest.raises(ValueError, match="criterion"):
        dp.remove_displaced_lipids(
            motifs, LIPIDS, PROTEINS, registry=None, criterion="anchor"
        )


@pytest.mark.parametrize(
    "params, expected",
    [
        ({}, (True, 3.0)),
        ({"PMER_REMOVE_LIPIDS": False}, (False, 3.0)),
        ({"PMER_CLASH_A": 2.5}, (True, 2.5)),
        ({"PMER_CLASH_A": "VDW"}, (True, "vdw")),
    ],
)
def test_displacement_params(params, expected):
    assert dp.displacement_params(params) == expected


@pytest.mark.parametrize(
    "params",
    [
        {"PMER_REMOVE_LIPIDS": "yes"},
        {"PMER_CLASH_A": 0.0},
        {"PMER_CLASH_A": "far"},
        {"PMER_CLASH_A": True},
    ],
)
def test_displacement_params_are_validated(params):
    with pytest.raises(ValueError):
        dp.displacement_params(params)
