"""Membrane proteins on a membrane without area in the placement domain.

The occupancy of a ``.pms`` is a percentage of the area of the
membrane's mid-surface mesh, clipped to the placement domain (the
volume minus its ``sample.voi_offset`` border). A membrane that crosses
the volume only inside that border keeps its lipids, which reach a
little further in, but no triangle of the mesh: the first protein
accepted on it divided by an area of zero and the run stopped ("float
division by zero"). Such a membrane now gets no membrane proteins, with
one warning that names it, and the sample goes on.

Needs the registered ``popc_c001..popc_c200`` templates and the
``pdb_mb_5tqq`` template.
"""

# The tests read the sample's VOI, fields and counts to check that a
# skipped set leaves them alone.
# pylint: disable=protected-access

import logging
import random

import numpy as np
import pytest

from polnet.sample.membranes import lipids as lp
from polnet.sample.pms import pm_field
from polnet.sample.sample import SyntheticSample
from tests.conftest import POPC_LIPID_KEYS, REPO_ROOT

V_SIZE = 10.0
SHAPE = (50, 50, 50)
CODE = "pdb_mb_5tqq"
# A sphere centred outside the volume whose surface reaches x = 30 A:
# inside the 4-voxel border (voxels 0..3), short of the placement domain.
BORDER_SPHERE = {
    "MB_TYPE": "sphere",
    "MB_CENTER_A": (-200.0, 250.0, 250.0),
    "MB_RADIUS_A": 230.0,
    **POPC_LIPID_KEYS,
}
# A sphere well inside the volume, clear of the other one.
INNER_SPHERE = {
    "MB_TYPE": "sphere",
    "MB_CENTER_A": (300.0, 250.0, 250.0),
    "MB_RADIUS_A": 80.0,
    **POPC_LIPID_KEYS,
}
BORDER_MBS = "in_mbs/border_sphere.mbs"
INNER_MBS = "in_mbs/inner_sphere.mbs"


def _pm_params(**extra):
    params = {
        "MMER_ID": CODE,
        "MMER_ISO": 0.046,
        "PMER_L": 1.2,
        "PMER_L_MAX": 3000,
        "PMER_OCC": 20,
        "PMER_OVER_TOL": 0.1,
    }
    params.update(extra)
    return params


@pytest.fixture(scope="module", name="registry_ok")
def _registry_ok(registry):
    if "popc_c001" not in registry or CODE not in registry:
        pytest.skip(
            "lipid conformer or membrane-protein templates not registered"
        )
    if not (
        REPO_ROOT / "data" / POPC_LIPID_KEYS["MB_LIPID_ENSEMBLE"]
    ).is_file():
        pytest.skip("POPC ensemble PDB not present")
    return registry


@pytest.fixture(name="logged")
def _logged():
    """Collect the records of the ``polnet`` logger, INFO and above."""
    records = []

    class _Collector(logging.Handler):
        def emit(self, record):
            records.append(record)

    log = logging.getLogger("polnet")
    handler = _Collector(level=logging.INFO)
    level = log.level
    log.addHandler(handler)
    log.setLevel(logging.INFO)
    yield records
    log.removeHandler(handler)
    log.setLevel(level)


def _warnings(records) -> list[str]:
    return [r.getMessage() for r in records if r.levelno >= logging.WARNING]


def _sample(registry, *membranes, seed=3):
    """Build a sample with the given ``(params, mbs_path)`` membranes."""
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=SHAPE, v_size=V_SIZE, offset=(4, 4, 4))
    for params, mbs_path in membranes:
        sample.add_set_lipid_membranes(
            dict(params),
            registry,
            data_path=REPO_ROOT / "data",
            tomo_index=1,
            seed=seed,
            mbs_path=mbs_path,
        )
    random.seed(5)
    np.random.seed(5)
    return sample


def _mb_protein_entries(sample) -> list[dict]:
    return [e for e in sample.label_registry if e["type"] == "mbprotein"]


def _state(sample) -> dict:
    """Return what a set of membrane proteins may change in a sample."""
    return {
        "voi": sample._voi.copy(),
        "motifs": sample.motifs.tobytes(),
        "labels": [(e["label"], e["type"]) for e in sample.label_registry],
        "membranes": [
            {k: v for k, v in m.items() if not isinstance(v, np.ndarray)}
            for m in sample.membranes
        ],
        "counts": dict(sample._structure_counts),
    }


def _assert_same_state(before: dict, after: dict) -> None:
    assert np.array_equal(before.pop("voi"), after.pop("voi"))
    assert before == after


class TestMembraneOnlyInTheBorder:
    """The mid-surface crosses the volume only inside the border."""

    def test_the_membrane_is_kept_and_its_mesh_has_no_triangle(
        self, registry_ok
    ):
        """The case itself: lipids in the domain, no area there."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))

        assert [m["entity"] for m in sample.membranes] == [1]
        assert len(sample.motifs) > 100
        poly = lp.midsurface_poly(sample._lipid_fields[1], sample._bg_voi)
        assert poly.GetNumberOfPoints() > 0
        assert poly.GetNumberOfCells() == 0

    def test_one_warning_names_the_membrane_and_nothing_is_raised(
        self, registry_ok, logged
    ):
        """Index, ``MB_TYPE`` and file; no "float division by zero"."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))

        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)

        warnings = _warnings(logged)
        assert len(warnings) == 1
        assert warnings[0].startswith(
            f"Lipid membrane 1 (sphere, {BORDER_MBS}): "
        )
        assert "no area inside the placement domain" in warnings[0]
        assert "sample.voi_offset" in warnings[0]
        assert "no membrane proteins were placed on it" in warnings[0]

    def test_no_protein_is_placed_and_the_sample_is_as_before(
        self, registry_ok
    ):
        """The VOI the failed network carved is put back; no entity."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))
        before = _state(sample)

        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)

        assert not _mb_protein_entries(sample)
        assert before["labels"] == [(1, "membrane")]
        _assert_same_state(before, _state(sample))

    def test_the_sidecar_block_of_the_membrane_does_not_record_it(
        self, registry_ok
    ):
        """The skip is a warning only, like the other skips."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))
        keys = set(sample.membranes[0])
        entry = dict(sample.label_registry[0])

        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)

        assert set(sample.membranes[0]) == keys
        assert sample.label_registry[0] == entry

    def test_later_sets_skip_the_membrane_without_another_warning(
        self, registry_ok, logged
    ):
        """One warning per membrane, however many ``.pms`` follow."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))
        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)
        before = _state(sample)

        for occ in (20, 5):
            sample.add_set_mb_proteins(
                _pm_params(PMER_OCC=occ), registry=registry_ok
            )

        assert len(_warnings(logged)) == 1
        _assert_same_state(before, _state(sample))

    def test_without_a_file_the_warning_names_index_and_type(
        self, registry_ok, logged
    ):
        """A membrane added without ``mbs_path`` (Python callers)."""
        sample = _sample(registry_ok, (BORDER_SPHERE, None))

        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)

        warnings = _warnings(logged)
        assert len(warnings) == 1
        assert warnings[0].startswith("Lipid membrane 1 (sphere): ")

    def test_a_set_that_registers_no_polymer_ends_as_before(
        self, registry_ok, logged
    ):
        """``PMER_OCC = 0`` never divided by the area: nothing new."""
        sample = _sample(registry_ok, (BORDER_SPHERE, BORDER_MBS))
        before = _state(sample)

        sample.add_set_mb_proteins(
            _pm_params(PMER_OCC=0), registry=registry_ok
        )

        assert not _warnings(logged)
        assert any(
            r.getMessage()
            == f"No {CODE} membrane proteins generated on membrane 1."
            for r in logged
        )
        _assert_same_state(before, _state(sample))
        # the membrane is not set aside: the next set is tried on it
        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)
        assert len(_warnings(logged)) == 1


class TestMembraneWithArea:
    """Controls: where the area is positive nothing changes."""

    def test_proteins_are_placed_and_nothing_is_warned(
        self, registry_ok, logged
    ):
        """A sphere inside the volume gets its proteins, silently."""
        sample = _sample(registry_ok, (INNER_SPHERE, INNER_MBS))
        voxels = int(sample._voi.sum())

        sample.add_set_mb_proteins(
            _pm_params(PMER_OCC=5), registry=registry_ok
        )

        entries = _mb_protein_entries(sample)
        assert len(entries) == 1
        assert entries[0]["membrane"]["entity"] == 1
        assert int(sample._voi.sum()) < voxels
        assert not _warnings(logged)

    def test_the_other_membrane_of_a_scene_still_gets_its_proteins(
        self, registry_ok, logged
    ):
        """One membrane in the border, one inside: the run goes on."""
        sample = _sample(
            registry_ok,
            (BORDER_SPHERE, BORDER_MBS),
            (INNER_SPHERE, INNER_MBS),
        )
        assert [m["entity"] for m in sample.membranes] == [1, 2]

        for occ in (5, 3):
            sample.add_set_mb_proteins(
                _pm_params(PMER_OCC=occ), registry=registry_ok
            )

        warnings = _warnings(logged)
        assert len(warnings) == 1
        assert warnings[0].startswith(
            f"Lipid membrane 1 (sphere, {BORDER_MBS}): "
        )
        entries = _mb_protein_entries(sample)
        assert entries
        assert {e["membrane"]["entity"] for e in entries} == {2}

    def test_another_division_by_zero_is_not_taken_for_this_one(
        self, registry_ok, logged, monkeypatch
    ):
        """With a positive area the error is raised as it was."""
        sample = _sample(registry_ok, (INNER_SPHERE, INNER_MBS))
        before = _state(sample)

        def _fails(self):
            raise ZeroDivisionError("another one")

        monkeypatch.setattr(
            pm_field.NetSAWLCPolyField, "build_network", _fails
        )
        with pytest.raises(ZeroDivisionError, match="another one"):
            sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)

        assert not _warnings(logged)
        _assert_same_state(before, _state(sample))
