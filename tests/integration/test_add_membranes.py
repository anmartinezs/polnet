"""Integration tests for the atomistic lipid membrane of ``SyntheticSample``.

Every membrane is an atomistic lipid membrane: ``add_set_lipid_membranes``
draws one shape from a generator, places the POPC ensemble on it and
emits one motif row per lipid.
"""

import logging

import numpy as np
import pytest

from polnet.sample.membranes.mb_factory import (
    MbFactory,
    reject_mesh_only_mb_schema,
)
from polnet.sample.membranes.mb import MbError
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    REPO_ROOT,
    add_lipid_sphere,
    assert_sample_invariants,
)


class TestAddLipidSphere:
    def test_invariants_hold(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        assert_sample_invariants(basic_sample)

    def test_registry_entry_is_lipid(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        entries = [
            e for e in basic_sample.label_registry if e["type"] == "membrane"
        ]
        assert len(basic_sample.label_registry) == 1
        assert len(entries) == 1
        entry = entries[0]
        assert entry["kind"] == "lipid"
        assert "template" not in entry
        assert len(entry["templates"]) == 200

    def test_mbs_vtp_is_set(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        assert basic_sample.mbs_vtp is not None

    def test_rows_are_the_lipids(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        label = basic_sample.label_registry[0]["label"]
        m = basic_sample.motifs
        assert len(m) > 0
        assert set(m["polymer"].tolist()) <= {0, 1}
        assert np.all(m["label"] == label)

    def test_membranes_block_has_a_lipid_entry(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        membranes = basic_sample.membranes
        assert len(membranes) == 1
        assert membranes[0]["kind"] == "lipid"
        assert "geometry" in membranes[0]

    def test_second_sphere_adds_second_entry(self, basic_sample, registry):
        add_lipid_sphere(basic_sample, registry)
        second = dict(LIPID_SPHERE_PARAMS, MB_CENTER_A=(500.0, 500.0, 650.0))
        add_lipid_sphere(basic_sample, registry, params=second)
        entries = [
            e for e in basic_sample.label_registry if e["type"] == "membrane"
        ]
        assert len(entries) == 2
        assert len({e["label"] for e in entries}) == 2
        assert_sample_invariants(basic_sample)

    def test_missing_mb_type_raises_key_error(self, basic_sample, registry):
        params = dict(LIPID_SPHERE_PARAMS)
        del params["MB_TYPE"]
        with pytest.raises(KeyError):
            basic_sample.add_set_lipid_membranes(
                params,
                registry,
                data_path=REPO_ROOT / "data",
                tomo_index=1,
                seed=42,
            )


class _FlakyGenerator:
    """Wrap a real generator; ``build`` fails ``n_fail`` times first."""

    def __init__(self, real, n_fail):
        self._real = real
        self.n_fail = n_fail
        self.calls = 0

    def build(self, *args, **kwargs):
        self.calls += 1
        if self.calls <= self.n_fail:
            raise MbError("Generated membrane has zero volume.")
        return self._real.build(*args, **kwargs)


def _flaky(monkeypatch, n_fail):
    holder = {}
    real_create = MbFactory.create

    def create(mb_type, params):
        holder["gen"] = _FlakyGenerator(real_create(mb_type, params), n_fail)
        return holder["gen"]

    monkeypatch.setattr(MbFactory, "create", staticmethod(create))
    return holder


class TestGeneratorRetries:
    def test_retries_until_a_draw_succeeds(
        self, basic_sample, registry, monkeypatch
    ):
        holder = _flaky(monkeypatch, 2)
        add_lipid_sphere(basic_sample, registry)
        assert holder["gen"].calls == 3
        assert len(basic_sample.label_registry) == 1
        assert len(basic_sample.motifs) > 0

    def test_all_draws_failing_skips(
        self, basic_sample, registry, monkeypatch, caplog
    ):
        holder = _flaky(monkeypatch, 10**6)
        with caplog.at_level(logging.WARNING):
            add_lipid_sphere(basic_sample, registry)
        assert holder["gen"].calls == 10
        assert len(basic_sample.label_registry) == 0
        assert len(basic_sample.motifs) == 0
        assert any(
            r.levelno == logging.WARNING and "10 generator draws" in r.message
            for r in caplog.records
        )

    def test_max_tries_one_skips_after_one_failure(
        self, basic_sample, registry, monkeypatch
    ):
        holder = _flaky(monkeypatch, 1)
        basic_sample.add_set_lipid_membranes(
            params=dict(LIPID_SPHERE_PARAMS),
            registry=registry,
            data_path=REPO_ROOT / "data",
            tomo_index=1,
            seed=42,
            max_tries=1,
        )
        assert holder["gen"].calls == 1
        assert len(basic_sample.label_registry) == 0
        assert len(basic_sample.motifs) == 0


class TestRejectMeshOnlySchema:
    def test_mbs_without_lipid_keys_is_refused(self):
        params = {
            "MB_TYPE": "sphere",
            "MB_THICK_RG": (25.0, 35.0),
            "MB_OCC_RG": (0.001, 0.002),
        }
        with pytest.raises(ValueError, match="MB_LIPID_ENSEMBLE"):
            reject_mesh_only_mb_schema(params)

    def test_lipid_mbs_is_accepted(self):
        reject_mesh_only_mb_schema(dict(LIPID_SPHERE_PARAMS))
        reject_mesh_only_mb_schema({"MB_TYPE": "lipid_sphere"})
