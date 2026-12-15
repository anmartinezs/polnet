"""Full pipeline regression tests for SyntheticSample.

These tests run a complete sample build (membranes + filaments) with a
fixed seed and assert invariants and snapshot values.
"""

import random

import numpy as np
import pytest

from polnet.sample.sample import SyntheticSample
from polnet.templates import cache as template_cache
from tests.conftest import (
    MT_PARAMS,
    OFFSET,
    TINY_SHAPE,
    V_SIZE,
    add_lipid_sphere,
    assert_sample_invariants,
    mt_dimer_blob,
)


@pytest.fixture(autouse=True)
def _blob_footprint(blob_footprint):
    """Pin every template code's footprint to the synthetic MT-dimer blob.

    MT_PARAMS is tuned against that small blob, not the real, much
    larger tubulin footprint (see conftest.py's mt_params fixture).
    """
    return blob_footprint


# ---------------------------------------------------------------------------
# Helper to build the canonical sample
# ---------------------------------------------------------------------------

SEED = 42


def _build_sample(registry, seed=SEED):
    """Build a deterministic sample with sphere + MT network."""
    random.seed(seed)
    np.random.seed(seed)

    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    add_lipid_sphere(sample, registry)

    random.seed(seed + 1)
    np.random.seed(seed + 1)
    sample.add_helicoidal_network(dict(MT_PARAMS), registry=registry)

    return sample


def _build_membrane_only_sample(registry, seed=SEED):
    """Build a membrane-only sample.

    The lipid placement is seeded by ``(seed, tomo_index, entity)``.
    """
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    add_lipid_sphere(sample, registry)
    return sample


# ---------------------------------------------------------------------------
# Determinism
# ---------------------------------------------------------------------------


class TestDeterminism:
    def test_label_registry_identical_across_two_runs(self, registry):
        """Label registry (model names + entity IDs) must be deterministic."""
        s1 = _build_membrane_only_sample(registry)
        s2 = _build_membrane_only_sample(registry)
        assert s1.label_registry == s2.label_registry

    def test_full_pipeline_registry_length_stable(self, registry):
        """Full pipeline: registry length must be consistent across runs.

        This test checks the count only. The rows of a seeded build are
        pinned by ``test_golden_builds.py``, one build per structure type:
        the row count and the integer columns exactly, the poses within
        1e-6.
        """
        s1 = _build_sample(registry)
        s2 = _build_sample(registry)
        assert len(s1.label_registry) == len(s2.label_registry)


# ---------------------------------------------------------------------------
# Invariants after full pipeline
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def pipeline_sample(registry):
    """One sphere + MT sample, shared by the read-only tests below.

    Builds under the synthetic MT-dimer blob footprint, same as the
    module's autouse ``_blob_footprint`` fixture, but through its own
    ``MonkeyPatch.context()``: a function-scoped fixture cannot be
    requested from a class-scoped one.
    """
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        sample = _build_sample(registry)
    return sample


class TestFullPipelineInvariants:
    def test_invariants_hold(self, pipeline_sample):
        assert_sample_invariants(pipeline_sample)

    def test_motif_coordinates_finite(self, pipeline_sample):
        m = pipeline_sample.motifs
        assert np.all(np.isfinite(m["x"]))
        assert np.all(np.isfinite(m["y"]))
        assert np.all(np.isfinite(m["z"]))

    def test_motif_labels_in_registry(self, pipeline_sample):
        """Every unique motif label should appear in the label registry."""
        registry_ids = {
            entry["label"] for entry in pipeline_sample.label_registry
        }
        motif_labels = set(np.unique(pipeline_sample.motifs["label"]).tolist())
        assert motif_labels.issubset(registry_ids)
