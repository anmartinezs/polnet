"""Unit tests for FlmsFactory dispatch and the actin parameter generator."""

import pytest

from polnet.sample.filaments.actin import HxParamGenBranched
from polnet.sample.filaments.flms_factory import FlmsFactory
from tests.conftest import V_SIZE

# ---------------------------------------------------------------------------
# Unknown type / missing registry (dispatch-level guards that stay in
# FlmsFactory.create itself)
# ---------------------------------------------------------------------------


class TestFlmsFactoryUnknown:
    def test_create_unknown_type_raises_value_error(self):
        with pytest.raises(ValueError, match="Unsupported"):
            FlmsFactory.create("microtubule_v2", {}, V_SIZE, occ=1.0)


class TestFlmsFactoryMissingRegistry:
    def test_rejects_missing_registry_for_mt(self, mt_params):
        with pytest.raises(ValueError, match="registry"):
            FlmsFactory.create("mt", mt_params, V_SIZE, occ=1.0)

    def test_create_actin_requires_registry(self, actin_params):
        with pytest.raises(ValueError, match="registry is required"):
            FlmsFactory.create("actin", actin_params, V_SIZE, occ=1.0)


# ---------------------------------------------------------------------------
# HxParamGenBranched
# ---------------------------------------------------------------------------


class TestHxParamGenBranched:
    def setup_method(self):
        self.gen = HxParamGenBranched()

    def test_gen_persistence_length_above_minimum(self):
        values = [self.gen.gen_persistence_length(50.0) for _ in range(500)]
        assert all(v >= 50.0 for v in values)

    def test_gen_branch_always_true_when_prob_one(self):
        results = [self.gen.gen_branch(1.0) for _ in range(100)]
        assert all(results)

    def test_gen_branch_always_false_when_prob_zero(self):
        results = [self.gen.gen_branch(0.0) for _ in range(100)]
        assert not any(results)
