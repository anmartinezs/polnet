"""Unit tests for SyntheticSample initialisation and core properties."""

import numpy as np
import pytest

from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    OFFSET,
    REPO_ROOT,
    TINY_SHAPE,
    V_SIZE,
    add_lipid_sphere,
)


class TestInit:
    def test_motifs_empty(self, basic_sample):
        m = basic_sample.motifs
        assert len(m) == 0
        required = {
            "label",
            "polymer",
            "monomer",
            "x",
            "y",
            "z",
            "q1",
            "q2",
            "q3",
            "q4",
        }
        assert required.issubset(set(m.dtype.names))

    def test_label_registry_empty(self, basic_sample):
        assert basic_sample.label_registry == []

    def test_entity_id_counter_starts_at_one(self, basic_sample):
        assert basic_sample._entity_id_counter == 1

    def test_v_size_property(self, basic_sample):
        assert basic_sample.v_size == V_SIZE

    def test_poly_vtp_initially_none(self, basic_sample):
        assert basic_sample.poly_vtp is None

    def test_skel_vtp_initially_none(self, basic_sample):
        assert basic_sample.skel_vtp is None

    def test_mbs_vtp_initially_none(self, basic_sample):
        assert basic_sample.mbs_vtp is None

    def test_voi_interior_is_true(self, basic_sample):
        """Voxels well inside the offset border should be True in _voi."""
        cx = TINY_SHAPE[0] // 2
        cy = TINY_SHAPE[1] // 2
        cz = TINY_SHAPE[2] // 2
        assert basic_sample._voi[cx, cy, cz] is np.bool_(True)

    def test_voi_border_is_false(self, basic_sample):
        """All offset border voxels must be False in _voi."""
        off = OFFSET
        assert not np.any(basic_sample._voi[: off[0], :, :])
        assert not np.any(basic_sample._voi[:, : off[1], :])
        assert not np.any(basic_sample._voi[:, :, : off[2]])


class TestProperties:
    def test_label_registry_returns_copy(self, basic_sample):
        reg = basic_sample.label_registry
        reg.append(
            {
                "label": 99,
                "type": "fake",
                "code": "fake",
                "kind": "rigid",
            }
        )
        assert len(basic_sample.label_registry) == 0

    def test_structure_count_missing_key_returns_zero(self, basic_sample):
        assert basic_sample.structure_count("nonexistent") == 0


# In the slow set (on-demand, no CI): the sample's bookkeeping, not the
# lipid engine, behind a lipid sphere placed on the GPU per test (~3 s
# alone, 10-14 s in a default run whose workers share the GPU).
@pytest.mark.slow
class TestReset:
    def test_reset_clears_label_registry(
        self, basic_sample, fixed_seed, registry
    ):
        add_lipid_sphere(basic_sample, registry)
        basic_sample.reset()
        assert basic_sample.label_registry == []

    def test_reset_clears_mbs_vtp(self, basic_sample, fixed_seed, registry):
        add_lipid_sphere(basic_sample, registry)
        basic_sample.reset()
        assert basic_sample.mbs_vtp is None

    def test_reset_resets_entity_counter(
        self, basic_sample, fixed_seed, registry
    ):
        add_lipid_sphere(basic_sample, registry)
        basic_sample.reset()
        assert basic_sample._entity_id_counter == 1


class TestAddMembranesBasic:
    """Minimal smoke-tests so unit/test_sample_init.py stays independent."""

    def test_missing_mb_type_raises_key_error(self, basic_sample, registry):
        with pytest.raises(KeyError):
            basic_sample.add_set_lipid_membranes(
                {},
                registry,
                data_path=REPO_ROOT / "data",
                tomo_index=1,
                seed=42,
            )

    def test_invalid_mb_type_raises_value_error(self, basic_sample, registry):
        # the lipid keys are read before the generator is created, so a
        # bare {"MB_TYPE": ...} would stop at the missing ensemble key
        params = {**LIPID_SPHERE_PARAMS, "MB_TYPE": "nonexistent"}
        with pytest.raises(ValueError, match="not registered"):
            basic_sample.add_set_lipid_membranes(
                params,
                registry,
                data_path=REPO_ROOT / "data",
                tomo_index=1,
                seed=42,
            )
