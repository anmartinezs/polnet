"""Unit tests for decorations/spec.py: DecorationSpec and LumenSpec.

Covers validation and coercion of both frozen records.
"""

import pytest

from polnet.sample.filaments.mt import DecorationSpec, LumenSpec

# ---------------------------------------------------------------------------
# DecorationSpec: valid construction and coercion
# ---------------------------------------------------------------------------


class TestDecorationSpecValid:
    def test_default_gradient_is_inf(self):
        spec = DecorationSpec(
            code="3j8y_kinesin",
            site="dimer",
            prob=0.4,
            coverage=(0.0, 0.8),
            run=(2, 20),
        )
        assert spec.gradient_A == float("inf")

    def test_coverage_and_run_are_coerced_to_float_tuples(self):
        spec = DecorationSpec(
            code="3jar_eb3",
            site="vertex",
            prob=0.3,
            coverage=(0, 1),
            run=(2, 10),
            gradient_A=2000.0,
        )
        assert spec.coverage == (0.0, 1.0)
        assert spec.run == (2.0, 10.0)
        assert all(isinstance(v, float) for v in spec.coverage)
        assert all(isinstance(v, float) for v in spec.run)

    def test_equal_lo_hi_is_valid(self):
        spec = DecorationSpec(
            code="c",
            site="dimer",
            prob=0.0,
            coverage=(0.5, 0.5),
            run=(3, 3),
        )
        assert spec.coverage == (0.5, 0.5)
        assert spec.run == (3.0, 3.0)


# ---------------------------------------------------------------------------
# DecorationSpec: validation
# ---------------------------------------------------------------------------


class TestDecorationSpecValidation:
    def test_empty_code_raises(self):
        with pytest.raises(ValueError, match="code"):
            DecorationSpec(
                code="", site="dimer", prob=0.5, coverage=(0, 1), run=(1, 2)
            )

    def test_bad_site_raises(self):
        with pytest.raises(ValueError, match="site"):
            DecorationSpec(
                code="c",
                site="lumen",
                prob=0.5,
                coverage=(0, 1),
                run=(1, 2),
            )

    def test_prob_out_of_range_raises(self):
        with pytest.raises(ValueError, match="prob"):
            DecorationSpec(
                code="c", site="dimer", prob=1.5, coverage=(0, 1), run=(1, 2)
            )

    def test_coverage_lo_greater_than_hi_raises(self):
        with pytest.raises(ValueError, match="coverage"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0.8, 0.2),
                run=(1, 2),
            )

    def test_coverage_out_of_unit_interval_raises(self):
        with pytest.raises(ValueError, match="coverage"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0.0, 1.5),
                run=(1, 2),
            )

    def test_coverage_wrong_length_raises(self):
        with pytest.raises(ValueError, match="coverage"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0.0, 0.5, 1.0),
                run=(1, 2),
            )

    def test_run_below_one_raises(self):
        with pytest.raises(ValueError, match="run"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0, 1),
                run=(0.5, 2),
            )

    def test_run_lo_greater_than_hi_raises(self):
        with pytest.raises(ValueError, match="run"):
            DecorationSpec(
                code="c", site="dimer", prob=0.5, coverage=(0, 1), run=(5, 2)
            )

    def test_gradient_zero_raises(self):
        with pytest.raises(ValueError, match="gradient_A"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0, 1),
                run=(1, 2),
                gradient_A=0.0,
            )

    def test_gradient_negative_raises(self):
        with pytest.raises(ValueError, match="gradient_A"):
            DecorationSpec(
                code="c",
                site="dimer",
                prob=0.5,
                coverage=(0, 1),
                run=(1, 2),
                gradient_A=-100.0,
            )

    def test_gradient_inf_is_valid(self):
        spec = DecorationSpec(
            code="c",
            site="dimer",
            prob=0.5,
            coverage=(0, 1),
            run=(1, 2),
            gradient_A=float("inf"),
        )
        assert spec.gradient_A == float("inf")


# ---------------------------------------------------------------------------
# LumenSpec: valid construction
# ---------------------------------------------------------------------------


class TestLumenSpecValid:
    def test_typical_construction(self):
        spec = LumenSpec(
            codes=("pdb_1bxn", "pdb_3gl1", "pdb_2cg9"),
            prob=0.5,
            density=(0.5, 4.0),
            min_gap_A=80.0,
        )
        assert spec.codes == ("pdb_1bxn", "pdb_3gl1", "pdb_2cg9")
        assert spec.min_gap_A == 80.0

    def test_equal_lo_hi_density_is_valid(self):
        spec = LumenSpec(
            codes=("a",), prob=1.0, density=(1.0, 1.0), min_gap_A=0.0
        )
        assert spec.density == (1.0, 1.0)


# ---------------------------------------------------------------------------
# LumenSpec: validation
# ---------------------------------------------------------------------------


class TestLumenSpecValidation:
    def test_empty_codes_raises(self):
        with pytest.raises(ValueError, match="codes"):
            LumenSpec(codes=(), prob=0.5, density=(0, 1), min_gap_A=0.0)

    def test_empty_code_entry_raises(self):
        with pytest.raises(ValueError, match="codes"):
            LumenSpec(codes=("a", ""), prob=0.5, density=(0, 1), min_gap_A=0.0)

    def test_prob_out_of_range_raises(self):
        with pytest.raises(ValueError, match="prob"):
            LumenSpec(codes=("a",), prob=-0.1, density=(0, 1), min_gap_A=0.0)

    def test_density_lo_greater_than_hi_raises(self):
        with pytest.raises(ValueError, match="density"):
            LumenSpec(
                codes=("a",), prob=0.5, density=(2.0, 1.0), min_gap_A=0.0
            )

    def test_density_negative_lo_raises(self):
        with pytest.raises(ValueError, match="density"):
            LumenSpec(
                codes=("a",), prob=0.5, density=(-1.0, 1.0), min_gap_A=0.0
            )

    def test_negative_min_gap_raises(self):
        with pytest.raises(ValueError, match="min_gap_A"):
            LumenSpec(codes=("a",), prob=0.5, density=(0, 1), min_gap_A=-1.0)
