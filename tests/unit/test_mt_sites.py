"""Unit tests for decorations/sites.py: dimer/vertex site eligibility.

Covers :func:`dimer_sites` validation, "dimer" mode (every monomer,
sorted), and "vertex" mode (eligibility: seam PF and last
dimer excluded, a hole removes its four dependent vertices, and a
ragged PF drops its own last site plus the neighbouring PF's
dependent sites).
"""

import numpy as np
import pytest

from polnet.sample.filaments.mt import dimer_sites

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _full_grid(n_pf, max_n):
    """Build ``pf_idx``, ``dim_idx``, ``site_mask`` for a dense grid."""
    pf_idx = np.repeat(np.arange(n_pf), max_n)
    dim_idx = np.tile(np.arange(max_n), n_pf)
    site_mask = np.ones((n_pf, max_n), dtype=bool)
    return pf_idx, dim_idx, site_mask


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------


class TestDimerSitesValidation:
    def test_unknown_site_raises(self):
        pf_idx, dim_idx, mask = _full_grid(3, 3)
        with pytest.raises(ValueError, match="site"):
            dimer_sites("lumen", pf_idx, dim_idx, mask)

    def test_mismatched_pf_dim_shapes_raises(self):
        mask = np.ones((3, 3), dtype=bool)
        with pytest.raises(ValueError, match="pf_idx"):
            dimer_sites("dimer", np.array([0, 1]), np.array([0, 1, 2]), mask)

    def test_non_boolean_mask_raises(self):
        pf_idx, dim_idx, mask = _full_grid(3, 3)
        with pytest.raises(ValueError, match="site_mask"):
            dimer_sites("dimer", pf_idx, dim_idx, mask.astype(int))

    def test_monomer_false_in_mask_raises(self):
        pf_idx, dim_idx, mask = _full_grid(3, 3)
        mask[1, 1] = False  # (1, 1) is still listed as a monomer below.
        with pytest.raises(ValueError, match="site_mask"):
            dimer_sites("dimer", pf_idx, dim_idx, mask)


# ---------------------------------------------------------------------------
# "dimer" mode
# ---------------------------------------------------------------------------


class TestDimerSitesDimerMode:
    def test_returns_every_monomer_sorted_by_pf_then_dim(self):
        n_pf, max_n = 3, 4
        # Scramble the monomer order to check the sort.
        pf_idx = np.array([1, 0, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2])
        dim_idx = np.array([1, 0, 0, 1, 0, 1, 2, 2, 2, 3, 3, 3])
        mask = np.ones((n_pf, max_n), dtype=bool)

        k = dimer_sites("dimer", pf_idx, dim_idx, mask)

        assert k.shape == (12,)
        got = list(zip(pf_idx[k], dim_idx[k]))
        expected = sorted(zip(pf_idx, dim_idx))
        assert got == expected

    def test_empty_input_returns_empty(self):
        mask = np.ones((2, 2), dtype=bool)
        k = dimer_sites(
            "dimer", np.array([], dtype=int), np.array([], dtype=int), mask
        )
        assert k.shape == (0,)


# ---------------------------------------------------------------------------
# "vertex" mode: full grid excludes the seam PF and each PF's last dimer
# ---------------------------------------------------------------------------


class TestDimerSitesVertexFullGrid:
    def test_full_4x5_grid_gives_4_minus_1_times_5_minus_1_sites(self):
        n_pf, max_n = 4, 5
        pf_idx, dim_idx, mask = _full_grid(n_pf, max_n)

        k = dimer_sites("vertex", pf_idx, dim_idx, mask)

        assert k.shape == ((n_pf - 1) * (max_n - 1),)
        got = set(zip(pf_idx[k].tolist(), dim_idx[k].tolist()))
        expected = {(i, j) for i in range(n_pf - 1) for j in range(max_n - 1)}
        assert got == expected


# ---------------------------------------------------------------------------
# "vertex" mode: a single hole removes exactly its four dependent vertices
# ---------------------------------------------------------------------------


class TestDimerSitesVertexHole:
    def test_hole_at_1_2_removes_only_its_four_vertices(self):
        n_pf, max_n = 4, 5
        mask = np.ones((n_pf, max_n), dtype=bool)
        mask[1, 2] = False

        # (1, 2) itself is not an emitted monomer.
        pf_all = np.repeat(np.arange(n_pf), max_n)
        dim_all = np.tile(np.arange(max_n), n_pf)
        keep = mask[pf_all, dim_all]
        pf_idx, dim_idx = pf_all[keep], dim_all[keep]

        k = dimer_sites("vertex", pf_idx, dim_idx, mask)
        got = set(zip(pf_idx[k].tolist(), dim_idx[k].tolist()))

        full_expected = {
            (i, j) for i in range(n_pf - 1) for j in range(max_n - 1)
        }
        removed = {(0, 1), (0, 2), (1, 1), (1, 2)}
        expected = full_expected - removed

        assert got == expected


# ---------------------------------------------------------------------------
# "vertex" mode: a ragged PF drops its own last site and its neighbour's
# dependent sites
# ---------------------------------------------------------------------------


class TestDimerSitesVertexRaggedPf:
    def test_ragged_pf_drops_own_and_neighbour_dependent_sites(self):
        n_pf, max_n = 4, 5
        mask = np.ones((n_pf, max_n), dtype=bool)
        # PF 2 only has sites 0, 1, 2 (3 of 5): its own ragged end.
        mask[2, 3] = False
        mask[2, 4] = False

        pf_all = np.repeat(np.arange(n_pf), max_n)
        dim_all = np.tile(np.arange(max_n), n_pf)
        keep = mask[pf_all, dim_all]
        pf_idx, dim_idx = pf_all[keep], dim_all[keep]

        k = dimer_sites("vertex", pf_idx, dim_idx, mask)
        got = set(zip(pf_idx[k].tolist(), dim_idx[k].tolist()))

        full_expected = {
            (i, j) for i in range(n_pf - 1) for j in range(max_n - 1)
        }
        # (2, 3) is not even an emitted monomer (PF 2's own ragged
        # end), so it can never be a vertex candidate. (2, 2), PF 2's
        # own last surviving site, loses its (2, 3) neighbour; PF 1's
        # sites (1, 2) and (1, 3) lose their PF 2 neighbours ((2, 3)
        # missing in both cases).
        removed = {(2, 3), (2, 2), (1, 2), (1, 3)}
        expected = full_expected - removed

        assert got == expected
