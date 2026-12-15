"""Unit tests for the shortest-arc helpers of ``polnet.utils.affine``:
``quat_two_vectors`` and the ``ortho_vector`` it falls back on."""

import numpy as np
import pytest

from polnet.utils.affine import ortho_vector, quat_to_mat, quat_two_vectors


def _unit(v):
    return np.asarray(v, dtype=np.float64) / np.linalg.norm(v)


class TestQuatTwoVectors:
    @pytest.mark.parametrize("seed", range(8))
    def test_random_pairs_map_a_onto_b(self, seed):
        rng = np.random.default_rng(seed)
        a = _unit(rng.normal(size=3))
        b = _unit(rng.normal(size=3))

        q = quat_two_vectors(a, b)

        assert np.linalg.norm(q) == pytest.approx(1.0, abs=1e-8)
        np.testing.assert_allclose(quat_to_mat(q) @ a, b, atol=1e-8)

    def test_parallel_vectors_give_identity(self):
        a = _unit(np.array([0.3, 0.5, 0.8]))

        q = quat_two_vectors(a, a)

        np.testing.assert_allclose(q, [1.0, 0.0, 0.0, 0.0], atol=1e-8)
        np.testing.assert_allclose(quat_to_mat(q) @ a, a, atol=1e-8)

    def test_antiparallel_vectors_give_a_180_degree_flip(self):
        a = _unit(np.array([0.3, 0.5, 0.8]))
        b = -a

        q = quat_two_vectors(a, b)

        assert np.linalg.norm(q) == pytest.approx(1.0, abs=1e-8)
        assert q[0] == pytest.approx(0.0, abs=1e-8)
        np.testing.assert_allclose(quat_to_mat(q) @ a, b, atol=1e-8)

    @pytest.mark.parametrize(
        "a",
        [
            (-0.2, -0.3, 0.9),
            (-1.0, -1.0, 0.0),
            (-1.0, -1.0, -1.0),
            (-1.0, 0.0, 0.0),
            (0.0, -1.0, 0.0),
            (0.0, 0.0, -1.0),
        ],
    )
    def test_antiparallel_flip_with_negative_components(self, a):
        """The fallback axis must be normal to ``a`` whatever the
        sign of its components; a choice made on the signed values
        would return x for any vector with negative x and y."""
        a = _unit(np.array(a))

        q = quat_two_vectors(a, -a)

        assert q[0] == pytest.approx(0.0, abs=1e-8)
        np.testing.assert_allclose(quat_to_mat(q) @ a, -a, atol=1e-8)


class TestOrthoVector:
    @pytest.mark.parametrize("seed", range(8))
    def test_random_vectors(self, seed):
        v = np.random.default_rng(seed).normal(size=3)

        o = ortho_vector(v)

        assert np.linalg.norm(o) > 0.5 * np.linalg.norm(v)
        assert np.dot(o, v) == pytest.approx(0.0, abs=1e-12)

    @pytest.mark.parametrize("axis", range(3))
    @pytest.mark.parametrize("sign", (1.0, -1.0))
    def test_basis_vectors_of_either_sign(self, axis, sign):
        v = np.zeros(3)
        v[axis] = sign

        o = ortho_vector(v)

        assert np.linalg.norm(o) == pytest.approx(1.0)
        assert np.dot(o, v) == pytest.approx(0.0, abs=1e-12)
