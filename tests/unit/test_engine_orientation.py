"""Sanity checks for the head-tail axis and the phosphorus anchor.

:mod:`polnet.sample.membranes.lipid` derives from a ``Lipid`` the two
quantities placement needs and the structure deliberately does not store.
The checks below pin the axis on the synthetic geometry -- where it is
exactly +z by construction -- together with its unit
norm and its head -> tail sign, the anchor's value and its detachment from the
frozen lipid, and the degenerate case that must raise rather than return a
meaningless direction.

**Why the axis is exact here.** The synthetic tail ends sit at
``(+/-2, 0, body_length)``, so their centroid is ``(0, 0, body_length)`` and,
with the P at the origin, the normalised difference is ``(0, 0, 1)`` up to the
floating-point noise of a single division. Hence the 1e-9 tolerance rather
than a loose one: any real deviation is a bug, not format slack.
"""

import numpy as np
import pytest

from polnet.sample.membranes.lipid import Lipid, anchor, head_tail_axis
from tests.unit.synthetic_lipid import make_synthetic_lipid

# Exact by construction (see the module docstring); this is noise headroom,
# not measurement slack.
AXIS_ATOL = 1e-9


@pytest.fixture(scope="module")
def lipid() -> Lipid:
    """Return the synthetic lipid at its default geometry."""
    return make_synthetic_lipid()


# --- the head-tail axis ---------------------------------------------------


def test_axis_of_the_synthetic_lipid_is_plus_z(lipid: Lipid) -> None:
    """The synthetic body runs along local +z, so the axis is (0, 0, 1)."""
    axis = head_tail_axis(lipid)

    assert np.allclose(axis, [0.0, 0.0, 1.0], atol=AXIS_ATOL)


def test_axis_is_a_unit_vector(lipid: Lipid) -> None:
    """Placement rotates by this vector, so its norm must be 1."""
    assert np.isclose(np.linalg.norm(head_tail_axis(lipid)), 1.0)


def test_axis_points_from_the_head_toward_the_tails(lipid: Lipid) -> None:
    """The sign is head -> tails, not the reverse.

    Checked against the centroid of *every* non-head atom, which is a
    different quantity from the tail-end centroid the axis is built on: the
    two need not be parallel in general, but they must lie on the same side
    of the P.
    """
    head = lipid.positions[lipid.head_index]
    body = np.delete(lipid.positions, lipid.head_index, axis=0)

    assert float(np.dot(head_tail_axis(lipid), body.mean(axis=0) - head)) > 0.0


def test_axis_of_a_collapsed_lipid_raises() -> None:
    """A body sitting on top of the P has no direction; it must be loud.

    Returning a zero vector, or a NaN-filled one, would propagate silently
    into placement and only surface as a mangled bilayer much later.
    """
    collapsed = Lipid(
        positions=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
        elements=("P", "C"),
        head_index=0,
    )

    with pytest.raises(ValueError, match="tail ends coincide"):
        head_tail_axis(collapsed)


def test_axis_of_a_head_only_lipid_raises() -> None:
    """A lipid with nothing but its head has no tail end to point at.

    The other degenerate branch: not a body collapsed onto the P, but no body
    at all. Without the guard this is numpy's own opaque empty-``max`` error,
    which says nothing about lipids.
    """
    head_only = Lipid(
        positions=np.array([[0.0, 0.0, 0.0]]),
        elements=("P",),
        head_index=0,
    )

    with pytest.raises(ValueError, match="no atom besides its head"):
        head_tail_axis(head_only)


# --- the anchor -----------------------------------------------------------


def test_anchor_is_the_phosphorus_position(lipid: Lipid) -> None:
    """The anchor is the P itself -- a copy, so equality is exact."""
    assert np.array_equal(anchor(lipid), lipid.positions[lipid.head_index])


def test_anchor_is_detached_from_the_lipid(lipid: Lipid) -> None:
    """The returned array is writable and shares no memory with the lipid.

    ``Lipid.positions`` is frozen read-only, so a view would hand the caller
    an array it cannot write to; and a caller translating the anchor onto a
    surface point must not be able to reach back into the template.
    """
    before = np.array(lipid.positions[lipid.head_index])
    returned = anchor(lipid)

    returned[0] += 99.0

    assert not np.shares_memory(returned, lipid.positions)
    assert np.array_equal(lipid.positions[lipid.head_index], before)
