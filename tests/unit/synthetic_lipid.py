"""Test helper: the synthetic P-plus-two-tails lipid.

Builds a minimal lipid geometry, a P head plus two pseudo-carbon tails, so
placement can be checked without a real PDB. Only the engine tests use it.
The P sits
at the local origin and the body runs along local +z, head to tail, so
placement can anchor the P on the surface and point +z along the normal.

The two tails are the point of the shape, not decoration. A single collinear
rod would be axisymmetric, which would make the random azimuthal rotation of
the placement a silent no-op -- unobservable, and therefore untestable. The
fork makes that rotation visible.

All lengths are in A.
"""

import numpy as np

from polnet.sample.membranes.lipid import Lipid

# Bilayer mid-plane-to-phosphorus offset of the synthetic lipid, a working
# value (the POPC offset is ``lipid.DEFAULT_OFFSET_A``). Using it as the
# body length is what closes the bilayer: with the P anchored at +/-19 A from
# the mid-plane and the tails pointing inward, the two monolayers' tail ends
# meet near the mid-plane.
DEFAULT_BODY_LENGTH_A = 19.0

# Pseudo-atoms per tail. Four puts the bead separation at 19 / 4 = 4.75 A,
# which lands near the ~4.7 A bonded separation of coarse-grained (MARTINI)
# lipid tail beads -- a sanity check on the number, not its source: the
# separation is derived from the two parameters, not imported from a model.
# It also keeps the lipid small (9 atoms) while giving the render a tail
# that resolves as a strand rather than as separated blobs.
DEFAULT_N_TAIL_ATOMS = 4

# Half the lateral separation of the two tails, so they sit 4 A apart. Real
# phospholipid sn-1/sn-2 chains run roughly 4-5 A apart in the plane of the
# membrane, so this is the right order; the exact value is arbitrary.
DEFAULT_FORK_OFFSET_A = 2.0


def make_synthetic_lipid(
    body_length: float = DEFAULT_BODY_LENGTH_A,
    n_tail_atoms: int = DEFAULT_N_TAIL_ATOMS,
    fork_offset: float = DEFAULT_FORK_OFFSET_A,
) -> Lipid:
    """Build the synthetic lipid: a P head plus two pseudo-carbon tails.

    Layout, in local coordinates: the phosphorus at the origin, and two tails
    of ``n_tail_atoms`` pseudo-carbons each branching from it, one at
    ``x = +fork_offset`` and one at ``x = -fork_offset``, both stepping along
    +z in equal increments of ``body_length / n_tail_atoms``. The last bead of
    each tail therefore lands at ``z = body_length``, so the z-extent is
    exactly ``body_length``.

    Atom order is P first, then tail A, then tail B, which makes the P
    ``head_index = 0``.

    Args:
        body_length: Total extent along +z in A, head to tail end.
        n_tail_atoms: Pseudo-carbons per tail; the lipid holds
            ``1 + 2 * n_tail_atoms`` atoms in all.
        fork_offset: Lateral offset of each tail from the +z axis in A. Half
            the separation between the two tails.

    Returns:
        The lipid, with ``head_index`` at the single phosphorus.

    Raises:
        ValueError: If ``body_length`` or ``fork_offset`` is not strictly
            positive, or if ``n_tail_atoms`` is below 1. A zero
            ``fork_offset`` is rejected because it collapses the fork onto the
            axis and restores the axisymmetry the fork exists to break.
    """
    length = float(body_length)
    if not length > 0.0:
        raise ValueError(f"body_length must be > 0, got {length}")

    n_per_tail = int(n_tail_atoms)
    if n_per_tail < 1:
        raise ValueError(f"n_tail_atoms must be >= 1, got {n_per_tail}")

    offset = float(fork_offset)
    if not offset > 0.0:
        raise ValueError(
            f"fork_offset must be > 0, got {offset}: a fork on the axis is "
            f"axisymmetric and would make the azimuthal rotation a no-op"
        )

    # Bead z-coordinates: step, 2*step, ..., body_length.
    step = length / n_per_tail
    tail_z = step * np.arange(1, n_per_tail + 1, dtype=np.float64)

    positions = np.zeros((1 + 2 * n_per_tail, 3), dtype=np.float64)
    tail_a = slice(1, 1 + n_per_tail)
    tail_b = slice(1 + n_per_tail, None)
    positions[tail_a, 0] = offset
    positions[tail_a, 2] = tail_z
    positions[tail_b, 0] = -offset
    positions[tail_b, 2] = tail_z

    elements = ("P",) + ("C",) * (2 * n_per_tail)
    return Lipid(positions=positions, elements=elements, head_index=0)
