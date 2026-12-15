"""``PmGen`` takes ``mmer_center`` as a tuple, a list or an array.

The centre becomes the origin of the collision surface
(``poly_translate(surf, -center)``). The annotation of the argument is
a tuple, and a ``.pms`` file read by ``PmFile`` gives ``MMER_CENTER``
as a tuple; both used to stop on the negation of a tuple. Only the
Python API reaches this: ``polnet`` places membrane proteins on lipid
membranes, where ``MMER_CENTER`` is refused by name.
"""

import numpy as np
import pytest

from polnet.sample.pms.pm import PmGen

CENTER = (6.5, 7.5, 8.5)


def _gen(mmer_center):
    """Return a ``PmGen`` of an 8-voxel cube in a 16-voxel box."""
    model = np.zeros((16, 16, 16), dtype=np.float32)
    model[4:12, 4:12, 4:12] = 1.0
    return PmGen(
        v_size=10.0,
        surf_dec=0.9,
        mmer_id="cube",
        model=model,
        mmer_iso=0.5,
        pmer_l=1.2,
        pmer_l_max=3000.0,
        pmer_occ_rg=(0.1, 0.2),
        mmer_center=mmer_center,
    )


@pytest.mark.parametrize(
    "center",
    [CENTER, list(CENTER), np.asarray(CENTER), np.asarray(CENTER, "f4")],
    ids=["tuple", "list", "float64 array", "float32 array"],
)
def test_mmer_center_of_any_sequence_gives_the_same_surface(center):
    """A tuple or a list gives the surface a float array gives."""
    reference = _gen(np.asarray(CENTER, dtype=float))
    gen = _gen(center)
    assert gen.surf.GetNumberOfPoints() == reference.surf.GetNumberOfPoints()
    assert gen.surf.GetBounds() == reference.surf.GetBounds()


def test_mmer_center_moves_the_origin_of_the_surface():
    """The surface is translated by minus the centre."""
    centred = np.asarray(_gen(None).surf.GetBounds())
    shifted = np.asarray(_gen(CENTER).surf.GetBounds())
    # None is the centre of the cube, (7.5, 7.5, 7.5): the surface about
    # CENTER sits further along x and nearer along z by one voxel
    expected = np.repeat(7.5 - np.asarray(CENTER), 2)
    np.testing.assert_allclose(shifted - centred, expected, atol=1e-6)


def test_the_given_array_is_not_modified():
    """The centre is read, not written."""
    center = np.asarray(CENTER)
    _gen(center)
    np.testing.assert_array_equal(center, np.asarray(CENTER))
