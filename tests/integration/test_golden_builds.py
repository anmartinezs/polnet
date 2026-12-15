"""Golden-output regression tests of the membrane, MT and actin builds.

Pins a seeded, single-type sample build of each kind, so that a change that
reorders the RNG draws fails loudly. Determinism-only checks (two runs inside
one process) already exist in ``test_full_pipeline.py``; this module
additionally pins the numerical output so a *shifted* draw order -- not just
non-determinism -- is caught.

The integer columns are pinned exactly and the pose columns within
``POSE_ATOL``, so the test passes on every CPU
(see the comment above ``GOLDEN``).
"""

import math
import random
from hashlib import sha256

import numpy as np
import pytest

from polnet.sample.sample import SyntheticSample
from tests.conftest import (
    ACTIN_PARAMS,
    LIPID_SPHERE_PARAMS,
    MT_PARAMS,
    OFFSET,
    TINY_SHAPE,
    V_SIZE,
    add_lipid_sphere,
)

SEED = 42


# ---------------------------------------------------------------------------
# Golden constants.
#
# These pin, for one seeded build of each kind:
#   motifs         the number of motif rows;
#   ids_sha256     a sha256 of the integer columns
#                  (label, polymer, monomer), which no rounding touches;
#   pose_checksum  one number per pose column (x, y, z, q1 to q4):
#                  the sum over the rows of cos(row number) * value,
#                  compared within POSE_ATOL;
#   voi_voxels     the VOI voxel count after the build.
# Update them only when a change intentionally alters numerical
# output. If the golden test fails otherwise, something reordered a
# random draw: find it and undo it, do not edit these constants.
# A failure prints the values it got, in the form they are pinned in;
# to regenerate, paste them after checking that two runs agree.
#
# The pose columns are not hashed by their bytes.
# numpy's linear-algebra kernels are chosen at run time from the CPU
# (OpenBLAS), and the same seeded build differs between machines
# in the last bits: up to 3.4e-13 A in a position
# and 2.7e-15 in a quaternion component,
# with every integer column and the VOI count identical
# (measured by forcing OPENBLAS_CORETYPE to Haswell, Zen and Nehalem
# on a SkylakeX host).
# The checksums move by at most 3.4e-13 between those kernels;
# a reordered draw moves them by far more than POSE_ATOL.
#
# mb/mt/actin build at TINY_SHAPE = (100, 100, 80) @ V_SIZE = 10.0 A
# (i.e. 1000 x 1000 x 800 A). See the per-kind comments below for how
# many motifs each places there.
#
# The "mb" kind is the tiny lipid sphere: its motif rows are the
# placed lipids. The lipid placement seeds itself from
# (seed, tomo_index, entity), so the random/np.random seeding below
# does not touch it. Each kind also pins voi_voxels (VOI voxel count
# after the build), since the sample stage owns the VOI carve for
# every kind (for "mb" it is the collision band).
# ---------------------------------------------------------------------------

GOLDEN = {
    # LIPID_SPHERE_PARAMS membrane at seed 42, tomo_index 1: the
    # POPC placement on a 100 A sphere, no filament stochasticity.
    # Two builds in separate interpreter processes agree.
    "mb": {
        "shape": TINY_SHAPE,
        "motifs": 3989,
        "ids_sha256": (
            "f31b0cb054ccedd35455bf6a340c6de3"
            "3f29fa94c39d871e80a4453b05f70739"
        ),
        "pose_checksum": (
            -446.27437190691745,
            2269.61370925949,
            -507.2151557069757,
            -4.493677278921552,
            14.950620820149602,
            -17.848630319805554,
            -19.848866455742808,
        ),
        "voi_voxels": 602862,
    },
    # MT_PARAMS with the synthetic MT-dimer blob (blob_footprint,
    # monkeypatching template_cache.footprint) at seed 42: places 28
    # motifs at TINY_SHAPE without enlarging. The microtubules are
    # short (4 dimers per protofilament) and come out ragged, because
    # MT_END_SPREAD and MT_HOLE_RATE take their defaults when absent.
    # The hash follows the per-MT draw stream (lattice jitter, bend,
    # plus-end shortfalls, hole mask) and the left-handed lateral
    # helix.
    "mt": {
        "shape": TINY_SHAPE,
        "motifs": 28,
        "ids_sha256": (
            "b335b48c26ce421bc6efe3e8ffbf1e39"
            "b4d849c37d1a7488cfd307e7f8f8ffa5"
        ),
        "pose_checksum": (
            -157.49766607765054,
            -270.1981602185329,
            -38.58789093337243,
            0.5884960461631548,
            0.8151894107226789,
            -1.754630137849604,
            0.7239099926103039,
        ),
        "voi_voxels": 594310,
    },
    # MT_PARAMS plus MT_DECORATIONS: both shipped species
    # ("3j8y_kinesin" on "dimer" sites, "3jar_eb3" on "vertex" sites)
    # at prob = 1.0, coverage = (1.0, 1.0), run = (5, 5), EB3 with
    # gradient_A = 2000.0, under the same blob_footprint monkeypatch
    # and seed as "mt" above (every registry code, including the two
    # decoration codes, resolves to the same synthetic MT-dimer
    # blob). This kind pins the decoration draw stream (the
    # per-species Bernoulli, the coverage and run draws, and the
    # per-PF occupancy chain) and the placement of the decorations
    # through ``decorate_polymer``. The decoration pass runs after
    # the placement loop of build_network(), so the undecorated "mt"
    # lattice draws are reproduced unchanged.
    # voi_voxels is identical to "mt": a decoration's site pose
    # coincides with its host dimer's pose, so under the shared
    # synthetic blob its density stamp is a no-op against the
    # already-carved dimer voxel under ``merge="min"``. For the same
    # reason every "3jar_eb3" candidate lands on a site already
    # occupied by a "3j8y_kinesin" decoration and is rejected by the
    # intra-host collision test, so only "3j8y_kinesin" places
    # monomers at this seed; the kind exercises the full draw stream
    # and the collision path without every species placing something.
    "mt_dec": {
        "shape": TINY_SHAPE,
        "motifs": 38,
        "ids_sha256": (
            "cad1759894c118c2e331d2eb00ccb0af"
            "d1d63855061dd886842d6bd6f0851f33"
        ),
        "pose_checksum": (
            270.04927836812055,
            346.9667164983543,
            97.65874712108472,
            1.7654537633050265,
            3.1626466915536255,
            -2.245516080752315,
            0.6961506348570705,
        ),
        "voi_voxels": 594310,
    },
    # MT_PARAMS plus MT_LUMEN: both shipped test codes ("pdb_1bxn",
    # "pdb_3gl1") at prob = 1.0, density = (30.0, 30.0) and
    # min_gap_A = 80.0, at the same seed as "mt" above.
    # Built under lumen_blob_footprint (tests/conftest.py): a code
    # starting with "pdb_" resolves to lumen_sphere_blob(), a small
    # centred Gaussian sphere (shape 20 cubed, sigma 1.5 voxels,
    # about 23 A radius at the test isosurface) small enough for the
    # radial inset to land it on the inner wall of the
    # 13-protofilament test lattice; every other code resolves to
    # mt_dimer_blob(), as in blob_footprint. With the single shared
    # blob_footprint no lumen particle fits and the kind would place
    # nothing.
    # This kind places 3 particles, one "pdb_1bxn" and two
    # "pdb_3gl1" (both codes resolve to the same sphere), so motifs =
    # 28 (the "mt" kind) + 3 = 31. voi_voxels is below that of "mt":
    # a lumen particle sits at a new position inside the lumen, and
    # its density stamp carves additional VOI voxels.
    # The hash follows the radial position of each particle, which
    # depends on MTDimer.radial_half_extent_A (the inward extent) on
    # the only approximately x-symmetric synthetic blob.
    "mt_lumen": {
        "shape": TINY_SHAPE,
        "motifs": 31,
        "ids_sha256": (
            "1190e3a346a4fafcfa22083fa021f089"
            "fd8a20ffe64267713bbd6ee8698fe4fb"
        ),
        "pose_checksum": (
            -86.72300126683729,
            -168.45614319759372,
            82.75476717344942,
            1.7069253098855608,
            0.47637678904984326,
            -2.526003321648041,
            0.7948716117937963,
        ),
        "voi_voxels": 594148,
    },
    # ACTIN_PARAMS reads ACT_MONOMER_CODE = "8f8p_monomer" and ACT_ARP_CODE
    # = "7tpt_arp23" through the template registry; the footprints are
    # rendered from atoms at FOOTPRINT_SIGMA_FACTOR = 0.60
    # (templates/cache.py). The build uses HX_MZ_LEN = 27.77 A, as
    # shipped in data/in_flms/actin.flms, and the derived axial period
    # and overlap tolerances. It pins the draw stream of the
    # worm-like-chain filaments and of the Arp2/3 branches, the
    # shortest-arc rotations of the frames, and voi_voxels, which
    # follows the density array (the carve thresholds it at 0.05).
    # The occupancy is not pinned: the build stops after the second
    # filament, which crosses HX_PMER_OCC = 0.3.
    # Re-pin only for a change that moves the draw stream on purpose,
    # after two runs at this seed agree.
    "actin": {
        "shape": TINY_SHAPE,
        "motifs": 33,
        "ids_sha256": (
            "e4fe1fbdabbdb04de59522bb781b634f"
            "ab220632d09d2a0dc4f58d634b5845ff"
        ),
        "pose_checksum": (
            333.56792255739543,
            -86.60973052101671,
            614.3842908868517,
            -0.02783455949328617,
            -0.07381204404759027,
            0.03901959212237479,
            0.24715390209634858,
        ),
        "voi_voxels": 606437,
    },
}


# ---------------------------------------------------------------------------
# Per-kind params and build helpers
# ---------------------------------------------------------------------------


def _mt_params():
    return dict(MT_PARAMS)


# Both shipped decoration species at prob = 1.0, coverage = (1.0, 1.0),
# run = (5, 5): every eligible site on every placed microtubule is a
# candidate, which exercises the full draw stream and the
# collision-screened placement pass.
MT_DECORATIONS_GOLDEN = (
    {
        "code": "3j8y_kinesin",
        "site": "dimer",
        "prob": 1.0,
        "coverage": (1.0, 1.0),
        "run": (5, 5),
    },
    {
        "code": "3jar_eb3",
        "site": "vertex",
        "prob": 1.0,
        "coverage": (1.0, 1.0),
        "run": (5, 5),
        "gradient_A": 2000.0,
    },
)


def _mt_dec_params():
    params = dict(MT_PARAMS)
    params["MT_DECORATIONS"] = MT_DECORATIONS_GOLDEN
    return params


# Both shipped test lumen codes at prob = 1.0, a high density and the
# shipped min_gap_A: every placed microtubule is a lumen candidate,
# which exercises the full draw stream and the collision-screened
# placement pass. Built under the lumen_blob_footprint fixture
# (tests/conftest.py), not blob_footprint; see the "mt_lumen" entry
# of GOLDEN.
MT_LUMEN_GOLDEN = {
    "codes": ("pdb_1bxn", "pdb_3gl1"),
    "prob": 1.0,
    "density": (30.0, 30.0),
    "min_gap_A": 80.0,
}


def _mt_lumen_params():
    params = dict(MT_PARAMS)
    params["MT_LUMEN"] = MT_LUMEN_GOLDEN
    return params


def _actin_params():
    return dict(ACTIN_PARAMS)


def _build_mb_sample(registry, seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    # the golden pins the blind draw (the comparison mode,
    # ``MB_LIPID_PACKING = off``): the packed rows depend on the
    # backend that runs, so they are checked by invariants, not by
    # bytes
    add_lipid_sphere(
        sample,
        registry,
        {**LIPID_SPHERE_PARAMS, "MB_LIPID_PACKING": "off"},
        seed=seed,
    )
    return sample


def _build_mt_sample(registry, seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(_mt_params(), registry=registry)
    return sample


def _build_mt_dec_sample(registry, seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(_mt_dec_params(), registry=registry)
    return sample


def _build_mt_lumen_sample(registry, seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(_mt_lumen_params(), registry=registry)
    return sample


def _build_actin_sample(registry, seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(_actin_params(), registry=registry)
    return sample


ID_COLUMNS = ("label", "polymer", "monomer")
POSE_COLUMNS = ("x", "y", "z", "q1", "q2", "q3", "q4")
# Absolute tolerance of a pose checksum, in the unit of its column
# (A for x, y, z; none for the quaternion components):
# six orders above the spread between CPUs, see above GOLDEN.
POSE_ATOL = 1e-6


def _ids_sha256(motifs):
    """Hash the integer columns, which are the same on every machine."""
    ids = np.stack([motifs[name] for name in ID_COLUMNS], axis=1)
    return sha256(np.ascontiguousarray(ids, dtype="<i4").tobytes()).hexdigest()


def _pose_checksum(motifs):
    """One number per pose column: the sum of ``cos(row) * value``.

    The cosine weights tie every value to its row,
    so rows that swap poses move the checksum as a changed pose does.
    ``math.fsum`` makes the sum independent of the summation order.
    """
    weights = np.cos(np.arange(1, len(motifs) + 1, dtype=np.float64))
    return tuple(math.fsum(weights * motifs[name]) for name in POSE_COLUMNS)


def _assert_golden(sample, kind):
    expected = GOLDEN[kind]
    assert len(sample.motifs) == expected["motifs"], (
        f"{kind}: motif count changed, expected {expected['motifs']}, "
        f"got {len(sample.motifs)}"
    )
    ids_hash = _ids_sha256(sample.motifs)
    assert ids_hash == expected["ids_sha256"], (
        f"{kind}: label/polymer/monomer columns changed, expected "
        f"{expected['ids_sha256']}, got {ids_hash}"
    )
    checksum = _pose_checksum(sample.motifs)
    deviation = {
        name: f"{got - want:.1e}"
        for name, got, want in zip(
            POSE_COLUMNS, checksum, expected["pose_checksum"]
        )
    }
    assert checksum == pytest.approx(
        expected["pose_checksum"], rel=0, abs=POSE_ATOL
    ), (
        f"{kind}: pose checksum changed beyond {POSE_ATOL:g}, "
        f"deviation per column {deviation}, got {checksum}"
    )
    voi_voxels = int(sample._voi.sum())
    assert voi_voxels == expected["voi_voxels"], (
        f"{kind}: VOI voxel count changed, expected "
        f"{expected['voi_voxels']}, got {voi_voxels}"
    )


# ---------------------------------------------------------------------------
# Tests -- one per kind, so a failure names the type that broke
# ---------------------------------------------------------------------------


class TestGoldenMembrane:
    def test_golden_output(self, registry):
        sample = _build_mb_sample(registry)
        _assert_golden(sample, "mb")


class TestGoldenMT:
    def test_golden_output(self, registry, blob_footprint):
        sample = _build_mt_sample(registry)
        _assert_golden(sample, "mt")


class TestGoldenMTDecorated:
    def test_mt_dec_golden(self, registry, blob_footprint):
        sample = _build_mt_dec_sample(registry)
        _assert_golden(sample, "mt_dec")

        # A decoration species' registry entry carries its own code
        # rather than the "mt_decoration" type_key (type_key is not
        # stored in the label registry -- _commit_component's "type"
        # column collapses every non-membrane, non-protein entity to
        # "filament", see sample.py), so a decoration entry is
        # identified by its code instead.
        codes = {e["code"] for e in sample.label_registry}
        assert codes & {"3j8y_kinesin", "3jar_eb3"}, (
            "expected at least one mt_decoration registry entry "
            f"(codes seen: {sorted(codes)})"
        )


class TestGoldenMTLumen:
    def test_mt_lumen_golden(self, registry, lumen_blob_footprint):
        sample = _build_mt_lumen_sample(registry)
        _assert_golden(sample, "mt_lumen")

        # Under lumen_blob_footprint (a small sphere for "pdb_*" codes)
        # this seed places 3 lumen particles: one "pdb_1bxn" and two
        # "pdb_3gl1" (see the "mt_lumen" entry of GOLDEN). The motif
        # count is therefore that of the undecorated "mt" kind plus
        # those 3 particles.
        codes = {e["code"] for e in sample.label_registry}
        assert codes & {"pdb_1bxn", "pdb_3gl1"}
        assert len(sample.motifs) == GOLDEN["mt"]["motifs"] + 3


class TestGoldenActin:
    def test_golden_output(self, registry):
        sample = _build_actin_sample(registry)
        _assert_golden(sample, "actin")
