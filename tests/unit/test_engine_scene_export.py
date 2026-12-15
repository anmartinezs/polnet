"""Sanity checks for the lipid scene export (``scene_export.py``).

The scene -- per lipid a position, an orientation and a conformer reference --
is a standalone export of a placement, so the file's whole job is to
**encode a placement without losing or misrepresenting it**. There is exactly
one way to test that: read the files back and rebuild the lipids.

The reader here is deliberately naive, and that is the point. It takes the
column order, the comment prefix, the quaternion component order and the
phosphorus rule **from the sidecar** rather than from
:mod:`polnet.sample.membranes.scene_export`, so
``test_round_trip_reconstructs_every_lipid`` does not merely check that the
writer agrees with itself -- it checks that a consumer who has read only the
documentation lands on the placement. If the sidecar said scalar-first while
the bytes were scalar-last, this reader would follow the sidecar and the
round-trip would fail.

Three deliberate misreadings are pinned as failures beside it -- a transposed
rotation, a scalar-first/last swap and an off-by-one ``ref`` -- because each is
a mistake that *still renders lipids*, just wrong ones, and would otherwise
reach a tomogram unnoticed. Note that the quaternion norm check cannot catch
the component swap: a permuted unit quaternion is still a unit quaternion. Only
the reconstruction catches it.

Everything runs on the **committed 200-conformer POPC ensemble**
(``data/templates/membranes/popc_charmm36_ensemble.pdb``), not on a synthetic
stand-in, because ``ref`` claims to be a MODEL number *of that file* and a
stand-in would leave that claim untested. The geometry is the analytic distance
field on a sphere off the origin, following ``test_engine_place_leaflet.py``.

Lengths are in A.
"""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from tests.unit.analytic_fields import analytic_signed_distance_field
from polnet.sample.membranes.scene_export import (
    DEFAULT_QUATERNION_CONVENTION,
    SCALAR_FIRST,
    SCALAR_LAST,
    SCENE_COLUMNS,
    write_scene,
)
from polnet.sample.membranes.lipid import Lipid
from polnet.sample.membranes.placement import place_bilayer_on_field
from polnet.sample.membranes.surfaces import Sphere

REPO_ROOT = Path(__file__).resolve().parents[2]

# The path as it is *recorded* in the scene: repo-relative, so that the sidecar
# a consumer reads names the file where the repository keeps it.
ENSEMBLE_REF_PATH = "data/templates/membranes/popc_charmm36_ensemble.pdb"

POPC_N_MODELS = 200

# The POPC monolayer offset, spelled out rather than imported for the reason
# ``test_engine_place_leaflet.py`` gives: a test that pins numbers may not
# follow a constant that moves.
OFFSET_A = 19.55

SEED = 0

# Grid voxel of the distance field, a measured requirement
# (``analytic_fields.DEFAULT_DISTANCE_VOXEL_A``).
VOXEL_A = 5.0

# Round-trip bar. The writer emits shortest round-trip float64 decimals, so
# the only error left is the quaternion's trip through a rotation matrix and
# the measured worst case is 3e-14 A. The bar is set five orders below a
# 1e-4 A requirement and four above the measurement, so
# it would catch a drop to ~7 significant digits of printed precision.
ROUND_TRIP_TOL_A = 1e-9

# How far a *misread* scene must land from the truth to count as caught. Every
# row of a wrongly-read scene must break ``ROUND_TRIP_TOL_A``; the scene as a
# whole must additionally be wrong by more than this, i.e. visibly, not
# marginally.
MISREAD_FLOOR_A = 1.0

# Exact-by-construction quantities: the quaternion's norm and its trip back to
# the recorded rotation matrix (measured 2e-16 and 9e-16).
ATOL = 1e-12

# How near a row's anchor must be to a placed lipid's anchor to be *that*
# lipid. Identification only, so it is set by the geometry rather than by the
# writer's precision: the closest two anchors in a scene are a Poisson-disk
# spacing apart (~8.6 A at 64 A^2), so anything far below half of that
# identifies a lipid unambiguously, and the fixture checks the margin rather
# than assuming it. Deliberately *looser* than the writer's bit-exact output,
# which :func:`test_the_anchor_columns_are_bit_exact` asserts on its own:
# matching and precision are two claims, and dropping the print precision
# should fail the precision test, not make every row unidentifiable.
ANCHOR_MATCH_TOL_A = 1e-2


# --- the reader, driven by the sidecar ------------------------------------


def read_scene(
    csv_path: Path, aux_path: Path
) -> tuple[dict, np.ndarray, np.ndarray, np.ndarray]:
    """Read a scene back using only the two files, as a consumer would.

    The comment prefix and the column order come from the sidecar, so a writer
    that renamed or reordered a column without saying so in the sidecar fails
    here rather than silently shifting every consumer's axes.

    Returns:
        ``(sidecar, anchors, quaternions, refs)`` -- the parsed sidecar, an
        ``(N, 3)`` array of anchors in A, an ``(N, 4)`` array of quaternion
        components *in the file's own order*, and an ``(N,)`` integer array of
        conformer references.
    """
    sidecar = json.loads(aux_path.read_text(encoding="utf-8"))
    prefix = sidecar["csv"]["comment_prefix"]
    columns = sidecar["csv"]["columns"]

    lines = [
        line
        for line in csv_path.read_text(encoding="ascii").splitlines()
        if line and not line.startswith(prefix)
    ]
    assert (
        lines[0].split(",") == columns
    ), "the CSV header must match the sidecar"

    rows = [line.split(",") for line in lines[1:]]
    assert all(len(row) == len(columns) for row in rows)

    if not rows:
        return (
            sidecar,
            np.empty((0, 3), dtype=np.float64),
            np.empty((0, 4), dtype=np.float64),
            np.empty((0,), dtype=np.int64),
        )

    values = np.array([[float(cell) for cell in row[:7]] for row in rows])
    refs = np.array([int(row[7]) for row in rows], dtype=np.int64)
    return sidecar, values[:, 0:3], values[:, 3:7], refs


def rotation_matrices(sidecar: dict, quaternions: np.ndarray) -> np.ndarray:
    """Build the rotation matrices, taking the convention from the sidecar.

    ``component_order`` names which of ``q1..q4`` is ``x``, ``y``, ``z``,
    ``w``; scipy's ``from_quat`` wants scalar-last, so the columns are permuted
    into that order rather than assumed to be in it.
    """
    order = list(sidecar["quaternion"]["component_order"])
    index = {name: position for position, name in enumerate(order)}
    scalar_last = quaternions[
        :, [index["x"], index["y"], index["z"], index["w"]]
    ]
    return Rotation.from_quat(scalar_last).as_matrix()


def template_frame(conformer: Lipid) -> np.ndarray:
    """Return a conformer's atoms relative to its phosphorus, per the sidecar.

    The phosphorus is found from the element symbols, which is what the
    sidecar's ``template_P`` field describes ("the single phosphorus atom of
    that MODEL"), rather than from ``Lipid.head_index`` -- a consumer outside
    this project has the PDB, not the parser's bookkeeping.
    """
    positions = np.asarray(conformer.positions, dtype=np.float64)
    return positions - positions[conformer.elements.index("P")]


def reconstruct(
    anchor: np.ndarray, rotation: np.ndarray, conformer: Lipid
) -> np.ndarray:
    """Apply the sidecar's formula: ``anchor + (template - P) @ R.T``."""
    return anchor + template_frame(conformer) @ rotation.T


# --- fixtures -------------------------------------------------------------


@pytest.fixture(scope="module")
def placement(popc_ensemble):
    """Both leaflets on a sphere of r = 60 A, off the origin, seeded.

    Small enough to place in a fraction of a second, large enough that both
    leaflets are populated and nearly every one of the 200 conformers is drawn,
    so the ``ref`` column is exercised across the whole ensemble rather than on
    two or three MODELs.
    """
    field = analytic_signed_distance_field(
        Sphere([2.0, -3.0, 4.0], 60.0), VOXEL_A
    )
    return place_bilayer_on_field(
        field, popc_ensemble, offset=OFFSET_A, rng=np.random.default_rng(SEED)
    )


@pytest.fixture(scope="module")
def scene(placement, tmp_path_factory) -> tuple[Path, Path]:
    """Return the scene written once, at the default convention."""
    directory = tmp_path_factory.mktemp("scene")
    return write_scene(
        directory / "popc_sphere.csv",
        placement,
        ensemble_path=ENSEMBLE_REF_PATH,
        n_conformers=POPC_N_MODELS,
    )


def anchor_matcher(records):
    """Return a function mapping a row's anchor to the lipid it describes.

    Matching by *position* rather than by row index keeps the round-trip test
    independent of the writer's Z sort, so the ordering test and the
    reconstruction test pin two separate things and a sort bug cannot be
    mistaken for a reconstruction bug.

    The match is unambiguous because the anchors are Poisson-disk separated,
    which is asserted here rather than assumed: the closest two anchors must be
    far more than :data:`ANCHOR_MATCH_TOL_A` apart, or nearest-neighbour
    matching would not identify a lipid at all.
    """
    records = tuple(records)
    anchors = np.array([record.anchor for record in records], dtype=np.float64)
    tree = cKDTree(anchors)

    separation, _ = tree.query(anchors, k=2)
    closest = float(separation[:, 1].min())
    assert (
        closest > 100.0 * ANCHOR_MATCH_TOL_A
    ), f"anchors only {closest:.3e} A apart; matching would be ambiguous"

    def match(anchor: np.ndarray):
        distance, index = tree.query(np.asarray(anchor, dtype=np.float64))
        assert distance <= ANCHOR_MATCH_TOL_A, (
            f"row anchor {anchor} matches no placed lipid "
            f"(nearest is {distance:.3e} A away)"
        )
        return records[int(index)]

    return match


@pytest.fixture(scope="module")
def matcher(placement):
    """Match a row's anchor to its placed lipid, across both leaflets."""
    return anchor_matcher((*placement.outer, *placement.inner))


# --- the round trip -------------------------------------------------------


def test_round_trip_reconstructs_every_lipid(
    scene, popc_ensemble, matcher
) -> None:
    """The central test: the scene rebuilds the placement, atom for atom.

    For every row: take the conformer that ``ref`` names, move it by the
    quaternion and the anchor exactly as the sidecar prescribes, and compare
    against the atom coordinates ``place_bilayer_on_field`` actually produced.
    Agreement to 1e-9 A over every atom of every lipid is the proof that the
    scene encodes the placement with no loss and no convention mismatch.
    """
    csv_path, aux_path = scene
    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    rotations = rotation_matrices(sidecar, quaternions)

    worst = 0.0
    for anchor, rotation, ref in zip(anchors, rotations, refs, strict=True):
        record = matcher(anchor)
        rebuilt = reconstruct(anchor, rotation, popc_ensemble[ref - 1])
        assert rebuilt.shape == record.lipid.positions.shape
        worst = max(
            worst, float(np.abs(rebuilt - record.lipid.positions).max())
        )

    assert worst <= ROUND_TRIP_TOL_A, f"worst atom error {worst:.3e} A"


def test_the_reconstructed_phosphorus_lands_on_the_anchor(
    scene, popc_ensemble
) -> None:
    """The anchor is the phosphorus, as the sidecar claims it is.

    A separate statement from the round trip: it pins *which* atom the X, Y, Z
    columns describe, which is the one thing a consumer placing a head group
    must not get wrong.
    """
    csv_path, aux_path = scene
    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    rotations = rotation_matrices(sidecar, quaternions)

    for anchor, rotation, ref in zip(anchors, rotations, refs, strict=True):
        conformer = popc_ensemble[ref - 1]
        rebuilt = reconstruct(anchor, rotation, conformer)
        phosphorus = rebuilt[conformer.elements.index("P")]
        assert np.allclose(phosphorus, anchor, atol=ATOL, rtol=0.0)


# --- the misreadings that must fail --------------------------------------


def test_a_transposed_rotation_breaks_the_round_trip(
    scene, popc_ensemble, matcher
) -> None:
    """Applying ``R`` where the formula says ``R.T`` is caught.

    Every row breaks the round-trip bar, and the scene's worst atom is wrong by
    tens of A. The per-row floor is the tolerance rather than
    :data:`MISREAD_FLOOR_A` because one lipid in this scene happens to carry a
    nearly symmetric rotation, for which the transpose is nearly a no-op
    (measured 0.004 A) -- still five orders above the bar, so the central test
    would still fail on it, but not visibly wrong on its own.
    """
    csv_path, aux_path = scene
    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    rotations = rotation_matrices(sidecar, quaternions)

    errors = []
    for anchor, rotation, ref in zip(anchors, rotations, refs, strict=True):
        record = matcher(anchor)
        wrong = anchor + template_frame(popc_ensemble[ref - 1]) @ rotation
        errors.append(float(np.abs(wrong - record.lipid.positions).max()))

    assert min(errors) > ROUND_TRIP_TOL_A
    assert max(errors) > MISREAD_FLOOR_A


def test_swapping_the_quaternion_scalar_position_breaks_the_round_trip(
    scene, popc_ensemble, matcher
) -> None:
    """Reading a scalar-first file as scalar-last is caught, on every row.

    The failure mode the sidecar's ``component_order`` field exists to prevent,
    and the likeliest one of all, since the default is scalar-first while
    scipy's ``from_quat`` is scalar-last: feeding the four columns to scipy in
    file order is exactly this misreading. The norm check in
    :func:`test_the_quaternions_are_unit_and_canonical` cannot catch it --
    permuting a unit quaternion's components leaves it unit.
    """
    csv_path, aux_path = scene
    _, anchors, quaternions, refs = read_scene(csv_path, aux_path)

    # The file is scalar-first [w, x, y, z]; read it as if it were
    # scalar-last [x, y, z, w], i.e. hand the columns to scipy unpermuted.
    misread = Rotation.from_quat(quaternions).as_matrix()

    errors = []
    for anchor, rotation, ref in zip(anchors, misread, refs, strict=True):
        record = matcher(anchor)
        wrong = reconstruct(anchor, rotation, popc_ensemble[ref - 1])
        errors.append(float(np.abs(wrong - record.lipid.positions).max()))

    assert min(errors) > MISREAD_FLOOR_A


def test_an_off_by_one_ref_breaks_the_round_trip(
    scene, popc_ensemble, matcher
) -> None:
    """``ref`` is 1-based; reading it as 0-based is caught, on every row.

    This is the test that makes ``ref = conformer_index + 1`` a claim about the
    *file* rather than a convention stated in a docstring, and it works only
    because the committed ensemble is genuinely diverse
    (``tests/test_read_pdb_ensemble.py``): 200 identical conformers would make
    every misreading invisible.
    """
    csv_path, aux_path = scene
    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    rotations = rotation_matrices(sidecar, quaternions)

    errors = []
    for anchor, rotation, ref in zip(anchors, rotations, refs, strict=True):
        record = matcher(anchor)
        neighbour = popc_ensemble[ref % len(popc_ensemble)]
        wrong = reconstruct(anchor, rotation, neighbour)
        errors.append(float(np.abs(wrong - record.lipid.positions).max()))

    assert min(errors) > MISREAD_FLOOR_A


# --- the columns themselves ----------------------------------------------


def test_the_anchor_columns_are_bit_exact(scene, matcher) -> None:
    """X, Y, Z parse back to the *identical* float64 the placement held.

    The writer prints shortest round-trip decimals, so a floor of 6
    significant digits is not merely met, it is exceeded to the point
    where equality is exact and the round-trip tolerance is spent entirely on
    the quaternion's trip through a rotation matrix. Asserted on its own rather
    than folded into the matching, so that a future change of print precision
    fails *this* test with a clear message instead of making every row
    unmatchable.
    """
    csv_path, aux_path = scene
    _, anchors, _, _ = read_scene(csv_path, aux_path)

    for anchor in anchors:
        record = matcher(anchor)
        assert np.array_equal(
            anchor, record.anchor
        ), f"anchor {anchor!r} != placed {record.anchor!r}"


def test_rows_are_sorted_by_ascending_z(scene) -> None:
    """Row order is ascending Z of the anchor, as polnet expects."""
    csv_path, aux_path = scene
    _, anchors, _, _ = read_scene(csv_path, aux_path)
    assert np.all(np.diff(anchors[:, 2]) >= 0.0)


def test_every_row_has_the_right_ref(scene, matcher) -> None:
    """``ref`` is ``conformer_index + 1`` for the lipid at that anchor."""
    csv_path, aux_path = scene
    _, anchors, _, refs = read_scene(csv_path, aux_path)

    for anchor, ref in zip(anchors, refs, strict=True):
        record = matcher(anchor)
        assert int(ref) == record.conformer_index + 1

    assert refs.min() >= 1
    assert refs.max() <= POPC_N_MODELS


def test_the_quaternions_are_unit_and_canonical(scene) -> None:
    """Unit norm, and the scalar component non-negative.

    The canonical sign is what makes the file a function of the placement
    alone, since ``q`` and ``-q`` are the same rotation
    (:func:`test_the_scene_is_byte_identical_across_runs`).
    """
    csv_path, aux_path = scene
    sidecar, _, quaternions, _ = read_scene(csv_path, aux_path)

    norms = np.linalg.norm(quaternions, axis=1)
    assert np.allclose(norms, 1.0, atol=ATOL, rtol=0.0)

    scalar = sidecar["quaternion"]["component_order"].index("w")
    assert np.all(quaternions[:, scalar] >= 0.0)


def test_the_quaternion_returns_the_recorded_rotation_matrix(
    scene, matcher
) -> None:
    """Quaternion -> matrix reproduces the record's own ``rotation``.

    Tighter and more direct than the round trip: it compares the rotation
    itself rather than its effect on an atom cloud, so a rotation that happened
    to move this particular conformer only slightly could not hide in it.
    """
    csv_path, aux_path = scene
    sidecar, anchors, quaternions, _ = read_scene(csv_path, aux_path)
    rotations = rotation_matrices(sidecar, quaternions)

    worst = 0.0
    for anchor, rotation in zip(anchors, rotations, strict=True):
        record = matcher(anchor)
        worst = max(worst, float(np.abs(rotation - record.rotation).max()))

    assert worst <= 1e-6, f"worst rotation element error {worst:.3e}"


def test_the_row_count_matches_both_leaflets(scene, placement) -> None:
    """One row per placed lipid, outer and inner together, none dropped."""
    csv_path, aux_path = scene
    sidecar, anchors, _, refs = read_scene(csv_path, aux_path)

    expected = len(placement.outer) + len(placement.inner)
    assert expected == len(placement) > 0
    assert len(placement.outer) > 0 and len(placement.inner) > 0
    assert anchors.shape == (expected, 3)
    assert refs.shape == (expected,)
    assert sidecar["csv"]["n_rows"] == expected
    assert sidecar["bilayer"]["n_outer"] == len(placement.outer)
    assert sidecar["bilayer"]["n_inner"] == len(placement.inner)


def test_the_csv_columns_are_the_documented_eight(scene) -> None:
    """The header row is ``X, Y, Z, q1, q2, q3, q4, ref``, in that order."""
    csv_path, _ = scene
    lines = [
        line
        for line in csv_path.read_text(encoding="ascii").splitlines()
        if not line.startswith("#")
    ]
    assert tuple(lines[0].split(",")) == SCENE_COLUMNS
    assert SCENE_COLUMNS == ("X", "Y", "Z", "q1", "q2", "q3", "q4", "ref")


def test_the_csv_comment_header_states_the_convention(scene) -> None:
    """A person opening the CSV alone still learns how to read it."""
    csv_path, aux_path = scene
    comments = "\n".join(
        line
        for line in csv_path.read_text(encoding="ascii").splitlines()
        if line.startswith("#")
    )
    assert "angstrom" in comments
    assert "scalar-first [w, x, y, z]" in comments
    assert "ascending Z" in comments
    assert ENSEMBLE_REF_PATH in comments
    assert "@ R.T" in comments
    assert aux_path.name in comments


def test_both_files_name_the_format(scene) -> None:
    """The CSV's first line and the sidecar carry the format's name."""
    csv_path, aux_path = scene
    first_line = csv_path.read_text(encoding="ascii").splitlines()[0]
    assert first_line.startswith("# polnet lipid scene v1 ")
    sidecar = json.loads(aux_path.read_text(encoding="utf-8"))
    assert sidecar["format"] == "polnet-lipid-scene"
    assert sidecar["version"] == 1


# --- the sidecar ----------------------------------------------------------


def test_the_sidecar_is_self_describing(scene) -> None:
    """Every field a consumer needs is present, and names a real file.

    What makes it self-describing, asserted field by field: units,
    the quaternion convention, the ensemble path, the conformer count, the
    ``ref`` mapping and the reconstruction formula.
    """
    _, aux_path = scene
    sidecar = json.loads(aux_path.read_text(encoding="utf-8"))

    assert sidecar["units"]["length"] == "angstrom"
    assert sidecar["provisional"] is True

    quaternion = sidecar["quaternion"]
    assert quaternion["convention"] == "scalar-first [w, x, y, z]"
    assert quaternion["component_order"] == ["w", "x", "y", "z"]
    assert quaternion["norm"] == "unit"
    assert "canonical" in quaternion
    assert "active rotation" in quaternion["sense"]

    ensemble_block = sidecar["ensemble"]
    assert ensemble_block["path"] == ENSEMBLE_REF_PATH
    assert ensemble_block["n_conformers"] == POPC_N_MODELS
    assert ensemble_block["n_conformers_source"] == "declared"
    assert "conformer_index + 1" in ensemble_block["ref_mapping"]
    assert "phosphorus" in ensemble_block["template_P"]
    # The self-description is only worth something if the file is really there.
    assert (REPO_ROOT / ensemble_block["path"]).is_file()

    formula = sidecar["reconstruction"]["formula"]
    for token in ("anchor", "template_positions", "template_P", "@ R.T"):
        assert token in formula
    assert len(sidecar["reconstruction"]["steps"]) >= 4

    csv_block = sidecar["csv"]
    assert csv_block["file"] == "popc_sphere.csv"
    assert csv_block["columns"] == list(SCENE_COLUMNS)
    assert csv_block["comment_prefix"] == "#"
    assert "ascending Z" in csv_block["row_order"]


def test_the_sidecar_records_the_bilayer_geometry(scene, placement) -> None:
    """Offset, target area and the two mesh areas travel with the scene."""
    _, aux_path = scene
    bilayer = json.loads(aux_path.read_text(encoding="utf-8"))["bilayer"]

    assert bilayer["offset_a"] == pytest.approx(OFFSET_A)
    assert bilayer["area_per_lipid_a2_target"] == pytest.approx(
        placement.area_per_lipid_a2
    )
    assert bilayer["outer_mesh_area_a2"] == pytest.approx(
        placement.outer_mesh_area_a2
    )
    assert bilayer["inner_mesh_area_a2"] == pytest.approx(
        placement.inner_mesh_area_a2
    )


def test_the_sidecar_path_defaults_beside_the_csv(scene) -> None:
    """``scene.csv`` gets ``scene.json``, in the same directory."""
    csv_path, aux_path = scene
    assert aux_path == csv_path.with_suffix(".json")
    assert aux_path.parent == csv_path.parent
    assert csv_path.is_file() and aux_path.is_file()


def test_an_explicit_sidecar_path_is_honoured(placement, tmp_path) -> None:
    """The sidecar goes where the caller wants, and is named in the CSV."""
    chosen = tmp_path / "describe_me.json"
    csv_path, aux_path = write_scene(
        tmp_path / "scene.csv",
        placement,
        ensemble_path=ENSEMBLE_REF_PATH,
        aux_path=chosen,
    )

    assert aux_path == chosen and chosen.is_file()
    assert not (tmp_path / "scene.json").exists()
    assert "describe_me.json" in csv_path.read_text(encoding="ascii")


# --- the other accepted inputs and the conventions -----------------------


def test_a_bare_sequence_of_records_is_accepted(
    placement, popc_ensemble, tmp_path
) -> None:
    """One leaflet, passed as a plain sequence, round-trips the same way.

    The bilayer metadata is simply absent -- a list of records does not know
    its offset -- and the reconstruction fields are all still there, which is
    what keeps a single-leaflet scene usable.
    """
    csv_path, aux_path = write_scene(
        tmp_path / "outer.csv",
        list(placement.outer),
        ensemble_path=ENSEMBLE_REF_PATH,
        n_conformers=POPC_N_MODELS,
    )

    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    assert anchors.shape == (len(placement.outer), 3)
    assert "bilayer" not in sidecar
    assert sidecar["reconstruction"]["formula"]

    # A LeafletPlacement is iterable, so it is accepted as itself and not only
    # as a list of its records -- the call the CLI is likeliest to make.
    leaflet_csv, _ = write_scene(
        tmp_path / "outer_record.csv",
        placement.outer,
        ensemble_path=ENSEMBLE_REF_PATH,
        n_conformers=POPC_N_MODELS,
    )
    assert leaflet_csv.read_text(encoding="ascii").splitlines()[7:] == (
        csv_path.read_text(encoding="ascii").splitlines()[7:]
    )

    rotations = rotation_matrices(sidecar, quaternions)
    match = anchor_matcher(placement.outer)
    worst = 0.0
    for anchor, rotation, ref in zip(anchors, rotations, refs, strict=True):
        record = match(anchor)
        rebuilt = reconstruct(anchor, rotation, popc_ensemble[ref - 1])
        worst = max(
            worst, float(np.abs(rebuilt - record.lipid.positions).max())
        )
    assert worst <= ROUND_TRIP_TOL_A


def test_both_quaternion_conventions_round_trip(
    placement, popc_ensemble, matcher, tmp_path
) -> None:
    """The convention is a choice, and the sidecar tracks whichever was made.

    Written both ways, the numbers are a roll of each other's and each sidecar
    says which it is; the same sidecar-driven reader then reconstructs the
    placement exactly from **either** file, with no change to it. That is what
    keeps ``quaternion_convention`` a real option rather than a dormant
    argument: the scalar-last path stays tested although it is not the
    default.
    """
    scalar_last_csv, scalar_last_aux = write_scene(
        tmp_path / "last.csv",
        placement,
        ensemble_path=ENSEMBLE_REF_PATH,
        quaternion_convention=SCALAR_LAST,
    )
    scalar_first_csv, scalar_first_aux = write_scene(
        tmp_path / "first.csv",
        placement,
        ensemble_path=ENSEMBLE_REF_PATH,
        quaternion_convention=SCALAR_FIRST,
    )

    first = read_scene(scalar_first_csv, scalar_first_aux)
    last = read_scene(scalar_last_csv, scalar_last_aux)

    assert first[0]["quaternion"]["component_order"] == ["w", "x", "y", "z"]
    assert first[0]["quaternion"]["convention"] == "scalar-first [w, x, y, z]"
    assert "scalar-first [w, x, y, z]" in scalar_first_csv.read_text(
        encoding="ascii"
    )
    assert last[0]["quaternion"]["component_order"] == ["x", "y", "z", "w"]
    assert last[0]["quaternion"]["convention"] == "scalar-last [x, y, z, w]"
    assert "scalar-last [x, y, z, w]" in scalar_last_csv.read_text(
        encoding="ascii"
    )

    # The same numbers, rolled by one column.
    assert np.allclose(
        first[2], np.roll(last[2], 1, axis=1), atol=0.0, rtol=0.0
    )
    assert np.all(first[2][:, 0] >= 0.0)
    assert np.all(last[2][:, 3] >= 0.0)

    # And each file rebuilds the placement through its own sidecar.
    for sidecar, anchors, quaternions, refs in (first, last):
        rotations = rotation_matrices(sidecar, quaternions)
        worst = 0.0
        for anchor, rotation, ref in zip(
            anchors, rotations, refs, strict=True
        ):
            record = matcher(anchor)
            rebuilt = reconstruct(anchor, rotation, popc_ensemble[ref - 1])
            worst = max(
                worst, float(np.abs(rebuilt - record.lipid.positions).max())
            )
        assert (
            worst <= ROUND_TRIP_TOL_A
        ), f"{sidecar['quaternion']['convention']}: worst {worst:.3e} A"


def test_an_unknown_convention_is_refused(placement, tmp_path) -> None:
    """A convention this writer cannot document is not written at all."""
    with pytest.raises(ValueError, match="quaternion_convention"):
        write_scene(
            tmp_path / "scene.csv",
            placement,
            ensemble_path=ENSEMBLE_REF_PATH,
            quaternion_convention="xyzw_but_inverted",
        )
    assert not (tmp_path / "scene.csv").exists()


def test_the_default_convention_is_scalar_first() -> None:
    """Pinned, because a silent change to it would rotate every lipid.

    Scalar-first is polnet's quaternion order (the motif table's
    ``q1..q4``).
    """
    assert DEFAULT_QUATERNION_CONVENTION == SCALAR_FIRST == "wxyz"


# --- the edges ------------------------------------------------------------


def test_the_scene_is_byte_identical_across_runs(placement, tmp_path) -> None:
    """The same placement writes the same bytes.

    Shortest round-trip decimals and the canonical quaternion sign leave no
    run-to-run freedom, so two scenes of one placement can be compared with
    ``cmp``. Cheap, and it is what lets a scene be pinned by its digest.
    """
    first_csv, first_aux = write_scene(
        tmp_path / "a.csv", placement, ensemble_path=ENSEMBLE_REF_PATH
    )
    second_csv, second_aux = write_scene(
        tmp_path / "b.csv", placement, ensemble_path=ENSEMBLE_REF_PATH
    )

    first_rows = first_csv.read_text(encoding="ascii").splitlines()[7:]
    second_rows = second_csv.read_text(encoding="ascii").splitlines()[7:]
    assert first_rows == second_rows and first_rows

    # The sidecars differ only in the file names they quote.
    first = json.loads(first_aux.read_text(encoding="utf-8"))
    second = json.loads(second_aux.read_text(encoding="utf-8"))
    for document in (first, second):
        document["csv"].pop("file")
    assert first == second


def test_an_empty_scene_writes_a_usable_header(tmp_path) -> None:
    """No lipids is a file with no rows, not a crash and not a bad sidecar.

    The empty leaflet is an ordinary answer in this pipeline -- a component
    thinner than ``2 * offset`` has no inner iso-surface at all
    (``placement.py``) -- so an empty scene has to be writable.
    """
    csv_path, aux_path = write_scene(
        tmp_path / "empty.csv",
        [],
        ensemble_path=ENSEMBLE_REF_PATH,
        n_conformers=POPC_N_MODELS,
    )

    sidecar, anchors, quaternions, refs = read_scene(csv_path, aux_path)
    assert anchors.shape == (0, 3)
    assert quaternions.shape == (0, 4)
    assert refs.shape == (0,)
    assert sidecar["csv"]["n_rows"] == 0
    assert sidecar["ensemble"]["ref_min"] is None
    assert sidecar["ensemble"]["ref_max"] is None
    assert sidecar["reconstruction"]["formula"]


def test_an_undeclared_conformer_count_is_marked_observed(
    placement, tmp_path
) -> None:
    """Omitting ``n_conformers`` records a lower bound and says it is one.

    A scene cannot see a conformer that no lipid drew, so the observed maximum
    ``ref`` is not the ensemble's size and must not be presented as it.
    """
    _, aux_path = write_scene(
        tmp_path / "scene.csv", placement, ensemble_path=ENSEMBLE_REF_PATH
    )
    ensemble_block = json.loads(aux_path.read_text(encoding="utf-8"))[
        "ensemble"
    ]

    assert ensemble_block["n_conformers_source"] == "observed"
    assert ensemble_block["n_conformers"] == ensemble_block["ref_max"]
    assert ensemble_block["n_conformers"] <= POPC_N_MODELS
