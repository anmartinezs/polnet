"""Unit tests for ``polnet.templates.align_membrane`` (synthetic only).

No network access: the OPM-facing functions (``opm_lookup``, and
``opm_frame`` on real files) are not exercised here.
"""

import gemmi
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from polnet.templates.align_membrane import (
    angle_deg,
    flip_frame_local_x,
    local_fit,
    normal_in_source,
    opm_frame,
    parse_opm_header,
)
from polnet.utils.affine import quat_to_mat

# ---------------------------------------------------------------------------
# Fixture helpers
# ---------------------------------------------------------------------------


def _atom(name, element, x, y, z):
    a = gemmi.Atom()
    a.name = name
    a.element = gemmi.Element(element)
    a.pos = gemmi.Position(float(x), float(y), float(z))
    a.altloc = "\0"
    a.occ = 1.0
    a.b_iso = 20.0
    return a


def _write_ca_structure(tmp_path, filename, chains):
    """Write a synthetic ATOM-only, one-CA-per-residue structure.

    Args:
        chains: list of ``(chain_name, resnames, xyz)`` with
            ``xyz`` an (N, 3) array.
    """
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    for chain_name, resnames, xyz in chains:
        chain = gemmi.Chain(chain_name)
        for i, (name, pos) in enumerate(zip(resnames, xyz), start=1):
            residue = gemmi.Residue()
            residue.name = name
            residue.seqid = gemmi.SeqId(i, " ")
            residue.het_flag = "A"
            residue.add_atom(_atom("CA", "C", *pos))
            chain.add_residue(residue)
        model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_slab_structure(tmp_path, filename, residues):
    """Write a synthetic ATOM-only, one-representative-atom structure.

    Args:
        residues: list of ``(resname, atom_name, xyz)``.
    """
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    for i, (name, atom_name, pos) in enumerate(residues, start=1):
        residue = gemmi.Residue()
        residue.name = name
        residue.seqid = gemmi.SeqId(i, " ")
        residue.het_flag = "A"
        residue.add_atom(_atom(atom_name, "C", *pos))
        chain.add_residue(residue)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _dum_line(z, serial=1):
    """Build one fixed-column ``HETATM ... DUM`` PDB line at height z."""
    line = list(" " * 80)
    line[0:6] = list("HETATM")
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(" N1 ")
    line[17:20] = list("DUM")
    line[21] = "A"
    line[22:26] = list(f"{serial:4d}")
    line[30:38] = list(f"{0.0:8.3f}")
    line[38:46] = list(f"{0.0:8.3f}")
    line[46:54] = list(f"{z:8.3f}")
    return "".join(line)


# ---------------------------------------------------------------------------
# opm_frame (Kabsch)
# ---------------------------------------------------------------------------


class TestOpmFrame:
    def test_recovers_transform_against_decoy_and_renamed_assembly(
        self, tmp_path
    ):
        a_local = np.array(
            [
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [0.0, 10.0, 0.0],
                [0.0, 0.0, 10.0],
                [6.0, 6.0, 6.0],
            ]
        )
        a_names = ["ALA", "GLY", "SER", "THR", "VAL"]
        b_local = np.array(
            [
                [50.0, 0.0, 0.0],
                [50.0, 10.0, 0.0],
                [50.0, 0.0, 10.0],
            ]
        )
        b_names = ["LEU", "ILE", "PHE"]

        r_true = Rotation.from_euler(
            "xyz", [20.0, 35.0, 50.0], degrees=True
        ).as_matrix()
        t_true = np.array([15.0, -8.0, 4.0])

        r_decoy = Rotation.from_euler(
            "xyz", [100.0, -40.0, 160.0], degrees=True
        ).as_matrix()
        t_decoy = np.array([500.0, 500.0, 500.0])

        source_path = _write_ca_structure(
            tmp_path,
            "source.cif",
            [("A", a_names, a_local), ("B", b_names, b_local)],
        )
        opm_path = _write_ca_structure(
            tmp_path,
            "opm.cif",
            [
                ("P", a_names, a_local @ r_true.T + t_true),
                ("Q", b_names, b_local @ r_true.T + t_true),
                ("X", a_names, a_local @ r_decoy.T + t_decoy),
            ],
        )

        R, t, rmsd, n_matched, n_ca = opm_frame(source_path, opm_path)

        np.testing.assert_allclose(R, r_true, atol=1e-6)
        np.testing.assert_allclose(t, t_true, atol=1e-6)
        assert rmsd < 1e-6
        assert n_ca == 8
        assert n_matched == 8

    def test_no_matching_chain_raises(self, tmp_path):
        source_path = _write_ca_structure(
            tmp_path,
            "source.cif",
            [("A", ["ALA", "GLY"], np.array([[0.0, 0.0, 0.0], [1, 0, 0]]))],
        )
        opm_path = _write_ca_structure(
            tmp_path,
            "opm.cif",
            [("P", ["LEU", "ILE"], np.array([[0.0, 0.0, 0.0], [1, 0, 0]]))],
        )
        with pytest.raises(ValueError):
            opm_frame(source_path, opm_path)


# ---------------------------------------------------------------------------
# local_fit
# ---------------------------------------------------------------------------


def _cylinder_residues(atom_name):
    """Build a synthetic membrane-cylinder residue list.

    Residues are scattered quasi-randomly over a cylinder surface
    (not a regular grid: a lattice ties many nearby axes at the
    same discrete score, which a real, irregularly packed surface
    would not), hydrophobic inside a 30 A band and charged outside
    it, plus a tightly packed, buried decoy cluster of hydrophobic
    residues off the true band (exercising the exposure rule).

    Args:
        atom_name: The sole representative atom every residue gets
            ("CB" or "CA"), passed straight to
            ``_write_slab_structure``.

    Returns:
        tuple: ``(n0, p0, c0, residues)``, the true axis, a point on
        it, the band-centre offset along it, and the residue list.
    """
    n0 = np.array([0.3, -0.6, 0.75])
    n0 = n0 / np.linalg.norm(n0)
    p0 = np.array([50.0, -30.0, 10.0])
    radius = 20.0
    c0 = 8.0

    # An orthonormal basis (u, v, n0) for the cylinder.
    helper = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(helper, n0)) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    u = np.cross(n0, helper)
    u = u / np.linalg.norm(u)
    v = np.cross(n0, u)

    rng = np.random.default_rng(0)
    n_residues = 300
    z_ax = rng.uniform(-40.0, 40.0, n_residues)
    phi = rng.uniform(0.0, 2 * np.pi, n_residues)
    points = (
        p0
        + radius * np.cos(phi)[:, None] * u
        + radius * np.sin(phi)[:, None] * v
        + z_ax[:, None] * n0
    )
    hydrophobic = np.abs(z_ax - c0) <= 15.0
    residues = [
        ("LEU" if hydrophobic[i] else "ASP", atom_name, points[i])
        for i in range(n_residues)
    ]

    decoy_centre = p0 + (-35.0) * n0
    for offset in rng.normal(scale=1.5, size=(25, 3)):
        residues.append(("LEU", atom_name, decoy_centre + offset))

    return n0, p0, c0, residues


class TestLocalFit:
    def _assert_recovers_axis(self, source_path, n0, p0, c0):
        normal, centre, _, quaternion, _ = local_fit(source_path)

        assert np.linalg.norm(quaternion) == pytest.approx(1.0, abs=1e-6)

        angle_to_n0 = angle_deg(normal, n0)
        same_sign = angle_to_n0 <= (180.0 - angle_to_n0)
        assert min(angle_to_n0, 180.0 - angle_to_n0) < 3.0

        expected_centre = float(n0 @ p0) + c0
        if not same_sign:
            expected_centre = -expected_centre
        assert abs(centre - expected_centre) < 2.0

    def test_recovers_axis_and_centre_of_synthetic_cylinder(self, tmp_path):
        n0, p0, c0, residues = _cylinder_residues("CB")
        # Two GLY residues exercise the CB-missing (CA fallback)
        # path within an otherwise CB-bearing structure; GLY scores
        # 0 either way.
        residues.append(("GLY", "CA", residues[0][2]))
        residues.append(("GLY", "CA", residues[1][2]))

        source_path = _write_slab_structure(tmp_path, "cylinder.cif", residues)

        self._assert_recovers_axis(source_path, n0, p0, c0)

    def test_recovers_axis_from_backbone_only_ca_atoms(self, tmp_path):
        # A backbone-only model (no CB at all, like the real
        # pdb_mb_5ide.cif that motivated this test) must still
        # recover the normal via the CB-if-present-else-CA rule.
        n0, p0, c0, residues = _cylinder_residues("CA")

        source_path = _write_slab_structure(
            tmp_path, "cylinder_ca_only.cif", residues
        )

        self._assert_recovers_axis(source_path, n0, p0, c0)

    def test_no_standard_residues_raises(self, tmp_path):
        source_path = _write_slab_structure(
            tmp_path, "empty.cif", [("HOH", "O", (0.0, 0.0, 0.0))]
        )
        with pytest.raises(ValueError):
            local_fit(source_path)


# ---------------------------------------------------------------------------
# flip_frame_local_x
# ---------------------------------------------------------------------------


class TestFlipFrameLocalX:
    def test_keeps_centroid_on_z_axis_for_a_tilted_frame(self):
        # A non-trivial fitted frame: origin at the source point that
        # maps to local (0, 0, 0), with a centroid sitting on the
        # local z axis (as any local_fit frame's does).
        quaternion = np.array([0.7, 0.5, -0.3, 0.4])
        quaternion = quaternion / np.linalg.norm(quaternion)
        translation_A = np.array([3.0, -7.0, 12.0])
        R = quat_to_mat(quaternion)
        centroid_src = -R.T @ translation_A + 5.0 * normal_in_source(R)
        centroid_local = R @ centroid_src + translation_A
        assert abs(centroid_local[0]) < 1e-8
        assert abs(centroid_local[1]) < 1e-8

        flipped_q, flipped_t = flip_frame_local_x(quaternion, translation_A)
        R_flipped = quat_to_mat(flipped_q)
        centroid_local_flipped = R_flipped @ centroid_src + flipped_t

        assert abs(centroid_local_flipped[0]) < 1e-8
        assert abs(centroid_local_flipped[1]) < 1e-8
        assert centroid_local_flipped[2] == pytest.approx(-centroid_local[2])
        np.testing.assert_allclose(
            normal_in_source(R_flipped), -normal_in_source(R), atol=1e-8
        )


# ---------------------------------------------------------------------------
# parse_opm_header
# ---------------------------------------------------------------------------


class TestParseOpmHeader:
    def test_planar_membrane_is_not_curved(self):
        text = "\n".join(
            [
                "REMARK      1/2 of bilayer thickness:   13.7",
                _dum_line(13.7, serial=1),
                _dum_line(-13.7, serial=2),
            ]
        )
        half_thickness, curved = parse_opm_header(text)
        assert half_thickness == pytest.approx(13.7)
        assert curved is False

    def test_curved_membrane_is_flagged(self):
        text = "\n".join(
            [
                "REMARK      1/2 of bilayer thickness:   13.0",
                _dum_line(3.0, serial=1),
                _dum_line(96.0, serial=2),
            ]
        )
        half_thickness, curved = parse_opm_header(text)
        assert half_thickness == pytest.approx(13.0)
        assert curved is True

    def test_missing_remark_raises(self):
        with pytest.raises(ValueError):
            parse_opm_header("HEADER  nothing useful here\n")
