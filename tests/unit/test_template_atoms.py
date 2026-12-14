"""Unit tests for the atom-set loader and cache (``polnet.templates``)."""

import math

import gemmi
import numpy as np
import pytest
import yaml

from polnet.templates import cache
from polnet.templates.atoms import VDW_RADIUS_A, AtomSet, load
from polnet.templates.registry import (
    DEFAULTS,
    LocalFrame,
    Registry,
    TemplateEntry,
)

# ---------------------------------------------------------------------------
# Fixture helpers
# ---------------------------------------------------------------------------


def _atom(name, element, x, y, z, altloc="\0", occ=1.0):
    a = gemmi.Atom()
    a.name = name
    a.element = gemmi.Element(element)
    a.pos = gemmi.Position(x, y, z)
    a.altloc = altloc
    a.occ = occ
    a.b_iso = 20.0
    return a


def _write_structure(tmp_path, filename="template.cif"):
    """Write a tiny synthetic mmCIF structure and return its path.

    Chain A holds: ALA 1 (het_flag "A") with N, CA, O, one hydrogen,
    and a CB present in altlocs A and B at slightly different
    positions; GDP 2 (het_flag "H") with one P atom; HOH 3 (het_flag
    "H") with one O.
    """
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")

    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId(1, " ")
    ala.het_flag = "A"
    ala.add_atom(_atom("N", "N", 0.0, 0.0, 0.0))
    ala.add_atom(_atom("CA", "C", 1.0, 0.0, 0.0))
    ala.add_atom(_atom("O", "O", 2.0, 0.0, 0.0))
    ala.add_atom(_atom("H", "H", 0.5, 0.5, 0.5))
    ala.add_atom(_atom("CB", "C", 3.0, 0.0, 0.0, altloc="A", occ=0.5))
    ala.add_atom(_atom("CB", "C", 3.1, 0.1, 0.0, altloc="B", occ=0.5))

    gdp = gemmi.Residue()
    gdp.name = "GDP"
    gdp.seqid = gemmi.SeqId(2, " ")
    gdp.het_flag = "H"
    gdp.add_atom(_atom("P", "P", 10.0, 10.0, 10.0))

    hoh = gemmi.Residue()
    hoh.name = "HOH"
    hoh.seqid = gemmi.SeqId(3, " ")
    hoh.het_flag = "H"
    hoh.add_atom(_atom("O", "O", 20.0, 20.0, 20.0))

    chain.add_residue(ala)
    chain.add_residue(gdp)
    chain.add_residue(hoh)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_bare_ala_structure(tmp_path, filename="bare_ala.cif"):
    """Write one hydrogen-free ALA: N, CA, C, O, CB."""
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId(1, " ")
    ala.het_flag = "A"
    ala.add_atom(_atom("N", "N", 0.0, 0.0, 0.0))
    ala.add_atom(_atom("CA", "C", 1.5, 0.0, 0.0))
    ala.add_atom(_atom("C", "C", 2.0, 1.4, 0.0))
    ala.add_atom(_atom("O", "O", 3.2, 1.6, 0.0))
    ala.add_atom(_atom("CB", "C", 2.0, -0.8, 1.2))
    chain.add_residue(ala)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_two_chain_structure(tmp_path, filename="two_chain.cif"):
    """Write two chains with atoms straddling z = 0.

    Chain A holds two carbons at z = -6 and z = -4 (centroid -5);
    chain B holds two carbons at z = 4 and z = 6 (centroid 5).
    """
    structure = gemmi.Structure()
    model = gemmi.Model("1")

    chain_a = gemmi.Chain("A")
    res_a = gemmi.Residue()
    res_a.name = "ALA"
    res_a.seqid = gemmi.SeqId(1, " ")
    res_a.het_flag = "A"
    res_a.add_atom(_atom("CA", "C", 0.0, 0.0, -6.0))
    res_a.add_atom(_atom("CB", "C", 0.0, 0.0, -4.0))
    chain_a.add_residue(res_a)

    chain_b = gemmi.Chain("B")
    res_b = gemmi.Residue()
    res_b.name = "ALA"
    res_b.seqid = gemmi.SeqId(1, " ")
    res_b.het_flag = "A"
    res_b.add_atom(_atom("CA", "C", 0.0, 0.0, 4.0))
    res_b.add_atom(_atom("CB", "C", 0.0, 0.0, 6.0))
    chain_b.add_residue(res_b)

    model.add_chain(chain_a)
    model.add_chain(chain_b)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_reused_seqid_structure(tmp_path, filename="reused_seqid.cif"):
    """Write two consecutive residues that share one seqid.

    Chain A holds ALA 5 (het_flag "A") with two heavy atoms directly
    followed by GLY 5 (het_flag "A") with two heavy atoms: same
    seqid, different names, reproducing a PDB-format assembly whose
    chain letters were reused across separate biological chains.
    """
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")

    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId(5, " ")
    ala.het_flag = "A"
    ala.add_atom(_atom("N", "N", 0.0, 0.0, 0.0))
    ala.add_atom(_atom("CA", "C", 1.0, 0.0, 0.0))

    gly = gemmi.Residue()
    gly.name = "GLY"
    gly.seqid = gemmi.SeqId(5, " ")
    gly.het_flag = "A"
    gly.add_atom(_atom("N", "N", 10.0, 0.0, 0.0))
    gly.add_atom(_atom("CA", "C", 11.0, 0.0, 0.0))

    chain.add_residue(ala)
    chain.add_residue(gly)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_two_model_structure(tmp_path, filename="two_model.cif"):
    """Write an mmCIF structure holding two models of a split entry.

    Model "1" holds chain A, residue ALA 1 with a N and a C atom.
    Model "2" holds chain A, residue GLY 1 with a N, a C and an O
    atom, reproducing a split-entry assembly stored across
    MODEL records.
    """
    structure = gemmi.Structure()

    model1 = gemmi.Model("1")
    chain1 = gemmi.Chain("A")
    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId(1, " ")
    ala.het_flag = "A"
    ala.add_atom(_atom("N", "N", 0.0, 0.0, 0.0))
    ala.add_atom(_atom("CA", "C", 1.0, 0.0, 0.0))
    chain1.add_residue(ala)
    model1.add_chain(chain1)

    model2 = gemmi.Model("2")
    chain2 = gemmi.Chain("A")
    gly = gemmi.Residue()
    gly.name = "GLY"
    gly.seqid = gemmi.SeqId(1, " ")
    gly.het_flag = "A"
    gly.add_atom(_atom("N", "N", 10.0, 0.0, 0.0))
    gly.add_atom(_atom("CA", "C", 11.0, 0.0, 0.0))
    gly.add_atom(_atom("O", "O", 12.0, 0.0, 0.0))
    chain2.add_residue(gly)
    model2.add_chain(chain2)

    structure.add_model(model1)
    structure.add_model(model2)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_water_only_structure(tmp_path, filename="water.cif"):
    """Write an mmCIF structure holding nothing but a water residue."""
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")

    hoh = gemmi.Residue()
    hoh.name = "HOH"
    hoh.seqid = gemmi.SeqId(1, " ")
    hoh.het_flag = "H"
    hoh.add_atom(_atom("O", "O", 0.0, 0.0, 0.0))

    chain.add_residue(hoh)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _entry(source, **overrides):
    fields = dict(
        code="tmpl",
        source=source,
        kind="rigid",
        local_frame=LocalFrame(
            quaternion=(1.0, 0.0, 0.0, 0.0),
            translation_A=(0.0, 0.0, 0.0),
        ),
        membrane=None,
        provenance={},
        hydrogens="drop",
        hetatm="drop",
        altloc="first",
        model=1,
    )
    fields.update(overrides)
    return TemplateEntry(**fields)


def _write_registry_yaml(
    tmp_path, cif_path, translation_A=(0.0, 0.0, 0.0), filename="reg.yaml"
):
    """Write a one-entry registry YAML pointing at ``cif_path``."""
    doc = {
        "version": 1,
        "defaults": dict(DEFAULTS),
        "entries": {
            "tmpl": {
                "source": cif_path.name,
                "kind": "rigid",
                "local_frame": {
                    "quaternion": [1.0, 0.0, 0.0, 0.0],
                    "translation_A": list(translation_A),
                },
                "provenance": {},
            }
        },
    }
    path = tmp_path / filename
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False)
    return path


# ---------------------------------------------------------------------------
# load()
# ---------------------------------------------------------------------------


class TestLoad:
    def test_default_keeps_four_atoms(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        atom_set = load(_entry(cif_path))
        assert atom_set.n_atoms == 4
        assert list(atom_set.z) == [7, 6, 8, 6]

    def test_hetatm_keep_adds_p_atom(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        atom_set = load(_entry(cif_path, hetatm="keep"))
        assert atom_set.n_atoms == 5
        assert list(atom_set.z) == [7, 6, 8, 6, 15]

    def test_hydrogen_in_file_is_counted_by_proximity(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        atom_set = load(_entry(cif_path, hetatm="keep"))
        assert atom_set.n_h.dtype == np.int8
        assert atom_set.n_h.shape == (5,)
        # The H is equidistant from N and CA: either one gets it.
        assert int(atom_set.n_h[:4].sum()) == 1
        assert atom_set.n_h[4] == 0  # GDP P
        assert atom_set.n_atoms_without_h_rule == 1

    def test_hydrogen_free_residue_uses_the_table(self, tmp_path):
        cif_path = _write_bare_ala_structure(tmp_path)
        atom_set = load(_entry(cif_path))
        assert list(atom_set.n_h) == [1, 1, 0, 0, 3]
        assert atom_set.n_atoms_without_h_rule == 0

    def test_n_h_defaults_to_zeros(self):
        a = AtomSet(
            xyz=np.zeros((2, 3), np.float32),
            z=np.array([6, 6], np.int8),
            vdw_volume_A3=np.ones(2, np.float32),
        )
        assert a.n_h.dtype == np.int8
        assert list(a.n_h) == [0, 0]

    def test_volumes_match_bondi_radii(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        atom_set = load(_entry(cif_path, hetatm="keep"))
        elements = ["N", "C", "O", "C", "P"]
        expected = [
            4.0 / 3.0 * math.pi * VDW_RADIUS_A[e] ** 3 for e in elements
        ]
        np.testing.assert_allclose(
            atom_set.vdw_volume_A3, expected, rtol=0, atol=1e-5
        )

    def test_non_identity_frame_moves_coordinates(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        c = math.cos(math.pi / 4.0)
        s = math.sin(math.pi / 4.0)
        frame = LocalFrame(
            quaternion=(c, 0.0, 0.0, s), translation_A=(1.0, 2.0, 3.0)
        )
        atom_set = load(_entry(cif_path, local_frame=frame))

        raw = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
            ]
        )
        expected = frame.apply(raw)
        np.testing.assert_allclose(atom_set.xyz, expected, rtol=0, atol=1e-4)

    def test_centroid_and_bounding_radius(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        atom_set = load(_entry(cif_path))

        xyz64 = atom_set.xyz.astype(np.float64)
        expected_centroid = np.mean(xyz64, axis=0)
        expected_radius = np.max(np.linalg.norm(xyz64, axis=1))

        np.testing.assert_allclose(atom_set.centroid, expected_centroid)
        assert atom_set.bounding_radius_A == pytest.approx(expected_radius)

    def test_reused_seqid_keeps_both_residues(self, tmp_path):
        cif_path = _write_reused_seqid_structure(tmp_path)
        atom_set = load(_entry(cif_path))
        assert atom_set.n_atoms == 4

    def test_model_out_of_range_raises(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        with pytest.raises(ValueError, match="tmpl"):
            load(_entry(cif_path, model=2))

    def test_water_only_structure_raises(self, tmp_path):
        cif_path = _write_water_only_structure(tmp_path)
        with pytest.raises(ValueError, match="tmpl"):
            load(_entry(cif_path))

    def test_model_all_concatenates_every_model(self, tmp_path):
        cif_path = _write_two_model_structure(tmp_path)
        atom_set = load(_entry(cif_path, model="all"))
        assert atom_set.n_atoms == 5
        assert list(atom_set.z) == [7, 6, 7, 6, 8]

    def test_model_int_loads_only_that_model(self, tmp_path):
        cif_path = _write_two_model_structure(tmp_path)
        atom_set = load(_entry(cif_path, model=2))
        assert atom_set.n_atoms == 3
        assert list(atom_set.z) == [7, 6, 8]

    def test_model_default_loads_only_first_model(self, tmp_path):
        cif_path = _write_two_model_structure(tmp_path)
        atom_set = load(_entry(cif_path, model=1))
        assert atom_set.n_atoms == 2
        assert list(atom_set.z) == [7, 6]


# ---------------------------------------------------------------------------
# chain / chain_ids
# ---------------------------------------------------------------------------


class TestChains:
    def test_load_fills_chain_and_chain_ids(self, tmp_path):
        cif_path = _write_two_chain_structure(tmp_path)
        atom_set = load(_entry(cif_path))

        assert atom_set.chain_ids == ("A", "B")
        assert list(atom_set.chain) == [0, 0, 1, 1]

    def test_hand_built_atom_set_defaults_to_empty_chain(self):
        atom_set = AtomSet(
            xyz=np.zeros((1, 3), dtype=np.float32),
            z=np.array([6], dtype=np.int8),
            vdw_volume_A3=np.array([1.0], dtype=np.float32),
        )
        assert atom_set.chain_ids == ()
        assert atom_set.chain.shape == (0,)


# ---------------------------------------------------------------------------
# cache
# ---------------------------------------------------------------------------


class TestCache:
    def test_first_call_creates_npz(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        registry_path = _write_registry_yaml(tmp_path, cif_path)
        registry = Registry.load(registry_path)

        root = cache.cache_root(registry)
        atom_set = cache.atoms(registry, "tmpl")

        npz_path = root / registry.entry_hash("tmpl") / "atoms.npz"
        assert npz_path.is_file()
        assert atom_set.n_atoms == 4

    def test_second_call_returns_equal_arrays(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        registry_path = _write_registry_yaml(tmp_path, cif_path)
        registry = Registry.load(registry_path)

        first = cache.atoms(registry, "tmpl")
        second = cache.atoms(registry, "tmpl")

        np.testing.assert_array_equal(first.xyz, second.xyz)
        np.testing.assert_array_equal(first.z, second.z)
        np.testing.assert_array_equal(
            first.vdw_volume_A3, second.vdw_volume_A3
        )
        np.testing.assert_array_equal(first.chain, second.chain)
        assert first.chain_ids == second.chain_ids

    def test_changing_translation_makes_second_directory(self, tmp_path):
        cif_path = _write_structure(tmp_path)

        registry_path_a = _write_registry_yaml(
            tmp_path,
            cif_path,
            translation_A=(0.0, 0.0, 0.0),
            filename="a.yaml",
        )
        registry_a = Registry.load(registry_path_a)
        cache.atoms(registry_a, "tmpl")

        registry_path_b = _write_registry_yaml(
            tmp_path,
            cif_path,
            translation_A=(5.0, 0.0, 0.0),
            filename="b.yaml",
        )
        registry_b = Registry.load(registry_path_b)
        cache.atoms(registry_b, "tmpl")

        root = cache.cache_root(registry_a)
        assert registry_a.entry_hash("tmpl") != registry_b.entry_hash("tmpl")
        assert len(list(root.iterdir())) == 2
