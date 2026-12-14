"""Unit tests for the registry loader, ``polnet.templates.registry``."""

import copy
import math

import gemmi
import numpy as np
import pytest
import yaml

from polnet.templates.registry import (
    _DESCRIPTIVE_PROVENANCE_KEYS,
    LocalFrame,
    Registry,
    write_registry,
)

# ---------------------------------------------------------------------------
# Fixture helpers
# ---------------------------------------------------------------------------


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

    def atom(name, element, x, y, z, altloc="\0", occ=1.0):
        a = gemmi.Atom()
        a.name = name
        a.element = gemmi.Element(element)
        a.pos = gemmi.Position(x, y, z)
        a.altloc = altloc
        a.occ = occ
        a.b_iso = 20.0
        return a

    ala = gemmi.Residue()
    ala.name = "ALA"
    ala.seqid = gemmi.SeqId(1, " ")
    ala.het_flag = "A"
    ala.add_atom(atom("N", "N", 0.0, 0.0, 0.0))
    ala.add_atom(atom("CA", "C", 1.0, 0.0, 0.0))
    ala.add_atom(atom("O", "O", 2.0, 0.0, 0.0))
    ala.add_atom(atom("H", "H", 0.5, 0.5, 0.5))
    ala.add_atom(atom("CB", "C", 3.0, 0.0, 0.0, altloc="A", occ=0.5))
    ala.add_atom(atom("CB", "C", 3.1, 0.1, 0.0, altloc="B", occ=0.5))

    gdp = gemmi.Residue()
    gdp.name = "GDP"
    gdp.seqid = gemmi.SeqId(2, " ")
    gdp.het_flag = "H"
    gdp.add_atom(atom("P", "P", 10.0, 10.0, 10.0))

    hoh = gemmi.Residue()
    hoh.name = "HOH"
    hoh.seqid = gemmi.SeqId(3, " ")
    hoh.het_flag = "H"
    hoh.add_atom(atom("O", "O", 20.0, 20.0, 20.0))

    chain.add_residue(ala)
    chain.add_residue(gdp)
    chain.add_residue(hoh)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _base_doc():
    """Return a minimal, valid registry document with one entry, ``tmpl``."""
    return {
        "version": 1,
        "defaults": {
            "hydrogens": "drop",
            "hetatm": "drop",
            "altloc": "first",
            "model": 1,
        },
        "entries": {
            "tmpl": {
                "source": "template.cif",
                "kind": "rigid",
                "local_frame": {
                    "quaternion": [1.0, 0.0, 0.0, 0.0],
                    "translation_A": [0.0, 0.0, 0.0],
                },
                "provenance": {"pdb_id": "TEST"},
            }
        },
    }


def _dump(tmp_path, doc, filename="registry.yaml"):
    path = tmp_path / filename
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False)
    return path


# ---------------------------------------------------------------------------
# Valid load
# ---------------------------------------------------------------------------


class TestValidLoad:
    def test_version_and_root(self, tmp_path):
        _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        registry = Registry.load(path)
        assert registry.version == 1
        assert registry.root == tmp_path
        assert len(registry) == 1
        assert "tmpl" in registry
        assert list(registry) == ["tmpl"]

    def test_defaults_merged(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        del doc["defaults"]
        path = _dump(tmp_path, doc)
        entry = Registry.load(path)["tmpl"]
        assert entry.hydrogens == "drop"
        assert entry.hetatm == "drop"
        assert entry.altloc == "first"
        assert entry.model == 1

    def test_per_entry_hetatm_override(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["hetatm"] = "keep"
        path = _dump(tmp_path, doc)
        entry = Registry.load(path)["tmpl"]
        assert entry.hetatm == "keep"

    def test_membrane_block_parsed(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["membrane"] = {
            "normal": "+z",
            "half_thickness_A": 15.6,
            "source": "OPM",
        }
        path = _dump(tmp_path, doc)
        entry = Registry.load(path)["tmpl"]
        assert entry.membrane.normal == "+z"
        assert entry.membrane.half_thickness_A == pytest.approx(15.6)
        assert entry.membrane.source == "OPM"
        assert entry.membrane.needs_review is False

    def test_provenance_passed_through(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["provenance"] = {
            "pdb_id": "TEST",
            "note": "unit test fixture",
        }
        path = _dump(tmp_path, doc)
        entry = Registry.load(path)["tmpl"]
        assert entry.provenance == {
            "pdb_id": "TEST",
            "note": "unit test fixture",
        }

    def test_source_resolved_absolute(self, tmp_path):
        cif_path = _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        entry = Registry.load(path)["tmpl"]
        assert entry.source == cif_path.resolve()
        assert entry.source.is_absolute()

    def test_getitem_missing_code_raises_keyerror(self, tmp_path):
        _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        registry = Registry.load(path)
        with pytest.raises(KeyError, match="nope"):
            registry["nope"]

    def test_model_all_accepted(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["model"] = "all"
        path = _dump(tmp_path, doc)
        entry = Registry.load(path)["tmpl"]
        assert entry.model == "all"


# ---------------------------------------------------------------------------
# Validation failures
# ---------------------------------------------------------------------------


def _mut(**edits):
    """Build a doc mutator from a dict of dotted-path deletions/sets.

    Each edit key is either ``"del:<path>"`` to delete a key, or
    ``"<path>"`` to set it, where ``path`` is dot-separated and the
    final segment is the key to touch on the parent mapping reached
    by walking the preceding segments.
    """

    def mutate(doc):
        for key, value in edits.items():
            delete = key.startswith("del:")
            path = key[4:] if delete else key
            *parents, leaf = path.split(".")
            node = doc
            for p in parents:
                node = node[p]
            if delete:
                del node[leaf]
            else:
                node[leaf] = value
        return doc

    return mutate


TOP_LEVEL_CASES = [
    pytest.param(_mut(**{"unexpected": 1}), "registry", id="unknown_top_key"),
    pytest.param(
        _mut(**{"del:version": None}), "registry", id="version_missing"
    ),
    pytest.param(_mut(version=0), "registry", id="version_not_positive"),
    pytest.param(_mut(version="1"), "registry", id="version_not_int"),
    pytest.param(
        _mut(**{"del:entries": None}), "registry", id="entries_missing"
    ),
    pytest.param(_mut(entries=[]), "registry", id="entries_not_mapping"),
    pytest.param(
        _mut(**{"defaults.extra": 1}), "registry", id="defaults_unknown_key"
    ),
    pytest.param(
        _mut(**{"defaults.hydrogens": "keep"}),
        "registry",
        id="defaults_bad_hydrogens",
    ),
    pytest.param(
        _mut(**{"defaults.hetatm": "bogus"}),
        "registry",
        id="defaults_bad_hetatm",
    ),
    pytest.param(
        _mut(**{"defaults.altloc": "last"}),
        "registry",
        id="defaults_bad_altloc",
    ),
    pytest.param(
        _mut(**{"defaults.model": 0}), "registry", id="defaults_bad_model"
    ),
]

ENTRY_LEVEL_CASES = [
    pytest.param(
        _mut(**{"entries.tmpl.extra": 1}), "tmpl", id="entry_unknown_key"
    ),
    pytest.param(
        _mut(**{"entries.tmpl.hetatm": "bogus"}),
        "tmpl",
        id="entry_override_bad_value",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.model": 0}), "tmpl", id="entry_bad_model_zero"
    ),
    pytest.param(
        _mut(**{"entries.tmpl.model": "some"}),
        "tmpl",
        id="entry_bad_model_string",
    ),
    pytest.param(
        _mut(**{"del:entries.tmpl.source": None}), "tmpl", id="missing_source"
    ),
    pytest.param(
        _mut(**{"entries.tmpl.source": "missing.cif"}),
        "tmpl",
        id="source_not_found",
    ),
    pytest.param(
        _mut(**{"del:entries.tmpl.local_frame": None}),
        "tmpl",
        id="missing_local_frame",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.local_frame.extra": 1}),
        "tmpl",
        id="local_frame_unknown_key",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.local_frame.quaternion": [1.0, 0.0, 0.0]}),
        "tmpl",
        id="quaternion_wrong_length",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.local_frame.quaternion": [2.0, 0.0, 0.0, 0.0]}),
        "tmpl",
        id="quaternion_bad_norm",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.local_frame.translation_A": [0.0, 0.0]}),
        "tmpl",
        id="translation_wrong_length",
    ),
    pytest.param(
        _mut(**{"entries.tmpl.kind": "flexible"}), "tmpl", id="bad_kind"
    ),
    pytest.param(
        _mut(
            **{
                "entries.tmpl.membrane": {
                    "normal": "+z",
                    "half_thickness_A": 10.0,
                    "source": "OPM",
                    "extra": 1,
                }
            }
        ),
        "tmpl",
        id="membrane_unknown_key",
    ),
    pytest.param(
        _mut(
            **{
                "entries.tmpl.membrane": {
                    "normal": "-z",
                    "half_thickness_A": 10.0,
                    "source": "OPM",
                }
            }
        ),
        "tmpl",
        id="membrane_bad_normal",
    ),
    pytest.param(
        _mut(
            **{
                "entries.tmpl.membrane": {
                    "normal": "+z",
                    "half_thickness_A": 0.0,
                    "source": "OPM",
                }
            }
        ),
        "tmpl",
        id="membrane_bad_thickness",
    ),
    pytest.param(
        _mut(
            **{
                "entries.tmpl.membrane": {
                    "normal": "+z",
                    "half_thickness_A": 10.0,
                    "source": "bogus",
                }
            }
        ),
        "tmpl",
        id="membrane_bad_source",
    ),
    pytest.param(
        _mut(
            **{
                "entries.tmpl.membrane": {
                    "normal": "+z",
                    "half_thickness_A": 10.0,
                    "source": "legacy_mrc",
                }
            }
        ),
        "tmpl",
        id="membrane_legacy_mrc_source_rejected",
    ),
]


class TestValidationRaises:
    @pytest.mark.parametrize("mutate,match", TOP_LEVEL_CASES)
    def test_top_level(self, tmp_path, mutate, match):
        _write_structure(tmp_path)
        doc = mutate(_base_doc())
        path = _dump(tmp_path, doc)
        with pytest.raises(ValueError, match=match):
            Registry.load(path)

    @pytest.mark.parametrize("mutate,match", ENTRY_LEVEL_CASES)
    def test_entry_level(self, tmp_path, mutate, match):
        _write_structure(tmp_path)
        doc = mutate(_base_doc())
        path = _dump(tmp_path, doc)
        with pytest.raises(ValueError, match=match):
            Registry.load(path)


# ---------------------------------------------------------------------------
# entry_hash / entry_dict
# ---------------------------------------------------------------------------


class TestEntryHash:
    def test_is_64_hex_chars(self, tmp_path):
        _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        registry = Registry.load(path)
        digest = registry.entry_hash("tmpl")
        assert len(digest) == 64
        int(digest, 16)  # raises ValueError if not hex

    def test_identical_across_two_loads(self, tmp_path):
        _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        h1 = Registry.load(path).entry_hash("tmpl")
        h2 = Registry.load(path).entry_hash("tmpl")
        assert h1 == h2

    def test_changes_when_source_bytes_change(self, tmp_path):
        _write_structure(tmp_path)
        path = _dump(tmp_path, _base_doc())
        h1 = Registry.load(path).entry_hash("tmpl")
        with open(tmp_path / "template.cif", "a", encoding="utf-8") as fh:
            fh.write("#\n")
        h2 = Registry.load(path).entry_hash("tmpl")
        assert h1 != h2

    def test_changes_when_translation_changes(self, tmp_path):
        _write_structure(tmp_path)
        doc1 = _base_doc()
        path1 = _dump(tmp_path, doc1, filename="registry1.yaml")
        h1 = Registry.load(path1).entry_hash("tmpl")

        doc2 = _base_doc()
        doc2["entries"]["tmpl"]["local_frame"]["translation_A"] = [
            1.0,
            0.0,
            0.0,
        ]
        path2 = _dump(tmp_path, doc2, filename="registry2.yaml")
        h2 = Registry.load(path2).entry_hash("tmpl")

        assert h1 != h2


# One provenance block carrying every kind of key: the descriptive
# ones entry_hash leaves out, and functional ones it must keep.
_FULL_PROVENANCE = {
    **{key: f"old {key}" for key in sorted(_DESCRIPTIVE_PROVENANCE_KEYS)},
    "pdb_id": "TEST",
    "measurements": {"period_A": 480.0},
    "centroid_tile_A": [0.0, 0.0, 0.0],
    "period_A": 480.0,
    "chains": {"Tubulin": ["A"]},
}


def _hash_with(tmp_path, edit, filename):
    """``entry_hash`` of ``tmpl`` after ``edit(entry)`` on the full doc."""
    doc = _base_doc()
    entry = doc["entries"]["tmpl"]
    entry["provenance"] = copy.deepcopy(_FULL_PROVENANCE)
    entry["model"] = 1
    edit(entry)
    path = _dump(tmp_path, doc, filename=filename)
    return Registry.load(path).entry_hash("tmpl")


def _set(dotted, value):
    """Return an edit that sets ``entry[a][b]...`` for ``dotted = "a.b"``."""

    def edit(entry):
        *parents, leaf = dotted.split(".")
        node = entry
        for key in parents:
            node = node[key]
        node[leaf] = value

    return edit


class TestEntryHashDescriptiveKeys:
    """``entry_hash`` skips the descriptive provenance keys only."""

    def test_the_set_is_what_the_docs_list(self):
        assert _DESCRIPTIVE_PROVENANCE_KEYS == {
            "citation",
            "citation_tool",
            "doi",
            "force_field",
            "frame_note",
            "legacy_cc",
            "legacy_frame",
            "local_fit",
            "n_models",
            "note",
            "origin",
            "pdb_sha256",
            "pdb_source",
            "species",
            "tool",
        }

    @pytest.mark.parametrize("key", sorted(_DESCRIPTIVE_PROVENANCE_KEYS))
    def test_editing_a_descriptive_key_keeps_the_hash(self, tmp_path, key):
        _write_structure(tmp_path)
        before = _hash_with(tmp_path, lambda entry: None, "before.yaml")
        edited = _hash_with(
            tmp_path, _set(f"provenance.{key}", {"new": [1, 2]}), "a.yaml"
        )
        removed = _hash_with(
            tmp_path, lambda entry: entry["provenance"].pop(key), "b.yaml"
        )
        assert edited == before
        assert removed == before

    @pytest.mark.parametrize(
        "dotted, value",
        [
            ("provenance.pdb_id", "OTHER"),
            ("provenance.measurements.period_A", 481.0),
            ("provenance.centroid_tile_A", [1.0, 0.0, 0.0]),
            ("provenance.period_A", 481.0),
            ("provenance.chains.Tubulin", ["B"]),
            ("local_frame.translation_A", [1.0, 0.0, 0.0]),
            ("local_frame.quaternion", [0.0, 1.0, 0.0, 0.0]),
            ("model", 2),
            ("hetatm", "keep"),
        ],
    )
    def test_editing_a_functional_key_changes_the_hash(
        self, tmp_path, dotted, value
    ):
        _write_structure(tmp_path)
        before = _hash_with(tmp_path, lambda entry: None, "before.yaml")
        after = _hash_with(tmp_path, _set(dotted, value), "after.yaml")
        assert after != before

    def test_an_unknown_provenance_key_changes_the_hash(self, tmp_path):
        _write_structure(tmp_path)
        before = _hash_with(tmp_path, lambda entry: None, "before.yaml")
        after = _hash_with(
            tmp_path, _set("provenance.not_classified_yet", "x"), "after.yaml"
        )
        assert after != before

    def test_a_nested_key_with_a_descriptive_name_is_hashed(self, tmp_path):
        # Only top-level provenance keys are left out: ``note`` inside
        # ``measurements`` is part of a functional block.
        _write_structure(tmp_path)
        before = _hash_with(tmp_path, lambda entry: None, "before.yaml")
        after = _hash_with(
            tmp_path, _set("provenance.measurements.note", "x"), "after.yaml"
        )
        assert after != before

    def test_source_bytes_change_the_hash_whatever_the_notes(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["provenance"] = {"note": "first"}
        h1 = Registry.load(_dump(tmp_path, doc)).entry_hash("tmpl")
        with open(tmp_path / "template.cif", "a", encoding="utf-8") as fh:
            fh.write("#\n")
        doc["entries"]["tmpl"]["provenance"] = {"note": "second"}
        h2 = Registry.load(_dump(tmp_path, doc)).entry_hash("tmpl")
        assert h1 != h2

    def test_entry_dict_still_carries_the_descriptive_keys(self, tmp_path):
        _write_structure(tmp_path)
        doc = _base_doc()
        doc["entries"]["tmpl"]["provenance"] = {"note": "kept", "doi": "x"}
        registry = Registry.load(_dump(tmp_path, doc))
        registry.entry_hash("tmpl")
        assert registry.entry_dict("tmpl")["provenance"] == {
            "note": "kept",
            "doi": "x",
        }
        assert registry["tmpl"].provenance == {"note": "kept", "doi": "x"}


class TestWriteRegistry:
    def test_round_trip_reproduces_entry_dict_and_hash(self, tmp_path):
        _write_structure(tmp_path)
        original_path = _dump(tmp_path, _base_doc())
        original = Registry.load(original_path)

        written_path = tmp_path / "written.yaml"
        write_registry(
            written_path,
            version=original.version,
            defaults={
                "hydrogens": "drop",
                "hetatm": "drop",
                "altloc": "first",
                "model": 1,
            },
            entries={"tmpl": original.entry_dict("tmpl")},
        )
        reloaded = Registry.load(written_path)

        assert reloaded.entry_dict("tmpl") == original.entry_dict("tmpl")
        assert reloaded.entry_hash("tmpl") == original.entry_hash("tmpl")


# ---------------------------------------------------------------------------
# LocalFrame
# ---------------------------------------------------------------------------


class TestLocalFrame:
    def test_apply_rotation_and_translation(self):
        c = math.cos(math.pi / 4.0)
        s = math.sin(math.pi / 4.0)
        frame = LocalFrame(
            quaternion=(c, 0.0, 0.0, s), translation_A=(1.0, 2.0, 3.0)
        )
        out = frame.apply(np.array([[1.0, 0.0, 0.0]]))
        assert out[0] == pytest.approx([1.0, 3.0, 3.0], abs=1e-9)
