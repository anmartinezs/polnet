"""Integration tests pinning the shipped template registry and data.

These tests read the real, checked-in ``data/templates/registry.yaml``
and its mmCIF sources (no synthetic fixtures) and check the registry
shape and hashing, atom-count baselines, the MT/actin/
Arp2/3 local-frame conventions, the membrane entries,
the re-centring of the plain protein entries at the origin, and the
atoms disk cache.
"""

import hashlib
import re
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from polnet.templates import load_atoms
from polnet.templates.cache import atoms as cached_atoms

DATA_ROOT = Path(__file__).parents[2] / "data"

_HEX_CHARS = frozenset("0123456789abcdef")

# The shipped registry: 54 protein/filament templates plus one rigid
# template per conformer of the POPC ensemble, ``popc_c001..popc_c200``.
N_PROTEIN_ENTRIES = 54
LIPID_PREFIX = "popc_c"
N_LIPID_ENTRIES = 200


def _is_lipid(code: str) -> bool:
    return code.startswith(LIPID_PREFIX)


def test_registry_loads_254_entries_with_sources_and_hashes(registry):
    """Registry.load succeeds; 54 protein/filament + 200 lipid entries;
    sources exist; hashes ok.

    Every entry, including the 200 ``popc_c*`` lipid conformers, ships
    its cif.
    """
    protein_codes = [c for c in registry if not _is_lipid(c)]
    lipid_codes = [c for c in registry if _is_lipid(c)]
    assert len(protein_codes) == N_PROTEIN_ENTRIES, (
        f"Registry.load: expected {N_PROTEIN_ENTRIES} protein/filament "
        f"entries, got {len(protein_codes)}"
    )
    assert len(lipid_codes) == N_LIPID_ENTRIES, (
        f"Registry.load: expected {N_LIPID_ENTRIES} lipid conformer "
        f"entries, got {len(lipid_codes)}"
    )
    hashes = []
    for code in registry:
        entry = registry[code]
        assert entry.source.is_file(), (
            f"Registry entry {code!r}: source file does not exist: "
            f"{entry.source}"
        )
        entry_hash = registry.entry_hash(code)
        assert len(entry_hash) == 64 and set(entry_hash) <= _HEX_CHARS, (
            f"Registry.entry_hash({code!r}): expected 64 hex chars, "
            f"got {entry_hash!r}"
        )
        hashes.append(entry_hash)
    assert len(set(hashes)) == len(registry), (
        f"Registry.entry_hash: expected {len(registry)} distinct hashes, "
        f"got {len(set(hashes))}"
    )


def test_registry_codes_cover_the_configs(registry):
    """Registry codes == union of config MMER_ID values plus units.

    Regex-extracts every ``MMER_ID = <code>`` value from
    ``data/in_*/*.pns`` and ``data/in_*/*.pms``, and checks the
    registry covers exactly that set plus the six filament-unit and
    MT-decoration codes that are not read from ``MMER_ID``
    (``6dpv_dimer``, ``6dpv_dimer_tails``, ``8f8p_monomer``,
    ``7tpt_arp23``, ``3j8y_kinesin``, ``3jar_eb3``); ``.flms`` files
    (the MT ``MT_DIMER_CODE`` and ``MT_DECORATIONS`` keys) are not
    scanned by this glob. Four more codes are in no ``.pns`` file: the
    solid complexes ``pdb_1dgf``, ``pdb_1ohh``, ``pdb_5uqc`` and
    ``pdb_7jws``, which ``mt.flms`` and ``mt_short.flms`` name in
    ``MT_LUMEN``.
    """
    config_codes = set()
    for pattern in ("in_*/*.pns", "in_*/*.pms"):
        for config_file in DATA_ROOT.glob(pattern):
            text = config_file.read_text(encoding="utf-8")
            for match in re.finditer(r"MMER_ID\s*=\s*(\S+)", text):
                config_codes.add(match.group(1).strip())
    # Lipid membranes (.mbs, MB_TYPE = lipid_sphere) reference one
    # template per conformer, MB_LIPID_CODE + 001..MB_LIPID_N_CONFORMERS.
    for config_file in DATA_ROOT.glob("in_mbs/*.mbs"):
        text = config_file.read_text(encoding="utf-8")
        prefix = re.search(r"MB_LIPID_CODE\s*=\s*(\S+)", text)
        count = re.search(r"MB_LIPID_N_CONFORMERS\s*=\s*(\d+)", text)
        if prefix and count:
            config_codes |= {
                f"{prefix.group(1)}{k:03d}"
                for k in range(1, int(count.group(1)) + 1)
            }

    expected = config_codes | {
        "6dpv_dimer",
        "6dpv_dimer_tails",
        "8f8p_monomer",
        "7tpt_arp23",
        "3j8y_kinesin",
        "3jar_eb3",
        "pdb_1dgf",
        "pdb_1ohh",
        "pdb_5uqc",
        "pdb_7jws",
    }
    registry_codes = set(registry)
    assert registry_codes == expected, (
        "registry.yaml codes do not match the configs' MMER_ID codes: "
        f"only in registry: {sorted(registry_codes - expected)}; "
        f"only in configs: {sorted(expected - registry_codes)}"
    )


def test_atom_counts_of_reference_entries(registry):
    """Atom counts of ten reference entries, including the two split ones.

    ``pdb_5uqc`` and ``pdb_7jws`` are the biological assembly of their
    entry (4 chains), not its asymmetric unit (2 chains and 1).
    """
    expected_counts = {
        "pdb_4v4r": 142701,
        "pdb_1bxn": 18104,
        "6dpv_dimer": 6690,
        "6dpv_dimer_tails": 6944,
        "pdb_2uv8": 171624,
        "pdb_4v7r": 150960,
        "pdb_1dgf": 16008,
        "pdb_1ohh": 22699,
        "pdb_5uqc": 14812,
        "pdb_7jws": 15256,
    }
    for code, expected in expected_counts.items():
        atom_set = load_atoms(registry[code])
        assert atom_set.n_atoms == expected, (
            f"load_atoms({code!r}).n_atoms: expected {expected}, got "
            f"{atom_set.n_atoms}"
        )

    for code in ("pdb_2uv8", "pdb_4v7r"):
        assert registry[code].model == "all", (
            f"registry[{code!r}].model: expected 'all' (split entry), "
            f"got {registry[code].model!r}"
        )
    for code in registry:
        if code in ("pdb_2uv8", "pdb_4v7r"):
            continue
        if _is_lipid(code):
            # One entry per MODEL of the ensemble: model == conformer.
            expected_model = int(code[len(LIPID_PREFIX) :])
            assert registry[code].model == expected_model, (
                f"registry[{code!r}].model: expected {expected_model}, "
                f"got {registry[code].model!r}"
            )
            continue
        assert registry[code].model == 1, (
            f"registry[{code!r}].model: expected 1, got "
            f"{registry[code].model!r}"
        )


def test_actin_subunit_origin_on_the_helical_axis(registry):
    """8f8p_monomer's Z-weighted centroid: ~15.8 A radial, ~0 A axial.

    Pins the "origin on the axis" invariant of the actin subunit on
    the atoms themselves.
    """
    atom_set = load_atoms(registry["8f8p_monomer"])
    xyz = atom_set.xyz.astype(np.float64)
    z = atom_set.z.astype(np.float64)
    weighted_centroid = (xyz * z[:, None]).sum(axis=0) / z.sum()
    radial = float(np.hypot(weighted_centroid[0], weighted_centroid[1]))
    axial = float(abs(weighted_centroid[2]))
    assert abs(radial - 15.8) < 0.3, (
        "8f8p_monomer Z-weighted centroid radial distance: expected "
        f"15.8 A +/- 0.3 A, got {radial} A"
    )
    assert axial < 0.1, (
        f"8f8p_monomer Z-weighted centroid axial offset: expected "
        f"< 0.1 A, got {axial} A"
    )


def test_6dpv_dimer_frame(registry):
    """6dpv_dimer's frame: origin, alpha-to-beta +z, dimer spacing.

    Reads the checked-in cif directly (not through the registry's
    identity ``local_frame``, which is a no-op here) to check the
    per-chain heavy-atom centroids from which the frame is derived,
    then checks the atoms as loaded
    through the registry for the collision bounding radius.
    """
    structure = gemmi.read_structure(str(registry["6dpv_dimer"].source))
    model = structure[0]
    centroids = {}
    all_xyz = []
    for chain in model:
        xyz = np.array(
            [
                (atom.pos.x, atom.pos.y, atom.pos.z)
                for residue in chain
                for atom in residue
            ]
        )
        centroids[chain.name] = xyz.mean(axis=0)
        all_xyz.append(xyz)
    all_xyz = np.concatenate(all_xyz)

    overall_norm = float(np.linalg.norm(all_xyz.mean(axis=0)))
    assert overall_norm < 0.1, (
        "6dpv_dimer overall heavy-atom centroid distance from origin: "
        f"expected < 0.1 A, got {overall_norm} A"
    )

    z_dir = centroids["B"] - centroids["A"]
    z_dir /= np.linalg.norm(z_dir)
    cos_2deg = np.cos(np.radians(2.0))
    assert z_dir[2] > cos_2deg, (
        "6dpv_dimer unit(B - A) z-component: expected > "
        f"cos(2 deg) = {cos_2deg:.5f}, got {z_dir[2]}"
    )

    dimer_dist = float(np.linalg.norm(centroids["B"] - centroids["A"]))
    assert 40.0 < dimer_dist < 41.0, (
        "6dpv_dimer alpha-beta centroid distance: expected in "
        f"(40, 41) A, got {dimer_dist} A"
    )

    atom_set = load_atoms(registry["6dpv_dimer"])
    assert 40.0 < atom_set.bounding_radius_A < 55.0, (
        "6dpv_dimer bounding_radius_A: expected in (40, 55) A, got "
        f"{atom_set.bounding_radius_A} A"
    )


def test_6dpv_dimer_tails(registry):
    """6dpv_dimer_tails: provenance, unchanged modelled atoms, tail
    residues, the clash floor, atom count and the frame.

    ``6dpv_dimer_tails`` is ``6dpv_dimer`` plus one grown
    conformer of the disordered C-terminal tails; this pins its
    residue ranges, provenance and frame, and a 2.9 A clash floor on
    the shipped cif.
    """
    parent_entry = registry["6dpv_dimer"]
    tails_entry = registry["6dpv_dimer_tails"]

    # (a) provenance: parent code and the parent file's sha256.
    provenance = tails_entry.provenance
    assert provenance["parent"] == "6dpv_dimer", (
        "6dpv_dimer_tails provenance['parent']: expected "
        f"'6dpv_dimer', got {provenance['parent']!r}"
    )
    expected_sha256 = hashlib.sha256(parent_entry.source.read_bytes())
    expected_sha256 = expected_sha256.hexdigest()
    assert provenance["parent_sha256"] == expected_sha256, (
        "6dpv_dimer_tails provenance['parent_sha256']: expected "
        f"{expected_sha256}, got {provenance['parent_sha256']!r}"
    )

    parent_model = gemmi.read_structure(str(parent_entry.source))[0]
    tails_model = gemmi.read_structure(str(tails_entry.source))[0]

    # (b) the modelled atoms are unchanged: per chain, the tails
    # file's atoms up to the parent's last modelled residue
    # (label_seq 437 for A, 426 for B) match the parent's atoms
    # exactly, in file order. (The chains' tails are interleaved in
    # the tails file -- chain A's tail precedes chain B's first
    # atom -- so a single flat "first 6690 atoms" comparison across
    # both chains does not hold; this per-chain form checks the same
    # thing, order preserved, independently of the tails.)
    anchor_label_seq = {"A": 437, "B": 426}
    total_modelled = 0
    max_diff = 0.0
    for chain_name, anchor in anchor_label_seq.items():
        parent_xyz = np.array(
            [
                (atom.pos.x, atom.pos.y, atom.pos.z)
                for residue in parent_model[chain_name]
                for atom in residue
            ]
        )
        tails_xyz = np.array(
            [
                (atom.pos.x, atom.pos.y, atom.pos.z)
                for residue in tails_model[chain_name]
                if residue.label_seq <= anchor
                for atom in residue
            ]
        )
        assert len(parent_xyz) == len(tails_xyz), (
            f"6dpv_dimer_tails chain {chain_name!r}: modelled atom "
            f"count {len(tails_xyz)} != parent's {len(parent_xyz)}"
        )
        max_diff = max(max_diff, float(np.abs(parent_xyz - tails_xyz).max()))
        total_modelled += len(parent_xyz)
    assert total_modelled == 6690, (
        "6dpv_dimer_tails modelled atom count across both chains: "
        f"expected 6690, got {total_modelled}"
    )
    assert max_diff < 1e-3, (
        "6dpv_dimer_tails modelled atoms vs 6dpv_dimer: max abs "
        f"coordinate difference expected < 1e-3 A, got {max_diff} A"
    )

    # (c) tail residues: exact label_seq ranges and sequences, and
    # no residue beyond them.
    expected_tails = {
        "A": (438, 451, "DSVEGEGEEEGEEY"),
        "B": (427, 445, "DATADEQGEFEEEGEEDEA"),
    }
    for chain_name, (lo, hi, sequence) in expected_tails.items():
        chain = tails_model[chain_name]
        label_seqs = [residue.label_seq for residue in chain]
        assert max(label_seqs) == hi, (
            f"6dpv_dimer_tails chain {chain_name!r}: expected no "
            f"residue beyond label_seq {hi}, got max {max(label_seqs)}"
        )
        tail_residues = [r for r in chain if lo <= r.label_seq <= hi]
        assert [r.label_seq for r in tail_residues] == list(
            range(lo, hi + 1)
        ), (
            f"6dpv_dimer_tails chain {chain_name!r}: tail label_seq "
            f"range expected {lo}..{hi}, got "
            f"{[r.label_seq for r in tail_residues]}"
        )
        one_letter = "".join(
            gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
            for r in tail_residues
        )
        assert one_letter == sequence, (
            f"6dpv_dimer_tails chain {chain_name!r} tail sequence: "
            f"expected {sequence!r}, got {one_letter!r}"
        )

    # (d) clash floor: every tail heavy atom is >= 2.9 A from
    # the parent's modelled atoms, excluding its own chain's anchor
    # residue (bonded to the tail's first atom).
    environment = np.array(
        [
            (atom.pos.x, atom.pos.y, atom.pos.z)
            for chain in parent_model
            for residue in chain
            if residue.label_seq != anchor_label_seq[chain.name]
            for atom in residue
        ]
    )
    tree = cKDTree(environment)
    tail_atoms = np.array(
        [
            (atom.pos.x, atom.pos.y, atom.pos.z)
            for chain in tails_model
            for residue in chain
            if expected_tails[chain.name][0]
            <= residue.label_seq
            <= expected_tails[chain.name][1]
            for atom in residue
        ]
    )
    distances, _ = tree.query(tail_atoms)
    assert distances.min() >= 2.9 - 1e-6, (
        "6dpv_dimer_tails: expected every tail atom >= 2.9 A from "
        f"the modelled environment, got min {distances.min()} A"
    )

    # (e) atom count and bounding radius grow past the parent's.
    parent_atoms = load_atoms(parent_entry)
    tails_atoms = load_atoms(tails_entry)
    assert tails_atoms.n_atoms == 6944, (
        "load_atoms('6dpv_dimer_tails').n_atoms: expected 6944, got "
        f"{tails_atoms.n_atoms}"
    )
    assert (
        parent_atoms.bounding_radius_A < tails_atoms.bounding_radius_A < 70.0
    ), (
        "6dpv_dimer_tails bounding_radius_A: expected in "
        f"({parent_atoms.bounding_radius_A}, 70) A, got "
        f"{tails_atoms.bounding_radius_A} A"
    )

    # (f) both entries keep the identity local_frame, so
    # 'aligned_to: 6dpv_dimer' still applies.
    for entry in (parent_entry, tails_entry):
        assert entry.local_frame.quaternion == (1.0, 0.0, 0.0, 0.0), (
            f"registry[{entry.code!r}].local_frame.quaternion: "
            f"expected identity, got {entry.local_frame.quaternion}"
        )
        assert entry.local_frame.translation_A == (0.0, 0.0, 0.0), (
            f"registry[{entry.code!r}].local_frame.translation_A: "
            f"expected zero, got {entry.local_frame.translation_A}"
        )


def test_3j8y_kinesin_alignment(registry):
    """3j8y_kinesin: atom count, dimer-frame centroid, fit quality.

    Pins the MAP alignment of the kinesin motor domain, aligned onto the
    ``6dpv_dimer`` frame through its host tubulin dimer's Calpha
    atoms.
    """
    entry = registry["3j8y_kinesin"]
    atom_set = load_atoms(entry)
    assert atom_set.n_atoms == 2582, (
        "3j8y_kinesin load_atoms n_atoms: expected 2582, got "
        f"{atom_set.n_atoms}"
    )

    centroid = atom_set.xyz.astype(np.float64).mean(axis=0)
    expected = np.array([37.0, -15.7, 9.8])
    dist = float(np.linalg.norm(centroid - expected))
    assert dist < 1.0, (
        "3j8y_kinesin heavy-atom centroid: expected within 1.0 A of "
        f"{expected.tolist()}, got {centroid.tolist()} ({dist:.2f} A)"
    )

    provenance = entry.provenance
    assert provenance["rmsd_A"] < 1.5, (
        "3j8y_kinesin provenance['rmsd_A']: expected < 1.5, got "
        f"{provenance['rmsd_A']}"
    )
    assert provenance["aligned_to"] == "6dpv_dimer", (
        "3j8y_kinesin provenance['aligned_to']: expected "
        f"'6dpv_dimer', got {provenance['aligned_to']!r}"
    )
    assert provenance["site"] == "dimer", (
        "3j8y_kinesin provenance['site']: expected 'dimer', got "
        f"{provenance['site']!r}"
    )


def test_3jar_eb3_alignment(registry):
    """3jar_eb3: atom count, dimer-frame centroid, fit quality.

    Pins the MAP alignment of the EB3 CH domain, aligned onto the
    ``6dpv_dimer`` frame through the (alpha J, beta F) dimer's
    Calpha atoms.
    """
    entry = registry["3jar_eb3"]
    atom_set = load_atoms(entry)
    assert atom_set.n_atoms == 1079, (
        "3jar_eb3 load_atoms n_atoms: expected 1079, got "
        f"{atom_set.n_atoms}"
    )

    centroid = atom_set.xyz.astype(np.float64).mean(axis=0)
    expected = np.array([17.8, 34.8, 38.0])
    dist = float(np.linalg.norm(centroid - expected))
    assert dist < 1.0, (
        "3jar_eb3 heavy-atom centroid: expected within 1.0 A of "
        f"{expected.tolist()}, got {centroid.tolist()} ({dist:.2f} A)"
    )

    provenance = entry.provenance
    assert provenance["rmsd_A"] < 0.5, (
        "3jar_eb3 provenance['rmsd_A']: expected < 0.5, got "
        f"{provenance['rmsd_A']}"
    )
    assert provenance["aligned_to"] == "6dpv_dimer", (
        "3jar_eb3 provenance['aligned_to']: expected '6dpv_dimer', "
        f"got {provenance['aligned_to']!r}"
    )
    assert provenance["site"] == "vertex", (
        "3jar_eb3 provenance['site']: expected 'vertex', got "
        f"{provenance['site']!r}"
    )


def test_arp23_centroid_near_origin(registry):
    """7tpt_arp23's Z-weighted centroid sits within 0.5 A of origin."""
    atom_set = load_atoms(registry["7tpt_arp23"])
    xyz = atom_set.xyz.astype(np.float64)
    z = atom_set.z.astype(np.float64)
    weighted_centroid = (xyz * z[:, None]).sum(axis=0) / z.sum()
    norm = float(np.linalg.norm(weighted_centroid))
    assert norm < 0.5, (
        "7tpt_arp23 Z-weighted centroid distance from origin: "
        f"expected < 0.5 A, got {norm} A"
    )


def test_membrane_entries(registry):
    """Exactly the 18 membrane-protein codes carry a membrane block;
    check its normal, source split, thickness and review flags.

    The registry key is not a reliable membrane marker:
    eight of these codes are ``pdb_mb_<id>``, but ten are plain
    ``pdb_<id>`` (``pdb_6rd4`` and the nine synaptic-vesicle
    entries). Only the ``membrane`` block marks a membrane protein.
    """
    expected_codes = {
        "pdb_mb_4pe5",
        "pdb_mb_5gjv",
        "pdb_mb_5ide",
        "pdb_mb_5kxi",
        "pdb_mb_5tj6",
        "pdb_mb_5tqq",
        "pdb_mb_5vai",
        "pdb_mb_5wek",
        "pdb_6rd4",
        "pdb_8yf0",
        "pdb_9bra",
        "pdb_9brq",
        "pdb_9brr",
        "pdb_9brs",
        "pdb_9brt",
        "pdb_9bru",
        "pdb_9bry",
        "pdb_9brz",
    }
    membrane_codes = {c for c in registry if registry[c].membrane}
    assert expected_codes == membrane_codes, (
        "codes with a membrane block must be exactly the 18 membrane "
        f"codes: only expected {sorted(expected_codes - membrane_codes)}"
        f", only with a block {sorted(membrane_codes - expected_codes)}"
    )
    assert (
        len(membrane_codes) == 18
    ), f"expected 18 membrane entries, got {len(membrane_codes)}"

    opm_expected = {
        "pdb_mb_4pe5",
        "pdb_mb_5gjv",
        "pdb_mb_5kxi",
        "pdb_mb_5tj6",
        "pdb_mb_5tqq",
        "pdb_mb_5vai",
        "pdb_mb_5wek",
        "pdb_6rd4",
    }
    opm_codes = {
        c for c in membrane_codes if registry[c].membrane.source == "OPM"
    }
    assert opm_codes == opm_expected, (
        f"membrane.source == 'OPM': expected {sorted(opm_expected)}, "
        f"got {sorted(opm_codes)}"
    )
    non_opm_codes = membrane_codes - opm_codes
    assert (
        len(non_opm_codes) == 10
    ), f"expected 10 non-OPM membrane entries, got {len(non_opm_codes)}"
    # The nine synaptic-vesicle entries and 5ide carry the local slab
    # fit, so all ten are local_fit.
    sources = {c: registry[c].membrane.source for c in non_opm_codes}
    assert all(
        src == "local_fit" for src in sources.values()
    ), f"expected source 'local_fit' on the ten, got {sources}"

    for code in membrane_codes:
        membrane = registry[code].membrane
        assert membrane.normal == "+z", (
            f"registry[{code!r}].membrane.normal: expected '+z', got "
            f"{membrane.normal!r}"
        )
        if membrane.source == "OPM":
            assert 13 <= membrane.half_thickness_A <= 17, (
                f"registry[{code!r}].membrane.half_thickness_A: "
                f"expected in [13, 17], got {membrane.half_thickness_A}"
            )
        if membrane.source == "local_fit":
            assert membrane.needs_review is True, (
                f"registry[{code!r}].membrane.needs_review: "
                f"{membrane.source} entries must be True"
            )

    assert registry["pdb_6rd4"].membrane.needs_review is True, (
        "registry['pdb_6rd4'].membrane.needs_review: expected True "
        "(curved membrane)"
    )


def test_provenance_legacy_cc_and_centroid_at_origin(registry):
    """``legacy_cc`` >= 0.95; re-centred entries sit at the origin.

    The re-centred entries (plain ``pdb_*`` codes without a membrane
    block) have their unweighted centroid at the origin and carry no
    ``centroid_offset_A``/``legacy_map``/``legacy_v_size`` provenance.
    """
    for code in registry:
        legacy_cc = registry[code].provenance.get("legacy_cc")
        if legacy_cc is not None:
            assert legacy_cc >= 0.95, (
                f"registry[{code!r}].provenance['legacy_cc']: expected "
                f">= 0.95, got {legacy_cc}"
            )

    for code in registry:
        entry = registry[code]
        is_plain_pdb = code.startswith("pdb_") and entry.membrane is None
        if not is_plain_pdb:
            continue
        atom_set = load_atoms(entry)
        centroid = atom_set.xyz.astype(np.float64).mean(axis=0)
        norm = float(np.linalg.norm(centroid))
        assert norm < 0.05, (
            f"registry[{code!r}]: unweighted centroid distance from "
            f"origin expected < 0.05 A, got {norm} A"
        )
        for key in ("centroid_offset_A", "legacy_map", "legacy_v_size"):
            assert key not in entry.provenance, (
                f"registry[{code!r}].provenance: {key!r} must be "
                "absent after re-centring"
            )


def test_atoms_cache_round_trip(registry, tmp_path):
    """cached_atoms is a no-op on the second call and writes the npz."""
    first = cached_atoms(registry, "pdb_3qm1", cache_root=tmp_path)
    second = cached_atoms(registry, "pdb_3qm1", cache_root=tmp_path)

    assert np.array_equal(first.xyz, second.xyz), (
        "cached_atoms('pdb_3qm1'): xyz differs between the cache miss "
        "and the cache hit"
    )
    assert np.array_equal(first.z, second.z), (
        "cached_atoms('pdb_3qm1'): z differs between the cache miss "
        "and the cache hit"
    )
    assert np.array_equal(first.vdw_volume_A3, second.vdw_volume_A3), (
        "cached_atoms('pdb_3qm1'): vdw_volume_A3 differs between the "
        "cache miss and the cache hit"
    )

    npz_path = tmp_path / registry.entry_hash("pdb_3qm1") / "atoms.npz"
    assert (
        npz_path.is_file()
    ), f"cached_atoms('pdb_3qm1'): expected {npz_path} to exist"
