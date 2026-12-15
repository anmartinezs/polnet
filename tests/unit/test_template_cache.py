"""Unit tests for the template footprint cache (``polnet.templates.cache``)."""

import gemmi
import numpy as np
import pytest
import yaml

from polnet.templates import cache
from polnet.templates.atoms import AtomSet
from polnet.templates.registry import DEFAULTS, Registry

# ---------------------------------------------------------------------------
# Fixture helpers
# ---------------------------------------------------------------------------


def _atom(name, element, x, y, z):
    a = gemmi.Atom()
    a.name = name
    a.element = gemmi.Element(element)
    a.pos = gemmi.Position(x, y, z)
    a.altloc = "\0"
    a.occ = 1.0
    a.b_iso = 20.0
    return a


def _write_structure(tmp_path, filename="template.cif"):
    """Write a tiny synthetic mmCIF structure: two carbons, one N."""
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

    chain.add_residue(ala)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()

    path = tmp_path / filename
    structure.make_mmcif_document().write_file(str(path))
    return path


def _write_registry_yaml(tmp_path, cif_path, filename="reg.yaml"):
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
                    "translation_A": [0.0, 0.0, 0.0],
                },
                "provenance": {},
            }
        },
    }
    path = tmp_path / filename
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False)
    return path


def _carbon_atom_set():
    """One carbon atom at the local origin."""
    return AtomSet(
        xyz=np.zeros((1, 3), dtype=np.float32),
        z=np.array([6], dtype=np.int8),
        vdw_volume_A3=np.array([24.0], dtype=np.float32),
    )


@pytest.fixture
def registry(tmp_path):
    cif_path = _write_structure(tmp_path)
    registry_path = _write_registry_yaml(tmp_path, cif_path)
    return Registry.load(registry_path)


# ---------------------------------------------------------------------------
# atoms()
# ---------------------------------------------------------------------------


class TestAtoms:
    def test_npz_without_chain_is_recomputed(self, registry, tmp_path):
        """An npz without the chain fields is recomputed silently.

        Writes an ``atoms.npz`` holding only ``xyz``, ``z`` and
        ``vdw_volume_A3``, then checks that ``cache.atoms`` treats it
        as a miss: it rebuilds the entry and returns an
        ``AtomSet`` that carries ``chain``/``chain_ids``.
        """
        cache_root = tmp_path / "cache"
        npz_path = cache_root / registry.entry_hash("tmpl") / "atoms.npz"
        npz_path.parent.mkdir(parents=True)
        np.savez_compressed(
            npz_path,
            xyz=np.zeros((1, 3), dtype=np.float32),
            z=np.array([6], dtype=np.int8),
            vdw_volume_A3=np.array([24.0], dtype=np.float32),
        )

        atom_set = cache.atoms(registry, "tmpl", cache_root=cache_root)

        assert atom_set.chain_ids == ("A",)
        with np.load(npz_path) as data:
            assert "chain" in data
            assert "chain_ids" in data

    def test_npz_without_n_h_is_recomputed(self, registry, tmp_path):
        """An npz lacking ``n_h`` is a cache miss."""
        cache_root = tmp_path / "cache"
        npz_path = cache_root / registry.entry_hash("tmpl") / "atoms.npz"
        npz_path.parent.mkdir(parents=True)
        np.savez_compressed(
            npz_path,
            xyz=np.zeros((1, 3), dtype=np.float32),
            z=np.array([6], dtype=np.int8),
            vdw_volume_A3=np.array([24.0], dtype=np.float32),
            chain=np.zeros(1, dtype=np.int32),
            chain_ids=np.asarray(["A"]),
        )
        atom_set = cache.atoms(registry, "tmpl", cache_root=cache_root)

        assert atom_set.n_h.shape == (atom_set.n_atoms,)
        with np.load(npz_path) as data:
            assert "n_h" in data
            assert int(data["n_atoms_without_h_rule"]) >= 0

        again = cache.atoms(registry, "tmpl", cache_root=cache_root)
        np.testing.assert_array_equal(again.n_h, atom_set.n_h)


# ---------------------------------------------------------------------------
# footprint()
# ---------------------------------------------------------------------------


class TestFootprint:
    def test_shape_is_cubic_and_odd(self, registry, tmp_path):
        vol = cache.footprint(
            registry, "tmpl", 10.0, cache_root=tmp_path / "cache"
        )
        nx, ny, nz = vol.shape
        assert nx == ny == nz
        assert nx % 2 == 1

    def test_normalised_to_unit_range(self, registry, tmp_path):
        vol = cache.footprint(
            registry, "tmpl", 10.0, cache_root=tmp_path / "cache"
        )
        assert vol.max() == pytest.approx(1.0)
        assert vol.min() == pytest.approx(0.0, abs=1e-6)

    def test_second_call_hits_cache(self, registry, tmp_path, monkeypatch):
        cache_root = tmp_path / "cache"
        first = cache.footprint(registry, "tmpl", 10.0, cache_root=cache_root)

        mrc_path = (
            cache_root / registry.entry_hash("tmpl") / "footprint_10A_s0.6.mrc"
        )
        assert mrc_path.is_file()

        def _boom(*args, **kwargs):
            raise AssertionError("render_tile should not be called")

        monkeypatch.setattr(cache, "render_tile", _boom)
        second = cache.footprint(registry, "tmpl", 10.0, cache_root=cache_root)
        np.testing.assert_array_equal(first, second)

    def test_origin_on_centre_voxel(self, registry, tmp_path, monkeypatch):
        monkeypatch.setattr(
            cache, "atoms", lambda *args, **kwargs: _carbon_atom_set()
        )
        vol = cache.footprint(
            registry, "tmpl", 10.0, cache_root=tmp_path / "cache"
        )
        nx, ny, nz = vol.shape
        centre = (nx // 2, ny // 2, nz // 2)
        argmax = np.unravel_index(np.argmax(vol), vol.shape)
        assert argmax == centre

    def test_file_name_encodes_v_size_and_factor(self, registry, tmp_path):
        cache_root = tmp_path / "cache"
        cache.footprint(registry, "tmpl", 12.5, cache_root=cache_root)
        expected = (
            cache_root
            / registry.entry_hash("tmpl")
            / "footprint_12.5A_s0.6.mrc"
        )
        assert expected.is_file()


def test_footprint_never_folds_hydrogens(tmp_path):
    import math

    from polnet.render.density import Instances, RenderParams, render_tile
    from polnet.utils import lio
    from polnet.utils.utils import lin_map
    from pathlib import Path

    REPO_ROOT = Path(__file__).resolve().parents[2]

    reg = Registry.load(REPO_ROOT / "data" / "templates" / "registry.yaml")
    code, v_size = "6dpv_dimer", 10.0
    got = cache.footprint(reg, code, v_size, cache_root=tmp_path)

    atom_set = cache.atoms(reg, code, tmp_path)
    factor = cache.FOOTPRINT_SIGMA_FACTOR
    n = (
        2
        * math.ceil(
            (atom_set.bounding_radius_A + 4 * factor * v_size) / v_size
        )
        + 3
    )
    c = (n - 1) // 2
    instances = [
        Instances(
            atoms=atom_set,
            positions=np.asarray([(c * v_size,) * 3], dtype=np.float32),
            quaternions=np.asarray([(1.0, 0.0, 0.0, 0.0)], dtype=np.float32),
        )
    ]

    def _render(fold):
        params = RenderParams(
            v_size=v_size,
            resolution_A=v_size,
            gaussian_sigma_factor=factor,
            ice_density_g_cm3=0.0,
            fold_hydrogens=fold,
        )
        tile = render_tile(
            instances, (n, n, n), params, device="cpu", weights="z"
        )
        vol = tile.density.cpu().numpy().astype(np.float32)
        return lin_map(vol, lb=0, ub=1).astype(np.float32)

    assert np.array_equal(got, _render(False))
    assert not np.array_equal(got, _render(True))

    shipped = (
        reg.root
        / "cache"
        / reg.entry_hash(code)
        / f"footprint_{v_size:g}A_s{factor:g}.mrc"
    )
    if not shipped.is_file():
        pytest.skip(f"no shipped footprint at {shipped}")
    assert np.array_equal(lio.load_mrc(shipped).astype(np.float32), got)
