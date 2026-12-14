"""Integration tests for ``SynthTomo.save`` (motif table and sidecar).

Builds a tiny sample (lipid sphere membrane + MT network) via ``SynthTomo``
and checks the on-disk outputs: the Parquet motif table, the sidecar and
the optional text export.
"""

from pathlib import Path
import random

import numpy as np
import pytest

from polnet.motifs import sidecar as motif_sidecar
from polnet.motifs import table as motif_table
from polnet.tomogram import SynthTomo
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    MT_PARAMS,
    OFFSET,
    REPO_ROOT,
    TINY_SHAPE,
    V_SIZE,
)

MT_TEMPLATE_CODE = MT_PARAMS["MT_DIMER_CODE"]


def _write_config(path: Path, params: dict) -> None:
    """Write a dict as a minimal ``.mbs``/``.flms`` key-value file."""
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture
def tomo_data_path(tmp_path):
    """Return a tmp data_path with a sphere .mbs and an MT .flms.

    No dimer MRC is needed: the MT dimer density comes from the
    template registry (MT_DIMER_CODE), passed to SynthTomo directly.
    """
    data_path = tmp_path / "data"
    (data_path / "in_mbs").mkdir(parents=True)
    (data_path / "in_flms").mkdir(parents=True)
    # the lipid ensemble path is resolved against data_path
    (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")

    _write_config(data_path / "in_mbs" / "sphere.mbs", LIPID_SPHERE_PARAMS)
    _write_config(data_path / "in_flms" / "mt.flms", dict(MT_PARAMS))

    return data_path


def _build_tomo(data_path, tomo_dir, registry, seed=42, export_csv=False):
    tomo = SynthTomo(
        index=1,
        mbs_file_list=["in_mbs/sphere.mbs"],
        flms_file_list=["in_flms/mt.flms"],
        pns_file_list=[],
        pms_file_list=[],
        data_path=data_path,
        tomo_dir=tomo_dir,
        shape=list(TINY_SHAPE),
        v_size=V_SIZE,
        offset=list(OFFSET),
        registry=registry,
        seed=seed,
        export_csv=export_csv,
    )
    # SynthTomo only records the seed; pipeline.py seeds the
    # RNGs before building it. Seed here too, or an unlucky draw
    # places zero dimers and the assertions fail spuriously.
    random.seed(seed)
    np.random.seed(seed)
    tomo.generate_sample()
    return tomo


def _sorted_by_label_polymer_monomer(motifs):
    # (label, polymer, monomer) is not unique: a lipid membrane
    # has thousands of rows per conformer; z, y, x break the ties
    order = np.lexsort(
        (
            motifs["x"],
            motifs["y"],
            motifs["z"],
            motifs["monomer"],
            motifs["polymer"],
            motifs["label"],
        )
    )
    return motifs[order]


class TestSynthTomoSave:
    def test_save_outputs(
        self, tomo_data_path, tmp_path, registry, blob_footprint
    ):
        tomo_dir = tmp_path / "Tomo001"
        tomo = _build_tomo(tomo_data_path, tomo_dir, registry)

        # pylint: disable=protected-access
        sample_motifs = tomo._sample.motifs
        sample_registry = tomo._sample.label_registry

        tomo.save()

        parquet_path = tomo_dir / "tomo_001_motifs.parquet"
        sidecar_path = tomo_dir / "tomo_001_sidecar.json"
        csv_path = tomo_dir / "tomo_001_motif_list.csv"

        assert parquet_path.exists()
        assert sidecar_path.exists()
        assert not csv_path.exists()
        assert (tomo_dir / "tomo_001_poly_den.vtp").exists()
        assert (tomo_dir / "tomo_001_poly_skel.vtp").exists()
        assert (tomo_dir / "tomo_001_mbs.vtp").exists()

        motifs, stored_registry = motif_table.read_parquet(parquet_path)
        assert len(motifs) == len(sample_motifs)

        a = _sorted_by_label_polymer_monomer(sample_motifs)
        b = _sorted_by_label_polymer_monomer(motifs)
        for coord in ("x", "y", "z"):
            assert np.allclose(a[coord], b[coord], atol=1e-3)
        for quat in ("q1", "q2", "q3", "q4"):
            assert np.allclose(a[quat], b[quat], atol=1e-4)

        sidecar = motif_sidecar.read_sidecar(sidecar_path)
        assert sidecar["extent_A"] == [s * V_SIZE for s in TINY_SHAPE]
        assert "label_registry" not in sidecar

        assert len(stored_registry) == len(sample_registry)

        membrane_entries = [e for e in stored_registry if e["kind"] == "lipid"]
        assert len(membrane_entries) == 1
        assert "template" not in membrane_entries[0]
        assert len(membrane_entries[0]["templates"]) == 200

        rigid_entries = [e for e in stored_registry if e["kind"] == "rigid"]
        assert rigid_entries
        assert all("template" in e for e in rigid_entries)

        mt_entries = [e for e in rigid_entries if e["code"] == "mt"]
        assert mt_entries
        assert all(e["template"] == MT_TEMPLATE_CODE for e in mt_entries)
        assert MT_TEMPLATE_CODE in sidecar["templates"]
        assert sidecar["templates"][MT_TEMPLATE_CODE] == registry.entry_hash(
            MT_TEMPLATE_CODE
        )

        assert len(sidecar["membranes"]) == 1
        assert sidecar["membranes"][0]["vtp"].endswith("_mbs.vtp")
        band = sidecar["membranes"][0]
        assert band["kind"] == "lipid" and "thickness_A" not in band
        assert set(band) >= {
            "entity",
            "kind",
            "d_max_A",
            "n_components",
            "geometry",
            "label_box_A",
            "vtp",
        }
        assert "_distance" not in band
        assert band["geometry"]["field"] == "tomo_001_band_001.mrc"
        assert (tomo_dir / band["geometry"]["field"]).exists()

        assert sidecar["schema_version"] == "3.2"
        assert set(sidecar) == {
            "schema_version",
            "polnet",
            "seed",
            "extent_A",
            "templates",
            "membranes",
        }

    def test_mesh_only_mbs_is_refused(
        self, tomo_data_path, tmp_path, registry, blob_footprint
    ):
        mesh_only = {
            "MB_TYPE": "sphere",
            "MB_THICK_RG": (25.0, 35.0),
            "MB_OCC_RG": (0.001, 0.002),
            "MB_OVER_TOL": 0.0,
            "MB_MIN_RAD": 75.0,
            "MB_MAX_RAD": 200.0,
        }
        _write_config(tomo_data_path / "in_mbs" / "sphere.mbs", mesh_only)
        with pytest.raises(ValueError, match="MB_LIPID_ENSEMBLE"):
            _build_tomo(tomo_data_path, tmp_path / "Tomo001", registry)

    def test_export_csv_writes_text_export(
        self, tomo_data_path, tmp_path, registry, blob_footprint
    ):
        tomo_dir = tmp_path / "Tomo001"
        tomo = _build_tomo(tomo_data_path, tomo_dir, registry, export_csv=True)

        # pylint: disable=protected-access
        sample_motifs = tomo._sample.motifs

        tomo.save()

        csv_path = tomo_dir / "tomo_001_motif_list.csv"
        assert csv_path.exists()

        with open(csv_path, encoding="utf-8") as fh:
            header = fh.readline().strip()
            row_count = sum(1 for _ in fh)
        assert header == (
            "type\tlabel\tcode\tpolymer\tmonomer\tx\ty\tz\tq1\tq2\tq3\tq4"
        )
        assert row_count == len(sample_motifs)
