"""``polnet simulate`` with a membrane that has no area in the domain.

``config/all_features.yaml`` with seed 2 draws an ellipsoid in a corner
that crosses the volume only inside the ``sample.voi_offset`` border.
Its mid-surface has no area in the placement domain, and the first
membrane protein placed on it stopped the run with "float division by
zero". The scene here is a scratch copy of that configuration, shrunk
for the suite: a small volume, no filaments and no cytosolic proteins,
the seven ``.pms`` files of the original, and two spheres at fixed
places, one that crosses the volume only inside the border and one
inside it. The run now ends well: one warning names the first sphere
and the proteins go on the second.
"""

import json

import pyarrow.parquet as pq
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT

SEED = 2
# the surface of the first sphere reaches x = 30 A: voxels 0..3 are the
# border of a volume with voi_offset 4 at 10 A
BORDER_SPHERE = "\nMB_CENTER_A = (-200, 250, 250)\nMB_RADIUS_A = 230\n"
INNER_SPHERE = "\nMB_CENTER_A = (300, 250, 250)\nMB_RADIUS_A = 80\n"
WARNING_TEXT = "no membrane proteins were placed on it"


def _scene(tmp_path, name: str, membranes: dict[str, str]):
    """Write a data folder and a config; return ``(config, output)``.

    ``membranes`` gives, per ``.mbs`` file name, the lines added to a
    copy of ``data/in_mbs/sphere.mbs``.
    """
    data_dir = tmp_path / f"data_{name}"
    (data_dir / "in_mbs").mkdir(parents=True)
    for folder in ("templates", "in_pms"):
        (data_dir / folder).symlink_to(
            REPO_ROOT / "data" / folder, target_is_directory=True
        )
    mbs_text = (REPO_ROOT / "data" / "in_mbs" / "sphere.mbs").read_text()
    for file_name, extra_lines in membranes.items():
        (data_dir / "in_mbs" / file_name).write_text(mbs_text + extra_lines)

    out_dir = tmp_path / f"out_{name}"
    config = yaml.safe_load(
        (REPO_ROOT / "config" / "all_features.yaml").read_text()
    )
    assert len(config["sample"]["pms"]) == 7
    config["folders"] = {
        "root": str(tmp_path),
        "input": data_dir.name,
        "output": out_dir.name,
    }
    config["sample"]["voi_shape"] = [50, 50, 50]
    config["sample"]["membranes"] = [f"in_mbs/{n}" for n in membranes]
    config["sample"]["filaments"] = []
    config["sample"]["pns"] = []
    config_path = tmp_path / f"{name}.yaml"
    config_path.write_text(yaml.safe_dump(config))
    return config_path, out_dir


def _log_lines(out_dir, needle: str) -> list[str]:
    """Return the lines of the run's ``polnet.log`` that hold ``needle``."""
    log = (out_dir / "polnet.log").read_text()
    return [line for line in log.splitlines() if needle in line]


def _membranes(out_dir) -> list[dict]:
    """Return the ``membranes`` block of the sidecar."""
    path = out_dir / "Tomo001" / "tomo_001_sidecar.json"
    return json.loads(path.read_text())["membranes"]


def _mb_protein_labels(out_dir) -> list[dict]:
    """Return the membrane-protein entries of the label registry."""
    table = pq.read_table(out_dir / "Tomo001" / "tomo_001_motifs.parquet")
    assert table.num_rows > 0
    registry = json.loads(table.schema.metadata[b"polnet.label_registry"])
    return [entry for entry in registry if entry["type"] == "mbprotein"]


def test_a_membrane_only_in_the_border_does_not_stop_the_run(tmp_path):
    """One warning with the file; the proteins go on the other sphere."""
    config_path, out_dir = _scene(
        tmp_path,
        "border",
        {"border.mbs": BORDER_SPHERE, "inner.mbs": INNER_SPHERE},
    )

    status = cli.app(["simulate", str(config_path), "-s", str(SEED)])

    assert status == 0
    assert not _log_lines(out_dir, "Pipeline failed")
    assert not _log_lines(out_dir, "division by zero")
    warned = _log_lines(out_dir, WARNING_TEXT)
    assert len(warned) == 1
    assert "WARNING" in warned[0]
    mbs_path = tmp_path / "data_border" / "in_mbs" / "border.mbs"
    assert f"Lipid membrane 1 (sphere, {mbs_path}): " in warned[0]

    # both membranes are kept and their blocks hold the same keys: the
    # sidecar does not record the skip
    first, second = _membranes(out_dir)
    assert (first["entity"], second["entity"]) == (1, 2)
    assert set(first) == set(second)
    proteins = _mb_protein_labels(out_dir)
    assert proteins
    assert {entry["membrane"]["entity"] for entry in proteins} == {2}
    # "proteins" lists the proteins that displaced lipids of a membrane
    assert first["proteins"] == []
    assert set(second["proteins"]) <= {entry["label"] for entry in proteins}


def test_a_scene_whose_membranes_have_area_gives_no_warning(tmp_path):
    """The control: the sphere inside the volume alone."""
    config_path, out_dir = _scene(
        tmp_path, "inner", {"inner.mbs": INNER_SPHERE}
    )

    status = cli.app(["simulate", str(config_path), "-s", str(SEED)])

    assert status == 0
    assert not _log_lines(out_dir, WARNING_TEXT)
    (membrane,) = _membranes(out_dir)
    proteins = _mb_protein_labels(out_dir)
    assert proteins
    assert set(membrane["proteins"]) <= {entry["label"] for entry in proteins}
