"""``polnet simulate`` with a sphere whose first draw misses the volume.

``data/in_mbs/sphere.mbs`` sets no ``MB_MAX_RAD``: the radius is drawn
up to 1.7 times the longest side of the volume, and for about one seed
in four the first sphere holds the whole volume. The run stopped there
("shape field has no zero level set on its grid"). The draw is now
rejected and drawn again; a file whose every draw misses the volume
stops the run with an error that names it and ``MB_MAX_RAD``.
"""

import pyarrow.parquet as pq
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT

# In a 48 x 48 x 32 volume at 10 A the first sphere drawn from
# sphere.mbs holds the volume with seed 0 (radius 707 A, then 381 A)
# and crosses it with seed 1 (radius 177 A).
SEED_FIRST_DRAW_MISSES = 0
SEED_FIRST_DRAW_CROSSES = 1


def _scene(tmp_path, name: str, extra_mbs_lines: str = ""):
    """Write a data folder and a config; return ``(config, output)``."""
    data_dir = tmp_path / f"data_{name}"
    (data_dir / "in_mbs").mkdir(parents=True)
    (data_dir / "templates").symlink_to(
        REPO_ROOT / "data" / "templates", target_is_directory=True
    )
    mbs_text = (REPO_ROOT / "data" / "in_mbs" / "sphere.mbs").read_text()
    (data_dir / "in_mbs" / "sphere.mbs").write_text(mbs_text + extra_mbs_lines)

    out_dir = tmp_path / f"out_{name}"
    config = {
        "folders": {
            "root": str(tmp_path),
            "input": data_dir.name,
            "output": out_dir.name,
        },
        "global": {"ntomos": 1, "seed": 42},
        "sample": {
            "voi_shape": [48, 48, 32],
            "voi_offset": [4, 4, 4],
            "v_size": 10.0,
            "membranes": ["in_mbs/sphere.mbs"],
        },
    }
    config_path = tmp_path / f"{name}.yaml"
    config_path.write_text(yaml.safe_dump(config))
    return config_path, out_dir


def _log_lines(out_dir, needle: str) -> list[str]:
    """Return the lines of the run's ``polnet.log`` that hold ``needle``."""
    log = (out_dir / "polnet.log").read_text()
    return [line for line in log.splitlines() if needle in line]


def test_a_seed_whose_first_sphere_holds_the_volume_runs(tmp_path):
    """The draw is rejected, the next one is placed, the run ends well."""
    config_path, out_dir = _scene(tmp_path, "miss")

    status = cli.app(
        ["simulate", str(config_path), "-s", str(SEED_FIRST_DRAW_MISSES)]
    )

    assert status == 0
    assert not _log_lines(out_dir, "Pipeline failed")
    rejected = _log_lines(out_dir, "draw rejected")
    assert len(rejected) == 1
    assert "(1 of at most 10)" in rejected[0]
    motifs = pq.read_table(out_dir / "Tomo001" / "tomo_001_motifs.parquet")
    assert motifs.num_rows > 0


def test_a_seed_whose_first_sphere_crosses_the_volume_rejects_none(tmp_path):
    """Nothing is rejected: the scene is the first draw's, as before."""
    config_path, out_dir = _scene(tmp_path, "cross")

    status = cli.app(
        ["simulate", str(config_path), "-s", str(SEED_FIRST_DRAW_CROSSES)]
    )

    assert status == 0
    assert not _log_lines(out_dir, "draw rejected")
    motifs = pq.read_table(out_dir / "Tomo001" / "tomo_001_motifs.parquet")
    assert motifs.num_rows > 0


def test_a_file_whose_spheres_all_hold_the_volume_stops_the_run(tmp_path):
    """Ten rejected draws: one error line with the file and the key."""
    config_path, out_dir = _scene(
        tmp_path, "big", "\nMB_MIN_RAD = 5000\nMB_MAX_RAD = 6000\n"
    )

    status = cli.app(["simulate", str(config_path)])

    assert status == 1
    failed = _log_lines(out_dir, "Pipeline failed")
    assert len(failed) == 1
    mbs_path = tmp_path / "data_big" / "in_mbs" / "sphere.mbs"
    assert f"Pipeline failed: {mbs_path}: 10 draws of the sphere" in failed[0]
    assert "Set MB_MAX_RAD in that file to at most half" in failed[0]
    assert "(160 A here)" in failed[0]
    assert "zero level set" not in failed[0]
    assert not (out_dir / "Tomo001" / "tomo_001_sidecar.json").exists()
