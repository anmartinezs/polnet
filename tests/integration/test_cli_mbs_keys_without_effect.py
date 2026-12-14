"""``polnet simulate`` with ``MB_OCC_RG`` and ``MB_OVER_TOL`` changed.

The real sample stage runs twice on a small sphere scene, once with
the shipped ``sphere.mbs`` and once with the two keys set to other
values. The second run gives one warning and the same scene.
"""

import pyarrow.parquet as pq
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT

# With seed 1 the first sphere drawn from sphere.mbs crosses a
# 48 x 48 x 32 volume at 10 A (radius 177 A).
SEED = 1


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
        "global": {"ntomos": 1, "seed": SEED},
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


def _warnings(out_dir) -> list[str]:
    """Return the WARNING lines of the run's ``polnet.log``."""
    log = (out_dir / "polnet.log").read_text()
    return [line for line in log.splitlines() if "| WARNING " in line]


def test_changed_values_are_reported_and_the_scene_is_the_same(tmp_path):
    """The shipped file is silent; the changed one warns once."""
    shipped_config, shipped_out = _scene(tmp_path, "shipped")
    changed_config, changed_out = _scene(
        tmp_path, "changed", "\nMB_OCC_RG = (0.5, 0.9)\nMB_OVER_TOL = 0.7\n"
    )

    assert cli.app(["simulate", str(shipped_config)]) == 0
    assert cli.app(["simulate", str(changed_config)]) == 0

    assert not [w for w in _warnings(shipped_out) if "no effect" in w]
    reported = [w for w in _warnings(changed_out) if "no effect" in w]
    assert len(reported) == 1
    mbs_path = tmp_path / "data_changed" / "in_mbs" / "sphere.mbs"
    assert (
        f"{mbs_path}: MB_OCC_RG = (0.5, 0.9) and MB_OVER_TOL = 0.7 have "
        "no effect in a run"
    ) in reported[0]

    name = "Tomo001/tomo_001_motifs.parquet"
    shipped = pq.read_table(shipped_out / name)
    changed = pq.read_table(changed_out / name)
    assert shipped.num_rows > 0
    assert changed.equals(shipped)
