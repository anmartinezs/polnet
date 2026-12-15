"""``polnet simulate`` started from the config copy in the output folder.

A run leaves a copy of its configuration in ``folders.output`` and
appends a comment block with the command line. Starting a command from
that copy appends one more block to the same file. These tests run the
real sample stage on a tiny protein-only scene and check that the file
still loads with one, two and three blocks and gives the same scene.
"""

import pyarrow.parquet as pq
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT

_BLOCK = "# Command used to generate these tomograms:"


def _config(out_dir) -> dict:
    """Return a protein-only scene on the repository's ``data`` tree."""
    return {
        "folders": {
            "root": str(REPO_ROOT),
            "input": "data",
            "output": str(out_dir),
        },
        "global": {"ntomos": 1, "seed": 42},
        "sample": {
            "voi_shape": [48, 48, 32],
            "voi_offset": [4, 4, 4],
            "v_size": 10.0,
            "membranes": [],
            "filaments": [],
            "pns": ["in_pns/3gl1.pns"],
            "pms": [],
        },
    }


def _scene(out_dir):
    """Return the motif table and the sidecar text of ``Tomo001``."""
    tomo_dir = out_dir / "Tomo001"
    table = pq.read_table(tomo_dir / "tomo_001_motifs.parquet")
    sidecar = (tomo_dir / "tomo_001_sidecar.json").read_text()
    return table, sidecar


def test_same_scene_with_one_two_and_three_command_blocks(tmp_path):
    """Simulate from a config, then twice from the copy the run left."""
    out_dir = tmp_path / "out"
    config_path = tmp_path / "scene.yaml"
    config_path.write_text(yaml.safe_dump(_config(out_dir)))
    parsed = yaml.safe_load(config_path.read_text())

    assert cli.app(["simulate", str(config_path)]) == 0
    saved_config = out_dir / config_path.name
    assert saved_config.read_text().count(_BLOCK) == 1
    table, sidecar = _scene(out_dir)
    assert table.num_rows > 0

    # From the copy the first run left: it holds one block when it is
    # loaded, then two, and the file is not copied onto itself.
    for blocks in (2, 3):
        assert cli.app(["simulate", str(saved_config)]) == 0

        text = saved_config.read_text()
        assert text.count(_BLOCK) == blocks
        assert yaml.safe_load(text) == parsed
        again, sidecar_again = _scene(out_dir)
        assert again.equals(table)
        assert again.schema.metadata == table.schema.metadata
        assert sidecar_again == sidecar
