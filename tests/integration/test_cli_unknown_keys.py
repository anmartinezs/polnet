"""``polnet`` warns about unknown keys and runs as if they were absent.

The real sample stage runs on a tiny protein-only scene, once from
clean files and once from files with a misspelled key in the YAML file
and in the ``.pns`` file. The second run gives the two warnings and the
same scene.
"""

import pyarrow.parquet as pq
import pytest
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT


def _scene(tmp_path, name: str, typos: bool):
    """Write a data folder and a config; return ``(config, output)``."""
    data_dir = tmp_path / f"data_{name}"
    (data_dir / "in_pns").mkdir(parents=True)
    (data_dir / "templates").symlink_to(
        REPO_ROOT / "data" / "templates", target_is_directory=True
    )
    pns_text = (REPO_ROOT / "data" / "in_pns" / "3gl1.pns").read_text()
    if typos:
        pns_text += "\nPMER_OVERTOL = 0.5\n"
    (data_dir / "in_pns" / "3gl1.pns").write_text(pns_text)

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
            "pns": ["in_pns/3gl1.pns"],
        },
        "render": {"v_size": 10.0, "outputs": ["density"], "device": "cpu"},
    }
    if typos:
        config["global"]["sed"] = 7
        config["sample"]["membrane"] = ["in_mbs/sphere.mbs"]
    config_path = tmp_path / f"{name}.yaml"
    config_path.write_text(yaml.safe_dump(config))
    return config_path, out_dir


def _warnings(out_dir) -> list[str]:
    """Return the WARNING lines of the run's ``polnet.log``."""
    log = (out_dir / "polnet.log").read_text()
    return [line for line in log.splitlines() if "| WARNING " in line]


def test_typos_are_reported_and_the_scene_is_the_same(tmp_path):
    """Two files with one misspelled key each: three warnings, same scene."""
    clean_config, clean_out = _scene(tmp_path, "clean", typos=False)
    typo_config, typo_out = _scene(tmp_path, "typo", typos=True)

    assert cli.app(["simulate", str(clean_config)]) == 0
    assert cli.app(["simulate", str(typo_config)]) == 0

    assert not [w for w in _warnings(clean_out) if "unknown key" in w]
    reported = [w for w in _warnings(typo_out) if "unknown key" in w]
    assert len(reported) == 3
    assert f"{typo_config}: unknown key(s) ignored in the 'global'" in (
        reported[0]
    )
    assert "sed (did you mean seed?)" in reported[0]
    assert "membrane (did you mean membranes?)" in reported[1]
    pns_path = tmp_path / "data_typo" / "in_pns" / "3gl1.pns"
    assert f"{pns_path}: unknown key(s) ignored: PMER_OVERTOL" in reported[2]
    assert "(did you mean PMER_OVER_TOL?)" in reported[2]

    name = "Tomo001/tomo_001_motifs.parquet"
    clean, typo = pq.read_table(clean_out / name), pq.read_table(
        typo_out / name
    )
    assert clean.num_rows > 0
    assert typo.equals(clean)


def test_a_key_is_reported_once_per_run_not_once_per_tomogram(tmp_path):
    """Three tomograms load the ``.pns`` three times: one warning."""
    typo_config, typo_out = _scene(tmp_path, "typo", typos=True)

    assert cli.app(["simulate", str(typo_config), "-n", "3"]) == 0

    for index in (1, 2, 3):
        assert (
            typo_out / f"Tomo{index:03d}" / f"tomo_{index:03d}_motifs.parquet"
        ).is_file()
    reported = [w for w in _warnings(typo_out) if "unknown key" in w]
    assert len([w for w in reported if "PMER_OVERTOL" in w]) == 1
    assert len(reported) == 3


@pytest.mark.parametrize("command", ["simulate", "render", "run"])
def test_every_command_checks_the_yaml_file(command, tmp_path, monkeypatch):
    """The three commands read the same file and report the same keys."""
    monkeypatch.setattr(
        cli, "gen_tomos", lambda config, export_csv=False: None
    )
    monkeypatch.setattr(
        cli, "render_tomos", lambda config, overrides, tomo: None
    )
    config_path, out_dir = _scene(tmp_path, "typo", typos=True)

    assert cli.app([command, str(config_path)]) == 0

    reported = [w for w in _warnings(out_dir) if "unknown key" in w]
    assert len(reported) == 2
    assert "'global' section: sed" in reported[0]
    assert "'sample' section: membrane" in reported[1]
