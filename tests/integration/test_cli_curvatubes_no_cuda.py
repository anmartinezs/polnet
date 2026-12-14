"""``polnet simulate`` / ``polnet run`` with a curvatubes membrane and no
CUDA device: the run fails at once instead of giving an empty scene.

The real pipeline runs on the repository's ``data`` tree up to the
first curvatubes draw; ``torch.cuda.is_available`` is patched to
``False``, so the draw stops before any optimisation.
"""

import pytest
import torch
import yaml

from polnet import cli
from polnet.sample.membranes.mb_curvatubes import CurvatubesGen
from tests.conftest import REPO_ROOT


def _config(out_dir) -> dict:
    return {
        "folders": {
            "root": str(REPO_ROOT),
            "input": "data",
            "output": str(out_dir),
        },
        "global": {"ntomos": 1, "seed": 42},
        "sample": {
            "voi_shape": [32, 32, 24],
            "voi_offset": [4, 4, 4],
            "v_size": 10.0,
            "membranes": ["in_mbs/curvatubes.mbs"],
            "filaments": [],
            "pns": [],
            "pms": [],
        },
        "render": {"v_size": 10.0, "outputs": ["density"], "device": "cpu"},
    }


@pytest.mark.parametrize("command", ["simulate", "run"])
def test_exits_1_on_the_first_draw(command, tmp_path, monkeypatch):
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    calls = []
    real_run = CurvatubesGen._run_curvatubes

    def counted(self, voi_shape):
        calls.append(tuple(voi_shape))
        return real_run(self, voi_shape)

    monkeypatch.setattr(CurvatubesGen, "_run_curvatubes", counted)

    out_dir = tmp_path / "out"
    config_path = tmp_path / "cfg.yaml"
    config_path.write_text(yaml.safe_dump(_config(out_dir)))

    rc = cli.app([command, str(config_path)])

    assert rc == 1
    assert len(calls) == 1
    log = "".join(p.read_text() for p in sorted(out_dir.glob("*.log")))
    assert "Pipeline failed: curvatubes membranes need a CUDA GPU" in log
    assert not list(out_dir.glob("Tomo*/*_motifs.parquet"))
