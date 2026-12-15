"""``polnet simulate`` / ``polnet run`` with curvatubes and an odd axis.

``data/in_mbs/curvatubes.mbs`` sets ``CT_SIGMA_BLUR``; with an odd axis
in ``sample.voi_shape`` the run stopped inside the solver ("The size of
tensor a (33) must match the size of tensor b (32)"). It now stops at
the first draw with one line that names ``sample.voi_shape``, with or
without a GPU.
"""

import pytest
import torch
import yaml

from polnet import cli
from polnet.sample.membranes.mb_curvatubes import CurvatubesGen
from tests.conftest import REPO_ROOT


def _config(out_dir) -> dict:
    """Return the curvatubes scene with 33 voxels along x."""
    return {
        "folders": {
            "root": str(REPO_ROOT),
            "input": "data",
            "output": str(out_dir),
        },
        "global": {"ntomos": 1, "seed": 42},
        "sample": {
            "voi_shape": [33, 32, 24],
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
@pytest.mark.parametrize("cuda", ["as the machine has it", "none"])
def test_exits_1_with_the_odd_axis_named(command, cuda, tmp_path, monkeypatch):
    """One error line, no solver call, no membrane skipped."""
    if cuda == "none":
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    calls = []
    # pylint: disable-next=protected-access
    real_run = CurvatubesGen._run_curvatubes

    def counted(self, voi_shape):
        calls.append(tuple(voi_shape))
        return real_run(self, voi_shape)

    monkeypatch.setattr(CurvatubesGen, "_run_curvatubes", counted)

    out_dir = tmp_path / "out"
    config_path = tmp_path / "cfg.yaml"
    config_path.write_text(yaml.safe_dump(_config(out_dir)))

    status = cli.app([command, str(config_path)])

    assert status == 1
    assert not calls
    log = "".join(p.read_text() for p in sorted(out_dir.glob("*.log")))
    failed = [line for line in log.splitlines() if "Pipeline failed" in line]
    assert len(failed) == 1
    assert (
        "Pipeline failed: curvatubes membranes need an even number of "
        "voxels on every axis of sample.voi_shape while CT_SIGMA_BLUR is "
        "set (its default is 1.0), got [33, 32, 24]."
    ) in failed[0]
    assert "could not be generated" not in log
    assert not (out_dir / "Tomo001" / "tomo_001_sidecar.json").exists()
