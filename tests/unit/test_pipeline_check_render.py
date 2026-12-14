"""``pipeline.check_render``: the render checks that need no scene.

``polnet run`` calls it before the sample stage. It must accept every
shipped configuration, change nothing (no file, no random number) and
raise what the render stage would raise later.
"""

import os
import random
import shutil
import subprocess
import sys

import numpy as np
import pytest
import torch
import yaml

from polnet.pipeline import check_render
from polnet.render import RenderConfig
from tests.conftest import REPO_ROOT

_SHIPPED = sorted(REPO_ROOT.glob("config/*.yaml")) + sorted(
    REPO_ROOT.glob("docker/*.yaml")
)


def _config(tmp_path, render: dict) -> dict:
    """Return a config whose input data directory is ``tmp_path/data``."""
    (tmp_path / "data").mkdir(exist_ok=True)
    return {
        "folders": {"root": str(tmp_path), "input": "data", "output": "out"},
        "render": render,
    }


def test_there_are_shipped_configurations():
    """The glob below finds the example and the Docker configurations."""
    assert len(_SHIPPED) >= 7


@pytest.mark.parametrize("path", _SHIPPED, ids=lambda p: p.name)
def test_every_shipped_configuration_passes(path):
    """No shipped configuration is refused before its sample stage."""
    config = yaml.safe_load(path.read_text())
    config["folders"]["root"] = str(REPO_ROOT)
    render = config["render"]
    if render.get("device") not in (None, "auto", "cpu") and (
        not torch.cuda.is_available()
    ):
        pytest.skip("the configuration asks for a CUDA device")
    if "rec" in render.get("outputs", []) and shutil.which("tilt") is None:
        pytest.skip("the configuration asks for 'rec' and IMOD is not here")

    render_config = check_render(config, {})

    assert isinstance(render_config, RenderConfig)
    assert render_config.v_size == render["v_size"]


def test_returns_the_merged_config_with_the_tem_path_resolved(tmp_path):
    """Overrides win and ``tem`` is taken under the input directory."""
    config = _config(tmp_path, {"v_size": 10.0, "tem": "in_tem/x.tem"})
    (tmp_path / "data" / "in_tem").mkdir()
    (tmp_path / "data" / "in_tem" / "x.tem").write_text("")

    render_config = check_render(config, {"v_size": 4.0, "device": "cpu"})

    assert render_config.v_size == 4.0
    assert render_config.device == "cpu"
    assert render_config.tem == str(tmp_path / "data" / "in_tem" / "x.tem")
    # the section itself is not modified
    assert config["render"] == {"v_size": 10.0, "tem": "in_tem/x.tem"}


def test_draws_no_random_number_and_writes_nothing(tmp_path):
    """The three global generators and the folder are left as they were."""
    config = _config(tmp_path, {"v_size": 10.0})
    random.seed(7)
    np.random.seed(7)
    torch.manual_seed(7)
    before = (
        random.getstate(),
        np.random.get_state()[1].copy(),
        torch.get_rng_state().clone(),
    )
    files_before = sorted(tmp_path.rglob("*"))

    check_render(config, {})

    assert random.getstate() == before[0]
    assert np.array_equal(np.random.get_state()[1], before[1])
    assert torch.equal(torch.get_rng_state(), before[2])
    assert sorted(tmp_path.rglob("*")) == files_before


def test_missing_input_directory_gives_the_message_of_the_sample_stage(
    tmp_path,
):
    """The input directory is checked first, with ``gen_tomos``'s words."""
    config = _config(tmp_path, {"v_size": 10.0})
    config["folders"]["input"] = "nope"

    with pytest.raises(FileNotFoundError, match="Data path .*nope does not"):
        check_render(config, {})


@pytest.mark.parametrize(
    "config, message",
    [
        ({"render": {"v_size": 10.0}}, "'folders' section"),
        ({"folders": {}, "render": {"v_size": 10.0}}, "'input' path"),
    ],
)
def test_missing_folders_keys(config, message):
    """No ``folders`` section, or no ``input`` in it."""
    with pytest.raises(KeyError, match=message):
        check_render(config, {})


def test_missing_v_size(tmp_path):
    """``render.v_size`` is required."""
    with pytest.raises(TypeError, match="v_size"):
        check_render(_config(tmp_path, {"outputs": ["density"]}), {})


# The early check must not ask for more than the render itself needs.


def _needs_neither_gpu_nor_imod(path) -> bool:
    """Return whether a configuration renders on the CPU without ``rec``."""
    render = yaml.safe_load(path.read_text())["render"]
    return render.get("device") in (None, "auto", "cpu") and (
        "rec" not in render.get("outputs", [])
    )


_BARE_MACHINE = [p for p in _SHIPPED if _needs_neither_gpu_nor_imod(p)]


def test_some_shipped_configurations_need_neither_gpu_nor_imod():
    """``all_features``, ``curved_membrane_patch`` and ``minimal_vesicle``."""
    assert len(_BARE_MACHINE) >= 3


@pytest.mark.parametrize("path", _BARE_MACHINE, ids=lambda p: p.name)
def test_shipped_configuration_without_gpu_and_without_imod(
    path, tmp_path, monkeypatch
):
    """``device: auto`` and no ``rec``: passes on a bare machine."""
    config = yaml.safe_load(path.read_text())
    config["folders"]["root"] = str(REPO_ROOT)
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    monkeypatch.setenv("PATH", str(tmp_path / "no_programs_here"))

    render_config = check_render(config, {})

    assert render_config.devices() == ["cpu"]


def test_device_auto_resolves_to_the_cpu_without_a_gpu(tmp_path, monkeypatch):
    """No CUDA device: ``auto`` is the CPU and the check passes."""
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    config = _config(tmp_path, {"v_size": 10.0, "device": "auto"})

    assert check_render(config, {}).devices() == ["cpu"]
    assert check_render(config, {"device": "auto"}).devices() == ["cpu"]


def test_device_auto_in_a_process_that_sees_no_gpu(tmp_path):
    """``CUDA_VISIBLE_DEVICES=""`` and an empty ``PATH``, for real.

    A fresh interpreter, so torch itself reports no CUDA device and no
    program is found; nothing is patched.
    """
    config = _config(
        tmp_path,
        {"v_size": 10.0, "device": "auto", "outputs": ["density", "labels"]},
    )
    script = (
        "import shutil, sys, torch, yaml\n"
        "from polnet.pipeline import check_render\n"
        "assert not torch.cuda.is_available()\n"
        "assert shutil.which('tilt') is None\n"
        "config = yaml.safe_load(open(sys.argv[1]))\n"
        "print('devices', check_render(config, {}).devices())\n"
    )
    config_path = tmp_path / "scene.yaml"
    config_path.write_text(yaml.safe_dump(config))
    env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": "",
        "PATH": str(tmp_path / "no_programs_here"),
    }

    done = subprocess.run(
        [sys.executable, "-c", script, str(config_path)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

    assert done.returncode == 0, done.stderr
    assert "devices ['cpu']" in done.stdout
