"""Unit tests for ``polnet.cli``: help, usage errors and subcommands.

``gen_tomos``/``render_tomos`` are monkeypatched so these tests
exercise only argument parsing, dispatch, config validation and
override mapping, never the pipeline itself.
"""

from pathlib import Path
import shutil

import pytest
import torch
import yaml

from polnet import cli
from polnet.pipeline import gen_tomos, render_tomos
from polnet.render import RenderConfig
from tests.conftest import REPO_ROOT


def _write_config(path: Path, output_dir: Path, sections: tuple) -> None:
    """Write a minimal YAML config with exactly ``sections`` present."""
    config = {}
    if "folders" in sections:
        config["folders"] = {"input": "data", "output": str(output_dir)}
    if "global" in sections:
        config["global"] = {"seed": 1, "ntomos": 1}
    if "sample" in sections:
        config["sample"] = {}
    if "render" in sections:
        config["render"] = {"v_size": 10.0, "outputs": ["density"]}
    path.write_text(yaml.safe_dump(config))


_USAGE = (
    "usage: polnet [-h] [--version] {simulate,render,run} config [options]"
)


class TestTopLevelHelp:
    """``polnet -h`` documents the arguments of every subcommand."""

    @pytest.mark.parametrize("flag", ["-h", "--help"])
    def test_help_lists_every_argument_of_every_subcommand(self, flag, capsys):
        with pytest.raises(SystemExit) as exc:
            cli.app([flag])
        assert exc.value.code == 0
        out = capsys.readouterr().out

        assert out.startswith(_USAGE + "\n")
        subparsers = next(
            action
            for action in cli._build_parser()._actions
            if isinstance(action.choices, dict)
        )
        assert set(subparsers.choices) == {"simulate", "render", "run"}
        documented = set(out.replace(",", " ").split())
        for subparser in subparsers.choices.values():
            for action in subparser._actions:
                for name in action.option_strings or [action.dest]:
                    assert name in documented

    def test_version_exits_0(self, capsys):
        with pytest.raises(SystemExit) as exc:
            cli.app(["--version"])
        assert exc.value.code == 0
        assert capsys.readouterr().out.startswith("polnet ")


class TestUsageError:
    """A malformed command line exits 2 after the usage line and the error."""

    @pytest.mark.parametrize(
        "argv",
        [
            [],
            ["config.yaml"],
            ["simulate"],
            ["simulate", "config.yaml", "--no-such-flag"],
        ],
    )
    def test_exits_2_and_prints_the_command_form(self, argv, capsys):
        with pytest.raises(SystemExit) as exc:
            cli.app(argv)

        assert exc.value.code == 2
        err = capsys.readouterr().err
        assert err.startswith("usage: polnet ")
        assert "polnet: error: " in err or "polnet simulate: error: " in err

    def test_config_without_a_command_shows_the_full_form(self, capsys):
        with pytest.raises(SystemExit):
            cli.app(["config.yaml"])

        err = capsys.readouterr().err
        assert err.startswith(_USAGE + "\n")
        assert "invalid choice: 'config.yaml'" in err


class TestSimulate:
    """``polnet simulate`` parsing and dispatch to ``pipeline.gen_tomos``."""

    def test_reaches_gen_tomos_with_overrides(self, tmp_path, monkeypatch):
        config_path = tmp_path / "cfg.yaml"
        _write_config(
            config_path, tmp_path / "out", ("folders", "global", "sample")
        )

        captured = {}

        def fake_gen_tomos(config, export_csv=False):
            captured["config"] = config
            captured["export_csv"] = export_csv

        monkeypatch.setattr(cli, "gen_tomos", fake_gen_tomos)

        rc = cli.app(["simulate", str(config_path), "-s", "7", "-n", "3"])

        assert rc == 0
        assert captured["config"]["global"]["seed"] == 7
        assert captured["config"]["global"]["ntomos"] == 3
        assert captured["export_csv"] is False

    def test_export_csv_reaches_gen_tomos(self, tmp_path, monkeypatch):
        config_path = tmp_path / "cfg.yaml"
        _write_config(
            config_path, tmp_path / "out", ("folders", "global", "sample")
        )

        captured = {}
        monkeypatch.setattr(
            cli,
            "gen_tomos",
            lambda config, export_csv=False: captured.update(
                export_csv=export_csv
            ),
        )

        rc = cli.app(["simulate", str(config_path), "--export-csv"])

        assert rc == 0
        assert captured["export_csv"] is True

    def test_missing_config_file_returns_1(self, tmp_path, capsys):
        rc = cli.app(["simulate", str(tmp_path / "nope.yaml")])

        assert rc == 1
        assert "does not exist" in capsys.readouterr().err

    def test_missing_sample_section_returns_1(self, tmp_path, capsys):
        config_path = tmp_path / "cfg.yaml"
        _write_config(config_path, tmp_path / "out", ("folders", "global"))

        rc = cli.app(["simulate", str(config_path)])

        assert rc == 1
        assert "sample" in capsys.readouterr().err


_VALID_YAML = """\
folders:
    input: IN
    output: OUT
global:
    ntomos: 1
    seed: 1
sample:
    voi_shape: [10, 10, 10]
render:
    v_size: 10.0
"""


def _without_section(section: str) -> str:
    """Return ``_VALID_YAML`` without one of its sections."""
    kept = []
    skipping = False
    for line in _VALID_YAML.splitlines(keepends=True):
        if not line.startswith(" "):
            skipping = line.startswith(f"{section}:")
        if not skipping:
            kept.append(line)
    assert len(kept) < len(_VALID_YAML.splitlines())
    return "".join(kept)


class TestConfigFileErrors:
    """A config file PyYAML or the section check refuses exits 1.

    Each case gives one line on stderr that names the file (and the
    line, when there is one) and raises nothing; no stage is reached.
    """

    @pytest.fixture
    def run_command(self, tmp_path, monkeypatch, capsys):
        """Write ``text`` as the config and return ``(rc, stderr)``."""
        reached = []
        monkeypatch.setattr(
            cli,
            "gen_tomos",
            lambda config, export_csv=False: reached.append(1),
        )
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: reached.append(2),
        )

        def _run(text, command="run"):
            config_path = tmp_path / "scene.yaml"
            config_path.write_text(
                text.replace("OUT", str(tmp_path / "out")).replace(
                    "IN", str(tmp_path)
                )
            )
            rc = cli.app([command, str(config_path)])
            err = capsys.readouterr().err
            assert not reached
            assert "Traceback" not in err
            assert err.count("\n") == 1
            assert err.startswith("Error: ")
            assert str(config_path) in err
            return rc, err

        return _run

    def test_valid_file_reaches_the_stages(
        self, tmp_path, monkeypatch, capsys
    ):
        """The text the cases below break is accepted as it is."""
        reached = []
        monkeypatch.setattr(
            cli,
            "gen_tomos",
            lambda config, export_csv=False: reached.append(1),
        )
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: reached.append(2),
        )
        config_path = tmp_path / "scene.yaml"
        config_path.write_text(
            _VALID_YAML.replace("OUT", str(tmp_path / "out")).replace(
                "IN", str(tmp_path)
            )
        )

        assert cli.app(["run", str(config_path)]) == 0
        assert reached == [1, 2]
        assert capsys.readouterr().err == ""

    @pytest.mark.parametrize("command", ["simulate", "render", "run"])
    def test_unclosed_bracket_gives_line_and_column(
        self, run_command, command
    ):
        """A flow sequence left open: where it broke and where it began."""
        text = _VALID_YAML.replace("[10, 10, 10]", "[10, 10, 10")

        rc, err = run_command(text, command)

        assert rc == 1
        # where the parser gave up (the colon of "render:") ...
        assert "is not valid YAML at line 9, column 7:" in err
        # ... and the bracket that was left open
        assert "starts at line 8, column 16" in err

    def test_tab_indentation_gives_line_and_column(self, run_command):
        """A tab that indents a key: the line, and that YAML wants spaces."""
        text = _VALID_YAML.replace("    ntomos", "\tntomos")

        rc, err = run_command(text)

        assert rc == 1
        assert "is not valid YAML at line 5, column 1:" in err
        assert "spaces, not tabs" in err

    @pytest.mark.parametrize("text", ["", "# only a comment\n"])
    def test_empty_file(self, run_command, text):
        """A file with no YAML content at all."""
        rc, err = run_command(text)

        assert rc == 1
        assert "is empty" in err

    @pytest.mark.parametrize(
        "text, kind",
        [("- folders\n- global\n", "a list"), ("folders\n", "'folders'")],
    )
    def test_top_level_is_not_a_mapping(self, run_command, text, kind):
        """A list or a bare word where the sections should be."""
        rc, err = run_command(text)

        assert rc == 1
        assert "must hold sections" in err
        assert kind in err

    @pytest.mark.parametrize(
        "section, line", [("folders", 1), ("global", 4), ("sample", 7)]
    )
    def test_section_written_as_a_list(self, run_command, section, line):
        """A required section whose keys are ``- key: value`` items."""
        lines = _VALID_YAML.splitlines(keepends=True)
        end = next(
            (
                i
                for i in range(line, len(lines))
                if not lines[i].startswith(" ")
            ),
            len(lines),
        )
        for i in range(line, end):
            lines[i] = "    - " + lines[i].lstrip()

        rc, err = run_command("".join(lines))

        assert rc == 1
        assert f"Section '{section}' of " in err
        assert f"(line {line})" in err
        assert "a list" in err

    @pytest.mark.parametrize("command", ["simulate", "render", "run"])
    def test_folders_without_output_names_the_file(self, run_command, command):
        """``folders:`` with ``input`` but no ``output`` key."""
        text = _VALID_YAML.replace("    output: OUT\n", "")
        assert "output" not in text

        rc, err = run_command(text, command)

        assert rc == 1
        assert "has no 'output' key in its 'folders' section." in err
        assert err.startswith("Error: Configuration file ")
        assert "Config missing" not in err

    @pytest.mark.parametrize("command", ["simulate", "render", "run"])
    @pytest.mark.parametrize("value", ["", " ~", " null", "  # set me"])
    def test_folders_with_empty_output_names_the_file(
        self, run_command, command, value
    ):
        """``output:`` left empty is reported like a missing key."""
        text = _VALID_YAML.replace(
            "    output: OUT\n", f"    output:{value}\n"
        )
        assert yaml.safe_load(text)["folders"]["output"] is None

        rc, err = run_command(text, command)

        assert rc == 1
        assert "has no 'output' key in its 'folders' section." in err
        assert err.startswith("Error: Configuration file ")

    def test_empty_section(self, run_command):
        """``folders:`` with nothing under it."""
        text = _VALID_YAML.replace("    input: IN\n    output: OUT\n", "")

        rc, err = run_command(text)

        assert rc == 1
        assert "Section 'folders' of " in err
        assert "(line 1) is empty" in err

    @pytest.mark.parametrize(
        "command, section",
        [
            ("simulate", "folders"),
            ("simulate", "global"),
            ("simulate", "sample"),
            ("render", "folders"),
            ("render", "render"),
            ("run", "sample"),
            ("run", "render"),
        ],
    )
    def test_missing_section_names_the_file(
        self, run_command, tmp_path, command, section
    ):
        """A section the command requires is not in the file."""
        rc, err = run_command(_without_section(section), command)

        assert rc == 1
        assert err == (
            f"Error: Configuration file {tmp_path / 'scene.yaml'} has no "
            f"'{section}' section.\n"
        )

    @pytest.mark.parametrize(
        "body, kind",
        [
            ("\n    - seed: 1\n", "a list ('- item' lines)"),
            (" [1, 2]\n", "a list ('- item' lines)"),
            (" 7\n", "the single value 7"),
        ],
    )
    def test_global_written_as_a_list_in_render(self, run_command, body, kind):
        """``polnet render`` reads ``global.seed`` when ``global`` is there."""
        text = _VALID_YAML.replace(
            "global:\n    ntomos: 1\n    seed: 1\n", "global:" + body
        )

        rc, err = run_command(text, "render")

        assert rc == 1
        assert "Section 'global' of " in err
        assert "(line 4) must hold 'key: value' lines" in err
        assert kind in err
        assert "has no attribute" not in err

    def test_empty_global_in_render(self, run_command):
        """``global:`` with nothing under it, in ``polnet render``."""
        text = _VALID_YAML.replace("    ntomos: 1\n    seed: 1\n", "")

        rc, err = run_command(text, "render")

        assert rc == 1
        assert "Section 'global' of " in err
        assert "(line 4) is empty" in err

    def test_global_as_a_list_with_the_real_render_stage(
        self, tmp_path, capsys
    ):
        """The case that ended in "'list' object has no attribute 'get'"."""
        config_path = tmp_path / "scene.yaml"
        config_path.write_text(
            _VALID_YAML.replace("OUT", str(tmp_path / "out"))
            .replace("IN", str(REPO_ROOT / "data"))
            .replace("    ntomos: 1\n    seed: 1\n", "    - seed: 1\n")
        )

        rc = cli.app(["render", str(config_path)])

        err = capsys.readouterr().err
        assert rc == 1
        assert err.startswith(f"Error: Section 'global' of {config_path}")
        assert "has no attribute" not in err
        log = tmp_path / "out" / "polnet.log"
        assert not log.exists() or "has no attribute" not in log.read_text()

    def test_render_without_a_global_section_runs(self, tmp_path, monkeypatch):
        """``global`` is optional for ``polnet render``."""
        reached = []
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: reached.append(2),
        )
        config_path = tmp_path / "scene.yaml"
        config_path.write_text(
            _without_section("global")
            .replace("OUT", str(tmp_path / "out"))
            .replace("IN", str(tmp_path))
        )

        assert cli.app(["render", str(config_path)]) == 0
        assert reached == [2]

    def test_section_that_a_command_does_not_need_is_not_checked(
        self, tmp_path, monkeypatch
    ):
        """``polnet render`` does not read ``sample``: a list there passes."""
        reached = []
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: reached.append(2),
        )
        config_path = tmp_path / "scene.yaml"
        config_path.write_text(
            _VALID_YAML.replace("OUT", str(tmp_path / "out")).replace(
                "    voi_shape:", "    - voi_shape:"
            )
        )

        assert cli.app(["render", str(config_path)]) == 0
        assert reached == [2]


class TestPipelineErrorText:
    """The message of a ``KeyError`` is logged as it was written.

    ``str()`` of a ``KeyError`` puts its message between quotes, which
    showed in the log: ``Pipeline failed: "Config missing 'ntomos' in
    'global' section."``.
    """

    MESSAGE = "Config missing 'ntomos' in 'global' section."

    @pytest.mark.parametrize(
        "error, text",
        [
            (KeyError(MESSAGE), MESSAGE),
            (KeyError("MMER_ISO"), "MMER_ISO"),
            (KeyError(3), "3"),
            (KeyError("a", "b"), "('a', 'b')"),
            (KeyError(), ""),
            (ValueError(MESSAGE), MESSAGE),
            (FileNotFoundError("Data path /x does not exist."), None),
        ],
    )
    def test_error_text(self, error, text):
        """Only a ``KeyError`` with one text argument is unwrapped."""
        expected = str(error) if text is None else text
        # pylint: disable-next=protected-access
        assert cli._error_text(error) == expected

    @pytest.mark.parametrize(
        "command, stage, prefix",
        [
            ("simulate", "gen_tomos", "Pipeline failed: "),
            ("render", "render_tomos", "Render pipeline failed: "),
            ("run", "check_render", "Pipeline failed: "),
        ],
    )
    def test_key_error_of_a_stage_is_logged_without_quotes(
        self, tmp_path, monkeypatch, command, stage, prefix
    ):
        """Each command logs the message, not its ``repr``."""

        def fail(*args, **kwargs):
            raise KeyError(self.MESSAGE)

        monkeypatch.setattr(cli, stage, fail)
        config_path = tmp_path / "cfg.yaml"
        _write_config(
            config_path,
            tmp_path / "out",
            ("folders", "global", "sample", "render"),
        )

        assert cli.app([command, str(config_path)]) == 1

        log = (tmp_path / "out" / "polnet.log").read_text()
        assert f"| {prefix}{self.MESSAGE}\n" in log
        # (the traceback, logged below it at debug level, keeps the repr)
        assert 'failed: "' not in log

    def test_missing_ntomos_with_the_real_sample_stage(self, tmp_path):
        """``global`` without ``ntomos``: the real ``gen_tomos`` message."""
        config = {
            "folders": {"root": str(tmp_path), "input": ".", "output": "out"},
            "global": {"seed": 1},
            "sample": {"voi_shape": [10, 10, 10]},
        }
        config_path = tmp_path / "cfg.yaml"
        config_path.write_text(yaml.safe_dump(config))

        assert cli.app(["simulate", str(config_path)]) == 1

        log = (tmp_path / "out" / "polnet.log").read_text()
        assert f"| Pipeline failed: {self.MESSAGE}\n" in log
        # (the traceback, logged below it at debug level, keeps the repr)
        assert 'failed: "' not in log


class TestPythonCallersKeepTheirText:
    """``gen_tomos`` and ``render_tomos`` have no file to name.

    The command line names the configuration file when ``folders`` has
    no ``output``; a Python caller hands over a dict, and the error of
    the two functions keeps its text.
    """

    MESSAGE = "Config missing 'output' path in 'folders' section."

    @pytest.mark.parametrize(
        "stage, arguments", [(gen_tomos, ()), (render_tomos, ({},))]
    )
    def test_folders_without_output(self, tmp_path, stage, arguments):
        """A ``KeyError`` with the old text, from either stage."""
        config = {
            "folders": {"root": str(tmp_path), "input": "."},
            "global": {"ntomos": 1, "seed": 1},
            "sample": {"voi_shape": [10, 10, 10]},
            "render": {"v_size": 10.0},
        }

        with pytest.raises(KeyError) as raised:
            stage(config, *arguments)

        assert raised.value.args == (self.MESSAGE,)

    @pytest.mark.parametrize(
        "stage, arguments", [(gen_tomos, ()), (render_tomos, ({},))]
    )
    def test_folders_with_empty_output(self, tmp_path, stage, arguments):
        """``output`` set to ``None`` is the same ``KeyError``."""
        config = {
            "folders": {"root": str(tmp_path), "input": ".", "output": None},
            "global": {"ntomos": 1, "seed": 1},
            "sample": {"voi_shape": [10, 10, 10]},
            "render": {"v_size": 10.0},
        }

        with pytest.raises(KeyError) as raised:
            stage(config, *arguments)

        assert raised.value.args == (self.MESSAGE,)


class TestRender:
    """``polnet render`` parsing and dispatch to ``pipeline.render_tomos``."""

    def test_overrides_and_tomo_are_parsed(self, tmp_path, monkeypatch):
        config_path = tmp_path / "cfg.yaml"
        _write_config(config_path, tmp_path / "out", ("folders", "render"))

        captured = {}

        def fake_render_tomos(config, overrides, tomo):
            captured["overrides"] = overrides
            captured["tomo"] = tomo

        monkeypatch.setattr(cli, "render_tomos", fake_render_tomos)

        rc = cli.app(
            [
                "render",
                str(config_path),
                "--v-size",
                "4",
                "--outputs",
                "density,labels",
                "--device",
                "cpu",
                "--label-occupancy",
                "0.3",
                "--supersample",
                "2",
                "--supersample-taper",
                "0.8",
                "--tomo",
                "2",
            ]
        )

        assert rc == 0
        assert captured["overrides"] == {
            "v_size": 4.0,
            "outputs": ["density", "labels"],
            "device": "cpu",
            "label_occupancy": 0.3,
            "supersample": 2,
            "supersample_taper": 0.8,
        }
        assert captured["tomo"] == 2

    def test_no_overrides_gives_empty_dict_and_tomo_none(
        self, tmp_path, monkeypatch
    ):
        config_path = tmp_path / "cfg.yaml"
        _write_config(config_path, tmp_path / "out", ("folders", "render"))

        captured = {}

        def fake_render_tomos(config, overrides, tomo):
            captured["overrides"] = overrides
            captured["tomo"] = tomo

        monkeypatch.setattr(cli, "render_tomos", fake_render_tomos)

        rc = cli.app(["render", str(config_path)])

        assert rc == 0
        assert captured["overrides"] == {}
        assert captured["tomo"] is None

    def test_missing_render_section_returns_1(self, tmp_path, capsys):
        config_path = tmp_path / "cfg.yaml"
        _write_config(config_path, tmp_path / "out", ("folders",))

        rc = cli.app(["render", str(config_path)])

        assert rc == 1
        assert "render" in capsys.readouterr().err


class TestRun:
    """``polnet run``: ``check_render``, ``gen_tomos``, ``render_tomos``."""

    def test_checks_the_render_then_calls_gen_tomos_then_render_tomos(
        self, tmp_path, monkeypatch
    ):
        """The three calls come in this order, with the CLI overrides."""
        config_path = tmp_path / "cfg.yaml"
        _write_config(
            config_path,
            tmp_path / "out",
            ("folders", "global", "sample", "render"),
        )

        order = []

        def fake_check_render(config, overrides):
            order.append("check_render")
            assert overrides == {"device": "cpu"}
            return RenderConfig.from_dict(config["render"], overrides)

        def fake_gen_tomos(config, export_csv=False):
            order.append("gen_tomos")

        def fake_render_tomos(config, overrides, tomo):
            order.append("render_tomos")
            assert tomo is None

        monkeypatch.setattr(cli, "check_render", fake_check_render)
        monkeypatch.setattr(cli, "gen_tomos", fake_gen_tomos)
        monkeypatch.setattr(cli, "render_tomos", fake_render_tomos)

        rc = cli.app(["run", str(config_path), "--device", "cpu"])

        assert rc == 0
        assert order == ["check_render", "gen_tomos", "render_tomos"]

    def test_no_tomo_flag_on_run_parser(self, tmp_path):
        config_path = tmp_path / "cfg.yaml"
        _write_config(
            config_path,
            tmp_path / "out",
            ("folders", "global", "sample", "render"),
        )

        with pytest.raises(SystemExit):
            cli.app(["run", str(config_path), "--tomo", "1"])


class TestRunChecksTheRenderFirst:
    """A render that cannot start stops ``polnet run`` before sampling.

    ``pipeline.check_render`` is the real one; the two stages are
    replaced by recorders, so a test fails if the sample stage is
    reached. The error is the one the render stage itself would give.
    """

    @pytest.fixture
    def run(self, tmp_path, monkeypatch):
        """Run ``polnet run`` on a config; return ``(rc, stages, log)``."""
        stages = []
        monkeypatch.setattr(
            cli,
            "gen_tomos",
            lambda config, export_csv=False: stages.append("gen_tomos"),
        )
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: stages.append("render_tomos"),
        )
        data_dir = tmp_path / "data"
        (data_dir / "in_tem").mkdir(parents=True)
        out_dir = tmp_path / "out"

        def _run(render, *flags):
            config = {
                "folders": {
                    "root": str(tmp_path),
                    "input": "data",
                    "output": "out",
                },
                "global": {"seed": 1, "ntomos": 1},
                "sample": {},
                "render": render,
            }
            config_path = tmp_path / "cfg.yaml"
            config_path.write_text(yaml.safe_dump(config))
            rc = cli.app(["run", str(config_path), *flags])
            return rc, stages, (out_dir / "polnet.log").read_text()

        return _run

    def test_valid_render_section_reaches_both_stages(self, run):
        """Nothing to refuse: the run goes on as before."""
        rc, stages, log = run({"v_size": 10.0, "device": "cpu"})

        assert rc == 0
        assert stages == ["gen_tomos", "render_tomos"]
        assert "Pipeline failed" not in log

    def test_unknown_render_key(self, run):
        """A misspelled key (``output`` for ``outputs``)."""
        rc, stages, log = run({"v_size": 10.0, "output": ["density"]})

        assert rc == 1
        assert not stages
        assert (
            "Pipeline failed: unknown key(s) in the 'render' section: "
            "output (did you mean outputs?)"
        ) in log

    def test_value_out_of_range(self, run):
        """A value ``RenderConfig.validate`` refuses."""
        rc, stages, log = run({"v_size": 10.0, "label_occupancy": 1.5})

        assert rc == 1
        assert not stages
        assert "Pipeline failed: label_occupancy must be in (0, 1]" in log

    def test_cuda_asked_for_without_a_cuda_device(self, run, monkeypatch):
        """``device: cuda`` on a machine where torch sees no CUDA device."""
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)

        rc, stages, log = run({"v_size": 10.0, "device": "cuda"})

        assert rc == 1
        assert not stages
        assert "Pipeline failed: render device 'cuda:0' was requested" in log
        assert "torch sees no CUDA device" in log

    def test_device_flag_is_checked_not_the_key_it_replaces(
        self, run, monkeypatch
    ):
        """``--device`` replaces ``render.device`` before the check."""
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)

        rc, stages, _ = run(
            {"v_size": 10.0, "device": "cuda"}, "--device", "cpu"
        )
        assert rc == 0
        assert stages == ["gen_tomos", "render_tomos"]

        del stages[:]
        rc, stages, log = run(
            {"v_size": 10.0, "device": "cpu"}, "--device", "cuda"
        )
        assert rc == 1
        assert not stages
        assert "torch sees no CUDA device" in log

    @pytest.mark.parametrize(
        "outputs, with_tem",
        [
            (["density"], False),
            (["density", "labels", "instances"], False),
            (["density", "labels"], True),
            (["density", "mics"], True),
        ],
        ids=["density", "all volumes", "tem key unused", "mics without rec"],
    )
    def test_no_reconstruction_passes_without_imod(
        self, run, tmp_path, monkeypatch, outputs, with_tem
    ):
        """IMOD is looked for only when ``rec`` is rendered."""
        monkeypatch.setenv("PATH", str(tmp_path / "no_programs_here"))
        assert shutil.which("tilt") is None
        render = {"v_size": 10.0, "outputs": outputs, "device": "cpu"}
        if with_tem:
            shutil.copy(
                REPO_ROOT / "data" / "in_tem" / "default.tem",
                tmp_path / "data" / "in_tem" / "default.tem",
            )
            render["tem"] = "in_tem/default.tem"

        rc, stages, log = run(render)

        assert rc == 0
        assert stages == ["gen_tomos", "render_tomos"]
        assert "Pipeline failed" not in log

    def test_reconstruction_without_imod_stops_before_sampling(
        self, run, tmp_path, monkeypatch
    ):
        """The other side: ``rec`` needs IMOD and says so at once."""
        monkeypatch.setenv("PATH", str(tmp_path / "no_programs_here"))
        shutil.copy(
            REPO_ROOT / "data" / "in_tem" / "default.tem",
            tmp_path / "data" / "in_tem" / "default.tem",
        )

        rc, stages, log = run(
            {
                "v_size": 10.0,
                "outputs": ["density", "mics", "rec"],
                "device": "cpu",
                "tem": "in_tem/default.tem",
            }
        )

        assert rc == 1
        assert not stages
        assert "Pipeline failed: IMOD 'tilt' not on PATH" in log

    @pytest.mark.parametrize("flags", [(), ("--device", "auto")])
    def test_device_auto_without_a_usable_gpu_passes(
        self, run, monkeypatch, flags
    ):
        """``auto`` falls back to the CPU: nothing to refuse."""
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
        device = "cuda" if flags else "auto"

        rc, stages, log = run({"v_size": 10.0, "device": device}, *flags)

        assert rc == 0
        assert stages == ["gen_tomos", "render_tomos"]
        assert "Pipeline failed" not in log

    def test_tem_file_that_does_not_exist(self, run):
        """A ``render.tem`` path with no file behind it."""
        rc, stages, log = run(
            {
                "v_size": 10.0,
                "outputs": ["density", "mics"],
                "tem": "in_tem/nope.tem",
            }
        )

        assert rc == 1
        assert not stages
        assert "Pipeline failed: the .tem file " in log
        assert "in_tem/nope.tem (key 'tem' of the render section)" in log

    def test_tem_file_without_a_required_key(self, run, tmp_path):
        """The shipped ``.tem`` file with its ``DEFOCUS_A`` line removed."""
        lines = (REPO_ROOT / "data" / "in_tem" / "default.tem").read_text()
        kept = [
            line
            for line in lines.splitlines(keepends=True)
            if not line.startswith("DEFOCUS_A")
        ]
        assert len(kept) == len(lines.splitlines()) - 1
        (tmp_path / "data" / "in_tem" / "no_defocus.tem").write_text(
            "".join(kept)
        )

        rc, stages, log = run(
            {
                "v_size": 10.0,
                "outputs": ["density", "mics"],
                "tem": "in_tem/no_defocus.tem",
            }
        )

        assert rc == 1
        assert not stages
        assert "Missing required .tem key(s): DEFOCUS_A" in log


_SAMPLE_FILES = (
    "tomo_{i:03d}_motifs.parquet",
    "tomo_{i:03d}_sidecar.json",
    "tomo_{i:03d}_band_001.mrc",
    "tomo_{i:03d}_mbs.vtp",
)


def _render_files(
    index: int, v_tag: str, kinds: tuple[str, ...] = ("den", "lbl")
) -> list[str]:
    """Return the names a render at ``v_tag`` A leaves in ``TomoNNN``.

    The volumes of ``kinds`` (density and labels by default) and the
    render record.
    """
    return [f"tomo_{index:03d}_{kind}_{v_tag}A.mrc" for kind in kinds] + [
        f"tomo_{index:03d}_render_{v_tag}A.json"
    ]


class TestStaleRenderWarning:
    """Renders of an earlier scene in the folder a run writes into.

    The sample stage replaces the scene and leaves the render files, so
    ``simulate`` warns about all of them and ``run`` about those it
    does not write again: another voxel size, an output it does not
    render, a ``tem_<v>A`` folder it does not use. The stages are
    recorders: the warning must not stop the run.
    """

    @pytest.fixture
    def scene(self, tmp_path, monkeypatch):
        """Return ``fill(index, *v_tags)`` and ``run(command, *flags)``.

        ``fill`` writes the sample files of ``TomoNNN`` and, for each
        voxel size, the render files of ``kinds`` (density and labels
        by default) and the ``tem_<v>A`` folder; ``run`` returns
        ``(rc, stages, warnings)``, the warnings being the WARNING
        lines of ``polnet.log``. The config renders ``density`` at
        10 A.
        """
        stages = []
        monkeypatch.setattr(
            cli,
            "gen_tomos",
            lambda config, export_csv=False: stages.append("gen_tomos"),
        )
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: stages.append("render_tomos"),
        )
        out_dir = tmp_path / "out"
        (tmp_path / "in_tem").mkdir()
        shutil.copy(
            REPO_ROOT / "data" / "in_tem" / "default.tem",
            tmp_path / "in_tem" / "default.tem",
        )
        config = {
            "folders": {"root": str(tmp_path), "input": ".", "output": "out"},
            "global": {"seed": 1, "ntomos": 1},
            "sample": {},
            "render": {
                "v_size": 10.0,
                "device": "cpu",
                "tem": "in_tem/default.tem",
            },
        }
        config_path = tmp_path / "cfg.yaml"
        config_path.write_text(yaml.safe_dump(config))

        def fill(index, *v_tags, kinds=("den", "lbl"), tem=True):
            tomo_dir = out_dir / f"Tomo{index:03d}"
            tomo_dir.mkdir(parents=True, exist_ok=True)
            for name in _SAMPLE_FILES:
                (tomo_dir / name.format(i=index)).write_text("")
            for v_tag in v_tags:
                for name in _render_files(index, v_tag, kinds):
                    (tomo_dir / name).write_text("")
                if tem:
                    (tomo_dir / f"tem_{v_tag}A").mkdir(exist_ok=True)

        def run(command, *flags):
            del stages[:]
            log_path = out_dir / "polnet.log"
            if log_path.exists():
                log_path.unlink()
            rc = cli.app([command, str(config_path), *flags])
            warnings = [
                line
                for line in log_path.read_text().splitlines()
                if "| WARNING " in line
            ]
            return rc, list(stages), warnings

        return fill, run

    def test_simulate_into_a_folder_with_a_render_warns_once(self, scene):
        """Every render file is named; the sample files are not."""
        fill, run = scene
        fill(1, "5")

        rc, stages, warnings = run("simulate")

        assert rc == 0
        assert stages == ["gen_tomos"]
        assert len(warnings) == 1
        assert "holds render outputs of an earlier scene" in warnings[0]
        assert "Tomo001: " in warnings[0]
        for name in _render_files(1, "5"):
            assert name in warnings[0]
        assert "tem_5A/" in warnings[0]
        for name in _SAMPLE_FILES:
            assert name.format(i=1) not in warnings[0]
        assert "polnet render" in warnings[0]
        assert "folders.output" in warnings[0]

    def test_simulate_into_a_fresh_folder_does_not_warn(self, scene):
        """No output folder yet."""
        _, run = scene

        rc, stages, warnings = run("simulate")

        assert (rc, stages, warnings) == (0, ["gen_tomos"], [])

    def test_simulate_again_without_a_render_does_not_warn(self, scene):
        """Only the sample files of an earlier ``simulate`` are there."""
        fill, run = scene
        fill(1)

        rc, stages, warnings = run("simulate")

        assert (rc, stages, warnings) == (0, ["gen_tomos"], [])

    def test_only_the_folders_the_run_writes_are_looked_at(self, scene):
        """``Tomo002`` matters with ``-n 2``, not with one tomogram."""
        fill, run = scene
        fill(1)
        fill(2, "5")

        assert run("simulate")[2] == []

        rc, stages, warnings = run("simulate", "-n", "2")
        assert (rc, stages) == (0, ["gen_tomos"])
        assert len(warnings) == 1
        assert "Tomo002: " in warnings[0]
        assert "Tomo001" not in warnings[0]

    def test_many_folders_give_one_warning(self, scene):
        """Three folders are listed and the rest counted."""
        fill, run = scene
        for index in range(1, 6):
            fill(index, "5")

        rc, _, warnings = run("simulate", "-n", "5")

        assert rc == 0
        assert len(warnings) == 1
        assert "Tomo003: " in warnings[0]
        assert "Tomo004" not in warnings[0]
        assert "and 2 more tomogram folder(s)" in warnings[0]

    def test_run_again_with_the_same_outputs_does_not_warn(self, scene):
        """``polnet run`` twice: the second replaces what the first wrote."""
        fill, run = scene
        fill(1, "10", kinds=("den",), tem=False)

        rc, stages, warnings = run("run")

        assert (rc, stages) == (0, ["gen_tomos", "render_tomos"])
        assert not warnings

    def test_run_again_with_a_tilt_series_does_not_warn(self, scene):
        """``mics`` twice: the ``tem_10A`` folder is rewritten too."""
        fill, run = scene
        fill(1, "10", kinds=("den", "mics"))

        rc, stages, warnings = run("run", "--outputs", "density,mics")

        assert (rc, stages) == (0, ["gen_tomos", "render_tomos"])
        assert not warnings

    def test_run_with_a_tilt_series_warns_about_an_old_reconstruction(
        self, scene
    ):
        """``mics`` without ``rec``: the old ``rec`` volume is left behind."""
        fill, run = scene
        fill(1, "10", kinds=("den", "mics", "rec"))

        rc, _, warnings = run("run", "--outputs", "density,mics")

        assert rc == 0
        assert len(warnings) == 1
        assert "(Tomo001: tomo_001_rec_10A.mrc)" in warnings[0]
        assert "renders only density, mics at 10 A" in warnings[0]

    def test_run_warns_about_the_other_voxel_sizes(self, scene):
        """Renders at 5 and 10 A are there; the run renders at 10 A."""
        fill, run = scene
        fill(1, "5", kinds=("den", "lbl"))
        fill(1, "10", kinds=("den",), tem=False)

        rc, stages, warnings = run("run")

        assert (rc, stages) == (0, ["gen_tomos", "render_tomos"])
        assert len(warnings) == 1
        assert "that this run does not write again" in warnings[0]
        assert "renders only density at 10 A" in warnings[0]
        for name in _render_files(1, "5"):
            assert name in warnings[0]
        assert "tem_5A/" in warnings[0]
        for name in _render_files(1, "10", ("den",)):
            assert name not in warnings[0]
        assert "polnet render, with --v-size and --outputs" in warnings[0]

    def test_run_warns_about_outputs_it_does_not_render(self, scene):
        """Old labels at 10 A while only ``density`` is rendered now."""
        fill, run = scene
        fill(1, "10", kinds=("den", "lbl", "inst"), tem=False)

        rc, stages, warnings = run("run")

        assert (rc, stages) == (0, ["gen_tomos", "render_tomos"])
        assert len(warnings) == 1
        assert "Tomo001: tomo_001_inst_10A.mrc, tomo_001_lbl_10A.mrc)" in (
            warnings[0]
        )
        assert "tomo_001_den_10A.mrc" not in warnings[0]
        assert "tomo_001_render_10A.json" not in warnings[0]

    def test_run_warns_about_a_tem_folder_it_does_not_use(self, scene):
        """An old tilt series at 10 A while no ``mics`` is rendered now."""
        fill, run = scene
        fill(1, "10", kinds=("den", "mics", "rec"))

        rc, _, warnings = run("run")

        assert rc == 0
        assert len(warnings) == 1
        assert (
            "Tomo001: tem_10A/, tomo_001_mics_10A.mrc, tomo_001_rec_10A.mrc)"
        ) in warnings[0]

    def test_run_takes_the_outputs_of_the_command_line(self, scene):
        """With ``--outputs density,labels`` the old labels are rewritten."""
        fill, run = scene
        fill(1, "10", kinds=("den", "lbl"), tem=False)

        assert len(run("run")[2]) == 1
        rc, _, warnings = run("run", "--outputs", "density,labels")

        assert rc == 0
        assert not warnings

    def test_run_takes_the_voxel_size_of_the_command_line(self, scene):
        """With ``--v-size 5`` the 10 A files are the ones left behind."""
        fill, run = scene
        fill(1, "5", "10", kinds=("den",), tem=False)

        rc, _, warnings = run("run", "--v-size", "5")

        assert rc == 0
        assert len(warnings) == 1
        assert "renders only density at 5 A" in warnings[0]
        for name in _render_files(1, "10", ("den",)):
            assert name in warnings[0]
        for name in _render_files(1, "5", ("den",)):
            assert name not in warnings[0]

    def test_run_gives_one_warning_for_every_kind_of_leftover(self, scene):
        """Another size, another output and a tem folder: one line."""
        fill, run = scene
        fill(1, "5")
        fill(1, "10", kinds=("den", "lbl"))
        fill(2, "7.5", kinds=("den",), tem=False)

        rc, stages, warnings = run("run", "-n", "2")

        assert (rc, stages) == (0, ["gen_tomos", "render_tomos"])
        assert len(warnings) == 1
        for name in (
            "tem_5A/",
            "tomo_001_den_5A.mrc",
            "tomo_001_render_5A.json",
            "tem_10A/",
            "tomo_001_lbl_10A.mrc",
            "Tomo002: tomo_002_den_7.5A.mrc, tomo_002_render_7.5A.json",
        ):
            assert name in warnings[0]
        assert "tomo_001_den_10A.mrc" not in warnings[0]

    def test_render_alone_does_not_warn(self, scene):
        """``polnet render`` keeps the scene: nothing goes stale."""
        fill, run = scene
        fill(1, "5", "10")

        rc, stages, warnings = run("render")

        assert (rc, stages, warnings) == (0, ["render_tomos"], [])


class TestSaveConfigCopy:
    """The config copy ends with a comment recording the command line.

    The recorded line is ``"polnet " + " ".join(argv)``.
    """

    def test_config_copy_ends_with_verbatim_argv_line(
        self, tmp_path, monkeypatch
    ):
        config_path = tmp_path / "cfg.yaml"
        out_dir = tmp_path / "out"
        _write_config(config_path, out_dir, ("folders", "global", "sample"))

        monkeypatch.setattr(
            cli, "gen_tomos", lambda config, export_csv=False: None
        )

        argv = ["simulate", str(config_path), "-v"]
        rc = cli.app(argv)

        assert rc == 0
        saved_text = (out_dir / config_path.name).read_text()
        assert saved_text.endswith(
            f"#   polnet {' '.join(argv)}\n"
            "# ---------------------------------------------------------\n"
        )

    def test_simulate_from_a_config_inside_the_output_folder(
        self, tmp_path, monkeypatch
    ):
        """The copy would be the file itself: nothing is copied."""
        out_dir = tmp_path / "out"
        out_dir.mkdir()
        config_path = out_dir / "scene.yaml"
        _write_config(config_path, out_dir, ("folders", "global", "sample"))
        parsed = yaml.safe_load(config_path.read_text())
        calls = []
        monkeypatch.setattr(
            cli, "gen_tomos", lambda config, export_csv=False: calls.append(1)
        )

        argv = ["simulate", str(config_path)]
        rc = cli.app(argv)

        assert rc == 0
        assert calls == [1]
        saved_text = config_path.read_text()
        assert saved_text.endswith(
            f"#   polnet {' '.join(argv)}\n"
            "# ---------------------------------------------------------\n"
        )
        assert yaml.safe_load(saved_text) == parsed

    def test_render_from_the_copy_an_earlier_run_left(
        self, tmp_path, monkeypatch
    ):
        """``polnet render <output>/<config>.yaml`` adds a second block."""
        config_path = tmp_path / "cfg.yaml"
        out_dir = tmp_path / "out"
        _write_config(
            config_path, out_dir, ("folders", "global", "sample", "render")
        )
        parsed = yaml.safe_load(config_path.read_text())
        monkeypatch.setattr(
            cli, "gen_tomos", lambda config, export_csv=False: None
        )
        rendered = []
        monkeypatch.setattr(
            cli,
            "render_tomos",
            lambda config, overrides, tomo: rendered.append(config),
        )
        assert cli.app(["simulate", str(config_path)]) == 0
        saved_config = out_dir / config_path.name

        rc = cli.app(["render", str(saved_config)])

        assert rc == 0
        assert len(rendered) == 1
        saved_text = saved_config.read_text()
        assert saved_text.count("# Command used to generate") == 2
        assert saved_text.endswith(
            f"#   polnet render {saved_config}\n"
            "# ---------------------------------------------------------\n"
        )
        # the two blocks are comments: the same configuration is read
        assert yaml.safe_load(saved_text) == parsed
        assert rendered[0]["render"] == parsed["render"]


class TestGenTomosRejectsTemSection:
    """A ``tem:`` key in the config raises before any heavy work.

    Exercises ``pipeline.gen_tomos`` directly, the function the
    ``simulate`` and ``run`` handlers call.
    """

    def test_tem_section_raises_before_registry_load(self, tmp_path):
        config = {
            "folders": {"input": str(tmp_path), "output": str(tmp_path)},
            "global": {"seed": 1, "ntomos": 1},
            "sample": {
                "voi_shape": [10, 10, 10],
                "voi_offset": [0, 0, 0],
                "v_size": 10.0,
            },
            "tem": {"config": "in_tem/default.tem"},
        }
        # No data/templates/registry.yaml under tmp_path: the raise
        # must happen before that path is ever touched.
        with pytest.raises(ValueError, match="tem"):
            gen_tomos(config)
