"""``polnet.config_keys``: the warning for keys that no stage reads.

The loaders keep every key and the stages use a default for an optional
key they do not find, so a misspelled key changed nothing and said
nothing. These tests check the warning on one misspelling per file type
and per YAML section, that no shipped file triggers it, that the table
of known keys matches the keys the source reads, and that the pipeline
(not the loaders) gives the warning.
"""

import ast
import logging
import re

import pytest
import yaml

from polnet import config_keys
from polnet.config_keys import (
    known_model_keys,
    missing_key_names_file,
    warn_unknown_model_keys,
    warn_unknown_yaml_keys,
)
from polnet.sample import FlmsFile, MbFile, PmFile, PnFile
from polnet.tomogram import SynthTomo
from tests.conftest import REPO_ROOT

_DATA = REPO_ROOT / "data"
_LOADERS = {
    ".pns": PnFile,
    ".pms": PmFile,
    ".mbs": MbFile,
    ".flms": FlmsFile,
}
_MODEL_FILES = sorted(
    path for suffix in _LOADERS for path in _DATA.rglob(f"*{suffix}")
)
_YAML_FILES = sorted(REPO_ROOT.glob("config/*.yaml")) + sorted(
    REPO_ROOT.glob("docker/*.yaml")
)


@pytest.fixture(name="warnings_logged")
def _warnings_logged():
    """Collect the WARNING records of the ``polnet`` logger.

    The handler sits on the logger itself, so it also works after a
    command-line test has stopped the logger from propagating.
    """
    records = []

    class _Collector(logging.Handler):
        def emit(self, record):
            records.append(record.getMessage())

    log = logging.getLogger("polnet")
    handler = _Collector(level=logging.WARNING)
    level = log.level
    log.addHandler(handler)
    if log.getEffectiveLevel() > logging.WARNING:
        log.setLevel(logging.WARNING)
    yield records
    log.removeHandler(handler)
    log.setLevel(level)


def _load(path) -> dict:
    """Load a model file with the loader of its extension."""
    return _LOADERS[path.suffix]().load(path)


class TestShippedFiles:
    """No file of the repository triggers the warning."""

    def test_the_files_are_found(self):
        """55 model files and 7 YAML files at the time of writing."""
        assert len(_MODEL_FILES) >= 55
        assert len(_YAML_FILES) >= 7

    @pytest.mark.parametrize(
        "path", _MODEL_FILES, ids=lambda p: str(p.relative_to(_DATA))
    )
    def test_model_file_has_no_unknown_key(self, path, warnings_logged):
        """Every key of a shipped model file is in the table."""
        assert warn_unknown_model_keys(path, _load(path)) == []
        assert not warnings_logged

    @pytest.mark.parametrize("path", _YAML_FILES, ids=lambda p: p.name)
    def test_yaml_file_has_no_unknown_key(self, path, warnings_logged):
        """Every key of a shipped configuration is in the table."""
        config = yaml.safe_load(path.read_text())

        assert warn_unknown_yaml_keys(path, config) == []
        assert not warnings_logged


class TestModelFiles:
    """One misspelled key in a model file gives one warning."""

    @pytest.mark.parametrize(
        "rpath, key, hint",
        [
            ("in_pns/4v4r.pns", "PMER_OVERTOL", "PMER_OVER_TOL"),
            ("in_pms/mb_5tqq.pms", "PMER_SIDES", "PMER_SIDE"),
            ("in_mbs/sphere.mbs", "MB_RADIUS", "MB_RADIUS_A"),
            ("in_mbs/curvatubes.mbs", "CT_UPSCAL", "CT_UPSCALE"),
            ("in_flms/actin.flms", "ACT_OVER_TOL_INTR", "ACT_OVER_TOL_INTER"),
            ("in_flms/mt.flms", "MT_OVERTOL", "MT_OVER_TOL"),
        ],
    )
    def test_misspelled_key_names_the_key_and_the_file(
        self, rpath, key, hint, warnings_logged
    ):
        """The warning gives the file, the key and the likely spelling."""
        path = _DATA / rpath
        params = _load(path)
        params[key] = 1

        assert warn_unknown_model_keys(path, params) == [key]

        assert len(warnings_logged) == 1
        assert str(path) in warnings_logged[0]
        assert f"unknown key(s) ignored: {key}" in warnings_logged[0]
        assert f"(did you mean {hint}?)" in warnings_logged[0]

    def test_several_keys_give_one_warning(self, warnings_logged):
        """The keys are listed in one line, sorted."""
        path = _DATA / "in_pns" / "4v4r.pns"
        params = {**_load(path), "ZZZ": 1, "PMER_OCCUPANCY": 2}

        assert warn_unknown_model_keys(path, params) == [
            "PMER_OCCUPANCY",
            "ZZZ",
        ]
        assert len(warnings_logged) == 1
        assert "PMER_OCCUPANCY, ZZZ." in warnings_logged[0]

    def test_key_of_another_membrane_type(self, warnings_logged):
        """``MB_RADIUS_A`` is a sphere key: an ellipsoid does not read it."""
        sphere = _DATA / "in_mbs" / "sphere.mbs"
        ellipsoid = _DATA / "in_mbs" / "ellipsoid.mbs"

        assert not warn_unknown_model_keys(
            sphere, {**_load(sphere), "MB_RADIUS_A": 100.0}
        )
        assert warn_unknown_model_keys(
            ellipsoid, {**_load(ellipsoid), "MB_RADIUS_A": 100.0}
        ) == ["MB_RADIUS_A"]
        assert len(warnings_logged) == 1
        assert "MB_RADIUS_A (a key of MB_TYPE = sphere)" in warnings_logged[0]

    def test_lipid_sphere_takes_the_sphere_keys(self, warnings_logged):
        """The ``MB_TYPE`` alias ``lipid_sphere`` is read as ``sphere``."""
        params = {"MB_TYPE": "lipid_sphere", "MB_RADIUS_A": 100.0}

        assert not warn_unknown_model_keys(_DATA / "x.mbs", params)
        assert not warnings_logged

    def test_key_of_the_other_filament_type(self, warnings_logged):
        """A microtubule file does not read ``HX_MIN_NMMER``."""
        path = _DATA / "in_flms" / "mt.flms"
        params = {**_load(path), "HX_MIN_NMMER": 30}

        assert warn_unknown_model_keys(path, params) == ["HX_MIN_NMMER"]
        assert "(a key of FLMS_TYPE = actin)" in warnings_logged[0]

    @pytest.mark.parametrize(
        "name, params",
        [
            ("x.mbs", {"MB_RADIUS_A": 1, "MB_AXES_A": 2, "CT_EPS": 3}),
            ("x.mbs", {"MB_TYPE": "cube", "MB_RADII_A": 1}),
            ("x.flms", {"MT_N_PF": 13, "A_BPROP": 0.5, "MT_RAD": 1}),
            ("x.flms", {"FLMS_TYPE": "septin", "HX_MZ_LEN": 1}),
        ],
    )
    def test_without_a_known_type_no_type_key_is_unknown(
        self, name, params, warnings_logged
    ):
        """The run stops on the type; the keys of every type pass."""
        assert not warn_unknown_model_keys(_DATA / name, params)
        assert not warnings_logged

    @pytest.mark.parametrize(
        "name, params",
        [
            ("x.pns", {"MMER_SVOL": "a.mrc"}),
            ("x.pms", {"MMER_SVOL": "a.mrc", "MMER_CENTER": 1}),
            ("x.pms", {"MB_Z_HEIGHT": 10}),
            ("x.mbs", {"MB_TYPE": "sphere", "MB_DEN_CF_RG": 1}),
            ("x.mbs", {"MB_TYPE": "sphere", "MB_LAYER_S_RG": 1}),
            ("x.mbs", {"MB_TYPE": "sphere", "MB_LIPID_PACKING_KK": 1}),
            ("x.mbs", {"MB_TYPE": "sphere", "MB_LIPID_TILE_LIPID": 1}),
            ("x.flms", {"FLMS_TYPE": "actin", "HX_MMER_RAD": 1}),
            ("x.flms", {"FLMS_TYPE": "mt", "MT_RAD": 1}),
        ],
    )
    def test_key_with_its_own_message_is_not_reported_again(
        self, name, params, warnings_logged
    ):
        """A factory refuses these by name, or logs them as ignored."""
        assert not warn_unknown_model_keys(_DATA / name, params)
        assert not warnings_logged

    def test_legacy_key_of_the_other_filament_type_is_reported(
        self, warnings_logged
    ):
        """Only the actin factory refuses ``HX_MMER_RAD``."""
        params = {"FLMS_TYPE": "mt", "HX_MMER_RAD": 1}

        assert warn_unknown_model_keys(_DATA / "x.flms", params) == [
            "HX_MMER_RAD"
        ]
        assert len(warnings_logged) == 1

    @pytest.mark.parametrize(
        "key",
        [
            "MB_LIPID_PACKIN",
            "MB_LIPID_PAKING",
            "MB_LIPID_PACKINGS",
            "MB_LIPIDPACKING",
            "MB_LIPIDS_PACKING",
            "MB_LIPID_PACKNG",
        ],
    )
    def test_misspelling_of_the_packing_switch_itself_warns(
        self, key, warnings_logged
    ):
        """``MB_LIPID_PACKING = off`` misspelled leaves the packing on."""
        path = _DATA / "in_mbs" / "sphere.mbs"
        params = {**_load(path), key: "off"}

        assert warn_unknown_model_keys(path, params) == [key]

        assert warnings_logged == [
            f"{path}: unknown key(s) ignored: {key} (did you mean "
            "MB_LIPID_PACKING?). Check the spelling."
        ]

    def test_unknown_packing_parameter_is_left_to_the_packing(
        self, warnings_logged
    ):
        """An unknown ``MB_LIPID_PACKING_*`` key is not reported here.

        With the packing on, the packing refuses it by name. With
        ``MB_LIPID_PACKING = off`` nothing reads it and nothing says
        so: the one silent case, kept as it is.
        """
        path = _DATA / "in_mbs" / "sphere.mbs"
        for switch in ("on", "off"):
            params = {
                **_load(path),
                "MB_LIPID_PACKING": switch,
                "MB_LIPID_PACKING_ITERS": 10,
            }
            assert warn_unknown_model_keys(path, params) == []
        assert not warnings_logged

    def test_reported_pairs_are_not_logged_again(self, warnings_logged):
        """The second load of a file in one run adds no warning."""
        path = _DATA / "in_pns" / "4v4r.pns"
        params = {**_load(path), "PMER_OVERTOL": 0.5}
        reported = set()

        first = warn_unknown_model_keys(path, params, reported)
        second = warn_unknown_model_keys(path, params, reported)

        assert first == second == ["PMER_OVERTOL"]
        assert reported == {(str(path), "PMER_OVERTOL")}
        assert len(warnings_logged) == 1

    def test_a_pair_is_a_file_and_a_key(self, warnings_logged):
        """The same key in another file, or a new key, is still reported."""
        path = _DATA / "in_pns" / "4v4r.pns"
        other = _DATA / "in_pns" / "3gl1.pns"
        reported = set()

        warn_unknown_model_keys(path, {"PMER_OVERTOL": 0.5}, reported)
        warn_unknown_model_keys(other, {"PMER_OVERTOL": 0.5}, reported)
        warn_unknown_model_keys(
            path, {"PMER_OVERTOL": 0.5, "PMER_OC": 1}, reported
        )

        assert len(warnings_logged) == 3
        assert warnings_logged[1].startswith(f"{other}: unknown key(s)")
        assert "PMER_OC" in warnings_logged[2]
        assert "PMER_OVERTOL" not in warnings_logged[2]
        assert len(reported) == 3

    def test_without_a_set_every_call_reports(self, warnings_logged):
        """``reported`` is optional: a single check needs none."""
        path = _DATA / "in_pns" / "4v4r.pns"

        warn_unknown_model_keys(path, {"PMER_OVERTOL": 0.5})
        warn_unknown_model_keys(path, {"PMER_OVERTOL": 0.5})

        assert len(warnings_logged) == 2

    def test_another_extension_is_left_alone(self, warnings_logged):
        """A ``.tem`` file has its own check of unknown keys."""
        assert not warn_unknown_model_keys(_DATA / "x.tem", {"NOPE": 1})
        assert not warnings_logged
        with pytest.raises(ValueError, match="extension"):
            known_model_keys(".tem", {})


class TestYamlFile:
    """Misspelled keys of the YAML file: one warning per section."""

    @pytest.fixture
    def config(self):
        """Return the parsed minimal example, a valid configuration."""
        path = REPO_ROOT / "config" / "minimal_vesicle.yaml"
        return yaml.safe_load(path.read_text())

    @pytest.mark.parametrize(
        "section, key, shown",
        [
            ("global", "sed", "sed (did you mean seed?)"),
            ("global", "threads", "threads"),
            ("sample", "membrane", "membrane (did you mean membranes?)"),
            ("sample", "ntomos", "ntomos (a key of 'global')"),
            ("folders", "logs", "logs"),
            ("folders", "outputs", "outputs (did you mean output?)"),
            ("global", "v_size", "v_size (a key of 'sample' and 'render')"),
        ],
    )
    def test_misspelled_key_of_a_section(
        self, config, section, key, shown, warnings_logged
    ):
        """The warning gives the file, the section and the key."""
        config[section][key] = 1

        assert warn_unknown_yaml_keys("scene.yaml", config) == [
            f"{section}.{key}"
        ]

        assert len(warnings_logged) == 1
        assert warnings_logged[0].startswith(
            f"scene.yaml: unknown key(s) ignored in the '{section}' "
            f"section: {shown}. "
        )

    def test_unknown_top_level_keys(self, config, warnings_logged):
        """A misspelled section, and a key written outside its section."""
        config["rendr"] = config.pop("render")
        config["output"] = "results"

        assert warn_unknown_yaml_keys("scene.yaml", config) == [
            "output",
            "rendr",
        ]

        assert len(warnings_logged) == 1
        assert warnings_logged[0].startswith(
            "scene.yaml: unknown top-level key(s) ignored: "
            "output (a key of 'folders'), rendr (did you mean render?). "
        )

    def test_sections_with_their_own_check_are_not_read(
        self, config, warnings_logged
    ):
        """``metadata`` is free; ``render`` and ``tem`` are refused later."""
        config["metadata"]["author"] = "me"
        config["render"]["output"] = ["density"]
        config["tem"] = {"config": "in_tem/default.tem"}

        assert not warn_unknown_yaml_keys("scene.yaml", config)
        assert not warnings_logged

    def test_missing_or_empty_sections_are_skipped(self, warnings_logged):
        """``polnet render`` needs neither ``global`` nor ``sample``."""
        config = {"folders": {"output": "out"}, "sample": None, "global": []}

        assert not warn_unknown_yaml_keys("scene.yaml", config)
        assert not warnings_logged

    def test_keys_that_are_not_text(self, warnings_logged):
        """YAML also reads numbers and null as keys."""
        config = {"global": {1: "x", None: "y", "seed": 3}, 7: {}}

        assert warn_unknown_yaml_keys("scene.yaml", config) == [
            "7",
            "global.1",
            "global.None",
        ]
        assert len(warnings_logged) == 2


class TestTableMatchesTheSource:
    """The table holds the keys the source reads, and no other."""

    # Upper-case words with a key prefix that are not keys of a file:
    # the name of a constant and the common prefix of the tiling keys.
    _NOT_KEYS = {"ACT_LOCAL_AZIMUTH", "MB_LIPID_TILE"}
    _KEY = re.compile(r"(?:PMER|MMER|MB|CT|HX|ACT|MT|FLMS|A)_[A-Z0-9_]+")

    def _keys_in_source(self) -> set[str]:
        """Collect the key-like string constants, docstrings left out."""
        found = set()
        package = REPO_ROOT / "src" / "polnet"
        for path in package.rglob("*.py"):
            if path.name == "config_keys.py":
                continue
            tree = ast.parse(path.read_text(encoding="utf-8"))
            docstrings = set()
            for node in ast.walk(tree):
                body = getattr(node, "body", None)
                if (
                    isinstance(body, list)
                    and body
                    and isinstance(body[0], ast.Expr)
                    and isinstance(body[0].value, ast.Constant)
                ):
                    docstrings.add(id(body[0].value))
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.Constant)
                    and isinstance(node.value, str)
                    and id(node) not in docstrings
                    and self._KEY.fullmatch(node.value)
                ):
                    found.add(node.value)
        return found - self._NOT_KEYS

    def _keys_in_table(self) -> set[str]:
        """Collect every model-file key the module knows of."""
        keys = set()
        for suffix, types in (
            (".pns", [None]),
            (".pms", [None]),
            (".mbs", list(config_keys.MBS_TYPE_KEYS)),
            (".flms", list(config_keys.FLMS_TYPE_KEYS)),
        ):
            for type_name in types:
                params = {"MB_TYPE": type_name, "FLMS_TYPE": type_name}
                known, own_message = known_model_keys(suffix, params)
                keys |= known | own_message
        return keys

    def test_every_key_the_source_reads_is_in_the_table(self):
        """A key added to a stage must be added to ``config_keys``."""
        assert self._keys_in_source() - self._keys_in_table() == set()

    def test_every_key_of_the_table_is_read_by_the_source(self):
        """A key removed from the stages must leave the table."""
        assert self._keys_in_table() - self._keys_in_source() == set()


class _StubSample:  # pylint: disable=unused-argument
    """Stand-in for ``SyntheticSample`` that builds nothing."""

    def __init__(self, **kwargs):
        self.added = []

    def add_set_lipid_membranes(self, **kwargs):
        """Record a membrane file."""
        self.added.append("mbs")

    def add_helicoidal_network(self, **kwargs):
        """Record a filament file."""
        self.added.append("flms")

    def add_set_cproteins(self, **kwargs):
        """Record a cytosolic protein file."""
        self.added.append("pns")

    def add_set_mb_proteins(self, **kwargs):
        """Record a membrane protein file."""
        self.added.append("pms")

    def remove_displaced_lipids(self, **kwargs):
        """Do nothing."""


class TestWhereTheWarningIsGiven:
    """The sample stage warns when it loads a file; the loaders do not."""

    _TYPOS = {
        "in_mbs/sphere.mbs": "MB_RADIUS",
        "in_flms/actin.flms": "HX_PMER_OC",
        "in_pns/4v4r.pns": "PMER_OVERTOL",
        "in_pms/mb_5tqq.pms": "PMER_SIDES",
    }

    @pytest.fixture
    def data_path(self, tmp_path):
        """Copy four shipped files, each with one misspelled key added."""
        for rpath, key in self._TYPOS.items():
            target = tmp_path / rpath
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text((_DATA / rpath).read_text() + f"\n{key} = 1\n")
        return tmp_path

    def _tomo(self, data_path, index=1, shared=None, **lists) -> SynthTomo:
        """Build a ``SynthTomo`` over ``data_path`` with the given lists.

        ``shared`` is the set of reported keys of a run, when the
        tomogram is one of several.
        """
        files = {"mbs": [], "flms": [], "pns": [], "pms": []}
        files.update(lists)
        run = {} if shared is None else {"reported_keys": shared}
        return SynthTomo(
            index=index,
            mbs_file_list=files["mbs"],
            flms_file_list=files["flms"],
            pns_file_list=files["pns"],
            pms_file_list=files["pms"],
            data_path=data_path,
            tomo_dir=data_path / f"Tomo{index:03d}",
            shape=[32, 32, 32],
            v_size=10.0,
            offset=[4, 4, 4],
            registry=None,
            **run,
        )

    def test_loaders_do_not_warn(self, data_path, warnings_logged):
        """A loader returns every key and logs nothing."""
        for rpath, key in self._TYPOS.items():
            assert key in _load(data_path / rpath)
        assert not warnings_logged

    def test_generate_sample_warns_once_per_file(
        self, data_path, monkeypatch, warnings_logged
    ):
        """Each of the four lists is checked as its file is loaded."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        tomo = self._tomo(
            data_path,
            mbs=["in_mbs/sphere.mbs"],
            flms=["in_flms/actin.flms"],
            pns=["in_pns/4v4r.pns"],
            pms=["in_pms/mb_5tqq.pms"],
        )

        tomo.generate_sample()

        assert len(warnings_logged) == 4
        for message, (rpath, key) in zip(warnings_logged, self._TYPOS.items()):
            assert message.startswith(
                f"{data_path / rpath}: unknown key(s) ignored: {key}"
            )

    def test_tomograms_of_one_run_report_a_key_once(
        self, data_path, monkeypatch, warnings_logged
    ):
        """Three tomograms that share the set: four warnings, not twelve."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        lists = {
            "mbs": ["in_mbs/sphere.mbs"],
            "flms": ["in_flms/actin.flms"],
            "pns": ["in_pns/4v4r.pns"],
            "pms": ["in_pms/mb_5tqq.pms"],
        }
        reported = set()

        for index in (1, 2, 3):
            self._tomo(
                data_path, index=index, shared=reported, **lists
            ).generate_sample()

        assert len(warnings_logged) == 4
        assert reported == {
            (str(data_path / rpath), key) for rpath, key in self._TYPOS.items()
        }

    def test_a_file_listed_twice_is_reported_once(
        self, data_path, monkeypatch, warnings_logged
    ):
        """Two membranes from one ``.mbs``: the pair is the same."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        tomo = self._tomo(data_path, mbs=["in_mbs/sphere.mbs"] * 2)

        tomo.generate_sample()

        assert len(warnings_logged) == 1

    def test_tomograms_without_a_shared_set_report_each(
        self, data_path, monkeypatch, warnings_logged
    ):
        """A ``SynthTomo`` built alone starts its own set."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        for index in (1, 2):
            self._tomo(
                data_path, index=index, pns=["in_pns/4v4r.pns"]
            ).generate_sample()

        assert len(warnings_logged) == 2

    def test_refused_membrane_file_gets_its_error_only(
        self, data_path, monkeypatch, warnings_logged
    ):
        """A mesh-only ``.mbs`` is refused before its keys are looked at."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        (data_path / "in_mbs" / "mesh.mbs").write_text(
            "MB_TYPE = sphere\nMB_RADIUS = 1\n"
        )
        tomo = self._tomo(data_path, mbs=["in_mbs/mesh.mbs"])

        with pytest.raises(ValueError, match="atomistic lipid membrane"):
            tomo.generate_sample()
        assert not warnings_logged


class TestMissingRequiredKey:
    """A required key a file lacks: the error names the file."""

    _PNS = _DATA / "in_pns" / "4v4r.pns"

    def test_bare_key_error_becomes_a_sentence_with_the_file(self):
        """``KeyError('MMER_ISO')`` from the stage that reads the file."""
        params = _load(self._PNS)
        del params["MMER_ISO"]

        with pytest.raises(KeyError) as excinfo:
            with missing_key_names_file(self._PNS, params):
                _ = params["MMER_ISO"]

        assert excinfo.value.args == (
            f"{self._PNS}: required key MMER_ISO is missing.",
        )
        assert isinstance(excinfo.value.__cause__, KeyError)

    @pytest.mark.parametrize(
        "rpath, key",
        [
            ("in_pns/4v4r.pns", "PMER_OCC"),
            ("in_pms/mb_5tqq.pms", "MMER_ID"),
            ("in_flms/actin.flms", "HX_PMER_OCC"),
            ("in_flms/mt.flms", "FLMS_TYPE"),
            ("in_mbs/curvatubes.mbs", "CT_KAPPA_B"),
            ("in_mbs/sphere.mbs", "MB_TYPE"),
        ],
    )
    def test_every_kind_of_model_file(self, rpath, key):
        """The key must be one the file's kind takes."""
        path = _DATA / rpath
        params = _load(path)
        params.pop(key, None)

        with pytest.raises(KeyError) as excinfo:
            with missing_key_names_file(path, params):
                raise KeyError(key)

        assert excinfo.value.args[0] == (
            f"{path}: required key {key} is missing."
        )

    @pytest.mark.parametrize(
        "error",
        [
            KeyError("pdb_0000"),
            KeyError("label 3: template 'x' is not in the registry"),
            KeyError("MMER_ISO", "second"),
            KeyError(7),
            KeyError(),
        ],
    )
    def test_another_key_error_passes_as_it_is(self, error):
        """A template code that is not registered is not a key of the file."""
        with pytest.raises(KeyError) as excinfo:
            with missing_key_names_file(self._PNS, _load(self._PNS)):
                raise error

        assert excinfo.value is error

    def test_key_the_file_holds_passes_as_it_is(self):
        """The file has the key: the error is about something else."""
        error = KeyError("MMER_ISO")
        with pytest.raises(KeyError) as excinfo:
            with missing_key_names_file(self._PNS, _load(self._PNS)):
                raise error

        assert excinfo.value is error

    def test_other_errors_and_no_error_pass(self):
        """Only ``KeyError`` is looked at."""
        with pytest.raises(ValueError, match="as it is"):
            with missing_key_names_file(self._PNS, {}):
                raise ValueError("as it is")
        with missing_key_names_file(self._PNS, {}):
            pass

    def test_a_file_of_another_kind_passes(self):
        """An extension without a table: nothing is renamed."""
        error = KeyError("MMER_ISO")
        with pytest.raises(KeyError) as excinfo:
            with missing_key_names_file("notes.txt", {}):
                raise error

        assert excinfo.value is error
