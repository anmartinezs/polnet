"""``MB_OCC_RG`` and ``MB_OVER_TOL`` change nothing in a run: say so.

Both keys belong to the occupancy loop of the membrane generators. The
pipeline draws one membrane from each ``.mbs`` file and does not run
that loop, so a file that changes them gets the same scene and, until
now, no word about it. ``warn_keys_without_effect`` warns when a file
sets one of them to a value other than its default. The shipped files
set both to their defaults and give no warning.
"""

import logging

import pytest

from polnet.config_keys import (
    MBS_KEYS_WITHOUT_EFFECT,
    warn_keys_without_effect,
    warn_unknown_model_keys,
)
from polnet.sample import MbFile
from polnet.tomogram import SynthTomo
from tests.conftest import REPO_ROOT

_MBS_FILES = sorted((REPO_ROOT / "data" / "in_mbs").glob("*.mbs"))
_SPHERE = REPO_ROOT / "data" / "in_mbs" / "sphere.mbs"


@pytest.fixture(name="warnings_logged")
def _warnings_logged():
    """Collect the WARNING records of the ``polnet`` logger."""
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


class TestShippedFiles:
    """No ``.mbs`` file of the repository triggers the warning."""

    def test_the_defaults_are_those_of_the_generators(self):
        """``MB_OCC_RG`` (0.001, 0.003) and ``MB_OVER_TOL`` 0."""
        assert MBS_KEYS_WITHOUT_EFFECT == {
            "MB_OCC_RG": (0.001, 0.003),
            "MB_OVER_TOL": 0.0,
        }

    def test_four_shipped_files_set_both_keys(self):
        """The files a warning "when set" would have fired on."""
        setting = [
            path.name
            for path in _MBS_FILES
            if {"MB_OCC_RG", "MB_OVER_TOL"} <= set(MbFile().load(path))
        ]
        assert setting == [
            "curvatubes.mbs",
            "ellipsoid.mbs",
            "sphere.mbs",
            "toroid.mbs",
        ]

    @pytest.mark.parametrize("path", _MBS_FILES, ids=lambda p: p.name)
    def test_shipped_file_gives_no_warning(self, path, warnings_logged):
        """Absent or at the default: nothing to say."""
        assert warn_keys_without_effect(path, MbFile().load(path)) == []
        assert not warnings_logged


class TestValues:
    """Only a value other than the default is reported."""

    @pytest.mark.parametrize(
        "params",
        [
            {},
            {"MB_OCC_RG": (0.001, 0.003)},
            {"MB_OCC_RG": [0.001, 0.003]},
            {"MB_OVER_TOL": 0},
            {"MB_OVER_TOL": 0.0},
            {"MB_OCC_RG": (0.001, 0.003), "MB_OVER_TOL": 0},
        ],
        ids=["absent", "tuple", "list", "int 0", "float 0", "both"],
    )
    def test_default_values_are_silent(self, params, warnings_logged):
        """A default written in the file is the default."""
        assert warn_keys_without_effect("in_mbs/a.mbs", params) == []
        assert not warnings_logged

    @pytest.mark.parametrize(
        "key, value, shown",
        [
            ("MB_OCC_RG", (0.5, 0.9), "MB_OCC_RG = (0.5, 0.9)"),
            ("MB_OCC_RG", (0.001, 0.002), "MB_OCC_RG = (0.001, 0.002)"),
            ("MB_OCC_RG", 0.002, "MB_OCC_RG = 0.002"),
            ("MB_OVER_TOL", 0.7, "MB_OVER_TOL = 0.7"),
            ("MB_OVER_TOL", "high", "MB_OVER_TOL = high"),
        ],
    )
    def test_another_value_is_reported_with_the_file(
        self, key, value, shown, warnings_logged
    ):
        """One warning: the file, the key as written, and what it means."""
        path = "data/in_mbs/a.mbs"

        assert warn_keys_without_effect(path, {key: value}) == [key]

        assert warnings_logged == [
            f"{path}: {shown} has no effect in a run: polnet draws one "
            "membrane from each .mbs file and does not use this key."
        ]

    def test_both_keys_give_one_warning(self, warnings_logged):
        """The two keys of one file share a line."""
        params = {"MB_OVER_TOL": 0.7, "MB_OCC_RG": (0.5, 0.9)}

        assert warn_keys_without_effect("a.mbs", params) == [
            "MB_OCC_RG",
            "MB_OVER_TOL",
        ]

        assert warnings_logged == [
            "a.mbs: MB_OCC_RG = (0.5, 0.9) and MB_OVER_TOL = 0.7 have no "
            "effect in a run: polnet draws one membrane from each .mbs "
            "file and does not use these keys."
        ]

    def test_only_the_changed_key_is_named(self, warnings_logged):
        """The other one is at its default."""
        params = {"MB_OCC_RG": (0.001, 0.003), "MB_OVER_TOL": 0.2}

        assert warn_keys_without_effect("a.mbs", params) == ["MB_OVER_TOL"]
        assert "MB_OCC_RG" not in warnings_logged[0]

    def test_the_keys_are_known_keys(self, warnings_logged):
        """They are not misspellings: the unknown-key check is silent."""
        params = {"MB_TYPE": "sphere", "MB_OCC_RG": (0.5, 0.9)}

        assert warn_unknown_model_keys("a.mbs", params) == []
        assert not warnings_logged

    def test_another_extension_is_left_alone(self, warnings_logged):
        """Only an ``.mbs`` file has these keys."""
        assert warn_keys_without_effect("a.pms", {"MB_OVER_TOL": 0.7}) == []
        assert not warnings_logged

    def test_reported_pairs_are_not_logged_again(self, warnings_logged):
        """Once per run for each file and key, as the unknown keys."""
        reported = set()
        params = {"MB_OVER_TOL": 0.7}

        first = warn_keys_without_effect("a.mbs", params, reported)
        second = warn_keys_without_effect("a.mbs", params, reported)
        warn_keys_without_effect("b.mbs", params, reported)

        assert first == second == ["MB_OVER_TOL"]
        assert len(warnings_logged) == 2
        assert reported == {
            ("a.mbs", "MB_OVER_TOL"),
            ("b.mbs", "MB_OVER_TOL"),
        }


class _StubSample:  # pylint: disable=unused-argument
    """Stand-in for ``SyntheticSample`` that builds nothing."""

    def __init__(self, **kwargs):
        self.added = 0

    def add_set_lipid_membranes(self, **kwargs):
        """Count a membrane file."""
        self.added += 1

    def remove_displaced_lipids(self, **kwargs):
        """Do nothing."""


class TestSampleStage:
    """The sample stage gives the warning when it loads the file."""

    @staticmethod
    def _tomo(data_path, index=1, shared=None) -> SynthTomo:
        """Build a ``SynthTomo`` whose only file is ``in_mbs/scene.mbs``."""
        return SynthTomo(
            index=index,
            mbs_file_list=["in_mbs/scene.mbs"],
            flms_file_list=[],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=data_path / f"Tomo{index:03d}",
            shape=[32, 32, 32],
            v_size=10.0,
            offset=[4, 4, 4],
            registry=None,
            reported_keys=shared,
        )

    @staticmethod
    def _write(tmp_path, extra: str):
        """Write the shipped sphere file with ``extra`` lines after it."""
        (tmp_path / "in_mbs").mkdir()
        path = tmp_path / "in_mbs" / "scene.mbs"
        path.write_text(_SPHERE.read_text() + extra)
        return path

    def test_the_shipped_sphere_is_silent(
        self, tmp_path, monkeypatch, warnings_logged
    ):
        """``all_features.yaml`` lists this file: no warning."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        self._write(tmp_path, "")

        self._tomo(tmp_path).generate_sample()

        assert not warnings_logged

    def test_a_changed_value_warns_once_per_run(
        self, tmp_path, monkeypatch, warnings_logged
    ):
        """Three tomograms of one run: one warning."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        path = self._write(tmp_path, "\nMB_OCC_RG = (0.5, 0.9)\n")
        shared = set()

        for index in (1, 2, 3):
            self._tomo(tmp_path, index, shared).generate_sample()

        assert len(warnings_logged) == 1
        assert warnings_logged[0].startswith(
            f"{path}: MB_OCC_RG = (0.5, 0.9) has no effect in a run"
        )

    def test_a_refused_file_gets_its_error_only(
        self, tmp_path, monkeypatch, warnings_logged
    ):
        """A mesh-only ``.mbs`` is refused before its keys are looked at."""
        monkeypatch.setattr("polnet.tomogram.SyntheticSample", _StubSample)
        (tmp_path / "in_mbs").mkdir()
        (tmp_path / "in_mbs" / "scene.mbs").write_text(
            "MB_TYPE = sphere\nMB_OCC_RG = (0.5, 0.9)\n"
        )

        with pytest.raises(ValueError, match="atomistic lipid membrane"):
            self._tomo(tmp_path).generate_sample()
        assert not warnings_logged
