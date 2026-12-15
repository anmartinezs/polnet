"""Unit tests for :class:`FlmsFile`, including line continuation."""

import pytest

from polnet.sample.filaments.flms_file import FlmsFile


def _write_flms(tmp_path, text):
    path = tmp_path / "case.flms"
    path.write_text(text)
    return path


# ---------------------------------------------------------------------------
# Single-line values (pre-existing behaviour, must stay unchanged)
# ---------------------------------------------------------------------------


class TestFlmsFileSingleLine:
    def test_parses_int(self, tmp_path):
        path = _write_flms(tmp_path, "MT_N_PF = 13\n")
        params = FlmsFile().load(path)
        assert params["MT_N_PF"] == 13

    def test_parses_tuple(self, tmp_path):
        path = _write_flms(tmp_path, "MT_N_PF = (11, 16)\n")
        params = FlmsFile().load(path)
        assert params["MT_N_PF"] == (11, 16)

    def test_parses_nested_tuple(self, tmp_path):
        path = _write_flms(tmp_path, "MT_HOLE_SIZE = ((1, 2), (1, 3))\n")
        params = FlmsFile().load(path)
        assert params["MT_HOLE_SIZE"] == ((1, 2), (1, 3))

    def test_bare_word_falls_back_to_raw_string(self, tmp_path):
        path = _write_flms(tmp_path, "FLMS_TYPE = mt\n")
        params = FlmsFile().load(path)
        assert params["FLMS_TYPE"] == "mt"

    def test_inline_comment_is_cut(self, tmp_path):
        path = _write_flms(
            tmp_path,
            "MT_MMER_ISO = 0.1  # Isosurface threshold\n",
        )
        params = FlmsFile().load(path)
        assert params["MT_MMER_ISO"] == pytest.approx(0.1)

    def test_comment_only_and_blank_lines_are_skipped(self, tmp_path):
        path = _write_flms(
            tmp_path,
            "# a full-line comment\n\nMT_N_PF = 13\n",
        )
        params = FlmsFile().load(path)
        assert params == {"MT_N_PF": 13}


# ---------------------------------------------------------------------------
# Multi-line continuation
# ---------------------------------------------------------------------------


MULTILINE_TEXT = """\
MT_DECORATIONS = (
    {"code": "a", "site": "dimer",   # comment
     "prob": 0.4, "coverage": (0.0, 0.8)},
    {"code": "b", "site": "vertex", "prob": 0.3,
     "coverage": (0.0, 0.5)},
)
"""


class TestFlmsFileContinuation:
    def test_multiline_value_parses_to_tuple_of_dicts(self, tmp_path):
        path = _write_flms(tmp_path, MULTILINE_TEXT)
        params = FlmsFile().load(path)
        decorations = params["MT_DECORATIONS"]
        assert decorations == (
            {
                "code": "a",
                "site": "dimer",
                "prob": 0.4,
                "coverage": (0.0, 0.8),
            },
            {
                "code": "b",
                "site": "vertex",
                "prob": 0.3,
                "coverage": (0.0, 0.5),
            },
        )

    def test_unbalanced_value_falls_back_to_string(self, tmp_path):
        path = _write_flms(tmp_path, "MT_BROKEN = (1, 2\n")
        params = FlmsFile().load(path)
        assert params["MT_BROKEN"] == "(1, 2"

    def test_key_after_multiline_value_still_parses(self, tmp_path):
        path = _write_flms(tmp_path, MULTILINE_TEXT + "MT_OVER_TOL = 0.0\n")
        params = FlmsFile().load(path)
        assert "MT_DECORATIONS" in params
        assert params["MT_OVER_TOL"] == pytest.approx(0.0)
