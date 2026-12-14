"""Unit tests of the MbFile, FlmsFile, PnFile and PmFile config loaders."""

from pathlib import Path

import pytest

from polnet.sample.membranes.mb_file import MbFile
from polnet.sample.filaments.flms_file import FlmsFile
from polnet.sample.pns.pn_file import PnFile
from polnet.sample.pms.pm_file import PmFile

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write(tmp_path, filename, content):
    p = tmp_path / filename
    p.write_text(content, encoding="utf-8")
    return p


# ---------------------------------------------------------------------------
# MbFile
# ---------------------------------------------------------------------------


class TestMbFile:
    def test_load_parses_string_value(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_TYPE = sphere\n")
        result = MbFile().load(p)
        assert result["MB_TYPE"] == "sphere"

    def test_load_parses_float_value(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_MIN_RAD = 75.0\n")
        result = MbFile().load(p)
        assert result["MB_MIN_RAD"] == pytest.approx(75.0)

    def test_load_parses_tuple_value(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_OCC_RG = (0.001, 0.003)\n")
        result = MbFile().load(p)
        assert result["MB_OCC_RG"] == (0.001, 0.003)

    def test_load_ignores_comment_lines(self, tmp_path):
        p = _write(
            tmp_path, "test.mbs", "# This is a comment\nMB_TYPE = sphere\n"
        )
        result = MbFile().load(p)
        assert "# This is a comment" not in result
        assert "MB_TYPE" in result

    def test_load_ignores_inline_comments(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_MIN_RAD = 75.0 # in A\n")
        result = MbFile().load(p)
        assert result["MB_MIN_RAD"] == pytest.approx(75.0)

    def test_load_ignores_blank_lines(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "\nMB_TYPE = sphere\n\n")
        result = MbFile().load(p)
        assert "MB_TYPE" in result

    def test_load_wrong_extension_raises(self, tmp_path):
        p = _write(tmp_path, "test.txt", "MB_TYPE = sphere\n")
        with pytest.raises(ValueError, match=".mbs"):
            MbFile().load(p)

    def test_load_missing_file_raises(self, tmp_path):
        p = tmp_path / "nonexistent.mbs"
        with pytest.raises(FileNotFoundError):
            MbFile().load(p)

    def test_load_returns_copy_each_call(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_TYPE = sphere\n")
        loader = MbFile()
        d1 = loader.load(p)
        d2 = loader.load(p)
        assert d1 == d2
        assert d1 is not d2

    def test_type_property_after_load(self, tmp_path):
        p = _write(tmp_path, "test.mbs", "MB_TYPE = ellipsoid\n")
        loader = MbFile()
        loader.load(p)
        assert loader.type == "ellipsoid"

    def test_type_property_before_load_is_none(self):
        assert MbFile().type is None

    def test_load_multiple_keys(self, tmp_path):
        content = (
            "MB_TYPE = sphere\n"
            "MB_MIN_RAD = 75.0\n"
            "MB_OCC_RG = (0.001, 0.003)\n"
        )
        p = _write(tmp_path, "test.mbs", content)
        result = MbFile().load(p)
        assert len(result) == 3
        assert "MB_TYPE" in result
        assert "MB_MIN_RAD" in result
        assert "MB_OCC_RG" in result

    def test_load_real_sphere_file(self):
        """Parse the actual sphere.mbs shipped with the project."""
        real_file = (
            Path(__file__).parents[2] / "data" / "in_mbs" / "sphere.mbs"
        )
        if not real_file.exists():
            pytest.skip("data/in_mbs/sphere.mbs not found")
        result = MbFile().load(real_file)
        assert result.get("MB_TYPE") == "sphere"
        assert "MB_OCC_RG" in result


# ---------------------------------------------------------------------------
# FlmsFile
# ---------------------------------------------------------------------------


class TestFlmsFile:
    def test_load_parses_string_value(self, tmp_path):
        p = _write(tmp_path, "test.flms", "FLMS_TYPE = mt\n")
        result = FlmsFile().load(p)
        assert result["FLMS_TYPE"] == "mt"

    def test_load_parses_float_value(self, tmp_path):
        p = _write(tmp_path, "test.flms", "ACT_LINK_LEN = 15.3\n")
        result = FlmsFile().load(p)
        assert result["ACT_LINK_LEN"] == pytest.approx(15.3)

    def test_load_wrong_extension_raises(self, tmp_path):
        p = _write(tmp_path, "test.txt", "FLMS_TYPE = mt\n")
        with pytest.raises(ValueError, match=".flms"):
            FlmsFile().load(p)

    def test_load_missing_file_raises(self, tmp_path):
        p = tmp_path / "nonexistent.flms"
        with pytest.raises(FileNotFoundError):
            FlmsFile().load(p)

    def test_load_real_mt_file(self):
        """Parse the actual mt.flms shipped with the project."""
        real_file = Path(__file__).parents[2] / "data" / "in_flms" / "mt.flms"
        if not real_file.exists():
            pytest.skip("data/in_flms/mt.flms not found")
        result = FlmsFile().load(real_file)
        assert result.get("FLMS_TYPE") == "mt"
        assert "MT_DIMER_CODE" in result
        assert "MT_N_PF" in result


# ---------------------------------------------------------------------------
# PnFile
# ---------------------------------------------------------------------------


class TestPnFile:
    def test_load_returns_dict(self, tmp_path):
        p = _write(tmp_path, "test.pns", "MMER_ID = test_protein\n")
        result = PnFile().load(p)
        assert isinstance(result, dict)
        assert result["MMER_ID"] == "test_protein"

    def test_load_wrong_extension_raises(self, tmp_path):
        p = _write(tmp_path, "test.txt", "MMER_ID = test\n")
        with pytest.raises(ValueError, match=".pns"):
            PnFile().load(p)


# ---------------------------------------------------------------------------
# PmFile
# ---------------------------------------------------------------------------


class TestPmFile:
    def test_load_returns_dict(self, tmp_path):
        p = _write(tmp_path, "test.pms", "MMER_ID = test_protein\n")
        result = PmFile().load(p)
        assert isinstance(result, dict)
        assert result["MMER_ID"] == "test_protein"

    def test_load_wrong_extension_raises(self, tmp_path):
        p = _write(tmp_path, "test.txt", "MMER_ID = test\n")
        with pytest.raises(ValueError, match=".pms"):
            PmFile().load(p)
