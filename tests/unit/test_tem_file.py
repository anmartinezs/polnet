"""Unit tests for the ``.tem`` schema validator.

Exercises :func:`polnet.tem.tem_file.validate_tem_params`: the
required keys of each ``NOISE_MODE``, the optional defaults and the
rejected keys.
"""

import subprocess
from pathlib import Path

import pytest

from polnet.tem.tem_file import TEMFile, validate_tem_params

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"

# The tilt, SNR and misalignment keys: no microscope or dose key.
TILT_NOISE_PARAMS = {
    "TILT_ANGS_RG": (-60, 60),
    "TILT_ANGS_STEP": 3,
    "DETECTOR_SNR": [1.0, 2.0],
    "MALIGN_MIN": 1,
    "MALIGN_MAX": 1.5,
    "MALIGN_SG": 6.4,
}

# The microscope/CTF keys required in gaussian mode alongside the
# always-required ones, on top of TILT_NOISE_PARAMS.
CTF_PARAMS = {
    "VOLTAGE_KV": 300,
    "CS_MM": 2.7,
    "DEFOCUS_A": 40000,
    "AMPLITUDE_CONTRAST": 0.07,
    "CTF_B_FACTOR_A2": 40,
}

RECON_DEFAULTS = {
    "RECON_RADIAL": (0.35, 0.035),
    "RECON_SIRT_ITERS": 0,
    "RECON_CTF_FLIP": False,
    "CTF_FLIP_DEFOCUS_TOL_NM": 50,
    "CTF_FLIP_INTERP_WIDTH_PX": 15,
    "RECON_POST_FILTER": None,
    "BIN_FACTOR": 1,
}


def _tracked_tem_files(pattern: str) -> list[Path]:
    """Return the ``.tem`` files git tracks that match ``pattern``.

    ``pattern`` is relative to ``data/in_tem`` and is read as a glob
    in which ``*`` stops at a folder and ``**`` crosses folders.
    The directory also holds untracked, user-specific files
    that the tests leave alone.
    Outside a git checkout every matching file is taken.
    """
    tem_dir = REPO_ROOT / "data" / "in_tem"
    try:
        out = subprocess.run(
            [
                "git",
                "-C",
                str(REPO_ROOT),
                "ls-files",
                f":(glob)data/in_tem/{pattern}",
            ],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return sorted(tem_dir.glob(pattern))
    return [REPO_ROOT / line for line in out.splitlines()]


# The general presets, at the top of ``data/in_tem``:
# they must carry the default reconstruction keys.
SHIPPED_TEM_FILES = _tracked_tem_files("*.tem")
# Every tracked preset, the ones in subfolders included
# (``cytoskeleton`` holds the acquisitions matched to the paper's runs,
# which set their own reconstruction keys): all of them must validate.
ALL_TEM_FILES = _tracked_tem_files("**/*.tem")


def _tem_id(path: Path) -> str:
    return str(path.relative_to(REPO_ROOT / "data" / "in_tem"))


class TestValidateTemParams:
    """``validate_tem_params`` against the shipped default.tem."""

    def test_default_tem_fills_optional_defaults(self):
        params = TEMFile().load(DEFAULT_TEM)
        result = validate_tem_params(params)
        assert result["NOISE_MODE"] == "physics"
        assert result["TILT_SCHEME"] == "dose_symmetric"
        assert result["PHASE_SHIFT_DEG"] == 0
        assert result["CTF_STRIP_COUNT"] == 6
        assert result["CTF_STRIP_OVERLAP"] == 3

    def test_missing_microscope_and_dose_keys_raise_key_error(self):
        with pytest.raises(KeyError) as excinfo:
            validate_tem_params(dict(TILT_NOISE_PARAMS))
        message = str(excinfo.value)
        assert "DOSE_E_PER_A2" in message
        assert "VOLTAGE_KV" in message

    def test_gaussian_mode_validates_without_physics_keys(self):
        params = dict(TILT_NOISE_PARAMS)
        params.update(CTF_PARAMS)
        params["NOISE_MODE"] = "gaussian"
        result = validate_tem_params(params)
        assert result["NOISE_MODE"] == "gaussian"

    def test_damage_cte_is_refused_with_a_clear_error(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["DAMAGE_CTE_A2"] = 1.5
        with pytest.raises(
            ValueError, match=r"DAMAGE_CTE_A2.*CONTRAST_DOSE_E_A2"
        ):
            validate_tem_params(params)

    def test_scale_and_tilt_error_keys_are_filled_when_absent(self):
        params = TEMFile().load(DEFAULT_TEM)
        del params["PHASE_CONTRAST_SCALE"]
        del params["TILT_OFFSET_DEG"]
        del params["TILT_ANGLE_JITTER_DEG"]
        result = validate_tem_params(params)
        assert result["PHASE_CONTRAST_SCALE"] == 1.0
        assert result["TILT_OFFSET_DEG"] == 0
        assert result["TILT_ANGLE_JITTER_DEG"] == 0

    @pytest.mark.parametrize("value", [-0.5, 10])
    def test_tilt_angle_jitter_out_of_range_is_refused(self, value):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_ANGLE_JITTER_DEG"] = value
        with pytest.raises(ValueError, match="TILT_ANGLE_JITTER_DEG"):
            validate_tem_params(params)

    def test_tilt_angle_jitter_in_range_is_accepted(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_ANGLE_JITTER_DEG"] = 0.5
        assert validate_tem_params(params)["TILT_ANGLE_JITTER_DEG"] == 0.5

    @pytest.mark.parametrize("value", [0, -0.5])
    def test_phase_contrast_scale_must_be_positive(self, value):
        params = TEMFile().load(DEFAULT_TEM)
        params["PHASE_CONTRAST_SCALE"] = value
        with pytest.raises(ValueError, match="PHASE_CONTRAST_SCALE"):
            validate_tem_params(params)

    @pytest.mark.parametrize("value", [90, -90, 120])
    def test_tilt_offset_at_or_beyond_90_is_refused(self, value):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_OFFSET_DEG"] = value
        with pytest.raises(ValueError, match="TILT_OFFSET_DEG"):
            validate_tem_params(params)

    def test_tilt_offset_below_90_is_accepted(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_OFFSET_DEG"] = -3.0
        assert validate_tem_params(params)["TILT_OFFSET_DEG"] == -3.0

    def test_contrast_dose_must_be_positive(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["CONTRAST_DOSE_E_A2"] = 0
        with pytest.raises(ValueError, match="CONTRAST_DOSE_E_A2"):
            validate_tem_params(params)

    def test_unknown_key_raises_value_error(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["DEFOCUS_UM"] = 4.0
        with pytest.raises(ValueError, match="DEFOCUS_UM"):
            validate_tem_params(params)

    def test_dqe_above_one_raises_value_error(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["DQE"] = 1.2
        with pytest.raises(ValueError):
            validate_tem_params(params)

    def test_malign_max_below_malign_min_raises(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["MALIGN_MIN"] = 1
        params["MALIGN_MAX"] = 0.5
        with pytest.raises(ValueError):
            validate_tem_params(params)


class TestReconKeys:
    """Reconstruction keys: defaults, range checks, unknown keys."""

    @pytest.mark.parametrize("path", ALL_TEM_FILES, ids=_tem_id)
    def test_tracked_tem_files_validate(self, path):
        result = validate_tem_params(TEMFile().load(path))
        assert set(RECON_DEFAULTS) <= set(result)

    @pytest.mark.parametrize("path", SHIPPED_TEM_FILES, ids=_tem_id)
    def test_shipped_tem_files_carry_recon_defaults(self, path):
        result = validate_tem_params(TEMFile().load(path))
        for key, default in RECON_DEFAULTS.items():
            value = result[key]
            if isinstance(default, tuple):
                value = tuple(value)
            assert value == default, key

    def test_missing_recon_keys_filled_with_defaults(self):
        params = TEMFile().load(DEFAULT_TEM)
        for key in RECON_DEFAULTS:
            params.pop(key, None)
        result = validate_tem_params(params)
        for key, default in RECON_DEFAULTS.items():
            assert result[key] == default, key

    @pytest.mark.parametrize(
        "key, value",
        [
            ("RECON_RADIAL", (0.6, 0.035)),
            ("RECON_RADIAL", (0, 0.035)),
            ("RECON_RADIAL", (0.35, -0.01)),
            ("RECON_RADIAL", (0.35, 0.035, 0.1)),
            ("RECON_SIRT_ITERS", -1),
            ("RECON_SIRT_ITERS", 2.5),
            ("RECON_CTF_FLIP", 1),
            ("CTF_FLIP_DEFOCUS_TOL_NM", 0),
            ("CTF_FLIP_INTERP_WIDTH_PX", 0),
            ("RECON_POST_FILTER", ("gaussian", 1.0)),
            ("BIN_FACTOR", 0),
        ],
    )
    def test_bad_recon_value_raises(self, key, value):
        params = TEMFile().load(DEFAULT_TEM)
        params[key] = value
        with pytest.raises(ValueError, match=key):
            validate_tem_params(params)

    def test_valid_non_default_recon_values_accepted(self):
        params = TEMFile().load(DEFAULT_TEM)
        params.update(
            RECON_RADIAL=[0.5, 0],
            RECON_SIRT_ITERS=30,
            RECON_CTF_FLIP=True,
            BIN_FACTOR=2,
        )
        result = validate_tem_params(params)
        assert result["RECON_SIRT_ITERS"] == 30
        assert result["RECON_CTF_FLIP"] is True

    def test_unknown_key_still_rejected(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["RECON_BOGUS"] = 1
        with pytest.raises(ValueError, match="RECON_BOGUS"):
            validate_tem_params(params)


class TestTiltScheme:
    """``TILT_SCHEME`` validation and normalisation."""

    def test_bidirectional_is_stored_normalised(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_SCHEME"] = "BiDirectional"
        assert validate_tem_params(params)["TILT_SCHEME"] == "bidirectional"

    def test_unknown_scheme_raises_naming_the_three(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_SCHEME"] = "spiral"
        with pytest.raises(ValueError) as excinfo:
            validate_tem_params(params)
        message = str(excinfo.value)
        for name in ("dose_symmetric", "unidirectional", "bidirectional"):
            assert name in message


class TestTiltRange:
    """``TILT_ANGS_RG`` ordering; equal bounds mean a single view."""

    def test_equal_bounds_validate(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_ANGS_RG"] = [0, 0]
        result = validate_tem_params(params)
        assert list(result["TILT_ANGS_RG"]) == [0, 0]

    def test_reversed_bounds_raise_naming_the_key(self):
        params = TEMFile().load(DEFAULT_TEM)
        params["TILT_ANGS_RG"] = [3, 0]
        with pytest.raises(ValueError, match="TILT_ANGS_RG"):
            validate_tem_params(params)
