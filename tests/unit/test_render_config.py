"""Unit tests for ``polnet.render.config``."""

import pytest

from polnet.render import config as rc
from polnet.render.density import RenderParams


def _base_section():
    return {"v_size": 4.0, "outputs": ["density"]}


def test_from_dict_builds_defaults():
    config = rc.RenderConfig.from_dict(_base_section())
    assert config.v_size == 4.0
    assert config.outputs == ["density"]
    assert config.density_model == "scattering"
    assert config.tile_budget_gb == 4.0
    assert config.tem is None
    assert config.band_occupancy == "core"
    assert config.params(0, 0).band_occupancy == "core"


def test_from_dict_rejects_unknown_key():
    with pytest.raises(TypeError):
        rc.RenderConfig.from_dict({"v_size": 10.0, "not_a_key": 1})


def test_from_dict_overrides_win():
    config = rc.RenderConfig.from_dict(
        _base_section(), overrides={"v_size": 2.0, "device": "cpu"}
    )
    assert config.v_size == 2.0
    assert config.device == "cpu"


def test_from_dict_runs_validate():
    with pytest.raises(ValueError):
        rc.RenderConfig.from_dict(_base_section(), overrides={"v_size": 0})


def test_validate_unknown_output():
    config = rc.RenderConfig(v_size=4.0, outputs=["bogus"])
    with pytest.raises(ValueError):
        config.validate()


def test_validate_mics_without_density():
    config = rc.RenderConfig(v_size=4.0, outputs=["mics"], tem="x.tem")
    with pytest.raises(ValueError):
        config.validate()


def test_validate_mics_without_tem():
    config = rc.RenderConfig(v_size=4.0, outputs=["density", "mics"])
    with pytest.raises(ValueError):
        config.validate()


def test_validate_mics_with_density_and_tem_ok():
    config = rc.RenderConfig(
        v_size=4.0, outputs=["density", "mics"], tem="x.tem"
    )
    config.validate()


def test_validate_unknown_density_model():
    config = rc.RenderConfig(v_size=4.0, density_model="bogus")
    with pytest.raises(ValueError):
        config.validate()


def test_validate_v_size_not_positive():
    config = rc.RenderConfig(v_size=0.0)
    with pytest.raises(ValueError):
        config.validate()


def test_validate_tile_budget_not_positive():
    config = rc.RenderConfig(v_size=4.0, tile_budget_gb=0.0)
    with pytest.raises(ValueError):
        config.validate()


def test_validate_label_occupancy_at_zero():
    config = rc.RenderConfig(v_size=4.0, label_occupancy=0.0)
    with pytest.raises(ValueError):
        config.validate()


def test_validate_label_occupancy_above_one():
    config = rc.RenderConfig(v_size=4.0, label_occupancy=1.5)
    with pytest.raises(ValueError):
        config.validate()


def test_validate_label_occupancy_at_one_ok():
    config = rc.RenderConfig(v_size=4.0, label_occupancy=1.0)
    config.validate()


def test_params_maps_density_subset():
    config = rc.RenderConfig(
        v_size=4.0,
        density_model="scattering",
        resolution_A=8.0,
        gaussian_sigma_factor=0.2,
        b_factor_A2=10.0,
        ice_density_g_cm3=1.0,
        ice_texture_amplitude=0.1,
        ice_texture_length_A=5.0,
    )
    params = config.params(seed=42, tomo_index=3)
    assert isinstance(params, RenderParams)
    assert params.v_size == 4.0
    assert params.density_model == "scattering"
    assert params.resolution_A == 8.0
    assert params.gaussian_sigma_factor == 0.2
    assert params.b_factor_A2 == 10.0
    assert params.ice_density_g_cm3 == 1.0
    assert params.ice_texture_amplitude == 0.1
    assert params.ice_texture_length_A == 5.0
    assert params.seed == 42
    assert params.tomo_index == 3
    assert params.supersample == 1
    assert params.supersample_taper == 0.7
    ss = rc.RenderConfig(v_size=4.0, supersample=2, supersample_taper=0.5)
    ss_params = ss.params(seed=0, tomo_index=0)
    assert ss_params.supersample == 2
    assert ss_params.supersample_taper == 0.5


def test_supersample_defaults():
    config = rc.RenderConfig(v_size=4.0)
    assert config.supersample == 1
    assert config.supersample_taper == 0.7


@pytest.mark.parametrize("bad", [0, 1.5, True, "2"])
def test_validate_rejects_bad_supersample(bad):
    config = rc.RenderConfig(v_size=4.0, supersample=bad)
    with pytest.raises(ValueError, match="supersample must be an int"):
        config.validate()


def test_validate_accepts_supersample_two():
    rc.RenderConfig(v_size=4.0, supersample=2).validate()


@pytest.mark.parametrize("bad", [0, 1.5])
def test_validate_rejects_bad_supersample_taper(bad):
    config = rc.RenderConfig(v_size=4.0, supersample_taper=bad)
    with pytest.raises(ValueError, match="supersample_taper"):
        config.validate()


@pytest.mark.parametrize("ok", [1.0, 0.5])
def test_validate_accepts_supersample_taper(ok):
    rc.RenderConfig(v_size=4.0, supersample_taper=ok).validate()


def test_devices_auto_with_cuda(monkeypatch):
    monkeypatch.setattr(rc.torch.cuda, "is_available", lambda: True)
    monkeypatch.setattr(rc.torch.cuda, "device_count", lambda: 2)
    config = rc.RenderConfig(v_size=4.0, device="auto")
    assert config.devices() == ["cuda:0", "cuda:1"]


def test_devices_auto_without_cuda(monkeypatch):
    monkeypatch.setattr(rc.torch.cuda, "is_available", lambda: False)
    config = rc.RenderConfig(v_size=4.0, device="auto")
    assert config.devices() == ["cpu"]


def test_devices_cuda_keyword():
    config = rc.RenderConfig(v_size=4.0, device="cuda")
    assert config.devices() == ["cuda:0"]


def test_devices_cpu_keyword():
    config = rc.RenderConfig(v_size=4.0, device="cpu")
    assert config.devices() == ["cpu"]


def test_devices_comma_list_split_verbatim():
    config = rc.RenderConfig(v_size=4.0, device="cuda:0,cuda:1")
    assert config.devices() == ["cuda:0", "cuda:1"]


def test_fold_hydrogens_default_and_params():
    assert rc.RenderConfig(v_size=10.0).fold_hydrogens is True
    assert rc.RenderConfig(v_size=10.0).params(0, 0).fold_hydrogens is True
    off = rc.RenderConfig(v_size=10.0, fold_hydrogens=False)
    assert off.params(0, 0).fold_hydrogens is False
    cfg = rc.RenderConfig.from_dict({"v_size": 10, "fold_hydrogens": False})
    assert cfg.fold_hydrogens is False


@pytest.mark.parametrize(
    "device", ["auto", "cpu", "cuda", "cuda:0", "cuda:0,cuda:1"]
)
def test_valid_device_strings(device):
    rc.RenderConfig(v_size=4.0, device=device).validate()


@pytest.mark.parametrize(
    "device",
    ["cuda0", "gpu", "", "cuda:", "cuda:0, cuda:1", "cuda:0,", "cpu,cpu", 0],
)
def test_invalid_device_string_names_key_value_and_valid_values(device):
    config = rc.RenderConfig(v_size=4.0, device=device)
    with pytest.raises(ValueError) as excinfo:
        config.validate()
    message = str(excinfo.value)
    assert "'device'" in message
    assert repr(device) in message
    for valid in ("'auto'", "'cpu'", "'cuda'", "'cuda:<index>'"):
        assert valid in message


# Messages that name the section and the key, not the Python class.


def test_unknown_key_message_names_the_section_and_the_key():
    """One misspelled key: the section, the key and the likely spelling."""
    with pytest.raises(TypeError) as excinfo:
        rc.RenderConfig.from_dict({"v_size": 10.0, "output": ["density"]})
    assert str(excinfo.value) == (
        "unknown key(s) in the 'render' section: output (did you mean "
        "outputs?). Check the spelling."
    )
    assert "RenderConfig" not in str(excinfo.value)


def test_unknown_keys_are_all_listed():
    """Several keys in one message, sorted; a key with no near match."""
    section = {"v_size": 10.0, "threads": 4, "devise": "cpu", 7: "x"}
    with pytest.raises(TypeError) as excinfo:
        rc.RenderConfig.from_dict(section)
    assert str(excinfo.value) == (
        "unknown key(s) in the 'render' section: 7, devise (did you mean "
        "device?), threads. Check the spelling."
    )


def test_unknown_key_is_reported_before_a_missing_v_size():
    """``v_siz`` for ``v_size``: the misspelling is the message."""
    with pytest.raises(TypeError, match=r"v_siz \(did you mean v_size\?\)"):
        rc.RenderConfig.from_dict({"v_siz": 10.0})


def test_missing_v_size_message_names_the_section():
    """No ``v_size`` in the section and none on the command line."""
    with pytest.raises(TypeError) as excinfo:
        rc.RenderConfig.from_dict({"outputs": ["density"]})
    assert str(excinfo.value) == (
        "the 'render' section has no 'v_size' (the render voxel size in "
        "A); set it there or with --v-size."
    )


def test_v_size_from_the_overrides_is_enough():
    """``--v-size`` fills in for a section without the key."""
    config = rc.RenderConfig.from_dict({}, overrides={"v_size": 4.0})
    assert config.v_size == 4.0


@pytest.mark.parametrize(
    "key",
    [
        "v_size",
        "tile_budget_gb",
        "label_occupancy",
        "band_core_A",
        "band_core_fill_density_g_cm3",
        "supersample_taper",
    ],
)
@pytest.mark.parametrize("value", ["5.0", None, [5.0]])
def test_value_that_is_not_a_number_names_the_key(key, value):
    """Text, null or a list where a range check needs a number."""
    section = {**_base_section(), key: value}
    with pytest.raises(ValueError) as excinfo:
        rc.RenderConfig.from_dict(section)
    assert str(excinfo.value) == (
        f"render.{key} must be a number, got {value!r}"
    )


@pytest.mark.parametrize("value", [5, 5.0, True])
def test_numbers_of_any_kind_pass_as_before(value):
    """An ``int`` (YAML ``v_size: 5``) and a ``bool`` compare as numbers."""
    config = rc.RenderConfig.from_dict({"v_size": value})
    assert config.v_size == value
