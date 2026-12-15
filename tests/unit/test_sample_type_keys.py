"""Unit tests for the helicoidal network type-key lookup.

Covers ``SyntheticSample.OUTPUT_LABELS`` and the
``_type_key_for`` helper of ``add_helicoidal_network``.
"""

import pytest

from polnet.sample.sample import (
    _FILAMENT_TYPE_KEYS,
    _ROLE_TYPE_KEYS,
    SyntheticSample,
    _type_key_for,
)


class TestOutputLabels:
    def test_existing_labels_unchanged(self):
        assert SyntheticSample.OUTPUT_LABELS == {
            "membrane": 1,
            "actin": 2,
            "microtubule": 3,
            "cprotein": 4,
            "mbprotein": 5,
            "arp23": 6,
            "mt_decoration": 7,
            "mt_lumen": 8,
        }


class TestTypeKeyFor:
    @pytest.mark.parametrize("hx_type,expected", _FILAMENT_TYPE_KEYS.items())
    def test_filament_role_depends_on_hx_type(self, hx_type, expected):
        assert _type_key_for(hx_type, "filament") == expected

    @pytest.mark.parametrize("role,expected", _ROLE_TYPE_KEYS.items())
    def test_other_roles_ignore_hx_type(self, role, expected):
        for hx_type in _FILAMENT_TYPE_KEYS:
            assert _type_key_for(hx_type, role) == expected

    def test_unknown_filament_type_raises(self):
        with pytest.raises(ValueError):
            _type_key_for("nonexistent", "filament")

    def test_unknown_role_raises(self):
        with pytest.raises(ValueError):
            _type_key_for("mt", "nonexistent")
