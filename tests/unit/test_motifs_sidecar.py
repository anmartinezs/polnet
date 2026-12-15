"""Unit tests for ``polnet.motifs.sidecar``."""

from polnet.motifs.sidecar import read_sidecar, write_sidecar

_SIDECAR = {
    "schema_version": "3.0",
    "seed": 42,
    "extent_A": [3000.0, 3000.0, 2500.0],
    "templates": {"6dpv_dimer_tails": "9b313be4..."},
    "membranes": [
        {"entity": 1, "thickness_A": 30.0, "vtp": "tomo_001_mbs.vtp"}
    ],
}


def test_round_trip(tmp_path):
    path = tmp_path / "sidecar.json"
    write_sidecar(path, _SIDECAR)
    assert read_sidecar(path) == _SIDECAR
