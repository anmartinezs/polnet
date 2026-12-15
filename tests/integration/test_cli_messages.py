"""Errors of ``polnet simulate`` that name the file, the key or the list.

Each case runs the real command on a small scene with one mistake in
a model file or in the ``sample`` section and reads the error line of
``polnet.log``. The messages used to be the bare name of a key
(``'MMER_ISO'``), the name of another key, or "Input file must have a
.pns extension." without the file.
"""

import pytest
import yaml

from polnet import cli
from tests.conftest import REPO_ROOT

_DATA = REPO_ROOT / "data"


def _run(tmp_path, sample: dict, files: dict) -> tuple[int, str]:
    """Run ``polnet simulate``; return the status and the error line.

    Args:
        tmp_path: The test folder.
        sample (dict): The four lists of the ``sample`` section.
        files (dict): For each file to write under the data folder, its
            relative path and a function that edits the shipped text.
    """
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    (data_dir / "templates").symlink_to(
        _DATA / "templates", target_is_directory=True
    )
    for rpath, edit in files.items():
        target = data_dir / rpath
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(edit((_DATA / rpath).read_text()))
    config = {
        "folders": {"root": str(tmp_path), "input": "data", "output": "out"},
        "global": {"ntomos": 1, "seed": 1},
        "sample": {
            "voi_shape": [48, 48, 32],
            "voi_offset": [4, 4, 4],
            "v_size": 10.0,
            **sample,
        },
    }
    config_path = tmp_path / "scene.yaml"
    config_path.write_text(yaml.safe_dump(config))

    status = cli.app(["simulate", str(config_path)])

    log = (tmp_path / "out" / "polnet.log").read_text()
    failed = [line for line in log.splitlines() if "Pipeline failed" in line]
    assert len(failed) == 1
    return status, failed[0].split("Pipeline failed: ", 1)[1]


def _without(key: str):
    """Return an edit that drops the line of ``key`` from a model file."""

    def edit(text: str) -> str:
        lines = text.splitlines(keepends=True)
        kept = [line for line in lines if not line.startswith(key)]
        assert len(kept) == len(lines) - 1
        return "".join(kept)

    return edit


@pytest.mark.parametrize(
    "section, rpath, key",
    [
        ("pns", "in_pns/3gl1.pns", "MMER_ISO"),
        ("pns", "in_pns/3gl1.pns", "PMER_OCC"),
        ("filaments", "in_flms/actin.flms", "HX_PMER_OCC"),
        ("filaments", "in_flms/actin.flms", "FLMS_TYPE"),
    ],
)
def test_missing_required_key_names_the_file(tmp_path, section, rpath, key):
    """The error is a sentence with the file, not the bare key in quotes."""
    status, message = _run(
        tmp_path, {section: [rpath]}, {rpath: _without(key)}
    )

    assert status == 1
    assert message == (
        f"{tmp_path / 'data' / rpath}: required key {key} is missing."
    )


@pytest.mark.parametrize(
    "section, extension, listed",
    [
        ("pns", ".pns", "in_mbs/sphere.mbs"),
        ("pms", ".pms", "in_pns/3gl1.pns"),
        ("membranes", ".mbs", "in_pns/3gl1.pns"),
        ("filaments", ".flms", "in_pns/3gl1.pns"),
    ],
)
def test_file_in_the_wrong_list_names_the_file_and_the_list(
    tmp_path, section, extension, listed
):
    """A file of another kind under a list of the ``sample`` section."""
    status, message = _run(tmp_path, {section: [listed]}, {})

    assert status == 1
    assert message == (
        f"{tmp_path / 'data' / listed} does not have the {extension} "
        f"extension; the files listed under '{section}' of the 'sample' "
        "section must have it."
    )


def test_list_written_as_one_text_names_the_list(tmp_path):
    """``membranes: in_mbs/sphere.mbs`` without the list dash."""
    status, message = _run(tmp_path, {"membranes": "in_mbs/sphere.mbs"}, {})

    assert status == 1
    assert message.startswith(f"{tmp_path / 'data' / 'i'} does not have")
    assert "listed under 'membranes' of the 'sample' section" in message


def test_backend_error_names_the_key_the_value_was_written_under(tmp_path):
    """``MB_LIPID_PACKING_BACKEND = tpu``: that key, not the field's."""
    rpath = "in_mbs/sphere.mbs"
    status, message = _run(
        tmp_path,
        {"membranes": [rpath]},
        {rpath: lambda text: text + "\nMB_LIPID_PACKING_BACKEND = tpu\n"},
    )

    assert status == 1
    assert message.startswith("MB_LIPID_PACKING_BACKEND must be one of (")
    assert message.endswith("got 'tpu'")
    assert "MB_LIPID_FIELD_BACKEND" not in message


def test_field_backend_error_still_names_its_own_key(tmp_path):
    """``MB_LIPID_FIELD_BACKEND = tpu`` was named well and still is."""
    rpath = "in_mbs/sphere.mbs"
    status, message = _run(
        tmp_path,
        {"membranes": [rpath]},
        {rpath: lambda text: text + "\nMB_LIPID_FIELD_BACKEND = tpu\n"},
    )

    assert status == 1
    assert message.startswith("MB_LIPID_FIELD_BACKEND must be one of (")
