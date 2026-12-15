"""``pipeline.stale_renders``: render files in the folders a run writes."""

import pytest

from polnet.pipeline import stale_renders

_RENDER_5A = [
    "tomo_001_den_5A.mrc",
    "tomo_001_inst_5A.mrc",
    "tomo_001_lbl_5A.mrc",
    "tomo_001_mics_5A.mrc",
    "tomo_001_rec_5A.mrc",
    "tomo_001_render_5A.json",
]
_NOT_RENDER = [
    "tomo_001_band_001.mrc",
    "tomo_001_mbs.vtp",
    "tomo_001_motifs.parquet",
    "tomo_001_motif_list.csv",
    "tomo_001_poly_den.vtp",
    "tomo_001_poly_skel.vtp",
    "tomo_001_sidecar.json",
    "tomo_001_render_5A.mrc",
    "tomo_001_den_5A.json",
    "notes_den_5A.mrc",
]


def _touch(folder, names):
    """Create ``folder`` and an empty file for each name."""
    folder.mkdir(parents=True, exist_ok=True)
    for name in names:
        (folder / name).write_text("")


def test_lists_the_volumes_and_the_record_and_nothing_else(tmp_path):
    """The six render files of one voxel size, sorted by name."""
    _touch(tmp_path / "Tomo001", _RENDER_5A + _NOT_RENDER)

    assert stale_renders(tmp_path, 1) == {"Tomo001": _RENDER_5A}


def test_lists_the_tem_folders_with_a_trailing_slash(tmp_path):
    """``tem_<v>A`` is a render output too; other folders are not."""
    _touch(tmp_path / "Tomo001", _RENDER_5A)
    for name in ("tem_5A", "tem_7.5A", "tem", "tem_5", "templates", "x5A"):
        (tmp_path / "Tomo001" / name).mkdir()
    (tmp_path / "Tomo001" / "tem_10A").write_text("a file, not a folder")

    found = stale_renders(tmp_path, 1)

    assert found == {"Tomo001": ["tem_5A/", "tem_7.5A/"] + _RENDER_5A}


def test_a_tem_folder_alone_is_listed(tmp_path):
    """The volumes were deleted and the work folder left."""
    (tmp_path / "Tomo001" / "tem_5A").mkdir(parents=True)

    assert stale_renders(tmp_path, 1) == {"Tomo001": ["tem_5A/"]}


_ALL_10A = [
    "tem_10A/",
    "tomo_001_den_10A.mrc",
    "tomo_001_inst_10A.mrc",
    "tomo_001_lbl_10A.mrc",
    "tomo_001_mics_10A.mrc",
    "tomo_001_rec_10A.mrc",
]


@pytest.mark.parametrize(
    "outputs, left",
    [
        (None, []),
        (["density", "labels", "instances", "mics", "rec"], []),
        (["density"], _ALL_10A[:1] + _ALL_10A[2:]),
        (["density", "labels"], [_ALL_10A[0], *_ALL_10A[2:3], *_ALL_10A[4:]]),
        (["density", "mics"], [_ALL_10A[2], _ALL_10A[3], _ALL_10A[5]]),
        (["density", "mics", "rec"], [_ALL_10A[2], _ALL_10A[3]]),
        ([], _ALL_10A),
    ],
)
def test_keep_outputs_leaves_out_only_what_the_run_writes(
    tmp_path, outputs, left
):
    """At the run's voxel size: its outputs, the record, its tem folder."""
    names = _ALL_10A[1:] + ["tomo_001_render_10A.json"]
    _touch(tmp_path / "Tomo001", names + ["tomo_001_den_5A.mrc"])
    (tmp_path / "Tomo001" / "tem_10A").mkdir()

    found = stale_renders(tmp_path, 1, keep_v_size=10.0, keep_outputs=outputs)

    assert found == {"Tomo001": sorted(left + ["tomo_001_den_5A.mrc"])}


def test_keep_outputs_does_not_reach_another_voxel_size(tmp_path):
    """Every render at 5 A is listed whatever the run renders at 10 A."""
    _touch(tmp_path / "Tomo001", _RENDER_5A)
    (tmp_path / "Tomo001" / "tem_5A").mkdir()

    found = stale_renders(
        tmp_path, 1, keep_v_size=10.0, keep_outputs=["density", "mics"]
    )

    assert found == {"Tomo001": ["tem_5A/"] + _RENDER_5A}


def test_a_folder_without_render_files_is_left_out(tmp_path):
    """Sample files only: the result is empty."""
    _touch(tmp_path / "Tomo001", _NOT_RENDER)

    assert not stale_renders(tmp_path, 1)


@pytest.mark.parametrize(
    "keep, tags",
    [(None, ["10", "5", "7.5"]), (10.0, ["5", "7.5"]), (7.5, ["10", "5"])],
)
def test_keep_v_size_drops_the_files_of_that_voxel_size(tmp_path, keep, tags):
    """The voxel size is matched as the render writes it (``%g``)."""
    _touch(
        tmp_path / "Tomo001",
        [f"tomo_001_den_{tag}A.mrc" for tag in ("5", "7.5", "10")],
    )

    found = stale_renders(tmp_path, 1, keep_v_size=keep)

    assert found == {"Tomo001": [f"tomo_001_den_{tag}A.mrc" for tag in tags]}


def test_only_tomo_001_to_n_tomos_are_read(tmp_path):
    """Folders past ``n_tomos`` or with another name are not this run's."""
    for name in ("Tomo001", "Tomo002", "Tomo003", "Tomo2", "TomoX", "Other"):
        _touch(tmp_path / name, ["tomo_001_den_5A.mrc"])
    (tmp_path / "Tomo004").write_text("a file, not a folder")

    found = stale_renders(tmp_path, 2)

    assert list(found) == ["Tomo001", "Tomo002"]


def test_a_folder_named_like_a_render_file_is_not_listed(tmp_path):
    """Only files count."""
    (tmp_path / "Tomo001" / "tomo_001_den_5A.mrc").mkdir(parents=True)

    assert not stale_renders(tmp_path, 1)


@pytest.mark.parametrize("n_tomos", [None, "2", 1.0, 0, -1])
def test_an_unusable_number_of_tomograms_gives_nothing(tmp_path, n_tomos):
    """The sample stage reports a wrong ``global.ntomos`` itself."""
    _touch(tmp_path / "Tomo001", _RENDER_5A)

    assert not stale_renders(tmp_path, n_tomos)


def test_a_missing_output_folder_gives_nothing(tmp_path):
    """A first run: there is no folder to look into."""
    assert not stale_renders(tmp_path / "nope", 3)
