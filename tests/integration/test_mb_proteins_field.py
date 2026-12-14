"""Membrane proteins on an atomistic lipid membrane: the field path.

A lipid sphere is placed first (membranes before proteins), then a
``.pms`` code: every row must sit on the level set ``d = s * PMER_DEPTH_A``
of the membrane's distance field with its transmembrane axis (template
``+z``) along ``s * grad d``, each placed monomer's membrane domain must be
the band, and the label registry entry must carry the ``membrane`` block.
The side and depth keys (``PMER_SIDE``, ``PMER_REVERSE_NORMALS``,
``PMER_DEPTH_A``, ``MMER_CENTER``) are validated per path. The lipids
the proteins displace are removed, whole, exactly those
with a heavy atom within ``PMER_CLASH_A`` of a protein heavy atom, and the
counts are booked in the registry and the sidecar.

Needs the registered ``popc_c001..popc_c200`` templates and the
``pdb_mb_5tqq`` template.
"""

import random

import numpy as np
import pytest
from vtk.util import numpy_support

from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.field import gradient_normals_at
from polnet.sample.pms.pm import PmGen
from polnet.sample.pms.pm_field import SAWLCPolyField
from polnet.sample.sample import SyntheticSample
from polnet.utils.affine import quat_to_mat
from tests.conftest import POPC_LIPID_KEYS, REPO_ROOT

V_SIZE = 10.0
SHAPE = (50, 50, 50)
CENTRE = (250.0, 250.0, 250.0)
RADIUS = 120.0
CODE = "pdb_mb_5tqq"
LIPID_PARAMS = {
    "MB_TYPE": "lipid_sphere",
    "MB_CENTER_A": CENTRE,
    "MB_RADIUS_A": RADIUS,
    **POPC_LIPID_KEYS,
}


def _pm_params(**extra):
    params = {
        "MMER_ID": CODE,
        "MMER_ISO": 0.046,
        "PMER_L": 1.2,
        "PMER_L_MAX": 3000,
        "PMER_OCC": 20,
        "PMER_OVER_TOL": 0.1,
    }
    params.update(extra)
    return params


@pytest.fixture(scope="module")
def registry_ok(registry):
    if "popc_c001" not in registry or CODE not in registry:
        pytest.skip(
            "lipid conformer or membrane-protein templates not registered"
        )
    if not (REPO_ROOT / "data" / LIPID_PARAMS["MB_LIPID_ENSEMBLE"]).is_file():
        pytest.skip("POPC ensemble PDB not present")
    return registry


def _lipid_sample(registry, seed=3):
    random.seed(seed)
    np.random.seed(seed)
    sample = SyntheticSample(shape=SHAPE, v_size=V_SIZE, offset=(4, 4, 4))
    sample.add_set_lipid_membranes(
        dict(LIPID_PARAMS),
        registry,
        data_path=REPO_ROOT / "data",
        tomo_index=1,
        seed=seed,
    )
    return sample


def _protein_rows(sample):
    entries = [e for e in sample.label_registry if e["type"] == "mbprotein"]
    assert len(entries) == 1
    rows = sample.motifs[sample.motifs["label"] == entries[0]["label"]]
    assert len(rows) > 0
    xyz = np.stack([rows["x"], rows["y"], rows["z"]], 1)
    axes = np.array(
        [quat_to_mat([r["q1"], r["q2"], r["q3"], r["q4"]])[:, 2] for r in rows]
    )
    return entries[0], xyz, axes


@pytest.mark.parametrize(
    "extra, sign, depth",
    [({}, 1.0, 0.0), ({"PMER_SIDE": "inner", "PMER_DEPTH_A": 4.0}, -1.0, 4.0)],
)
def test_rows_are_framed_by_the_field(registry_ok, extra, sign, depth):
    sample = _lipid_sample(registry_ok)
    field = sample._lipid_fields[1]
    # the field the proteins read is the band array itself, not a copy
    assert np.shares_memory(field.values, sample._membranes[0]["_distance"])

    np.random.seed(5)
    random.seed(5)
    sample.add_set_mb_proteins(_pm_params(**extra), registry=registry_ok)
    entry, xyz, axes = _protein_rows(sample)

    # template +z along s * grad d, anchor on d = s * depth
    normals = gradient_normals_at(field, xyz)
    cos = np.einsum("ij,ij->i", axes, sign * normals)
    assert np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))).max() < 1e-3
    d = lp.field_values_at(field, xyz)
    assert np.abs(d - sign * depth).max() < 1e-3

    spec = registry_ok[CODE].membrane
    assert entry["membrane"] == {
        "entity": 1,
        "side": "outer" if sign > 0 else "inner",
        "depth_A": depth,
        "half_thickness_A": spec.half_thickness_A,
        "frame_source": spec.source,
        "needs_review": spec.needs_review,
        "d_max_A": sample._membranes[0]["d_max_A"],
        "remove_lipids": True,
        "clash_A": 3.0,
    }


def test_rows_are_deterministic(registry_ok):
    tables = []
    for _ in range(2):
        sample = _lipid_sample(registry_ok)
        np.random.seed(5)
        random.seed(5)
        sample.add_set_mb_proteins(_pm_params(), registry=registry_ok)
        tables.append(sample.motifs)
    assert len(tables[0]) == len(tables[1])
    assert tables[0].tobytes() == tables[1].tobytes()


def test_membrane_domain_is_the_band(registry_ok):
    sample = _lipid_sample(registry_ok)
    field = sample._lipid_fields[1]
    d_max = sample._membranes[0]["d_max_A"]
    gen = PmGen.from_params(
        _pm_params(), registry_ok, surf_dec=0.9, v_size=V_SIZE, field_path=True
    )
    gen.set_scale(V_SIZE)
    poly = lp.midsurface_poly(field, sample._bg_voi)
    np.random.seed(2)
    for side in ("outer", "inner"):
        s = 1.0 if side == "outer" else -1.0
        for vertex in (0, poly.GetNumberOfPoints() // 2):
            chain = SAWLCPolyField(
                poly,
                100.0,
                gen.surf,
                field,
                d_max,
                side=side,
                p0=poly.GetPoint(vertex),
            )
            surf = chain.get_monomer(-1).vtp
            xyz = numpy_support.vtk_to_numpy(surf.GetPoints().GetData())
            domain = numpy_support.vtk_to_numpy(
                surf.GetPointData().GetArray("mb_domain")
            )
            # the voxel overlap_voi reads for each vertex, read on the field
            idx = np.round(xyz.astype(np.float64) * (1.0 / V_SIZE)).astype(int)
            d = field.values[idx[:, 2], idx[:, 1], idx[:, 0]]
            # the band, plus everything beyond it on the template's -z
            # side (left unchecked, as the mesh path's z <= h domain is)
            np.testing.assert_array_equal(domain > 0, s * d <= d_max)
            assert (np.abs(d) <= d_max).any() and (s * d > d_max).any()


def test_mmer_center_is_refused_on_the_field_path(registry_ok):
    sample = _lipid_sample(registry_ok)
    with pytest.raises(ValueError, match="MMER_CENTER"):
        sample.add_set_mb_proteins(
            _pm_params(MMER_CENTER=(10.0, 10.0, 10.0)), registry=registry_ok
        )


@pytest.mark.parametrize(
    "extra, field_path, match",
    [
        ({"PMER_DEPTH_A": 3.0}, False, "PMER_DEPTH_A"),
        (
            {"PMER_SIDE": "inner", "PMER_REVERSE_NORMALS": True},
            True,
            "contradicts",
        ),
        ({"PMER_SIDE": "up"}, True, "PMER_SIDE"),
    ],
)
def test_side_and_depth_keys_are_validated(
    registry_ok, extra, field_path, match
):
    with pytest.raises(ValueError, match=match):
        PmGen.from_params(
            _pm_params(**extra),
            registry_ok,
            surf_dec=0.9,
            v_size=V_SIZE,
            field_path=field_path,
        )


@pytest.mark.parametrize(
    "extra, side",
    [
        ({}, "outer"),
        ({"PMER_REVERSE_NORMALS": False}, "inner"),
        ({"PMER_SIDE": "inner"}, "inner"),
        ({"PMER_SIDE": "Outer", "PMER_REVERSE_NORMALS": True}, "outer"),
    ],
)
def test_side_defaults_to_reverse_normals(registry_ok, extra, side):
    gen = PmGen.from_params(
        _pm_params(**extra), registry_ok, surf_dec=0.9, v_size=V_SIZE
    )
    assert gen.side == side
    # the mesh path reads the same choice through reverse_normals
    assert gen.reverse_normals == (side == "outer")


# ----------------------------------------------------- displaced lipids
def _lipid_clash_distance(sample, registry, rows):
    """Return the closest distance of each lipid row to a membrane protein.

    The distance is between heavy atoms.
    """
    from scipy.spatial import cKDTree

    from polnet.sample.membranes.displacement import pose_rows
    from polnet.templates import cache as tc

    proteins = [e for e in sample.label_registry if e["type"] == "mbprotein"]
    p_xyz = np.concatenate(
        [
            pose_rows(
                tc.atoms(registry, e["template"]),
                sample.motifs[sample.motifs["label"] == e["label"]],
            ).reshape(-1, 3)
            for e in proteins
        ]
    )
    tree = cKDTree(p_xyz)
    lipid = next(
        e for e in sample.label_registry if e["kind"] == lp.LIPID_KIND
    )
    out = np.full(len(rows), np.inf)
    for ref in np.unique(rows["monomer"]).tolist():
        sel = np.nonzero(rows["monomer"] == ref)[0]
        xyz = pose_rows(
            tc.atoms(registry, lipid["templates"][ref - 1]), rows[sel]
        )
        d, _ = tree.query(xyz.reshape(-1, 3))
        out[sel] = d.reshape(len(sel), -1).min(axis=1)
    return out


def _sample_with_proteins(registry, **extra):
    sample = _lipid_sample(registry)
    np.random.seed(5)
    random.seed(5)
    sample.add_set_mb_proteins(_pm_params(**extra), registry=registry)
    return sample


def test_displaced_lipids_are_removed(registry_ok):
    sample = _sample_with_proteins(registry_ok)
    before = sample.motifs.copy()
    sample.remove_displaced_lipids(registry_ok)
    after = sample.motifs
    lipid = next(
        e for e in sample.label_registry if e["kind"] == lp.LIPID_KIND
    )
    protein = next(
        e for e in sample.label_registry if e["type"] == "mbprotein"
    )
    is_lipid_b = before["label"] == lipid["label"]
    is_lipid_a = after["label"] == lipid["label"]

    # only lipid rows go, the rest is untouched
    assert after[~is_lipid_a].tobytes() == before[~is_lipid_b].tobytes()
    n_removed = int(is_lipid_b.sum() - is_lipid_a.sum())
    assert 0 < n_removed < 0.5 * is_lipid_b.sum()

    # exact: no survivor within 3 A, every removed lipid within 3 A
    kept_rows = {r.tobytes() for r in after[is_lipid_a]}
    lipid_b = before[is_lipid_b]
    removed = np.array([r.tobytes() not in kept_rows for r in lipid_b])
    assert removed.sum() == n_removed
    dist = _lipid_clash_distance(sample, registry_ok, lipid_b)
    assert dist[~removed].min() >= 3.0
    assert dist[removed].max() < 3.0

    # counts: registry (net of the removal), sidecar
    block = lipid["lipid"]
    assert block["n_removed_by_proteins"] == n_removed
    assert block["removed_by"] == {str(protein["label"]): n_removed}
    assert block["n_rows"] == int(is_lipid_a.sum())
    assert (
        block["n_outer"] + block["n_inner"] - block["n_dropped_border"]
        == block["n_rows"]
    )
    membrane = sample.membranes[0]
    assert membrane["n_removed_by_proteins"] == n_removed
    assert membrane["proteins"] == [protein["label"]]


def test_remove_lipids_false_keeps_every_row(registry_ok):
    sample = _sample_with_proteins(registry_ok, PMER_REMOVE_LIPIDS=False)
    before = sample.motifs.copy()
    sample.remove_displaced_lipids(registry_ok)
    assert sample.motifs.tobytes() == before.tobytes()
    lipid = next(
        e for e in sample.label_registry if e["kind"] == lp.LIPID_KIND
    )
    assert lipid["lipid"]["n_removed_by_proteins"] == 0
    assert lipid["lipid"]["removed_by"] == {}
    assert sample.membranes[0]["proteins"] == []
    protein = next(
        e for e in sample.label_registry if e["type"] == "mbprotein"
    )
    assert protein["membrane"]["remove_lipids"] is False


def test_no_membrane_proteins_no_pass(registry_ok):
    sample = _lipid_sample(registry_ok)
    before = sample.motifs.copy()
    sample.remove_displaced_lipids(registry_ok)
    assert sample.motifs.tobytes() == before.tobytes()
    lipid = next(
        e for e in sample.label_registry if e["kind"] == lp.LIPID_KIND
    )
    assert "n_removed_by_proteins" not in lipid["lipid"]
    assert "proteins" not in sample.membranes[0]
