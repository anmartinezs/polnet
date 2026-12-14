"""Unit tests for the lipid adapter (``sample/membranes/lipids.py``).

The placement tests need the committed POPC ensemble and are skipped
cleanly when it is absent.
"""

import numpy as np
import pytest

from polnet.motifs.table import KIND_LIPID, MOTIF_DTYPE
from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.lipid import heavy_mask
from polnet.sample.membranes.placement import BilayerPlacement
from polnet.utils.affine import quat_to_mat


def max_abs_d_sphere(
    placement: BilayerPlacement,
    center_a,
    radius_a: float,
    heavy_only: bool = True,
) -> float:
    """Largest ``|d|`` of any placed atom on a sphere, ``d = |x - c| - R``.

    **Test oracle only**; production uses :func:`max_abs_d` on the
    mesh-distance field.
    """
    center = np.asarray(center_a, dtype=np.float64).reshape(3)
    worst = 0.0
    for lipid in placement.lipids:
        xyz = lipid.positions
        if heavy_only:
            xyz = xyz[heavy_mask(lipid.elements)]
        d = np.abs(np.linalg.norm(xyz - center, axis=1) - float(radius_a))
        worst = max(worst, float(d.max()))
    return worst


def test_sphere_distance_field_is_on_the_voi_grid():
    field = lp.sphere_distance_field(
        [50.0, 60.0, 70.0], 30.0, (12, 14, 16), 10.0
    )
    assert field.values.shape == (16, 14, 12)  # (nz, ny, nx)
    assert field.spacing == 10.0
    assert np.array_equal(field.origin, np.zeros(3))
    # node (i, j, k) is the voxel centre (i, j, k) * v_size: (5, 6, 7) is
    # the sphere's centre, d = -R there; (0, 0, 0) is the VOI origin
    assert field.values[7, 6, 5] == pytest.approx(-30.0)
    assert field.values[0, 0, 0] == pytest.approx(
        np.linalg.norm([50.0, 60.0, 70.0]) - 30.0
    )
    assert field.values[0, 0, 0] > 0.0


def test_band_mask_is_xyz_ordered_and_symmetric():
    field = lp.sphere_distance_field(
        [60.0, 60.0, 60.0], 30.0, (13, 13, 13), 10.0
    )
    band = lp.band_mask(field, 12.0)
    assert band.shape == (13, 13, 13)
    assert band.dtype == bool
    # voxel centres at 10 A: |d| <= 12 keeps radii 20..40 A, that is,
    # distances 20, 30, 40
    assert band[6, 6, 6 + 3] and band[6, 6, 6 + 4]  # r = 30, 40
    assert not band[6, 6, 6 + 5]  # r = 50
    assert not band[6, 6, 6]  # centre, |d| = 30
    assert np.array_equal(band, band.transpose(1, 0, 2))


def test_canonical_wxyz_matches_polnet_matrix():
    rng = np.random.default_rng(3)
    from scipy.spatial.transform import Rotation

    for _ in range(20):
        rotation = Rotation.random(random_state=rng).as_matrix()
        q = lp.canonical_wxyz(rotation)
        assert q[0] >= 0.0
        assert np.linalg.norm(q) == pytest.approx(1.0)
        np.testing.assert_allclose(quat_to_mat(q), rotation, atol=1e-12)


def test_lipid_rng_is_deterministic_and_seed_list():
    a = lp.lipid_rng(42, 1, 3).random(4)
    b = lp.lipid_rng(42, 1, 3).random(4)
    c = lp.lipid_rng(42, 2, 3).random(4)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)
    assert lp.seed_list(42, 1, 3) == [42, 1, 3]
    assert lp.seed_list(None, 1, 3) is None


def test_d_max_from_ensemble_heavy_only(popc_ensemble):
    d_heavy = lp.d_max_from_ensemble(popc_ensemble, 19.55, heavy_only=True)
    d_all = lp.d_max_from_ensemble(popc_ensemble, 19.55, heavy_only=False)
    assert 19.55 < d_heavy < d_all < 30.0
    assert d_heavy == pytest.approx(25.44, abs=0.05)


def test_placement_rows_and_reconstruction(popc_ensemble):
    """Rows are one per placed lipid inside bg_voi; the rotation stored as
    a canonical wxyz quaternion reproduces the engine's placed atoms."""
    shape = (30, 30, 30)
    v = 10.0
    center = np.array([150.0, 150.0, 150.0])
    field = lp.sphere_distance_field(center, 60.0, shape, v)
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=19.55,
        area_per_lipid_a2=64.0,
        sampling_depth_a=15.133,
        rng=lp.lipid_rng(0, 1, 1),
    )
    bg_voi = np.zeros(shape, dtype=bool)
    bg_voi[4:-4, 4:-4, 4:-4] = True
    motifs, n_dropped = lp.to_motifs(
        placement, label=7, bg_voi=bg_voi, v_size=v
    )
    assert motifs.dtype == MOTIF_DTYPE
    assert len(motifs) + n_dropped == len(placement)
    assert n_dropped == 0
    assert set(motifs["label"].tolist()) == {7}
    assert set(motifs["polymer"].tolist()) == {0, 1}
    assert motifs["monomer"].min() >= 1 and motifs["monomer"].max() <= len(
        popc_ensemble
    )
    n_outer = int((motifs["polymer"] == 0).sum())
    assert n_outer == len(placement.outer)

    # reconstruction identity, row by row, against the engine's own atoms
    records = [*placement.outer, *placement.inner]
    for row, record in zip(motifs, records):
        template = popc_ensemble[row["monomer"] - 1]
        local = template.positions - template.positions[template.head_index]
        q = np.array([row["q1"], row["q2"], row["q3"], row["q4"]])
        posed = (
            np.array([row["x"], row["y"], row["z"]]) + local @ quat_to_mat(q).T
        )
        np.testing.assert_allclose(posed, record.lipid.positions, atol=1e-9)
        # leaflet from the sign of d at the anchor
        d = np.linalg.norm(record.anchor - center) - 60.0
        assert row["polymer"] == (0 if d > 0 else 1)

    # the measured envelope covers every heavy atom and is never below
    # the a-priori d_max by construction of the caller
    envelope = max_abs_d_sphere(placement, center, 60.0)
    assert envelope < 30.0


def test_to_motifs_drops_rows_outside_bg_voi(popc_ensemble):
    shape = (30, 30, 30)
    v = 10.0
    field = lp.sphere_distance_field([150.0, 150.0, 150.0], 60.0, shape, v)
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=19.55,
        area_per_lipid_a2=64.0,
        sampling_depth_a=15.133,
        rng=lp.lipid_rng(0, 1, 1),
    )
    bg_voi = np.zeros(shape, dtype=bool)
    bg_voi[:, :, :15] = True  # keep only the lower half
    motifs, n_dropped = lp.to_motifs(
        placement, label=1, bg_voi=bg_voi, v_size=v
    )
    assert 0 < len(motifs) < len(placement)
    assert len(motifs) + n_dropped == len(placement)
    assert np.all(np.round(motifs["z"] / v) < 15)


def test_template_codes_checks_registry_model(registry):
    if "popc_c001" not in registry:
        pytest.skip("lipid conformer templates not registered")
    codes = lp.template_codes("popc_c", 200, registry)
    assert codes[0] == "popc_c001" and codes[-1] == "popc_c200"
    with pytest.raises(KeyError):
        lp.template_codes("popc_c", 201, registry)


def test_midsurface_poly_is_a_sphere_mesh_in_angstrom():
    field = lp.sphere_distance_field(
        [100.0, 100.0, 100.0], 50.0, (21, 21, 21), 10.0
    )
    poly = lp.midsurface_poly(field)
    assert poly.GetNumberOfPoints() > 100
    assert poly.GetNumberOfCells() > 100
    pts = np.array([poly.GetPoint(i) for i in range(poly.GetNumberOfPoints())])
    radii = np.linalg.norm(pts - 100.0, axis=1)
    assert np.allclose(radii, 50.0, atol=0.5)
    assert KIND_LIPID == "lipid"


# ----------------------------------------------------------------------------
# The mesh-distance path, the same for every shape
# ----------------------------------------------------------------------------


def _sphere_shape(center, radius, shape, v):
    x, y, z = np.meshgrid(*(v * np.arange(n) for n in shape), indexing="ij")
    return (
        np.sqrt(
            (x - center[0]) ** 2 + (y - center[1]) ** 2 + (z - center[2]) ** 2
        )
        - radius
    ).astype(np.float32)


def test_routing_helpers():
    assert lp.is_lipid_membrane({"MB_TYPE": "lipid_sphere"})
    assert lp.is_lipid_membrane(
        {"MB_TYPE": "ellipsoid", "MB_LIPID_ENSEMBLE": "x.pdb"}
    )
    assert not lp.is_lipid_membrane({"MB_TYPE": "ellipsoid"})
    assert lp.generator_type({"MB_TYPE": "lipid_sphere"}) == "sphere"
    assert lp.generator_type({"MB_TYPE": "toroid"}) == "toroid"
    with pytest.raises(KeyError):
        lp.generator_type({})


def test_shape_field_is_a_transposed_view_on_the_voi_grid():
    shape = _sphere_shape([50.0, 60.0, 70.0], 30.0, (12, 14, 16), 10.0)
    field = lp.shape_field(shape, 10.0)
    assert field.values.shape == (16, 14, 12)
    assert field.spacing == 10.0 and np.array_equal(field.origin, np.zeros(3))
    assert field.values[7, 6, 5] == shape[5, 6, 7] == pytest.approx(-30.0)
    assert np.shares_memory(field.values, shape)


def test_mesh_distance_field_matches_the_sphere_oracle():
    """The mesh distance of a sphere's shape field on polnet's own grid
    against the closed form (test oracle), 10 A voxel, r = 150 A."""
    center, radius, shape_vox, v = (
        [230.0, 250.0, 210.0],
        150.0,
        (46, 46, 46),
        10.0,
    )
    shape_xyz = _sphere_shape(center, radius, shape_vox, v)
    field = lp.build_distance_field(shape_xyz, v)[0]
    oracle = lp.sphere_distance_field(center, radius, shape_vox, v)
    assert field.values.shape == oracle.values.shape == (46, 46, 46)
    assert field.values.dtype == np.float64
    # float32-quantised, as the band .mrc will hold it
    assert np.array_equal(
        field.values, field.values.astype(np.float32).astype(np.float64)
    )
    err = np.abs(field.values - oracle.values)
    shell = (np.abs(oracle.values) >= 10.0) & (np.abs(oracle.values) <= 30.0)
    assert np.percentile(err[shell], 95) <= 0.5
    assert np.array_equal(field.values < 0.0, oracle.values < 0.0)
    assert float(np.abs(field.values).max()) == lp.DEFAULT_MESH_BOUND_A


def test_field_values_at_is_trilinear_and_clamped():
    center, radius, shape_vox, v = (
        [100.0, 100.0, 100.0],
        50.0,
        (21, 21, 21),
        10.0,
    )
    field = lp.sphere_distance_field(center, radius, shape_vox, v)
    # exact at the nodes
    nodes = np.array(
        [[0.0, 0.0, 0.0], [50.0, 60.0, 70.0], [200.0, 200.0, 200.0]]
    )
    for p in nodes:
        i, j, k = (p / v).astype(int)
        assert (
            lp.field_values_at(field, p[None, :])[0] == field.values[k, j, i]
        )
    # linear along an edge, mean of the two nodes at the midpoint
    mid = lp.field_values_at(field, np.array([[105.0, 100.0, 100.0]]))[0]
    assert mid == pytest.approx(
        0.5 * (field.values[10, 10, 10] + field.values[10, 10, 11])
    )
    # outside the box it reads the nearest face, never NaN
    out = lp.field_values_at(field, np.array([[-30.0, 500.0, 100.0]]))[0]
    assert np.isfinite(out) and out == field.values[10, 20, 0]


def test_field_from_xyz_round_trips_the_band_array():
    shape_vox, v = (20, 18, 16), 10.0
    shape_xyz = _sphere_shape([100.0, 90.0, 80.0], 40.0, shape_vox, v)
    field = lp.build_distance_field(shape_xyz, v)[0]
    xyz = np.ascontiguousarray(
        field.values.transpose(2, 1, 0), dtype=np.float32
    )
    assert xyz.shape == shape_vox
    back = lp.field_from_xyz(xyz, v)
    assert np.array_equal(back.values, field.values)
    assert back.spacing == v


def test_analytic_oracle_vanishes_on_each_generator_zero_set():
    """The oracle's frame conventions (rotation about the VOI centre, the
    toroid's level-1 tube radius) are checked against the generators'
    own shape fields: where the shape is ~0 the oracle is ~0."""
    from polnet.sample.membranes.mb_ellipsoid import EllipGen
    from polnet.sample.membranes.mb_sphere import SphGen
    from polnet.sample.membranes.mb_toroid import TorGen

    shape_vox, v = (36, 34, 32), 10.0
    centre = (170.0, 160.0, 150.0)
    gens = [
        SphGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            40.0,
            200.0,
            center=centre,
            radius=100.0,
        ),
        EllipGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            0.9,
            40.0,
            center=centre,
            axes=(120.0, 80.0, 60.0),
            rot_q=(0.8, 0.3, -0.4, 0.2),
        ),
        TorGen(
            (30, 30),
            (0.001, 0.002),
            0.0,
            40.0,
            300.0,
            center=centre,
            radii=(100.0, 45.0),
            rot_q=(0.6, -0.5, 0.3, 0.55),
        ),
    ]
    for gen in gens:
        mb = gen.build(shape_vox, v)
        field = lp.build_distance_field(mb.shape, v)[0]
        points, _ = lp.marching_cubes(field, 0.0)
        d = lp.analytic_signed_distance(mb.geometry, points)
        assert np.percentile(np.abs(d), 95) < 0.5, mb.geometry["type"]
        # and its sign agrees with the shape field away from the surface
        x, y, z = np.meshgrid(
            *(v * np.arange(n) for n in shape_vox), indexing="ij"
        )
        grid = np.stack([x.ravel(), y.ravel(), z.ravel()], 1)
        d_grid = lp.analytic_signed_distance(mb.geometry, grid).reshape(
            shape_vox
        )
        away = np.abs(d_grid) > 3.0
        assert np.all((d_grid[away] < 0) == (mb.shape[away] < 0)), mb.geometry[
            "type"
        ]
    with pytest.raises(NotImplementedError):
        lp.analytic_signed_distance(
            {"type": "curvatubes", "center_A": [0, 0, 0]}, np.zeros((1, 3))
        )


def test_midsurface_poly_carries_inward_normals():
    field = lp.sphere_distance_field(
        [100.0, 100.0, 100.0], 50.0, (21, 21, 21), 10.0
    )
    poly = lp.midsurface_poly(field)
    normals = poly.GetPointData().GetNormals()
    assert (
        normals is not None
        and normals.GetNumberOfTuples() == poly.GetNumberOfPoints()
    )
    from vtk.util import numpy_support

    n = numpy_support.vtk_to_numpy(normals)
    pts = numpy_support.vtk_to_numpy(poly.GetPoints().GetData())
    radial = (pts - 100.0) / np.linalg.norm(pts - 100.0, axis=1, keepdims=True)
    # inward: minus the field gradient, the vtkMarchingCubes convention of
    # the parametric generators (negative-inside implicit)
    assert np.mean(np.sum(n * radial, axis=1)) < -0.99


def test_max_abs_d_on_the_field_agrees_with_the_sphere_oracle(popc_ensemble):
    shape, v = (30, 30, 30), 10.0
    center = [150.0, 150.0, 150.0]
    shape_xyz = _sphere_shape(center, 60.0, shape, v)
    field = lp.build_distance_field(shape_xyz, v)[0]
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=19.55,
        area_per_lipid_a2=64.0,
        sampling_depth_a=15.133,
        rng=lp.lipid_rng(0, 1, 1),
    )
    env_field = lp.max_abs_d(placement, field)
    env_oracle = max_abs_d_sphere(placement, center, 60.0)
    assert 19.55 < env_field < 30.0
    # r = 60 A at a 10 A voxel is the high-curvature end: the field's
    # |d| at ~25 A is off the closed form by a few tenths
    assert abs(env_field - env_oracle) < 1.0


def test_field_geometry_block():
    g = lp.field_geometry(10.0, (4, 5, 6), {"type": "sphere", "radius_A": 1.0})
    assert g["type"] == lp.FIELD_GEOMETRY_TYPE == "field"
    assert (
        g["field"] is None
        and g["spacing_A"] == 10.0
        and g["shape_vox"] == [4, 5, 6]
    )
    assert g["construction"]["method"] == "mesh_distance"
    assert g["construction"]["edge_A"] == lp.DEFAULT_MESH_EDGE_A == 2.0
    assert g["construction"]["bound_A"] == lp.DEFAULT_MESH_BOUND_A == 60.0
    assert g["shape"] == {"type": "sphere", "radius_A": 1.0}
