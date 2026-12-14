"""Unit tests of the opt-in GPU route of the mesh distance field.

The route is ``sample/membranes/field_gpu.py``.

Pinned on every machine: the ``.mbs`` key ``MB_LIPID_FIELD_BACKEND`` and its
fall-through to ``MB_LIPID_PACKING_BACKEND``; a GPU request without Warp
falls back to the CPU field bit for bit with a warning; the sidecar
``construction`` block records the backend only when asked; the sample
stage records it and places the same lipids.

With warp-lang and a CUDA device (skipped otherwise): the GPU field **is
the CPU field bit for bit** -- the sphere as its radial distance (float32
shape) and as the quadratic form the generators produce, the toroid
off-origin on a non-cubic grid, a surface clipped open by the box,
non-default edge and bound -- the device centroids are the CPU's as a set,
the refusals are the CPU's, a device failure mid-way falls back to the
CPU bits with a warning, and under a slab budget the whole mesh exceeds
no engine holds more than one slab's centroids, the field still the CPU's.
"""

import logging
import sys

import numpy as np
import pytest

from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.field import (
    DEFAULT_MESH_BOUND_A,
    ScalarField,
    _subdivided_centroids,
    marching_cubes,
    mesh_signed_distance_field,
)

SPACING_A = 10.0


def _grid(lo, n, spacing):
    coords = [
        lo[i] + spacing * np.arange(n[i], dtype=np.float64) for i in range(3)
    ]
    grid_z, grid_y, grid_x = np.meshgrid(
        coords[2], coords[1], coords[0], indexing="ij"
    )
    return grid_x, grid_y, grid_z


def _sphere(form="radial"):
    centre = np.array([263.0, 251.0, 247.0])
    lo = centre - 260.0
    x, y, z = _grid(lo, (53, 53, 53), SPACING_A)
    r = np.sqrt(
        (x - centre[0]) ** 2 + (y - centre[1]) ** 2 + (z - centre[2]) ** 2
    )
    values = r - 200.0 if form == "radial" else (r / 200.0) ** 2 - 1.0
    if form == "radial":
        values = values.astype(
            np.float32
        )  # the generators' ``Mb.shape`` is float32
    return ScalarField(values=values, origin=lo, spacing=SPACING_A)


def _toroid():
    major, minor = 150.0, 60.0
    centre = np.array([233.0, 241.0, 157.0])
    lo = centre - np.array([270.0, 270.0, 130.0])
    x, y, z = _grid(lo, (55, 55, 27), SPACING_A)
    rho = np.sqrt((x - centre[0]) ** 2 + (y - centre[1]) ** 2)
    return ScalarField(
        values=(major - rho) ** 2 + (z - centre[2]) ** 2 - minor**2,
        origin=lo,
        spacing=SPACING_A,
    )


def _thin_slab():
    """Make a grid of three z-planes through a sphere's equator.

    The grid is thinner than one coarse mask cell in z.
    """
    centre = np.array([263.0, 251.0, 247.0])
    lo = centre - np.array([220.0, 120.0, 10.0])
    x, y, z = _grid(lo, (45, 25, 3), SPACING_A)
    r = np.sqrt(
        (x - centre[0]) ** 2 + (y - centre[1]) ** 2 + (z - centre[2]) ** 2
    )
    return ScalarField(
        values=(r - 200.0).astype(np.float32), origin=lo, spacing=SPACING_A
    )


def _open_sphere():
    centre = np.array([263.0, 251.0, 247.0])
    lo = centre - np.array([60.0, 260.0, 260.0])
    x, y, z = _grid(lo, (13, 53, 53), SPACING_A)
    r = np.sqrt(
        (x - centre[0]) ** 2 + (y - centre[1]) ** 2 + (z - centre[2]) ** 2
    )
    return ScalarField(values=r - 200.0, origin=lo, spacing=SPACING_A)


def _shape_xyz(center, radius, shape, v):
    x, y, z = np.meshgrid(*(v * np.arange(n) for n in shape), indexing="ij")
    return (
        np.sqrt(
            (x - center[0]) ** 2 + (y - center[1]) ** 2 + (z - center[2]) ** 2
        )
        - radius
    ).astype(np.float32)


# --- everywhere -------------------------------------------------------------


def test_field_backend_key_follows_the_packing_backend():
    from polnet.sample.membranes import packing_gpu

    # the default: the packing's ``auto``, resolved to the GPU when its probe
    # answers and to the CPU otherwise
    resolved = "gpu" if packing_gpu.available() else "cpu"
    assert (
        lp.field_backend({})
        == resolved
        == lp.field_backend({"MB_LIPID_FIELD_BACKEND": "auto"})
    )
    assert lp.field_backend({"MB_LIPID_PACKING_BACKEND": "gpu"}) == "gpu"
    assert lp.field_backend({"MB_LIPID_PACKING_BACKEND": "cpu"}) == "cpu"
    assert lp.field_backend({"MB_LIPID_FIELD_BACKEND": "GPU"}) == "gpu"
    assert (
        lp.field_backend(
            {
                "MB_LIPID_FIELD_BACKEND": "cpu",
                "MB_LIPID_PACKING_BACKEND": "gpu",
            }
        )
        == "cpu"
    )
    # the comparison mode keeps the CPU field (its sidecar is the plain
    # placement's) unless a backend is named
    assert lp.field_backend({"MB_LIPID_PACKING": "off"}) == "cpu"
    assert (
        lp.field_backend(
            {"MB_LIPID_PACKING": "off", "MB_LIPID_PACKING_BACKEND": "gpu"}
        )
        == "gpu"
    )
    assert (
        lp.field_backend(
            {"MB_LIPID_PACKING": "off", "MB_LIPID_FIELD_BACKEND": "auto"}
        )
        == resolved
    )
    with pytest.raises(ValueError, match="MB_LIPID_FIELD_BACKEND"):
        lp.field_backend({"MB_LIPID_FIELD_BACKEND": "tpu"})


def test_field_backend_auto_is_the_cpu_without_warp(monkeypatch):
    monkeypatch.setitem(sys.modules, "warp", None)
    assert (
        lp.field_backend({}) == "cpu"
        and lp.packing_params({}).backend == "cpu"
    )


def test_field_geometry_records_the_backend_only_when_asked():
    plain = lp.field_geometry(SPACING_A, (12, 14, 16), None)
    assert "backend" not in plain["construction"]
    assert (
        lp.field_geometry(SPACING_A, (12, 14, 16), None, backend="gpu")[
            "construction"
        ]["backend"]
        == "gpu"
    )
    recorded = lp.field_geometry(SPACING_A, (12, 14, 16), None, backend="cpu")
    recorded["construction"].pop("backend")
    assert recorded == plain


def test_a_gpu_request_without_warp_falls_back_to_the_cpu_bits(
    monkeypatch, caplog
):
    # ``import warp`` fails whatever is installed: the GPU backend is asked
    # for and cannot run
    monkeypatch.setitem(sys.modules, "warp", None)
    shape_xyz, v = (
        _shape_xyz([200.0, 200.0, 200.0], 100.0, (40, 40, 40), SPACING_A),
        SPACING_A,
    )
    cpu = lp.build_distance_field(shape_xyz, v)[0]
    with caplog.at_level(logging.WARNING, logger="polnet"):
        field, used = lp.build_distance_field(shape_xyz, v, backend="gpu")
    assert used == "cpu"
    assert any(
        "GPU backend unavailable" in record.message
        for record in caplog.records
    )
    np.testing.assert_array_equal(field.values, cpu.values)
    assert (
        field.values.dtype == cpu.values.dtype and field.spacing == cpu.spacing
    )
    again = lp.build_distance_field(shape_xyz, v, backend="gpu")[0]
    np.testing.assert_array_equal(again.values, cpu.values)
    # the CPU request never looks for the GPU
    assert lp.build_distance_field(shape_xyz, v, backend="cpu")[1] == "cpu"


# --- the GPU route (skipped without warp-lang and a CUDA device) -------------


def _gpu_or_skip():
    """Return ``field_gpu`` when the backend can run here, else skip."""
    pytest.importorskip("warp")
    from polnet.sample.membranes import field_gpu

    reason = field_gpu.unavailable_reason()
    if reason is not None:
        pytest.skip(f"GPU backend unavailable: {reason}")
    return field_gpu


@pytest.mark.parametrize(
    "case",
    [
        "sphere_radial_f32",
        "sphere_quadratic",
        "toroid",
        "open_sphere",
        "toroid_edge1_bound25",
        "thin_slab",
    ],
)
def test_gpu_field_is_the_cpu_field_bit_for_bit(case):
    field_gpu = _gpu_or_skip()
    kwargs = {}
    if case == "sphere_radial_f32":
        shape = _sphere("radial")
    elif case == "sphere_quadratic":
        shape = _sphere("quadratic")
    elif case == "toroid":
        shape = _toroid()
    elif case == "open_sphere":
        shape = _open_sphere()
    elif case == "toroid_edge1_bound25":
        shape, kwargs = _toroid(), {"edge_a": 1.0, "bound_a": 25.0}
    else:
        shape = _thin_slab()
    cpu = mesh_signed_distance_field(shape, **kwargs)
    gpu = field_gpu.mesh_signed_distance_field_gpu(shape, **kwargs)
    assert (
        gpu.values.dtype == np.float64 and gpu.values.shape == cpu.values.shape
    )
    assert (
        gpu.spacing == cpu.spacing
        and np.array_equal(gpu.origin, cpu.origin)
        and gpu.origin is not shape.origin
    )
    assert np.array_equal(gpu.values, cpu.values)
    bound = kwargs.get("bound_a", DEFAULT_MESH_BOUND_A)
    assert float(np.abs(gpu.values).max()) == bound
    assert np.array_equal(gpu.values < 0.0, np.asarray(shape.values) < 0.0)


def test_gpu_centroids_are_the_cpu_centroids_as_a_set():
    field_gpu = _gpu_or_skip()
    shape = _toroid()
    points, triangles = marching_cubes(shape, 0.0)
    cpu = _subdivided_centroids(points, triangles, 2.0)
    wp, kernels = field_gpu._warp()
    engine = field_gpu._FieldEngine(
        wp,
        kernels,
        wp.get_device(field_gpu.DEVICE),
        points,
        triangles,
        2.0,
        shape.origin,
        shape.spacing,
        shape.values.shape,
        DEFAULT_MESH_BOUND_A,
    )
    gpu = engine.centroids.numpy()
    assert engine.n_centroids == len(cpu) == len(gpu)
    order = lambda a: a[np.lexsort((a[:, 2], a[:, 1], a[:, 0]))]  # noqa: E731
    assert np.array_equal(order(gpu), order(cpu))


def test_gpu_route_refuses_what_the_cpu_refuses():
    field_gpu = _gpu_or_skip()
    shape = _sphere("radial")
    for kwargs in ({"edge_a": 0.0}, {"bound_a": -1.0}):
        with pytest.raises(ValueError):
            field_gpu.mesh_signed_distance_field_gpu(shape, **kwargs)
    with pytest.raises(ValueError, match="no zero level set"):
        field_gpu.mesh_signed_distance_field_gpu(
            ScalarField(
                values=np.ones((8, 8, 8)), origin=np.zeros(3), spacing=10.0
            )
        )


def test_build_distance_field_on_the_gpu_reports_gpu_and_matches_the_cpu(
    caplog,
):
    _gpu_or_skip()
    shape_xyz, v = (
        _shape_xyz([200.0, 200.0, 200.0], 100.0, (40, 40, 40), SPACING_A),
        SPACING_A,
    )
    cpu, used_cpu = lp.build_distance_field(shape_xyz, v, backend="cpu")
    with caplog.at_level(logging.INFO, logger="polnet"):
        gpu, used_gpu = lp.build_distance_field(shape_xyz, v, backend="gpu")
    assert (used_cpu, used_gpu) == ("cpu", "gpu")
    assert any(
        "Lipid distance field on" in record.message
        for record in caplog.records
    )
    assert not any(
        record.levelno >= logging.WARNING for record in caplog.records
    )
    np.testing.assert_array_equal(gpu.values, cpu.values)


def test_a_device_failure_mid_way_falls_back_to_the_cpu_bits(
    monkeypatch, caplog
):
    field_gpu = _gpu_or_skip()

    def boom(*args, **kwargs):
        raise RuntimeError("device lost")

    monkeypatch.setattr(field_gpu._FieldEngine, "__init__", boom)
    shape_xyz, v = (
        _shape_xyz([200.0, 200.0, 200.0], 100.0, (40, 40, 40), SPACING_A),
        SPACING_A,
    )
    with caplog.at_level(logging.WARNING, logger="polnet"):
        field, used = lp.build_distance_field(shape_xyz, v, backend="gpu")
    assert used == "cpu"
    assert any(
        "GPU backend failed" in record.message
        and "device lost" in record.message
        for record in caplog.records
    )
    cpu = lp.build_distance_field(shape_xyz, v)[0]
    np.testing.assert_array_equal(field.values, cpu.values)
    # a refusal is not a failure: it propagates without a fallback
    with pytest.raises(ValueError):
        lp.build_distance_field(
            np.ones((8, 8, 8), dtype=np.float32), v, backend="gpu"
        )


# --- the sample stage --------------------------------------------------------


def test_the_sample_stage_records_the_backend_and_places_the_same_lipids(
    basic_sample, registry, fixed_seed, monkeypatch
):
    """Without Warp, a ``gpu`` request records ``cpu`` and the plain rows.

    ``MB_LIPID_FIELD_BACKEND = gpu`` without Warp: the sidecar says ``cpu``
    ran and the rows are the plain ones. In the comparison mode
    (``MB_LIPID_PACKING = off``), whose rows are the blind draw's whichever
    backend built the field.
    """
    from tests.conftest import LIPID_SPHERE_PARAMS, add_lipid_sphere

    blind = {**LIPID_SPHERE_PARAMS, "MB_LIPID_PACKING": "off"}
    monkeypatch.setitem(sys.modules, "warp", None)
    add_lipid_sphere(
        basic_sample, registry, {**blind, "MB_LIPID_FIELD_BACKEND": "gpu"}
    )
    asked = basic_sample.membranes[0]
    assert asked["geometry"]["construction"]["backend"] == "cpu"
    rows = basic_sample.motifs.copy()
    basic_sample.reset()
    add_lipid_sphere(basic_sample, registry, blind)
    plain = basic_sample.membranes[0]
    assert "backend" not in plain["geometry"]["construction"]
    np.testing.assert_array_equal(basic_sample.motifs, rows)
    np.testing.assert_array_equal(plain["_distance"], asked["_distance"])


def test_gpu_field_in_small_launch_chunks_is_the_same_field(monkeypatch):
    """Many small launches and node slabs give the same bits.

    Many subdivision launches and many node slabs are the paths a
    2.7 M-lipid field takes.
    """
    field_gpu = _gpu_or_skip()
    shape = _toroid()
    cpu = mesh_signed_distance_field(shape)
    monkeypatch.setattr(field_gpu, "_CENTROID_CHUNK", 100_000)
    monkeypatch.setattr(field_gpu, "_NODE_CHUNK", 20_000)
    gpu = field_gpu.mesh_signed_distance_field_gpu(shape)
    assert np.array_equal(gpu.values, cpu.values)


def test_the_gpu_field_by_slabs_never_holds_the_whole_mesh(
    monkeypatch, caplog
):
    """Under a budget the whole mesh exceeds, each engine holds one slab.

    Every engine holds one slab's centroids, and the bits are the CPU's.
    """
    field_gpu = _gpu_or_skip()
    from polnet.sample.membranes.tiling import distance_field_by_slabs

    shape = _toroid()
    cpu = mesh_signed_distance_field(shape)
    points, triangles = marching_cubes(shape, 0.0)
    n_centroids = len(_subdivided_centroids(points, triangles, 2.0))
    held = []
    build = field_gpu._FieldEngine.__init__

    def spy(self, *args, **kwargs):
        build(self, *args, **kwargs)
        held.append(self.n_centroids)

    monkeypatch.setattr(field_gpu._FieldEngine, "__init__", spy)
    budget = field_gpu.engine_device_bytes(
        n_centroids // 2, len(triangles) // 2, shape.values.shape
    )
    with caplog.at_level(logging.INFO, logger="polnet"):
        gpu = field_gpu.mesh_signed_distance_field_gpu(
            shape, budget_bytes=budget
        )
    assert np.array_equal(gpu.values, cpu.values)
    _, plan = distance_field_by_slabs(
        shape, budget_bytes=budget, backend="cpu"
    )
    assert len(plan) > 1 and plan.fits and len(held) == len(plan)
    assert max(held) <= int(plan.n_centroids.max()) and max(held) < n_centroids
    assert (
        sum(held) >= n_centroids
    )  # every centroid in some slab, those within reach of a seam in two
    assert any(
        f"by {len(plan)} slab(s)" in record.message
        for record in caplog.records
    )
    # The default budget holds this field in one slab: the whole mesh in
    # one engine.
    held.clear()
    assert np.array_equal(
        field_gpu.mesh_signed_distance_field_gpu(shape).values, cpu.values
    )
    assert held == [n_centroids]
