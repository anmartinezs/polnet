"""Imported actin paths.

First: :func:`resample_polyline`, :class:`PathTangent` and the path
mode of :class:`HelixFiber`. Then: the network, the ``.flms``
validation and an end-to-end sample.
"""

import math

import numpy as np
import pytest

from polnet.sample.filaments.actin.centreline import (
    PathTangent,
    resample_polyline,
)
from polnet.sample.filaments.actin.factory import load_actin_subunit
from polnet.sample.filaments.actin.filament import (
    HelixFiber,
    PathStepSkipped,
)
from polnet.sample.filaments.actin.rules import period_from_twist
from polnet.utils.affine import (
    quat_mult,
    rot_to_quat,
    rot_vect_quat,
    vect_to_zmat,
)

V_SIZE = 10.0
MZ = 27.77
Z = np.asarray((0.0, 0.0, 1.0))
X = np.asarray((1.0, 0.0, 0.0))


def _q0(t):
    t = np.asarray(t, dtype=float)
    return rot_to_quat(vect_to_zmat(t, mode="passive"))


def _conj(q):
    return np.asarray((q[0], -q[1], -q[2], -q[3]))


def _rel_angle_deg(q_a, q_b):
    q = quat_mult(_conj(q_a), q_b)
    return math.degrees(2.0 * math.acos(min(1.0, abs(q[0]))))


# ---------------------------------------------------------------------------
# 1. resample_polyline
# ---------------------------------------------------------------------------


class TestResamplePolyline:
    def test_straight_segment(self):
        pts = resample_polyline([(0, 0, 0), (1000, 0, 0)], MZ)
        # floor(1000 / 27.77) = 36 whole steps -> 37 points.
        assert pts.shape == (37, 3)
        d = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        assert np.allclose(d, MZ, atol=1e-9)
        assert np.allclose(pts[0], (0, 0, 0))

    def test_corner_kept_within_one_step(self):
        poly = [(0, 0, 0), (500, 0, 0), (500, 500, 0)]
        pts = resample_polyline(poly, MZ)
        corner = np.asarray((500.0, 0.0, 0.0))
        assert np.linalg.norm(pts - corner, axis=1).min() <= MZ
        # Every output point lies on the polyline.
        on_x = np.isclose(pts[:, 1], 0.0) & (pts[:, 0] <= 500 + 1e-9)
        on_y = np.isclose(pts[:, 0], 500.0) & (pts[:, 1] >= -1e-9)
        assert np.all(on_x | on_y)

    def test_shorter_than_one_step_raises(self):
        with pytest.raises(ValueError, match="shorter than one step"):
            resample_polyline([(0, 0, 0), (MZ * 0.9, 0, 0)], MZ)

    def test_bad_shape_raises(self):
        with pytest.raises(ValueError):
            resample_polyline([(0, 0, 0)], MZ)


# ---------------------------------------------------------------------------
# 2. PathTangent
# ---------------------------------------------------------------------------


class TestPathTangent:
    def test_straight_path_is_constant(self):
        pts = resample_polyline([(0, 0, 0), (0, 300, 400)], MZ)
        walk = PathTangent(pts, _q0(pts[1] - pts[0]))
        t0, q0 = walk.tangent.copy(), walk.q_ref.copy()
        n = 0
        while True:
            try:
                walk.advance()
            except StopIteration:
                break
            n += 1
            assert np.allclose(walk.tangent, t0, atol=1e-12)
            assert np.allclose(walk.q_ref, q0, atol=1e-12)
        assert n == len(pts) - 1
        with pytest.raises(StopIteration):
            walk.advance()

    def test_arc_reference_stays_perpendicular(self):
        radius = 500.0
        phi = np.linspace(0.0, 1.5 * math.pi, 4000)
        arc = np.stack(
            [radius * np.cos(phi), radius * np.sin(phi), 0.3 * phi], axis=1
        )
        pts = resample_polyline(arc, MZ)
        t0 = pts[1] - pts[0]
        walk = PathTangent(pts, _q0(t0))
        steps = 0
        while True:
            x_ref = rot_vect_quat(X, walk.q_ref)
            z_ref = rot_vect_quat(Z, walk.q_ref)
            assert abs(np.dot(x_ref, walk.tangent)) < 1e-6
            assert np.allclose(z_ref, walk.tangent, atol=1e-6)
            try:
                walk.advance()
            except StopIteration:
                break
            steps += 1
        assert steps == len(pts) - 1


# ---------------------------------------------------------------------------
# 3-4. HelixFiber in path mode
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def subunit_and_geom(actin_params_module, registry):
    subunit = load_actin_subunit(actin_params_module, V_SIZE, registry)
    hp_len = period_from_twist(MZ, actin_params_module["ACT_TWIST_DEG"])
    return subunit, hp_len


@pytest.fixture(scope="module")
def actin_params_module():
    from tests.conftest import ACTIN_PARAMS

    return dict(ACTIN_PARAMS)


def _grow_path(subunit, hp_len, path, voi=None, net=None, tol=1.0):
    fiber = HelixFiber(subunit.vtp, 1.0e5, hp_len, MZ, path=path)
    if voi is not None or net is not None:
        fiber.reject_seed_if_blocked(tol, voi, V_SIZE, net)
    while True:
        data = fiber.gen_new_monomer(tol, voi, V_SIZE, net=net)
        if data is None:
            break
        if isinstance(data, PathStepSkipped):
            continue
        fiber.add_monomer(*data)
    return fiber


class TestHelixFiberPath:
    def test_straight_path_matches_random_walk_spin(self, subunit_and_geom):
        subunit, hp_len = subunit_and_geom
        start = np.asarray((100.0, 100.0, 100.0))
        direction = np.asarray((3.0, 4.0, 12.0)) / 13.0
        path = np.stack([start, start + 1000.0 * direction])
        pts = resample_polyline(path, MZ)
        fiber = _grow_path(subunit, hp_len, path)
        assert fiber.num_mmers == len(pts)
        c = np.asarray([fiber.get_mmer_center(i) for i in range(len(pts))])
        assert np.allclose(c, pts, atol=1e-6)
        d = np.linalg.norm(np.diff(c, axis=0), axis=1)
        assert np.allclose(d, MZ, atol=1e-6)

        walk = HelixFiber(
            subunit.vtp,
            1.0e9,
            hp_len,
            MZ,
            (0, 0, 0),
            vz=path[1] - path[0],
            rot_rand=False,
        )
        for _ in range(10):
            walk.add_monomer(*walk.gen_new_monomer(over_tolerance=1.0))
        for i in range(10):
            a_path = _rel_angle_deg(
                fiber.get_mmer_rotation(i), fiber.get_mmer_rotation(i + 1)
            )
            a_walk = _rel_angle_deg(
                walk.get_mmer_rotation(i), walk.get_mmer_rotation(i + 1)
            )
            assert a_path == pytest.approx(a_walk, abs=0.05)

    def test_sinuous_path_centres_on_resampled_points(self, subunit_and_geom):
        subunit, hp_len = subunit_and_geom
        x = np.linspace(0.0, 3000.0, 3000)
        path = np.stack(
            [x, 500.0 + 500.0 * np.sin(2 * math.pi * x / 1500.0), 0 * x + 400],
            axis=1,
        )
        pts = resample_polyline(path, MZ)
        fiber = _grow_path(subunit, hp_len, path)
        assert fiber.num_mmers == len(pts)
        for i in range(fiber.num_mmers):
            assert np.allclose(fiber.get_mmer_center(i), pts[i], atol=1e-6)


# ---------------------------------------------------------------------------
# Network, factory, record, end to end
# ---------------------------------------------------------------------------

import json  # noqa: E402
import random  # noqa: E402
from pathlib import Path  # noqa: E402

import vtk  # noqa: E402

from polnet.sample.filaments.flms_factory import FlmsFactory  # noqa: E402
from tests.conftest import ACTIN_PARAMS, OFFSET, TINY_SHAPE  # noqa: E402


def _write_vtp(path, polylines, trace_ids=None):
    """Write polylines as a VTK polydata with one line cell each."""
    pts = vtk.vtkPoints()
    cells = vtk.vtkCellArray()
    ids = vtk.vtkIntArray()
    ids.SetName("trace_id")
    for k, line in enumerate(polylines):
        cells.InsertNextCell(len(line))
        for p in line:
            cells.InsertCellPoint(pts.InsertNextPoint(*map(float, p)))
            ids.InsertNextValue(0 if trace_ids is None else trace_ids[k])
    poly = vtk.vtkPolyData()
    poly.SetPoints(pts)
    poly.SetLines(cells)
    if trace_ids is not None:
        poly.GetPointData().AddArray(ids)
    writer = vtk.vtkXMLPolyDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(poly)
    writer.Write()


def _paths_params(name="paths.vtp"):
    params = dict(ACTIN_PARAMS)
    params["A_BPROP"] = 0
    params["A_MAX_P_BRANCH"] = 0
    params["ACT_PATHS_FILE"] = name
    return params


def _build_net(tmp_path, registry, polylines, trace_ids=None):
    _write_vtp(tmp_path / "paths.vtp", polylines, trace_ids)
    params = _paths_params()
    _, _, NetCls, kw = FlmsFactory.create(
        "actin",
        params,
        V_SIZE,
        occ=1.0,
        registry=registry,
        data_path=tmp_path,
    )
    net = NetCls(voi=np.ones(TINY_SHAPE, dtype=bool), v_size=V_SIZE, **kw)
    net.set_min_nmmer(params["HX_MIN_NMMER"])
    net.build_network()
    return net


class TestPathsInNetwork:
    def test_crossing_paths_skip_steps_and_keep_both(self, tmp_path, registry):
        a = [(100, 500, 400), (900, 500, 400)]
        b = [(500, 100, 400), (500, 900, 400)]
        net = _build_net(tmp_path, registry, [a, b], trace_ids=[7, 9])
        assert net.num_pmers == 2
        fa, fb = net.pmers_list
        assert fa.skipped_inter == 0
        assert fb.skipped_inter > 0
        pts_b = resample_polyline(b, ACTIN_PARAMS["HX_MZ_LEN"])
        centres = np.asarray(
            [fb.get_mmer_center(i) for i in range(fb.num_mmers)]
        )
        # Every placed centre is on a resampled point of path b.
        d = np.linalg.norm(centres[:, None, :] - pts_b[None], axis=2).min(1)
        assert d.max() < 1e-6
        assert centres[:, 1].min() < 400 and centres[:, 1].max() > 600
        assert fb.num_mmers == len(pts_b) - fb.skipped_inter - fb.skipped_voi
        s = net.path_summary
        assert s["n_paths"] == 2 and s["n_placed"] == 2
        assert s["n_skipped_inter"] == fb.skipped_inter
        assert s["n_skipped_voi"] == 0
        assert s["n_discarded_short"] == 0
        assert s["trace_ids"] == [7, 9]
        assert s["paths_file"] == "paths.vtp"
        assert s["occupancy_percent"] == pytest.approx(net.polymer_occupancy)
        assert s["occupancy_percent"] > 0
        json.dumps(s)

    def test_path_leaving_the_voi_continues_inside(self, tmp_path, registry):
        path = [
            (100, 500, 400),
            (400, 500, 400),
            (500, 1300, 400),
            (600, 500, 400),
            (900, 500, 400),
        ]
        net = _build_net(tmp_path, registry, [path])
        assert net.num_pmers == 1
        (fiber,) = net.pmers_list
        assert fiber.skipped_voi > 0
        assert net.path_summary["n_skipped_voi"] == fiber.skipped_voi
        xs = [fiber.get_mmer_center(i)[0] for i in range(fiber.num_mmers)]
        assert max(xs) > 800
        n_points = len(resample_polyline(path, ACTIN_PARAMS["HX_MZ_LEN"]))
        assert fiber.num_mmers < n_points

    def test_short_path_is_discarded_and_counted(self, tmp_path, registry):
        ok = [(100, 500, 400), (900, 500, 400)]
        short = [(100, 100, 100), (110, 100, 100)]
        net = _build_net(tmp_path, registry, [short, ok])
        s = net.path_summary
        assert s["n_paths"] == 2 and s["n_placed"] == 1
        assert s["n_discarded_short"] == 1


class TestPathsFlmsValidation:
    def _create(self, params, tmp_path, registry):
        return FlmsFactory.create(
            "actin",
            params,
            V_SIZE,
            occ=1.0,
            registry=registry,
            data_path=tmp_path,
        )

    def test_branching_is_refused_naming_the_key(self, tmp_path, registry):
        _write_vtp(tmp_path / "paths.vtp", [[(0, 0, 0), (100, 0, 0)]])
        params = _paths_params()
        params["A_BPROP"] = 0.5
        with pytest.raises(ValueError, match="A_BPROP"):
            self._create(params, tmp_path, registry)
        params = _paths_params()
        params["A_MAX_P_BRANCH"] = 2
        with pytest.raises(ValueError, match="A_MAX_P_BRANCH"):
            self._create(params, tmp_path, registry)

    def test_branching_keys_may_be_absent(self, tmp_path, registry):
        _write_vtp(tmp_path / "paths.vtp", [[(0, 0, 0), (100, 0, 0)]])
        params = _paths_params()
        del params["A_BPROP"], params["A_MAX_P_BRANCH"]
        self._create(params, tmp_path, registry)

    def test_missing_file_is_refused(self, tmp_path, registry):
        with pytest.raises(ValueError, match="does not exist"):
            self._create(_paths_params("nope.vtp"), tmp_path, registry)

    def test_file_without_lines_is_refused(self, tmp_path, registry):
        pts = vtk.vtkPoints()
        pts.InsertNextPoint(0, 0, 0)
        poly = vtk.vtkPolyData()
        poly.SetPoints(pts)
        writer = vtk.vtkXMLPolyDataWriter()
        writer.SetFileName(str(tmp_path / "paths.vtp"))
        writer.SetInputData(poly)
        writer.Write()
        with pytest.raises(ValueError, match="no line"):
            self._create(_paths_params(), tmp_path, registry)

    def test_occ_is_accepted_and_warned(self, tmp_path, registry, caplog):
        _write_vtp(tmp_path / "paths.vtp", [[(0, 0, 0), (100, 0, 0)]])
        with caplog.at_level("WARNING"):
            self._create(_paths_params(), tmp_path, registry)
        assert "HX_PMER_OCC is ignored" in caplog.text


class TestPathsEndToEnd:
    def test_labels_follow_the_paths(self, tmp_path, registry):
        from scipy.ndimage import binary_dilation

        from polnet.render import RenderConfig, render_tomogram
        from polnet.tomogram import SynthTomo
        from polnet.utils import lio

        data_path = tmp_path / "data"
        (data_path / "in_flms").mkdir(parents=True)
        (data_path / "templates").symlink_to(
            Path(__file__).resolve().parents[2] / "data" / "templates"
        )
        t = np.linspace(0.0, 1.0, 200)
        a = np.stack(
            [200 + 600 * t, 300 + 100 * np.sin(3 * t), 300 + 0 * t], 1
        )
        b = np.stack([300 + 0 * t, 200 + 600 * t, 550 + 80 * t], 1)
        _write_vtp(data_path / "in_flms" / "paths.vtp", [a, b], [3, 4])
        params = _paths_params("in_flms/paths.vtp")
        with open(data_path / "in_flms" / "actin.flms", "w") as fh:
            for k, v in params.items():
                fh.write(f"{k} = {v!r}\n")

        random.seed(1)
        np.random.seed(1)
        tomo_dir = tmp_path / "Tomo001"
        tomo = SynthTomo(
            index=1,
            mbs_file_list=[],
            flms_file_list=["in_flms/actin.flms"],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=tomo_dir,
            shape=list(TINY_SHAPE),
            v_size=V_SIZE,
            offset=list(OFFSET),
            registry=registry,
            seed=1,
        )
        tomo.generate_sample()
        tomo.save()

        rec = [e for e in tomo._sample.label_registry if "actin_paths" in e]
        assert len(rec) == 1
        summary = rec[0]["actin_paths"]
        assert summary["n_paths"] == 2
        assert summary["n_placed"] == 2
        assert summary["trace_ids"] == [3, 4]

        config = RenderConfig(
            v_size=V_SIZE,
            outputs=["labels"],
            resolution_A=10.0,
            gaussian_sigma_factor=0.6,
            ice_density_g_cm3=0.0,
            device="cpu",
            tile_budget_gb=1.0,
        )
        result = render_tomogram(tomo_dir, 1, config, registry)
        labels = lio.load_mrc(result["labels"])
        proj = binary_dilation(
            (labels > 0).any(axis=2), structure=np.ones((3, 3), bool)
        )
        covered, total = 0, 0
        for line in (a, b):
            pts = resample_polyline(line, MZ)
            ij = np.round(pts[:, :2] / V_SIZE).astype(int)
            for i, j in ij:
                total += 1
                covered += bool(proj[i, j])
        assert covered / total >= 0.95
