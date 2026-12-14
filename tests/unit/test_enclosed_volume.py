"""The volume a monomer encloses, fixed once on the closed surface.

A monomer's collision surface is the template's isosurface decimated
to a tenth of its triangles. ``vtkDecimatePro`` splits the mesh to get
there, so the decimated surface is open and ``poly_volume`` of it is
biased and changes with the pose. The occupancy of the volume-mode
networks must not be counted with that: ``poly_decimate`` measures the
closed isosurface and records the value on its output, ``poly_scale``
rescales it, and ``Monomer.vol`` returns it.
"""

import logging
import random

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.actin import (
    HxParamGenBranched,
    NetHelixFiberB,
)
from polnet.sample.filaments.flms_file import FlmsFile
from polnet.sample.filaments.footprint_unit import FootprintUnit
from polnet.sample.pms.pm import PmGen
from polnet.sample.pms.pm_file import PmFile
from polnet.sample.pns.pn import PnGen
from polnet.sample.pns.pn_file import PnFile
from polnet.sample.pns.pn_network import NetSAWLC
from polnet.sample.polymers.monomer import Monomer
from polnet.sample.sample import SyntheticSample
from polnet.templates import cache as template_cache
from polnet.utils.affine import (
    gen_rand_unit_quaternion,
    poly_rotate_wxyz,
    poly_scale,
    poly_translate,
)
from polnet.utils.poly import (
    poly_decimate,
    poly_diam,
    poly_is_closed,
    poly_volume,
)
from polnet.utils.utils import (
    ENCLOSED_VOL_FIELD_STR,
    iso_surface,
    poly_forget_volume,
    poly_record_volume,
    poly_recorded_volume,
)
from tests.conftest import REPO_ROOT, V_SIZE

ISO = 0.3
DATA = REPO_ROOT / "data"


def _lumpy_density(n=24, seed=1):
    """Return a lumpy blob: six Gaussians at seeded centres, maximum 1."""
    rng = np.random.default_rng(seed)
    grid = np.indices((n, n, n)).astype(np.float32)
    vol = np.zeros((n, n, n), dtype=np.float32)
    for centre in rng.uniform(8, n - 8, size=(6, 3)):
        r2 = sum((grid[i] - centre[i]) ** 2 for i in range(3))
        vol += np.exp(-0.5 * r2 / 2.5**2)
    return vol / vol.max()


@pytest.fixture(scope="module")
def raw_surface():
    """Return the closed isosurface of the lumpy blob (1172 triangles)."""
    return iso_surface(_lumpy_density(), ISO)


@pytest.fixture(scope="module")
def decimated(raw_surface):
    """``raw_surface`` after ``poly_decimate(0.9)``: open."""
    return poly_decimate(raw_surface, 0.9)


def _sphere(theta=16, phi=16):
    src = vtk.vtkSphereSource()
    src.SetRadius(5.0)
    src.SetThetaResolution(theta)
    src.SetPhiResolution(phi)
    src.Update()
    return src.GetOutput()


def _poses(n=8, seed=7):
    """Seeded rigid poses: (angle in degrees, axis, translation)."""
    rng = np.random.default_rng(seed)
    return [
        (rng.uniform(0, 360), rng.normal(size=3), rng.uniform(0, 3000, 3))
        for _ in range(n)
    ]


def _posed(poly, pose):
    angle, axis, shift = pose
    return poly_translate(poly_rotate_wxyz(poly, angle, *axis), shift)


# ---------------------------------------------------------------------------
# The record on the surface
# ---------------------------------------------------------------------------


class TestRecord:
    def test_none_when_absent(self):
        assert poly_recorded_volume(_sphere()) is None

    def test_round_trip(self):
        poly = _sphere()
        poly_record_volume(poly, 123.456)
        assert poly_recorded_volume(poly) == 123.456

    def test_second_record_replaces_first(self):
        poly = _sphere()
        poly_record_volume(poly, 1.0)
        poly_record_volume(poly, 2.0)
        assert poly_recorded_volume(poly) == 2.0
        assert poly.GetFieldData().GetNumberOfArrays() == 1

    def test_rotation_and_translation_keep_it(self):
        poly = _sphere()
        poly_record_volume(poly, 123.456)
        for pose in _poses(3):
            assert poly_recorded_volume(_posed(poly, pose)) == 123.456

    def test_deep_copy_keeps_it(self):
        poly = _sphere()
        poly_record_volume(poly, 123.456)
        copy = vtk.vtkPolyData()
        copy.DeepCopy(poly)
        assert poly_recorded_volume(copy) == 123.456

    @pytest.mark.parametrize("scale", [10.0, 0.5, -2.0])
    def test_scale_rescales_it_by_the_cube(self, scale):
        poly = _sphere()
        poly_record_volume(poly, 4.0)
        scaled = poly_scale(poly, scale)
        assert poly_recorded_volume(scaled) == pytest.approx(
            4.0 * abs(scale) ** 3, rel=1e-15
        )
        # the input keeps its own value
        assert poly_recorded_volume(poly) == 4.0

    def test_scale_records_nothing_on_an_unrecorded_surface(self):
        assert poly_recorded_volume(poly_scale(_sphere(), 10.0)) is None


class TestRecordCache:
    """``poly_recorded_volume`` caches its read on the Python object."""

    def test_repeated_reads_agree(self):
        poly = _sphere()
        assert poly_recorded_volume(poly) is None
        assert poly_recorded_volume(poly) is None
        poly_record_volume(poly, 7.0)
        assert poly_recorded_volume(poly) == 7.0
        assert poly_recorded_volume(poly) == 7.0

    def test_record_after_a_cached_miss_is_seen(self):
        poly = _sphere()
        assert poly_recorded_volume(poly) is None
        poly_record_volume(poly, 7.0)
        assert poly_recorded_volume(poly) == 7.0

    def test_forget_after_a_cached_read_is_seen(self):
        poly = _sphere()
        poly_record_volume(poly, 7.0)
        assert poly_recorded_volume(poly) == 7.0
        poly_forget_volume(poly)
        assert poly_recorded_volume(poly) is None
        assert poly.GetFieldData().GetNumberOfArrays() == 0

    def test_copy_over_a_cached_surface_is_seen(self):
        """The cache is tied to the surface's modification time."""
        recorded = _sphere()
        poly_record_volume(recorded, 7.0)
        other = _sphere()
        poly_record_volume(other, 9.0)
        target = vtk.vtkPolyData()
        assert poly_recorded_volume(target) is None
        target.DeepCopy(recorded)
        assert poly_recorded_volume(target) == 7.0
        target.DeepCopy(other)
        assert poly_recorded_volume(target) == 9.0
        target.DeepCopy(_sphere())
        assert poly_recorded_volume(target) is None

    def test_array_removed_through_vtk_is_seen(self):
        poly = _sphere()
        poly_record_volume(poly, 7.0)
        assert poly_recorded_volume(poly) == 7.0
        poly.GetFieldData().RemoveArray(ENCLOSED_VOL_FIELD_STR)
        assert poly_recorded_volume(poly) is None


class TestIsClosed:
    def test_sphere_is_closed(self):
        assert poly_is_closed(_sphere())

    def test_isosurface_is_closed(self, raw_surface):
        assert poly_is_closed(raw_surface)

    def test_surface_without_one_triangle_is_open(self):
        poly = vtk.vtkPolyData()
        poly.DeepCopy(_sphere())
        poly.BuildLinks()
        poly.DeleteCell(0)
        poly.RemoveDeletedCells()
        assert not poly_is_closed(poly)

    def test_empty_surface_is_not_closed(self):
        assert not poly_is_closed(vtk.vtkPolyData())


# ---------------------------------------------------------------------------
# poly_decimate
# ---------------------------------------------------------------------------


class TestDecimateRecordsTheClosedVolume:
    def test_the_decimated_surface_is_open(self, decimated):
        """The premise: at 0.9 the mesh is split, so it is not closed."""
        assert not poly_is_closed(decimated)

    def test_volume_of_the_decimated_mesh_depends_on_the_pose(
        self, raw_surface, decimated
    ):
        """The defect the record avoids, on the mesh itself."""
        v_raw = poly_volume(raw_surface)
        measured = [poly_volume(_posed(decimated, p)) for p in _poses()]
        assert max(measured) - min(measured) > 0.1 * v_raw
        # the closed one does not move (float32 coordinates)
        closed = [poly_volume(_posed(raw_surface, p)) for p in _poses()]
        assert closed == pytest.approx([v_raw] * len(closed), rel=1e-3)

    def test_records_the_volume_of_the_input(self, raw_surface, decimated):
        assert poly_recorded_volume(decimated) == poly_volume(raw_surface)

    def test_input_is_left_without_a_record(self, raw_surface, decimated):
        assert poly_recorded_volume(raw_surface) is None

    def test_a_recorded_input_passes_its_value_on(self, decimated):
        again = poly_decimate(decimated, 0.5)
        assert poly_recorded_volume(again) == poly_recorded_volume(decimated)

    def test_open_input_records_nothing_and_warns(self, decimated, caplog):
        bare = vtk.vtkPolyData()
        bare.DeepCopy(decimated)
        bare.GetFieldData().RemoveArray(ENCLOSED_VOL_FIELD_STR)
        with caplog.at_level(logging.WARNING):
            out = poly_decimate(bare, 0.5)
        assert poly_recorded_volume(out) is None
        assert any("not closed" in r.getMessage() for r in caplog.records)

    def test_closed_input_does_not_warn(self, raw_surface, caplog):
        with caplog.at_level(logging.WARNING):
            poly_decimate(raw_surface, 0.9)
        assert not any("not closed" in r.getMessage() for r in caplog.records)


# ---------------------------------------------------------------------------
# Monomer.vol
# ---------------------------------------------------------------------------


class TestMonomerVol:
    def test_is_the_recorded_volume(self, raw_surface, decimated):
        mmer = Monomer(decimated, poly_diam(decimated))
        assert mmer.vol == poly_volume(raw_surface)

    def test_is_constant_with_the_pose(self, decimated):
        """Bit for bit: the value is fixed, not measured again."""
        mmer = Monomer(decimated, poly_diam(decimated))
        v_ref = mmer.vol
        random.seed(3)
        np.random.seed(3)
        for _ in range(8):
            mmer.rotate_q(gen_rand_unit_quaternion())
            mmer.translate(np.random.uniform(0, 3000, 3))
            assert mmer.vol == v_ref
            # the collision surface is still the decimated mesh
            assert not poly_is_closed(mmer.vtp)

    def test_copy_keeps_the_volume(self, decimated):
        mmer = Monomer(decimated, poly_diam(decimated))
        mmer.rotate_q(gen_rand_unit_quaternion())
        assert mmer.get_copy().vol == mmer.vol

    def test_surface_from_a_monomer_keeps_the_volume(self, decimated):
        """A monomer built from another's posed surface reads the same."""
        mmer = Monomer(decimated, poly_diam(decimated))
        mmer.rotate_q(gen_rand_unit_quaternion())
        mmer.translate((100.0, 200.0, 300.0))
        again = Monomer(mmer.vtp, mmer.diameter)
        assert again.vol == mmer.vol

    def test_explicit_volume_wins_over_the_record(self, decimated):
        mmer = Monomer(decimated, poly_diam(decimated), vol=42.0)
        assert mmer.vol == 42.0
        assert mmer.get_copy().vol == 42.0

    def test_negative_volume_raises(self, decimated):
        with pytest.raises(ValueError):
            Monomer(decimated, poly_diam(decimated), vol=-1.0)

    def test_scaled_surface_gives_the_scaled_volume(
        self, raw_surface, decimated
    ):
        """The order of every template loader: decimate, then scale."""
        scaled = poly_scale(decimated, V_SIZE)
        mmer = Monomer(scaled, poly_diam(scaled))
        assert mmer.vol == pytest.approx(
            poly_volume(raw_surface) * V_SIZE**3, rel=1e-15
        )

    def test_unrecorded_surface_is_measured_as_it_stands(self):
        """No record and no ``vol``: the surface's own volume is measured."""
        sphere = _sphere()
        mmer = Monomer(sphere, 10.0)
        assert mmer.vol == poly_volume(sphere)
        mmer.translate((100.0, 0.0, 0.0))
        assert mmer.vol == poly_volume(mmer.vtp)


# ---------------------------------------------------------------------------
# The template loaders
# ---------------------------------------------------------------------------


def _pn_gen(model, scale=V_SIZE):
    gen = PnGen(
        surf_dec=0.9,
        mmer_id="test_protein",
        model=model,
        mmer_iso=ISO,
        pmer_l=1.2,
        pmer_l_max=3000.0,
        pmer_occ_rg=(0.5, 0.5),
        pmer_over_tol=0.0,
    )
    gen.set_scale(scale)
    return gen


class TestLoadersRecordTheClosedVolume:
    def test_pn_gen(self):
        gen = _pn_gen(_lumpy_density())
        # gen.model is the normalised, thresholded array the loader
        # extracts its isosurface from
        v_raw = poly_volume(iso_surface(gen.model, ISO))
        assert poly_recorded_volume(gen.surf) == pytest.approx(
            v_raw * V_SIZE**3, rel=1e-15
        )

    def test_pn_gen_rescaled_twice(self):
        gen = _pn_gen(_lumpy_density(), scale=5.0)
        gen.set_scale(V_SIZE)
        v_raw = poly_volume(iso_surface(gen.model, ISO))
        assert poly_recorded_volume(gen.surf) == pytest.approx(
            v_raw * V_SIZE**3, rel=1e-12
        )

    def test_pm_gen(self):
        gen = PmGen(
            v_size=V_SIZE,
            surf_dec=0.9,
            mmer_id="test_protein",
            model=_lumpy_density(),
            mmer_iso=ISO,
            pmer_l=1.2,
            pmer_l_max=3000.0,
            pmer_occ_rg=(0.5, 0.5),
            pmer_over_tol=0.0,
            pmer_reverse_normals=False,
        )
        gen.set_scale(V_SIZE)
        v_raw = poly_volume(iso_surface(gen.model, ISO))
        assert poly_recorded_volume(gen.surf) == pytest.approx(
            v_raw * V_SIZE**3, rel=1e-15
        )

    def test_footprint_unit(self):
        unit = FootprintUnit(_lumpy_density(), V_SIZE, ISO)
        v_raw = poly_volume(iso_surface(unit.tomo, ISO))
        assert poly_recorded_volume(unit.vtp) == pytest.approx(
            v_raw * V_SIZE**3, rel=1e-15
        )


def _shipped_templates():
    """(id, code, iso) of every monomer template the shipped inputs read."""
    out = []
    for path in sorted((DATA / "in_pns").glob("*.pns")):
        params = PnFile().load(path)
        out.append((path.name, params["MMER_ID"], params["MMER_ISO"]))
    for path in sorted((DATA / "in_pms").glob("*.pms")):
        params = PmFile().load(path)
        out.append((path.name, params["MMER_ID"], params["MMER_ISO"]))
    actin = FlmsFile().load(DATA / "in_flms" / "actin.flms")
    mt = FlmsFile().load(DATA / "in_flms" / "mt.flms")
    out.append(
        ("actin.flms", actin["ACT_MONOMER_CODE"], actin["ACT_MMER_ISO"])
    )
    out.append(
        ("actin.flms/arp", actin["ACT_ARP_CODE"], actin["ACT_ARP_MMER_ISO"])
    )
    out.append(("mt.flms", mt["MT_DIMER_CODE"], mt["MT_MMER_ISO"]))
    return out


_SHIPPED = _shipped_templates()


class TestShippedTemplatesAreClosed:
    """Every shipped template has a closed isosurface.

    ``poly_decimate`` records a volume only for a closed input, so a
    shipped template whose isosurface reached the edge of its box
    would silently fall back to the volume of the decimated mesh.
    """

    def test_there_are_44_protein_templates(self):
        n_proteins = sum(
            1 for name, _, _ in _SHIPPED if name.endswith((".pns", ".pms"))
        )
        assert n_proteins == 44

    @pytest.mark.parametrize(
        "code,iso", [t[1:] for t in _SHIPPED], ids=[t[0] for t in _SHIPPED]
    )
    def test_surface_records_a_volume(self, registry, code, iso, caplog):
        footprint = template_cache.footprint(registry, code, V_SIZE)
        with caplog.at_level(logging.WARNING):
            unit = FootprintUnit(footprint, V_SIZE, iso)
        assert not any("not closed" in r.getMessage() for r in caplog.records)
        recorded = poly_recorded_volume(unit.vtp)
        assert recorded is not None
        raw = iso_surface(unit.tomo, iso)
        assert poly_is_closed(raw)
        assert recorded == pytest.approx(
            poly_volume(raw) * V_SIZE**3, rel=1e-15
        )


# ---------------------------------------------------------------------------
# The occupancy of a volume-mode network
# ---------------------------------------------------------------------------


class TestNetworkOccupancy:
    def test_occupancy_is_count_times_closed_volume(self):
        """``polymer_occupancy`` is what the monomers really fill.

        With the volume measured on each posed, decimated surface the
        sum was neither the number of monomers times anything nor
        the same from one run of poses to the next.
        """
        random.seed(11)
        np.random.seed(11)
        gen = _pn_gen(_lumpy_density())
        voi = np.ones((60, 60, 60), dtype=bool)
        target = 5.0
        net = NetSAWLC(
            voi=voi,
            v_size=V_SIZE,
            l_length=gen.pmer_l * gen.surf_diam,
            m_surf=gen.surf,
            max_p_length=gen.pmer_l_max,
            occ=target,
            over_tolerance=gen.over_tolerance,
            poly=None,
            svol=gen.svol,
            tries_mmer=20,
            tries_pmer=100,
        )
        v_voi = float(voi.sum()) * V_SIZE**3
        net.build_network()
        v_mmer = poly_recorded_volume(gen.surf)
        assert net.num_mmers > 10
        assert net.polymer_occupancy == pytest.approx(
            100.0 * net.num_mmers * v_mmer / v_voi, rel=1e-9
        )
        # stopped by the target; the last polymer checks it from its
        # second monomer on, so it overshoots by less than two
        assert net.polymer_occupancy >= target
        assert net.polymer_occupancy - 200.0 * v_mmer / v_voi < target

    def test_actin_units_have_one_volume_each(self, registry):
        """Actin reaches ``Monomer.vol`` through ``Polymer.vol``.

        Its unit surfaces come from ``FootprintUnit``, which decimates
        like the protein loaders, so every placed unit reads the
        volume of its closed template: one value for the subunit and
        one for the Arp2/3 complex, whatever the pose.
        """
        random.seed(0)
        np.random.seed(0)
        actin = FootprintUnit(
            template_cache.footprint(registry, "8f8p_monomer", V_SIZE),
            V_SIZE,
            0.1,
        ).vtp
        arp = FootprintUnit(
            template_cache.footprint(registry, "7tpt_arp23", V_SIZE),
            V_SIZE,
            0.1,
        ).vtp
        voi = np.ones((100, 100, 80), dtype=bool)
        net = NetHelixFiberB(
            voi=voi,
            v_size=V_SIZE,
            m_surf=actin,
            arp_surf=arp,
            gen_hfib_params=HxParamGenBranched(),
            occ=0.3,
            min_p_len=17.7e4,
            hp_len=51.7,
            mz_len=27.77,
            over_tolerance=0.25,
            b_prop=0.5,
            max_p_branch=5,
        )
        v_voi = float(voi.sum()) * V_SIZE**3
        net.set_min_nmmer(5)
        net.build_network()
        vols = [
            pmer.get_monomer(i).vol
            for pmer in net.pmers_list
            for i in range(pmer.num_mmers)
        ]
        assert len(vols) > 10
        assert set(vols) <= {
            poly_recorded_volume(actin),
            poly_recorded_volume(arp),
        }
        assert net.polymer_occupancy == pytest.approx(
            100.0 * sum(vols) / v_voi, rel=1e-9
        )


# ---------------------------------------------------------------------------
# What the sample writes
# ---------------------------------------------------------------------------


class TestWrittenSurfaces:
    def test_sample_surfaces_do_not_carry_the_array(
        self, registry, monkeypatch
    ):
        """The record is bookkeeping of a monomer, not an output.

        The merge of a network's monomers inherits the array of its
        first input; the sample drops it when it takes the network's
        surface, so the VTPs it writes are what they were.
        """
        monkeypatch.setattr(
            template_cache,
            "footprint",
            lambda registry, code, v_size, cache_root=None: _lumpy_density(),
        )
        random.seed(5)
        np.random.seed(5)
        sample = SyntheticSample(
            shape=(60, 60, 60), v_size=V_SIZE, offset=(4, 4, 4)
        )
        sample.add_set_cproteins(
            {
                "MMER_ID": "pdb_1bxn",
                "MMER_ISO": ISO,
                "PMER_L": 1.2,
                "PMER_L_MAX": 3000.0,
                "PMER_OCC": 2.0,
                "PMER_OVER_TOL": 0.0,
            },
            registry=registry,
        )
        assert len(sample.motifs) > 0
        for poly in (sample._poly_vtp, sample._skel_vtp):
            assert poly.GetNumberOfCells() > 0
            assert poly.GetFieldData().GetNumberOfArrays() == 0
