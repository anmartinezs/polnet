"""Shared pytest fixtures for the PolNet sample simulation test suite."""

import os
import random
from pathlib import Path


def _share_cores_between_workers() -> None:
    """Give each pytest-xdist worker its share of the cores.

    numpy (OpenBLAS) and torch (OpenMP) each start one thread per core
    in every process.
    Under ``-n 8`` that is eight times the cores of the machine,
    and the threads spend the run waiting for one another:
    on a 48-thread host a render test that takes 3 s on its own
    takes 530 s in the parallel run.
    The limits are read when the libraries load,
    so this runs before numpy and torch are imported.
    A variable the caller has set is left alone.
    """
    n_workers = int(os.environ.get("PYTEST_XDIST_WORKER_COUNT", "0"))
    if n_workers < 2:
        return
    try:
        n_cores = len(os.sched_getaffinity(0))
    except AttributeError:  # not on Linux
        n_cores = os.cpu_count() or 1
    share = str(max(1, n_cores // n_workers))
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(name, share)


_share_cores_between_workers()

# pylint: disable=wrong-import-position
import numpy as np
import pytest
import vtk

from polnet.sample.membranes.lipid import read_pdb_ensemble
from polnet.sample.sample import SyntheticSample
from polnet.templates import Registry
from polnet.templates import cache as template_cache

REPO_ROOT = Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------------------
# Constants reused across suites
# ---------------------------------------------------------------------------

TINY_SHAPE = (100, 100, 80)
V_SIZE = 10.0
OFFSET = (4, 4, 4)

# Shape-generator parameter dicts (from_params-compatible keys with
# defaults), used by tests/unit/test_mb_factory.py only: every
# sample-level membrane is an atomistic lipid membrane, the lipid sphere
# below.
SPHERE_PARAMS = {
    "MB_TYPE": "sphere",
    "MB_THICK_RG": (25.0, 35.0),
    "MB_OCC_RG": (0.001, 0.002),
    "MB_OVER_TOL": 0.0,
    "MB_MIN_RAD": 75.0,
    "MB_MAX_RAD": 200.0,
}

ELLIPSOID_PARAMS = {
    "MB_TYPE": "ellipsoid",
    "MB_THICK_RG": (25.0, 35.0),
    "MB_OCC_RG": (0.001, 0.002),
    "MB_OVER_TOL": 0.0,
    "MB_MIN_AXIS": 75.0,
    "MB_MAX_ECC": 0.75,
}

TOROID_PARAMS = {
    "MB_TYPE": "toroid",
    "MB_THICK_RG": (25.0, 35.0),
    "MB_OCC_RG": (0.001, 0.002),
    "MB_OVER_TOL": 0.0,
    "MB_MIN_RAD": 75.0,
    "MB_MAX_RAD": 200.0,
}

# The committed POPC conformer ensemble (200 MODELs) every atomistic lipid
# membrane of the suite is built from, and its ``.mbs`` lipid keys.
POPC_ENSEMBLE_PDB = (
    REPO_ROOT
    / "data"
    / "templates"
    / "membranes"
    / "popc_charmm36_ensemble.pdb"
)
POPC_LIPID_KEYS = {
    "MB_LIPID_CODE": "popc_c",
    "MB_LIPID_N_CONFORMERS": 200,
    "MB_LIPID_ENSEMBLE": "templates/membranes/popc_charmm36_ensemble.pdb",
    "MB_LIPID_OFFSET_A": 19.55,
    "MB_LIPID_DEPTH_A": 15.133,
    "MB_LIPID_AREA_A2": 64.0,
}

# A tiny atomistic lipid sphere for TINY_SHAPE (1000 x 1000 x 800 A): the
# ``LIPID_MBS`` of tests/integration/test_lipid_sphere.py, recentred.
LIPID_SPHERE_PARAMS = {
    "MB_TYPE": "lipid_sphere",
    "MB_CENTER_A": (500.0, 500.0, 400.0),
    "MB_RADIUS_A": 100.0,
    **POPC_LIPID_KEYS,
}

MT_PARAMS = {
    "FLMS_TYPE": "mt",
    # MT_DIMER_CODE is a real registry code; the ``mt_params`` fixture
    # depends on ``blob_footprint``, which monkeypatches
    # template_cache.footprint to return the synthetic MT-dimer blob
    # for any code, so the code's value here is inert.
    "MT_DIMER_CODE": "6dpv_dimer_tails",
    "MT_MMER_ISO": 0.3,
    "MT_SURF_DEC": 0.9,
    "MT_N_PF": 13,
    "MT_MON_LEN": 40.0,
    "MT_MON_WIDTH": 50.0,
    "MT_N_DIMERS": 4,
    "HX_PMER_OCC": 0.3,
    "MT_OVER_TOL": 0.0,
    "MT_MAX_TRIES": 50,
}

ACTIN_PARAMS = {
    "FLMS_TYPE": "actin",
    "ACT_MONOMER_CODE": "8f8p_monomer",
    "ACT_MMER_ISO": 0.3,
    # ACT_ARP_CODE resolves against the real registry (see the
    # ``registry`` fixture below), same as data/in_flms/actin.flms: no
    # synthetic stand-in exists for the Arp2/3 complex.
    "ACT_ARP_CODE": "7tpt_arp23",
    "ACT_ARP_MMER_ISO": 0.1,
    "ACT_ARP_SURF_DEC": 0.9,
    "HX_PMER_OCC": 0.3,
    "HX_MIN_P_LEN": 17.7e4,
    "ACT_TWIST_DEG": -166.62,
    "HX_MZ_LEN": 27.77,
    "ACT_OVER_TOL_INTER": 0.0,
    "ACT_OVER_TOL_VOI": 0.0,
    "HX_MIN_NMMER": 5,
    "A_BPROP": 0.5,
    "A_MAX_P_BRANCH": 5,
}


# ---------------------------------------------------------------------------
# What the run says about itself
# ---------------------------------------------------------------------------


def _lipid_backend_note() -> tuple[bool, str]:
    """Whether the lipid packing can run on the GPU, and a line saying so.

    A cheap check (no kernel is compiled, no CUDA context is opened):
    the ``auto`` backend of the packing makes the full one at run time.
    """
    import importlib.util  # pylint: disable=import-outside-toplevel

    import torch  # pylint: disable=import-outside-toplevel

    if importlib.util.find_spec("warp") is None:
        reason = "warp-lang is not installed"
    elif not torch.cuda.is_available():
        reason = "no CUDA device answers"
    else:
        return True, "lipid packing: GPU backend (warp-lang and CUDA found)"
    return False, (
        f"lipid packing: CPU backend ({reason}). "
        "Every lipid membrane takes about a minute instead of a second "
        "(80 s against 1.3 s for the 100 A test sphere), "
        "so the fast set takes about six times longer. "
        'With a CUDA device, install the extra: pip install -e ".[dev,gpu]"'
    )


def pytest_report_header(config):  # pylint: disable=unused-argument
    """Name the lipid backend at the top of the run."""
    return _lipid_backend_note()[1]


def pytest_terminal_summary(terminalreporter):
    """Repeat the note at the end of a run on the CPU backend."""
    on_gpu, note = _lipid_backend_note()
    if not on_gpu:
        terminalreporter.write_sep("=", "slow run", yellow=True)
        terminalreporter.write_line(note)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def basic_sample():
    return SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)


@pytest.fixture
def sphere_params():
    return dict(SPHERE_PARAMS)


@pytest.fixture
def ellipsoid_params():
    return dict(ELLIPSOID_PARAMS)


@pytest.fixture
def toroid_params():
    return dict(TOROID_PARAMS)


@pytest.fixture
def lipid_sphere_params():
    return dict(LIPID_SPHERE_PARAMS)


@pytest.fixture(scope="session")
def popc_ensemble():
    """Return the committed POPC ensemble, one ``Lipid`` per MODEL.

    In file order; the fixture skips without the file.
    """
    if not POPC_ENSEMBLE_PDB.is_file():
        pytest.skip("POPC ensemble PDB not present")
    return read_pdb_ensemble(POPC_ENSEMBLE_PDB)


def add_lipid_sphere(sample, registry, params=None, seed=42, tomo_index=1):
    """Place the tiny lipid sphere on ``sample`` (one membrane entity).

    The lipid placement seeds itself from ``(seed, tomo_index, entity)``;
    the ``random`` / ``np.random`` seeding in the tests is for what
    follows (filaments, proteins).
    """
    sample.add_set_lipid_membranes(
        params=dict(params or LIPID_SPHERE_PARAMS),
        registry=registry,
        data_path=REPO_ROOT / "data",
        tomo_index=tomo_index,
        seed=seed,
    )


def mt_dimer_blob(shape=(16, 16, 32), sigma=(3.0, 3.0, 6.0)) -> np.ndarray:
    """Return the synthetic, centred, z-elongated Gaussian blob array.

    A plain in-memory array for the array-based ``FootprintUnit``/
    ``MTDimer`` loader, standing in for a real registry footprint via
    ``blob_footprint``.

    Args:
        shape: Array shape.
        sigma: Gaussian widths ``(sx, sy, sz)`` along each axis.
    """
    cx, cy, cz = shape[0] / 2, shape[1] / 2, shape[2] / 2
    sx, sy, sz = sigma
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = ((xs - cx) / sx) ** 2 + ((ys - cy) / sy) ** 2 + ((zs - cz) / sz) ** 2
    return np.exp(-0.5 * r2).astype(np.float32)


def lumen_sphere_blob(shape=(20, 20, 20), sigma=1.5) -> np.ndarray:
    """Return a small, centred Gaussian-sphere array for the lumen tests.

    A plain in-memory array standing in for a lumen species'
    registry footprint via ``lumen_blob_footprint``, built the same
    way as ``tests/unit/test_mt_decorate.py``'s own ``lumen_unit``
    fixture (``_offset_blob(shape=(20, 20, 20), sigma=1.5,
    offset_x=0.0)``): centred at the origin, unlike ``mt_dimer_blob``
    -- about 23 A radius at the test isosurface (``MT_MMER_ISO =
    0.3``), small enough that the lumen radial inset does not clamp
    to the axis under the 13-protofilament test lattice.

    Args:
        shape: Array shape.
        sigma: Gaussian width in voxels, isotropic.
    """
    cx = (shape[0] - 1) / 2.0
    cy = (shape[1] - 1) / 2.0
    cz = (shape[2] - 1) / 2.0
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - cx) / sigma) ** 2
        + ((ys - cy) / sigma) ** 2
        + ((zs - cz) / sigma) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


@pytest.fixture(scope="session")
def registry():
    """Return the real, project-shipped template registry."""
    return Registry.load(REPO_ROOT / "data" / "templates" / "registry.yaml")


@pytest.fixture
def blob_footprint(monkeypatch):
    """Pin every registry code's footprint to the synthetic MT-dimer blob.

    MT unit tests were written against the small synthetic dimer
    (not the real, much larger tubulin footprint), so this monkeypatches
    ``template_cache.footprint`` to return ``mt_dimer_blob()``
    regardless of the ``(registry, code, v_size)`` it is called with.
    """
    blob = mt_dimer_blob()

    def _fake_footprint(registry, code, v_size, cache_root=None):
        return blob

    monkeypatch.setattr(template_cache, "footprint", _fake_footprint)
    return blob


@pytest.fixture
def lumen_blob_footprint(monkeypatch):
    """Pin ``pdb_*`` codes to a small sphere, every other code to the
    MT-dimer blob.

    Under the single shared ``blob_footprint`` blob,
    every lumen candidate is as long as the test microtubule's lumen
    window and wider than the radial inset, so no candidate
    built from it can ever sit inside the lumen -- a lumen build
    under ``blob_footprint`` places nothing at any seed. This
    monkeypatches ``template_cache.footprint`` so a registry code
    starting with ``"pdb_"`` (the shipped lumen species codes,
    ``pdb_1bxn``/``pdb_3gl1``/``pdb_2cg9``) resolves instead to
    ``lumen_sphere_blob()``, a small centred Gaussian sphere whose
    radial inset lands it on the inner wall of the 13-protofilament
    test lattice, which is the geometry the lumen tests need. Every other
    code (the MT dimer itself, any outer-surface decoration) still
    resolves to ``mt_dimer_blob()``, exactly as ``blob_footprint``,
    which is left unchanged.
    """
    dimer_blob = mt_dimer_blob()
    sphere_blob = lumen_sphere_blob()

    def _fake_footprint(registry, code, v_size, cache_root=None):
        if code.startswith("pdb_"):
            return sphere_blob
        return dimer_blob

    monkeypatch.setattr(template_cache, "footprint", _fake_footprint)
    return dimer_blob


@pytest.fixture
def mt_params(blob_footprint):
    return dict(MT_PARAMS)


@pytest.fixture
def actin_params():
    return dict(ACTIN_PARAMS)


@pytest.fixture
def minimal_vtk_sphere():
    """Return a small sphere vtkPolyData usable as a monomer surface."""
    src = vtk.vtkSphereSource()
    src.SetRadius(5.0)
    src.SetThetaResolution(8)
    src.SetPhiResolution(8)
    src.Update()
    return src.GetOutput()


@pytest.fixture
def dummy_density_map():
    """Return a 20x20x20 float32 Gaussian density map (seeded)."""
    rng = np.random.default_rng(42)
    vol = rng.random((20, 20, 20)).astype(np.float32)
    # Add a bright spot in the centre so iso_surface always finds a surface
    cx, cy, cz = 10, 10, 10
    for x in range(8, 13):
        for y in range(8, 13):
            for z in range(8, 13):
                vol[x, y, z] = 0.9
    return vol


@pytest.fixture(autouse=False)
def fixed_seed():
    """Fix Python and NumPy random seeds for deterministic test runs."""
    random.seed(42)
    np.random.seed(42)
    yield
    # No teardown needed


# ---------------------------------------------------------------------------
# Shared invariant checker
# ---------------------------------------------------------------------------


def assert_sample_invariants(sample: SyntheticSample):
    """Assert that a SyntheticSample satisfies all structural invariants.

    Checks the motif table's dtype and, when it holds rows, its
    positions and quaternions; then checks the label registry against
    the motif table, which holds even for an empty sample.

    Args:
        sample: The sample to check.
    """
    # 1. Motif dtype fields (``polnet/motifs/table.py``).
    m = sample.motifs
    required_fields = {
        "label",
        "polymer",
        "monomer",
        "x",
        "y",
        "z",
        "q1",
        "q2",
        "q3",
        "q4",
    }
    assert required_fields.issubset(set(m.dtype.names))

    if len(m) > 0:
        # 2. Positions are finite and lie inside the VOI box. ``_voi``
        # is private, and there is no public shape property, but this
        # helper already lives in the test tree, so reaching into it
        # here is acceptable.
        for f in ("x", "y", "z"):
            assert np.all(np.isfinite(m[f]))
        box = np.asarray(sample._voi.shape) * sample.v_size
        assert np.all((m["x"] >= 0) & (m["x"] <= box[0]))
        assert np.all((m["y"] >= 0) & (m["y"] <= box[1]))
        assert np.all((m["z"] >= 0) & (m["z"] <= box[2]))

        # 3. Quaternions are unit-norm (float64, see
        # polnet/motifs/table.py).
        q = np.stack([m["q1"], m["q2"], m["q3"], m["q4"]], axis=1)
        assert np.allclose(np.linalg.norm(q, axis=1), 1.0, atol=1e-6)

    # 4. Indices are non-negative; holds trivially on an empty table.
    assert np.all(m["polymer"] >= 0)
    assert np.all(m["monomer"] >= 0)

    # 5. Registry consistency: every entry's label is unique and
    # the registry is sorted by label, and every motif label names a
    # known registry entry.
    reg = sample.label_registry
    labels = [e["label"] for e in reg]
    assert len(set(labels)) == len(labels)
    assert labels == sorted(labels)
    assert set(m["label"]) <= set(labels)
