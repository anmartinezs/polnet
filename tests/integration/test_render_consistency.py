"""Render self-consistency across voxel sizes.

The renderer is resolution independent:
one sample, rendered at two voxel sizes with the same kernel,
must give the same density up to the nearest-voxel deposit.
A tiny sphere + MT sample is rendered at
10 A and at 5 A, the 5 A volume is Fourier-cropped to the 10 A
grid (:func:`polnet.render.fsc.fourier_crop`), and the FSC between
the two is held above a band threshold
(at least 0.90 up to 1/2 Nyquist of the coarse grid)
and above the incoherent nearest-voxel jitter bound
(:func:`polnet.render.fsc.jitter_bound`) up to 3/4 Nyquist.

Both renders use the same absolute kernel
(``resolution_A = 10``, ``gaussian_sigma_factor = 0.6``, sigma 6 A),
so the only difference between them is the deposit grid.
The jitter bound itself stays above 0.5 up to Nyquist (0.57 there),
so the FSC is not expected to cross 0.5:
the guard is a band minimum, not a crossing.
"""

import random
from pathlib import Path

import numpy as np
import pytest
import torch

from polnet.render import RenderConfig, render_tomogram
from polnet.render import fsc as rfsc
from polnet.templates import cache as template_cache
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    MT_PARAMS,
    OFFSET,
    REPO_ROOT,
    TINY_SHAPE,
    V_SIZE,
    mt_dimer_blob,
)

V_COARSE, V_FINE = 10.0, 5.0
# Minimum FSC up to this fraction of the coarse
# Nyquist must reach MIN_FSC; the jitter bound is checked up to
# JITTER_BAND.
BAND, MIN_FSC, JITTER_BAND = 0.5, 0.90, 0.75
_NYQ_FRACS = (0.25, 0.5, 0.75)

# The whole module is in the slow set (on-demand, no CI: run by hand
# before a change to the render): its fixture renders the sample at
# 10 A and 5 A, 6 s alone and ~60 s of a default run whose workers share
# the GPU.
pytestmark = pytest.mark.slow


def _write_config(path: Path, params: dict) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture(scope="module")
def tomo_dir(tmp_path_factory, registry):
    """Yield a saved tiny sphere + MT sample, built once for the module.

    Same recipe and seed as ``test_render_engine.py``'s fixture:
    the seed is one measured to give a non-empty MT network.
    """
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)

        random.seed(42)
        np.random.seed(42)

        tmp_path = tmp_path_factory.mktemp("render_consistency")
        data_path = tmp_path / "data"
        (data_path / "in_mbs").mkdir(parents=True)
        (data_path / "in_flms").mkdir(parents=True)
        # the lipid ensemble path is resolved against data_path
        (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")
        _write_config(data_path / "in_mbs" / "sphere.mbs", LIPID_SPHERE_PARAMS)
        _write_config(data_path / "in_flms" / "mt.flms", dict(MT_PARAMS))

        out = tmp_path / "Tomo001"
        tomo = SynthTomo(
            index=1,
            mbs_file_list=["in_mbs/sphere.mbs"],
            flms_file_list=["in_flms/mt.flms"],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=out,
            shape=list(TINY_SHAPE),
            v_size=V_SIZE,
            offset=list(OFFSET),
            registry=registry,
            seed=42,
        )
        tomo.generate_sample()
        tomo.save()
        yield out


def _render_density(tomo_dir: Path, v_size: float, registry) -> np.ndarray:
    """Render the density only, at ``v_size``, with the shared kernel."""
    config = RenderConfig(
        v_size=v_size,
        outputs=["density"],
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.0,
        device="auto",
        tile_budget_gb=4.0,
    )
    result = render_tomogram(tomo_dir, 1, config, registry)
    return lio.load_mrc(result["density"]).astype(np.float32)


@pytest.fixture(scope="module")
def consistency_curve(tomo_dir, registry):
    """``(freq, curve, coarse_shape)`` of the 10 A render against the
    5 A render Fourier-cropped to the 10 A grid."""
    coarse = _render_density(tomo_dir, V_COARSE, registry)
    fine = _render_density(tomo_dir, V_FINE, registry)

    coarse_extent = np.asarray(coarse.shape) * V_COARSE
    fine_extent = np.asarray(fine.shape) * V_FINE
    assert np.all(np.abs(coarse_extent - fine_extent) <= V_COARSE), (
        f"box extent mismatch: coarse {coarse_extent} A vs "
        f"fine {fine_extent} A"
    )

    device = "cuda" if torch.cuda.is_available() else "cpu"
    t_fine = torch.from_numpy(fine).to(device)
    t_coarse = torch.from_numpy(coarse).to(device)
    cropped = rfsc.fourier_crop(t_fine, tuple(coarse.shape))
    freq, curve = rfsc.fsc(t_coarse, cropped, V_COARSE)
    return freq.cpu().numpy(), curve.cpu().numpy(), coarse.shape


def _at(freq, curve, k):
    return float(np.interp(k, freq, curve))


class TestRenderConsistency:
    """One sample, two voxel sizes, one density."""

    def test_fine_render_has_the_expected_grid(self, consistency_curve):
        _, _, coarse_shape = consistency_curve
        assert tuple(coarse_shape) == TINY_SHAPE

    def test_band_fsc_meets_the_threshold(self, consistency_curve):
        """FSC at least 0.90 up to 1/2 Nyquist of the
        coarse grid (measured 0.996 on this sample)."""
        freq, curve, _ = consistency_curve
        nyquist = 1.0 / (2.0 * V_COARSE)
        # Shown with ``pytest -rP``: the FSC at four Nyquist fractions.
        print(
            "FSC at 1/4, 1/2, 3/4, 1 x Nyquist:",
            [
                round(_at(freq, curve, f * nyquist), 4)
                for f in (0.25, 0.5, 0.75, 1.0)
            ],
        )
        in_band = freq <= BAND * nyquist
        assert in_band.any()
        band_min = float(curve[in_band].min())
        assert band_min >= MIN_FSC, (
            f"min FSC up to {BAND:g} x Nyquist = {band_min:.4f} "
            f"< {MIN_FSC:g}; curve {np.round(curve, 3).tolist()}"
        )

    def test_fsc_stays_above_the_jitter_bound(self, consistency_curve):
        """The only difference between the renders is the nearest-
        voxel deposit, whose worst case is the incoherent product of
        the two sinc fractions; the measured curve must sit above it
        at 1/4, 1/2 and 3/4 Nyquist."""
        freq, curve, _ = consistency_curve
        nyquist = 1.0 / (2.0 * V_COARSE)
        for frac in _NYQ_FRACS:
            if frac > JITTER_BAND:
                continue
            k = frac * nyquist
            measured = _at(freq, curve, k)
            bound = rfsc.jitter_bound(k, V_COARSE, V_FINE)
            assert measured >= bound, (
                f"FSC {measured:.4f} at {frac:g} x Nyquist is below the "
                f"jitter bound {bound:.4f}"
            )

    def test_low_frequency_agreement_is_near_perfect(self, consistency_curve):
        """Below 1/4 Nyquist the two renders are the same density."""
        freq, curve, _ = consistency_curve
        nyquist = 1.0 / (2.0 * V_COARSE)
        assert _at(freq, curve, 0.25 * nyquist) >= 0.99
