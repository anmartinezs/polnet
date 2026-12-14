"""End-to-end pin of the potential render in volts.

Builds a tiny MT-only sample, renders its density with the ice off,
projects it at tilt 0 and turns it into a phase object. The total
phase must equal ``sigma_e * C_SCATTERING_V_A2 * S / v_size**2``,
where ``S`` is the sum over all placed rigid bodies of the
zero-angle scattering factors of their atoms (hydrogens folded as
``f_H(0)`` each).

The integral is conserved because the nearest-voxel deposit conserves
the sum of the atom weights, the Fourier kernel is 1 at k = 0 up to
the discrete grid, the projector sums along z, and the hydrogens are
folded onto their heavy atoms with the weight ``f_H(0)`` each. The
sum of the projection times ``v_size**2`` is the volume integral
divided by ``v_size`` along the beam, i.e. the total potential
integral per voxel area.
"""

import json
import random
from pathlib import Path

import numpy as np
import pytest
import torch

from polnet.motifs import table as motif_table
from polnet.render import RenderConfig, render_tomogram
from polnet.render import tiles as render_tiles
from polnet.render.density import ELEMENT_SYMBOL
from polnet.render.kernels import C_SCATTERING_V_A2, f_e
from polnet.templates import cache as template_cache
from polnet.tem.physics import phase_object, sigma_e
from polnet.tem.project import project
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import (
    MT_PARAMS,
    OFFSET,
    TINY_SHAPE,
    V_SIZE,
    mt_dimer_blob,
)


def _f0(element: str) -> float:
    return float(f_e(element, torch.zeros(())))


def test_phase_integral_matches_atomic_scattering_sum(tmp_path, registry):
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        mp.setattr(
            render_tiles, "tile_edge", lambda gb, halo, supersample=1: 32
        )
        random.seed(42)
        np.random.seed(42)

        data_path = tmp_path / "data"
        (data_path / "in_flms").mkdir(parents=True)
        with open(
            data_path / "in_flms" / "mt.flms", "w", encoding="utf-8"
        ) as fh:
            for key, value in dict(MT_PARAMS).items():
                fh.write(f"{key} = {value!r}\n")

        tomo_dir = tmp_path / "Tomo001"
        tomo = SynthTomo(
            index=1,
            mbs_file_list=[],
            flms_file_list=["in_flms/mt.flms"],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=tomo_dir,
            shape=list(TINY_SHAPE),
            v_size=V_SIZE,
            offset=list(OFFSET),
            registry=registry,
            seed=42,
        )
        tomo.generate_sample()
        tomo.save()

        config = RenderConfig(
            v_size=10.0,
            outputs=["density"],
            ice_density_g_cm3=0,
            device="cpu",
        )
        result = render_tomogram(tomo_dir, 1, config, registry)

    record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))
    assert record["ice_level"] == 0

    density = lio.load_mrc(result["density"])
    p = project(density, [0.0], 10.0)[0]
    phi = phase_object(p, 300.0)

    motifs, label_registry = motif_table.read_parquet(
        tomo_dir / "tomo_001_motifs.parquet"
    )
    total = 0.0
    n_rows = 0
    for entry in label_registry:
        if "template" not in entry:
            continue
        rows = int(np.sum(motifs["label"] == entry["label"]))
        n_rows += rows
        atoms = template_cache.atoms(registry, entry["template"])
        f_h = _f0("H")
        per_body = sum(
            _f0(ELEMENT_SYMBOL[int(z)]) + float(n_h) * f_h
            for z, n_h in zip(atoms.z, atoms.n_h)
        )
        total += rows * per_body
    assert n_rows > 0

    expected = sigma_e(300.0) * C_SCATTERING_V_A2 * total / 10.0**2
    ratio = float(phi.sum()) / expected
    print(f"phase-integral ratio: {ratio:.6f}")
    assert ratio == pytest.approx(1.0, abs=5e-3)
