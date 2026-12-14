"""An ``inter = boundary = 0`` build still places actin.

The overlap tolerance has three independent fractions, for the
intra-filament, inter-filament and VOI-boundary tests
(:class:`~polnet.sample.polymers.tolerance.OverlapTolerance`); the
interdigitation floor applies to the intra-filament test only. An
actin build with ``ACT_OVER_TOL_INTER = ACT_OVER_TOL_VOI = 0.0`` must
still place filaments, driven by the derived ``intra`` floor alone.
"""

import random

import numpy as np

from polnet.sample.filaments.flms_factory import FlmsFactory
from tests.conftest import TINY_SHAPE, V_SIZE

SEED = 42


class TestActinBuildGate:
    def test_places_a_full_length_polymer_with_zero_inter_and_boundary_tol(
        self, actin_params, registry
    ):
        actin_params["ACT_OVER_TOL_INTER"] = 0.0
        actin_params["ACT_OVER_TOL_VOI"] = 0.0

        random.seed(SEED)
        np.random.seed(SEED)

        voi = np.ones(TINY_SHAPE, dtype=bool)
        _, _, NetworkCls, net_kwargs = FlmsFactory.create(
            "actin",
            actin_params,
            V_SIZE,
            occ=actin_params["HX_PMER_OCC"],
            registry=registry,
        )
        net = NetworkCls(voi=voi, v_size=V_SIZE, **net_kwargs)
        net.set_min_nmmer(actin_params["HX_MIN_NMMER"])
        net.build_network()

        unit_counts = [net._pl[i].num_mmers for i in range(net.num_pmers)]
        print(f"polymers={net.num_pmers} unit_counts={unit_counts}")

        assert net.num_pmers >= 1
        assert max(unit_counts) >= actin_params["HX_MIN_NMMER"]
