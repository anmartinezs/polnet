"""Branched worm-like-chain parameter generator for actin filaments.

Defines :class:`HxParamGenBranched`, which extends
:class:`FlmsParamGen` with the per-filament persistence-length draw
used by the worm-like-chain centreline (:mod:`.centreline`), a
Bernoulli branching trial and the draw of the Arp2/3 tilt angle. It
provides the stochastic parameter sampling for
:class:`~polnet.sample.filaments.actin.network.NetHelixFiberB`.
"""

import random
import numpy as np

from ..flms_gen import FlmsParamGen


class HxParamGenBranched(FlmsParamGen):
    """Extends :class:`FlmsParamGen` with stochastic branching.

    Adds the persistence-length draw, a Bernoulli trial that decides
    whether a new filament branches from an existing one, and the
    draw of the tilt angle of the Arp2/3 complex at a branch.
    """

    def gen_persistence_length(
        self, min_p: float, scale: float = 0.0
    ) -> float:
        """Draw a per-filament persistence length, in A.

        The draw is ``min_p + Exp(scale)``, a shifted exponential
        with mean ``min_p + scale``. With ``scale <= 0`` (the
        default, ``HX_P_LEN_SCALE`` absent) no random number is
        consumed and the persistence length is ``min_p``: a measured
        value such as 17.7 um [Gittes 1993] is a single number, so
        the spread is opt-in.

        Args:
            min_p (float): Minimum persistence length (A).
            scale (float): Scale of the exponential spread above
                ``min_p`` (A); ``<= 0`` disables the draw
                (default 0.0).

        Returns:
            float: Persistence length in A, at least ``min_p``.
        """
        if scale <= 0:
            return float(min_p)
        return float(min_p + np.random.exponential(scale))

    def gen_branch(self, b_prob: float = 0.5) -> bool:
        """Decide stochastically whether to initiate a branch.

        Draws from a Bernoulli(b_prob) distribution.

        Args:
            b_prob (float): Branching probability (default 0.5).

        Returns:
            bool: True if a branch should be created.
        """
        return random.random() <= b_prob

    def gen_arp_tilt_angle(self, std: float = 7.0) -> float:
        """Draw the tilt angle of the Arp2/3 complex, in degrees.

        Normal about zero, reflected about zero (absolute value) and
        clipped below 180 degrees, so the result is a rotation
        magnitude in [0, 180).

        The tilt axis azimuth is uniform, so a rotation of -d about
        an axis is the rotation of +d about the opposite axis, and
        the reflected draw loses nothing.

        Args:
            std (float): Standard deviation in degrees; <= 0 returns
                0.0 (default 7.0).

        Returns:
            float: Tilt angle in degrees.
        """
        if std <= 0:
            return 0.0
        return min(abs(random.gauss(0.0, std)), 180.0 - 1e-3)
