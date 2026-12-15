"""Fitted Arp2/3 branch-junction geometry, derived from PDB 7TPT.

Source: PDB 7TPT (Ding et al. 2022, PNAS 119:e2202723119, "Structure
of Arp2/3 complex at a branched actin filament junction", 3.9 A
cryo-EM).

The constants below come from one rigid fit of 7TPT.

Frame conventions:

* S: the canonical subunit frame of the mother subunit nearest the
  Arp2/3 complex (chain "P" of 7TPT). +z is the
  mother's helical axis (direction of positive rise), +x points from
  the axis to that subunit's mass-weighted centroid, +y = z cross x.
  Every constant below is expressed in this frame, with the origin
  at that subunit's on-axis point.
* T: 7TPT's deposited orientation, origin at the Arp2/3 complex's
  mass-weighted centroid -- the frame of the ``7tpt_arp23``
  template (step C, no rotation applied at bake time). ``ARP_POSE_Q`` is the
  T -> S rotation, applied at placement time.
* L: the frame of the actin template (``8f8p_monomer``), offset from
  S by ``ACT_LOCAL_AZIMUTH`` about z (the template was translated
  but never rotated relative to the 8F8P-aligned frame).

7TPT's chains H-U (14 actin subunits) were partitioned by
clustering on fitted screw axes into two filaments:

* mother:   chains L, M, N, O, P, Q, R, S, T, U
  (rise 28.13 A, twist -167.08 deg)
* daughter: chains H, I, J, K
  (rise 28.22 A, twist -167.32 deg)

Arp3 (chain A) and Arp2 (chain B) occupy the daughter's first two
subunit positions; the daughter's own actin starts at subunit 3,
chain "H".

These values are derived, not configurable. They are mutually
constrained -- moving one without the others detaches the assembly
-- so they are not exposed as ``.flms`` keys.
Do not hand-edit this file: a new fit must replace all of them at
once.
"""

import numpy as np

#: unit quaternion (w, x, y, z), rotates T-coordinates into S-coordinates.
ARP_POSE_Q = np.array(
    (0.4261862213, -0.3045871519, 0.5317893842, -0.6654261962)
)

#: S-coordinates of the Arp2/3 complex centroid, relative to the
#: mother anchor (A).
ARP_POSE_T = np.array((51.6341194523, -26.3817744709, 21.2337057251))

#: S-coordinates of the daughter's subunit-3 on-axis point, relative
#: to the mother anchor (A).
DAUGHTER_SEED = np.array((90.5067355088, -56.2784944366, 23.5123036229))

#: unit vector, daughter growth direction, in S-coordinates.
DAUGHTER_AXIS = np.array((0.8590095137, -0.3709058298, 0.3528902390))

#: unit vector, subunit 3's outward radial direction, in S-coordinates.
DAUGHTER_RADIAL = np.array((-0.4809551253, -0.8208792239, 0.3079601716))

#: degrees; azimuth of the actin template's local frame
#: (``8f8p_monomer``) relative to the canonical subunit frame S about
#: the helical axis.
ACT_LOCAL_AZIMUTH = 169.0529425510

#: degrees; angle between the daughter growth direction and the
#: mother's local +z, for the record.
BRANCH_ANGLE_DEG = 69.3358027109

#: ``"matched"`` or ``"flipped"`` -- whether 7TPT's mother filament
#: screw sense agrees with 8F8P's convention.
POLARITY = "matched"
