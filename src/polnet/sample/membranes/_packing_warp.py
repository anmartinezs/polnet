"""Warp kernels of the GPU lipid packing backend.

Used by :mod:`~polnet.sample.membranes.packing_gpu`.

Importing this module imports Warp. Contents, by section: the probe
kernel; the pose and the pair forces (float32 positions relative to the
frame's origin, float64 sums per atom); the field interpolants and the
rotation helpers (float64); the pose update, the recentring and the
per-lipid statistics (float64, statement for statement
``packing.relax_rigid``); the conformer swaps; the selection in context
(float64 positions and distances, a float32 hash grid that only proposes
atoms). One thread per atom, lipid or pose and no atomic adds, so a run
is bit-reproducible.

Two arguments serve the placement by blocks
(:mod:`~polnet.sample.membranes.tiling`) and are inert on the global path.
``offset`` (``wp.vec3i``) is the index of the field arrays' node ``(0, 0,
0)`` in the global grid: the field interpolants map a point to the global
fractional index from the **global** origin and subtract it, so a cropped
field reads, at every point whose stencil lies in the crop, the bits the
global field reads (``(0, 0, 0)`` for a global field). ``frozen`` marks
the ghost lipids of a block: the pose update and the recentring leave
them where they are and the per-lipid reduction zeroes their energy and
overlap counts; an all-zero mask changes no bit.
"""

from __future__ import annotations

import warp as wp

_PI = 3.141592653589793


@wp.kernel
def probe_kernel(x: wp.array(dtype=float), out: wp.array(dtype=float)):
    """Compute ``out = 2 x + 1``: the availability probe.

    It compiles for the device's own architecture.
    """
    i = wp.tid()
    out[i] = 2.0 * x[i] + 1.0


# ----------------------------------------------------------------------
# the pose and the pair forces (float32 positions, float64 sums)
# ----------------------------------------------------------------------
@wp.kernel
def cast_kernel(
    anchors_d: wp.array(dtype=wp.vec3d),
    rotations_d: wp.array(dtype=wp.mat33d),
    origin: wp.vec3d,
    anchors: wp.array(dtype=wp.vec3),
    rotations: wp.array(dtype=wp.mat33),
):
    """Cast the float64 pose state to float32 for the pair kernels.

    The anchors are relative to ``origin``.
    """
    l = wp.tid()
    a = anchors_d[l] - origin
    anchors[l] = wp.vec3(float(a[0]), float(a[1]), float(a[2]))
    r = rotations_d[l]
    rotations[l] = wp.mat33(
        float(r[0, 0]),
        float(r[0, 1]),
        float(r[0, 2]),
        float(r[1, 0]),
        float(r[1, 1]),
        float(r[1, 2]),
        float(r[2, 0]),
        float(r[2, 1]),
        float(r[2, 2]),
    )


@wp.kernel
def pose_kernel(
    local: wp.array2d(dtype=wp.vec3),
    conformer: wp.array(dtype=int),
    rotations: wp.array(dtype=wp.mat33),
    anchors: wp.array(dtype=wp.vec3),
    n_heavy: int,
    posed: wp.array(dtype=wp.vec3),
):
    """Compute ``posed[l, h] = R_l local[conformer_l, h] + anchor_l``.

    The arithmetic of ``selection.pose``, one thread per atom.
    """
    a = wp.tid()
    l = a / n_heavy
    h = a - l * n_heavy
    posed[a] = rotations[l] * local[conformer[l], h] + anchors[l]


@wp.kernel
def force_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3),
    lipid_id: wp.array(dtype=int),
    cutoff: float,
    radius: float,
    stat_lo: float,
    stat_hi: float,
    force: wp.array(dtype=wp.vec3d),
    energy: wp.array(dtype=wp.float64),
    hits: wp.array(dtype=int),
):
    """Compute the harmonic repulsion of the atoms, one thread per atom.

    The repulsion is that of ``overlap.pair_forces``. Over the atoms of
    *other* lipids within ``radius`` (the hash grid is exact by radius):
    force ``sum (cutoff - d) (x_a - x_b) / d`` for ``d < cutoff``, the
    atom's share of the energy (``E = 1/2 sum_pairs (cutoff - d)^2``, each
    pair visited from both ends: a quarter per visit) and the flags "a
    foreign atom closer than ``stat_lo`` / ``stat_hi``" (bits 0 / 1 of
    ``hits``).
    """
    i = wp.tid()
    p = posed[i]
    me = lipid_id[i]
    f = wp.vec3d(0.0, 0.0, 0.0)
    e = wp.float64(0.0)
    h = int(0)
    for j in wp.hash_grid_query(grid, p, radius):
        if lipid_id[j] != me:
            dv = p - posed[j]
            d = wp.length(dv)
            if d < cutoff:
                w = wp.float64((cutoff - d) / wp.max(d, 1.0e-6))
                f += w * wp.vec3d(
                    wp.float64(dv[0]), wp.float64(dv[1]), wp.float64(dv[2])
                )
                e += wp.float64((cutoff - d) * (cutoff - d))
            if d < stat_lo:
                h = h | 1
            if d < stat_hi:
                h = h | 2
    force[i] = f
    energy[i] = wp.float64(0.25) * e
    hits[i] = h


@wp.kernel
def reduce_kernel(
    posed: wp.array(dtype=wp.vec3),
    anchors: wp.array(dtype=wp.vec3),
    force_atom: wp.array(dtype=wp.vec3d),
    energy_atom: wp.array(dtype=wp.float64),
    hits_atom: wp.array(dtype=int),
    n_heavy: int,
    frozen: wp.array(dtype=int),
    force: wp.array(dtype=wp.vec3d),
    torque: wp.array(dtype=wp.vec3d),
    energy: wp.array(dtype=wp.float64),
    hits_lo: wp.array(dtype=wp.float64),
    hits_hi: wp.array(dtype=wp.float64),
):
    """Compute the total force, torque, energy and hit counts of each lipid.

    The torque is ``sum (x - anchor) x f`` about the phosphorus.

    A frozen lipid (a block's ghost) gets its force and torque like any
    other and zero energy and counts, so the sums over the arrays are the
    block's own lipids'.
    """
    l = wp.tid()
    c = anchors[l]
    f = wp.vec3d(0.0, 0.0, 0.0)
    t = wp.vec3d(0.0, 0.0, 0.0)
    e = wp.float64(0.0)
    n_lo = wp.float64(0.0)
    n_hi = wp.float64(0.0)
    for h in range(n_heavy):
        a = l * n_heavy + h
        fa = force_atom[a]
        arm = posed[a] - c
        f += fa
        t += wp.cross(
            wp.vec3d(
                wp.float64(arm[0]), wp.float64(arm[1]), wp.float64(arm[2])
            ),
            fa,
        )
        e += energy_atom[a]
        if hits_atom[a] & 1:
            n_lo += wp.float64(1.0)
        if hits_atom[a] & 2:
            n_hi += wp.float64(1.0)
    force[l] = f
    torque[l] = t
    if frozen[l] != 0:
        e = wp.float64(0.0)
        n_lo = wp.float64(0.0)
        n_hi = wp.float64(0.0)
    energy[l] = e
    hits_lo[l] = n_lo
    hits_hi[l] = n_hi


@wp.kernel
def pair_count_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3),
    lipid_id: wp.array(dtype=int),
    cutoff: float,
    n_heavy: int,
    frozen: wp.array(dtype=int),
    count: wp.array(dtype=wp.float64),
):
    """Count, per lipid, the foreign atom pairs under ``cutoff`` at its atoms.

    Each pair counts twice over the membrane; a frozen lipid gets zero.
    """
    l = wp.tid()
    n = wp.float64(0.0)
    if frozen[l] != 0:
        count[l] = n
        return
    for h in range(n_heavy):
        a = l * n_heavy + h
        p = posed[a]
        for j in wp.hash_grid_query(grid, p, cutoff):
            if lipid_id[j] != l:
                if wp.length(p - posed[j]) < cutoff:
                    n += wp.float64(1.0)
    count[l] = n


# ----------------------------------------------------------------------
# the field (float32 values, float64 gradient and arithmetic) and the rotations
# ----------------------------------------------------------------------
@wp.func
def field_value(
    vol: wp.array3d(dtype=float),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    p: wp.vec3d,
) -> wp.float64:
    """Return the trilinear value of the ``(nz, ny, nx)`` grid at ``p``.

    As ``lipids.field_values_at``: corners clamped.

    ``origin`` is the global grid's and ``offset`` the index of the array's
    node ``(0, 0, 0)`` in it (module docstring): the fractional index is
    the global one, its integer part shifted by ``offset``.
    """
    q = (p - origin) / spacing
    nz = vol.shape[0]
    ny = vol.shape[1]
    nx = vol.shape[2]
    bx = wp.floor(q[0])
    by = wp.floor(q[1])
    bz = wp.floor(q[2])
    i0 = wp.clamp(int(bx) - offset[0], 0, nx - 1)
    i1 = wp.clamp(int(bx) - offset[0] + 1, 0, nx - 1)
    j0 = wp.clamp(int(by) - offset[1], 0, ny - 1)
    j1 = wp.clamp(int(by) - offset[1] + 1, 0, ny - 1)
    k0 = wp.clamp(int(bz) - offset[2], 0, nz - 1)
    k1 = wp.clamp(int(bz) - offset[2] + 1, 0, nz - 1)
    wx = wp.clamp(q[0] - bx, wp.float64(0.0), wp.float64(1.0))
    wy = wp.clamp(q[1] - by, wp.float64(0.0), wp.float64(1.0))
    wz = wp.clamp(q[2] - bz, wp.float64(0.0), wp.float64(1.0))
    one = wp.float64(1.0)
    c00 = (
        wp.float64(vol[k0, j0, i0]) * (one - wx)
        + wp.float64(vol[k0, j0, i1]) * wx
    )
    c10 = (
        wp.float64(vol[k0, j1, i0]) * (one - wx)
        + wp.float64(vol[k0, j1, i1]) * wx
    )
    c01 = (
        wp.float64(vol[k1, j0, i0]) * (one - wx)
        + wp.float64(vol[k1, j0, i1]) * wx
    )
    c11 = (
        wp.float64(vol[k1, j1, i0]) * (one - wx)
        + wp.float64(vol[k1, j1, i1]) * wx
    )
    c0 = c00 * (one - wy) + c10 * wy
    c1 = c01 * (one - wy) + c11 * wy
    return c0 * (one - wz) + c1 * wz


@wp.func
def to_vec3d(v: wp.vec3) -> wp.vec3d:
    """Return ``v`` as a float64 vector."""
    return wp.vec3d(wp.float64(v[0]), wp.float64(v[1]), wp.float64(v[2]))


@wp.func
def field_normal(
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    p: wp.vec3d,
) -> wp.vec3d:
    """Return the unit ``+grad d`` at ``p``.

    The grid gradient is interpolated trilinearly, then normalised
    (``field.gradient_normals_at``; ``offset`` as in :func:`field_value`).
    """
    q = (p - origin) / spacing
    nz = grad.shape[0]
    ny = grad.shape[1]
    nx = grad.shape[2]
    bx = wp.floor(q[0])
    by = wp.floor(q[1])
    bz = wp.floor(q[2])
    i0 = wp.clamp(int(bx) - offset[0], 0, nx - 1)
    i1 = wp.clamp(int(bx) - offset[0] + 1, 0, nx - 1)
    j0 = wp.clamp(int(by) - offset[1], 0, ny - 1)
    j1 = wp.clamp(int(by) - offset[1] + 1, 0, ny - 1)
    k0 = wp.clamp(int(bz) - offset[2], 0, nz - 1)
    k1 = wp.clamp(int(bz) - offset[2] + 1, 0, nz - 1)
    ti = q[0] - bx
    tj = q[1] - by
    tk = q[2] - bz
    one = wp.float64(1.0)
    g00 = grad[k0, j0, i0] * (one - ti) + grad[k0, j0, i1] * ti
    g01 = grad[k0, j1, i0] * (one - ti) + grad[k0, j1, i1] * ti
    g10 = grad[k1, j0, i0] * (one - ti) + grad[k1, j0, i1] * ti
    g11 = grad[k1, j1, i0] * (one - ti) + grad[k1, j1, i1] * ti
    g0 = g00 * (one - tj) + g01 * tj
    g1 = g10 * (one - tj) + g11 * tj
    g = g0 * (one - tk) + g1 * tk
    return g / wp.length(g)


@wp.func
def set_depth(
    vol: wp.array3d(dtype=float),
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    p: wp.vec3d,
    target: wp.float64,
    newton_steps: int,
    tolerance: wp.float64,
) -> wp.vec3d:
    """Move ``p`` along the normal until ``d(p) = target``.

    As ``FieldGeometry.set_depth``: Newton, early stop.
    """
    moved = p
    for _ in range(newton_steps):
        residual = field_value(vol, origin, spacing, offset, moved) - target
        if wp.abs(residual) <= tolerance:
            break
        moved = moved - residual * field_normal(
            grad, origin, spacing, offset, moved
        )
    return moved


@wp.func
def rotvec_matrix(omega: wp.vec3d) -> wp.mat33d:
    """Return the rotation of angle ``|omega|`` about ``omega``.

    As ``Rotation.from_rotvec``; the identity below 1e-12.
    """
    angle = wp.length(omega)
    if angle < wp.float64(1.0e-12):
        return wp.identity(n=3, dtype=wp.float64)
    return wp.quat_to_matrix(wp.quat_from_axis_angle(omega / angle, angle))


@wp.func
def align_rotation(a: wp.vec3d, b: wp.vec3d) -> wp.mat33d:
    """Return the shortest rotation taking unit ``a`` onto unit ``b``.

    As ``selection.rotations_align``, both collinear branches.
    """
    axis = wp.cross(a, b)
    s = wp.length(axis)
    c = wp.dot(a, b)
    if s < wp.float64(1.0e-12):
        if c < wp.float64(0.0):
            # antiparallel: a half turn about any perpendicular
            # (selection._any_perpendicular)
            seed = wp.vec3d(0.0, 0.0, 0.0)
            ax = wp.abs(a[0])
            ay = wp.abs(a[1])
            az = wp.abs(a[2])
            if ax <= ay and ax <= az:
                seed = wp.vec3d(1.0, 0.0, 0.0)
            elif ay <= az:
                seed = wp.vec3d(0.0, 1.0, 0.0)
            else:
                seed = wp.vec3d(0.0, 0.0, 1.0)
            perpendicular = wp.cross(a, seed)
            perpendicular = perpendicular / wp.length(perpendicular)
            return wp.quat_to_matrix(
                wp.quat_from_axis_angle(perpendicular, wp.float64(_PI))
            )
        return wp.identity(n=3, dtype=wp.float64)
    return wp.quat_to_matrix(wp.quat_from_axis_angle(axis / s, wp.atan2(s, c)))


@wp.func
def clamp_tilt(
    rotation: wp.mat33d,
    axis_local: wp.vec3d,
    tail: wp.vec3d,
    tilt_limit: wp.float64,
) -> wp.mat33d:
    """Rotate the frame back onto the tilt bound.

    Applies when its head-tail axis is further than ``tilt_limit`` from
    ``tail`` (``packing._clamp_tilt``).
    """
    axis_now = rotation * axis_local
    angle = wp.acos(
        wp.clamp(wp.dot(axis_now, tail), wp.float64(-1.0), wp.float64(1.0))
    )
    if angle > tilt_limit:
        back_axis = wp.cross(axis_now, tail)
        back_axis = back_axis / wp.max(
            wp.length(back_axis), wp.float64(1.0e-12)
        )
        return rotvec_matrix(back_axis * (angle - tilt_limit)) * rotation
    return rotation


@wp.func
def tail_direction(normal: wp.vec3d, leaflet: int) -> wp.vec3d:
    """Return the tail direction ``-sign(d) grad d``.

    It is ``-n`` on the outer leaflet (id 0) and ``+n`` on the inner one
    (``FieldGeometry.tail``).
    """
    if leaflet == 0:
        return -normal
    return normal


# ----------------------------------------------------------------------
# the pose update of one iteration, the final recentring, the statistics
# ----------------------------------------------------------------------
@wp.kernel
def move_kernel(
    vol: wp.array3d(dtype=float),
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    frozen: wp.array(dtype=int),
    force: wp.array(dtype=wp.vec3d),
    torque: wp.array(dtype=wp.vec3d),
    target: wp.array(dtype=wp.float64),
    leaflet: wp.array(dtype=int),
    axes: wp.array(dtype=wp.vec3d),
    conformer: wp.array(dtype=int),
    eta_t: wp.float64,
    eta_r: wp.float64,
    normal_stiffness: wp.float64,
    z_max: wp.float64,
    step_max: wp.float64,
    rot_limit: wp.float64,
    tilt_limit: wp.float64,
    newton_steps: int,
    tolerance: wp.float64,
    anchors: wp.array(dtype=wp.vec3d),
    rotations: wp.array(dtype=wp.mat33d),
):
    """Apply ``relax_rigid``'s pose update to one lipid.

    In order: slide + restrained normal move, clip, re-projection, transport,
    rotation, tilt clamp.

    A frozen lipid (a block's ghost) is left where it is.
    """
    l = wp.tid()
    if frozen[l] != 0:
        return
    anchor = anchors[l]
    rotation = rotations[l]
    f = force[l]
    normal = field_normal(grad, origin, spacing, offset, anchor)
    force_normal = wp.dot(f, normal)
    step = eta_t * (f - force_normal * normal)
    if z_max > wp.float64(0.0):
        displacement = (
            field_value(vol, origin, spacing, offset, anchor) - target[l]
        )
        step = (
            step
            + eta_t * (force_normal - normal_stiffness * displacement) * normal
        )
    step_norm = wp.length(step)
    step = step * wp.min(
        wp.float64(1.0), step_max / wp.max(step_norm, wp.float64(1.0e-12))
    )
    moved = anchor + step
    displacement = wp.float64(0.0)
    if z_max > wp.float64(0.0):
        displacement = wp.clamp(
            field_value(vol, origin, spacing, offset, moved) - target[l],
            -z_max,
            z_max,
        )
    moved = set_depth(
        vol,
        grad,
        origin,
        spacing,
        offset,
        moved,
        target[l] + displacement,
        newton_steps,
        tolerance,
    )
    new_normal = field_normal(grad, origin, spacing, offset, moved)
    rotation = align_rotation(normal, new_normal) * rotation
    omega = eta_r * torque[l]
    omega_norm = wp.length(omega)
    omega = omega * wp.min(
        wp.float64(1.0), rot_limit / wp.max(omega_norm, wp.float64(1.0e-12))
    )
    rotation = rotvec_matrix(omega) * rotation
    rotation = clamp_tilt(
        rotation,
        axes[conformer[l]],
        tail_direction(new_normal, leaflet[l]),
        tilt_limit,
    )
    anchors[l] = moved
    rotations[l] = rotation


@wp.kernel
def deviation_kernel(
    vol: wp.array3d(dtype=float),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    anchors: wp.array(dtype=wp.vec3d),
    target: wp.array(dtype=wp.float64),
    deviation: wp.array(dtype=wp.float64),
):
    """``d(anchor) - target`` per lipid."""
    l = wp.tid()
    deviation[l] = (
        field_value(vol, origin, spacing, offset, anchors[l]) - target[l]
    )


@wp.kernel
def recentre_kernel(
    vol: wp.array3d(dtype=float),
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    frozen: wp.array(dtype=int),
    new_target: wp.array(dtype=wp.float64),
    leaflet: wp.array(dtype=int),
    axes: wp.array(dtype=wp.vec3d),
    conformer: wp.array(dtype=int),
    newton_steps: int,
    tolerance: wp.float64,
    tilt_limit: wp.float64,
    anchors: wp.array(dtype=wp.vec3d),
    rotations: wp.array(dtype=wp.mat33d),
):
    """Run the end of ``relax_rigid``.

    Each anchor goes onto its recentred level set, the frame is carried with
    the normal and the tilt bound is re-imposed (frozen lipids left alone).
    """
    l = wp.tid()
    if frozen[l] != 0:
        return
    anchor = anchors[l]
    normal = field_normal(grad, origin, spacing, offset, anchor)
    moved = set_depth(
        vol,
        grad,
        origin,
        spacing,
        offset,
        anchor,
        new_target[l],
        newton_steps,
        tolerance,
    )
    new_normal = field_normal(grad, origin, spacing, offset, moved)
    rotation = align_rotation(normal, new_normal) * rotations[l]
    rotations[l] = clamp_tilt(
        rotation,
        axes[conformer[l]],
        tail_direction(new_normal, leaflet[l]),
        tilt_limit,
    )
    anchors[l] = moved


@wp.kernel
def lipid_stats_kernel(
    vol: wp.array3d(dtype=float),
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    anchors: wp.array(dtype=wp.vec3d),
    rotations: wp.array(dtype=wp.mat33d),
    target: wp.array(dtype=wp.float64),
    leaflet: wp.array(dtype=int),
    axes: wp.array(dtype=wp.vec3d),
    conformer: wp.array(dtype=int),
    tilt_deg: wp.array(dtype=wp.float64),
    deviation: wp.array(dtype=wp.float64),
):
    """Compute the tilt and the depth deviation of each lipid.

    The tilt of the head-tail axis against the tail direction, in degrees,
    and ``d(anchor) - target``.
    """
    l = wp.tid()
    anchor = anchors[l]
    normal = field_normal(grad, origin, spacing, offset, anchor)
    axis_now = rotations[l] * axes[conformer[l]]
    cos_angle = wp.clamp(
        wp.dot(axis_now, tail_direction(normal, leaflet[l])),
        wp.float64(-1.0),
        wp.float64(1.0),
    )
    tilt_deg[l] = wp.acos(cos_angle) * wp.float64(180.0 / _PI)
    deviation[l] = (
        field_value(vol, origin, spacing, offset, anchor) - target[l]
    )


# ----------------------------------------------------------------------
# the conformer swaps
# ----------------------------------------------------------------------
@wp.kernel
def lipid_energy_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3),
    lipid_id: wp.array(dtype=int),
    cutoff: float,
    n_heavy: int,
    energy: wp.array(dtype=wp.float64),
):
    """Compute the overlap energy of each lipid.

    It is ``sum (cutoff - d)^2`` over its atoms' foreign neighbours under
    ``cutoff`` (``overlap._lipid_energies``).
    """
    l = wp.tid()
    e = wp.float64(0.0)
    for h in range(n_heavy):
        a = l * n_heavy + h
        p = posed[a]
        for j in wp.hash_grid_query(grid, p, cutoff):
            if lipid_id[j] != l:
                d = wp.length(p - posed[j])
                if d < cutoff:
                    e += wp.float64((cutoff - d) * (cutoff - d))
    energy[l] = e


@wp.func
def candidate_rotation(
    axis: wp.vec3d, tail: wp.vec3d, lipid: int, azimuth: int, n_azimuths: int
) -> wp.mat33d:
    """Return ``spin(tail, azimuth) @ align(axis -> tail)`` of ``swap_sweep``.

    A fixed azimuth grid, offset per lipid by the golden angle.
    """
    two_pi = wp.float64(2.0 * _PI)
    offset = wp.mod(
        wp.float64(lipid) * wp.float64(0.618033988749895) * two_pi, two_pi
    )
    phi = wp.mod(
        wp.float64(azimuth) * (two_pi / wp.float64(n_azimuths)) + offset,
        two_pi,
    )
    return rotvec_matrix(tail * phi) * align_rotation(axis, tail)


@wp.kernel
def candidate_tail_kernel(
    grad: wp.array3d(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    offset: wp.vec3i,
    anchors: wp.array(dtype=wp.vec3d),
    leaflet: wp.array(dtype=int),
    candidates: wp.array(dtype=int),
    tails: wp.array(dtype=wp.vec3d),
):
    """Compute each candidate anchor's tail direction ``-sign(d) grad d``."""
    c = wp.tid()
    l = candidates[c]
    tails[c] = tail_direction(
        field_normal(grad, origin, spacing, offset, anchors[l]), leaflet[l]
    )


@wp.kernel
def current_energy_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3),
    lipid_id: wp.array(dtype=int),
    cutoff: float,
    candidates: wp.array(dtype=int),
    n_heavy: int,
    current: wp.array(dtype=wp.float64),
):
    """Compute the overlap energy of each candidate lipid's current pose.

    The ``current`` of ``swap_sweep.best_swap``.
    """
    c = wp.tid()
    l = candidates[c]
    e = wp.float64(0.0)
    for h in range(n_heavy):
        p = posed[l * n_heavy + h]
        for j in wp.hash_grid_query(grid, p, cutoff):
            if lipid_id[j] != l:
                d = wp.length(p - posed[j])
                if d < cutoff:
                    e += wp.float64((cutoff - d) * (cutoff - d))
    current[c] = e


@wp.kernel
def score_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3),
    lipid_id: wp.array(dtype=int),
    cutoff: float,
    candidates: wp.array(dtype=int),
    anchors: wp.array(dtype=wp.vec3d),
    origin: wp.vec3d,
    tails: wp.array(dtype=wp.vec3d),
    local: wp.array2d(dtype=wp.vec3),
    axes: wp.array(dtype=wp.vec3d),
    n_heavy: int,
    n_conformers: int,
    n_azimuths: int,
    scores: wp.array(dtype=wp.float64),
):
    """Compute the overlap energy of one pose per thread.

    One thread per (candidate, pose): conformer ``pose % C`` at azimuth
    ``pose // C``.

    The same ``(conformer, azimuth)`` order as ``swap_sweep``
    (``conformer_ids = tile(arange(C), A)``), so the first minimum is the
    CPU's choice. The pose is built in float64 and queried in float32
    relative to ``origin``.
    """
    t = wp.tid()
    n_poses = n_conformers * n_azimuths
    c = t / n_poses
    p = t - c * n_poses
    conformer = p % n_conformers
    azimuth = p / n_conformers
    l = candidates[c]
    rotation = candidate_rotation(
        axes[conformer], tails[c], l, azimuth, n_azimuths
    )
    anchor = anchors[l] - origin
    e = wp.float64(0.0)
    for h in range(n_heavy):
        x = rotation * to_vec3d(local[conformer, h]) + anchor
        q = wp.vec3(float(x[0]), float(x[1]), float(x[2]))
        for j in wp.hash_grid_query(grid, q, cutoff):
            if lipid_id[j] != l:
                d = wp.length(q - posed[j])
                if d < cutoff:
                    e += wp.float64((cutoff - d) * (cutoff - d))
    scores[t] = e


@wp.kernel
def argmin_kernel(
    scores: wp.array(dtype=wp.float64),
    n_poses: int,
    best: wp.array(dtype=int),
    best_energy: wp.array(dtype=wp.float64),
):
    """Per candidate, the first lowest-energy pose."""
    c = wp.tid()
    b = int(0)
    e = scores[c * n_poses]
    for p in range(1, n_poses):
        s = scores[c * n_poses + p]
        if s < e:
            e = s
            b = p
    best[c] = b
    best_energy[c] = e


@wp.kernel
def apply_swaps_kernel(
    candidates: wp.array(dtype=int),
    best: wp.array(dtype=int),
    best_energy: wp.array(dtype=wp.float64),
    current: wp.array(dtype=wp.float64),
    tails: wp.array(dtype=wp.vec3d),
    local: wp.array2d(dtype=wp.vec3),
    axes: wp.array(dtype=wp.vec3d),
    anchors: wp.array(dtype=wp.vec3d),
    origin: wp.vec3d,
    n_heavy: int,
    n_conformers: int,
    n_azimuths: int,
    offset: int,
    conformer: wp.array(dtype=int),
    rotations: wp.array(dtype=wp.mat33d),
    posed: wp.array(dtype=wp.vec3),
    accepted: wp.array(dtype=wp.float64),
):
    """Apply the improving swaps of a batch.

    Each swap sets the conformer, the rotation and the posed atoms of the
    lipid (``swap_sweep``'s acceptance).

    ``accepted[offset + c]`` records the decision of the batch's ``c``-th
    candidate.
    """
    c = wp.tid()
    accepted[offset + c] = wp.float64(0.0)
    if best_energy[c] < current[c] - wp.float64(1.0e-9):
        l = candidates[c]
        p = best[c]
        new_conformer = p % n_conformers
        azimuth = p / n_conformers
        rotation = candidate_rotation(
            axes[new_conformer], tails[c], l, azimuth, n_azimuths
        )
        conformer[l] = new_conformer
        rotations[l] = rotation
        anchor = anchors[l] - origin
        for h in range(n_heavy):
            x = rotation * to_vec3d(local[new_conformer, h]) + anchor
            posed[l * n_heavy + h] = wp.vec3(
                float(x[0]), float(x[1]), float(x[2])
            )
        accepted[offset + c] = wp.float64(1.0)


# ----------------------------------------------------------------------
# the selection in context (step 1 of the packing)
# ----------------------------------------------------------------------
#: Nearest foreign atoms per candidate atom that score
#: (``overlap._SCORE_NEIGHBOURS``), a compile-time length.
SCORE_NEIGHBOURS = 8


@wp.func
def site_rotation(
    axis: wp.vec3d, tail: wp.vec3d, azimuth: wp.float64
) -> wp.mat33d:
    """Return ``spin(tail, azimuth) @ align(axis -> tail)`` of one candidate.

    As ``selection.candidate_rotations``.
    """
    return rotvec_matrix(tail * azimuth) * align_rotation(axis, tail)


@wp.func
def to_vec3(v: wp.vec3d) -> wp.vec3:
    """Return ``v`` as a float32 vector."""
    return wp.vec3(float(v[0]), float(v[1]), float(v[2]))


@wp.kernel
def level_kernel(
    grid: wp.uint64,
    sites32: wp.array(dtype=wp.vec3),
    sites: wp.array(dtype=wp.vec3d),
    radius32: float,
    radius2: wp.float64,
    level: wp.array(dtype=int),
    changed: wp.array(dtype=wp.float64),
):
    """Set ``level[i] = max(level[j] + 1)`` over the earlier sites, in place.

    The earlier sites are the ``j < i`` within the context radius.

    One Jacobi step of the longest-path recursion over the dependency DAG
    of ``PlacedContext`` (``selection.PlacedContext.neighbours``: own sites
    of lower index whose point lies within the radius, ``d <= r`` on the
    float64 points as ``cKDTree.query_ball_point`` decides). Levels only
    grow, so reading a neighbour's level mid-update is harmless; iterated
    until nothing changes, the fixed point is the DAG's depth per site.
    ``changed[i]`` is set when ``level[i]`` moved.
    """
    i = wp.tid()
    p = sites[i]
    best = level[i]
    for j in wp.hash_grid_query(grid, sites32[i], radius32):
        if j < i:
            if wp.length_sq(sites[j] - p) <= radius2:
                lj = level[j] + 1
                if lj > best:
                    best = lj
    if best != level[i]:
        level[i] = best
        changed[i] = wp.float64(1.0)


@wp.kernel
def first_candidate_kernel(
    local: wp.array2d(dtype=wp.vec3d),
    axes: wp.array(dtype=wp.vec3d),
    sites: wp.array(dtype=wp.vec3d),
    tails: wp.array(dtype=wp.vec3d),
    choices: wp.array2d(dtype=int),
    azimuths: wp.array2d(dtype=wp.float64),
    n_heavy: int,
    posed: wp.array(dtype=wp.vec3d),
    posed32: wp.array(dtype=wp.vec3),
):
    """Pose every own lipid at its first candidate, one thread per lipid.

    The first candidate is the choice of a site without context.

    Undecided lipids are skipped by the scoring (``placed``); posing them
    somewhere plausible keeps the hash grid free of a crowded sentinel cell.
    """
    l = wp.tid()
    conformer = choices[l, 0]
    rotation = site_rotation(axes[conformer], tails[l], azimuths[l, 0])
    p = sites[l]
    for h in range(n_heavy):
        x = rotation * local[conformer, h] + p
        posed[l * n_heavy + h] = x
        posed32[l * n_heavy + h] = to_vec3(x)


@wp.kernel
def context_score_kernel(
    grid: wp.uint64,
    posed: wp.array(dtype=wp.vec3d),
    lipid_of_atom: wp.array(dtype=int),
    placed: wp.array(dtype=int),
    anchors: wp.array(dtype=wp.vec3d),
    level_sites: wp.array(dtype=int),
    sites: wp.array(dtype=wp.vec3d),
    tails: wp.array(dtype=wp.vec3d),
    choices: wp.array2d(dtype=int),
    azimuths: wp.array2d(dtype=wp.float64),
    local: wp.array2d(dtype=wp.vec3d),
    axes: wp.array(dtype=wp.vec3d),
    n_heavy: int,
    n_candidates: int,
    cutoff: wp.float64,
    query_radius: float,
    context2: wp.float64,
    scores: wp.array(dtype=wp.float64),
):
    """Compute a candidate pose's overlap energy against the placed context.

    One thread per (site of the launch, candidate).

    ``selection.select_candidate`` for one candidate: the context of
    ``PlacedContext.neighbours`` -- atoms of placed lipids other than the
    site's own whose anchor lies within the context radius of the site --
    scored as ``overlap.overlap_energy`` does: per candidate atom the
    ``SCORE_NEIGHBOURS`` nearest foreign atoms under ``cutoff`` contribute
    ``(cutoff - d)^2``. Positions and distances in float64 (the CPU's);
    the float32 grid, queried with a padded radius, only proposes atoms.
    """
    t = wp.tid()
    s = t / n_candidates
    c = t - s * n_candidates
    l = level_sites[s]
    p = sites[l]
    conformer = choices[l, c]
    rotation = site_rotation(axes[conformer], tails[l], azimuths[l, c])
    e = wp.float64(0.0)
    for h in range(n_heavy):
        x = rotation * local[conformer, h] + p
        q = to_vec3(x)
        nearest = wp.vector(length=8, dtype=wp.float64)
        for k in range(SCORE_NEIGHBOURS):
            nearest[k] = cutoff
        for j in wp.hash_grid_query(grid, q, query_radius):
            lj = lipid_of_atom[j]
            if lj != l:
                if placed[lj] != 0:
                    if wp.length_sq(anchors[lj] - p) <= context2:
                        d = wp.length(x - posed[j])
                        if d < nearest[SCORE_NEIGHBOURS - 1]:
                            k = int(SCORE_NEIGHBOURS - 1)
                            while k > 0 and nearest[k - 1] > d:
                                nearest[k] = nearest[k - 1]
                                k -= 1
                            nearest[k] = d
        for k in range(SCORE_NEIGHBOURS):
            e += (cutoff - nearest[k]) * (cutoff - nearest[k])
    scores[t] = e


@wp.kernel
def context_apply_kernel(
    level_sites: wp.array(dtype=int),
    best: wp.array(dtype=int),
    sites: wp.array(dtype=wp.vec3d),
    tails: wp.array(dtype=wp.vec3d),
    choices: wp.array2d(dtype=int),
    azimuths: wp.array2d(dtype=wp.float64),
    local: wp.array2d(dtype=wp.vec3d),
    axes: wp.array(dtype=wp.vec3d),
    n_heavy: int,
    posed: wp.array(dtype=wp.vec3d),
    posed32: wp.array(dtype=wp.vec3),
    placed: wp.array(dtype=int),
    chosen: wp.array(dtype=int),
):
    """Place the chosen candidate of each site of the launch.

    Its heavy atoms are posed, the lipid is marked placed and the choice is
    recorded.
    """
    s = wp.tid()
    l = level_sites[s]
    b = best[s]
    conformer = choices[l, b]
    rotation = site_rotation(axes[conformer], tails[l], azimuths[l, b])
    p = sites[l]
    for h in range(n_heavy):
        x = rotation * local[conformer, h] + p
        posed[l * n_heavy + h] = x
        posed32[l * n_heavy + h] = to_vec3(x)
    placed[l] = 1
    chosen[l] = b
