"""Factory for helical filament networks.

Defines :class:`FlmsFactory`, which picks the repeat units, the
parameter generator and the network class of a microtubule (``"mt"``)
or actin (``"actin"``) build from a parsed ``.flms`` configuration
dict. Each repeat unit is wrapped in a :class:`UnitSpec`, which is
also importable from here (it is defined in :mod:`.unit_spec`).
"""

from typing import TYPE_CHECKING, Any

from .actin import create_actin, reject_legacy_actin_schema
from .mt import create_mt, reject_legacy_mt_schema
from .unit_spec import UnitSpec

if TYPE_CHECKING:  # annotations only
    import os

    from ...templates import Registry
    from ..polymers import Network
    from .flms_gen import FlmsParamGen


class FlmsFactory:
    """Factory for creating helical filament network components.

    Instantiates the correct fiber unit, parameter generator, and
    network class from a parsed ``.flms`` configuration dict.
    """

    @classmethod
    def create(
        cls,
        hx_type: str,
        params: dict[str, Any],
        v_size: float,
        occ: float,
        registry: "Registry | None" = None,
        data_path: "str | os.PathLike | None" = None,
    ) -> tuple[
        list[UnitSpec], "FlmsParamGen", type["Network"], dict[str, Any]
    ]:
        """Create the filament components for a helix type.

        The caller builds the network with
        ``NetworkCls(voi=..., v_size=..., **net_kwargs)``.

        Args:
            hx_type (str): Helix type, ``"mt"`` for microtubule or
                ``"actin"`` for actin.
            params (dict[str, Any]): Parsed ``.flms`` configuration dict.
            v_size (float): Voxel size in A.
            occ (float): Target occupancy in percent, in [0, 100],
                already resolved from any ``(lo, hi)`` range by the
                caller.
            registry (polnet.templates.Registry | None): Loaded
                template registry, from which the repeat-unit
                densities are read. Required for ``"mt"`` and
                ``"actin"``. Defaults to None.
            data_path (str | os.PathLike | None): The config's ``input``
                folder; only the actin build reads it, to resolve
                ``ACT_PATHS_FILE``.

        Returns:
            tuple: ``(units, param_gen, NetworkCls, net_kwargs)``.
            *units* is a ``list[UnitSpec]`` with one entry per
            repeat-unit species; a species' ``mmer_id`` (the id
            ``Polymer.get_mmer_id`` reports for its monomers) is its
            index in *units*. Index 0 is the network's filament unit
            (the MT dimer or the actin subunit). An MT build with
            ``MT_DECORATIONS`` then appends one ``role="decoration"``
            entry per species, in ``MT_DECORATIONS`` order, and one
            with ``MT_LUMEN`` appends one ``role="lumen"`` entry per
            code, in ``MT_LUMEN["codes"]`` order. An actin build puts
            the ``role="arp23"`` Arp2/3 complex at index 1.
            *param_gen* is a :class:`FlmsParamGen`, *NetworkCls* is
            the network class, and *net_kwargs* holds every
            constructor argument of *NetworkCls* except ``voi`` and
            ``v_size``.

        Raises:
            ValueError: If *hx_type* is unknown; if *registry* is
                None for an MT or actin build; if *params* holds a
                1.x key (see :func:`~.mt.reject_legacy_mt_schema`
                and :func:`~.actin.reject_legacy_actin_schema`); or
                if the MT or actin build rejects the configuration
                (for example ``ACT_PATHS_FILE`` combined with
                branching, or naming a missing or empty file).
        """
        if hx_type == "mt":
            reject_legacy_mt_schema(params)
            if registry is None:
                raise ValueError(
                    "registry is required when hx_type == 'mt' to "
                    "resolve MT_DIMER_CODE."
                )
            return create_mt(params, v_size, occ, registry)
        if hx_type == "actin":
            reject_legacy_actin_schema(params)
            if registry is None:
                raise ValueError(
                    "registry is required when hx_type == 'actin' to "
                    "resolve ACT_MONOMER_CODE."
                )
            return create_actin(
                params, v_size, occ, registry, data_path=data_path
            )
        raise ValueError(f"Unsupported helix type: {hx_type}")
