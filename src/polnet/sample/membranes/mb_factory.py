"""Factory and registry of the membrane generator classes.

:class:`MbFactory` maps the ``MB_TYPE`` names (``"sphere"``,
``"ellipsoid"``, ``"toroid"``, ``"curvatubes"``) to generator classes
through a class-level registry filled by the
:meth:`MbFactory.register` decorator. Two ``.mbs`` schema checks live
beside it: :func:`reject_legacy_mb_schema` (keys no generator reads)
and :func:`reject_mesh_only_mb_schema` (an ``.mbs`` that is not a
lipid membrane).
"""

from typing import TYPE_CHECKING

if TYPE_CHECKING:  # annotations only: the generators import this module
    from collections.abc import Callable
    from typing import TypeVar

    from .mb import MbGen

    _GenT = TypeVar("_GenT", bound=type[MbGen])

_MB_LEGACY_KEYS = ("MB_DEN_CF_RG", "MB_LAYER_S_RG")


def reject_legacy_mb_schema(params: dict) -> None:
    """Refuse an ``.mbs`` dict that holds a membrane density-profile key.

    ``MB_DEN_CF_RG`` and ``MB_LAYER_S_RG`` describe a membrane density
    profile (the density contrast factor and the per-leaflet Gaussian
    sigma). The sample stage builds no density volume, so nothing reads
    them; the shape generators take their mask thickness from the
    ``MB_THICK_RG`` key.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Raises:
        ValueError: If ``params`` has the key ``MB_DEN_CF_RG`` or the key
            ``MB_LAYER_S_RG``, whatever its value.
    """
    found = [k for k in _MB_LEGACY_KEYS if k in params]
    if found:
        raise ValueError(
            "Unsupported membrane keys in .mbs config: "
            f"{found}. No stage reads a membrane density profile; the "
            "shape generators take their thickness from MB_THICK_RG. "
            "Remove these keys from the file."
        )


def reject_mesh_only_mb_schema(params: dict) -> None:
    """Refuse an ``.mbs`` dict that is not an atomistic lipid membrane.

    Every membrane of the sample is a lipid membrane drawn from one shape
    generator, so :class:`~polnet.tomogram.SynthTomo` applies this check to
    each ``.mbs`` it loads. Not called by :meth:`MbFactory.create`, which
    the lipid path uses itself.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Raises:
        ValueError: Unless ``params`` has the key ``MB_LIPID_ENSEMBLE``
            (whatever its value) or its ``MB_TYPE`` is ``lipid_sphere``,
            which is the test of ``lipids.is_lipid_membrane``. The other
            lipid keys that the message names are not looked at here.
    """
    from . import lipids

    if not lipids.is_lipid_membrane(params):
        raise ValueError(
            "Every membrane is an atomistic lipid membrane: an .mbs must "
            "carry the lipid keys MB_LIPID_CODE, MB_LIPID_N_CONFORMERS, "
            "MB_LIPID_ENSEMBLE, MB_LIPID_OFFSET_A, MB_LIPID_DEPTH_A and "
            "MB_LIPID_AREA_A2 (or MB_TYPE = lipid_sphere). "
            "See data/in_mbs/sphere.mbs for an example."
        )


class MbFactory:
    """Registry of the membrane generator classes, by ``MB_TYPE`` name.

    Not meant to be instantiated: :meth:`register` and :meth:`create` are
    class methods over one class-level registry. Importing
    :mod:`polnet.sample.membranes` imports the generator modules, whose
    ``@MbFactory.register`` decorators fill it with ``sphere``,
    ``ellipsoid``, ``toroid`` and ``curvatubes``, the last only when its
    module can be imported.
    """

    __registry: "dict[str, type[MbGen]]" = {}

    @classmethod
    def register(cls, name: str) -> "Callable[[_GenT], _GenT]":
        """Class decorator that registers a generator class under a name.

        Args:
            name (str): The ``MB_TYPE`` name. A name that is registered
                already is replaced, without a warning.

        Returns:
            Callable[[_GenT], _GenT]: The decorator, which stores the class
            and returns it unchanged. Nothing checks that the class is an
            ``MbGen`` subclass.
        """

        def inner(subclass: "_GenT") -> "_GenT":
            """Store ``subclass`` under ``name`` and return it."""
            cls.__registry[name] = subclass
            return subclass

        return inner

    @classmethod
    def create(cls, mb_type: str, params: dict) -> "MbGen":
        """Build the generator registered under a name from ``.mbs`` keys.

        Args:
            mb_type (str): A registered name. It is taken from this
                argument, not from ``params["MB_TYPE"]``, and the alias
                ``lipid_sphere`` is not a registered name
                (``lipids.generator_type`` resolves it to ``sphere``).
            params (dict): The keys and values of an ``.mbs`` file, passed
                to the ``from_params`` of the registered class.

        Returns:
            MbGen: The generator that ``from_params(params)`` returns.

        Raises:
            ValueError: If ``params`` has the key ``MB_DEN_CF_RG`` or
                ``MB_LAYER_S_RG`` (:func:`reject_legacy_mb_schema`, checked
                first), or if ``mb_type`` is not registered. What
                ``from_params`` raises passes through, such as the
                ``ValueError`` of an ``MB_THICK_RG`` range that is not
                ordered as ``(min, max)``.
        """
        reject_legacy_mb_schema(params)
        if mb_type not in cls.__registry:
            hint = ""
            if mb_type == "curvatubes":
                hint = (
                    " The curvatubes generator requires the "
                    "'curvatubes' extra: pip install polnet[curvatubes]"
                )
            raise ValueError(
                f"Membrane type '{mb_type}' is not registered. "
                f"Available types: {list(cls.__registry.keys())}.{hint}"
            )
        return cls.__registry[mb_type].from_params(params)
