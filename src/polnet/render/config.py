"""Render stage configuration.

:class:`RenderConfig` holds the ``render`` YAML section's keys, their
defaults, validation, and the mapping onto the device list and onto
:class:`polnet.render.density.RenderParams` (the density subset of
the section, extended with a per-tomogram seed and index).
:data:`OUTPUTS` lists the output names a config may request.
"""

import difflib
import operator
import re
from dataclasses import dataclass, field, fields
from typing import TYPE_CHECKING

import torch

from . import solvent
from .density import RenderParams

if TYPE_CHECKING:  # annotations only
    from typing import Self

OUTPUTS = ("density", "labels", "instances", "mics", "rec")

# One piece of a device list: ``cuda:`` and a decimal index.
_CUDA_INDEX = re.compile(r"cuda:\d+")


@dataclass
class RenderConfig:
    """The ``render`` YAML section.

    Attributes:
        v_size (float): Render voxel size in A. Required, no default.
        outputs (list[str]): Requested outputs, a subset of :data:`OUTPUTS`.
        density_model (str): ``"scattering"``, the only value.
        resolution_A (float): Anchor resolution of the Gaussian kernel
            width, in A.
        gaussian_sigma_factor (float): ``sigma_A = factor * resolution_A``.
        b_factor_A2 (float): Extra Debye-Waller damping on top of the
            resolution anchor, in A^2.
        ice_density_g_cm3 (float): Bulk ice density in g/cm^3; ``0`` renders
            no solvent (no ice level, no texture).
        ice_texture_amplitude (float): Texture amplitude, as a fraction of
            the ice level; ``0`` disables the texture.
        ice_texture_length_A (float): Texture correlation length in A.
        label_occupancy (float): Occupancy a voxel must reach to be
            labelled; the engine's atom label mask is
            ``atom_occupancy >= label_occupancy``.
        band_occupancy (str): Solvent exclusion inside the band of an
            atomistic lipid membrane (``kind = "lipid"``). ``"core"`` forces
            the occupancy to 1 only over the hydrophobic core
            ``|d| <= band_core_A``, the head-group zone keeping its
            atom-derived occupancy with water in the gaps. ``"full"``
            forces it over the whole band ``|d| <= d_max``, which leaves
            the head groups without water and darker than ice; it is a
            comparison mode. In both modes the label band is the full band
            and the exclusion is lifted, by the rule of
            :func:`~polnet.render.density.lipid_packing_min`, over the
            footprint of the lipids another entity displaced.
        band_core_A (float): Half-width of the core in A: the zone
            ``band_occupancy = "core"`` dries and, in either mode, the one
            ``band_core_fill`` floors.
        fold_hydrogens (bool): Deposit each heavy atom's implicit hydrogens
            into the density (an extra hydrogen scattering term at the
            heavy atom); see :attr:`RenderParams.fold_hydrogens`.
        band_core_fill (bool): Floor the core ``|d| <= band_core_A`` of
            every lipid band at a hydrocarbon continuum, so what the lipid
            atoms leave empty there is hydrocarbon rather than vacuum; see
            :attr:`RenderParams.band_core_fill`. Off by default.
        band_core_fill_density_g_cm3 (float): Density of that continuum as
            CH2, in g/cm^3;
            see :attr:`RenderParams.band_core_fill_density_g_cm3`.
        supersample (int): Render supersampling factor (``1`` = no
            supersampling). The density is accumulated on a grid
            ``supersample`` times finer and brought back; products
            stay at ``v_size``.
        supersample_taper (float): Start of the isotropic raised-cosine
            taper as a fraction of the coarse Nyquist; ``1.0`` means
            no taper.
        device (str): ``"cpu"``, ``"cuda"``, ``"cuda:0,cuda:1"``, or
            ``"auto"``; see :meth:`devices`.
        tile_budget_gb (float): Per-tile memory budget in gigabytes.
        tem (str | None): Path to a ``.tem`` file; required when ``mics``
            or ``rec`` is requested.
    """

    v_size: float
    outputs: list[str] = field(default_factory=lambda: ["density"])
    density_model: str = "scattering"
    resolution_A: float = 10.0
    gaussian_sigma_factor: float = 0.225
    b_factor_A2: float = 0.0
    ice_density_g_cm3: float = 0.93
    ice_texture_amplitude: float = 0.0
    ice_texture_length_A: float = 3.0
    label_occupancy: float = 0.5
    band_occupancy: str = "core"
    band_core_A: float = 15.0
    fold_hydrogens: bool = True
    band_core_fill: bool = False
    band_core_fill_density_g_cm3: float = solvent.HYDROCARBON_DENSITY_G_CM3
    supersample: int = 1
    supersample_taper: float = 0.7
    device: str = "auto"
    tile_budget_gb: float = 4.0
    tem: str | None = None

    @classmethod
    def from_dict(cls, section: dict, overrides: dict | None = None) -> "Self":
        """Build a validated config from the YAML ``render`` section.

        ``overrides`` (typically the CLI flags) is applied on a copy of
        ``section``, so each of its keys replaces the YAML value;
        :meth:`validate` runs before returning.

        Args:
            section (dict): The YAML ``render`` mapping; not modified.
            overrides (dict | None): Keys to apply on top of
                ``section``, or ``None``.

        Returns:
            RenderConfig: The merged, validated config.

        Raises:
            TypeError: If a merged key is not a field of the config (the
                message lists the unknown keys of the ``render``
                section, each with the key it may stand for), or if
                ``v_size`` is missing.
            ValueError: As :meth:`validate` raises.
        """
        merged = dict(section)
        if overrides:
            merged.update(overrides)
        known = [f.name for f in fields(cls)]
        unknown = sorted((key for key in merged if key not in known), key=str)
        if unknown:
            hinted = []
            for key in unknown:
                close = difflib.get_close_matches(str(key), known, 1, 0.8)
                hinted.append(
                    f"{key} (did you mean {close[0]}?)" if close else f"{key}"
                )
            raise TypeError(
                "unknown key(s) in the 'render' section: "
                + ", ".join(hinted)
                + ". Check the spelling."
            )
        if "v_size" not in merged:
            raise TypeError(
                "the 'render' section has no 'v_size' (the render voxel "
                "size in A); set it there or with --v-size."
            )
        config = cls(**merged)
        config.validate()
        return config

    def validate(self) -> None:
        """Check the config for internal consistency.

        ``resolution_A``, ``gaussian_sigma_factor``, ``b_factor_A2``, the
        three ice keys, ``fold_hydrogens``, ``band_core_fill`` and the
        existence of the ``tem`` file are not checked. ``device`` is
        checked for its form only: whether the CUDA devices it names
        exist is checked by
        :func:`~polnet.render.engine.render_tomogram`.

        Raises:
            ValueError: If an output is not in :data:`OUTPUTS`, if
                ``mics``/``rec`` is requested without ``density``, if
                ``mics``/``rec`` is requested without ``tem``, if
                ``density_model`` is not ``"scattering"``, if
                ``v_size``, ``tile_budget_gb``, ``label_occupancy``,
                ``band_core_A``, ``band_core_fill_density_g_cm3`` or
                ``supersample_taper`` is not a number (text such as
                ``"5.0"``, a list, ``None``), if
                ``v_size <= 0``, if ``tile_budget_gb <= 0``, if
                ``label_occupancy`` is not in ``(0, 1]``, if
                ``band_occupancy`` is not ``"full"`` or ``"core"``, if
                ``band_core_A <= 0``, if
                ``band_core_fill_density_g_cm3 <= 0`` (whether or not
                ``band_core_fill`` is on), if ``supersample`` is not an
                ``int`` >= 1 (a ``bool`` is rejected), if
                ``supersample_taper`` is not in ``(0, 1]``, or if
                ``device`` is not ``"auto"``, ``"cpu"``, ``"cuda"`` or
                a comma-separated list of ``cuda:<index>``.
        """
        self._validate_outputs()
        self._validate_device()
        self._validate_model()
        self._validate_scalars()
        self._validate_supersample()

    def _validate_outputs(self) -> None:
        """Check the requested outputs and their prerequisites."""
        for name in self.outputs:
            if name not in OUTPUTS:
                raise ValueError(f"unknown render output: {name!r}")
        needs_tem = "mics" in self.outputs or "rec" in self.outputs
        if needs_tem and "density" not in self.outputs:
            raise ValueError(
                "'mics'/'rec' require 'density' to also be requested"
            )
        if needs_tem and self.tem is None:
            raise ValueError("'mics'/'rec' require 'tem' to be set")

    def _validate_device(self) -> None:
        """Check the form of the device string."""
        device = self.device
        if isinstance(device, str):
            if device in ("auto", "cpu", "cuda"):
                return
            if all(_CUDA_INDEX.fullmatch(part) for part in device.split(",")):
                return
        raise ValueError(
            f"render device {device!r} is not valid (key 'device' of the "
            "render section, or --device); the valid values are 'auto', "
            "'cpu', 'cuda' and a comma-separated list of 'cuda:<index>' "
            "such as 'cuda:0,cuda:1'"
        )

    def _validate_model(self) -> None:
        """Check the density model name."""
        if self.density_model != "scattering":
            raise ValueError(f"unknown density_model: {self.density_model!r}")

    def _number(self, name: str) -> float:
        """Return the value of a key that a range check compares.

        Args:
            name (str): The name of a key of the ``render`` section.

        Returns:
            float: The value as it is, when it can be compared with a
            number (an ``int``, a ``float``, a NumPy scalar).

        Raises:
            ValueError: If it cannot (text, a list, ``None``); the
                message names the key as ``render.<name>``.
        """
        value = getattr(self, name)
        try:
            operator.le(value, 0)
        except TypeError:
            raise ValueError(
                f"render.{name} must be a number, got {value!r}"
            ) from None
        return value

    def _validate_scalars(self) -> None:
        """Check the scalar sizes, budgets and occupancies."""
        if self._number("v_size") <= 0:
            raise ValueError(f"v_size must be > 0, got {self.v_size}")
        if self._number("tile_budget_gb") <= 0:
            raise ValueError(
                f"tile_budget_gb must be > 0, got {self.tile_budget_gb}"
            )
        if not 0 < self._number("label_occupancy") <= 1:
            raise ValueError(
                "label_occupancy must be in (0, 1], got "
                f"{self.label_occupancy}"
            )
        if self.band_occupancy not in ("full", "core"):
            raise ValueError(
                "band_occupancy must be 'full' or 'core', got "
                f"{self.band_occupancy!r}"
            )
        if self._number("band_core_A") <= 0:
            raise ValueError(
                f"band_core_A must be > 0, got {self.band_core_A}"
            )
        if self._number("band_core_fill_density_g_cm3") <= 0:
            raise ValueError(
                "band_core_fill_density_g_cm3 must be > 0, got "
                f"{self.band_core_fill_density_g_cm3}"
            )

    def _validate_supersample(self) -> None:
        """Check the supersample factor and its taper."""
        if (
            isinstance(self.supersample, bool)
            or not isinstance(self.supersample, int)
            or self.supersample < 1
        ):
            raise ValueError(
                f"supersample must be an int >= 1, got {self.supersample!r}"
            )
        if not 0 < self._number("supersample_taper") <= 1:
            raise ValueError(
                "supersample_taper must be in (0, 1], got "
                f"{self.supersample_taper}"
            )

    def params(self, seed: int, tomo_index: int) -> RenderParams:
        """Map the density subset of this config onto :class:`RenderParams`.

        Args:
            seed (int): Base seed of the texture field.
            tomo_index (int): Tomogram index, mixed into the texture seed.

        Returns:
            RenderParams: The density-rendering parameters.
        """
        return RenderParams(
            v_size=self.v_size,
            density_model=self.density_model,
            resolution_A=self.resolution_A,
            gaussian_sigma_factor=self.gaussian_sigma_factor,
            b_factor_A2=self.b_factor_A2,
            ice_density_g_cm3=self.ice_density_g_cm3,
            ice_texture_amplitude=self.ice_texture_amplitude,
            ice_texture_length_A=self.ice_texture_length_A,
            seed=seed,
            tomo_index=tomo_index,
            band_occupancy=self.band_occupancy,
            band_core_A=self.band_core_A,
            fold_hydrogens=self.fold_hydrogens,
            band_core_fill=self.band_core_fill,
            band_core_fill_density_g_cm3=self.band_core_fill_density_g_cm3,
            supersample=self.supersample,
            supersample_taper=self.supersample_taper,
        )

    def devices(self) -> list[str]:
        """Resolve :attr:`device` into a list of torch device strings.

        ``"auto"`` gives every visible ``cuda:i``, or ``["cpu"]`` when
        torch sees no CUDA device; ``"cuda"`` gives ``["cuda:0"]``;
        ``"cpu"`` gives ``["cpu"]``; any other value is split on commas
        (e.g. ``"cuda:0,cuda:1"``). The pieces are not checked here:
        :meth:`validate` checks their form.

        Returns:
            list[str]: One entry per worker device.
        """
        if self.device == "auto":
            if torch.cuda.is_available():
                return [f"cuda:{i}" for i in range(torch.cuda.device_count())]
            return ["cpu"]
        if self.device == "cuda":
            return ["cuda:0"]
        if self.device == "cpu":
            return ["cpu"]
        return self.device.split(",")
