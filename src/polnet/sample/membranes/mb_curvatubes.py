"""Phase-field membrane generator on the vendored curvatubes library.

Defines :class:`CurvatubesGen`, registered as ``"curvatubes"`` in
:class:`~polnet.sample.membranes.mb_factory.MbFactory`: one GPU gradient
descent of a phase field on a curvature functional (``external.cvtub``)
gives a membrane that fills the whole volume, its mid-surface the zero
level set. The functional is set by polynomial coefficients or by
Helfrich parameters (``_helfrich_to_polynomial``).
:func:`solve_shape_for` and :func:`upscale_phase_field` solve a
tomogram-scale volume on a smaller grid and interpolate it up (``CT_UPSCALE``).

References:
    Song, A. (2021). "Generation of Tubular and Membranous Shape
    Textures with Curvature Functionals." Journal of Mathematical
    Imaging and Vision, 64(1), 17--40.
    https://doi.org/10.1007/s10851-021-01049-9

    Source: https://github.com/annasongmaths/curvatubes
    License: MIT -- Copyright (c) 2021 Anna SONG
"""

import contextlib
import gc
import io
import math
import os
import random
import shutil
import tempfile
import threading
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import vtk
from scipy.ndimage import (
    binary_dilation,
    distance_transform_edt,
)

from .mb import (
    Mb,
    MbError,
    MbGen,
    MbSetResult,
    MbUnavailableError,
)
from .mb_factory import MbFactory
from ...logging_conf import _LOGGER as logger
from ...utils.affine import poly_scale
from ...utils.poly import add_sfield_to_poly
from ...utils.utils import (
    iso_surface,
    poly_threshold,
)

if TYPE_CHECKING:  # annotations only
    from typing import Self
    from collections.abc import Iterator


def _helfrich_to_polynomial(
    kappa_b: float,
    kappa_G: float,
    H0: float,
) -> tuple[float, float, float, float, float, float]:
    """Convert Helfrich parameters to polynomial coefficients.

    The Helfrich functional is:

    .. math::

        F_H = \\int \\{ \\kappa_b / 2 \\cdot (H - H_0)^2
              + \\kappa_G \\cdot K \\} \\, dA

    where :math:`H = (\\kappa_1 + \\kappa_2) / 2` (mean curvature)
    and :math:`K = \\kappa_1 \\kappa_2` (Gaussian curvature).

    In the curvatubes convention the sum curvature
    :math:`H_{cv} = \\kappa_1 + \\kappa_2 = 2H` is used, giving
    the mapping:

    .. math::

        a_{2,0} = a_{0,2} = \\kappa_b / 8 \\\\
        a_{1,1} = \\kappa_b / 4 + \\kappa_G \\\\
        b_{1,0} = b_{0,1} = -\\kappa_b \\cdot H_0 / 2 \\\\
        c = \\kappa_b \\cdot H_0^2 / 2

    Args:
        kappa_b (float): Bending rigidity.
        kappa_G (float): Gaussian curvature modulus.
        H0 (float): Spontaneous curvature (standard convention).

    Returns:
        tuple[float, float, float, float, float, float]: Tuple
        ``(a20, a11, a02, b10, b01, c)``.
    """
    a20 = kappa_b / 8.0
    a02 = kappa_b / 8.0
    a11 = kappa_b / 4.0 + kappa_G
    b10 = -kappa_b * H0 / 2.0
    b01 = b10
    c = kappa_b * H0**2 / 2.0
    return a20, a11, a02, b10, b01, c


@contextlib.contextmanager
def _suppress_curvatubes_output() -> "Iterator[str]":
    """Suppress all display, print, and file output from curvatubes.

    Creates a temporary directory for snapshot files and patches
    ``matplotlib.pyplot.show`` to a no-op.

    Yields:
        str: Path to a temporary snapshot directory (trailing separator).
    """
    import matplotlib.pyplot as plt

    orig_show = plt.show
    plt.show = lambda *_a, **_kw: None

    tmpdir = Path(tempfile.mkdtemp(prefix="polnet_cvtub_"))
    (tmpdir / "Curves").mkdir(parents=True, exist_ok=True)

    with contextlib.redirect_stdout(io.StringIO()):
        try:
            yield str(tmpdir) + os.sep
        finally:
            plt.show = orig_show
            plt.close("all")
            shutil.rmtree(tmpdir, ignore_errors=True)


def upscale_phase_field(
    u: np.ndarray, factor: float, target_shape: tuple[int, int, int]
) -> np.ndarray:
    """Upsample a phase field by one **isotropic** factor and crop it.

    The shape route of a tomogram-scale membrane: the curvatubes solver
    holds ~294 B per node of device memory (a 450^3 grid fills a 32 GB
    card), so the phase field of a larger VOI is solved on a grid
    ``factor`` times smaller on every axis and interpolated up. The
    interpolation is trilinear with the pixel-centre mapping
    (``align_corners=False``): output node ``i`` sits at
    ``(i + 1/2) / factor - 1/2`` of the input, the same factor on every
    axis, so the texture is stretched, not sheared. Measured on the 300^3
    texture, the zero level set shows no kink at the coarse cells' faces
    beyond the solver's own. The upsampled field has ``floor(n * factor)``
    nodes per axis and is cut to ``target_shape`` about its centre. Runs on
    CUDA when torch has it, else on the CPU.

    Args:
        u (np.ndarray): The solved phase field, 3-D, of any float dtype.
        factor (float): The isotropic factor, ``>= 1``.
        target_shape (tuple[int, int, int]): Shape of the output, in the
            axis order of ``u``.

    Returns:
        np.ndarray: The field of shape ``target_shape``, contiguous float32.

    Raises:
        ValueError: If ``factor < 1`` or the upsampled field is smaller than
            ``target_shape`` on some axis.
        RuntimeError: If torch returns another size than
            ``floor(n * factor)``, a guard on its arithmetic.
    """
    import torch

    factor = float(factor)
    if not factor >= 1.0:
        raise ValueError(f"the upscaling factor must be >= 1, got {factor}")
    target = tuple(int(n) for n in target_shape)
    # torch's own output size from the factor: floor(n * factor) in double, no
    # epsilon
    size = tuple(int(math.floor(n * factor)) for n in u.shape)
    if any(s < t for s, t in zip(size, target)):
        raise ValueError(
            f"upsampling {u.shape} by {factor} gives {size}, smaller than the "
            f"target {target}"
        )
    device = "cuda" if torch.cuda.is_available() else "cpu"
    with torch.no_grad():
        source = torch.from_numpy(np.ascontiguousarray(u, dtype=np.float32))[
            None, None
        ].to(device)
        # the scale factor itself, not a size: with a size torch maps by
        # in / out per axis, which rounds the factor differently on every axis
        # (anisotropic); with the factor the mapping is
        # (i + 1/2) / factor - 1/2
        full = torch.nn.functional.interpolate(
            source,
            scale_factor=factor,
            mode="trilinear",
            align_corners=False,
            recompute_scale_factor=False,
        )[0, 0]
        if tuple(full.shape) != size:
            raise RuntimeError(
                f"unexpected upsampled shape {tuple(full.shape)}, "
                f"expected {size}"
            )
        start = [(s - t) // 2 for s, t in zip(size, target)]
        crop = full[
            start[0] : start[0] + target[0],
            start[1] : start[1] + target[1],
            start[2] : start[2] + target[2],
        ]
        out = crop.cpu().numpy().astype(np.float32)
    del source, full, crop
    if device == "cuda":
        torch.cuda.empty_cache()
    return np.ascontiguousarray(out)


def solve_shape_for(
    target_shape: tuple[int, int, int], factor: float
) -> tuple[int, int, int]:
    """Return the phase field's solve grid for :func:`upscale_phase_field`.

    Per axis the first **even** ``n``, from ``max(2, ceil(target / factor))``
    up, with ``floor(n * factor) >= target``, the upsampled size torch
    computes from the factor: a factor given in decimals (``3.3333333333``
    for 10 / 3) never comes out one node short. The solver's spectral grids
    want even sizes.

    Args:
        target_shape (tuple[int, int, int]): Shape of the upscaled field.
        factor (float): The isotropic factor of
            :func:`upscale_phase_field`. Not checked here
            (:class:`CurvatubesGen` takes ``CT_UPSCALE >= 1``).

    Returns:
        tuple[int, int, int]: The solve grid, one even size per axis.
    """
    factor = float(factor)
    shape = []
    for target in target_shape:
        n = max(2, int(math.ceil(int(target) / factor)))
        while n % 2 or int(math.floor(n * factor)) < int(target):
            n += 1
        shape.append(n)
    return tuple(shape)


try:
    from external.cvtub import generator as _cvtub_gen
    from external.cvtub import utils as _cvtub_utils
except ImportError as exc:
    raise ImportError(
        "The vendored curvatubes library was not found at "
        "'external.cvtub'. Ensure the 'src/external/cvtub/' "
        "package exists and that 'src/' is on the Python path."
    ) from exc


@MbFactory.register("curvatubes")
class CurvatubesGen(MbGen):
    """Phase-field membrane generator using curvatubes.

    Generates a membrane that fills the entire tomogram volume via
    gradient descent on a curvature functional. The zero level set
    of the optimised phase field defines the membrane midplane.

    The curvature functional is:

    .. math::

        F(S) = \\int \\{ a_{2,0} \\kappa_1^2 + a_{1,1} \\kappa_1 \\kappa_2
               + a_{0,2} \\kappa_2^2 + b_{1,0} \\kappa_1
               + b_{0,1} \\kappa_2 + c \\} \\, dH^2

    Its coefficients come from one of two parameterisations
    (``CT_PARAMETERIZATION``, :meth:`from_params`):

    - **polynomial**: ``a20, a11, a02, b10, b01, c`` given directly.
    - **helfrich**: bending rigidity (``kappa_b``), Gaussian curvature
      modulus (``kappa_G``) and spontaneous curvature (``H0``),
      converted by ``_helfrich_to_polynomial``.

    Unlike the other generators, this one overrides
    :meth:`generate_set` because the curvatubes optimisation is a
    single expensive GPU pass that produces the complete membrane
    rather than individual localisable units.

    Args:
        thick_rg (tuple[float, float]): Bilayer thickness ``(min, max)`` in A.
        occ_rg (tuple[float, float]): ``(min, max)`` target occupancy
            fraction. Part of the :class:`~polnet.sample.membranes.mb.MbGen`
            interface and validated by it, but not read: this
            :meth:`generate_set` runs no occupancy loop.
        over_tol (float): Overlap tolerance fraction; not read.
        eps (float): Phase-field diffuse interface width (epsilon).
        delta_x (float): Mathematical length per pixel.
        xi (float): Regularisation parameter (typically ``1e-6``).
        M0 (float): Target average mass level (``-1`` to ``1``). With
            ``flow_type = "averm0"`` the solver is given no target (the
            mass is that of the initial condition) and the draw depends on
            ``M0`` only through the default of ``init_prop``.
        flow_type (str): Gradient flow: one of ``"L2"``, ``"averm0"``
            and ``"cons"``.
        mode (str): Boundary conditions: ``"periodic"``
            or ``"replicate"``.
        optim_method (str): Optimiser, ``"adam"`` or ``"bfgs"``.
        maxeval (int): Maximum number of evaluations.
        lr (float): Learning rate.
        sigma_blur (float | None): Sigma, in pixels, of the Gaussian blur
            of the phase field; ``None`` for no blur. With a blur and
            ``upscale = 1`` every axis of the VOI must be even.
        a20 (float): Coefficient ``a_{2,0}`` of the functional.
        a11 (float): Coefficient ``a_{1,1}``.
        a02 (float): Coefficient ``a_{0,2}``.
        b10 (float): Coefficient ``b_{1,0}``.
        b01 (float): Coefficient ``b_{0,1}``.
        c (float): The constant ``c``.
        betas (tuple[float, float]): Adam betas.
        eps_adam (float): Adam epsilon.
        weight_decay (float): Adam weight decay.
        amsgrad (bool): Adam AMSGrad flag.
        bfgs_max_iter (int): L-BFGS max iterations per step.
        history_size (int): L-BFGS history size.
        line_search_fn (str | None): L-BFGS line search function.
        display_it_nb (int): Internal tracking interval, in evaluations.
        fill_curve_nb (int): Evaluations between two samples of the
            energy curve.
        inform_every (int): Evaluations between two progress lines in the
            polnet log; ``0`` logs none.
        init_prop (float | None): Fraction of ``+1`` pixels in the random
            initial condition of the ``L2`` and ``averm0`` flows; ``None``
            takes ``(1 + M0) / 2``, whose mean is ``M0``. Not read by the
            ``cons`` flow.
        upscale (float): ``CT_UPSCALE``: solve the phase field on a grid
            this many times smaller on every axis and interpolate it up to
            the VOI isotropically (:func:`upscale_phase_field`); ``1.0``
            solves on the VOI grid itself.

    Raises:
        ValueError: If ``upscale`` is below 1, or as
            :class:`~polnet.sample.membranes.mb.MbGen` raises for
            ``thick_rg`` and ``occ_rg``.

    References:
        Song, A. (2021). JMIV, 64(1), 17--40.
        MIT License -- Copyright (c) 2021 Anna SONG.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(
        self,
        thick_rg: tuple[float, float],
        occ_rg: tuple[float, float],
        over_tol: float,
        *,
        # curvatubes phase-field
        eps: float,
        delta_x: float,
        xi: float,
        M0: float,
        flow_type: str,
        mode: str,
        # optimiser
        optim_method: str,
        maxeval: int,
        lr: float,
        sigma_blur: float | None,
        # polynomial coefficients
        a20: float,
        a11: float,
        a02: float,
        b10: float,
        b01: float,
        c: float,
        # adam-specific
        betas: tuple[float, float] = (0.9, 0.999),
        eps_adam: float = 1e-8,
        weight_decay: float = 0.0,
        amsgrad: bool = False,
        # bfgs-specific
        bfgs_max_iter: int = 20,
        history_size: int = 100,
        line_search_fn: str | None = "strong_wolfe",
        # tracking
        display_it_nb: int = 500,
        fill_curve_nb: int = 10,
        inform_every: int = 500,
        # initialisation
        init_prop: float | None = None,
        # the shape route of a tomogram-scale VOI
        upscale: float = 1.0,
    ) -> None:
        super().__init__(
            thick_rg=thick_rg,
            occ_rg=occ_rg,
            over_tol=over_tol,
        )
        self._eps = eps
        self._delta_x = delta_x
        self._xi = xi
        self._M0 = M0
        self._flow_type = flow_type
        self._mode = mode
        self._optim_method = optim_method
        self._maxeval = maxeval
        self._lr = lr
        self._sigma_blur = sigma_blur
        self._a20 = a20
        self._a11 = a11
        self._a02 = a02
        self._b10 = b10
        self._b01 = b01
        self._c = c
        self._betas = betas
        self._eps_adam = eps_adam
        self._weight_decay = weight_decay
        self._amsgrad = amsgrad
        self._bfgs_max_iter = bfgs_max_iter
        self._history_size = history_size
        self._line_search_fn = line_search_fn
        self._display_it_nb = display_it_nb
        self._fill_curve_nb = fill_curve_nb
        self._inform_every = inform_every
        self._init_prop = (
            init_prop if init_prop is not None else (1.0 + M0) / 2.0
        )
        self._upscale = float(upscale)
        if not self._upscale >= 1.0:
            raise ValueError(f"CT_UPSCALE must be >= 1, got {upscale}")

    @classmethod
    def from_params(cls, params: dict) -> "Self":
        """Build a generator from the keys of an ``.mbs`` file.

        ``CT_PARAMETERIZATION`` says where the coefficients come from:
        ``"polynomial"`` (the default) reads ``CT_A20``, ``CT_A11``,
        ``CT_A02``, ``CT_B10``, ``CT_B01`` and ``CT_C``; ``"helfrich"``
        derives them from ``CT_KAPPA_B``, which it requires, ``CT_KAPPA_G``
        and ``CT_H0``. Every other constructor argument has its key, with a
        default: ``MB_THICK_RG``, ``MB_OCC_RG`` and ``MB_OVER_TOL``, and
        ``CT_`` followed by the argument's name in capitals.

        Args:
            params (dict): The keys and values of an ``.mbs`` file.

        Returns:
            CurvatubesGen: The generator.

        Raises:
            ValueError: If ``CT_PARAMETERIZATION`` is neither value, if
                ``CT_UPSCALE`` is below 1, or if the ``MB_THICK_RG`` or the
                ``MB_OCC_RG`` range is not valid.
            KeyError: If the parameterisation is ``"helfrich"`` and
                ``CT_KAPPA_B`` is missing.
        """
        parameterization = params.get("CT_PARAMETERIZATION", "polynomial")
        if parameterization == "helfrich":
            kappa_b = params["CT_KAPPA_B"]
            kappa_G = params.get("CT_KAPPA_G", 0.0)
            H0 = params.get("CT_H0", 0.0)
            a20, a11, a02, b10, b01, c_val = _helfrich_to_polynomial(
                kappa_b, kappa_G, H0
            )
        elif parameterization == "polynomial":
            a20 = params.get("CT_A20", 1.0)
            a11 = params.get("CT_A11", 0.0)
            a02 = params.get("CT_A02", 1.0)
            b10 = params.get("CT_B10", 0.0)
            b01 = params.get("CT_B01", 0.0)
            c_val = params.get("CT_C", 0.0)
        else:
            raise ValueError(
                f"Unknown CT_PARAMETERIZATION: {parameterization!r}. "
                "Must be 'polynomial' or 'helfrich'."
            )

        M0 = params.get("CT_M0", -0.5)

        return cls(
            thick_rg=params.get("MB_THICK_RG", (25.0, 35.0)),
            occ_rg=params.get("MB_OCC_RG", (0.001, 0.003)),
            over_tol=params.get("MB_OVER_TOL", 0.0),
            eps=params.get("CT_EPS", 0.15),
            delta_x=params.get("CT_DELTA_X", 0.03),
            xi=params.get("CT_XI", 1e-6),
            M0=M0,
            flow_type=params.get("CT_FLOW_TYPE", "averm0"),
            mode=params.get("CT_MODE", "periodic"),
            optim_method=params.get("CT_OPTIM_METHOD", "adam"),
            maxeval=params.get("CT_MAXEVAL", 5000),
            lr=params.get("CT_LR", 0.05),
            sigma_blur=params.get("CT_SIGMA_BLUR", 1.0),
            a20=a20,
            a11=a11,
            a02=a02,
            b10=b10,
            b01=b01,
            c=c_val,
            betas=params.get("CT_BETAS", (0.9, 0.999)),
            eps_adam=params.get("CT_EPS_ADAM", 1e-8),
            weight_decay=params.get("CT_WEIGHT_DECAY", 0.0),
            amsgrad=params.get("CT_AMSGRAD", False),
            bfgs_max_iter=params.get("CT_BFGS_MAX_ITER", 20),
            history_size=params.get("CT_HISTORY_SIZE", 100),
            line_search_fn=params.get("CT_LINE_SEARCH_FN", "strong_wolfe"),
            display_it_nb=params.get("CT_DISPLAY_IT_NB", 500),
            fill_curve_nb=params.get("CT_FILL_CURVE_NB", 10),
            inform_every=params.get("CT_INFORM_EVERY", 500),
            init_prop=params.get("CT_INIT_PROP", None),
            upscale=params.get("CT_UPSCALE", 1.0),
        )

    def _build_optim_props(self) -> dict:
        """Build the optimiser-properties dict expected by curvatubes."""
        props: dict = {
            "maxeval": self._maxeval,
            "sigma_blur": self._sigma_blur,
            "display_it_nb": self._display_it_nb,
            "fill_curve_nb": self._fill_curve_nb,
            "lr": self._lr,
        }
        if self._optim_method == "adam":
            props.update(
                {
                    "betas": self._betas,
                    "eps_adam": self._eps_adam,
                    "weight_decay": self._weight_decay,
                    "amsgrad": self._amsgrad,
                }
            )
        elif self._optim_method == "bfgs":
            props.update(
                {
                    "bfgs_max_iter": self._bfgs_max_iter,
                    "history_size": self._history_size,
                    "line_search_fn": self._line_search_fn,
                }
            )
        return props

    def _run_curvatubes(self, voi_shape: tuple[int, int, int]) -> np.ndarray:
        """Run the curvatubes phase-field optimisation.

        Args:
            voi_shape (tuple[int, int, int]): Shape of the grid to solve on, in
                voxels.

        Returns:
            np.ndarray: The optimised phase field ``u``, float32.

        Raises:
            MbUnavailableError: If CUDA is unavailable.
            MbError: If the optimisation diverges (NaN values).
        """
        import torch

        if not torch.cuda.is_available():
            raise MbUnavailableError(
                "curvatubes membranes need a CUDA GPU and torch sees "
                "none (torch.cuda.is_available() is False); run on a "
                "machine with a CUDA GPU, or choose another membrane "
                "type (MB_TYPE in the .mbs file)"
            )

        params = (
            self._eps,
            self._a20,
            self._a11,
            self._a02,
            self._b10,
            self._b01,
            self._c,
        )
        optim_props = self._build_optim_props()

        # Random initialisation
        if self._flow_type == "cons":
            K = 40.0  # upstream Exp 4 default
            Z, X, Y = voi_shape
            # np.random.rand uses polnet's globally-seeded RNG
            # (np.random.seed in pipeline.py); np.random.default_rng()
            # would not see that seed.
            A0_np = (
                K
                * self._delta_x
                * np.random.rand(3, Z, X, Y).astype(np.float32)
            )
            v0 = torch.from_numpy(A0_np).type(_cvtub_utils.dtype)
        else:
            v0 = _cvtub_utils.random_init(voi_shape, prop=self._init_prop)

        # For 'averm0' the mass is set by the initial condition;
        # curvatubes requires M0=None in that case.
        M0_val = None if self._flow_type == "averm0" else self._M0

        logger.info(
            "Running curvatubes optimisation "
            "(%s, %s, %s) on %s grid with maxeval=%d ...",
            self._optim_method,
            self._flow_type,
            self._mode,
            voi_shape,
            self._maxeval,
        )

        # Progress
        stop_event = threading.Event()
        inform_every = self._inform_every
        maxeval = self._maxeval

        def _monitor() -> None:
            """Periodically log curvatubes progress."""
            last_reported = -1
            while not stop_event.is_set():
                n = getattr(_cvtub_gen, "n_evals", None)
                if n is not None and inform_every > 0:
                    step = (n // inform_every) * inform_every
                    if step > last_reported and n > 0:
                        last_reported = step
                        E_vals = getattr(_cvtub_gen, "E_curve", [])
                        E_str = (
                            f", E={E_vals[-1]:.4e}" if len(E_vals) > 0 else ""
                        )
                        logger.info(
                            "  curvatubes progress: eval %d / %d%s",
                            n,
                            maxeval,
                            E_str,
                        )
                stop_event.wait(2.0)  # poll every 2 s

        monitor = threading.Thread(target=_monitor, daemon=True)
        monitor.start()

        try:
            with _suppress_curvatubes_output() as snapshot_folder:
                # the vendored generator has no public entry point
                # pylint: disable-next=protected-access
                u = _cvtub_gen._generate_shape(
                    v0=v0,
                    params=params,
                    delta_x=self._delta_x,
                    xi=self._xi,
                    optim_method=self._optim_method,
                    optim_props=optim_props,
                    flow_type=self._flow_type,
                    mode=self._mode,
                    M0=M0_val,
                    snapshot_folder=snapshot_folder,
                    exp_title="polnet_",
                    cond_take_snapshot=None,
                    display_all=False,
                    return_var=False,
                    return_energy=False,
                    check_viable=False,
                )
        finally:
            stop_event.set()
            monitor.join(timeout=5.0)

        u_np = u.detach().cpu().numpy().astype(np.float32)

        # Free GPU memory — both the returned tensor and any
        # module-level globals that curvatubes may have leaked.
        del u, v0

        # Null out curvatubes module-level globals that may still
        # hold GPU tensor references (beside the VRAM cleanup of
        # ``external/cvtub/generator.py``).
        for _attr in ("u", "uu", "params2", "M02"):
            if hasattr(_cvtub_gen, _attr):
                setattr(_cvtub_gen, _attr, None)

        gc.collect()
        torch.cuda.empty_cache()

        if np.any(np.isnan(u_np)):
            raise MbError(
                "Curvatubes optimisation diverged (NaN values). "
                "Try reducing the learning rate or adjusting "
                "the regularisation parameter (xi)."
            )

        logger.info("Curvatubes optimisation complete.")
        return u_np

    def _draw_phase_field(
        self, voi_shape: tuple[int, int, int], v_size: float
    ) -> tuple[float, float, np.ndarray, tuple[int, ...]]:
        """Make the draw shared by :meth:`_build` and :meth:`_build_shape`.

        One ``random.uniform`` for the thickness, then the optimisation,
        whose initial condition is drawn from ``np.random`` for the
        ``cons`` flow and from ``torch.rand`` for the other flows (the
        pipeline seeds ``random``, ``np.random`` and ``torch``). Returns
        ``(thick, t_v, u_np, solve_shape)``: the thickness in A, the
        half-thickness in voxels (raised to 1.5 when below), the
        optimised phase field on the VOI grid and the grid it was solved on.

        With ``CT_SIGMA_BLUR`` set and ``CT_UPSCALE = 1`` the solver needs
        an even number of voxels on every axis: its blur filter has
        ``2 * (n // 2)`` taps for an axis of ``n`` voxels. An odd axis is
        refused here, before any random number is drawn and before the
        CUDA check. Without the blur (``CT_SIGMA_BLUR = None``) an odd
        grid is solved as it is, and with ``CT_UPSCALE > 1`` the grid the
        solver gets is even (:func:`solve_shape_for`).

        Raises:
            ValueError: If an axis of ``voi_shape`` is odd while the blur
                is on and ``CT_UPSCALE`` is 1. Not an ``MbError``: another
                draw would fail in the same way.
            MbUnavailableError: If CUDA is unavailable.
            MbError: If the optimisation diverged.
        """
        if (
            self._sigma_blur is not None
            and not self._upscale > 1.0
            and any(int(n) % 2 for n in voi_shape)
        ):
            raise ValueError(
                "curvatubes membranes need an even number of voxels on "
                "every axis of sample.voi_shape while CT_SIGMA_BLUR is set "
                f"(its default is 1.0), got {[int(n) for n in voi_shape]}. "
                "Make every axis even; an odd one runs only with "
                "CT_SIGMA_BLUR = None or CT_UPSCALE > 1."
            )

        thick = random.uniform(self._thick_rg[0], self._thick_rg[1])

        # Convert physical parameters to voxel units
        t_v = 0.5 * thick / v_size  # half-thickness in voxels

        if t_v < 1.5:
            logger.warning(
                "Bilayer half-thickness t_v=%.2f vx is below "
                "1.5 vx (thick=%.1f A, v_size=%.1f A). "
                "Clamping to 1.5 vx for a valid bilayer mask band.",
                t_v,
                thick,
                v_size,
            )
            t_v = 1.5

        if self._upscale > 1.0:
            # the shape route of a VOI the solver cannot hold: solve smaller,
            # interpolate up isotropically
            solve_shape = solve_shape_for(voi_shape, self._upscale)
            logger.info(
                "Curvatubes: solving on %s and upscaling by %.4g to %s.",
                solve_shape,
                self._upscale,
                tuple(voi_shape),
            )
            u_np = upscale_phase_field(
                self._run_curvatubes(solve_shape), self._upscale, voi_shape
            )
        else:
            solve_shape = tuple(voi_shape)
            u_np = self._run_curvatubes(voi_shape)
        return thick, t_v, u_np, solve_shape

    def _geometry(self, solve_shape: tuple[int, ...]) -> dict:
        """Return the provenance block of a draw (:attr:`Mb.geometry`)."""
        return {
            "type": "curvatubes",
            "inside": "u > 0",
            "M0": float(self._M0),
            "eps": float(self._eps),
            "delta_x": float(self._delta_x),
            "flow_type": self._flow_type,
            "mode": self._mode,
            "optim_method": self._optim_method,
            "maxeval": int(self._maxeval),
            "upscale": float(self._upscale),
            "solve_shape": [int(n) for n in solve_shape],
            "coefficients": {
                "a20": float(self._a20),
                "a11": float(self._a11),
                "a02": float(self._a02),
                "b10": float(self._b10),
                "b01": float(self._b01),
                "c": float(self._c),
            },
        }

    def _build_shape(
        self, voi_shape: tuple[int, int, int], v_size: float
    ) -> Mb:
        """Make the shape-only draw: the phase field as :attr:`Mb.shape`.

        It is the lipid adapter's draw, with no mask and no surface.

        The same random numbers as :meth:`_build` (one ``random.uniform``
        and the optimisation) and the same failures, checked on the range
        of the phase field instead of on the mask and the surface the
        adapter discards.

        Raises:
            ValueError: If an axis of ``voi_shape`` is odd while the blur
                is on and ``CT_UPSCALE`` is 1 (:meth:`_draw_phase_field`).
            MbUnavailableError: If CUDA is unavailable.
            MbError: If the optimisation failed or the zero level set is empty.
        """
        thick, _t_v, u_np, solve_shape = self._draw_phase_field(
            voi_shape, v_size
        )
        # ``_build`` raises when the 1-voxel shell is empty (``u > 0``
        # everywhere or nowhere), when the thickness band is empty (never
        # once the shell is not: the shell is within ``t_v >= 1.5`` voxels
        # of itself) or when the marching cubes at ``u = 0`` yields no
        # point (every cell has all its nodes ``>= 0`` or all ``< 0``).
        # Their union is ``max(u) <= 0 or min(u) >= 0``, checked here from
        # the two reductions instead of the dilation, the distance
        # transform and the marching cubes.
        u_min, u_max = float(u_np.min()), float(u_np.max())
        if u_max <= 0.0 or u_min >= 0.0:
            raise MbError(
                "Curvatubes produced no interface region (the zero level "
                f"set is empty: the phase field lies in [{u_min:.3g}, "
                f"{u_max:.3g}])."
            )
        return Mb(
            voi_shape=voi_shape,
            v_size=v_size,
            thick=thick,
            mask=None,
            surf=None,
            shape=-u_np,
            geometry=self._geometry(solve_shape),
        )

    def _build(self, voi_shape: tuple[int, int, int], v_size: float) -> Mb:
        """Generate a phase-field membrane filling the entire volume.

        The mid-plane is the ``u = 0`` level set of the optimised phase
        field. The mask is the band within half the bilayer thickness of
        the 1-voxel shell at that level set, and the surface the
        iso-surface of the smooth field there. This follows the algorithm
        described in Seghiri, Gallego Nicolás et al. (2026),
        bioRxiv 2026.01.15.699326.

        Args:
            voi_shape (tuple[int, int, int]): Volume shape in voxels.
            v_size (float): Voxel size in A.

        Returns:
            Mb: Constructed membrane.

        Raises:
            ValueError: If an axis of ``voi_shape`` is odd while the blur
                is on and ``CT_UPSCALE`` is 1 (:meth:`_draw_phase_field`).
            MbUnavailableError: If CUDA is unavailable.
            MbError: If the optimisation fails or no valid surface
                is produced.
        """
        thick, t_v, u_np, solve_shape = self._draw_phase_field(
            voi_shape, v_size
        )

        # ---- 1-voxel boundary shell at the zero level set ----
        # binary_dilation with the default structuring element
        # (6-connectivity / face-neighbours) produces the thinnest
        # possible shell on the u < 0 side of the boundary.
        ct_bin = u_np > 0
        ct_shell = binary_dilation(ct_bin).astype(np.float32) - ct_bin.astype(
            np.float32
        )

        if ct_shell.sum() == 0:
            raise MbError(
                "Curvatubes produced no interface region "
                "(phase field is entirely in a single bulk "
                "phase; the zero level set is empty)."
            )

        # ---- distance transform from the shell ----
        ct_dist = distance_transform_edt(1.0 - ct_shell)

        # ---- mask (band of half-thickness t_v around shell) ----
        mask = ct_dist < t_v

        if mask.sum() == 0:
            raise MbError(
                "Membrane mask is empty after applying the "
                f"thickness band (thick={thick:.1f} A, "
                f"t_v={t_v:.2f} vx). The bilayer thickness "
                "may be too small for the voxel size."
            )

        # ---- surface (zero level set on the smooth field) ----
        # The iso-surface comes from the smooth phase field (not from
        # the blocky distance transform), for a sub-voxel triangulation.
        try:
            surf = iso_surface(u_np, 0.0)
        except Exception as exc:
            raise MbError(
                "Failed to extract iso-surface from the phase " f"field: {exc}"
            ) from exc

        if surf.GetNumberOfPoints() == 0:
            raise MbError("Iso-surface extraction yielded no points.")

        add_sfield_to_poly(
            surf,
            mask,
            "mb_mask",
            dtype="int",
            interp="NN",
            mode="points",
        )
        surf = poly_threshold(surf, "mb_mask", mode="points", low_th=0.5)

        # Shape field: the negated phase field, so that the
        # ``u > 0`` phase (``ct_bin``, the lumen for CT_M0 < 0) is
        # ``shape < 0`` = inside, and the mid-plane ``u = 0`` is
        # ``shape = 0``. The phase field is transported, not discarded.
        shape = -u_np

        return Mb(
            voi_shape=voi_shape,
            v_size=v_size,
            thick=thick,
            mask=mask,
            surf=surf,
            shape=shape,
            geometry=self._geometry(solve_shape),
        )

    def generate_set(
        self,
        *,
        voi: np.ndarray,
        v_size: float,
        bg_voi: np.ndarray | None = None,
        max_mbtries: int = 10,
        grow: int = 0,
    ) -> MbSetResult:
        """Build the single full-volume curvatubes membrane.

        Overrides :meth:`~polnet.sample.membranes.mb.MbGen.generate_set`: one
        optimisation gives the membrane of the whole VOI, so there is no
        occupancy loop, no retry and no overlap check. A failed draw
        (:class:`~polnet.sample.membranes.mb.MbError`) is logged as an
        error, and a membrane that ``bg_voi`` leaves without volume as a
        warning; both give an empty result.

        Args:
            voi (np.ndarray): ``(X, Y, Z)`` bool VOI; copied, not modified.
            v_size (float): Voxel size in A.
            bg_voi (np.ndarray | None): ``(X, Y, Z)`` bool domain the
                membrane is clipped to
                (:meth:`~polnet.sample.membranes.mb.Mb.masking`), or ``None``
                for no clipping.
            max_mbtries (int): Not read: there is one draw and no retry.
            grow (int): Dilation iterations of the membrane when it is
                carved out of the VOI.

        Returns:
            MbSetResult: With the membrane, ``num_mbs = 1``, the VOI left,
            the mask, the surface scaled to A, the mask voxels over those of
            the **input** VOI as occupancy, and the shape field. Empty
            (the VOI as given, no mask, ``num_mbs = 0``) when the draw
            failed or nothing was left of it.

        Raises:
            MbUnavailableError: If CUDA is unavailable; it is not a failed
                draw, so it is not turned into an empty result.
            TypeError: If ``bg_voi`` is given and is not a boolean ndarray,
                once the membrane is drawn.
            ValueError: If an axis of the VOI is odd while the blur is on
                and ``CT_UPSCALE`` is 1; or if ``bg_voi`` is given without
                the VOI's shape, once the membrane is drawn.
        """
        shape = voi.shape

        try:
            mb = self._build(shape, v_size)
        except MbError as exc:
            logger.error("Curvatubes membrane generation failed: %s", exc)
            return MbSetResult(
                voi=voi.copy(),
                mask=np.zeros(shape, dtype=bool),
                vtp=vtk.vtkPolyData(),
                num_mbs=0,
                mb_occupancy=0.0,
            )

        if bg_voi is not None:
            mb.masking(bg_voi)

        if mb.vol <= 0:
            logger.warning(
                "Curvatubes membrane has zero volume after masking."
            )
            return MbSetResult(
                voi=voi.copy(),
                mask=np.zeros(shape, dtype=bool),
                vtp=vtk.vtkPolyData(),
                num_mbs=0,
                mb_occupancy=0.0,
            )

        mask_acc = np.zeros(shape, dtype=bool)
        voi_out = voi.copy()

        mb.insert_svol(mask_acc, mode="mask", merge="max")
        mb.insert_svol(voi_out, mode="voi", merge="min", grow=grow)

        surfs = poly_scale(mb.vtp, v_size)

        voi_sum = voi.sum()
        occ = mask_acc.sum() / voi_sum if voi_sum > 0 else 0.0

        logger.info(
            "Curvatubes membrane inserted (occupancy %.4f %%).",
            100.0 * occ,
        )

        return MbSetResult(
            voi=voi_out,
            mask=mask_acc,
            vtp=surfs,
            num_mbs=1,
            mb_occupancy=occ,
            shapes=(mb.shape,),
        )
