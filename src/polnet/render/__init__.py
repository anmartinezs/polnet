"""Density renderer: posed atoms -> a tiled, tomogram-sized volume.

Reads a table of posed templates (:class:`Instances`) and renders
them into a real-space density grid at any voxel size
(:func:`render_tile`). :func:`render_tomogram`
is the package's top-level entry point: it reads one tomogram's
sidecar and motif table, tiles the render box, and writes the
density/labels/instances volumes plus the render record. The TEM
stage that turns the rendered density into micrographs and a
reconstruction is :mod:`polnet.render.tem_stage`.
"""

from .config import RenderConfig
from .density import Instances, RenderedTile, RenderParams, render_tile
from .engine import check_render_requirements, render_tomogram

__all__ = [
    "RenderConfig",
    "RenderParams",
    "Instances",
    "RenderedTile",
    "render_tile",
    "render_tomogram",
    "check_render_requirements",
]
