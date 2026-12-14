"""TEM acquisition sub-package.

Simulates the acquisition of a tilt series from a rendered volume and,
on request, its IMOD reconstruction: the volume and the validated
``.tem`` parameters go in; the micrographs and the reconstruction come
out.

Re-exports :class:`~polnet.tem.tem_file.TEMFile` (``.tem``
configuration file loader),
:func:`~polnet.tem.tem_file.validate_tem_params` (``.tem`` schema
validator), :class:`~polnet.tem.acquire.TemResult` (acquisition run
summary) and :func:`~polnet.tem.acquire.simulate` (the acquisition
orchestrator) for use by the top-level PolNet render stage. The
sub-modules (``acquire``, ``ctf``, ``detector``, ``physics``,
``project``, ``recon``, ``tem_file``) remain importable individually.
"""

from .acquire import TemResult, simulate
from .tem_file import TEMFile, validate_tem_params

__all__ = ["TEMFile", "validate_tem_params", "TemResult", "simulate"]
