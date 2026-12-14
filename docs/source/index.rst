.. Polnet documentation master file, created by
   sphinx-quickstart on Wed Feb 25 16:22:30 2026.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

PolNet documentation
====================

**PolNet** is a Python package for generating synthetic datasets of the
cellular context for Cryo-Electron Tomography (Cryo-ET).

The simulation pipeline is split into two main stages:

1. **Sample simulation** (``polnet simulate``) — places membranes,
   filaments, cytosolic proteins, and membrane-bound proteins in a
   volume of interest (VOI) and writes a motif table of what was
   placed, independent of any voxel size.
2. **Rendering** (``polnet render``) — projects that motif table into
   density, label and instance volumes at a chosen voxel size, then
   optionally simulates the acquisition (tilt series with CTF,
   dose-dependent damage, Beer-Lambert attenuation, electron
   counting, misalignment) and, with IMOD, reconstructs the
   tomogram. IMOD is needed only for the ``rec`` output.

``polnet run`` chains the two stages. All simulation parameters are
controlled through a single YAML configuration file.

Quick start
-----------

PolNet needs Python >= 3.10; 3.12 is the reference environment, in
which the whole test suite passes. IMOD is needed only for the
``rec`` output. In a new Python environment:

.. code-block:: console

   git clone https://github.com/anmartinezs/polnet.git
   cd polnet
   pip install ".[gpu]"    # with an NVIDIA GPU; without one: pip install .
   polnet run config/all_features.yaml -v

See the `user guides <https://github.com/anmartinezs/polnet/tree/main/docs/user_guide>`_
for full installation and usage instructions.

User guide
----------

The user guide is written in Markdown and read on GitHub:

* `Installation <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/installation.md>`__: requirements,
  tested versions, conda and venv installs, the ``gpu`` extra, a machine
  without a GPU, system requirements.
* `Usage <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/usage.md>`__: the ``simulate``, ``render``
  and ``run`` subcommands and their flags, and the example
  configurations.
* `Configuration <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/configuration.md>`__: the YAML
  sections and the keys of the model files.
* `Configuration keys <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/config_keys.md>`__: every
  key of the YAML sections and the model files, with whether it is
  required and its default, generated from the code; also as
  `docs/default_settings.pdf <https://github.com/anmartinezs/polnet/blob/main/docs/default_settings.pdf>`__.
* `Templates <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/templates.md>`__: the template
  registry, local frames and cache.
* `Molecules table <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/molecules_table.md>`__: the PDB
  models behind the shipped templates.
* `Output <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/output.md>`__: the output files and their
  formats, and reproducibility.
* `Docker <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/docker.md>`__: building and running the
  container images.
* `Development <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/development.md>`__: environment,
  tests, code layout, contributing.
* `Third-party code <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/third_party.md>`__: vendored
  packages and the external program IMOD.
* `Known issues <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/known_issues.md>`__: what does not
  work as one would expect in this release, and what to do.
* `Credits and how to cite <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/credits.md>`__: the
  works PolNet builds on, and the reference each one asks for.
* `Changelog <https://github.com/anmartinezs/polnet/blob/main/CHANGELOG.md>`__: what changed in 2.0.0, and what a
  1.x user must change.
* `LICENSE <https://github.com/anmartinezs/polnet/blob/main/LICENSE>`__ (Apache 2.0) and `NOTICE <https://github.com/anmartinezs/polnet/blob/main/NOTICE>`__: the
  licence, and the third-party code and data with their licences.

Citing PolNet
-------------

If you use PolNet, please cite the original article:

Martinez-Sanchez A., Lamm L., Jasnin M. & Phelippeau H. (2024)
"Simulating the cellular context in synthetic datasets for
cryo-electron tomography" *IEEE Transactions on Medical Imaging*
43(11), 3742-3754. https://doi.org/10.1109/TMI.2024.3398401

Cite the other works when you use what they describe.
Curvatubes membranes, the ``rec`` output and the shipped data have
their own credits: see
`Credits and how to cite <https://github.com/anmartinezs/polnet/blob/main/docs/user_guide/credits.md>`__
and `NOTICE <https://github.com/anmartinezs/polnet/blob/main/NOTICE>`__.

API Reference
-------------

.. toctree::
   :maxdepth: 2

   api


Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
