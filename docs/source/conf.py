# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import shutil
from importlib import metadata
from pathlib import Path

# -- Project information -----------------------------------------------------

project = 'PolNet'
copyright = '2023-2026, Antonio Martinez-Sanchez'
author = (
    'Antonio Martinez-Sanchez, Juan Diego Gallego Nicolás, '
    'Francisco Aguilar-Martinez'
)
release = metadata.version('polnet')

# -- General configuration ---------------------------------------------------

extensions = [
    'sphinx.ext.autodoc',           # Pulls in documentation from docstrings
    'sphinx.ext.autosummary',       # Writes one page per module at build time
    'sphinx.ext.napoleon',          # Parses Google-style docstrings
    'sphinx.ext.viewcode',          # Adds links to highlighted source code
    'sphinx.ext.mathjax',           # Renders LaTeX math in docstrings
    'sphinx_rtd_theme',             # (Optional) Uses the ReadTheDocs theme
]

templates_path = ['_templates']
exclude_patterns = []

# Render Google-style "Attributes:" sections as :ivar:/:vartype: fields
# inside the class docstring rather than separate ".. attribute::"
# blocks. Documenting the filaments dataclasses (MTLatticeParams,
# MTBend, MTSamplingSpec) surfaced a Napoleon/autodoc
# interaction where each field got a "duplicate object description"
# warning: Napoleon's default ".. attribute::" rendering and autodoc's
# own dataclass-field introspection both register the same object.
napoleon_use_ivar = True

# The types shown are the ``(type)`` of the docstrings alone: annotations
# are not rendered, neither in signatures nor in the body.
autodoc_typehints = "none"

# The API reference is generated: api.rst names the package and
# autosummary walks it, writing one page per module under api/ with
# _templates/autosummary/module.rst. A new module needs no .rst.
autosummary_generate = True

# Start every build from an empty api/: autosummary overwrites the pages
# it writes but leaves behind the page of a module that is gone, and that
# page then fails to import.
shutil.rmtree(Path(__file__).parent / 'api', ignore_errors=True)

# Warp is an optional dependency (the gpu extra). Mocked, the build does
# not need it, and a kernel (a function under ``@wp.kernel``) is
# documented as the function it is written as.
autodoc_mock_imports = ['warp']

# python -m polnet's launcher runs the CLI on import, so autosummary must
# not import it while it walks the package; it gets no page (api.rst
# says what it does).
autosummary_mock_imports = autodoc_mock_imports + ['polnet.__main__']

html_theme = 'sphinx_rtd_theme'
