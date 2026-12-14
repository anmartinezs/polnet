"""Every ``polnet`` module imports on its own, with no import cycle.

Each module must import cleanly in a fresh interpreter, on its own,
with no other ``polnet`` module already in ``sys.modules`` to
resolve the order for it.
"""

import subprocess
import sys

import pytest

MODULES = [
    "polnet.render",
    "polnet.templates",
    "polnet.templates.cache",
    "polnet.render.density",
    "polnet.sample.membranes.lipids",
    "polnet.sample.membranes.field",
    "polnet.sample.membranes.protein_frame",
    "polnet.sample.membranes.displacement",
    "polnet.sample.pms.pm_field",
]


@pytest.mark.parametrize("module", MODULES)
def test_imports_cleanly(module):
    """``python -c "import <module>"`` succeeds in a fresh interpreter."""
    result = subprocess.run(
        [sys.executable, "-c", f"import {module}"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, f"import {module} failed:\n{result.stderr}"
