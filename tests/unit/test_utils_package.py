"""Unit tests for the names of the package :mod:`polnet.utils`."""

import ast
import subprocess
import sys
from pathlib import Path

import polnet.utils
from polnet.utils import utils

SUBMODULES = ("affine", "lio", "poly", "utils")


def _run(code):
    """Run ``code`` in a fresh interpreter and return the process."""
    return subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )


def test_import_polnet_reaches_a_function_and_a_submodule():
    """``import polnet`` alone gives ``polnet.utils`` both kinds of name."""
    result = _run(
        "import polnet\n"
        "assert polnet.utils.__name__ == 'polnet.utils'\n"
        "assert callable(polnet.utils.lin_map)\n"
        "assert callable(polnet.utils.lio.load_mrc)\n"
    )
    assert result.returncode == 0, result.stderr


def test_import_as_of_a_submodule():
    """``import polnet.utils.lio as lio`` binds the module ``lio``."""
    result = _run(
        "import polnet.utils.lio as lio\n"
        "assert lio.__name__ == 'polnet.utils.lio'\n"
    )
    assert result.returncode == 0, result.stderr


def test_package_names_are_the_objects_of_utils():
    """Each function or constant of the package is the one of ``utils``."""
    for name in polnet.utils.__all__:
        if name in SUBMODULES:
            continue
        assert getattr(polnet.utils, name) is getattr(utils, name)


def test_every_public_name_of_utils_is_a_package_name():
    """The package lists each public def and constant of ``utils.py``."""
    tree = ast.parse(Path(utils.__file__).read_text(encoding="utf-8"))
    defined = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            defined.add(node.name)
        elif isinstance(node, ast.Assign):
            defined.update(
                target.id
                for target in node.targets
                if isinstance(target, ast.Name)
            )
    public = {name for name in defined if not name.startswith("_")}
    assert public
    assert public.isdisjoint(SUBMODULES)
    assert public | set(SUBMODULES) == set(polnet.utils.__all__)
