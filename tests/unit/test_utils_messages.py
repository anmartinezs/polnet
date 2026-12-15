"""Unit tests for the messages of three exceptions of ``polnet.utils``."""

import pytest
import vtk

from polnet.utils import lio, utils


def test_save_vtp_names_the_file(tmp_path):
    """A folder that does not exist gives an ``OSError`` with the path."""
    fname = tmp_path / "no_such_folder" / "poly.vtp"
    with pytest.raises(OSError, match="cannot write the file .*poly.vtp"):
        lio.save_vtp(vtk.vtkPolyData(), fname)


def test_save_vti_names_the_file(tmp_path):
    """A folder that does not exist gives an ``OSError`` with the path."""
    fname = tmp_path / "no_such_folder" / "image.vti"
    with pytest.raises(OSError, match="cannot write the file .*image.vti"):
        lio.save_vti(vtk.vtkImageData(), fname)


def test_gen_bounded_exp_names_the_bounds(monkeypatch):
    """Bounds no draw can meet give a ``RuntimeError`` that names them."""
    monkeypatch.setattr(utils, "MAX_TRIES_EXP", 5)
    with pytest.raises(RuntimeError, match=r"\[-2.0, -1.0\] after 5 draws"):
        utils.gen_bounded_exp(1.0, -2.0, -1.0)
