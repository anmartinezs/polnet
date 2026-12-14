"""MRC, VTK and tab-separated table I/O helpers.

Reads and writes MRC volumes (:func:`load_mrc`, :func:`write_mrc`,
:func:`read_mrc_v_size`), VTK poly and image data (:func:`save_vtp`,
:func:`load_poly`, :func:`save_vti`) and tab-separated tables
(:func:`load_csv_into_tomo_tables`, :func:`write_table`).
"""

import csv
from typing import TYPE_CHECKING, Any

import mrcfile
import numpy as np
import pandas as pd
import vtk

if TYPE_CHECKING:  # annotations only
    import os


def load_mrc(
    fname: "str | os.PathLike", mmap: bool = False, no_saxes: bool = True
) -> np.ndarray:
    """Load an MRC tomogram file into a numpy array.

    Args:
        fname (str | os.PathLike): Path to the input MRC file.
        mmap (bool): If True, the file is opened with
            ``mrcfile.mmap`` instead of ``mrcfile.open`` (default
            False). The data are copied to memory either way.
        no_saxes (bool): If True (default), swaps axes 0 and 2,
            so the array is indexed ``(x, y, z)`` instead of
            mrcfile's ``(z, y, x)``.

    Returns:
        np.ndarray: An in-memory copy of the tomogram data (of
        class ``np.memmap`` when mmap is True).

    Raises:
        FileNotFoundError: If the file does not exist.
        AttributeError: If mrcfile cannot read the data of the file,
            as for a file that is not MRC: opened in permissive mode,
            it leaves its ``data`` as None.
    """
    if mmap:
        with mrcfile.mmap(str(fname), permissive=True, mode="r") as mrc:
            data = mrc.data.copy()
    else:
        with mrcfile.open(str(fname), permissive=True, mode="r") as mrc:
            data = mrc.data.copy()
    if no_saxes:
        return np.swapaxes(data, 0, 2)
    return data


def write_mrc(
    tomo: np.ndarray,
    fname: "str | os.PathLike",
    v_size: float = 1,
    dtype: np.dtype | type | str | None = None,
    no_saxes: bool = True,
) -> None:
    """Save a 3-D array as an MRC file.

    Args:
        tomo (np.ndarray): The 3-D tomogram to save; not modified.
        fname (str | os.PathLike): Output file path; a file already there
            is overwritten.
        v_size (float): Isotropic voxel size in A (default 1).
        dtype (np.dtype | str | None): Data type to cast to before
            saving, as NumPy takes it (a scalar class such as
            ``np.float32`` too); None (default) preserves the input dtype.
        no_saxes (bool): If True (default), swaps axes 0 and 2
            before writing, so an ``(x, y, z)`` array is stored in
            mrcfile's ``(z, y, x)`` order.

    Raises:
        ValueError: If the data type written (``dtype``, or that of
            ``tomo`` when it is None) has no MRC mode in mrcfile:
            float64, int32, int64 and bool are among those.
        FileNotFoundError: If the folder of ``fname`` does not exist.
    """
    with mrcfile.new(str(fname), overwrite=True) as mrc:
        if dtype is None:
            if no_saxes:
                mrc.set_data(np.swapaxes(tomo, 0, 2))
            else:
                mrc.set_data(tomo)
        else:
            if no_saxes:
                mrc.set_data(np.swapaxes(tomo, 0, 2).astype(dtype))
            else:
                mrc.set_data(tomo.astype(dtype))
        mrc.voxel_size.flags.writeable = True
        mrc.voxel_size = (v_size, v_size, v_size)
        mrc.set_volume()


def read_mrc_v_size(
    fname: "str | os.PathLike",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read the voxel size from the header of an MRC file.

    Args:
        fname (str | os.PathLike): Path to the MRC file.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Voxel size in A as
        ``(x, y, z)``, each a 0-d float32 array, as mrcfile gives them.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If mrcfile does not take the file for a valid MRC
            one; it is opened in strict mode here, not in the
            permissive mode of :func:`load_mrc`.
    """
    with mrcfile.mmap(str(fname)) as mrc:
        return (mrc.voxel_size["x"], mrc.voxel_size["y"], mrc.voxel_size["z"])


def save_vtp(poly: vtk.vtkPolyData, fname: "str | os.PathLike") -> None:
    """Store a vtkPolyData object to a .vtp file.

    Args:
        poly (vtk.vtkPolyData): The polygon dataset to store.
        fname (str | os.PathLike): Output file path.

    Raises:
        OSError: If the VTK writer reports a failure, as it does when
            the folder of ``fname`` does not exist.
    """

    writer = vtk.vtkXMLPolyDataWriter()
    writer.SetFileName(str(fname))
    writer.SetInputData(poly)
    if writer.Write() != 1:
        raise OSError(f"the VTK writer cannot write the file {fname}")


def save_vti(image: vtk.vtkImageData, fname: "str | os.PathLike") -> None:
    """Store a vtkImageData object to a .vti file.

    Args:
        image (vtk.vtkImageData): The image dataset to store.
        fname (str | os.PathLike): Output file path.

    Raises:
        OSError: If the VTK writer reports a failure, as it does when
            the folder of ``fname`` does not exist.
    """

    writer = vtk.vtkXMLImageDataWriter()
    writer.SetFileName(str(fname))
    writer.SetInputData(image)
    if writer.Write() != 1:
        raise OSError(f"the VTK writer cannot write the file {fname}")


def load_poly(fname: "str | os.PathLike") -> vtk.vtkPolyData:
    """Load a vtkPolyData object from a .vtp file.

    Args:
        fname (str | os.PathLike): Path to the input .vtp file.

    Returns:
        vtk.vtkPolyData: The loaded polygon dataset. A file that is
        missing or cannot be parsed gives an empty one (no points, no
        cells): VTK reports the error on its own output and nothing is
        raised here.
    """

    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(fname))
    reader.Update()

    return reader.GetOutput()


def load_csv_into_tomo_tables(
    in_csv_file: "str | os.PathLike",
) -> dict[str, dict[str, list[Any]]]:
    """Load a per-particle CSV file and organise rows by tomogram.

    Args:
        in_csv_file (str | os.PathLike): Path to the tab-separated CSV. Its
            first line is read as a header and discarded: the columns
            are named by position, Density Micrographs, PolyData,
            Tomo3D, Type, Label, Code, Polymer, X, Y, Z, Q1, Q2, Q3, Q4.

    Returns:
        dict[str, dict[str, list[Any]]]: Nested dictionary keyed by
        Tomo3D path. Each value is a dict mapping the 14 column names to lists
        of the values of that tomogram's rows, in file order. Empty for
        a file with no rows.

    Raises:
        FileNotFoundError: If the file does not exist.
    """
    tables_df = pd.read_csv(
        in_csv_file,
        delimiter="\t",
        names=[
            "Density Micrographs",
            "PolyData",
            "Tomo3D",
            "Type",
            "Label",
            "Code",
            "Polymer",
            "X",
            "Y",
            "Z",
            "Q1",
            "Q2",
            "Q3",
            "Q4",
        ],
        header=0,
    )
    den_tomos = set(tables_df["Tomo3D"].tolist())
    tables_dic = dict.fromkeys(den_tomos)
    for key in tables_dic:
        tables_dic[key] = dict.fromkeys(tables_df.columns.tolist())
        for kkey in tables_dic[key]:
            tables_dic[key][kkey] = []
    for row in tables_df.iterrows():
        key = row[1]["Tomo3D"]
        for item, value in row[1].items():
            tables_dic[key][item].append(value)
    return tables_dic


def write_table(
    table: dict[str, list[Any]], out_file: "str | os.PathLike"
) -> None:
    """Write a column-oriented table dictionary to a TSV file.

    A header line with the column names is followed by one line per
    row. The number of rows is the length of the first column: longer
    columns are cut to it.

    Args:
        table (dict[str, list[Any]]): Mapping from column names to
            lists of row values.
        out_file (str | os.PathLike): Output file path; a file already
            there is overwritten.

    Raises:
        IndexError: If table has no columns, or a column is shorter
            than the first one. The file is created before either is
            found out.
    """
    with open(out_file, "w", newline="", encoding="utf-8") as csv_file:
        fieldnames = list(table.keys())
        writer = csv.DictWriter(
            csv_file, fieldnames=fieldnames, delimiter="\t"
        )
        writer.writeheader()
        for row in range(len(table[fieldnames[0]])):
            dic_row = dict.fromkeys(fieldnames)
            for key in fieldnames:
                dic_row[key] = table[key][row]
            writer.writerow(dic_row)
