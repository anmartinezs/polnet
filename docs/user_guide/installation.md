# Installation

## Requirements

- **Python ≥ 3.10**; see [Tested versions](#tested-versions).
- **Operating system:** tested on Ubuntu 24.04.5 LTS (x86-64), on two
  machines. A workstation with one RTX 5090 ran the tests and the GPU
  runs of the release code. A server with two RTX 4090 ran CPU tests
  and built the Docker images; its GPUs ran earlier code only (test
  runs of 2026-11-23, and the comparison between GPU models in the
  [changelog](../../CHANGELOG.md), made with torch 2.15 and warp-lang
  1.20), not the final code. The [Docker images](docker.md) are based on
  `python:3.12-slim-bookworm` (Debian 12). A native install on macOS or
  Windows has not been tested.
- **IMOD**'s `tilt` command must be on `$PATH`,
  but only when the render stage's `rec` output is requested;
  `ctfphaseflip` as well when `RECON_CTF_FLIP` is on.
  The pipeline calls no other IMOD program.
  Installation guide: https://bio3d.colorado.edu/imod/doc/guide.html
- **Git** for cloning the repository.
- **Disk:** about 7 GB for the Python environment,
  plus about 3 GB of pip cache during the install;
  see [System requirements](#system-requirements).
- **An NVIDIA GPU** is optional and recommended:
  install the [`gpu` extra](#the-gpu-extra) to use it for the lipid
  packing. For a machine without one, see [Without a GPU](#without-a-gpu).

## Tested versions

PolNet 2.0 is tested with these versions:

| Component | Tested version |
|-----------|----------------|
| Python | 3.10, 3.11 and 3.12 |
| torch | 2.14.0 (CUDA 13.0 build) |
| warp-lang (`gpu` extra) | 1.18.0 |
| numpy | 2.5.3 |
| scipy | 1.18.1 |
| vtk | 9.7.0 |
| mrcfile | 1.5.4 |
| pandas | 2.3.3 |
| scikit-image | 0.26.0 |
| nibabel | 5.4.2 |
| pyarrow | 25.0.1 |
| gemmi | 0.7.5 |
| PyYAML | 6.0.3 |
| IMOD | 4.11.25 and 5.1.13 |
| Python 3.10, fast test set | 2001 passed, 2 skipped on the code of the release candidate of 10 December 2026, before the last fixes of the release, with numpy 2.2.6 (torch 2.14.1, warp-lang 1.19.0) |
| Python 3.11, fast test set | 2001 passed, 2 skipped on the code of the release candidate of 10 December 2026, before the last fixes of the release, with numpy 2.4.6 (torch 2.15.0, warp-lang 1.20.0) |

- The package versions are those of one environment on Python 3.12,
  in which the whole test suite passes.
- On Python 3.10 and 3.11 the fast test set was run with the versions
  `pip install` took there on 2026-12-10, on an RTX 5090: the last two
  rows give its result and those versions, which are not the ones above.
  That run was made on the code of the release candidate of 10 December
  2026, when the fast set held 2003 tests. The fixes made after it were
  tested on Python 3.12 only; their code was checked to parse as
  Python 3.10.
- `pip install .` takes the newest versions that `pyproject.toml`
  allows, which may be newer than the ones above.
- The [Docker images](docker.md#pinned-package-versions) pin the
  package versions above.

## Using conda (recommended)

```console
git clone https://github.com/anmartinezs/polnet.git
cd polnet

conda create -n polnet python=3.12 pip
conda activate polnet

pip install ".[gpu]"    # with an NVIDIA GPU
# pip install .         # without one
```

> **Note:** PyTorch and nibabel (required by the curvatubes membrane
> generator) are core dependencies and installed automatically.
> If you have a CUDA-capable GPU,
> make sure the PyTorch version matches your CUDA driver.
> See [pytorch.org/get-started](https://pytorch.org/get-started/locally/)
> for details.

## Using venv

```console
git clone https://github.com/anmartinezs/polnet.git
cd polnet

python3 -m venv .venv
source .venv/bin/activate    # Linux / macOS
# .venv\Scripts\activate     # Windows

pip install ".[gpu]"    # with an NVIDIA GPU
# pip install .         # without one
```

Developer installs (editable mode, extras) are described in
[development.md](development.md).

## Installing the tested versions

`pip install` takes the newest versions that `pyproject.toml` allows.
To install exactly the [tested versions](#tested-versions),
on Python 3.12, give pip the constraints file that pins the packages
of the [Docker images](docker.md#pinned-package-versions):

```console
pip install ".[gpu]" -c docker/constraints-gpu.txt
```

The pins are those of a Python 3.12 environment,
the one the conda command above makes.
On Python 3.10 and 3.11 pip found other releases
(numpy 2.2.6 and 2.4.6; see [Tested versions](#tested-versions)),
and the pins may not install there.

Without a GPU, install the CPU build of the same PyTorch version first:

```console
pip install -c docker/constraints-cpu.txt --index-url https://download.pytorch.org/whl/cpu torch
pip install . -c docker/constraints-cpu.txt
```

## The `gpu` extra

On a machine with an NVIDIA GPU, install PolNet with the `gpu` extra,
`pip install ".[gpu]"`, as in the two forms above.
The extra adds [Warp](https://github.com/NVIDIA/warp) (`warp-lang`),
the GPU backend of the lipid packing and of its distance field.
The render uses the GPU through PyTorch and does not need the extra.
Warp asks research users to cite it:
see [Credits](credits.md#nvidia-warp).

With plain `pip install .` on the same machine,
the lipid packing runs on the CPU:
the example `config/all_features.yaml` takes about 32 min instead of
about 7, and membranes over 100 000 lipids are left unpacked,
so the scene differs from the one the GPU gives.
At the default console level only the warnings of the unpacked
membranes say so; `polnet.log` names the cause and the fix
(`warp-lang is not installed ...; pip install polnet[gpu]`).

To add the extra to an environment that already holds PolNet,
run `pip install ".[gpu]"` in it again (57 s on the host below).

## Without a GPU

`pip install .` is enough, and every stage runs. What changes:

- **The lipid packing and its distance field run on the CPU.**
  A membrane with more lipids than `MB_LIPID_PACKING_MAX_LIPIDS`
  (100 000 by default on the CPU) stays unpacked, with a warning:
  its lipids are left as placed, so the scene differs from the one
  a GPU gives. The key belongs to the membrane's `.mbs` file,
  and `0` lifts the cap; see
  [Lipid backend selection](development.md#lipid-backend-selection).
- **The render's `auto` device is the CPU.**
  Nothing on the console says so; the render record
  (`*_render_<v>A.json`) names the device under `devices`.
- **Curvatubes membranes are not available:** they need a CUDA GPU,
  and the generator refuses to run without one.
  The example `config/all_features.yaml` has none.

The example `config/all_features.yaml` takes 33 min 48 s without a GPU
(24 threads): 31 min 36 s for the sample and 2 min 5 s for the render.
With an RTX 5090 and the `gpu` extra it takes about 7 min.
Its three membranes hold 104 222, 119 913 and 407 373 lipids, so all
three stay unpacked; they take 4.5, 5.3 and 18.3 min.

**A smaller environment.** By default pip installs the CUDA build of
PyTorch and its NVIDIA libraries, which a machine without a GPU does
not use. Install the CPU build of PyTorch first, as the CPU
[Docker image](docker.md) does:

```console
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install .
```

The environment then takes 2.1 GB instead of 6.5 GB,
and the pip cache 0.5 GB instead of 3.1 GB (same host).

## System requirements

The example of the quick start, `config/all_features.yaml`
(300 x 300 x 250 voxels at 10 A; density and label volumes),
measured on a host with 24 threads and one RTX 5090:

| | NVIDIA GPU, `gpu` extra | NVIDIA GPU, no `gpu` extra | No GPU |
|---|---|---|---|
| Install time | 3 min 4 s, plus 57 s for the extra | 3 min 4 s | 1 min 28 s, with the pip cache already filled |
| Environment on disk | 6.9 GB | 6.5 GB | 6.5 GB |
| Run time, sample and render | about 7 min | 32 min 28 s | 33 min 48 s |
| Peak RAM | 4-5 GiB | 5.7 GiB | 5.7 GiB |
| Peak GPU memory used by PolNet | about 4 GiB | 3.6 GiB | none |
| Disk written by the run | about 450 MB | about 450 MB | about 450 MB |
| Membranes packed | all three | none | none |

- The first column is rounded from two runs on this host:
  6 min 41 s and 6 min 54 s, 4.1 and 4.5 GiB of RAM,
  3.7 and 3.6 GiB of GPU memory, 442 and 463 MB written.
  The other two columns are one run each.
- The install without the extra leaves 3.1 GB in the pip cache.
- "No GPU" is the same host with the GPU hidden from the run
  (`CUDA_VISIBLE_DEVICES=""`).
- The GPU memory is the growth of the memory in use on the device
  during the run, read every 5 s.
- The first run also fills the template cache
  (`data/templates/cache/`, 19 MB), from the files of the repository:
  nothing is downloaded.
- A render of this scene with the `density`, `mics` and `rec` outputs
  (on the GPU, with IMOD) takes 16 s and peaks at 2.9 GiB of RAM.

**A larger scene.** On the same host, with the `gpu` extra,
a crowded scene of 1024 x 1024 x 250 nm at 10 A
(one Curvatubes membrane, microtubules, actin and about 75 000 proteins)
takes about 2 h 10 min to simulate,
with a peak of about 23 GiB of RAM and about 18 GiB of GPU memory in
use on the device, about 16 GiB of it by PolNet.
Its render at 5 A, with all five outputs, takes about 44 min,
with a peak of about 37 GiB of RAM and about 8 GiB of GPU memory,
and writes about 32 GB.

## Verifying the installation

After installation, the `polnet` command should be available:

```console
polnet --version
```

To see whether a run uses the GPU for the lipid packing, run it with
`-v` or read `polnet.log` in the output folder. Each membrane has a line
`Lipid packing: MB_LIPID_PACKING_BACKEND = auto resolves to the GPU backend.`,
or one that names the CPU backend and the reason.
