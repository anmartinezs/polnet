# Docker

Two Docker images package polnet and IMOD into a self-contained
container, so tomograms can be generated without installing either on
the host:

| Image | For | PyTorch | Lipid packing and distance field |
|-------|-----|---------|----------------------------------|
| `polnet:cpu` | any x86-64 host | CPU-only wheels | CPU backend |
| `polnet:gpu` | hosts with an NVIDIA GPU | CUDA wheels | GPU backend (`polnet[gpu]`, Warp), CPU when no CUDA device answers |

The GPU image is needed for whatever runs on the GPU: the lipid packing
and its distance field (Warp), and, through PyTorch, the render stage
and the tilt-series projection (`render.device: cuda` or `auto`) and
the curvatubes membranes, which require a CUDA device. With the CPU
image a config must use `render.device: cpu` (or `--device cpu`) and no
curvatubes membrane.

Both are built from the one `docker/Dockerfile` (build argument
`VARIANT`), on `python:3.12-slim-bookworm`, with IMOD 5.1.13. No
prebuilt image is published: the images are built from the tree.

## Prerequisites

- **Docker** installed and running.
- Internet access during the build: the base image, the Debian and
  Python packages and IMOD are downloaded then (see
  [Third-party software](#third-party-software-the-build-downloads)).
- For `polnet:gpu`, on the host:
  - an NVIDIA GPU and its driver. The CUDA runtime is inside the image
    (in the PyTorch and Warp wheels; the pinned PyTorch wheel is built
    for CUDA 13.0). NVIDIA's
    [CUDA release notes](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html)
    give 580 as the minimum driver on which CUDA 13.x applications
    run.
  - the [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html),
    configured for Docker. Check it with:

    ```console
    docker run --rm --gpus all --entrypoint nvidia-smi polnet:gpu
    ```

    If Docker is the snap package, see
    [Docker installed as a snap](#docker-installed-as-a-snap) instead.

### Docker installed as a snap

On a host where Docker is the Canonical snap package
(`snap list docker`), three things differ:

- **GPU containers need `--runtime=nvidia` together with `--gpus all`.**
  The snap carries its own NVIDIA runtime; `--gpus all` alone fails
  when the container starts. This was checked with snap 29.8.0. The
  check command becomes:

  ```console
  docker run --rm --runtime=nvidia --gpus all --entrypoint nvidia-smi polnet:gpu
  ```

- **Do not install the NVIDIA Container Toolkit next to the snap.**
  Since snap version 29.2.0, the Docker snap fails to start GPU
  containers when the toolkit is installed on the host as a Debian
  package (source: the "NVIDIA Container Toolkit compatibility" section
  of the README of
  [canonical/docker-snap](https://github.com/canonical/docker-snap)).
  The host needs the NVIDIA driver only.
- **Keep the build context and every bind mount under `$HOME`.** The
  snap reads and writes host files only inside the home directory: clone
  the repository there, and give `-v`, `--out_dir`, `--data_dir` and a
  `--cache` directory paths under `$HOME`. Named volumes such as
  `polnet-cache` are not affected.

For the helper scripts, set the runtime once:

```console
export POLNET_DOCKER_RUNTIME=nvidia
./docker/smoke_test.sh gpu
./docker/run_docker.sh --config config/proteoliposome_scene.yaml --out_dir ./results --gpus -- -v
```

or pass `--runtime nvidia` to `run_docker.sh`.

## Building the images

From the project root:

```console
./docker/create_docker.sh cpu     # builds polnet:cpu
./docker/create_docker.sh gpu     # builds polnet:gpu
```

which is the same as:

```console
docker build -f docker/Dockerfile --build-arg VARIANT=cpu -t polnet:cpu .
docker build -f docker/Dockerfile --build-arg VARIANT=gpu -t polnet:gpu .
```

On a 48-thread host, with the steps before the Python packages (IMOD
among them) already in the build cache, the GPU image built in
2 min 56 s and the CPU image in 1 min 9 s; `docker image inspect`
gives 8.35 GB and 3.20 GB (Docker 29.8.0). On a slow connection,
where the pip step can stop with a `ReadTimeoutError`, raise pip's
timeout (120 seconds in the Dockerfile) and its retries (10) with
`./docker/create_docker.sh gpu --build-arg PIP_DEFAULT_TIMEOUT=600 --build-arg PIP_RETRIES=20`.

In an earlier build of the 2.0 code, before the last fixes of the release,
the CPU image ran the fast test set of that code without a GPU (1871 passed,
37 skipped; the release's fast set has 2415 tests) and a scene with its
tilt series and reconstruction. The GPU image was built and its package list checked,
but it was not run on a GPU: the GPU runs in a container, the ones of
[Docker installed as a snap](#docker-installed-as-a-snap) among them,
were made with an image of earlier pins (torch 2.15.0, warp-lang
1.20.0).

### Pinned package versions

The version of every Python package of an image is pinned by
`docker/constraints-cpu.txt` or `docker/constraints-gpu.txt`; the
Dockerfile installs with `pip install -c`. The pins are the
[tested versions](installation.md#tested-versions); the CPU image
takes the CPU-only build of the same PyTorch version. To move to the
newest versions `pyproject.toml` allows, regenerate a file (the script
writes the `pip freeze` of an image built without pins, polnet and pip
left out), rebuild and test:

```console
./docker/update_constraints.sh gpu    # builds unpinned, rewrites the file
./docker/create_docker.sh gpu
./docker/smoke_test.sh gpu
```

The base image tag (`python:3.12-slim-bookworm`) and the Debian
packages are not pinned to a digest or version.

### IMOD version

The IMOD site publishes no checksums and keeps only its latest stable
package. The Dockerfile pins the version and the SHA-256 of the
installer; if the download fails because IMOD has moved to a newer
version, pass the new values:

```console
./docker/create_docker.sh cpu \
    --build-arg IMOD_VERSION=<version> \
    --build-arg IMOD_SHA256=<sha256 of the installer>
```

## Layout of the container

| Path | Content |
|------|---------|
| `/work` | Working directory. Relative paths of a config (`folders.input`, `folders.output`) resolve against it. |
| `/work/config`, `/work/data` | The shipped example configs and input data (templates, registry, `.mbs`, `.pns`, ...). |
| `/work/results` | **Volume.** Outputs: the shipped configs write to `results/<name>`. |
| `/cache` | **Volume.** The template cache (`/cache/templates`) and Warp's compiled-kernel cache (`/cache/warp`, GPU image). |

The entrypoint is the `polnet` CLI: whatever follows the image name is
a `polnet` command line (`simulate`, `render`, `run`, `--help`).

The container runs as the non-root user `polnet` (uid 1000). When host
directories are mounted, run it as your own user with
`--user "$(id -u):$(id -g)"` so that the outputs are yours; the
volumes are writable by any user.

### The template cache

polnet parses each template once and keeps the result in
`<folders.input>/templates/cache/`; its location is not configurable.
In the image that directory is a link to `/cache/templates`. Keep
`/cache` on a named volume or a host directory: without one the cache
is rebuilt in every new container (the first run of a scene is slower,
the results are the same). The cache of the full template set takes
several hundred MB.

If you mount your own data directory over `/work/data`, the cache is
that directory's own `templates/cache/`, as in a normal installation,
and it must be writable.

## Running a container

### With docker run

The shipped minimal example, on the CPU image:

```console
mkdir -p results
docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$(pwd)/results":/work/results \
    -v polnet-cache:/cache \
    polnet:cpu run config/minimal_vesicle.yaml -v
```

The output appears in `results/minimal_vesicle/`. Your own
configuration is mounted into `/work`:

```console
docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$(pwd)/my_scene.yaml":/work/my_scene.yaml:ro \
    -v "$(pwd)/results":/work/results \
    -v polnet-cache:/cache \
    polnet:cpu run my_scene.yaml -v
```

polnet writes to `folders.output` resolved against `/work`, so the
config must keep its output under `results/`; anything written
elsewhere stays inside the container and is lost.

On the GPU image add `--gpus all`:

```console
docker run --rm --gpus all \
    --user "$(id -u):$(id -g)" \
    -v "$(pwd)/results":/work/results \
    -v polnet-cache:/cache \
    polnet:gpu run config/proteoliposome_scene.yaml -v
```

The lipid packing and its distance field use the GPU by default when
one answers (`MB_LIPID_PACKING_BACKEND = auto`); the render device is
`render.device` of the config or `--device cuda`. The first GPU run
compiles Warp's kernels into `/cache/warp`; later runs reuse them.

With the Docker snap, write `--runtime=nvidia --gpus all` instead of
`--gpus all`, and keep the mounted directories under `$HOME` (see
[Docker installed as a snap](#docker-installed-as-a-snap)).

### With the helper script

```console
./docker/run_docker.sh \
    --config config/minimal_vesicle.yaml \
    --out_dir ./results
```

| Flag | Description |
|------|-------------|
| `--config <yaml>` | **Required.** Path to your YAML configuration file. |
| `--out_dir <dir>` | **Required.** Host directory mounted at `/work/results`. |
| `--data_dir <dir>` | Optional. Host input data directory (`.mbs`, `.pns`, `templates/`, ...), mounted over `/work/data`; its `templates/cache/` must be writable. |
| `--cache <volume\|dir>` | Optional. Docker volume name or host directory mounted at `/cache` (default: the volume `polnet-cache`). |
| `--gpus` | Optional. Use `polnet:gpu` with `--gpus all` (default: `polnet:cpu`). |
| `--runtime <name>` | Optional, with `--gpus`. Container runtime, passed to `docker run` as `--runtime=<name>`; the Docker snap needs `--runtime nvidia`. Default: `$POLNET_DOCKER_RUNTIME`, if set. |
| `--cmd <command>` | Optional. `simulate`, `render` or `run` (default: `run`). |
| `-- <args>` | Optional. Everything after `--` is forwarded to the `polnet` command. |

`--out_dir` is a flag of the helper script, not of the `polnet` CLI,
and it does not override `folders.output`: with
`config/minimal_vesicle.yaml`
(`folders.output: "results/minimal_vesicle"`) the command above writes
to `./results/minimal_vesicle/` on the host.

```console
# Debug output + custom seed + 5 tomograms
./docker/run_docker.sh --config config/minimal_vesicle.yaml --out_dir ./results -- -vv -s 12345 -n 5

# GPU image
./docker/run_docker.sh --config config/proteoliposome_scene.yaml --out_dir ./results --gpus -- -v
```

## Smoke test

`docker/smoke_test.sh cpu` (or `gpu`) checks an image: `polnet --help`,
then `simulate` and `render` of `docker/smoke_scene.yaml` (a small
vesicle with one membrane protein and one cytosolic protein, a tilt
series and its IMOD reconstruction), with the outputs and the caches
in `results/docker_smoke_<variant>/`. The GPU variant first checks
that PyTorch and Warp see a CUDA device. It takes about a minute on
the CPU image.

Two environment variables change what the helper scripts run:
`POLNET_DOCKER_RUNTIME` adds `--runtime=<name>` to the GPU runs (set it
to `nvidia` with the Docker snap), and `POLNET_IMAGE` names the image
to use instead of `polnet:<variant>`.

## Notes

- **IMOD** is in the image for the render stage's `rec` output: `tilt`,
  and `ctfphaseflip` when `RECON_CTF_FLIP` is on. The IMOD programs in
  the image are the Linux command-line ones; nothing graphical is set
  up.
- **Provenance.** The image holds no git history, so the `git_sha`
  recorded in the output metadata is `"unknown"`.
- **Platforms.** The images are Linux x86-64 and run through
  [Docker Desktop](https://www.docker.com/products/docker-desktop/) on
  macOS and on Windows (WSL 2). The helper scripts need a Bash shell
  (WSL 2 or Git Bash on Windows); the `docker build` and `docker run`
  commands above work from any shell.

## Third-party software the build downloads

The Dockerfile downloads the following at build time, each from its
own distributor; this repository does not contain or redistribute
them. An image you build contains them, under their own licences.

| Component | Source | Licence, as stated by the component |
|-----------|--------|-------------------------------------|
| Base image `python:3.12-slim-bookworm` (Debian 12, CPython 3.12) | Docker Hub official image | Debian packages under their own licences (`/usr/share/doc/*/copyright` in the image); CPython under the PSF License |
| Debian packages `libgl1`, `libxrender1` and their dependencies | Debian 12 archive | per package, `/usr/share/doc/<package>/copyright` |
| IMOD 5.1.13 (`imod_5.1.13_RHEL8-64_CUDA12.0.sh`) | https://bio3d.colorado.edu/imod/ | GPL version 2.0, the C/C++ libraries under the LGPL, with the exceptions listed in its `COPYRIGHT` file (`/opt/IMOD/COPYRIGHT`, `/opt/IMOD/licenses/` in the image) |
| Python packages (polnet's dependencies), at the versions of `docker/constraints-<variant>.txt` | PyPI; in the CPU image, PyTorch and its dependencies from https://download.pytorch.org/whl/cpu | per package, in its metadata (`pip show <package>`) |
| PyTorch CUDA wheel and the CUDA runtime libraries it depends on (`nvidia-*` Python packages), GPU image only | PyPI | PyTorch: BSD-3-Clause and others (its metadata); `nvidia-*`: NVIDIA proprietary licence, as their metadata state |
| `warp-lang`, GPU image only | PyPI | Apache-2.0 |

The PolNet project does not publish images. An image you build
includes IMOD (GPL version 2) and, in the GPU image, the NVIDIA CUDA
wheels (the `nvidia-*` packages) under NVIDIA's own licence. **If you
redistribute an image you have built, you must follow those
licences**, and those of the other components in the table.
