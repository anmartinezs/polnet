# syntax=docker/dockerfile:1
#
# PolNet image, CPU or GPU. Build from the root of the tree:
#
#   docker build -f docker/Dockerfile --build-arg VARIANT=cpu -t polnet:cpu .
#   docker build -f docker/Dockerfile --build-arg VARIANT=gpu -t polnet:gpu .
#
# (or docker/create_docker.sh cpu|gpu). The two images differ only in the
# Python packages: see the "Python packages" step below.

ARG PYTHON_VERSION=3.12
ARG DEBIAN_RELEASE=bookworm

# --------------------------------------------------------------------------
# Stage 1: IMOD, downloaded from its official site at build time.
#
# The render stage's `rec` output calls IMOD `tilt`, and `ctfphaseflip`
# when RECON_CTF_FLIP is on; nothing else of IMOD is called. The IMOD
# directory is carried whole to the final image (its programs load their
# libraries from IMOD's lib/ and qtlib/), with its COPYRIGHT file and its
# licenses/ directory.
#
# The IMOD site publishes no checksums: IMOD_SHA256 is the SHA-256 of the
# installer as downloaded on 2026-12-07. The site keeps only the latest
# stable 5.x package, so to move to another version change IMOD_VERSION,
# IMOD_PACKAGE and IMOD_SHA256 together.
# --------------------------------------------------------------------------
FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE} AS imod

ARG IMOD_VERSION=5.1.13
ARG IMOD_PACKAGE=RHEL8-64_CUDA12.0
ARG IMOD_SHA256=07c4858993dc5c1d6f5e94688065358684d555048f335899cfebd3c40bca77a1
ARG IMOD_URL=https://bio3d.colorado.edu/imod/AMD64-RHEL5

RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates curl && \
    rm -rf /var/lib/apt/lists/*

# The installer reads its version from its own file name: keep the name.
WORKDIR /tmp/imod
RUN installer="imod_${IMOD_VERSION}_${IMOD_PACKAGE}.sh" && \
    curl -fsSL -o "${installer}" "${IMOD_URL}/${installer}" && \
    echo "${IMOD_SHA256}  ${installer}" | sha256sum -c - && \
    sh "${installer}" -yes -skip -dir /opt && \
    rm -rf /tmp/imod/* && \
    test -x /opt/IMOD/bin/tilt && test -x /opt/IMOD/bin/ctfphaseflip && \
    test "$(cat /opt/IMOD/VERSION)" = "${IMOD_VERSION}"

# --------------------------------------------------------------------------
# Stage 2: the PolNet image.
# --------------------------------------------------------------------------
FROM python:${PYTHON_VERSION}-slim-${DEBIAN_RELEASE}

# cpu: PyTorch's CPU-only wheels, no GPU extra.
# gpu: PyTorch's default (CUDA) wheels and the `gpu` extra (warp-lang).
ARG VARIANT=cpu

# System libraries VTK needs (IMOD's tilt and ctfphaseflip load only the
# libraries IMOD ships and the base system's).
RUN apt-get update && \
    apt-get install -y --no-install-recommends libgl1 libxrender1 && \
    rm -rf /var/lib/apt/lists/*

# IMOD: its wrapper scripts need IMOD_DIR; tilt and ctfphaseflip on PATH.
COPY --from=imod /opt/IMOD /opt/IMOD
ENV IMOD_DIR=/opt/IMOD \
    PATH=/opt/IMOD/bin:${PATH}
# Fail the build if either program misses a shared library.
RUN for prog in tilt ctfphaseflip; do \
        if LD_LIBRARY_PATH=/opt/IMOD/qtlib:/opt/IMOD/lib ldd "/opt/IMOD/bin/realbin/${prog}" \
            | grep "not found"; then \
            echo "FATAL: IMOD ${prog} misses the libraries above" >&2; \
            exit 1; \
        fi; \
    done

# Python packages. The GPU image keeps PyTorch's CUDA wheels because polnet
# runs torch on the GPU: the render stage and the TEM projection
# (render.device = cuda or auto) and the curvatubes membrane generator.
# The CUDA runtime comes inside the PyTorch and Warp wheels; the host
# provides only the NVIDIA driver. A container reaches it with
# `docker run --gpus all` through the NVIDIA Container Toolkit or, when
# Docker is the snap package, with `docker run --runtime=nvidia --gpus all`
# through the snap's own NVIDIA runtime (the toolkit must not be installed
# next to the snap).
#
# Every package version is pinned by docker/constraints-<variant>.txt (the
# `pip freeze` of a built image). PINNED=0 ignores the file and takes the
# newest versions pyproject.toml allows: docker/update_constraints.sh uses
# it to regenerate the file.
ARG PINNED=1
# pip's network settings. pip reads both variables from its environment,
# and a build argument is an environment variable of the RUN steps that
# follow it (not of the image): PIP_DEFAULT_TIMEOUT is the seconds a
# download may stall before pip gives it up (pip's own default is 15) and
# PIP_RETRIES the attempts at a connection (pip's own default is 5). On a
# slow connection raise them with --build-arg.
ARG PIP_DEFAULT_TIMEOUT=120
ARG PIP_RETRIES=10
WORKDIR /opt/polnet-src
COPY docker/constraints-${VARIANT}.txt constraints.txt
COPY pyproject.toml README.md LICENSE NOTICE ./
COPY src/ src/
RUN if [ "${PINNED}" = 0 ]; then : > constraints.txt; fi && \
    case "${VARIANT}" in \
        cpu) pip install --no-cache-dir -c constraints.txt \
                 --index-url https://download.pytorch.org/whl/cpu torch && \
             pip install --no-cache-dir -c constraints.txt . ;; \
        gpu) pip install --no-cache-dir -c constraints.txt ".[gpu]" ;; \
        *)   echo "VARIANT must be cpu or gpu, not '${VARIANT}'" >&2; \
             exit 1 ;; \
    esac && \
    rm -rf /opt/polnet-src/build /opt/polnet-src/src/*.egg-info

# Layout of the container:
#   /work                       working directory; the shipped configs
#                               resolve data/ and results/ against it
#   /work/config, /work/data    shipped example configs and input data
#   /work/results               outputs               (volume)
#   /cache                      template cache and Warp kernel cache (volume)
# The template cache is always <folders.input>/templates/cache; here that
# path is a link into /cache, so one volume keeps both caches.
WORKDIR /work
COPY config/ config/
COPY data/ data/
COPY docker/entrypoint.sh /usr/local/bin/polnet-entrypoint
RUN chmod 755 /usr/local/bin/polnet-entrypoint && \
    useradd --create-home --uid 1000 polnet && \
    mkdir -p results /cache/templates /cache/warp && \
    ln -s /cache/templates data/templates/cache && \
    chmod 1777 results /cache /cache/templates /cache/warp

# HOME is /tmp so that any --user uid:gid has a writable home.
ENV HOME=/tmp \
    WARP_CACHE_PATH=/cache/warp \
    PYTHONUNBUFFERED=1 \
    POLNET_IMAGE_VARIANT=${VARIANT}

VOLUME ["/work/results", "/cache"]
USER polnet

ENTRYPOINT ["polnet-entrypoint"]
CMD ["--help"]
