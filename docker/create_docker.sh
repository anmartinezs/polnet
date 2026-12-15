#!/usr/bin/env bash
set -euo pipefail

# Build a PolNet Docker image: polnet:cpu or polnet:gpu.
# IMOD is downloaded from its official site during the build.
#
# Usage: docker/create_docker.sh [cpu|gpu] [extra docker build args]
# Run from the project root.

variant="${1:-cpu}"
case "$variant" in
    cpu|gpu) shift || true ;;
    *) echo "Usage: $0 [cpu|gpu] [extra docker build args]" >&2; exit 1 ;;
esac

echo "Building polnet:${variant} ..."
docker build -f docker/Dockerfile \
    --build-arg VARIANT="$variant" \
    -t "polnet:${variant}" "$@" .
echo "Done. Run with: ./docker/run_docker.sh --config <yaml> --out_dir <dir>" \
    "$([[ "$variant" == gpu ]] && echo "--gpus")"
