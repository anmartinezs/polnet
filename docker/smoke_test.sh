#!/usr/bin/env bash
set -euo pipefail

# Smoke test of a PolNet image: `polnet --help`, then `simulate` and
# `render` (with the IMOD reconstruction) of docker/smoke_scene.yaml, with
# the outputs and the caches on host directories.
#
# Usage: docker/smoke_test.sh [cpu|gpu] [work_dir]
#   work_dir (default: ./results/docker_smoke_<variant>) receives
#   results/ and cache/.
# Run from the project root, after docker/create_docker.sh <variant>.
#
# Environment:
#   POLNET_DOCKER_RUNTIME  container runtime of the GPU runs, passed as
#                          `--runtime=<name>` next to `--gpus all`. The
#                          Docker snap needs POLNET_DOCKER_RUNTIME=nvidia;
#                          with the NVIDIA Container Toolkit leave it unset.
#   POLNET_IMAGE           image to test (default: polnet:<variant>).

variant="${1:-cpu}"
work_dir="${2:-results/docker_smoke_${variant}}"

case "$variant" in
    cpu) gpu_args=();              device="cpu"  ;;
    gpu) gpu_args=(--gpus all);    device="cuda" ;;
    *)   echo "Usage: $0 [cpu|gpu] [work_dir]" >&2; exit 1 ;;
esac
if [[ "$variant" == gpu && -n "${POLNET_DOCKER_RUNTIME:-}" ]]; then
    gpu_args=(--runtime="$POLNET_DOCKER_RUNTIME" "${gpu_args[@]}")
fi
image="${POLNET_IMAGE:-polnet:${variant}}"

mkdir -p "$work_dir/results" "$work_dir/cache"
work_dir="$(realpath "$work_dir")"
scene="$(realpath "$(dirname "$0")/smoke_scene.yaml")"

run=(docker run --rm
    --user "$(id -u):$(id -g)"
    "${gpu_args[@]}"
    -v "$scene":/work/smoke_scene.yaml:ro
    -v "$work_dir/results":/work/results
    -v "$work_dir/cache":/cache
    "$image")

echo "== $image: polnet --help"
"${run[@]}" --help > /dev/null

if [[ "$variant" == gpu ]]; then
    echo "== $image: CUDA device seen by PyTorch and Warp"
    docker run --rm "${gpu_args[@]}" --user "$(id -u):$(id -g)" \
        -v "$work_dir/cache":/cache --entrypoint python "$image" -c "
import torch, warp as wp
assert torch.cuda.is_available(), 'PyTorch sees no CUDA device'
print('torch', torch.__version__, torch.cuda.get_device_name(0))
wp.init()
assert wp.get_cuda_device_count() > 0, 'Warp sees no CUDA device'
"
fi

echo "== $image: polnet simulate"
time "${run[@]}" simulate smoke_scene.yaml -v

echo "== $image: polnet render --device $device"
time "${run[@]}" render smoke_scene.yaml -v --device "$device"

tomo="$work_dir/results/docker_smoke/Tomo001"
ls -l "$tomo"
shopt -s nullglob
rec=("$tomo"/*_rec_*.mrc)
if [[ ${#rec[@]} -eq 0 ]]; then
    echo "FAILED: no reconstruction in $tomo" >&2
    exit 1
fi
echo "OK: ${rec[0]}"
echo "Template cache: $(du -sh "$work_dir/cache/templates" | cut -f1)"
