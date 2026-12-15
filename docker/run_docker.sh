#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<USAGE
Usage: $0 --config <yaml> --out_dir <dir> [--data_dir <dir>] [--cache <volume|dir>]
       [--gpus] [--runtime <name>] [--cmd simulate|render|run] [-- <polnet args>]

Docker-level flags:
  --config  <yaml>   Required. Path to the YAML configuration file.
  --out_dir <dir>    Required. Host directory where output will be written
                     (mounted at /work/results; the config's folders.output
                     must be under results/).
  --data_dir <dir>   Optional. Host input data directory, mounted over the
                     image's /work/data. Its template cache is then its own
                     templates/cache/ directory, which must be writable.
  --cache <vol|dir>  Optional. Docker volume name or host directory for the
                     template and Warp caches (default: volume polnet-cache).
  --gpus             Optional. Use the polnet:gpu image with --gpus all
                     (default: the polnet:cpu image).
  --runtime <name>   Optional, with --gpus. Container runtime, passed to
                     docker run as --runtime=<name>. The Docker snap needs
                     --runtime nvidia; with the NVIDIA Container Toolkit
                     leave it out. Default: \$POLNET_DOCKER_RUNTIME, if set.
  --cmd <command>    Optional. polnet command: simulate, render or run
                     (default: run).

Anything after '--' is forwarded to the polnet command.
Examples:  -- -v               (INFO verbosity)
           -- -s 12345 -n 5    (override seed, generate 5 tomograms)
           -- --device cuda    (render device)
USAGE
    exit 1
}

config_file=""
out_dir=""
data_dir=""
cache="polnet-cache"
image="polnet:cpu"
gpu_args=()
runtime="${POLNET_DOCKER_RUNTIME:-}"
cmd="run"
polnet_args=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)   config_file="$2"; shift 2 ;;
        --out_dir)  out_dir="$2";     shift 2 ;;
        --data_dir) data_dir="$2";    shift 2 ;;
        --cache)    cache="$2";       shift 2 ;;
        --cmd)      cmd="$2";         shift 2 ;;
        --gpus)     gpu_args=(--gpus all); image="polnet:gpu"; shift ;;
        --runtime)  runtime="$2";     shift 2 ;;
        --)         shift; polnet_args=("$@"); break ;;
        *)          usage ;;
    esac
done

[[ -z "$config_file" ]] && usage
[[ -z "$out_dir" ]]     && usage

if [[ ${#gpu_args[@]} -gt 0 && -n "$runtime" ]]; then
    gpu_args=(--runtime="$runtime" "${gpu_args[@]}")
fi
image="${POLNET_IMAGE:-$image}"

# Prevent Docker from creating the host output directory as root
mkdir -p "$out_dir"

# A cache given as a path is a host directory; otherwise a named volume.
if [[ "$cache" == */* ]]; then
    mkdir -p "$cache"
    cache="$(realpath "$cache")"
fi

mounts=(
    -v "$(realpath "$config_file")":/work/generation_config.yaml:ro
    -v "$(realpath "$out_dir")":/work/results
    -v "$cache":/cache
)
if [[ -n "$data_dir" ]]; then
    mounts+=(-v "$(realpath "$data_dir")":/work/data)
fi

docker run --rm \
    --user "$(id -u):$(id -g)" \
    "${gpu_args[@]}" \
    "${mounts[@]}" \
    "$image" "$cmd" /work/generation_config.yaml "${polnet_args[@]}"
