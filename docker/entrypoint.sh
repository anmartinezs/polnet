#!/bin/sh
# Entrypoint of the PolNet image: makes sure the cache directories exist
# in the /cache volume, then runs the polnet CLI with the arguments given.
set -eu

cache=/cache
for dir in "${cache}/templates" "${cache}/warp"; do
    if ! mkdir -p "${dir}" 2>/dev/null || [ ! -w "${dir}" ]; then
        echo "polnet image: ${dir} is not writable by uid $(id -u)." >&2
        echo "Mount a writable volume or directory at ${cache}, or run" >&2
        echo "the container with --user \"\$(id -u):\$(id -g)\"." >&2
        exit 1
    fi
done

exec polnet "$@"
