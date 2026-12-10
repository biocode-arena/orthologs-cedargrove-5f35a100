#!/usr/bin/env bash
set -euo pipefail
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [[ $# != 3 ]]; then
    echo 'Usage: run.sh <proteomes.tar> <out.tsv> <threads>' >&2
    exit 2
fi
if [[ ! -x "$base/cedar" ]]; then
    "$base/build.sh"
fi
export OMP_NUM_THREADS="$3"
export OMP_DYNAMIC=FALSE
exec "$base/cedar" "$1" "$2" "$3"
