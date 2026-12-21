#!/bin/bash
set -eu
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec systemd-run --user --scope -p MemoryMax=16G taskset -c 5-9,15-19 "$PWD/.venv/bin/python" -u "$@"
