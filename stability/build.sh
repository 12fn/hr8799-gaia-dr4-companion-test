#!/bin/bash
set -eu
export TMPDIR="$PWD/tmp"
mkdir -p "$TMPDIR" results
pkg=$(.venv/bin/python -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
gcc -O3 -mcpu=native -fno-math-errno -Wall -fPIC -shared -I"$pkg/src" -o monitor.so monitor.c "$pkg"/librebound.*so -lm
