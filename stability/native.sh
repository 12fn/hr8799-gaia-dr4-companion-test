#!/bin/bash
# Optional native build of unmodified PyPI REBOUND sources in tmp.
set -eu
export TMPDIR="$PWD/tmp"
mkdir -p tmp/native
src=tmp/rebound-5.2.5/src
gcc -O3 -mcpu=native -fno-math-errno -freciprocal-math -fno-trapping-math -fno-semantic-interposition -funroll-loops -std=c99 -D_GNU_SOURCE -DSERVER -fPIC -shared "$src"/*.c -o tmp/native/librebound.so -lm -lpthread
gcc -O3 -mcpu=native -fno-math-errno -Wall -fPIC -shared -I"$src" -o tmp/native/monitor.so monitor.c "$PWD"/tmp/native/librebound.so -lm
