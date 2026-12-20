#!/usr/bin/env bash
# Run with bash reproduce.sh, from the directory containing the inputs.
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# Respect the existing affinity, using its first four available CPUs.
cpus=$(python3 -c 'import os;print(",".join(map(str,sorted(os.sched_getaffinity(0))[:4])))')
taskset -pc "$cpus" $$ >/dev/null
ulimit -v 1200000
if [[ ! -x .venv/bin/python ]]; then
    python3 -m venv .venv
    .venv/bin/python -m pip install --no-cache-dir --disable-pip-version-check numpy==2.5.5 scipy==1.18.1
fi
export PATH="$PWD/.venv/bin:$PATH"
bash compile.sh
echo 'Reading measurements and propagating b–e'
python baseline.py > baseline.log
if [[ "${1:-}" != --verify ]]; then
    echo 'Searching and profiling masses'
    python -u limits.py > limits.log
fi
echo 'Validating saved fits and scanning masses'
python check_results.py > checked.log
echo 'Checking the continuous circular models'
python cover.py > cover.log
python -c 'from cover import config,bound; bound(config("quoted"))' > cover_quoted.log
echo 'Checking signs, numerical derivatives, additional models and DE'
python audits.py > audits.log
python quoted_eccentric.py > quoted_eccentric.log
cat checked.log
tail -n 1 cover.log
tail -n 1 cover_quoted.log
