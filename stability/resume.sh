#!/bin/bash
# Resume only, retaining the existing validation, controls and cumulative states.
set -euo pipefail
export PYTHONPATH="$PWD/tmp/native"
grep -Fq "class matches 20 of 20" results/verify.log
grep -Fq "max 3D residual" results/geometry.txt
exec bash scoped.sh campaign.py >>results/resume.log 2>&1
