#!/bin/bash
set -eu
while [ ! -s results/B.csv ] || [ ! -s results/A10.csv ]; do
    if [ "$(date -u +%s)" -gt 1797812381 ]; then exit 1; fi
    sleep 3
done
bash scoped.sh verify.py >results/verify.log 2>&1
export PYTHONPATH="$PWD/tmp/native"
bash scoped.sh verify.py >>results/verify.log 2>&1
exec bash scoped.sh campaign.py >results/campaign.log 2>&1
