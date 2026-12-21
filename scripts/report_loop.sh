#!/usr/bin/env bash
# Refresh reports until all producers have released their locks.
set -eu
export PATH="$HOME/.venvs/catparc-esm/bin:$HOME/.local/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER"
export PYTHONDONTWRITEBYTECODE=1
logs=outputs/extended/logs
mkdir -p "$logs"
exec 9>"$logs/report_loop.lock"
flock -n 9 || exit 0
exec >>"$logs/report.log" 2>&1
while true; do
    busy=0
    for lane in baseline contact simulation simulation7 simulation8 gpu; do
        flock -n "$logs/$lane.lock" true || busy=1
    done
    python scripts/interim.py || echo "$(date -Is) FAILED report"
    if (( busy == 0 )); then exit 0; fi
    sleep 180
done
