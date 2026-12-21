#!/usr/bin/env bash
# Run from repository root. Each lane can be resumed independently.
set -eu
export PATH="$HOME/.venvs/catparc-esm/bin:$HOME/.local/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CONTACT_WORKERS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER"
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
logs=outputs/extended/logs
mkdir -p "$logs"
lane=${1:?specify baseline, contact, simulation or gpu}
exec 9>"$logs/$lane.lock"
flock -n 9 || { echo "$lane already running"; exit 1; }
exec >>"$logs/$lane.log" 2>&1
echo "$(date -Is) starting $lane pid=$$"
run() {
    local name=$1
    shift
    local log=$logs/$name.log
    local started=$SECONDS
    echo "$(date -Is) START $name" | tee -a "$log"
    if "$@" >>"$log" 2>&1; then
        echo "$(date -Is) DONE $name $((SECONDS-started))s" | tee -a "$log"
    else
        local rc=$?
        echo "$(date -Is) FAILED $name exit=$rc $((SECONDS-started))s" | tee -a "$log"
    fi
}
families=(PF00502 PF02823 PF02115 PF13560 PF01037 PF01430)
case "$lane" in
 baseline)
    for family in "${families[@]}"; do
        if [[ -s outputs/contact/$family/full/pairs.csv ]] && grep -q 'complete .* pairs' "outputs/contact/$family/full/run.log"; then
            echo "$(date -Is) REUSED base_$family"
        else
            run base_$family Rscript scripts/contact.R "$family" full
        fi
    done ;;
 contact)
    for family in "${families[@]}"; do
        run cpu_$family python scripts/contact_scores.py cpu "$family"
    done ;;
 simulation7|simulation8)
    profile=${lane#simulation}
    run sim_PF01430_$profile nice -n 8 python scripts/extended.py simulation PF01430 --case "$profile" --mode full ;;
 simulation)
    for family in PF00502 PF02115 PF01430; do
        profiles=(5 6 7 8)
        if [[ $family == PF00502 ]]; then profiles=(pilot larger); fi
        for profile in "${profiles[@]}"; do
            summary=outputs/extended/full/simulation/$family/$profile/summary.csv
            if [[ -s $summary ]] && [[ $(grep -c ',COMPLETE$' "$summary") == 4 ]]; then
                echo "$(date -Is) REUSED sim_${family}_$profile"
                continue
            fi
            run sim_${family}_$profile python scripts/extended.py simulation "$family" --case "$profile" --mode full
        done
    done ;;
 gpu)
    python scripts/contact_scores.py smoke-gpu || { echo "$(date -Is) FAILED GPU smoke"; exit 1; }
    for family in "${families[@]}"; do
        run esm_$family python scripts/contact_scores.py gpu "$family"
    done ;;
 *) echo "Unknown lane"; exit 2 ;;
esac
echo "$(date -Is) END $lane"
