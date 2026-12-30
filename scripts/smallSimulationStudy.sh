#!/bin/bash
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"
RSCRIPTS="$SCRIPT_DIR/cmd_line_rscripts"

OUT="${SIM_OUT:-$RESULTS/small_simulation_study}"
KEEP_TRACES="${KEEP_TRACES:-0}"
SEED_BASE="${SEED_BASE:-1000}"
export SIM_A_TRUE="${SIM_A_TRUE:-1}"
export SIM_MODEL_EVO="${SIM_MODEL_EVO:-corr}"

read -ra truths <<< "${MODEL_TRUTHS:-tip shared}"
read -ra ntips <<< "${MODEL_NTIPS_LIST:-32 16 8 4}"
read -ra ntraits <<< "${MODEL_NTRAITS_LIST:-8 4}"
read -ra nobsv <<< "${MODEL_NOBS_LIST:-16 8 4}"
reps="${MODEL_REPS:-30}"
nc="${NC_MODEL:-200000}"
sf=$(( nc / ${N_SAMPLES:-2000} ))
if [ "$sf" -lt 1 ]; then sf=1; fi

for n in "${ntips[@]}"; do
    if [ "$n" -gt 32 ]; then echo "This study is limited to 32 tips (got $n)" >&2; exit 1; fi
done
if [ ! -x "$BURL_BIN" ]; then echo "BURL binary not found at $BURL_BIN" >&2; exit 1; fi
Rscript -e 'library(data.table)' > /dev/null || exit 1

mkdir -p "$OUT"
failed="$OUT/failed_jobs.txt"
rm -f "$failed"

model_job () {
    local id="$1" truth="$2" n="$3" d="$4" m="$5" seed="$6"
    local dir="$OUT/$id" model extra
    mkdir -p "$dir"
    if [ ! -f "$dir/truth.RDS" ]; then
        Rscript "$RSCRIPTS/sim_study_generate.R" "$dir" "$truth" "$n" "$d" "$m" "$seed" > "$dir/generate_stdout.txt" 2>&1 || { echo "$id generate" >> "$failed"; return; }
    fi
    for model in tip shared; do
        if grep -qs "^log Marginal Likelihood" "$dir/${model}_log.txt"; then continue; fi
        extra=""
        if [ "$model" = shared ]; then extra="-sharedIntraspecific"; fi
        "$BURL_BIN" -i "$dir/raw.csv" -it "$dir/tree.txt" -o "$dir/$model" -n "$nc" -p "$nc" -s "$sf" -nt 1 -marginalLikelihood $extra > "$dir/${model}_stdout.txt" 2>&1 || echo "$id $model" >> "$failed"
        if [ "$KEEP_TRACES" != 1 ]; then rm -f "$dir/${model}_Outfile.tsv"; fi
    done
}

counter=0
for truth in "${truths[@]}"; do
    for n in "${ntips[@]}"; do
        for d in "${ntraits[@]}"; do
            for m in "${nobsv[@]}"; do
                for rep in $(seq 1 "$reps"); do
                    counter=$((counter + 1))
                    throttle
                    model_job "mod_${truth}_n${n}_d${d}_m${m}_r${rep}" "$truth" "$n" "$d" "$m" $((SEED_BASE + counter)) &
                done
            done
        done
    done
done

wait

Rscript "$RSCRIPTS/sim_study_summary.R" "$OUT" "$OUT/summary/small_study" || echo "sim_study_summary.R failed" >> "$failed"

if [ -s "$failed" ]; then
    echo "$(wc -l < "$failed") job step(s) failed; see $failed" >&2
    exit 1
fi
