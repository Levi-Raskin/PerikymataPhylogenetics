#!/bin/bash
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"
RSCRIPTS="$SCRIPT_DIR/cmd_line_rscripts"

PART="${PART:-both}"
OUT="${SIM_OUT:-$RESULTS/small_simulation_study}"
KEEP_TRACES="${KEEP_TRACES:-0}"
SEED_BASE="${SEED_BASE:-1000}"
export SIM_A_TRUE="${SIM_A_TRUE:-1}"
export SIM_MODEL_EVO="${SIM_MODEL_EVO:-corr}"
export BURL_BURNIN="${BURL_BURNIN:-0.2}"

read -ra truths <<< "${TRUTHS:-iso_shared corr_shared decay_tip}"
read -ra ntips_list <<< "${NTIPS_LIST:-8 16 32}"
read -ra dn_list <<< "${DN_LIST:-0.25 0.5 1}"
read -ra nobs_list <<< "${NOBS_LIST:-2 8}"
reps="${REPS:-10}"
nc_sim="${NC_SIM:-200000}"
samples="${N_SAMPLES:-2000}"

read -ra model_truths <<< "${MODEL_TRUTHS:-tip shared}"
read -ra model_ntips_list <<< "${MODEL_NTIPS_LIST:-8 16}"
model_ntraits="${MODEL_NTRAITS:-4}"
read -ra model_nobs_list <<< "${MODEL_NOBS_LIST:-3 8}"
model_reps="${MODEL_REPS:-10}"
nc_model="${NC_MODEL:-200000}"

max_jobs="${MAX_JOBS:-$(nproc)}"

for n in "${ntips_list[@]}" "${model_ntips_list[@]}"; do
    if [ "$n" -gt 32 ]; then echo "This study is limited to 32 tips (got $n)" >&2; exit 1; fi
done
if [ ! -x "$BURL_BIN" ]; then echo "BURL binary not found at $BURL_BIN" >&2; exit 1; fi
if ! command -v Rscript > /dev/null; then echo "Rscript not found on PATH" >&2; exit 1; fi
Rscript -e 'if (!requireNamespace("data.table", quietly = TRUE)) quit(status = 1)' || { echo "Missing R package: data.table" >&2; exit 1; }

mkdir -p "$OUT"
failed="$OUT/failed_jobs.txt"
rm -f "$failed"

throttle () {
    while [ "$(jobs -rp | wc -l)" -ge "$max_jobs" ]; do
        wait -n 2>/dev/null || sleep 2
    done
}

sample_every () {
    local nc="$1"
    local s=$(( nc / samples ))
    if [ "$s" -lt 1 ]; then s=1; fi
    echo "$s"
}

recovery_job () {
    local id="$1" truth="$2" n="$3" d="$4" m="$5" seed="$6"
    local dir="$OUT/$id" arm input extra s
    mkdir -p "$dir"
    if [ ! -f "$dir/truth.RDS" ]; then
        Rscript "$RSCRIPTS/sim_study_generate.R" "$dir" recovery "$truth" "$n" "$d" "$m" "$seed" > "$dir/generate_stdout.txt" 2>&1 || { echo "$id generate" >> "$failed"; return; }
    fi
    s="$(sample_every "$nc_sim")"
    for arm in full shared means; do
        if [ -f "$dir/score_$arm.csv" ]; then continue; fi
        input=raw.csv
        extra=()
        if [ "$arm" = shared ]; then extra=(-sharedIntraspecific); fi
        if [ "$arm" = means ]; then input=means.csv; fi
        if "$BURL_BIN" -i "$dir/$input" -it "$dir/tree.txt" -o "$dir/$arm" -n "$nc_sim" -p "$nc_sim" -s "$s" -nt 1 ${extra[@]+"${extra[@]}"} > "$dir/${arm}_stdout.txt" 2>&1 \
            && Rscript "$RSCRIPTS/sim_study_score.R" "$dir/truth.RDS" "$arm" "$dir/${arm}_Outfile.tsv" "$dir/score_$arm.csv" >> "$dir/${arm}_stdout.txt" 2>&1; then
            :
        else
            echo "$id $arm" >> "$failed"
        fi
        if [ "$KEEP_TRACES" != 1 ]; then rm -f "$dir/${arm}_Outfile.tsv"; fi
    done
}

model_job () {
    local id="$1" truth="$2" n="$3" d="$4" m="$5" seed="$6"
    local dir="$OUT/$id" model extra s
    mkdir -p "$dir"
    if [ ! -f "$dir/truth.RDS" ]; then
        Rscript "$RSCRIPTS/sim_study_generate.R" "$dir" model "$truth" "$n" "$d" "$m" "$seed" > "$dir/generate_stdout.txt" 2>&1 || { echo "$id generate" >> "$failed"; return; }
    fi
    s="$(sample_every "$nc_model")"
    for model in tip shared; do
        if [ -f "$dir/${model}_log.txt" ] && grep -q "^log Marginal Likelihood" "$dir/${model}_log.txt"; then continue; fi
        extra=()
        if [ "$model" = shared ]; then extra=(-sharedIntraspecific); fi
        if ! "$BURL_BIN" -i "$dir/raw.csv" -it "$dir/tree.txt" -o "$dir/$model" -n "$nc_model" -p "$nc_model" -s "$s" -nt 1 -marginalLikelihood ${extra[@]+"${extra[@]}"} > "$dir/${model}_stdout.txt" 2>&1; then
            echo "$id $model" >> "$failed"
        fi
        if [ "$KEEP_TRACES" != 1 ]; then rm -f "$dir/${model}_Outfile.tsv"; fi
    done
}

counter=0
if [ "$PART" = recovery ] || [ "$PART" = both ]; then
    for truth in "${truths[@]}"; do
        for n in "${ntips_list[@]}"; do
            for r in "${dn_list[@]}"; do
                d="$(awk -v n="$n" -v r="$r" 'BEGIN { d = int(n * r + 0.5); if (d < 2) d = 2; print d }')"
                for m in "${nobs_list[@]}"; do
                    for rep in $(seq 1 "$reps"); do
                        counter=$((counter + 1))
                        throttle
                        recovery_job "rec_${truth}_n${n}_d${d}_m${m}_r${rep}" "$truth" "$n" "$d" "$m" $((SEED_BASE + counter)) &
                    done
                done
            done
        done
    done
fi

if [ "$PART" = model ] || [ "$PART" = both ]; then
    for truth in "${model_truths[@]}"; do
        for n in "${model_ntips_list[@]}"; do
            for m in "${model_nobs_list[@]}"; do
                for rep in $(seq 1 "$model_reps"); do
                    counter=$((counter + 1))
                    throttle
                    model_job "mod_${truth}_n${n}_d${model_ntraits}_m${m}_r${rep}" "$truth" "$n" "$model_ntraits" "$m" $((SEED_BASE + 500000 + counter)) &
                done
            done
        done
    done
fi

wait

Rscript "$RSCRIPTS/sim_study_summary.R" "$OUT" "$OUT/summary/small_study"

if [ -s "$failed" ]; then
    echo "$(wc -l < "$failed") job step(s) failed; see $failed" >&2
    exit 1
fi
