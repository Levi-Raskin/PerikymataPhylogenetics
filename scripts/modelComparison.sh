#!/bin/bash
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"
RSCRIPTS="$SCRIPT_DIR/cmd_line_rscripts"

OUT="${ML_OUT:-$RESULTS/model_comparison}"
NREP_ML="${NREP_ML:-3}"
NC_ML="${NC_ML:-1000000}"
PRINT_ML="${PRINT_ML:-100000}"
SAMPLE_ML="${SAMPLE_ML:-1000}"
NT_ML="${NT_ML:-1}"
max_jobs="${MAX_JOBS:-$(nproc)}"

if [ ! -x "$BURL_BIN" ]; then
    echo "BURL binary not found at $BURL_BIN" >&2
    exit 1
fi
if ! command -v Rscript > /dev/null; then
    echo "Rscript not found on PATH" >&2
    exit 1
fi

mkdir -p "$OUT"
failed_list="$OUT/failed_jobs.txt"
rm -f "$failed_list"

throttle () {
    while [ "$(jobs -rp | wc -l)" -ge "$max_jobs" ]; do
        wait -n 2>/dev/null || sleep 5
    done
}

run_ml () {
    local csv="$1" stem="$2" model="$3" rep="$4"
    local dir="$OUT/$stem" extra=()
    local base="$dir/${model}_rep${rep}"
    if [ "$model" = shared ]; then extra=(-sharedIntraspecific); fi
    if [ -f "${base}_log.txt" ] && grep -q "^log Marginal Likelihood" "${base}_log.txt"; then
        echo "Skipping (already done): $base"
        return 0
    fi
    if "$BURL_BIN" \
        -i "$DATA/$csv" \
        -it "$TREE" \
        -o "$base" \
        -n "$NC_ML" \
        -p "$PRINT_ML" \
        -s "$SAMPLE_ML" \
        -nt "$NT_ML" \
        -marginalLikelihood \
        ${extra[@]+"${extra[@]}"} > "${base}_stdout.txt" 2>&1; then
        rm -f "${base}_Outfile.tsv"
    else
        echo "$base" >> "$failed_list"
        echo "FAILED: $base (see ${base}_stdout.txt)" >&2
    fi
}

for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub csv stem vcv_rds gr_rds pp <<< "$entry"
    case "$csv" in
        *species_means*) continue ;;
    esac
    if [ ! -f "$DATA/$csv" ]; then echo "Missing data file: $DATA/$csv" >&2; exit 1; fi
    mkdir -p "$OUT/$stem"
    for rep in $(seq 1 "$NREP_ML"); do
        for model in tip shared; do
            throttle
            run_ml "$csv" "$stem" "$model" "$rep" &
        done
    done
done

wait

Rscript "$RSCRIPTS/marginal_likelihood_summary.R" "$OUT" "$OUT/summary/marginal_likelihood" || echo "marginal_likelihood_summary.R failed" >> "$failed_list"

if [ -s "$failed_list" ]; then
    echo "$(wc -l < "$failed_list") job(s) failed; see $failed_list" >&2
    exit 1
fi
