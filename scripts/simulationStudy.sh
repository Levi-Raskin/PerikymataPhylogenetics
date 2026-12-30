#!/bin/bash
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"

SIM="${SIM:-$RESULTS/simulation_study}"

read -ra ntips <<< "${NTIPS:-64 32 16 8}"
read -ra ntraits <<< "${NTRAITS:-32 16 8}"
read -ra nimp <<< "${NIMP:-0 8 16 32}"
read -ra nobsv <<< "${NOBS:-2 4 8 16}"

nc="${NC:-1000000}"
nr="${NREPS:-100}"
nrunk="${NREPS_RUNK:-5000}"
pf="${PRINT:-100000}"
sf="${SAMPLE:-100}"

if [ ! -x "$BURL_BIN" ]; then
    echo "BURL binary not found at $BURL_BIN" >&2
    exit 1
fi

mkdir -p "$SIM"
failed="$SIM/failed_jobs.txt"
rm -f "$failed"

run_burl () {
    local outbase="$1"
    shift
    if [ -f "${outbase}CoverageResults.txt" ]; then
        echo "Skipping (already exists): ${outbase}CoverageResults.txt"
        return
    fi
    if "$BURL_BIN" -coverage -o "$outbase" -n "$nc" -p "$pf" -s "$sf" "$@" > "${outbase}stdout.txt" 2>&1; then
        rm -f "${outbase}_Outfile.tsv" "${outbase}shared__Outfile.tsv"
    else
        echo "$outbase" >> "$failed"
        echo "FAILED: $outbase (see ${outbase}stdout.txt)" >&2
    fi
}

for im in 0 32; do
    for no in 2 16; do
        throttle
        run_burl "$SIM/simulated_runk_8_tips_8_traits_${im}_nimp_${no}_nobs_${nrunk}_reps_" \
            -nreps "$nrunk" -ntips 8 -ntraits 8 -nimp "$im" -nobs "$no" -runk T &
    done
done

for t in "${ntips[@]}"; do
    for tr in "${ntraits[@]}"; do
        for im in "${nimp[@]}"; do
            for no in "${nobsv[@]}"; do
                throttle
                run_burl "$SIM/simulated_${t}_tips_${tr}_traits_${im}_nimp_${no}_nobs_${nr}_reps_" \
                    -nreps "$nr" -ntips "$t" -ntraits "$tr" -nimp "$im" -nobs "$no" -runk F -sharedIntraspecific &
            done
        done
    done
done

wait

Rscript "$SCRIPT_DIR/cmd_line_rscripts/simulation_summary.R" "$SIM" "$SIM/summary/simulation_study" || echo "simulation_summary.R failed" >> "$failed"

if [ -s "$failed" ]; then
    echo "$(wc -l < "$failed") job(s) failed; see $failed" >&2
    exit 1
fi
