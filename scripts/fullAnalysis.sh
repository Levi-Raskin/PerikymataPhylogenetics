#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"

NC="${NC:-1000000}"
PRINT="${PRINT:-1000}"
SAMPLE="${SAMPLE:-100}"
NT="${NT:-2}"
SKIP_COMPLETE="${SKIP_COMPLETE:-0}"
STAGES="${STAGES:-chains post sim small}"
export MAX_JOBS="${MAX_JOBS:-$(nproc)}"

if [ ! -x "$BURL_BIN" ]; then
    echo "BURL binary not found at $BURL_BIN. Build it first: cmake -S $BURL_HOME/BURL -B $BURL_HOME/BURL/build && cmake --build $BURL_HOME/BURL/build -j" >&2
    exit 1
fi

missing=0
for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub csv stem vcv_rds gr_rds pp flags <<< "$entry"
    if [ ! -f "$DATA/$csv" ]; then echo "Missing data file: $DATA/$csv" >&2; missing=1; fi
done
if [ ! -f "$TREE" ]; then echo "Missing tree file: $TREE" >&2; missing=1; fi
if [ "$missing" -ne 0 ]; then
    echo "Put the data files and tree in $DATA, or set DATA= and TREE= before running." >&2
    exit 1
fi

mkdir -p "$RESULTS"

chain_complete () {
    local log="$(chain_log "$1" "$2" "$3")"
    [ -f "$(chain_trace "$1" "$2" "$3")" ] && grep -q "^Time elapsed" "$log" 2>/dev/null || return 1
    if [[ "${4:-}" == *-marginalLikelihood* ]]; then grep -q "^log Marginal Likelihood" "$log" 2>/dev/null; fi
}

run_chains () {
    local sub="$1" csv="$2" stem="$3" flags="${4:-}" i pid failed=0
    local pids=()
    mkdir -p "$RESULTS/$sub"
    for i in $(seq 1 "$NCHAINS"); do
        if [ "$SKIP_COMPLETE" = "1" ] && chain_complete "$sub" "$stem" "$i" "$flags"; then
            echo "Skipping completed chain: $stem chain $i"
            continue
        fi
        "$BURL_BIN" \
            -i "$DATA/$csv" \
            -it "$TREE" \
            -o "$RESULTS/$sub/${stem}_chain_${i}" \
            -n "$NC" \
            -p "$PRINT" \
            -s "$SAMPLE" \
            -nt "$NT" \
            -log F \
            $flags \
            > "$RESULTS/$sub/${stem}_chain_${i}_stdout.txt" 2>&1 &
        pids+=($!)
    done
    for pid in ${pids[@]+"${pids[@]}"}; do
        wait "$pid" || failed=1
    done
    if [ "$failed" -ne 0 ]; then
        echo "A chain failed for $stem; see $RESULTS/$sub/${stem}_chain_*_stdout.txt" >&2
        exit 1
    fi
    for i in $(seq 1 "$NCHAINS"); do
        if ! chain_complete "$sub" "$stem" "$i" "$flags"; then
            echo "Chain $i of $stem did not finish (no completion line in $(chain_log "$sub" "$stem" "$i"))" >&2
            exit 1
        fi
    done
    echo "Finished $NCHAINS chains: $stem"
}

has_stage () { [[ " $STAGES " == *" $1 "* ]]; }

if has_stage chains; then
    par=$(( MAX_JOBS / (NCHAINS * NT) ))
    if [ "$par" -lt 1 ]; then par=1; fi
    pids=()
    for entry in "${DATASETS[@]}"; do
        IFS='|' read -r sub csv stem vcv_rds gr_rds pp flags <<< "$entry"
        while [ "$(jobs -rp | wc -l)" -ge "$par" ]; do wait -n 2>/dev/null || sleep 5; done
        run_chains "$sub" "$csv" "$stem" "$flags" &
        pids+=($!)
    done
    chains_failed=0
    for pid in "${pids[@]}"; do wait "$pid" || chains_failed=1; done
    if [ "$chains_failed" -ne 0 ]; then
        echo "At least one dataset failed; see the messages above" >&2
        exit 1
    fi
fi

if has_stage post; then bash "$SCRIPT_DIR/postAnalysis.sh" || echo "postAnalysis.sh failed" >&2; fi
if has_stage sim; then bash "$SCRIPT_DIR/simulationStudy.sh" || echo "simulationStudy.sh failed" >&2; fi
if has_stage small; then PART=both bash "$SCRIPT_DIR/smallSimulationStudy.sh" || echo "smallSimulationStudy.sh failed" >&2; fi
