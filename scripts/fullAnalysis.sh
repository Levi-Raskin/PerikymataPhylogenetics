#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"

NC="${NC:-1000000}"
PRINT="${PRINT:-1000}"
SAMPLE="${SAMPLE:-100}"
NT="${NT:-2}"
SKIP_COMPLETE="${SKIP_COMPLETE:-0}"

if [ ! -x "$BURL_BIN" ]; then
    echo "BURL binary not found at $BURL_BIN. Build it first: cmake -S $BURL_HOME/BURL -B $BURL_HOME/BURL/build && cmake --build $BURL_HOME/BURL/build -j" >&2
    exit 1
fi

missing=0
for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub csv stem vcv_rds gr_rds pp <<< "$entry"
    if [ ! -f "$DATA/$csv" ]; then echo "Missing data file: $DATA/$csv" >&2; missing=1; fi
done
if [ ! -f "$TREE" ]; then echo "Missing tree file: $TREE" >&2; missing=1; fi
if [ "$missing" -ne 0 ]; then
    echo "Put the data files and tree in $DATA, or set DATA= and TREE= before running." >&2
    exit 1
fi

mkdir -p "$RESULTS"

chain_complete () {
    [ -f "$(chain_trace "$1" "$2" "$3")" ] && grep -q "^Time elapsed" "$(chain_log "$1" "$2" "$3")" 2>/dev/null
}

run_chains () {
    local sub="$1" csv="$2" stem="$3" i pid failed=0
    local pids=()
    mkdir -p "$RESULTS/$sub"
    for i in $(seq 1 "$NCHAINS"); do
        if [ "$SKIP_COMPLETE" = "1" ] && chain_complete "$sub" "$stem" "$i"; then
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
        if ! chain_complete "$sub" "$stem" "$i"; then
            echo "Chain $i of $stem did not finish (no completion line in $(chain_log "$sub" "$stem" "$i"))" >&2
            exit 1
        fi
    done
    echo "Finished $NCHAINS chains: $stem"
}

for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub csv stem vcv_rds gr_rds pp <<< "$entry"
    run_chains "$sub" "$csv" "$stem"
done

bash "$SCRIPT_DIR/postAnalysis.sh"
