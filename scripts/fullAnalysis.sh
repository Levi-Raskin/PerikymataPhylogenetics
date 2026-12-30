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

has_stage () { [[ " $STAGES " == *" $1 "* ]]; }

chain_complete () {
    local log
    log="$(chain_log "$1" "$2" "$3")"
    [ -f "$(chain_trace "$1" "$2" "$3")" ] && grep -q "^Time elapsed" "$log" 2>/dev/null || return 1
    [[ "$4" != *-marginalLikelihood* ]] || grep -q "^log Marginal Likelihood" "$log" 2>/dev/null
}

if [ ! -x "$BURL_BIN" ]; then
    echo "BURL binary not found at $BURL_BIN. Build it first: cmake -S $BURL_HOME/BURL -B $BURL_HOME/BURL/build && cmake --build $BURL_HOME/BURL/build -j" >&2
    exit 1
fi

missing=0
[ -f "$TREE" ] || { echo "Missing tree file: $TREE" >&2; missing=1; }
for entry in "${DATASETS[@]}"; do
    IFS='|' read -r _ csv _ <<< "$entry"
    [ -f "$DATA/$csv" ] || { echo "Missing data file: $DATA/$csv" >&2; missing=1; }
done
if [ "$missing" -ne 0 ]; then
    echo "Put the data files and tree in $DATA, or set DATA= and TREE= before running." >&2
    exit 1
fi

if has_stage chains; then
    chain_jobs=$(( MAX_JOBS / NT ))
    if [ "$chain_jobs" -lt 1 ]; then chain_jobs=1; fi
    for entry in "${DATASETS[@]}"; do
        IFS='|' read -r sub csv stem _ _ _ flags <<< "$entry"
        mkdir -p "$RESULTS/$sub"
        for i in $(seq 1 "$NCHAINS"); do
            if [ "$SKIP_COMPLETE" = 1 ] && chain_complete "$sub" "$stem" "$i" "$flags"; then
                echo "Skipping completed chain: $stem chain $i"
                continue
            fi
            throttle "$chain_jobs"
            "$BURL_BIN" -i "$DATA/$csv" -it "$TREE" -o "$RESULTS/$sub/${stem}_chain_${i}" \
                -n "$NC" -p "$PRINT" -s "$SAMPLE" -nt "$NT" -log F $flags \
                > "$RESULTS/$sub/${stem}_chain_${i}_stdout.txt" 2>&1 &
        done
    done
    wait
    unfinished=0
    for entry in "${DATASETS[@]}"; do
        IFS='|' read -r sub _ stem _ _ _ flags <<< "$entry"
        for i in $(seq 1 "$NCHAINS"); do
            chain_complete "$sub" "$stem" "$i" "$flags" || { echo "Chain $i of $stem did not finish; see $RESULTS/$sub/${stem}_chain_${i}_stdout.txt" >&2; unfinished=1; }
        done
    done
    if [ "$unfinished" -ne 0 ]; then exit 1; fi
fi

if has_stage post; then bash "$SCRIPT_DIR/postAnalysis.sh" || echo "postAnalysis.sh failed" >&2; fi
if has_stage sim; then bash "$SCRIPT_DIR/simulationStudy.sh" || echo "simulationStudy.sh failed" >&2; fi
if has_stage small; then bash "$SCRIPT_DIR/smallSimulationStudy.sh" || echo "smallSimulationStudy.sh failed" >&2; fi
