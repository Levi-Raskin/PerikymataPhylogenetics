#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"
RSCRIPTS="$SCRIPT_DIR/cmd_line_rscripts"

if ! command -v Rscript > /dev/null; then
    echo "Rscript not found on PATH" >&2
    exit 1
fi
Rscript -e 'for (p in c("data.table", "posterior", "RiemBase")) if (!requireNamespace(p, quietly = TRUE)) { cat("Missing R package:", p, "\n"); quit(status = 1) }'

for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub csv stem vcv_rds gr_rds pp flags <<< "$entry"

    traces=()
    for i in $(seq 1 "$NCHAINS"); do
        t="$(chain_trace "$sub" "$stem" "$i")"
        if [ ! -f "$t" ]; then
            echo "Missing chain $i of $stem: $t" >&2
            exit 1
        fi
        traces+=("$t")
    done

    echo "=== $stem: pooling ${#traces[@]} chains ==="

    Rscript "$RSCRIPTS/mcmc_convergence.R" "$RESULTS/$sub/$gr_rds" "${traces[@]}"

    Rscript "$RSCRIPTS/data_wrangling.R" "$RESULTS/$sub/$vcv_rds" "${traces[@]}"

    Rscript "$RSCRIPTS/eigenvalue_contraction.R" "$RESULTS/$sub/${stem}_eigenvalue_contraction" "${traces[@]}"

    Rscript "$RSCRIPTS/prior_posterior_overlays.R" "$RESULTS/$sub/${stem}_omega" "${traces[@]}"

    case "$stem" in
        *species_means) ;;
        *) Rscript "$RSCRIPTS/affine_invariant_distances.R" "$RESULTS/$sub/${stem}_affine_distance" "${traces[@]}" ;;
    esac

    if [ "$pp" = "yes" ]; then
        Rscript "$RSCRIPTS/posterior_pred_draws.R" "$RESULTS/$sub/posteriorPredictive" "${traces[@]}"
    fi
done

Rscript "$RSCRIPTS/marginal_likelihood_summary.R" "$RESULTS" "$RESULTS/model_comparison/marginal_likelihood"
