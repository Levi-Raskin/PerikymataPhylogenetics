#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/analysis_config.sh"
RSCRIPTS="$SCRIPT_DIR/cmd_line_rscripts"

Rscript -e 'for (p in c("data.table", "posterior", "RiemBase")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p)'

for entry in "${DATASETS[@]}"; do
    IFS='|' read -r sub _ stem vcv_rds gr_rds pp _ <<< "$entry"
    out="$RESULTS/$sub"

    traces=()
    for i in $(seq 1 "$NCHAINS"); do
        t="$(chain_trace "$sub" "$stem" "$i")"
        [ -f "$t" ] || { echo "Missing chain $i of $stem: $t" >&2; exit 1; }
        traces+=("$t")
    done

    echo "=== $stem: pooling ${#traces[@]} chains ==="
    Rscript "$RSCRIPTS/mcmc_convergence.R" "$out/$gr_rds" "${traces[@]}"
    Rscript "$RSCRIPTS/data_wrangling.R" "$out/$vcv_rds" "${traces[@]}"
    Rscript "$RSCRIPTS/eigenvalue_contraction.R" "$out/${stem}_eigenvalue_contraction" "${traces[@]}"
    Rscript "$RSCRIPTS/prior_posterior_overlays.R" "$out/${stem}_omega" "${traces[@]}"
    if [[ "$stem" != *species_means ]]; then
        Rscript "$RSCRIPTS/affine_invariant_distances.R" "$out/${stem}_affine_distance" "${traces[@]}"
    fi
    if [ "$pp" = yes ]; then
        Rscript "$RSCRIPTS/posterior_pred_draws.R" "$out/posteriorPredictive" "${traces[@]}"
    fi
done

Rscript "$RSCRIPTS/marginal_likelihood_summary.R" "$RESULTS" "$RESULTS/model_comparison/marginal_likelihood"
