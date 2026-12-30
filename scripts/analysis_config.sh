BURL_HOME="${BURL_HOME:-/home/levi_raskin/BURL}"
BURL_BIN="${BURL_BIN:-$BURL_HOME/BURL/build/burl}"
DATA="${DATA:-$BURL_HOME/data}"
TREE="${TREE:-$DATA/tree.txt}"
RESULTS="${RESULTS:-/space/s1/levi_raskin/BURL}"
NCHAINS="${NCHAINS:-4}"
export BURL_CORES="${BURL_CORES:-8}"
cores="$(nproc 2>/dev/null || sysctl -n hw.ncpu)"
MAX_JOBS="${MAX_JOBS:-$cores}"
if [ "$MAX_JOBS" -gt "$cores" ]; then MAX_JOBS="$cores"; fi
export MAX_JOBS

# sub-directory | data file | output stem | vcv RDS | R-hat RDS | posterior predictive draws | extra BURL flags
DATASETS=(
    "lc|LCdec3_10.csv|lc_dec3_10|lc_dec3_10_vcv_extracted.RDS|lc_dec3_10_ess_gelman_rubin.RDS|yes|-marginalLikelihood"
    "lc|LCdec3_10.csv|lc_dec3_10_shared|lc_dec3_10_shared_vcv_extracted.RDS|lc_dec3_10_shared_ess_gelman_rubin.RDS|no|-marginalLikelihood -sharedIntraspecific"
    "lc|LCdec3_10_species_means.csv|lc_dec3_10_species_means|lc_dec3_10_vcv_extracted_species_means.RDS|lc_dec3_10_species_means_ess_gelman_rubin.RDS|no|"
    "lc|LCdec3_10_no_hominin.csv|lc_dec3_10_no_hominin|lc_dec3_10_no_hominin_vcv_extracted.RDS|lc_dec3_10_no_hominin_ess_gelman_rubin.RDS|no|-marginalLikelihood"
    "lc|LCdec3_10_no_hominin.csv|lc_dec3_10_no_hominin_shared|lc_dec3_10_no_hominin_shared_vcv_extracted.RDS|lc_dec3_10_no_hominin_shared_ess_gelman_rubin.RDS|no|-marginalLikelihood -sharedIntraspecific"
    "ui2|UI2dec3_10_no_pongo.csv|ui2_dec3_10_no_pongo|ui2_dec3_10_no_pongo_vcv_extracted.RDS|ui2_dec3_10_ess_gelman_rubin.RDS|yes|-marginalLikelihood"
    "ui2|UI2dec3_10_no_pongo.csv|ui2_dec3_10_no_pongo_shared|ui2_dec3_10_no_pongo_shared_vcv_extracted.RDS|ui2_dec3_10_shared_ess_gelman_rubin.RDS|no|-marginalLikelihood -sharedIntraspecific"
    "ui2|UI2dec3_10_no_pongo_species_means.csv|ui2_dec3_10_species_means|ui2_dec3_10_no_pongo_vcv_extracted_species_means.RDS|ui2_dec3_10_species_means_ess_gelman_rubin.RDS|no|"
)

chain_trace () { echo "$RESULTS/$1/${2}_chain_${3}_Outfile.tsv"; }
chain_log () { echo "$RESULTS/$1/${2}_chain_${3}_log.txt"; }
throttle () { while [ "$(jobs -rp | wc -l)" -ge "${1:-$MAX_JOBS}" ]; do wait -n 2>/dev/null || sleep 2; done; }
