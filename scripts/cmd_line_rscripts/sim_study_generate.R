source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "sim_study_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop("usage: sim_study_generate.R <outdir> <tip|shared> <ntips> <ntraits> <nobs> <seed>")
outdir <- args[1L]
truth <- args[2L]
n <- as.integer(args[3L])
d <- as.integer(args[4L])
m <- as.integer(args[5L])
seed <- as.integer(args[6L])
if (!truth %in% c("tip", "shared")) stop("truth must be tip or shared")
if (n > 32L) stop("this study is limited to 32 tips")
if (m < 2L) stop("need at least two specimens per taxon")

RNGkind("Mersenne-Twister")
set.seed(seed)

aTrue <- as.numeric(Sys.getenv("SIM_A_TRUE", "1"))
sigmaEvo <- truthSigmaEvo(Sys.getenv("SIM_MODEL_EVO", "corr"), d)
intra <- modelIntra(truth, n, d, aTrue)
sim <- simulateDataset(sigmaEvo, intra$sigma, n, m)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
writeLines(sim$newick, file.path(outdir, "tree.txt"))
write.csv(sim$raw, file.path(outdir, "raw.csv"), row.names = FALSE, quote = FALSE)
saveRDS(list(truth = truth, ntips = n, ntraits = d, nobs = m, seed = seed, traits = sim$traits, a = aTrue, lambda0 = intra$lambda0,
             sigma_evo = sigmaEvo, sigma_intra = intra$sigma, tip_means = sim$tipMeans), file.path(outdir, "truth.RDS"))
