source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "sim_study_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) stop("usage: sim_study_generate.R <outdir> <recovery|model> <truth> <ntips> <ntraits> <nobs> <seed>")
outdir <- args[1L]
study <- args[2L]
truth <- args[3L]
n <- as.integer(args[4L])
d <- as.integer(args[5L])
m <- as.integer(args[6L])
seed <- as.integer(args[7L])
if (n > 32L) stop("this study is limited to 32 tips")
if (m < 2L) stop("need at least two specimens per taxon")

RNGkind("Mersenne-Twister")
set.seed(seed)

if (study == "recovery") {
  parts <- strsplit(truth, "_", fixed = TRUE)[[1L]]
  if (length(parts) != 2L) stop("recovery truths are named <iso|corr|decay>_<shared|tip>, for example decay_tip")
  sigmaEvo <- truthSigmaEvo(parts[1L], d)
  intra <- truthIntra(parts[2L], n, d)
  extra <- list()
} else if (study == "model") {
  aTrue <- as.numeric(Sys.getenv("SIM_A_TRUE", "1"))
  sigmaEvo <- truthSigmaEvo(Sys.getenv("SIM_MODEL_EVO", "corr"), d)
  mi <- modelIntra(truth, n, d, aTrue)
  intra <- mi$sigma
  extra <- list(lambda0 = mi$lambda0, a = aTrue)
} else stop("study must be recovery or model")

sim <- simulateDataset(sigmaEvo, intra, n, m)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
writeLines(sim$newick, file.path(outdir, "tree.txt"))
write.csv(sim$raw, file.path(outdir, "raw.csv"), row.names = FALSE, quote = FALSE)
write.csv(sim$means, file.path(outdir, "means.csv"), row.names = FALSE, quote = FALSE)
saveRDS(c(list(study = study, truth = truth, ntips = n, ntraits = d, nobs = m, seed = seed, traits = sim$traits,
               sigma_evo = sigmaEvo, sigma_intra = intra, tip_means = sim$tipMeans), extra), file.path(outdir, "truth.RDS"))
