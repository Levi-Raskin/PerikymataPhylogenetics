source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: sim_study_summary.R <study_dir> <output_prefix>")
studyDir <- args[1L]
prefix <- args[2L]
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_

dirs <- list.dirs(studyDir, recursive = TRUE, full.names = TRUE)
dirs <- dirs[grepl("^mod_", basename(dirs)) & file.exists(file.path(dirs, "truth.RDS"))]
if (length(dirs) == 0L) stop("no model-recovery datasets found in ", studyDir)

lnML <- function(dir, model) {
  f <- file.path(dir, paste0(model, "_log.txt"))
  if (file.exists(f)) readMarginalLikelihood(f) else c(lnML = NA_real_, se = NA_real_)
}
runs <- do.call(rbind, lapply(dirs, function(dir) {
  tr <- readRDS(file.path(dir, "truth.RDS"))
  tip <- lnML(dir, "tip")
  shared <- lnML(dir, "shared")
  data.frame(dataset = basename(dir), truth = tr$truth, ntips = tr$ntips, ntraits = tr$ntraits, nobs = tr$nobs, a_true = tr$a,
             lnML_tip = tip[["lnML"]], se_tip = tip[["se"]], lnML_shared = shared[["lnML"]], se_shared = shared[["se"]], stringsAsFactors = FALSE)
}))
runs <- runs[is.finite(runs$lnML_tip) & is.finite(runs$lnML_shared), ]
if (nrow(runs) == 0L) stop("no dataset has both marginal likelihoods")

runs$ln_BF_tip_vs_shared <- runs$lnML_tip - runs$lnML_shared
runs$se <- sqrt(runs$se_tip^2 + runs$se_shared^2)
runs$chosen <- ifelse(runs$ln_BF_tip_vs_shared > 0, "tip", "shared")
runs$correct <- runs$chosen == runs$truth
runs$confident <- abs(runs$ln_BF_tip_vs_shared) > 1
write.csv(runs, paste0(prefix, "_model_recovery_runs.csv"), row.names = FALSE)

keys <- c("truth", "ntips", "ntraits", "nobs")
summ <- do.call(rbind, lapply(split(runs, runs[keys], drop = TRUE), function(g) {
  out <- g[1L, keys]
  out$n_datasets <- nrow(g)
  out$fraction_correct <- mean(g$correct)
  out$fraction_correct_se <- sqrt(mean(g$correct) * (1 - mean(g$correct)) / nrow(g))
  out$fraction_confident_correct <- mean(g$correct & g$confident)
  out$fraction_confident_wrong <- mean(!g$correct & g$confident)
  out$mean_ln_BF_tip_vs_shared <- mean(g$ln_BF_tip_vs_shared)
  out$ln_BF_se <- se(g$ln_BF_tip_vs_shared)
  out$mean_mc_se <- mean(g$se)
  out
}))
summ <- summ[order(summ$truth, summ$ntips, summ$ntraits, summ$nobs), ]
rownames(summ) <- NULL
write.csv(summ, paste0(prefix, "_model_recovery_summary.csv"), row.names = FALSE)
write.csv(as.data.frame(table(truth = runs$truth, chosen = runs$chosen)), paste0(prefix, "_model_recovery_confusion.csv"), row.names = FALSE)

message("Model recovery (rows: true model, columns: model with the larger log marginal likelihood)")
print(table(truth = runs$truth, chosen = runs$chosen))
message("----------------------------------------")
message("Study summaries written with prefix ", prefix)
message("ln BF = log marginal likelihood of the tip-specific model minus that of the shared model; positive favours tip-specific")
message("----------------------------------------")
