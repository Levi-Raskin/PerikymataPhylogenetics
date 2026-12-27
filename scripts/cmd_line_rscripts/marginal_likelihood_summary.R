source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: marginal_likelihood_summary.R <model_comparison_dir> <output_prefix>")
dir <- args[1L]
prefix <- args[2L]

logs <- list.files(dir, pattern = "_chain_[0-9]+_log\\.txt$", recursive = TRUE, full.names = TRUE)
logs <- logs[!grepl("model_comparison", logs, fixed = TRUE)]
if (length(logs) == 0L) stop("no chain log files (<stem>_chain_<k>_log.txt) found under ", dir)

rows <- lapply(logs, function(f) {
  m <- regmatches(basename(f), regexec("^(.*)_chain_([0-9]+)_log\\.txt$", basename(f)))[[1L]]
  if (length(m) != 3L) return(NULL)
  v <- readMarginalLikelihood(f)
  if (!is.finite(v[["lnML"]])) return(NULL)
  shared <- grepl("_shared$", m[2L])
  data.frame(dataset = sub("_shared$", "", m[2L]), model = if (shared) "shared" else "tip", rep = as.integer(m[3L]), lnML = v[["lnML"]], mc_se = v[["se"]], stringsAsFactors = FALSE)
})
runs <- do.call(rbind, rows)
runs <- runs[order(runs$dataset, runs$model, runs$rep), ]
rownames(runs) <- NULL
done <- runs[is.finite(runs$lnML), ]
if (nrow(done) == 0L) stop("none of the chains reported a marginal likelihood")

byModel <- do.call(rbind, lapply(split(done, list(done$dataset, done$model), drop = TRUE), function(d) {
  R <- nrow(d)
  seBetween <- if (R >= 2L) sd(d$lnML) / sqrt(R) else NA_real_
  seReported <- if (all(is.finite(d$mc_se))) sqrt(sum(d$mc_se^2)) / R else NA_real_
  se <- max(c(seBetween, seReported), na.rm = TRUE)
  data.frame(dataset = d$dataset[1L], model = d$model[1L], n_runs = R, lnML = mean(d$lnML),
             se_between_runs = seBetween, se_reported = seReported, se = if (is.finite(se)) se else NA_real_, stringsAsFactors = FALSE)
}))
rownames(byModel) <- NULL

verdict <- function(lnBF, se) {
  a <- abs(lnBF)
  strength <- if (a < 1) "not worth more than a mention" else if (a < 3) "positive" else if (a < 5) "strong" else "very strong"
  noisy <- is.finite(se) && a < 2 * se
  paste0(if (lnBF > 0) "tip-specific" else "shared", ": ", strength, if (noisy) " (within 2 Monte Carlo SE of zero)" else "")
}

cmp <- do.call(rbind, lapply(split(byModel, byModel$dataset), function(d) {
  if (!all(c("tip", "shared") %in% d$model)) return(NULL)
  t <- d[d$model == "tip", ]
  s <- d[d$model == "shared", ]
  lnBF <- t$lnML - s$lnML
  se <- sqrt(t$se^2 + s$se^2)
  data.frame(dataset = t$dataset, lnML_tip = t$lnML, se_tip = t$se, lnML_shared = s$lnML, se_shared = s$se,
             ln_BF_tip_vs_shared = lnBF, se = se, z = lnBF / se, verdict = verdict(lnBF, se), stringsAsFactors = FALSE)
}))
if (!is.null(cmp)) rownames(cmp) <- NULL

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
write.csv(runs, paste0(prefix, "_runs.csv"), row.names = FALSE)
write.csv(byModel, paste0(prefix, "_by_model.csv"), row.names = FALSE)
if (!is.null(cmp)) write.csv(cmp, paste0(prefix, "_comparison.csv"), row.names = FALSE)

message("----------------------------------------")
if (!is.null(cmp)) print(format(cmp[, c("dataset", "lnML_tip", "lnML_shared", "ln_BF_tip_vs_shared", "se", "verdict")], digits = 6), row.names = FALSE)
message("ln BF = log marginal likelihood of the tip-specific model minus that of the shared model; positive favours tip-specific")
message("se of each model's log marginal likelihood = the larger of the between-run SE and the SE BURL reports (batch means) for the runs")
message("----------------------------------------")
