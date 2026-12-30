suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: simulation_summary.R <simulation_study_dir> <output_prefix>")
simDir <- args[1L]
prefix <- args[2L]
nBins <- 10L
if (!requireNamespace("bayesplot", quietly = TRUE)) stop("the bayesplot package is required for the gamma uniformity test")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))
set.seed(burlSeed())
alpha <- 0.05
nGrid <- 200L
zGrid <- seq_len(nGrid) / nGrid

parseNameFull <- function(file) {
  b <- basename(file)
  m <- regmatches(b, regexec("^simulated_((?:runk_shared_|runk_)?)([0-9]+)_tips_([0-9]+)_traits_([0-9]+)_nimp_([0-9]+)_nobs_([0-9]+)_reps_(shared_)?", b, perl = TRUE))[[1L]]
  if (length(m) != 8L) return(NULL)
  data.frame(arm = if (grepl("shared", m[2L]) || m[8L] == "shared_") "shared" else "full", rank_test = grepl("^runk_", m[2L]),
             truth = if (m[2L] == "runk_shared_") "shared" else "tip-specific",
             ntips = as.integer(m[3L]), ntraits = as.integer(m[4L]), nimp = as.integer(m[5L]), nobs = as.integer(m[6L]),
             stringsAsFactors = FALSE)
}

numReps <- function(file) {
  m <- regmatches(basename(file), regexec("_([0-9]+)_reps_", basename(file)))[[1L]]
  if (length(m) == 2L) as.integer(m[2L]) else NA_integer_
}

readCoverage <- function(file) {
  lines <- readLines(file, warn = FALSE)
  counts <- regmatches(lines, regexec("^(.+?):\\s+([0-9]+)/([0-9]+)\\s*\\|\\s*\\(([^)]*)\\)\\s*$", lines))
  counts <- counts[lengths(counts) == 5L]
  rep <- regmatches(lines, regexec("^(.+?):\\s+(\\S+) \\+/- (\\S+)\\s*$", lines))
  rep <- rep[lengths(rep) == 4L]
  q <- vapply(counts, `[`, "", 2L)
  out <- data.frame(quantity = q, covered = as.numeric(vapply(counts, `[`, "", 3L)), total = as.numeric(vapply(counts, `[`, "", 4L)), stringsAsFactors = FALSE)
  out$proportion <- ifelse(out$total > 0, out$covered / out$total, NA_real_)
  rq <- vapply(rep, `[`, "", 2L)
  out$rep_mean <- suppressWarnings(as.numeric(vapply(rep, `[`, "", 3L)))[match(out$quantity, rq)]
  out$rep_se <- suppressWarnings(as.numeric(vapply(rep, `[`, "", 4L)))[match(out$quantity, rq)]
  out
}

covFiles <- list.files(simDir, pattern = "CoverageResults\\.txt$", full.names = TRUE)
covRows <- list()
for (f in covFiles) {
  cfg <- parseNameFull(f)
  if (is.null(cfg)) next
  cv <- readCoverage(f)
  if (nrow(cv) == 0L) next
  cfg$nreps <- numReps(f)
  covRows[[f]] <- cbind(cfg[rep(1L, nrow(cv)), ], cv, row.names = NULL)
}
if (length(covRows) == 0L) stop("no coverage result files found in ", simDir)
coverage <- do.call(rbind, covRows)
rownames(coverage) <- NULL
coverage <- coverage[order(coverage$arm, coverage$rank_test, coverage$truth, coverage$ntips, coverage$ntraits, coverage$nimp, coverage$nobs, coverage$quantity), ]

short <- c("Total coverage" = "total", "Evolutionary VCV coverage" = "evo_vcv", "Evolutionary VCV scale (omega)" = "evo_omega",
           "Tip VCV coverage" = "tip_vcv", "Tip VCV scale (omega_i)" = "tip_omega", "Shared VCV coverage" = "shared_vcv",
           "Shared VCV scale (omega_w)" = "shared_omega", "Tip mean coverage" = "tip_mean", "Missing data coverage" = "missing")
coverage$short <- ifelse(coverage$quantity %in% names(short), short[coverage$quantity], coverage$quantity)

keys <- c("arm", "rank_test", "truth", "ntips", "ntraits", "nimp", "nobs", "nreps")
wide <- reshape(coverage[, c(keys, "short", "proportion")], idvar = keys, timevar = "short", direction = "wide")
names(wide) <- sub("^proportion\\.", "", names(wide))
wide <- wide[order(wide$arm, wide$rank_test, wide$truth, wide$ntips, wide$ntraits, wide$nimp, wide$nobs), ]

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
write.csv(coverage[, c(keys, "quantity", "covered", "total", "proportion", "rep_mean", "rep_se")], paste0(prefix, "_coverage_long.csv"), row.names = FALSE)
write.csv(wide, paste0(prefix, "_coverage_table.csv"), row.names = FALSE)

pairKeys <- c("ntips", "ntraits", "nimp", "nobs", "nreps", "quantity", "short")
cols <- c("proportion", "rep_mean", "rep_se")
cov <- coverage[!coverage$rank_test, ]
paired <- merge(cov[cov$arm == "full", c(pairKeys, cols)], cov[cov$arm == "shared", c(pairKeys, cols)], by = pairKeys, suffixes = c("_full", "_shared"))
if (nrow(paired) > 0L) {
  paired$loss_pooled <- paired$proportion_full - paired$proportion_shared
  paired$loss_rep_mean <- paired$rep_mean_full - paired$rep_mean_shared
  paired$loss_rep_se_upper_bound <- sqrt(paired$rep_se_full^2 + paired$rep_se_shared^2)
  paired <- paired[order(paired$ntips, paired$ntraits, paired$nimp, paired$nobs, paired$quantity), ]
  write.csv(paired, paste0(prefix, "_coverage_paired_loss.csv"), row.names = FALSE)
}

rankFiles <- list.files(simDir, pattern = "rank_uniform_test\\.csv$", full.names = TRUE)
groupOf <- function(label) {
  g <- sub("^t[0-9]+_mean_[0-9]+$", "tip_mean", label)
  g <- sub("^t[0-9]+_omega$", "tip_omega", g)
  sub("^t[0-9]+_vcv_trace$", "tip_vcv_trace", g)
}
gammaStat <- function(u) {
  N <- length(u)
  r <- findInterval(zGrid, sort(u))
  2 * min(pmin(pbinom(r, N, zGrid), pbinom(r - 1, N, zGrid, lower.tail = FALSE)))
}
gamma5Cache <- new.env()
gamma5 <- function(N) {
  key <- as.character(N)
  if (is.null(gamma5Cache[[key]])) gamma5Cache[[key]] <- bayesplot:::adjust_gamma(N = N, L = 1, K = nGrid, prob = 1 - alpha)
  gamma5Cache[[key]]
}

byParam <- list()
byGroup <- list()
byConfig <- list()
hists <- list()
for (f in rankFiles) {
  cfg <- parseNameFull(sub("rank_uniform_test\\.csv$", "CoverageResults.txt", f))
  if (is.null(cfg)) next
  d <- fread(f)
  stopifnot(all(d$normalized_rank >= 0), all(d$normalized_rank <= 1))
  d[, u := normalized_rank]
  d[, group := groupOf(parameter_label)]
  per <- d[, list(n = .N, mean_u = mean(u), sd_u = sd(u), gamma = gammaStat(u)), by = .(parameter_label, group)]
  per[, gamma_5 := vapply(n, gamma5, 0)]
  per[, log_ratio := log(gamma / gamma_5)]
  per[, reject := log_ratio < 0]
  grp <- merge(d[, list(n = .N, mean_u = mean(u), sd_u = sd(u)), by = group],
               per[, list(n_parameters = .N, n_rejected = sum(reject), min_log_ratio = min(log_ratio)), by = group], by = "group")
  nRep <- length(unique(d$replicate_id))
  key <- sub("rank_uniform_test\\.csv$", "", basename(f))
  byParam[[key]] <- cbind(cfg[rep(1L, nrow(per)), ], as.data.frame(per), row.names = NULL)
  byGroup[[key]] <- cbind(cfg[rep(1L, nrow(grp)), ], as.data.frame(grp), row.names = NULL)
  byConfig[[key]] <- cbind(cfg, data.frame(
    n_parameters = nrow(per), n_replicates = nRep, gamma_5 = gamma5(nRep),
    n_rejected = sum(per$reject), min_log_ratio = min(per$log_ratio)))
  cat(sprintf("%s: gamma_5 = %.4e (N = %d, K = %d, prob = %.2f); %d / %d parameters reject uniformity at the %.0f%% level\n",
              key, gamma5(nRep), nRep, nGrid, 1 - alpha, sum(per$reject), nrow(per), 100 * alpha))
  hists[[key]] <- d
}
if (length(byParam) > 0L) {
  write.csv(do.call(rbind, byParam), paste0(prefix, "_sbc_by_parameter.csv"), row.names = FALSE)
  write.csv(do.call(rbind, byGroup), paste0(prefix, "_sbc_by_group.csv"), row.names = FALSE)
  write.csv(do.call(rbind, byConfig), paste0(prefix, "_sbc_by_config.csv"), row.names = FALSE)
  pdf(paste0(prefix, "_sbc_histograms.pdf"), width = 11, height = 6)
  for (key in names(hists)) {
    d <- hists[[key]]
    groups <- unique(d$group)
    par(mfrow = c(2, ceiling(length(groups) / 2)), mar = c(4, 4, 3, 1))
    for (g in groups) {
      u <- d[group == g, u]
      counts <- tabulate(pmin(floor(u * nBins) + 1L, nBins), nbins = nBins)
      barplot(counts / length(u), names.arg = sprintf("%.1f", seq(0.05, 0.95, length.out = nBins)), col = "#9ECAE1", border = NA,
              main = paste0(g, " (n = ", length(u), ")"), xlab = "normalised rank", ylab = "fraction", cex.main = 0.9, ylim = c(0, max(0.2, 1.3 * max(counts / length(u)))))
      abline(h = 1 / nBins, lty = 2, col = "#B2182B")
    }
    mtext(key, outer = TRUE, line = -1.2, cex = 0.7)
  }
  invisible(dev.off())
}

message("----------------------------------------")
message("Coverage tables: ", paste0(prefix, "_coverage_table.csv"), " and ", paste0(prefix, "_coverage_long.csv"))
if (nrow(paired) > 0L) message("Shared-VCV arm of the coverage study = the shared model fitted to the same taxon-specific data sets as the full model; loss = full minus shared coverage: ", paste0(prefix, "_coverage_paired_loss.csv"))
if (length(byParam) > 0L) message("Rank-uniformity (SBC) tables: ", paste0(prefix, "_sbc_by_config.csv"), ", _sbc_by_group.csv, _sbc_by_parameter.csv")
message("Normalised rank u = normalized_rank; uniformity tested per parameter with the gamma statistic (", nGrid, " evaluation points) against gamma_5 from bayesplot adjust_gamma at prob ", 1 - alpha, "; a parameter rejects uniformity when log(gamma / gamma_5) < 0")
message("----------------------------------------")
