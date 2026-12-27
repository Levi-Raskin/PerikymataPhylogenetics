suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: simulation_summary.R <simulation_study_dir> <output_prefix>")
simDir <- args[1L]
prefix <- args[2L]
nBins <- 10L

armOf <- function(tag) {
  arms <- c(shared_ = "shared", runk_ = "full", runk_shared_ = "shared")
  if (tag == "") "full" else unname(arms[tag])
}

parseNameFull <- function(file) {
  b <- basename(file)
  m <- regmatches(b, regexec("^simulated_((?:runk_shared_|runk_|shared_)?)([0-9]+)_tips_([0-9]+)_traits_([0-9]+)_nimp_([0-9]+)_nobs_([0-9]+)_reps_", b, perl = TRUE))[[1L]]
  if (length(m) != 7L) return(NULL)
  data.frame(arm = armOf(m[2L]), rank_test = grepl("^runk_", m[2L]),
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
coverage <- coverage[order(coverage$arm, coverage$rank_test, coverage$ntips, coverage$ntraits, coverage$nimp, coverage$nobs, coverage$quantity), ]

short <- c("Total coverage" = "total", "Evolutionary VCV coverage" = "evo_vcv", "Evolutionary VCV scale (omega)" = "evo_omega",
           "Tip VCV coverage" = "tip_vcv", "Tip VCV scale (omega_i)" = "tip_omega", "Shared VCV coverage" = "shared_vcv",
           "Shared VCV scale (omega_w)" = "shared_omega", "Tip mean coverage" = "tip_mean", "Missing data coverage" = "missing")
coverage$short <- ifelse(coverage$quantity %in% names(short), short[coverage$quantity], coverage$quantity)

keys <- c("arm", "rank_test", "ntips", "ntraits", "nimp", "nobs", "nreps")
wide <- reshape(coverage[, c(keys, "short", "proportion")], idvar = keys, timevar = "short", direction = "wide")
names(wide) <- sub("^proportion\\.", "", names(wide))
wide <- wide[order(wide$arm, wide$rank_test, wide$ntips, wide$ntraits, wide$nimp, wide$nobs), ]

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
write.csv(coverage[, c(keys, "quantity", "covered", "total", "proportion", "rep_mean", "rep_se")], paste0(prefix, "_coverage_long.csv"), row.names = FALSE)
write.csv(wide, paste0(prefix, "_coverage_table.csv"), row.names = FALSE)

rankFiles <- list.files(simDir, pattern = "rank_uniform_test\\.csv$", full.names = TRUE)
groupOf <- function(label) {
  g <- sub("^t[0-9]+_mean_[0-9]+$", "tip_mean", label)
  g <- sub("^t[0-9]+_omega$", "tip_omega", g)
  sub("^t[0-9]+_vcv_trace$", "tip_vcv_trace", g)
}
uniformP <- function(u) {
  if (length(u) < 20L) return(c(ks = NA_real_, chisq = NA_real_))
  ks <- suppressWarnings(ks.test(u, "punif", exact = FALSE)$p.value)
  counts <- tabulate(pmin(floor(u * nBins) + 1L, nBins), nbins = nBins)
  c(ks = ks, chisq = suppressWarnings(chisq.test(counts)$p.value))
}

byParam <- list()
byGroup <- list()
byConfig <- list()
hists <- list()
for (f in rankFiles) {
  cfg <- parseNameFull(sub("rank_uniform_test\\.csv$", "CoverageResults.txt", f))
  if (is.null(cfg)) next
  d <- fread(f)
  d[, u := (rank + 0.5) / (L + 1)]
  d[, group := groupOf(parameter_label)]
  per <- d[, {
    p <- uniformP(u)
    list(n = .N, mean_u = mean(u), sd_u = sd(u), ks_p = p[["ks"]], chisq_p = p[["chisq"]])
  }, by = .(parameter_label, group)]
  per[, ks_p_bh := p.adjust(ks_p, "BH")]
  per[, chisq_p_bh := p.adjust(chisq_p, "BH")]
  grp <- d[, {
    p <- uniformP(u)
    list(n = .N, mean_u = mean(u), sd_u = sd(u), ks_p = p[["ks"]], chisq_p = p[["chisq"]])
  }, by = group]
  key <- sub("rank_uniform_test\\.csv$", "", basename(f))
  byParam[[key]] <- cbind(cfg[rep(1L, nrow(per)), ], as.data.frame(per), row.names = NULL)
  byGroup[[key]] <- cbind(cfg[rep(1L, nrow(grp)), ], as.data.frame(grp), row.names = NULL)
  byConfig[[key]] <- cbind(cfg, data.frame(
    n_parameters = nrow(per), n_replicates = length(unique(d$replicate_id)),
    n_flagged_ks = sum(per$ks_p_bh < 0.05, na.rm = TRUE), n_flagged_chisq = sum(per$chisq_p_bh < 0.05, na.rm = TRUE),
    min_ks_p_bh = suppressWarnings(min(per$ks_p_bh, na.rm = TRUE)), min_chisq_p_bh = suppressWarnings(min(per$chisq_p_bh, na.rm = TRUE))))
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
if (length(byParam) > 0L) message("Rank-uniformity (SBC) tables: ", paste0(prefix, "_sbc_by_config.csv"), ", _sbc_by_group.csv, _sbc_by_parameter.csv")
message("Normalised rank u = (rank + 0.5) / (L + 1); uniformity tested with Kolmogorov-Smirnov and a ", nBins, "-bin chi-square; p-values adjusted by Benjamini-Hochberg within each configuration")
message("----------------------------------------")
