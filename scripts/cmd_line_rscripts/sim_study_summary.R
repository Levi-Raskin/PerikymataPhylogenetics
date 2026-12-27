source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: sim_study_summary.R <study_dir> <output_prefix>")
studyDir <- args[1L]
prefix <- args[2L]
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
armLevels <- c("full", "shared", "means")
armLabels <- c(full = "BURL (tip-specific)", shared = "BURL (shared intraspecific)", means = "fixed means")
armColors <- c(full = "#B2182B", shared = "#2166AC", means = "#4D9221")

scoreFiles <- list.files(studyDir, pattern = "^score_(full|shared|means)\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(scoreFiles) > 0L) {
  sc <- do.call(rbind, lapply(scoreFiles, function(f) {
    r <- read.csv(f, stringsAsFactors = FALSE)
    r$dataset <- basename(dirname(f))
    r
  }))
  sc$arm <- factor(sc$arm, armLevels)
  sc$d_over_n <- sc$ntraits / sc$ntips
  write.csv(sc, paste0(prefix, "_recovery_scores.csv"), row.names = FALSE)

  metrics <- c("ai_mean", "ai_of_mean", "log_eig_rmse", "lead_log_eig_err", "trail_log_eig_err", "logdet_err", "trace_ratio", "corr_rmse", "elem_cover", "diag_width_rel")
  keys <- c("truth", "ntips", "ntraits", "d_over_n", "nobs", "arm")
  grp <- split(sc, sc[keys], drop = TRUE)
  summ <- do.call(rbind, lapply(grp, function(g) {
    out <- g[1L, keys]
    out$n_datasets <- nrow(g)
    for (m in metrics) {
      out[[m]] <- mean(g[[m]])
      out[[paste0(m, "_se")]] <- se(g[[m]])
    }
    out
  }))
  summ <- summ[order(summ$truth, summ$ntips, summ$ntraits, summ$nobs, summ$arm), ]
  rownames(summ) <- NULL
  write.csv(summ, paste0(prefix, "_recovery_summary.csv"), row.names = FALSE)

  wide <- reshape(sc[, c("dataset", "truth", "ntips", "ntraits", "d_over_n", "nobs", "arm", "ai_mean", "log_eig_rmse", "corr_rmse")],
                  idvar = c("dataset", "truth", "ntips", "ntraits", "d_over_n", "nobs"), timevar = "arm", direction = "wide")
  pairCols <- function(a, b, metric) {
    ca <- paste0(metric, ".", a)
    cb <- paste0(metric, ".", b)
    if (!all(c(ca, cb) %in% names(wide))) return(NULL)
    wide[[ca]] - wide[[cb]]
  }
  diffs <- list()
  for (cmp in list(c("means", "full"), c("shared", "full"), c("means", "shared"))) {
    for (metric in c("ai_mean", "log_eig_rmse", "corr_rmse")) {
      v <- pairCols(cmp[1L], cmp[2L], metric)
      if (!is.null(v)) diffs[[length(diffs) + 1L]] <- cbind(wide[c("truth", "ntips", "ntraits", "d_over_n", "nobs")], comparison = paste(cmp, collapse = " minus "), metric = metric, difference = v)
    }
  }
  if (length(diffs) > 0L) {
    dd <- do.call(rbind, diffs)
    dd <- dd[is.finite(dd$difference), ]
    paired <- do.call(rbind, lapply(split(dd, dd[c("truth", "ntips", "ntraits", "nobs", "comparison", "metric")], drop = TRUE), function(g) {
      out <- g[1L, c("truth", "ntips", "ntraits", "d_over_n", "nobs", "comparison", "metric")]
      out$n_pairs <- nrow(g)
      out$mean_difference <- mean(g$difference)
      out$se <- se(g$difference)
      out
    }))
    rownames(paired) <- NULL
    write.csv(paired, paste0(prefix, "_recovery_paired_differences.csv"), row.names = FALSE)
  }

  pdf(paste0(prefix, "_recovery.pdf"), width = 11, height = 7.5)
  truths <- unique(summ$truth)
  ms <- sort(unique(summ$nobs))
  par(mfrow = c(length(truths), length(ms)), mar = c(5.5, 4.2, 3, 1))
  for (tr in truths) for (m in ms) {
    s <- summ[summ$truth == tr & summ$nobs == m, ]
    cells <- unique(s[order(s$ntips, s$ntraits), c("ntips", "ntraits")])
    cells$x <- seq_len(nrow(cells))
    s <- merge(s, cells, by = c("ntips", "ntraits"))
    ylim <- range(c(s$ai_mean - 2 * ifelse(is.na(s$ai_mean_se), 0, s$ai_mean_se), s$ai_mean + 2 * ifelse(is.na(s$ai_mean_se), 0, s$ai_mean_se)), na.rm = TRUE)
    plot(NA, xlim = c(0.5, nrow(cells) + 0.5), ylim = ylim, xaxt = "n", xlab = "", ylab = "posterior mean affine-invariant distance to truth",
         main = paste0(tr, ", ", m, " specimens per taxon"), cex.main = 0.9)
    axis(1, cells$x, paste0("n=", cells$ntips, "\nd=", cells$ntraits), cex.axis = 0.7, padj = 0.5)
    for (a in armLevels) {
      z <- s[s$arm == a, ]
      if (nrow(z) == 0L) next
      z <- z[order(z$x), ]
      lines(z$x, z$ai_mean, col = armColors[[a]], lwd = 2)
      points(z$x, z$ai_mean, col = armColors[[a]], pch = 19)
      ok <- is.finite(z$ai_mean_se)
      if (any(ok)) arrows(z$x[ok], z$ai_mean[ok] - z$ai_mean_se[ok], z$x[ok], z$ai_mean[ok] + z$ai_mean_se[ok], angle = 90, code = 3, length = 0.03, col = armColors[[a]])
    }
    if (tr == truths[1L] && m == ms[1L]) legend("topleft", armLabels[armLevels], col = armColors[armLevels], lwd = 2, pch = 19, bty = "n", cex = 0.8)
  }
  invisible(dev.off())
}

modDirs <- list.dirs(studyDir, recursive = TRUE, full.names = TRUE)
modDirs <- modDirs[grepl("^mod_", basename(modDirs)) & file.exists(file.path(modDirs, "truth.RDS"))]
if (length(modDirs) > 0L) {
  rows <- lapply(modDirs, function(dd) {
    tr <- readRDS(file.path(dd, "truth.RDS"))
    t <- if (file.exists(file.path(dd, "tip_log.txt"))) readMarginalLikelihood(file.path(dd, "tip_log.txt")) else c(lnML = NA_real_, se = NA_real_)
    s <- if (file.exists(file.path(dd, "shared_log.txt"))) readMarginalLikelihood(file.path(dd, "shared_log.txt")) else c(lnML = NA_real_, se = NA_real_)
    data.frame(dataset = basename(dd), truth = tr$truth, ntips = tr$ntips, ntraits = tr$ntraits, nobs = tr$nobs, a_true = tr$a,
               lnML_tip = t[["lnML"]], se_tip = t[["se"]], lnML_shared = s[["lnML"]], se_shared = s[["se"]], stringsAsFactors = FALSE)
  })
  mr <- do.call(rbind, rows)
  mr <- mr[is.finite(mr$lnML_tip) & is.finite(mr$lnML_shared), ]
  if (nrow(mr) > 0L) {
    mr$ln_BF_tip_vs_shared <- mr$lnML_tip - mr$lnML_shared
    mr$se <- sqrt(mr$se_tip^2 + mr$se_shared^2)
    mr$chosen <- ifelse(mr$ln_BF_tip_vs_shared > 0, "tip", "shared")
    mr$correct <- mr$chosen == mr$truth
    mr$confident <- abs(mr$ln_BF_tip_vs_shared) > 1
    write.csv(mr, paste0(prefix, "_model_recovery_runs.csv"), row.names = FALSE)
    keys <- c("truth", "ntips", "ntraits", "nobs")
    ms <- do.call(rbind, lapply(split(mr, mr[keys], drop = TRUE), function(g) {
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
    ms <- ms[order(ms$truth, ms$ntips, ms$ntraits, ms$nobs), ]
    rownames(ms) <- NULL
    write.csv(ms, paste0(prefix, "_model_recovery_summary.csv"), row.names = FALSE)
    conf <- as.data.frame(table(truth = mr$truth, chosen = mr$chosen))
    write.csv(conf, paste0(prefix, "_model_recovery_confusion.csv"), row.names = FALSE)
    message("Model recovery (rows: true model, columns: model with the larger log marginal likelihood)")
    print(table(truth = mr$truth, chosen = mr$chosen))
  }
}

message("----------------------------------------")
message("Study summaries written with prefix ", prefix)
message("ai_mean = posterior mean of the affine-invariant distance between the sampled Sigma_evo and the truth (0 is perfect)")
message("ln BF = log marginal likelihood of the tip-specific model minus that of the shared model; positive favours tip-specific")
message("----------------------------------------")
