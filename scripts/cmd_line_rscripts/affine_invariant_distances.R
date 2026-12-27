source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: affine_invariant_distances.R <output_prefix> <chain1_Outfile.tsv> [more chains]")
prefix <- args[1L]
files <- args[-1L]

maxDraws <- as.integer(Sys.getenv("BURL_DISTANCE_DRAWS", "2000"))
nPrior <- as.integer(Sys.getenv("BURL_N_PRIOR_PAIRS", "5000"))
RNGkind("L'Ecuyer-CMRG")
set.seed(burlSeed())

info <- parseVcvColumns(traceHeader(files[1L]))
dat <- pooledTrace(files, select = info$col)
keep <- unique(round(seq(1, nrow(dat), length.out = min(nrow(dat), maxDraws))))
vcvList <- buildVcvList(dat[keep, , drop = FALSE], info)
traits <- attr(vcvList, "traits")
p <- length(traits)
nms <- names(vcvList)
if (length(nms) < 2L) stop("need at least two matrices to compute distances")
nDraws <- length(keep)

pairs <- t(combn(nms, 2L))
postDist <- apply(pairs, 1L, function(pr) {
  A <- vcvList[[pr[1L]]]
  B <- vcvList[[pr[2L]]]
  vapply(seq_len(nDraws), function(i) affineDistance(A[[i]], B[[i]]), numeric(1))
})
postDist <- matrix(postDist, nrow = nDraws)

hasIntra <- any(nms != "evolutionary")
s <- if (hasIntra) readPriorScale(files[1L]) else NA_real_
priorEvoIntra <- priorIntraIntra <- NULL
if (hasIntra) {
  e <- priorEvoDraws(nPrior, p)
  i1 <- priorIntraDraws(nPrior, p, s)
  priorEvoIntra <- vapply(seq_len(nPrior), function(i) affineDistance(e[[i]], i1[[i]]), numeric(1))
  pp <- priorIntraPairs(nPrior, p, s)
  priorIntraIntra <- vapply(seq_len(nPrior), function(i) affineDistance(pp$first[[i]], pp$second[[i]]), numeric(1))
}

rows <- lapply(seq_len(nrow(pairs)), function(k) {
  both <- all(pairs[k, ] != "evolutionary")
  ref <- if (both) priorIntraIntra else priorEvoIntra
  d <- postDist[, k]
  qp <- quantileSummary(d)
  qr <- quantileSummary(ref)
  data.frame(matrix_a = pairs[k, 1L], matrix_b = pairs[k, 2L],
             post_lo = qp[1L], post_median = qp[2L], post_hi = qp[3L],
             prior_lo = qr[1L], prior_median = qr[2L], prior_hi = qr[3L],
             prob_closer_than_prior_median = mean(d < qr[2L]),
             n_post = nDraws, n_prior = nPrior, stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)

med <- matrix(0, length(nms), length(nms), dimnames = list(nms, nms))
for (k in seq_len(nrow(tab))) med[tab$matrix_a[k], tab$matrix_b[k]] <- med[tab$matrix_b[k], tab$matrix_a[k]] <- tab$post_median[k]

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
write.csv(tab, paste0(prefix, "_pairwise.csv"), row.names = FALSE)
write.csv(med, paste0(prefix, "_median_matrix.csv"))
saveRDS(list(pairwise = tab, median = med, traits = traits, draws = nDraws, chains = files), paste0(prefix, ".RDS"))

pdf(paste0(prefix, "_heatmap.pdf"), width = 8, height = 7)
par(mar = c(8, 8, 3, 2))
n <- length(nms)
zmax <- max(med)
image(seq_len(n), seq_len(n), med[, n:1L], col = hcl.colors(50, "YlOrRd", rev = TRUE), zlim = c(0, zmax), axes = FALSE, xlab = "", ylab = "",
      main = "Posterior median affine-invariant distance")
axis(1, seq_len(n), nms, las = 2, cex.axis = 0.8)
axis(2, seq_len(n), rev(nms), las = 2, cex.axis = 0.8)
for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) text(i, n + 1L - j, sprintf("%.1f", med[i, j]), cex = 0.7)
box()
invisible(dev.off())

message("----------------------------------------")
message("Affine-invariant distance d(A,B) = sqrt(sum(log(eigenvalues of A^-1 B)^2)), computed for each posterior draw")
message("Prior reference: two independent prior draws (taxon-taxon pairs share the hyper-parameters)")
message("Distances for ", nrow(tab), " pairs from ", nDraws, " posterior draws written to ", paste0(prefix, "_pairwise.csv"))
message("----------------------------------------")
