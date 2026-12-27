source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("usage: sim_study_score.R <truth.RDS> <arm> <trace_Outfile.tsv> <out.csv>")
truth <- readRDS(args[1L])
arm <- args[2L]
traits <- truth$traits
d <- length(traits)
sigma <- truth$sigma_evo
cols <- vcvColumnNames("evo", traits)
tr <- readTrace(args[3L], select = cols)
S <- lapply(seq_len(nrow(tr)), function(i) matrix(as.numeric(tr[i, cols]), d, d, byrow = TRUE))
ns <- length(S)

ai <- vapply(S, affineDistance, numeric(1), B = sigma)
Sbar <- Reduce(`+`, S) / ns
trueLogEig <- log(eigen(sigma, symmetric = TRUE, only.values = TRUE)$values)
logEig <- t(vapply(S, function(M) log(eigen(M, symmetric = TRUE, only.values = TRUE)$values), numeric(d)))
medLogEig <- apply(logEig, 2L, median)
logdet <- vapply(S, function(M) as.numeric(determinant(M, logarithm = TRUE)$modulus), numeric(1))
trueLogdet <- as.numeric(determinant(sigma, logarithm = TRUE)$modulus)
traces <- vapply(S, function(M) sum(diag(M)), numeric(1))
toCorr <- function(M) M / sqrt(outer(diag(M), diag(M)))
corrBar <- Reduce(`+`, lapply(S, toCorr)) / ns
trueCorr <- toCorr(sigma)
off <- upper.tri(sigma)
elems <- which(upper.tri(sigma, diag = TRUE), arr.ind = TRUE)
elemCover <- mean(vapply(seq_len(nrow(elems)), function(k) {
  v <- vapply(S, function(M) M[elems[k, 1L], elems[k, 2L]], numeric(1))
  q <- quantile(v, c(0.025, 0.975), names = FALSE)
  truth$sigma_evo[elems[k, 1L], elems[k, 2L]] >= q[1L] && truth$sigma_evo[elems[k, 1L], elems[k, 2L]] <= q[2L]
}, logical(1)))
diagWidth <- mean(vapply(seq_len(d), function(k) {
  q <- quantile(vapply(S, function(M) M[k, k], numeric(1)), c(0.025, 0.975), names = FALSE)
  (q[2L] - q[1L]) / sigma[k, k]
}, numeric(1)))

row <- data.frame(
  study = truth$study, truth = truth$truth, arm = arm, ntips = truth$ntips, ntraits = d, nobs = truth$nobs, seed = truth$seed,
  n_samples = ns, ai_mean = mean(ai), ai_of_mean = affineDistance(Sbar, sigma),
  log_eig_rmse = sqrt(mean((medLogEig - trueLogEig)^2)), lead_log_eig_err = medLogEig[1L] - trueLogEig[1L],
  trail_log_eig_err = medLogEig[d] - trueLogEig[d], logdet_err = median(logdet) - trueLogdet,
  trace_ratio = median(traces) / sum(diag(sigma)), corr_rmse = sqrt(mean((corrBar[off] - trueCorr[off])^2)),
  elem_cover = elemCover, diag_width_rel = diagWidth, stringsAsFactors = FALSE)
write.csv(row, args[4L], row.names = FALSE)
