source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: prior_posterior_overlays.R <output_prefix> <chain1_Outfile.tsv> [more chains]")
prefix <- args[1L]
files <- args[-1L]

nPrior <- as.integer(Sys.getenv("BURL_N_PRIOR", "100000"))
RNGkind("L'Ecuyer-CMRG")
set.seed(burlSeed())

hdr <- traceHeader(files[1L])
omegaCols <- grep("_omega$", hdr, value = TRUE)
shapeCol <- intersect("intra_omega_shape", hdr)
if (length(omegaCols) == 0L) stop("no omega columns found in the trace header")
dat <- pooledTrace(files, select = c(omegaCols, shapeCol))

label <- function(col) if (col == "evo_omega") "evolutionary" else if (col == "intra_omega") "shared" else sub("_omega$", "", col)
kindOf <- function(col) if (col == "evo_omega") "evolutionary omega" else if (col == "intra_omega") "shared intraspecific omega" else "taxon omega"

aPost <- if (length(shapeCol) == 1L) dat[[shapeCol]] else NULL
priorA <- sample(priorShapeGrid, nPrior, replace = TRUE)
priorOmegaIntra <- rgamma(nPrior, shape = priorA, rate = priorA)
priorOmegaEvo <- rgamma(nPrior, shape = 1, rate = 1)
predOmega <- if (!is.null(aPost)) {
  aDraw <- sample(aPost, nPrior, replace = TRUE)
  rgamma(nPrior, shape = aDraw, rate = aDraw)
} else NULL

overlap <- function(x, y) {
  lx <- log(x); ly <- log(y)
  rng <- quantile(c(lx, ly), c(0.001, 0.999), names = FALSE)
  br <- seq(rng[1L], rng[2L], length.out = 101L)
  hx <- hist(pmin(pmax(lx, rng[1L]), rng[2L]), breaks = br, plot = FALSE)$counts / length(lx)
  hy <- hist(pmin(pmax(ly, rng[1L]), rng[2L]), breaks = br, plot = FALSE)$counts / length(ly)
  sum(pmin(hx, hy))
}

rows <- list()
for (col in omegaCols) {
  post <- dat[[col]]
  pri <- if (col == "evo_omega") priorOmegaEvo else priorOmegaIntra
  qp <- quantileSummary(post)
  qr <- quantileSummary(pri)
  rows[[col]] <- data.frame(
    parameter = label(col), kind = kindOf(col),
    post_lo = qp[1L], post_median = qp[2L], post_hi = qp[3L],
    prior_lo = qr[1L], prior_median = qr[2L], prior_hi = qr[3L],
    post_sd_log = sd(log(post)), prior_sd_log = sd(log(pri)),
    contraction = 1 - var(log(post)) / var(log(pri)),
    overlap = overlap(post, pri),
    n_post = length(post), n_prior = nPrior, stringsAsFactors = FALSE)
}
if (!is.null(predOmega)) {
  qn <- quantileSummary(predOmega)
  qr <- quantileSummary(priorOmegaIntra)
  rows[["predictive"]] <- data.frame(
    parameter = "new taxon (posterior predictive)", kind = "predictive omega",
    post_lo = qn[1L], post_median = qn[2L], post_hi = qn[3L],
    prior_lo = qr[1L], prior_median = qr[2L], prior_hi = qr[3L],
    post_sd_log = sd(log(predOmega)), prior_sd_log = sd(log(priorOmegaIntra)),
    contraction = 1 - var(log(predOmega)) / var(log(priorOmegaIntra)),
    overlap = overlap(predOmega, priorOmegaIntra),
    n_post = length(predOmega), n_prior = nPrior, stringsAsFactors = FALSE)
}
omegaTable <- do.call(rbind, rows)
rownames(omegaTable) <- NULL

shapeTable <- NULL
if (!is.null(aPost)) {
  idx <- vapply(aPost, function(a) which.min(abs(log(priorShapeGrid) - log(a))), 1L)
  mass <- tabulate(idx, nbins = length(priorShapeGrid)) / length(idx)
  shapeTable <- data.frame(grid_index = seq_along(priorShapeGrid), a = priorShapeGrid,
                           prior_mass = 1 / length(priorShapeGrid), post_mass = mass)
  qa <- quantileSummary(aPost)
  summaryA <- data.frame(
    parameter = "a", kind = "shape a",
    post_lo = qa[1L], post_median = qa[2L], post_hi = qa[3L],
    prior_lo = quantileSummary(priorA)[1L], prior_median = quantileSummary(priorA)[2L], prior_hi = quantileSummary(priorA)[3L],
    post_sd_log = sd(log(aPost)), prior_sd_log = sd(log(priorShapeGrid)),
    contraction = 1 - var(log(aPost)) / var(log(priorShapeGrid)),
    overlap = sum(pmin(mass, 1 / length(priorShapeGrid))),
    n_post = length(aPost), n_prior = length(priorShapeGrid), stringsAsFactors = FALSE)
  omegaTable <- rbind(summaryA, omegaTable)
  write.csv(shapeTable, paste0(prefix, "_shape_grid.csv"), row.names = FALSE)
}
write.csv(omegaTable, paste0(prefix, "_summary.csv"), row.names = FALSE)

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
pdf(paste0(prefix, "_overlays.pdf"), width = 10, height = 7)
postCol <- "#B2182B"
priCol <- "#2166AC"
predCol <- "#4D9221"
densLog <- function(x, from, to) density(log10(x), from = from, to = to, n = 400L, bw = "SJ")
overlayPanel <- function(post, pri, main, pred = NULL, lims = NULL, clip = FALSE) {
  if (is.null(lims)) lims <- quantile(log10(c(post, pri)), c(0.002, 0.998), names = FALSE)
  dp <- densLog(post, lims[1L], lims[2L])
  dr <- densLog(pri, lims[1L], lims[2L])
  dn <- if (!is.null(pred)) densLog(pred, lims[1L], lims[2L]) else NULL
  top <- if (clip) 1.3 * max(dp$y, dn$y) else max(dp$y, dr$y, dn$y)
  plot(dr$x, dr$y, type = "l", lwd = 2, col = priCol, xlab = expression(log[10]~omega), ylab = "density",
       main = main, xlim = lims, ylim = c(0, top), cex.main = 0.9)
  lines(dp$x, dp$y, lwd = 2, col = postCol)
  if (!is.null(dn)) lines(dn$x, dn$y, lwd = 2, lty = 2, col = predCol)
}
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3, 1))
if (!is.null(aPost)) {
  w <- rbind(prior = shapeTable$prior_mass, posterior = shapeTable$post_mass)
  barplot(w, beside = TRUE, names.arg = signif(priorShapeGrid, 2), col = c(priCol, postCol), border = NA,
          xlab = "a (48-point grid)", ylab = "probability", main = "Shape a: prior vs posterior", cex.names = 0.6, las = 2)
  legend("topright", c("prior", "posterior"), fill = c(priCol, postCol), bty = "n")
} else {
  plot.new()
}
if ("evo_omega" %in% omegaCols) {
  overlayPanel(dat$evo_omega, priorOmegaEvo, "Evolutionary omega")
  legend("topleft", c("prior", "posterior"), col = c(priCol, postCol), lwd = 2, bty = "n")
} else {
  plot.new()
}
taxCols <- setdiff(omegaCols, "evo_omega")
if (length(taxCols) > 0L) {
  perPage <- 9L
  pages <- split(taxCols, ceiling(seq_along(taxCols) / perPage))
  taxLims <- quantile(log10(unlist(dat[taxCols])), c(0.001, 0.999), names = FALSE) + c(-0.4, 0.4)
  for (pg in pages) {
    par(mfrow = c(3, 3), mar = c(4.2, 4.2, 3, 1))
    for (col in pg) overlayPanel(dat[[col]], priorOmegaIntra, label(col), predOmega, lims = taxLims, clip = TRUE)
    plot.new()
    legend("center", c("prior, marginal over a (clipped)", "posterior", if (!is.null(predOmega)) "posterior predictive, new taxon"),
           col = c(priCol, postCol, if (!is.null(predOmega)) predCol), lwd = 2, lty = c(1, 1, if (!is.null(predOmega)) 2), bty = "n")
  }
}
invisible(dev.off())

message("----------------------------------------")
message("Contraction (Schad et al. 2021) = 1 - Var(log parameter | data) / Var(log parameter | prior); 1 is fully informed by the data, 0 is no learning; overlap = shared probability mass of prior and posterior")
message("Prior and posterior overlays written to ", paste0(prefix, "_overlays.pdf"))
message("----------------------------------------")
