suppressPackageStartupMessages(library(data.table))

burlCores <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("BURL_CORES", "4")))
  if (is.na(n) || n < 1L) 1L else n
}

burlBurnin <- function() {
  b <- suppressWarnings(as.numeric(Sys.getenv("BURL_BURNIN", "0.1")))
  if (is.na(b) || b < 0 || b >= 1) stop("BURL_BURNIN must be at least 0 and below 1")
  b
}

burlSeed <- function() {
  s <- suppressWarnings(as.integer(Sys.getenv("BURL_SEED", "1")))
  if (is.na(s)) 1L else s
}

checkTraceFiles <- function(files) {
  if (length(files) < 1L) stop("no trace files were given")
  missing <- files[!file.exists(files)]
  if (length(missing) > 0L) stop("trace file(s) not found: ", paste(missing, collapse = ", "))
  invisible(files)
}

traceHeader <- function(file) names(fread(file, nrows = 0))

readTrace <- function(file, select = NULL, burnin = burlBurnin()) {
  d <- fread(file, select = select, data.table = FALSE)
  n <- nrow(d)
  if (n < 10L) stop("trace file has fewer than 10 samples: ", file)
  d[(floor(burnin * n) + 1L):n, , drop = FALSE]
}

readChains <- function(files, select = NULL) {
  checkTraceFiles(files)
  hdr <- lapply(files, traceHeader)
  for (h in hdr[-1]) if (!identical(h, hdr[[1]])) stop("the trace files do not have the same columns")
  lapply(files, readTrace, select = select)
}

pooledTrace <- function(files, select = NULL) {
  as.data.frame(rbindlist(readChains(files, select = select)))
}

parseVcvColumns <- function(cols) {
  m <- regmatches(cols, regexec("^(.+)_vcv_\\(([^,]+),([^)]+)\\)$", cols))
  ok <- lengths(m) == 4L
  if (!any(ok)) stop("no variance-covariance columns (<name>_vcv_(trait,trait)) found in the trace header")
  m <- m[ok]
  data.frame(col = cols[ok],
             prefix = vapply(m, `[`, "", 2L),
             row = vapply(m, `[`, "", 3L),
             column = vapply(m, `[`, "", 4L),
             stringsAsFactors = FALSE)
}

traitNames <- function(info) {
  first <- info$prefix[1L]
  unique(info$row[info$prefix == first])
}

canonicalOrder <- c("evolutionary", "Pongo_abelii", "Pongo_pygmaeus", "Pan_troglodytes",
                    "Pan_paniscus", "Gorilla_beringei", "Gorilla_gorilla", "Homo_sapiens",
                    "Neanderthal")

vcvName <- function(prefix) if (prefix == "evo") "evolutionary" else prefix

orderNames <- function(nms) {
  known <- canonicalOrder[canonicalOrder %in% nms]
  c(known, sort(setdiff(nms, known)))
}

vcvColumnNames <- function(prefix, traits) {
  as.vector(t(outer(traits, traits, function(r, c) paste0(prefix, "_vcv_(", r, ",", c, ")"))))
}

buildVcvList <- function(dat, info) {
  traits <- traitNames(info)
  p <- length(traits)
  prefixes <- unique(info$prefix)
  out <- lapply(prefixes, function(pf) {
    cols <- vcvColumnNames(pf, traits)
    absent <- setdiff(cols, names(dat))
    if (length(absent) > 0L) stop("missing column(s) for ", pf, ": ", paste(head(absent, 3L), collapse = ", "))
    M <- as.matrix(dat[, cols, drop = FALSE])
    lapply(seq_len(nrow(M)), function(s) matrix(M[s, ], p, p, byrow = TRUE))
  })
  names(out) <- vapply(prefixes, vcvName, "")
  out <- out[orderNames(names(out))]
  attr(out, "traits") <- traits
  out
}

stemOfTrace <- function(file) sub("_Outfile\\.tsv$", "", file)

priorShapeGrid <- exp(seq(log(0.25), log(50), length.out = 48))
priorDofOffset <- 2

readPriorScale <- function(trace) {
  fromEnv <- suppressWarnings(as.numeric(Sys.getenv("BURL_PRIOR_SCALE", "")))
  if (is.finite(fromEnv) && fromEnv > 0) return(fromEnv)
  log <- paste0(stemOfTrace(trace), "_log.txt")
  if (!file.exists(log)) stop("log file not found: ", log, " (or set BURL_PRIOR_SCALE)")
  lines <- readLines(log)
  hit <- regmatches(lines, regexpr("pooled within-taxon variance = [0-9.eE+-]+", lines))
  if (length(hit) == 0L) stop("could not find the pooled within-taxon variance in ", log, " (or set BURL_PRIOR_SCALE)")
  as.numeric(sub(".*= ", "", hit[1L]))
}

rInvWishart <- function(psi, df) solve(rWishart(1L, df, solve(psi))[, , 1L])

priorEvoDraws <- function(n, p) {
  omega <- rgamma(n, shape = 1, rate = 1)
  lapply(omega, function(w) rInvWishart(w * diag(p), p + priorDofOffset))
}

priorIntraDraws <- function(n, p, s) {
  nu <- p + priorDofOffset
  a <- sample(priorShapeGrid, n, replace = TRUE)
  lambda <- rWishart(n, nu, (s / nu) * diag(p))
  lapply(seq_len(n), function(i) {
    w <- rgamma(1L, shape = a[i], rate = a[i])
    rInvWishart(w * lambda[, , i], nu)
  })
}

priorIntraPairs <- function(n, p, s) {
  nu <- p + priorDofOffset
  a <- sample(priorShapeGrid, n, replace = TRUE)
  lambda <- rWishart(n, nu, (s / nu) * diag(p))
  one <- function(i) {
    w <- rgamma(1L, shape = a[i], rate = a[i])
    rInvWishart(w * lambda[, , i], nu)
  }
  list(first = lapply(seq_len(n), one), second = lapply(seq_len(n), one))
}

sortedEigen <- function(mats, p = nrow(mats[[1L]])) {
  t(vapply(mats, function(S) eigen(S, symmetric = TRUE, only.values = TRUE)$values, numeric(p)))
}

affineDistance <- function(A, B) {
  L <- t(chol(A))
  M <- forwardsolve(L, B)
  M <- t(forwardsolve(L, t(M)))
  ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values
  sqrt(sum(log(pmax(ev, .Machine$double.xmin))^2))
}

quantileSummary <- function(x, probs = c(0.025, 0.5, 0.975)) as.numeric(quantile(x, probs, names = FALSE))

readMarginalLikelihood <- function(logFile) {
  lines <- readLines(logFile, warn = FALSE)
  ml <- regmatches(lines, regexec("^log Marginal Likelihood:\\s+(\\S+)", lines))
  ml <- ml[lengths(ml) == 2L]
  if (length(ml) == 0L) return(c(lnML = NA_real_, se = NA_real_))
  se <- regmatches(lines, regexec("^Marginal Likelihood MC std\\. error:\\s+(\\S+)", lines))
  se <- se[lengths(se) == 2L]
  c(lnML = as.numeric(ml[[1L]][2L]),
    se = if (length(se) > 0L) suppressWarnings(as.numeric(se[[1L]][2L])) else NA_real_)
}
