library(parallel)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: eigenvalue_contraction.R <output_prefix> <chain1_Outfile.tsv> [more chains]")
prefix <- args[1L]
files <- args[-1L]

nPrior <- as.integer(Sys.getenv("BURL_N_PRIOR", "50000"))
maxFrechet <- as.integer(Sys.getenv("BURL_FRECHET_DRAWS", "5000"))
RNGkind("L'Ecuyer-CMRG")
set.seed(burlSeed())

info <- parseVcvColumns(traceHeader(files[1L]))
dat <- pooledTrace(files, select = info$col)
vcvList <- buildVcvList(dat, info)
traits <- attr(vcvList, "traits")
p <- length(traits)
nu <- p + priorDofOffset
hasTaxa <- any(names(vcvList) != "evolutionary")

spdFun <- function(S, f) {
  e <- eigen(S, symmetric = TRUE)
  out <- e$vectors %*% (f(e$values) * t(e$vectors))
  (out + t(out)) / 2
}

tangentMean <- function(mats, M) {
  Mih <- spdFun(M, function(x) 1 / sqrt(x))
  acc <- matrix(0, p, p)
  cost <- 0
  for (S in mats) {
    A <- Mih %*% S %*% Mih
    e <- eigen((A + t(A)) / 2, symmetric = TRUE)
    lg <- log(pmax(e$values, .Machine$double.xmin))
    acc <- acc + e$vectors %*% (lg * t(e$vectors))
    cost <- cost + sum(lg^2)
  }
  list(T = acc / length(mats), cost = cost / length(mats))
}

frechetSd <- function(mats) {
  keep <- unique(round(seq(1, length(mats), length.out = min(length(mats), maxFrechet))))
  mats <- mats[keep]
  M <- Reduce(`+`, mats) / length(mats)
  cur <- tangentMean(mats, M)
  for (it in seq_len(200L)) {
    if (sqrt(sum(cur$T^2)) < 1e-9 * (1 + sqrt(cur$cost))) break
    Mh <- spdFun(M, sqrt)
    step <- 1
    repeat {
      Mnew <- Mh %*% spdFun(step * cur$T, exp) %*% Mh
      Mnew <- (Mnew + t(Mnew)) / 2
      nxt <- tangentMean(mats, Mnew)
      if (nxt$cost <= cur$cost || step < 1e-6) break
      step <- step / 2
    }
    M <- Mnew
    cur <- nxt
  }
  sqrt(cur$cost)
}

q <- function(x, pr) as.numeric(quantile(x, pr, names = FALSE))

summarise <- function(mats) {
  ev <- sortedEigen(mats)
  lev <- log(pmax(ev, .Machine$double.xmin))
  list(
    median = apply(ev, 2L, median), lo = apply(ev, 2L, q, 0.025), hi = apply(ev, 2L, q, 0.975),
    sdLog = apply(lev, 2L, sd), widthLog = apply(lev, 2L, function(x) q(x, 0.975) - q(x, 0.025))
  )
}

message("Drawing ", nPrior, " draws from the prior of each matrix type")
priorMats <- list(evolutionary = priorEvoDraws(nPrior, p))
if (hasTaxa) {
  s <- readPriorScale(files[1L])
  message("Intraspecific prior scale (pooled within-taxon variance): ", signif(s, 6))
  priorMats$intraspecific <- priorIntraDraws(nPrior, p, s)
}
priorSum <- lapply(priorMats, summarise)
priorFrechet <- lapply(priorMats, frechetSd)

rows <- list()
fr <- list()
for (nm in names(vcvList)) {
  pk <- if (nm == "evolutionary") "evolutionary" else "intraspecific"
  post <- summarise(vcvList[[nm]])
  pri <- priorSum[[pk]]
  rows[[nm]] <- data.frame(
    matrix = nm, prior = pk, eigenvalue = seq_len(p),
    post_median = post$median, post_lo = post$lo, post_hi = post$hi,
    prior_median = pri$median, prior_lo = pri$lo, prior_hi = pri$hi,
    post_sd_log = post$sdLog, prior_sd_log = pri$sdLog,
    contraction = post$sdLog / pri$sdLog,
    width_ratio = post$widthLog / pri$widthLog,
    n_post = length(vcvList[[nm]]), n_prior = nPrior,
    stringsAsFactors = FALSE
  )
  fsd <- frechetSd(vcvList[[nm]])
  fr[[nm]] <- data.frame(matrix = nm, prior = pk, post_frechet_sd = fsd, prior_frechet_sd = priorFrechet[[pk]],
                         frechet_contraction = fsd / priorFrechet[[pk]],
                         n_post = length(vcvList[[nm]]), n_prior = nPrior, stringsAsFactors = FALSE)
  message("  ", nm)
}

eig <- do.call(rbind, rows)
frechet <- do.call(rbind, fr)
rownames(eig) <- rownames(frechet) <- NULL

dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
write.csv(eig, paste0(prefix, "_eigenvalues.csv"), row.names = FALSE)
write.csv(frechet, paste0(prefix, "_frechet.csv"), row.names = FALSE)
saveRDS(list(eigenvalues = eig, frechet = frechet, traits = traits, chains = files,
             prior = list(n = nPrior, df = nu, shapeGrid = priorShapeGrid)), paste0(prefix, ".RDS"))

message("----------------------------------------")
message("Contraction = SD(log eigenvalue | data) / SD(log eigenvalue | prior); eigenvalue 1 is the largest")
message("Frechet contraction = Frechet SD of the posterior / Frechet SD of the prior (affine-invariant metric)")
message("Eigenvalue contraction finished for: ", paste(basename(files), collapse = ", "))
message("----------------------------------------")
