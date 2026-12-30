library(parallel)
suppressPackageStartupMessages(library(RiemBase))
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

frechetSd <- function(mats) {
  keep <- unique(round(seq(1, length(mats), length.out = min(length(mats), maxFrechet))))
  mats <- lapply(mats[keep], function(S) (S + t(S)) / 2)
  spd <- riemfactory(mats, name = "spd")
  fm <- rbase.mean(spd)$x
  d <- rbase.pdist2(spd, riemfactory(list(fm), name = "spd"))
  sqrt(mean(d^2))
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
    contraction = 1 - (post$sdLog / pri$sdLog)^2,
    width_ratio = post$widthLog / pri$widthLog,
    n_post = length(vcvList[[nm]]), n_prior = nPrior,
    stringsAsFactors = FALSE
  )
  fsd <- frechetSd(vcvList[[nm]])
  fr[[nm]] <- data.frame(matrix = nm, prior = pk, post_frechet_sd = fsd, prior_frechet_sd = priorFrechet[[pk]],
                         frechet_contraction = 1 - (fsd / priorFrechet[[pk]])^2,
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
message("Contraction (Schad et al. 2021) = 1 - Var(log eigenvalue | data) / Var(log eigenvalue | prior); eigenvalue 1 is the largest; 1 is fully informed by the data, 0 is no learning")
message("Frechet contraction = 1 - Frechet variance of the posterior / Frechet variance of the prior (RiemBase rbase.mean, affine-invariant metric; Frechet variance = mean squared distance to the Frechet mean)")
message("Eigenvalue contraction finished for: ", paste(basename(files), collapse = ", "))
message("----------------------------------------")
