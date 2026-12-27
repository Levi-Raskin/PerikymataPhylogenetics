library(parallel)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: posterior_pred_draws.R <output_directory> <chain1_Outfile.tsv> [more chains]")
outdir <- args[1L]
files <- args[-1L]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

outNames <- c(Homo_sapiens = "hsPostPred.rds", Neanderthal = "neanderthalPostPred.rds",
              Pan_paniscus = "panpaniscusPostPred.rds", Pan_troglodytes = "pantroglodytesPostPred.rds",
              Gorilla_beringei = "gorrillaberingeiPostPred.rds", Gorilla_gorilla = "gorillagorillaPostPred.rds",
              Pongo_abelii = "pongoabeliiPostPred.rds", Pongo_pygmaeus = "pongopygmaeusPostPred.rds")

header <- traceHeader(files[1L])
info <- parseVcvColumns(header)
traits <- traitNames(info)
p <- length(traits)
taxa <- setdiff(unique(info$prefix), "evo")
taxa <- taxa[vapply(taxa, function(tx) all(paste0(tx, "_mean_", traits) %in% header), TRUE)]
if (length(taxa) == 0L) stop("no taxon-level means and VCVs found in the trace; nothing to draw")
taxa <- orderNames(taxa)

need <- unlist(lapply(taxa, function(tx) c(paste0(tx, "_mean_", traits), vcvColumnNames(tx, traits))))
posterior <- pooledTrace(files, select = need)
n <- nrow(posterior)
traitLabels <- gsub("_", " ", traits)

RNGkind("L'Ecuyer-CMRG")
set.seed(burlSeed())

drawTaxon <- function(tx) {
  mu <- as.matrix(posterior[, paste0(tx, "_mean_", traits), drop = FALSE])
  vc <- as.matrix(posterior[, vcvColumnNames(tx, traits), drop = FALSE])
  chunks <- split(seq_len(n), cut(seq_len(n), burlCores(), labels = FALSE))
  draws <- mclapply(chunks, function(idx) {
    t(vapply(idx, function(s) {
      Sigma <- matrix(vc[s, ], p, p, byrow = TRUE)
      Sigma <- (Sigma + t(Sigma)) / 2 + diag(1e-6, p)
      mu[s, ] + drop(t(chol(Sigma)) %*% rnorm(p))
    }, numeric(p)))
  }, mc.cores = burlCores())
  preds <- do.call(rbind, draws)
  df <- as.data.frame(preds)
  colnames(df) <- traitLabels
  df$species <- tx
  df
}

for (tx in taxa) {
  fname <- if (tx %in% names(outNames)) outNames[[tx]] else paste0(tolower(gsub("[^A-Za-z0-9]", "", tx)), "PostPred.rds")
  saveRDS(drawTaxon(tx), file.path(outdir, fname))
  message("  ", tx, " -> ", fname)
}

message("----------------------------------------")
message(paste0("Posterior pred draws finished for: ", paste(basename(files), collapse = ", ")))
message("----------------------------------------")
