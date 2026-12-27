library(parallel)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("usage: mcmc_convergence.R <output.RDS> <chain1_Outfile.tsv> <chain2_Outfile.tsv> [more chains]")
output <- args[1L]
files <- args[-1L]

chains <- readChains(files)
nchains <- length(chains)
ncyc <- min(vapply(chains, nrow, 1L))
parmnames <- setdiff(names(chains[[1L]]), "n")

diagnose <- function(nm) {
  mat <- vapply(chains, function(ch) ch[[nm]][seq_len(ncyc)], numeric(ncyc))
  c(rhat = posterior::rhat(mat), ess_bulk = posterior::ess_bulk(mat), ess_tail = posterior::ess_tail(mat))
}

res <- mclapply(parmnames, diagnose, mc.cores = burlCores())
bad <- vapply(res, function(x) !is.numeric(x) || length(x) != 3L, TRUE)
if (any(bad)) stop("diagnostics failed for: ", paste(head(parmnames[bad], 5L), collapse = ", "))
diag <- data.frame(parameter = parmnames, do.call(rbind, res), row.names = NULL)

rhat <- setNames(as.list(diag$rhat[diag$parameter != "lnL"]), diag$parameter[diag$parameter != "lnL"])
saveRDS(rhat, output)
write.csv(diag, sub("\\.RDS$", "_diagnostics.csv", output, ignore.case = TRUE), row.names = FALSE)

p <- diag[diag$parameter != "lnL", ]
message("----------------------------------------")
message(paste0("Rank-normalized split R-hat and ESS finished for ", nchains, " chains x ", ncyc, " post-burn-in samples"))
message("  chains: ", paste(basename(files), collapse = ", "))
message("  R-hat    mean ", signif(mean(p$rhat, na.rm = TRUE), 5), "  max ", signif(max(p$rhat, na.rm = TRUE), 5),
        "  parameters above 1.01: ", sum(p$rhat > 1.01, na.rm = TRUE), " of ", nrow(p))
message("  ESS bulk min ", round(min(p$ess_bulk, na.rm = TRUE)), "  ESS tail min ", round(min(p$ess_tail, na.rm = TRUE)),
        "  parameters with ESS below 400: ", sum(p$ess_bulk < 400 | p$ess_tail < 400, na.rm = TRUE))
message("  parameters without a diagnostic (constant): ", sum(!is.finite(p$rhat)))
message("  lnL R-hat ", signif(diag$rhat[diag$parameter == "lnL"], 5))
message("----------------------------------------")
