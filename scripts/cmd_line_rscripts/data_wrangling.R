source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "burl_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: data_wrangling.R <output.RDS> <chain1_Outfile.tsv> [more chains]")
output <- args[1L]
files <- args[-1L]

info <- parseVcvColumns(traceHeader(files[1L]))
posterior <- pooledTrace(files, select = info$col)

vcv_list <- buildVcvList(posterior, info)

message("Matrices found in the posterior: ", paste(names(vcv_list), collapse = ", "))
message("Traits: ", paste(attr(vcv_list, "traits"), collapse = ", "))
message("Pooled ", length(files), " chains: ", nrow(posterior), " samples after burn-in")
saveRDS(vcv_list, output)

message("----------------------------------------")
message(paste0("VCV list processing finished for: ", paste(basename(files), collapse = ", ")))
message("----------------------------------------")
