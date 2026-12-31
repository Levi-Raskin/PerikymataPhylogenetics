source("~/Documents/GitHub/PerikymataPhylogenetics/scripts/Setup.R")

# Rank uniform test -------------------------------------------------------
n_reps <- n_distinct(ranks$replicate_id)
alpha  <- 0.05
stopifnot(all(table(ranks$parameter_label) == n_reps))
stopifnot(all(ranks$normalized_rank >= 0), all(ranks$normalized_rank <= 1))

bin_width <- 0.05
expected_height <- function(n, bin_width) n * bin_width   # bar height under uniformity

K <- 200
z <- seq_len(K) / K

gamma_stat <- function(u, z) {
  N <- length(u)
  r <- findInterval(z, sort(u))                              # r_i = N * ECDF(z_i)
  2 * min(pmin(pbinom(r, N, z),                              # P(X <= r_i)
               pbinom(r - 1, N, z, lower.tail = FALSE)))     # P(X >= r_i)
}

g5 <- bayesplot:::adjust_gamma(N = n_reps, L = 1, K = K, prob = 1 - alpha)
cat(sprintf("gamma_5 = %.4e   (N = %d, K = %d, prob = %.2f)\n",
            g5, n_reps, K, 1 - alpha))

gam <- ranks %>%
  group_by(parameter_label) %>%
  summarise(gamma = gamma_stat(normalized_rank, z), .groups = "drop") %>%
  mutate(log_ratio = log(gamma / g5),
         reject    = log_ratio < 0)

print(arrange(gam, log_ratio), n = Inf)
cat(sprintf("\n%d / %d parameters reject uniformity at the %.0f%% level\n\n",
            sum(gam$reject), nrow(gam), 100 * alpha))



# Frechet variance table --------------------------------------------------
frechet_taxa <- c("Homo_sapiens", "Neanderthal", "Pan_paniscus", "Pan_troglodytes",
                  "Gorilla_beringei", "Gorilla_gorilla", "Pongo_abelii", "Pongo_pygmaeus")

frechet_cells <- function(ct, matrices) {
  v <- ct$frechet$post_frechet_sd[match(matrices, ct$frechet$matrix)]^2
  ifelse(is.na(v), "-", sprintf("%.2f", v))
}

frechet_row <- function(label, full, means) {
  cells <- c(frechet_cells(full, "evolutionary"), frechet_cells(means, "evolutionary"),
             frechet_cells(full, frechet_taxa))
  paste0(label, " & ", paste(cells, collapse = " & "), " \\\\")
}

cat(
  frechet_row("C\\textsubscript{1}", lc_contraction, lc_contraction_sm),
  "\\midrule",
  frechet_row("I\\textsuperscript{2}", ui2_contraction, ui2_contraction_sm),
  sep = "\n"
)


# Posterior predictive check ----------------------------------------------

set.seed(5)

n_reps      <- 10000
trait_names <- setdiff(names(lc_data), "genus")
trait_cols  <- gsub("\\.", " ", trait_names)
n_traits    <- length(trait_names)

postPredFiles <- c(
  Homo_sapiens     = "hsPostPred.rds",
  Neanderthal      = "neanderthalPostPred.rds",
  Pan_paniscus     = "panpaniscusPostPred.rds",
  Pan_troglodytes  = "pantroglodytesPostPred.rds",
  Gorilla_beringei = "gorrillaberingeiPostPred.rds",
  Gorilla_gorilla  = "gorillagorillaPostPred.rds",
  Pongo_abelii     = "pongoabeliiPostPred.rds",
  Pongo_pygmaeus   = "pongopygmaeusPostPred.rds"
)

replicate_stats <- function(tooth, obs) {
  taxa <- setNames(unique(obs$genus), unique(obs$genus))
  sims <- lapply(taxa, function(tx) {
    draws <- as.matrix(readRDS(paste0(input, tooth, "/posteriorPredictive/", postPredFiles[[tx]]))[, trait_cols])
    x <- as.matrix(obs[obs$genus == tx, trait_names])
    stats <- t(vapply(seq_len(n_reps), function(r) {
      y <- draws[sample(nrow(draws), nrow(x)), , drop = FALSE]
      y[is.na(x)] <- NA
      c(colMeans(y, na.rm = TRUE), apply(y, 2, sd, na.rm = TRUE))
    }, numeric(2 * n_traits)))
    list(means = `colnames<-`(stats[, 1:n_traits], trait_names),
         sd    = `colnames<-`(stats[, n_traits + 1:n_traits], trait_names))
  })
  list(means = lapply(sims, `[[`, "means"), sd = lapply(sims, `[[`, "sd"))
}

ppc_pvalues <- function(ppc, obs) {
  bind_rows(lapply(names(ppc$means), function(tx) {
    x <- as.matrix(obs[obs$genus == tx, trait_names])
    obs_stat <- list(mean = colMeans(x, na.rm = TRUE), sd = apply(x, 2, sd, na.rm = TRUE))
    bind_rows(lapply(names(obs_stat), function(st) {
      replicated <- if (st == "mean") ppc$means[[tx]] else ppc$sd[[tx]]
      tibble(taxon = tx, trait = trait_names, statistic = st,
             n_obs = colSums(!is.na(x)), observed = unname(obs_stat[[st]]),
             p_value = colMeans(sweep(replicated, 2, obs_stat[[st]], ">=")))
    }))
  }))
}

report_ppc <- function(pv, label) {
  evaluable <- filter(pv, !is.na(p_value))
  flagged   <- filter(evaluable, p_value < 0.05 | p_value > 0.95)
  cat(sprintf("\n%s: %d of %d p-values within [0.05, 0.95]\n", label,
              nrow(evaluable) - nrow(flagged), nrow(evaluable)))
  cat("not evaluable:\n");        print(as.data.frame(filter(pv, is.na(p_value))))
  cat("outside [0.05, 0.95]:\n"); print(as.data.frame(flagged))
}

lc_ppc  <- replicate_stats("lc",  lc_data)
ui2_ppc <- replicate_stats("ui2", ui2_data)

saveRDS(lc_ppc$means,  paste0(input, "lc/lc_posterior_predictive_check_means.RDS"))
saveRDS(lc_ppc$sd,     paste0(input, "lc/lc_posterior_predictive_check_sd.RDS"))
saveRDS(ui2_ppc$means, paste0(input, "ui2/ui2_posterior_predictive_check_means.RDS"))
saveRDS(ui2_ppc$sd,    paste0(input, "ui2/ui2_posterior_predictive_check_sd.RDS"))

lc_ppc_pvalues  <- ppc_pvalues(lc_ppc,  lc_data)
ui2_ppc_pvalues <- ppc_pvalues(ui2_ppc, ui2_data)
write.csv(lc_ppc_pvalues,  paste0(input, "lc/lc_posterior_predictive_pvalues.csv"),  row.names = FALSE)
write.csv(ui2_ppc_pvalues, paste0(input, "ui2/ui2_posterior_predictive_pvalues.csv"), row.names = FALSE)

report_ppc(lc_ppc_pvalues,  "LC")
report_ppc(ui2_ppc_pvalues, "UI2")

# Misc --------------------------------------------------------------------


lc_posterior <- as.data.frame(fread(paste0(input, "/lc/lc_dec3_10.tsv")))
lc_posterior <- lc_posterior[round(0.1 * nrow(lc_posterior)):nrow(lc_posterior), ]
lc_posterior_species_means <- as.data.frame(fread(paste0(input, "lc/lc_dec3_10_species_means.tsv")))
lc_posterior_species_means <- lc_posterior_species_means[round(0.1 * nrow(lc_posterior_species_means)):nrow(lc_posterior_species_means), ]

vcv_cols_lc <- grep("^evo_vcv_", colnames(lc_posterior), value = TRUE)
vcv_cols_sm <- grep("^evo_vcv_", colnames(lc_posterior_species_means), value = TRUE)
shared_cols <- intersect(vcv_cols_lc, vcv_cols_sm)

ov_vec <- setNames(numeric(length(shared_cols)), shared_cols)

for (col in shared_cols) {
  ov_result <- overlapping::overlap(
    list(
      lc_posterior[[col]],
      lc_posterior_species_means[[col]]
    )
  )
  ov_vec[col] <- ov_result$OV[[1]]
}

idx <- regmatches(shared_cols, regexpr("\\(\\d+,\\d+\\)", shared_cols))
idx_mat <- do.call(rbind, strsplit(gsub("[()]", "", idx), ","))
rows <- as.integer(idx_mat[, 1])
cols <- as.integer(idx_mat[, 2])
dim_size <- max(rows, cols) + 1  # 0-indexed

ov_matrix <- matrix(NA, nrow = dim_size, ncol = dim_size)
for (k in seq_along(shared_cols)) {
  ov_matrix[rows[k] + 1, cols[k] + 1] <- ov_vec[shared_cols[k]]
}

ui2_posterior <- as.data.frame(fread(paste0(input, "ui2/ui2_dec3_10_no_pongo.tsv")))
ui2_posterior <- ui2_posterior[round(0.1 * nrow(ui2_posterior)) : nrow(ui2_posterior), ] #apply burnin
ui2_posterior_species_means <- as.data.frame(fread(paste0(input, "ui2/ui2_dec3_10_species_means.tsv")))
ui2_posterior_species_means <- ui2_posterior_species_means[round(0.1 * nrow(ui2_posterior_species_means)):nrow(ui2_posterior_species_means), ]

vcv_cols_ui2 <- grep("^evo_vcv_", colnames(ui2_posterior), value = TRUE)
vcv_cols_sm_ui2 <- grep("^evo_vcv_", colnames(ui2_posterior_species_means), value = TRUE)
shared_cols <- intersect(vcv_cols_lc, vcv_cols_sm)

ov_vec <- setNames(numeric(length(shared_cols)), shared_cols)

for (col in shared_cols) {
  ov_result <- overlapping::overlap(
    list(
      ui2_posterior[[col]],
      ui2_posterior_species_means[[col]]
    )
  )
  ov_vec[col] <- ov_result$OV[[1]]
}

idx <- regmatches(shared_cols, regexpr("\\(\\d+,\\d+\\)", shared_cols))
idx_mat <- do.call(rbind, strsplit(gsub("[()]", "", idx), ","))
rows <- as.integer(idx_mat[, 1])
cols <- as.integer(idx_mat[, 2])
dim_size <- max(rows, cols) + 1  # 0-indexed

ov_matrix_ui2 <- matrix(NA, nrow = dim_size, ncol = dim_size)
for (k in seq_along(shared_cols)) {
  ov_matrix_ui2[rows[k] + 1, cols[k] + 1] <- ov_vec[shared_cols[k]]
}
ov_matrix_ui2

matrix_to_latex <- function(mat) {
  rows <- apply(mat, 1, function(row) {
    paste0("& ", paste(round(row, 2), collapse = " & "), " \\\\")
  })
  cat(paste(rows, collapse = "\n"))
}

matrix_to_latex(100*ov_matrix)
matrix_to_latex(100*ov_matrix_ui2)


# Posterior mean uncertainty ----------------------------------------------

library(stringr)
matrix_to_latex <- function(mat) {
  rows <- apply(mat, 1, function(row) {
    paste0("& ", paste(round(row, 2), collapse = " & "), " \\\\")
  })
  cat(paste(rows, collapse = "\n"))
}

calculate_posterior_uncertainty <- function(posterior_df) {
  taxon_map <- c(
    "Homo_sapiens"        = "Modern human",
    "Neanderthal"         = "Neandertal",
    "Pan_paniscus"        = "Pan paniscus",
    "Pan_troglodytes"     = "Pan troglodytes",
    "Gorilla_beringei"    = "G. beringei",
    "Gorilla_gorilla"     = "G. gorilla",
    "Pongo_abelii"        = "Po. abelii",
    "Pongo_pygmaeus"      = "Po. pygmaeus"
  )
  
  present_taxa <- names(taxon_map)[sapply(names(taxon_map), function(taxon) {
    any(str_detect(names(posterior_df), paste0("^", taxon, "_mean_\\d+$")))
  })]
  taxon_map <- taxon_map[present_taxa]
  
  result <- sapply(names(taxon_map), function(taxon) {
    
    taxon_mean_cols <- names(posterior_df)[str_detect(names(posterior_df),
                                                      paste0("^", taxon, "_mean_\\d+$"))]
    decile_idx <- as.integer(str_extract(taxon_mean_cols, "\\d+$"))
    taxon_mean_cols <- taxon_mean_cols[order(decile_idx)]
    
    mean_samples <- as.matrix(posterior_df[, taxon_mean_cols])
    sum(sapply(posterior_df[, taxon_mean_cols], var))
  })
  
  out <- as.data.frame(t(result))
  colnames(out) <- taxon_map[names(taxon_map)]
  out
}

lc_mean_uncertainty <- calculate_posterior_uncertainty(lc_posterior)
print(lc_mean_uncertainty)
matrix_to_latex(lc_mean_uncertainty)

lc_mean_uncertainty_no_hominin <- calculate_posterior_uncertainty(lc_posterior_no_hominin)
print(lc_mean_uncertainty_no_hominin)
matrix_to_latex(lc_mean_uncertainty_no_hominin)

ui2_mean_uncertainty <- calculate_posterior_uncertainty(ui2_posterior)
print(ui2_mean_uncertainty)
matrix_to_latex(ui2_mean_uncertainty)





# Parse simulation study data ---------------------------------------------

parseCoverage <- function(f){
  x <- read.delim(f, header = FALSE, stringsAsFactors = FALSE)
  
  line <- x$V1[grepl("Total coverage:", x$V1) & grepl("\\+/-", x$V1)]
  nums <- regmatches(line, gregexpr("[-+]?[0-9]*\\.?[0-9]+(e[-+]?[0-9]+)?", line))[[1]]
  mean_val <- as.numeric(nums[1])
  se_val   <- as.numeric(nums[2])
  
  fname <- basename(f)
  
  n_tips   <- as.numeric(sub(".*_([0-9]+)_tips.*", "\\1", fname))
  n_traits <- as.numeric(sub(".*_([0-9]+)_traits.*", "\\1", fname))
  n_imp    <- as.numeric(sub(".*_([0-9]+)_nimp.*", "\\1", fname))
  n_obs    <- as.numeric(sub(".*_([0-9]+)_nobs.*", "\\1", fname))
  
  return(data.frame(
    n_tips   = n_tips,
    n_traits = n_traits,
    n_imp    = n_imp,
    n_obs    = n_obs,
    mean     = mean_val,
    se       = se_val
  ))
}

parseTiming <- function(f){
  x <- read.delim(f, header = F, stringsAsFactors = FALSE)
  
  line <- x$V1[grepl("Time elapsed", x$V1)]
  time_str <- trimws(sub(".*Time elapsed \\(minutes\\):", "", line))

  h <- as.numeric(sub(".*?([0-9]+)h.*", "\\1", time_str))
  if (!grepl("h", time_str)) h <- 0
  
  m <- as.numeric(sub(".*?([0-9]+)m.*", "\\1", time_str))
  if (!grepl("m", time_str)) m <- 0
  
  s <- as.numeric(sub(".*?([0-9]+)s.*", "\\1", time_str))
  if (!grepl("s", time_str)) s <- 0

  time_elapsed_minutes <- h * 60 + m + s / 60
  
  fname <- basename(f)
  
  n_tips   <- as.numeric(sub(".*_([0-9]+)_tips.*", "\\1", fname))
  n_traits <- as.numeric(sub(".*_([0-9]+)_traits.*", "\\1", fname))
  n_imp    <- as.numeric(sub(".*_([0-9]+)_nimp.*", "\\1", fname))
  n_obs    <- as.numeric(sub(".*_([0-9]+)_nobs.*", "\\1", fname))
  
  return(data.frame(
    n_tips   = n_tips,
    n_traits = n_traits,
    n_imp    = n_imp,
    n_obs    = n_obs,
    timing   = time_elapsed_minutes
  ))
}

# full model
full_model_coverage_files <- list.files(paste0(input, "simulation_study/full_model"), pattern = "*_CoverageResults.txt", full.names = T)
full_model_coverage_result <- mclapply(
  full_model_coverage_files,
  parseCoverage,
  mc.cores = detectCores() - 1
)
full_model_coverage_result <- do.call(rbind, full_model_coverage_result)
saveRDS(full_model_coverage_result, paste0(input, "simulation_study/full_model_coverage_result_parsed.rds"))

full_model_timing_files <- list.files(paste0(input, "simulation_study/full_model"), pattern = "*_Log.txt", full.names = T)
full_model_timing_result <- mclapply(
  full_model_timing_files,
  parseTiming,
  mc.cores = detectCores() - 1
)
full_model_timing_result <- do.call(rbind, full_model_timing_result)
saveRDS(full_model_timing_result, paste0(input, "simulation_study/full_model_timing_result_parsed.rds"))


# wo intra model
wo_intra_coverage_files <- list.files(paste0(input, "simulation_study/wo_intra"), pattern = "*_CoverageResults.txt", full.names = T)
wo_intra_coverage_result <- mclapply(
  wo_intra_coverage_files,
  parseCoverage,
  mc.cores = detectCores() - 1
)
wo_intra_coverage_result <- do.call(rbind, wo_intra_coverage_result)
saveRDS(wo_intra_coverage_result, paste0(input, "simulation_study/wo_intra_coverage_result_parsed.rds"))

