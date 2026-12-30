source("scripts/Setup.R")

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




# Posterior predictive checks ---------------------------------------------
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

set.seed(5)

n_samples <- 10000
n_traits <- 8
trait_labels <- paste0("Decile ", 3:10)

get_posterior_predictive_summary <- function(posterior, species, n_traits, n_samples) {
  
  mean_cols <- paste0(species, "_mean_", 0:(n_traits - 1))
  mu_samples <- as.matrix(posterior[, mean_cols])
  
  vcv_cols <- outer(0:(n_traits - 1), 0:(n_traits - 1),
                    FUN = function(i, j) paste0(species, "_vcv_(", i, ",", j, ")"))
  vcv_mat <- as.matrix(posterior[, as.vector(vcv_cols)])
  
  draw <- function(s) {
    Sigma <- matrix(vcv_mat[s, ], nrow = n_traits, ncol = n_traits)
    Sigma <- (Sigma + t(Sigma)) / 2
    Sigma <- Sigma + diag(1e-6, n_traits)
    res <- mvrnorm(n = 100, mu = mu_samples[s, ], Sigma = Sigma)
    c(colMeans(res), apply(res, 2, sd))
  }
  
  preds <- do.call(rbind, mclapply(1:n_samples, draw, mc.cores = detectCores() - 1))
  
  means_mat <- preds[, 1:n_traits]
  sd_mat    <- preds[, (n_traits + 1):(2 * n_traits)]
  
  colnames(means_mat) <- trait_labels
  colnames(sd_mat)    <- trait_labels
  
  return(list(means = means_mat, sd = sd_mat))
}

#select posterior samples
lc_subset <- sample(1:nrow(lc_posterior), size = n_samples,replace = F)
ui2_subset <- sample(1:nrow(ui2_posterior), size = n_samples,replace = F)

### LC
present_taxa <- names(taxon_map)[sapply(names(taxon_map), function(taxon) {
  any(str_detect(names(lc_posterior[lc_subset, ]), paste0("^", taxon, "_mean_\\d+$")))
})]
taxon_map <- taxon_map[present_taxa]

lc_mean_list <- list()
lc_sd_list <- list()
for(i in 1:length(taxon_map)){
  lc_post_pred_check <- get_posterior_predictive_summary(lc_posterior[lc_subset, ], names(taxon_map)[i], n_traits, n_samples)
  lc_mean_list[[names(taxon_map)[i]]] <- lc_post_pred_check$means
  lc_sd_list[[names(taxon_map)[i]]] <- lc_post_pred_check$sd
}
saveRDS(lc_mean_list, paste0(input, "lc/lc_posterior_predictive_check_means.RDS"))
saveRDS(lc_sd_list, paste0(input,  "lc/lc_posterior_predictive_check_sd.RDS"))


### UI2
present_taxa <- names(taxon_map)[sapply(names(taxon_map), function(taxon) {
  any(str_detect(names(ui2_posterior[ui2_subset, ]), paste0("^", taxon, "_mean_\\d+$")))
})]
taxon_map <- taxon_map[present_taxa]

ui2_mean_list <- list()
ui2_sd_list <- list()
for(i in 1:length(taxon_map)){
  ui2_post_pred_check <- get_posterior_predictive_summary(ui2_posterior[ui2_subset, ], names(taxon_map)[i], n_traits, n_samples)
  ui2_mean_list[[names(taxon_map)[i]]] <- ui2_post_pred_check$means
  ui2_sd_list[[names(taxon_map)[i]]] <- ui2_post_pred_check$sd
}
saveRDS(ui2_mean_list, paste0(input, "ui2/ui2_posterior_predictive_check_means.RDS"))
saveRDS(ui2_sd_list, paste0(input, "ui2/ui2_posterior_predictive_check_sd.RDS"))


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

