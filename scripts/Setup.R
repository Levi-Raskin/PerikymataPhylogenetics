library(ape)
library(bayesplot)
library(bayestestR)
library(coda)
library(data.table)
library(dplyr)
library(latex2exp)
library(MASS)
library(MCMCpack)
library(ggridges)
library(ggplot2)
library(ggtree)
library(gghalves)
library(overlapping)
library(parallel)
library(patchwork)
library(RColorBrewer)
library(RiemBase)
library(stringr)
library(tidyr)
library(tidyverse)

library(conflicted)
conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)
conflicts_prefer(dplyr::summarise)
conflicts_prefer(dplyr::mutate)

if (basename(getwd()) != "PerikymataPhylogenetics") setwd("Documents/GitHub/PerikymataPhylogenetics/")



# read data ----------------------------------------------------------------
# raw data
lc_data  <- read.csv("data/LCdec3_10.csv")
ui2_data <- read.csv("data/UI2dec3_10_no_pongo.csv")

input   <- "results/"
nchains <- 4
burnin  <- 0.1

# pooled posterior ---------------------------------------------------------
read_chains <- function(sub, stem) {
  files <- file.path(input, sub, sprintf("%s_chain_%d_Outfile.tsv", stem, seq_len(nchains)))
  stopifnot(all(file.exists(files)))
  chains <- lapply(files, function(f) {
    x <- fread(f, data.table = FALSE)
    x[(floor(burnin * nrow(x)) + 1):nrow(x), , drop = FALSE]
  })
  list(chains = chains, pooled = as.data.frame(rbindlist(chains)))
}

lc_ch    <- read_chains("lc",  "lc_dec3_10")
ui2_ch   <- read_chains("ui2", "ui2_dec3_10_no_pongo")

lc_posterior            <- lc_ch$pooled
ui2_posterior           <- ui2_ch$pooled

ui2_ch_shared   <- read_chains("ui2", "ui2_dec3_10_no_pongo_shared")
ui2_posterior_shared <- ui2_ch_shared$pooled


# ESS / Gelman-Rubin -------------------------------------------------------
lc_gr   <- readRDS(paste0(input, "lc/lc_dec3_10_ess_gelman_rubin.RDS"))
ui2_gr  <- readRDS(paste0(input, "ui2/ui2_dec3_10_ess_gelman_rubin.RDS"))
lc_diag  <- fread(paste0(input, "lc/lc_dec3_10_ess_gelman_rubin_diagnostics.csv"), data.table = FALSE)
ui2_diag <- fread(paste0(input, "ui2/ui2_dec3_10_ess_gelman_rubin_diagnostics.csv"), data.table = FALSE)

summarize_diag <- function(d) {
  p <- d[d$parameter != "lnL", ]
  w <- which.min(p$ess_bulk)
  data.frame(n_parameters = nrow(p),
             mean_ess_bulk = mean(p$ess_bulk, na.rm = TRUE),
             min_ess_bulk = p$ess_bulk[w], worst_parameter = p$parameter[w],
             min_ess_tail = min(p$ess_tail, na.rm = TRUE),
             mean_rhat = mean(p$rhat, na.rm = TRUE), max_rhat = max(p$rhat, na.rm = TRUE),
             n_rhat_above_1.01 = sum(p$rhat > 1.01, na.rm = TRUE))
}
lc_diag_summary  <- summarize_diag(lc_diag)
ui2_diag_summary <- summarize_diag(ui2_diag)

# contraction -----------------------------------------------
read_contraction <- function(sub, stem) {
  pre <- file.path(input, sub, paste0(stem, "_eigenvalue_contraction"))
  list(eigen   = fread(paste0(pre, "_eigenvalues.csv"), data.table = FALSE),
       frechet = fread(paste0(pre, "_frechet.csv"), data.table = FALSE))
}
lc_contraction       <- read_contraction("lc",  "lc_dec3_10")
ui2_contraction      <- read_contraction("ui2", "ui2_dec3_10_no_pongo")
lc_contraction_sm    <- read_contraction("lc",  "lc_dec3_10_species_means")
ui2_contraction_sm   <- read_contraction("ui2", "ui2_dec3_10_species_means")

# one row per VCV matrix: range of per-eigenvalue contraction + Frechet variance and contraction
summarize_contraction <- function(ct) {
  ct$eigen %>%
    group_by(matrix) %>%
    summarise(min_contraction = min(contraction), median_contraction = median(contraction),
              max_contraction = max(contraction), .groups = "drop") %>%
    left_join(transmute(ct$frechet, matrix, frechet_variance = post_frechet_sd^2,
                        prior_frechet_variance = prior_frechet_sd^2, frechet_contraction),
              by = "matrix") %>%
    arrange(frechet_contraction)
}
lc_contraction_summary  <- summarize_contraction(lc_contraction)
ui2_contraction_summary <- summarize_contraction(ui2_contraction)

# omega / shape-a prior vs posterior (contraction and overlap)
lc_omega  <- fread(paste0(input, "lc/lc_dec3_10_omega_summary.csv"),  data.table = FALSE)
ui2_omega <- fread(paste0(input, "ui2/ui2_dec3_10_no_pongo_omega_summary.csv"), data.table = FALSE)

# posterior predictive -----------------------------------------------------
hs_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/hsPostPred.rds"))
ne_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/neanderthalPostPred.rds"))
pp_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/panpaniscusPostPred.rds"))
pt_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/pantroglodytesPostPred.rds"))
gb_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/gorrillaberingeiPostPred.rds"))
gg_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/gorillagorillaPostPred.rds"))
pa_preds   <- readRDS(paste0(input, "lc/posteriorPredictive/pongoabeliiPostPred.rds"))
ppyg_preds <- readRDS(paste0(input, "lc/posteriorPredictive/pongopygmaeusPostPred.rds"))
hs_preds_ui2 <- readRDS(paste0(input, "ui2/posteriorPredictive/hsPostPred.rds"))
ne_preds_ui2 <- readRDS(paste0(input, "ui2/posteriorPredictive/neanderthalPostPred.rds"))
pp_preds_ui2 <- readRDS(paste0(input, "ui2/posteriorPredictive/panpaniscusPostPred.rds"))
pt_preds_ui2 <- readRDS(paste0(input, "ui2/posteriorPredictive/pantroglodytesPostPred.rds"))

# VCV lists (pooled over the 4 chains) -------------------------------------
lc_vcv_list                <- readRDS(paste0(input, "lc/lc_dec3_10_vcv_extracted.RDS"))
ui2_vcv_list               <- readRDS(paste0(input, "ui2/ui2_dec3_10_no_pongo_vcv_extracted.RDS"))
lc_vcv_list_species_means  <- readRDS(paste0(input, "lc/lc_dec3_10_vcv_extracted_species_means.RDS"))
ui2_vcv_list_species_means <- readRDS(paste0(input, "ui2/ui2_dec3_10_no_pongo_vcv_extracted_species_means.RDS"))
lc_vcv_list_shared  <- readRDS(paste0(input, "lc/lc_dec3_10_shared_vcv_extracted.RDS"))
ui2_vcv_list_shared <- readRDS(paste0(input, "ui2/ui2_dec3_10_no_pongo_shared_vcv_extracted.RDS"))

airm_distance <- function(A, B) {
  L <- t(chol(A))
  M <- forwardsolve(L, B)
  M <- t(forwardsolve(L, t(M)))
  ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values
  sqrt(sum(log(pmax(ev, .Machine$double.xmin))^2))
}

airm_pairwise <- function(vcv_list, n_draws = 2000) {
  n <- length(vcv_list[[1]])
  keep <- unique(round(seq(1, n, length.out = min(n, n_draws))))
  prs <- t(combn(names(vcv_list), 2))
  bind_rows(lapply(seq_len(nrow(prs)), function(k) {
    a <- vcv_list[[prs[k, 1]]]
    b <- vcv_list[[prs[k, 2]]]
    d <- vapply(keep, function(i) airm_distance(a[[i]], b[[i]]), numeric(1))
    q <- quantile(d, c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(matrix_a = prs[k, 1], matrix_b = prs[k, 2], post_mean = mean(d),
               post_lo = q[1], post_median = q[2], post_hi = q[3], n_draws = length(keep))
  }))
}

lc_airm  <- airm_pairwise(lc_vcv_list)
ui2_airm <- airm_pairwise(ui2_vcv_list)

# plotting helpers (shared across Figures.R sections) --------------------

tooth_strip  <- c(lc = "bold(C[1])", ui2 = "bold(I^2)")

plain_names <- c("Evolutionary", "Modern humans", "Neandertals")

tidy_taxon <- function(x) {
  x <- gsub("_", " ", x)
  x <- sub("^Homo sapiens$", "Modern humans", x)
  x <- sub("^Neanderthals?$", "Neandertals", x)
  sub("^evolutionary$", "Evolutionary", x)
}

taxon_pm <- function(x) ifelse(x %in% plain_names, sprintf('"%s"', x), sprintf('italic("%s")', x))

axis_lab <- function(k) parse(text = taxon_pm(sub(".*___", "", k)))

decile_labels <- paste0("Decile ", 3:10)

vcv_mean_estimate <- function(vcv_list) {
  data_list <- riemfactory(vcv_list, name = "spd")
  x <- rbase.mean(data_list)
  return(x$x)
}

matrix_to_long <- function(mat) {
  df <- as.data.frame(mat)
  colnames(df) <- 0:(ncol(mat) - 1)
  df$row <- 0:(nrow(mat) - 1)
  
  tidyr::pivot_longer(df, -row, names_to = "col", values_to = "mean_val") |>
    mutate(
      col       = as.integer(col),
      row_label = factor(decile_labels[row + 1], levels = decile_labels),
      col_label = factor(decile_labels[col + 1], levels = decile_labels),
      is_diag   = row_label == col_label
    )
}

# Helper to build a heatmap so we're not retyping the whole ggplot call four times
build_evoVCV <- function(mean_mat) {
  evo_map <- matrix_to_long(mean_mat)
  
  ggplot(evo_map, aes(x = col_label, y = fct_rev(row_label), fill = mean_val)) +
    geom_tile() +
    geom_tile(data = subset(evo_map, is_diag), color = "black", linewidth = 1.5, fill = NA) +
    geom_text(aes(label = round(mean_val, 2)), size = 3, color = "black") +
    scale_fill_gradient(
      low    = "white",
      high   = "#a31e22",
      limits = c(shared_min, shared_max)
    ) +
    labs(x = NULL, y = NULL, fill = "Mean") +
    theme_minimal(base_family = "Georgia") +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    )
}

expected_height <- function(n, bin_width) n * bin_width

gamma_stat <- function(u, z) {
  N <- length(u)
  r <- findInterval(z, sort(u))
  2 * min(pmin(pbinom(r, N, z),
               pbinom(r - 1, N, z, lower.tail = FALSE)))
}

rank_hist_theme <- theme_minimal(base_family = "Georgia") +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x      = element_text(size = 12),
    plot.title       = element_text(size = 12, face = "bold", hjust = 0.5)
  )

# Rank uniform testing -------------------------------------
# ranks  <- read.csv("/results/simulation_study/")
