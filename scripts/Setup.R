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

# Rank uniform testing -------------------------------------
# ranks  <- read.csv("/results/simulation_study/")
