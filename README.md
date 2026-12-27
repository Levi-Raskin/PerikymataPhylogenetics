# BURL - Between and within-group Uncertainty in Rates across Lineages.
BURL is a hierarchical Bayesian tool for phylogenetic comparative analysis of multivariate traits. It estimates a unique intraspecific distribution for each taxon, propagating uncertainty in 1) taxon means, 2) taxon variance-covariance matrices, and 3) missing data within a taxon into evolutionary parameter inference. BURL's output can be used in downstream comparative analyses on taxon means, taxon intraspecific covariance structure, or evolutionary rates and covariances, effectively propagating uncertainty in each parameter of interest into a downstream analysis, like phylogenetic ANOVA or modularity analyses.

BURL is described in Raskin et al. (2026) _A hierarchical Bayesian framework accommodates intraspecific and interspecific variation in multivariate traits_ available on [bioRxiv](https://doi.org/10.64898/2026.05.28.728593). This repo contains the compiled binary for BURL v0.1.0 and all the code needed to reproduce our analyses in that paper. For continued development of BURL, see the dedicated repository for that project: [BURL](https://github.com/Levi-Raskin/BURL). Please reach out to [Levi Raskin](mailto:levi_raskin@berkeley.edu) if there are any issues. The data that supports the findings of this study are openly available on [Dryad](https://doi.org/10.5061/dryad.nzs7h4565).

This repository has three subfolders:

## data/
* Contains the raw datasets needed to reproduce these analyses, also available on [Dryad](https://doi.org/10.5061/dryad.nzs7h4565).
* pkSpacingCombined.csv is the combined perikymata per millimeter per decile for both the lower canine and upper second incisor
* The other files (e.g., LCdec3_10.csv, UI2dec3_10_no_pongo.csv) are all BURL-friendly formats of the same data that is in pkSpacingCombined.csv
* LCdec3_10_species_means.csv and UI2dec3_10_no_pongo_species_means.csv both encode the empirical species mean perikymata spacing for each taxon in a BURL-friendly format

## figures/
* contains all figure files that appear in the manuscript and supplemental information

## scripts/
* Analysis.R
  * Contains all R-based post processing that's too computationally inexpensive to justify its own command line implementation
  * Effective sample size, KL divergence , symmetrized KL divergence, phylopars, Fréchet variance, modularity analysis, and posterior predictive checks are all here
* Figures.R
  * Contains all the R code we used for figures, except for the figures made in Adobe Illustrator
* fullAnalysis.sh
  * runs all inference and posterior analysis scripts we used to generate our results in our paper
* postAnalysis.sh
  * runs all the post-processing scripts on the posterior distribution
* BURL/
  * compiled MacOS and linux binaries used to run BURL
* cmd_line_rscripts/
  * R scripts designed to run from the command line to post-process BURL output. See postAnalysis.sh for how to run from command line
  * data_wrangling.R
    * extracts VCV matrices as R matrices from raw BURL posterior output
  * mcmc_convergence.R
    * reads in multiple posterior outputs of the format "filename{1,2,3,4}.tsv" and calculates the rank-normalized Gelman-Rubin statistic to assess MCMC convergence
  * posterior_fits.R
    * Fits an inverse Wishart distribution to the posterior distributions for each VCV matrix using method of moments
  * posterior_pred_draws.R; posterior_pred_draws_ui2.R
    * Draws from the posterior predictive distribution
