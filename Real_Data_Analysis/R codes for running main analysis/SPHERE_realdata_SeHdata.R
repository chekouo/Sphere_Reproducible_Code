# ============================================================================
# SPHERE: Spatial Expressed Gene Detection in Mouse Hippocampus 
# ============================================================================
# NOTE: Running the full model fit may take several hours up to a day or two 
# ============================================================================


# ---------------------------------------------------
# 0. Load packages
# ---------------------------------------------------
library("pacman")
# loads or install any package name not installed yet
pacman::p_load(
  purrr, furrr, knitr, readr, parallel, rstan, dplyr, cmdstanr, posterior,
  bayesplot, ggplot2, magrittr, stringr, tibble, tidyr, SPARK, HEARTSVG, SPHERE)


source("hpc_sim_SPHERE.R")

# ---------------------------------------------------
# 1. Load data
# ---------------------------------------------------
load("mousehippoSeH_paper.RData")

# ---------------------------------------------------
# 2. Prepare expression data and spatial coordinates
# ---------------------------------------------------
SeH_count_data <- mousehippo_SeH$SeH_paper_data[-13, ] |> as.matrix()
SeH_spots      <- mousehippo_SeH$SeH_spots[-13, ]
SeH_Ni         <- rowSums(SeH_count_data)
n <- nrow(SeH_count_data)
p <- ncol(SeH_count_data)

# ---------------------------------------------------
# 3. Basis functions
# ---------------------------------------------------
r   <- 30
D   <- make_rbf_dist(SeH_spots, r = r)
Phi <- make_rbf_basis(SeH_spots, r = r, lengthscale = NULL)

# ---------------------------------------------------
# 4. Initialisation and model fitting
# ---------------------------------------------------
make_init <- function(count_data, D, p, r) {
  function() {
    log_counts <- log(as.matrix(count_data) + 2)
    mu0_init   <- median(log_counts)
    beta_init  <- colMeans(log_counts) - mu0_init
    
    list(
      mu0        = mu0_init,
      Beta       = beta_init,
      sigma_beta = 1,
      rho        = 0.5,
      pii        = replicate(p, as.numeric(gtools::rdirichlet(1, c(7, 3))), simplify = FALSE),
      sigma_sd   = rep(0.5, p),
      sig_eta_gs = rep(5, p),
      ell_gs     = rep(median(D) + 50, p),
      w          = matrix(rnorm(r * p), r, p),
      loglambda  = sweep(log_counts, 2, beta_init)
    )
  }
}


SeH_init <- make_init(SeH_count_data, D, p, r)

SeH_fit <- fit_sphere(
  data_mat      = SeH_count_data,
  spot          = SeH_spots,
  gene_group    = mousehippo_SeH$SeH_gene_grp,
  N_i           = SeH_Ni,
  iter_sampling = 3000,
  iter_warmup   = 1000,
  chains        = 2,
  seed          = 1,
  knots         = 30,
  alpha         = c(10, 5),
  refresh       = 200,
  inits         = SeH_init,
  mu_noise          = 0, sd_noise          = 1,
  mu_gp_lengthscale = 0, sd_gp_lengthscale = 3,
  mu_gp_amplitude   = 0, sd_gp_amplitude   = 2,
  mu_intercept      = 0, sd_intercept      = 1,
  shape_beta_rho    = 5, rate_beta_rho     = 2,
  mu_beta_sig       = 0, sd_beta_sig       = 1
)

# ---------------------------------------------------
# 5. Extract and label results
# ---------------------------------------------------
gene_names <- colnames(SeH_count_data)

summary_df <- SeH_fit$summary |>
  mutate(
    variable = {
      pii_match <- grepl("^pii\\[\\d+,\\d+\\]$", variable)
      z_match   <- grepl("^Z\\[", variable)
      out <- variable
      
      idx  <- as.integer(gsub("pii\\[(\\d+),.*", "\\1", variable[pii_match]))
      comp <- gsub("pii\\[\\d+,(\\d+)\\]", "\\1", variable[pii_match])
      out[pii_match] <- paste0(gene_names[idx], "_pi", comp)
      
      name <- gsub("Z\\[(.+)\\]", "\\1", variable[z_match])
      out[z_match] <- paste0(name, "_Z")
      out
    }
  )

z_rows    <- grep("_Z$", summary_df$variable)
z_summary <- summary_df[z_rows, c("variable", "mean", "median", "sd",
                                  "q2.5", "q97.5", "rhat")]

se_genes    <- z_summary$variable[z_summary$mean >= 1.5]
nonse_genes <- z_summary$variable[z_summary$mean < 1.5]

# ---------------------------------------------------
# 6. Save results
# ---------------------------------------------------
final_SeH_results <- list(
  fit         = SeH_fit,
  summary     = summary_df,
  z_summary   = z_summary,
  se_genes    = se_genes,
  nonse_genes = nonse_genes
)

saveRDS(final_SeH_results, file = "SPHERE_SeH_results.rds")

