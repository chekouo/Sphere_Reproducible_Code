#rm(list=ls())
##------------------------------------------
## Load Libraries and Helper functions
##------------------------------------------

#R packages
library("pacman")
# loads or install any package name not installed yet
pacman::p_load(
  purrr, furrr, knitr, readr, parallel, rstan, dplyr, cmdstanr, posterior,
  bayesplot, ggplot2, magrittr, stringr, tibble, tidyr, SPARK, HEARTSVG, 
  future,future.apply, tictoc, SPHERE)
source("helper_func.R")


# ---------------------------------------------------
# 1. Configuration
# ---------------------------------------------------
sim_data_dir <- file.path("..", "..", "SPHERE_sim_data")
base_seed    <- 29
target_pattern <- "hotspot"        # "hotspot", "gradient", or "model"
target_n       <- 100  # change values to extract the data
target_p       <- 50   # same here
file_prefix <- sprintf("spot%d_gene%d", target_n, target_p)
all_files <- list.files( sim_data_dir, pattern = "\\.RData$", full.names = TRUE,  recursive = TRUE)
run_files <- all_files[grepl(file_prefix, all_files) & grepl(target_pattern, all_files)]


# ---------------------------------------------------
# 1. Core analysis function (single file)
# ---------------------------------------------------
SPHERE_analyze_one <- function(f, base_seed = 29) {
  source("hpc_sim_SPHERE.R")
  load(f)

  # =====================
  # DATA SETUP
  # =====================
  
  Y <- sim_data$Y
  n <- nrow(Y) 
  p <- ncol(Y)
  pat <- sim_data$param$pattern
  rep_id <- sim_data$seed - base_seed
  
  
  #basis function
  r = 30
  D <- SPHERE::make_rbf_dist(sim_data$spots, r = r)
  med_D <- median(D)
  Phi <- SPHERE::make_rbf_basis(sim_data$spots, r = r, lengthscale = NULL)
  
  
  ##----------------------------
  ## Initial Values
  ##----------------------------
  
  init_fun <- function(count_data, D, p, r, N_i) {
    function() {
      log_counts <- log(as.matrix(count_data) + 2)
      mu0_init   <- median(log_counts)
      beta_init  <- colMeans(log_counts) - mu0_init
      
      list(
        mu0        = mu0_init,
        Beta       = beta_init,
        sigma_beta = 1,
        rho        = 0.7,
        pii        = replicate(p, as.numeric(gtools::rdirichlet(1, c(8, 2))), simplify = FALSE),
        sigma_sd   = rep(0.5, p),
        sig_eta_gs = rep(5, p),
        ell_gs     = rep(median(sqrt(D)), p),
        w          = matrix(rnorm(r * p), r, p),
        loglambda  = sweep(log_counts, 2, beta_init)
      )
    }
  }
  
  sim_init <- init_fun(sim_data$Y, D, p, r, sim_data$N_i)
  
  # ----------------------------------------------------------------------------
  # Fit the SPHERE model
  # ----------------------------------------------------------------------------
  
  sim_fit <- SPHERE::fit_sphere(
    data_mat = sim_data$Y, spot = sim_data$spots, gene_group = sim_data$gene_grp, 
    N_i = sim_data$N_i, iter_sampling = 200, iter_warmup = 100, chains = 2, inits =  sim_init,
    seed = 1, knots = 30,  alpha = c(10, 3),  refresh  = 50, 
    mu_noise = 0, sd_noise = 0.5, mu_gp_lengthscale = 0,  sd_gp_lengthscale = 1, 
    mu_gp_amplitude = 0,  sd_gp_amplitude = 1,  mu_intercept = 0,  sd_intercept = 10,
    shape_beta_rho = 5,  rate_beta_rho = 2,  mu_beta_sig = 0, sd_beta_sig = 2
  )

  summary_df <- sim_fit$summary
  z_rows     <- grep("^Z\\[", summary_df$variable)
  z_summary  <- summary_df[z_rows, c("variable", "mean", "median")]
  z_est      <- ifelse(z_summary$mean >= 1.5, 2, 1)
  
  TP <- sum(z_est == 2 & sim_data$Z == 2)
  FP <- sum(z_est == 2 & sim_data$Z == 1)
  FN <- sum(z_est == 1 & sim_data$Z == 2)
  TN <- sum(z_est == 1 & sim_data$Z == 1)
  
  sim_result <- list(
    sim_par = sim_data$param, rep = rep_id, seed = sim_data$seed,
    G = sim_data$G, rho = sim_data$param$rho, z_true = sim_data$Z, 
    z_est = z_est, z_summary = z_summary, summary_df = summary_df,
    TP = TP, FP = FP, FN = FN, TN = TN, se_idx = sim_data$se_idx
  )
  return(sim_result)
}

# ---------------------------------------------------
# 2. Safe wrapper
# ---------------------------------------------------

safe_SPHERE_analyze <- purrr::safely(SPHERE_analyze_one, otherwise = NULL)

# ---------------------------------------------------
# 3. Iteration wrapper — selects file, runs, saves/logs
# ---------------------------------------------------
SPHERE_iteration_safe <- function(rep_id, run_files, base_seed = 29,
                               out_dir = "/data/sarfofosue/SPHERE_sim_results") {
  
  # Find the file matching this rep
  rep_tag <- sprintf("rep%02d", rep_id)
  f <- run_files[grepl(rep_tag, run_files)]
  
  if (length(f) == 0) {
    message("No file found for rep ", rep_id)
    return(invisible(NULL))}
  
  if (length(f) > 1) {
    message("Multiple files for rep ", rep_id, " — using first")
    f <- f[1]}
  
  # Run safely
  safe_res <- safe_SPHERE_analyze(f, base_seed = base_seed)
  
  # SUCCESS
  if (!is.null(safe_res$result)) {
    result <- safe_res$result
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    fname <- gsub("^spot", "result_spot", basename(f))
    fname <- gsub("\\.RData$", ".rds", fname)
    saveRDS(result, file.path(out_dir, fname))
    message("Saved: ", fname)
    return(invisible(NULL))
  }
  
  # FAILURE
  err_dir <- file.path(out_dir, "errors")
  dir.create(err_dir, recursive = TRUE, showWarnings = FALSE)
  log_name <- gsub("\\.RData$", ".log", basename(f))
  log_name <- paste0("ERROR_", log_name)
  
  writeLines(
    c("===== SPHERE ANALYSIS FAILED =====",
      paste("File:", f),
      paste("Rep:", rep_id),
      paste("Time:", Sys.time()),
      "",
      "----- ERROR MESSAGE -----",
      safe_res$error$message),
    con = file.path(err_dir, log_name)
  )
  
  message("Error logged: ", log_name)
  invisible(NULL)
}


# ---------------------------------------------------
# 4. Run parallel
# ---------------------------------------------------
plan(multisession, workers = 5)

tictoc::tic()
future_lapply(
  1:5, ## replicates
  FUN = function(i) {
    SPHERE_iteration_safe(
      rep_id    = i, run_files = run_files, base_seed = 29,
      out_dir   = "sim_res")
  },
  future.seed = TRUE
)
tictoc::toc()


