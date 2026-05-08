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


# ===================================================
# Competing Methods: SPARK, HEARTSVG, SPARKX
# ===================================================

# ---------------------------------------------------
# 1. Configuration
# ---------------------------------------------------
sim_data_dir   <- file.path("SPHERE_sim_data")
base_seed      <- 29
target_pattern <- "hotspot"
target_n       <- 250
target_p       <- 300
file_prefix    <- sprintf("spot%d_gene%d", target_n, target_p)
all_files      <- list.files(sim_data_dir, pattern = "\\.RData$", full.names = TRUE, recursive = TRUE)
run_files      <- all_files[grepl(file_prefix, all_files) & grepl(target_pattern, all_files)]

# ---------------------------------------------------
# 2. Core analysis function — all three methods
# ---------------------------------------------------
competing_analyze_one <- function(f, base_seed = 29) {
  source("hpc_sim_SPHERE.R")
  load(f)
  
  Y      <- sim_data$Y
  spots  <- sim_data$spots
  z_true <- sim_data$Z
  p      <- ncol(Y)
  rep_id <- sim_data$seed - base_seed
  
  # --- Run all three methods ---
  hsvg  <- heartsvg_mymodel(Y, spots)
  sprk  <- spark_mymodel(Y, spots)
  sprkx <- spark_x_mymodel(Y, spots)
  
  # --- Classify SE genes (adjusted p-value < 0.05) ---
  classify <- function(adj_pval, gene_names, z_true) {
    z_est <- ifelse(adj_pval < 0.05, 2, 1)
    TP <- sum(z_est == 2 & z_true == 2)
    FP <- sum(z_est == 2 & z_true == 1)
    FN <- sum(z_est == 1 & z_true == 2)
    TN <- sum(z_est == 1 & z_true == 1)
    list(z_est = z_est, TP = TP, FP = FP, FN = FN, TN = TN)
  }
  
  hsvg_cls  <- classify(hsvg$p_adj,            hsvg$gene,        z_true)
  sprk_cls  <- classify(sprk$adjusted_pvalue,   rownames(sprk),   z_true)
  sprkx_cls <- classify(sprkx$adjustedPval,     rownames(sprkx),  z_true)
  
  # --- Build result lists ---
  build_result <- function(cls, method_output, method_name) {
    list(
      sim_par    = sim_data$param,
      rep        = rep_id,
      seed       = sim_data$seed,
      G          = sim_data$G,
      rho        = sim_data$param$rho,
      z_true     = z_true,
      z_est      = cls$z_est,
      se_idx     = sim_data$se_idx,
      method     = method_name,
      method_out = method_output,
      TP = cls$TP, FP = cls$FP, FN = cls$FN, TN = cls$TN
    )
  }
  
  list(
    HEARTSVG = build_result(hsvg_cls,  hsvg,  "HEARTSVG"),
    SPARK    = build_result(sprk_cls,  sprk,  "SPARK"),
    SPARKX   = build_result(sprkx_cls, sprkx, "SPARKX")
  )
}

# ---------------------------------------------------
# 3. Safe wrapper
# ---------------------------------------------------
safe_competing_analyze <- purrr::safely(competing_analyze_one, otherwise = NULL)

# ---------------------------------------------------
# 4. Iteration wrapper
# ---------------------------------------------------
competing_iteration_safe <- function(rep_id, run_files, base_seed = 29,
                                     out_dir = "/data/sarfofosue/SPHERE_sim_results") {
  
  rep_tag <- sprintf("rep%02d", rep_id)
  f <- run_files[grepl(rep_tag, run_files)]
  
  if (length(f) == 0) {
    message("No file found for rep ", rep_id)
    return(invisible(NULL))
  }
  if (length(f) > 1) {
    message("Multiple files for rep ", rep_id, " — using first")
    f <- f[1]
  }
  
  safe_res <- safe_competing_analyze(f, base_seed = base_seed)
  
  # SUCCESS
  if (!is.null(safe_res$result)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    base_name <- basename(f)
    for (method_name in names(safe_res$result)) {
      result <- safe_res$result[[method_name]]
      fname <- gsub("^spot", "result_spot", base_name)
      fname <- gsub("\\.RData$", paste0("_", method_name, ".rds"), fname)
      saveRDS(result, file.path(out_dir, fname))
      message("Saved: ", fname)
    }
    return(invisible(NULL))
  }
  
  # FAILURE
  err_dir <- file.path(out_dir, "errors")
  dir.create(err_dir, recursive = TRUE, showWarnings = FALSE)
  log_name <- paste0("ERROR_competing_", gsub("\\.RData$", ".log", basename(f)))
  
  writeLines(
    c("===== COMPETING METHODS FAILED =====",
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
# 5. Run parallel
# ---------------------------------------------------

tic()
lapply(1:1, function(i) {
  competing_iteration_safe(
    rep_id    = i,
    run_files = run_files,
    base_seed = 29,
    out_dir   = "sim_res"
  )
})
toc()








