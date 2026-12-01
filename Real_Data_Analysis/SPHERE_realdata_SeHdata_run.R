# ============================================================================
# SPHERE: Spatially Expressed Gene Detection in Mouse Hippocampus
# ============================================================================
# Main real-data analysis with the SPHERE package:
#   1. Load the mouse hippocampus data
#   2. Prepare counts, spot coordinates, library sizes and pathway labels
#   3. Fit SPHERE (with pathways) and SPHERE-NP (no pathways)
#   4. Check convergence
#   5. Call SE genes at Bayesian FDR 5% and compare the two models
#   6. Save all results in one .rds file
#
# NOTE: Running the full model fit may take several hours up to a day or two.
# ============================================================================


# ---------------------------------------------------
# 0. Load package
# ---------------------------------------------------
library(SPHERE)


# ---------------------------------------------------
# 1. Analysis settings (change here only)
# ---------------------------------------------------
iter_warmup   <- 3000        # warmup (burn-in) per chain
iter_sampling <- 5000        # posterior draws per chain
chains        <- 4           # number of MCMC chains
seed          <- 89          # sampler seed
knots         <- 50          # knots for the low-rank GP
car_type      <- "car"       # "car" (Leroux CAR) or "sparse_car" (sparse proper CAR)
fdr_alpha     <- 0.05        # target Bayesian FDR for SE calls
run_np        <- TRUE        # also fit SPHERE-NP for comparison
out_file      <- sprintf("SPHERE_SeH_results_w%d_s%d_c%d_%s.rds",
                         iter_warmup, iter_sampling, chains, car_type)


# ---------------------------------------------------
# 2. Load data
# ---------------------------------------------------
load("Paper_Real_Data/mousehippoSeH_paper.RData")


# ---------------------------------------------------
# 3. Prepare expression data, spots and library sizes
# ---------------------------------------------------
SeH_count_data <- mousehippo_SeH$SeH_paper_data |> as.matrix()
SeH_spots      <- as.matrix(mousehippo_SeH$SeH_spots)[, 1:2]
SeH_count_data <- round(SeH_count_data)                            # Poisson likelihood needs integer counts
SeH_Ni         <- rowSums(SeH_count_data)                          # library size of each spot
n <- nrow(SeH_count_data)
p <- ncol(SeH_count_data)
gene_names <- colnames(SeH_count_data)

if (any(SeH_Ni <= 0)) stop("Some spots have zero total counts; remove them first.")
cat("Spots:", n, "| Genes:", p, "| Library size range:", paste(range(SeH_Ni), collapse = " - "), "\n")


# ---------------------------------------------------
# 4. Pathway labels (KEGG groups, in the gene order of the count matrix)
# ---------------------------------------------------
pathway_groups <- as.character(mousehippo_SeH$SeH_pathway_final[[1]])
pathway_genes  <- as.character(mousehippo_SeH$SeH_pathway_final[[2]])
SeH_gene_grp   <- pathway_groups[match(gene_names, pathway_genes)]
missing_grp    <- is.na(SeH_gene_grp) | trimws(SeH_gene_grp) == ""
SeH_gene_grp[missing_grp] <- paste0("UNASSIGNED_", which(missing_grp))   # isolated genes
names(SeH_gene_grp) <- gene_names

path_size <- table(SeH_gene_grp)
cat("Pathways with 2+ genes:", sum(path_size > 1), "| Isolated genes:", sum(missing_grp), "\n")


# ---------------------------------------------------
# 5. Fit SPHERE and SPHERE-NP
# ---------------------------------------------------
# Initial values use the fit_sphere() defaults (set from the data).
mu_int <- median(log(pmax(SeH_count_data, 0.5)) - log(SeH_Ni))   # median log rate, centre of the mu0 prior

fit_args <- list(
  data_mat      = SeH_count_data,
  spot          = SeH_spots,
  gene_group    = SeH_gene_grp,
  N_i           = SeH_Ni,
  car_type      = car_type,
  iter_warmup   = iter_warmup,
  iter_sampling = iter_sampling,
  chains        = chains,
  seed          = seed,
  knots         = knots,
  refresh       = 200,
  # ---- Priors ----
  mu_intercept    = mu_int,      sd_intercept    = 2,     # mu0 ~ N(mu_int, 2^2)
  mu_beta_sig     = 0,           sd_beta_sig     = 1,     # sigma_beta ~ N+(0, 1^2)
  mu_noise        = 0,           sd_noise        = 1,     # sigma_epsilon_j ~ N+(0, 1^2)
  mu_gp_amplitude = 0,           sd_gp_amplitude = 0.4,   # sigma_eta_j ~ N+(0, 0.4^2)
  alpha0_mean     = 0,           alpha0_sd       = 1.5,   # alpha0 ~ N(0, 1.5^2)
  mu_u_sig        = 0,           sd_u_sig        = 2,     # sigma_u ~ N+(0, 2^2)
  shape_rho_u     = 1,           rate_rho_u      = 1      # rho_u ~ Beta(1, 1)
)

SeH_fit <- do.call(fit_sphere, c(fit_args, list(use_pathway = TRUE)))        # SPHERE
cat("SPHERE completed in", round(SeH_fit$runtime / 3600, 2), "hours.\n")

SeH_fit_np <- NULL
if (run_np) {
  SeH_fit_np <- do.call(fit_sphere, c(fit_args, list(use_pathway = FALSE)))  # SPHERE-NP
  cat("SPHERE-NP completed in", round(SeH_fit_np$runtime / 3600, 2), "hours.\n")
}


# ---------------------------------------------------
# 6. Convergence diagnostics
# ---------------------------------------------------
check_convergence <- function(fit, label) {
  s <- fit$summary
  key <- s[s$variable %in% c("mu0", "alpha0", "sigma_beta", "rho_u", "sigma_u[1]"),
           c("variable", "mean", "q2.5", "q97.5", "rhat", "ess_bulk")]
  cat("\n====", label, "====\n")
  print(key, digits = 3)
  cat("Max Rhat (all parameters):", round(max(s$rhat, na.rm = TRUE), 3), "\n")
  cat("Parameters with Rhat > 1.05:", sum(s$rhat > 1.05, na.rm = TRUE), "\n")
  cat("Divergent transitions:", sum(fit$sampler_diag$num_divergent), "\n")
  cat("Max treedepth hits:", sum(fit$sampler_diag$num_max_treedepth), "\n")
  invisible(s[!is.na(s$rhat) & s$rhat > 1.05, c("variable", "mean", "rhat", "ess_bulk")])
}

high_rhat    <- check_convergence(SeH_fit, "SPHERE")
high_rhat_np <- if (run_np) check_convergence(SeH_fit_np, "SPHERE-NP") else NULL


# ---------------------------------------------------
# 7. SE genes at Bayesian FDR
# ---------------------------------------------------
se_calls <- bayes_fdr_select(SeH_fit$prob_SE, alpha = fdr_alpha)
se_genes <- names(se_calls)[se_calls == 1]
cat("\nSPHERE SE genes at FDR", fdr_alpha, ":", length(se_genes), "of", p, "\n")

gene_results <- data.frame(
  gene           = gene_names,
  pathway        = SeH_gene_grp,
  prob_SE_SPHERE = as.numeric(SeH_fit$prob_SE),
  SE_SPHERE      = as.integer(se_calls),
  row.names      = NULL
)

if (run_np) {
  se_calls_np <- bayes_fdr_select(SeH_fit_np$prob_SE, alpha = fdr_alpha)
  gene_results$prob_SE_NP <- as.numeric(SeH_fit_np$prob_SE)
  gene_results$SE_NP      <- as.integer(se_calls_np)
  cat("SPHERE-NP SE genes at FDR", fdr_alpha, ":", sum(se_calls_np), "of", p, "\n")
  cat("\nAgreement of SE calls (rows: SPHERE, columns: SPHERE-NP):\n")
  print(table(SPHERE = se_calls, SPHERE_NP = se_calls_np))
}

gene_results <- gene_results[order(-gene_results$prob_SE_SPHERE), ]
cat("\nTop 20 genes by SPHERE posterior SE probability:\n")
print(head(gene_results, 20), row.names = FALSE, digits = 3)

# SE genes per pathway (pathways with at least one SE gene)
pathway_se <- aggregate(cbind(n_genes = 1, n_SE = SE_SPHERE) ~ pathway, data = gene_results, FUN = sum)
pathway_se <- pathway_se[pathway_se$n_SE > 0, ]
pathway_se <- pathway_se[order(-pathway_se$n_SE), ]
cat("\nPathways with SE genes (SPHERE):\n")
print(pathway_se, row.names = FALSE)


# ---------------------------------------------------
# 8. Spatial expression of the top SE genes
# ---------------------------------------------------
plot_gene_data(SeH_count_data, SeH_spots, genes = head(gene_results$gene, 4), nrow = 1)


# ---------------------------------------------------
# 9. Save results
# ---------------------------------------------------
final_SeH_results <- list(
  settings     = list(iter_warmup = iter_warmup, iter_sampling = iter_sampling, chains = chains,
                      seed = seed, knots = knots, car_type = car_type, fdr_alpha = fdr_alpha),
  data         = list(Y = SeH_count_data, spots = SeH_spots, N_i = SeH_Ni, gene_grp = SeH_gene_grp),
  SPHERE       = SeH_fit,
  SPHERE_NP    = SeH_fit_np,
  gene_results = gene_results,
  pathway_se   = pathway_se,
  se_genes     = se_genes,
  high_rhat    = list(SPHERE = high_rhat, SPHERE_NP = high_rhat_np)
)

saveRDS(final_SeH_results, file = out_file)
cat("\nResults saved to", out_file, "\n")