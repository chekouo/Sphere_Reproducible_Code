# ============================================================================
# SPHERE: Spatially Expressed Gene Detection in Human Breast Cancer
# ============================================================================
# Main real-data analysis with the SPHERE package:
#   1. Load the breast cancer data
#   2. Prepare counts, spot coordinates, library sizes and pathway labels
#   3. Fit SPHERE (with pathways) and SPHERE-NP (no pathways)
#   4. Call SE genes at Bayesian FDR 5% and compare the two models
#   5. Save all results in one .rds file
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
seed          <- 84          # sampler seed
knots         <- 50          # knots for the low-rank GP
car_type      <- "car"       # "car" (Leroux CAR) or "sparse_car" (sparse proper CAR)
fdr_alpha     <- 0.05        # target Bayesian FDR for SE calls
run_np        <- TRUE        # also fit SPHERE-NP for comparison
out_file      <- sprintf("SPHERE_BrC_results_w%d_s%d_c%d_%s.rds",
                         iter_warmup, iter_sampling, chains, car_type)


# ---------------------------------------------------
# 2. Load data
# ---------------------------------------------------
load("Paper_Real_Data/humanBrC_paper.RData")


# ---------------------------------------------------
# 3. Prepare expression data, spots and library sizes
# ---------------------------------------------------
BrC_count_data <- human_BrC$BrC_paper_data[-13, ] |> as.matrix()   # spot 13 removed, as before
BrC_spots      <- as.matrix(human_BrC$BrC_spots[-13, ])[, 1:2]
BrC_count_data <- round(BrC_count_data)                            # Poisson likelihood needs integer counts
BrC_Ni         <- rowSums(BrC_count_data)                          # library size of each spot
n <- nrow(BrC_count_data)
p <- ncol(BrC_count_data)
gene_names <- colnames(BrC_count_data)

if (any(BrC_Ni <= 0)) stop("Some spots have zero total counts; remove them first.")
cat("Spots:", n, "| Genes:", p, "| Library size range:", paste(range(BrC_Ni), collapse = " - "), "\n")


# ---------------------------------------------------
# 4. Pathway labels (KEGG groups, in the gene order of the count matrix)
# ---------------------------------------------------
pathway_groups <- as.character(human_BrC$BrC_pathway_final[[1]])
pathway_genes  <- as.character(human_BrC$BrC_pathway_final[[2]])
BrC_gene_grp   <- pathway_groups[match(gene_names, pathway_genes)]
missing_grp    <- is.na(BrC_gene_grp) | trimws(BrC_gene_grp) == ""
BrC_gene_grp[missing_grp] <- paste0("UNASSIGNED_", which(missing_grp))   # isolated genes
names(BrC_gene_grp) <- gene_names

path_size <- table(BrC_gene_grp)
cat("Pathway edges:", sum(choose(path_size, 2)),
    "| Isolated genes:", sum(path_size == 1),
    "| Pathways with 2+ genes:", sum(path_size > 1), "\n")


# ---------------------------------------------------
# 5. Fit SPHERE and SPHERE-NP
# ---------------------------------------------------
# Priors and sampler settings as used for the reported results.
mu_int <- median(sweep(log(pmax(BrC_count_data, 0.5)), 1, log(BrC_Ni), "-"))   # median log count per unit library size

fit_args <- list(
  data_mat      = BrC_count_data,
  spot          = BrC_spots,
  gene_group    = BrC_gene_grp,
  N_i           = BrC_Ni,
  car_type      = car_type,
  iter_warmup   = iter_warmup,
  iter_sampling = iter_sampling,
  chains        = chains,
  seed          = seed,
  knots         = knots,
  refresh       = 200,
  # ---- Priors ---- (You need to tune this values)
  mu_intercept    = mu_int,      sd_intercept    = 1,   # mu0 ~ N(mu_int, 1^2)
  mu_beta_sig     = 0,           sd_beta_sig     = 1,   # sigma_beta ~ N+(0, 1^2)
  mu_noise        = 0,           sd_noise        = 1,   # sigma_epsilon_j ~ N+(0, 1^2)
  mu_gp_amplitude = 0,           sd_gp_amplitude = 2,   # sigma_eta_j ~ N+(0, 2^2)
  alpha0_mean     = qlogis(1/3), alpha0_sd       = 1,   # alpha0 ~ N(logit(1/3), 1^2)
  mu_u_sig        = 0,           sd_u_sig        = 1,   # sigma_u ~ N+(0, 1^2)
  shape_rho_u     = 1,           rate_rho_u      = 1    # rho_u ~ Beta(1, 1)
)

BrC_fit <- do.call(fit_sphere, c(fit_args, list(use_pathway = TRUE)))        # SPHERE
cat("SPHERE completed in", round(BrC_fit$runtime / 3600, 2), "hours.\n")

BrC_fit_np <- NULL
if (run_np) {
  BrC_fit_np <- do.call(fit_sphere, c(fit_args, list(use_pathway = FALSE)))  # SPHERE-NP
  cat("SPHERE-NP completed in", round(BrC_fit_np$runtime / 3600, 2), "hours.\n")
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

high_rhat    <- check_convergence(BrC_fit, "SPHERE")
high_rhat_np <- if (run_np) check_convergence(BrC_fit_np, "SPHERE-NP") else NULL


# ---------------------------------------------------
# 7. SE genes at Bayesian FDR
# ---------------------------------------------------
se_calls <- bayes_fdr_select(BrC_fit$prob_SE, alpha = fdr_alpha)
se_genes <- names(se_calls)[se_calls == 1]
cat("\nSPHERE SE genes at FDR", fdr_alpha, ":", length(se_genes), "of", p, "\n")

gene_results <- data.frame(
  gene           = gene_names,
  pathway        = BrC_gene_grp,
  prob_SE_SPHERE = as.numeric(BrC_fit$prob_SE),
  SE_SPHERE      = as.integer(se_calls),
  row.names      = NULL
)

if (run_np) {
  se_calls_np <- bayes_fdr_select(BrC_fit_np$prob_SE, alpha = fdr_alpha)
  gene_results$prob_SE_NP <- as.numeric(BrC_fit_np$prob_SE)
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
plot_gene_data(BrC_count_data, BrC_spots, genes = head(gene_results$gene, 4), nrow = 1)


# ---------------------------------------------------
# 9. Save results
# ---------------------------------------------------
final_BrC_results <- list(
  settings     = list(iter_warmup = iter_warmup, iter_sampling = iter_sampling, chains = chains,
                      seed = seed, knots = knots, car_type = car_type, fdr_alpha = fdr_alpha,
                      removed_spot = 13),
  data         = list(Y = BrC_count_data, spots = BrC_spots, N_i = BrC_Ni, gene_grp = BrC_gene_grp),
  SPHERE       = BrC_fit,
  SPHERE_NP    = BrC_fit_np,
  gene_results = gene_results,
  pathway_se   = pathway_se,
  se_genes     = se_genes,
  high_rhat    = list(SPHERE = high_rhat, SPHERE_NP = high_rhat_np)
)

saveRDS(final_BrC_results, file = out_file)
cat("\nResults saved to", out_file, "\n")