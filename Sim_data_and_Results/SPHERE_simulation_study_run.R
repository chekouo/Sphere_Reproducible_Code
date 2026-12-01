# ============================================================================
# SPHERE: fit one simulated dataset
# ============================================================================
# Takes one simulated dataset from the slim files, fits SPHERE (with the pathway
# prior) and SPHERE-NP (without it) with fit_sphere(), runs SPARK, SPARK-X, HEARTSVG
# and nnSVG on the same data, and reports the SE genes of every method.
# ============================================================================

setwd("~/Sim_data_and_Results/")
# ---------------------------------------------------
# 0. Load packages
# ---------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(SPHERE, SPARK, HEARTSVG, nnSVG, Matrix)


# ---------------------------------------------------
# 1. Choose the dataset 
# (This is where we change n, p, design and scenario)
# ---------------------------------------------------
design   <- "model"        # "model" or "pattern"
pattern  <- "hotspot"      # pattern-based design only: "hotspot" or "gradient"
n_spots  <- 100            # 100 or 250
n_genes  <- 250            # 250 or 500
scenario <- "S1"           # S1-S5 (S4 and S5 only in the model-based design at n = 100, p = 250)
network  <- "true"         # "true", "rewired" or "permuted" (rewired and permuted only at n = 100, p = 250)
rep_id   <- 1              # replicate 1-20

slim_dir  <- c(model = "slim_reps_mod", pattern = "slim_reps_patt")[[design]] # folder for the design (either /slim_reps_mod or /slim_reps_patt)
scen_code <- c(S1 = "E1", S2 = "E3", S3 = "C3", S4 = "E2", S5 = "E4")      # folder names in the slim files
files <- list.files(slim_dir, pattern = "^SPHERE.*\\.rds$", full.names = TRUE, recursive = TRUE)
file  <- files[grepl(sprintf("_n%d_p%d_", n_spots, n_genes), basename(files)) &
                 grepl(paste0("_net_", network), basename(files)) &
                 basename(dirname(files)) == scen_code[[scenario]] &
                 grepl(sprintf("_rep%03d_", rep_id), basename(files)) &
                 (design == "model" | grepl(pattern, files))][1]

# ---------------------------------------------------
# 2. Load the data
# ---------------------------------------------------
sim   <- readRDS(file)$data
Y     <- sim$Y                                  # counts: spots x genes
spots <- as.matrix(sim$spots[, c("x", "y")])    # spot coordinates
N_i   <- sim$N_i                                # library sizes
truth <- sim$truth                              # true SE status (1 = SE)

# Pathway membership (genes x pathways). For the rewired and permuted networks it is rebuilt
# from the network used in the fit (one two-gene pathway per edge). A gene in no pathway gets its own.
M <- if (network == "true") sim$pathway_membership else {
  e <- which(upper.tri(sim$W_fit) & sim$W_fit > 0, arr.ind = TRUE)
  m <- matrix(0L, ncol(Y), nrow(e)); m[cbind(e[, 1], seq_len(nrow(e)))] <- 1L; m[cbind(e[, 2], seq_len(nrow(e)))] <- 1L; m
}
iso <- which(rowSums(M) == 0)
if (length(iso)) M <- cbind(M, diag(ncol(Y))[, iso, drop = FALSE])


# ---------------------------------------------------
# 3. Fit SPHERE and SPHERE-NP
# ---------------------------------------------------
fit_args <- list(
  data_mat           = Y,
  spot               = spots,
  N_i                = N_i,
  pathway_membership = M,
  car_type           = "car",   
  iter_warmup        = 1000,
  iter_sampling      = 2000,
  chains             = 3,
  seed               = 1,
  knots              = 50,
  refresh            = 200
  # Priors: leave out to use the fit_sphere() defaults, or set them here, for example
  # sd_noise = 0.5, sd_gp_amplitude = 0.4, sd_beta_sig = 0.5,
  # alpha0_mean = qlogis(0.2), alpha0_sd = 1, sd_u_sig = 1.5, shape_rho_u = 1, rate_rho_u = 1
)

fit    <- do.call(fit_sphere, c(fit_args, list(use_pathway = TRUE)))    # SPHERE
fit_np <- do.call(fit_sphere, c(fit_args, list(use_pathway = FALSE)))   # SPHERE-NP


# ---------------------------------------------------
# 4. Competing methods: SPARK, SPARK-X, HEARTSVG and nnSVG
# ---------------------------------------------------
genes   <- colnames(Y)
spot_id <- paste0("loc", seq_len(nrow(Y)))
loc     <- data.frame(x = spots[, 1], y = spots[, 2], row.names = spot_id)
pv      <- function(p, g) unname(setNames(p, g)[genes])            # raw p-value per gene (NA if dropped)

spk <- CreateSPARKObject(counts = `colnames<-`(t(Y), spot_id), location = loc, percentage = 0.1, min_total_counts = 10)
spk@lib_size <- colSums(spk@counts)
spk <- spark.test(spark.vc(spk, covariates = NULL, lib_size = spk@lib_size, verbose = FALSE), check_positive = TRUE, verbose = FALSE)
p_SPARK <- pv(spk@res_mtest$combined_pvalue, rownames(spk@res_mtest))

spkx <- sparkx(`colnames<-`(as(t(Y), "sparseMatrix"), spot_id), as.matrix(loc), numCores = 1, option = "mixture", verbose = FALSE)
p_SPARKX <- pv(spkx$res_mtest$combinedPval, rownames(spkx$res_mtest))

hsg <- heartsvg(data.frame(row = loc$x, col = loc$y, Y, row.names = spot_id, check.names = FALSE), scale = TRUE)
p_HEARTSVG <- pv(hsg$pval, hsg$gene)

logcounts <- t(log1p(sweep(Y, 1, N_i, "/") * median(N_i))); rownames(logcounts) <- genes
nns <- nnSVG(input = logcounts, spatial_coords = spots, n_threads = 2)
p_nnSVG <- pv(nns[, "pval"], rownames(nns))


# ---------------------------------------------------
# 5. Results: SE genes at a nominal FDR of 0.05
# ---------------------------------------------------
# SPHERE and SPHERE-NP: Bayesian FDR. Other methods: Benjamini-Hochberg on the raw p-values.
results <- function(score, call) {
  r <- rank(score); n1 <- sum(truth)
  c(SE_genes = sum(call), TPR = mean(call[truth == 1]), FDR = if (sum(call)) mean(truth[call] == 0) else 0,
    AUC = (sum(r[truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * sum(truth == 0)))
}
sphere_res <- function(prob) results(prob, bayes_fdr_select(prob, alpha = 0.05) == 1)
pval_res   <- function(p) results(-ifelse(is.na(p), 1, p), !is.na(p) & p.adjust(p, "BH") <= 0.05)

round(rbind(SPHERE      = sphere_res(fit$prob_SE),
            `SPHERE-NP` = sphere_res(fit_np$prob_SE),
            SPARK       = pval_res(p_SPARK),
            `SPARK-X`   = pval_res(p_SPARKX),
            HEARTSVG    = pval_res(p_HEARTSVG),
            nnSVG       = pval_res(p_nnSVG)), 3)