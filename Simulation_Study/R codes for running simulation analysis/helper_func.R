

pal <- colorRampPalette(c('#00274c', '#00274c',"lightyellow2",'#ffcb05','#ffcb05'))


# SPARK
#-----------------------------------------------------------------------
spark_mymodel <- function(count, loc) {
  rownames(count) <- paste0("loc", 1:nrow(count))
  rawcount <- t(count)
  rownames(loc) <- colnames(rawcount)
  ## filter genes and cells/spots and
  spark <- CreateSPARKObject(
    counts = rawcount, location = loc,
    percentage = 0.1, min_total_counts = 10
  )
  ## total counts for each cell/spot
  spark@lib_size <- apply(spark@counts, 2, sum)
  tictoc::tic()
  spark <- spark.vc(spark,
                    covariates = NULL, lib_size = spark@lib_size,
                    num_core = 5, verbose = FALSE
  )
  spark <- spark.test(spark,
                      check_positive = T,
                      verbose = FALSE
  )
  tictoc::toc()
  closeAllConnections()
  spark@res_mtest[, c("combined_pvalue", "adjusted_pvalue")]
}

# SPARK-X
#-----------------------------------------------------------------------
spark_x_mymodel <- function(count, loc) {
  
  tictoc::tic()
  n <- nrow(loc)
  countdata           <- as(t(count), "sparseMatrix") 
  colnames(countdata) <- paste0("loc",1:n)
  location            <- as.matrix(loc)
  
  sparkx      <- sparkx(countdata,location,numCores=1,option="mixture", verbose = FALSE)
  tictoc::toc()
  closeAllConnections()
  round(sparkx$res_mtest, 5)
}

# HEARTSVG
#-----------------------------------------------------------------------
heartsvg_mymodel <- function(count, loc) {
  tictoc::tic()
  # Rename x → row and y → col
  loc <- loc %>% dplyr::rename(row = x, col = y)
  
  n <- nrow(loc)
  full_hsg <- cbind(loc, count)
  rownames(full_hsg) <- paste0("loc", 1:n)
  
  # Run HEARTSVG
  h_svg <- heartsvg(full_hsg, scale = TRUE)
  
  tictoc::toc()
  closeAllConnections()
  
  # Round numeric output
  h_svg %>% dplyr::mutate(across(where(is.numeric), ~ round(.x, 4)))
}



create_car_beta2 <- function(num_genes, gene_grp, rho = 0.9, tau_beta = 1) {
  stopifnot(length(gene_grp) == num_genes)
  
  # adjacency: connect genes in same pathway
  W <- matrix(0, num_genes, num_genes)
  for (i in 1:(num_genes - 1)) {
    for (j in (i + 1):num_genes) {
      if (gene_grp[i] == gene_grp[j]) {
        W[i, j] <- 1
        W[j, i] <- 1
      }
    }
  }
  
  deg <- rowSums(W)
  D <- diag(deg)
  
  # Base CAR precision (before scaling)
  Q0 <- D - rho * W
  
  # Handle isolated genes: iid Normal with precision tau_beta
  iso <- which(deg == 0)
  if (length(iso) > 0) Q0[iso, iso] <- 1
  
  # Symmetrize & scale
  Q <- tau_beta * (Q0 + t(Q0))/2
  
  # Check PD
  ev <- eigen(Q, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0) {
    stop(sprintf("Q is not positive definite; min eigenvalue = %.3e. Reduce rho.", min(ev)))
  }
  
  # Sample Beta ~ N(0, Q^{-1}) via Cholesky solve
  R <- chol(Q)                        # upper triangular
  z <- rnorm(num_genes)
  Beta <- backsolve(R, z, transpose=TRUE)  # solves R' x = z
  Beta <- backsolve(R, Beta)               # solves R  beta = x  => beta = Q^{-1/2} z
  
  Beta
}


sim_gs_eta2 <- function(spots, num_genes, tau_gs, ell_gs, nugget = 1e-6) {
  
  n <- nrow(spots)
  
  if (length(tau_gs) != num_genes || length(ell_gs) != num_genes) {
    stop("tau_gs and ell_gs must have length num_genes")
  }
  
  c_mat <- matrix(0, n, num_genes)
  
  dist_sq <- as.matrix(dist(spots))^2
  
  for (j in 1:num_genes) {
    
    K_j <- tau_gs[j] * exp(-dist_sq / (2 * ell_gs[j]^2))
    
    # add nugget for numerical stability
    diag(K_j) <- diag(K_j) + nugget
    
    # Cholesky sampling (more stable than mvrnorm)
    R <- chol(K_j)
    z <- rnorm(n)
    c_mat[, j] <- t(R) %*% z
  }
  
  return(c_mat)
}




filter_columns_by_sum <- function(df, threshold = 10, keep_first = TRUE) {
  # Convert to data.table for convenience
  library(data.table)
  dt <- as.data.table(df)
  
  # Identify columns to check (skip first if keep_first = TRUE)
  if (keep_first) {
    numeric_part <- dt[, -1, with = FALSE]
    sums <- colSums(numeric_part, na.rm = TRUE)
    cols_keep <- c(names(dt)[1], names(numeric_part)[sums > threshold])
  } else {
    sums <- colSums(dt, na.rm = TRUE)
    cols_keep <- names(dt)[sums > threshold]
  }
  # Return filtered table
  return(dt[, ..cols_keep])
}


rel_expr1 <- function(x) {
  q05 <- quantile(x, 0.05, na.rm = TRUE)
  q95 <- quantile(x, 0.95, na.rm = TRUE)
  scaled <- (x - q05) / (q95 - q05)
  scaled[scaled < 0] <- 0
  scaled[scaled > 1] <- 1
  return(scaled)
}



plot_spatial_genes <- function(paper_data, spots, gene_subset, pal_fn,
                               ncol = 5, point_size = 4) {
  
  genes_num <- sapply(paper_data[, ..gene_subset], as.numeric)
  
  dat_long <- bind_cols(spots, as.data.frame(genes_num)) |>
    mutate(across(-c(x, y), ~ rel_expr1(.x))) |>
    pivot_longer(-c(x, y), names_to = "Gene", values_to = "expression")
  
  ggplot(dat_long, aes(x, y, color = expression)) +
    geom_point(size = point_size, alpha = 0.8) +
    scale_color_gradientn(
      colours = pal_fn(3),
      values  = scales::rescale(c(0, 0.5, 0.55, 1)),
      limits  = c(0, 1)
    ) +
    labs(color = "Relative\nExpression") +
    facet_wrap(~ Gene, ncol = ncol) +
    theme(
      axis.title  = element_blank(),
      axis.text   = element_blank(),
      axis.ticks  = element_blank(),
      plot.title  = element_text(face = "bold", hjust = 0.5),
      plot.margin = margin(0, 0, 0, 0, "pt")
    )
}


run_go_enrichment <- function(gene_symbols, org_db = org.Hs.eg.db,
                              pval = 0.05, qval = 0.05) {
  gene_entrez <- bitr(gene_symbols, fromType = "SYMBOL",
                      toType = "ENTREZID", OrgDb = org_db)
  
  enrichGO(
    gene          = gene_entrez$ENTREZID,
    OrgDb         = org_db,
    ont           = "ALL",
    keyType       = "ENTREZID",
    pvalueCutoff  = pval,
    pAdjustMethod = "BH",
    qvalueCutoff  = qval,
    readable      = TRUE,
    pool          = TRUE
  )
}

plot_go_bar <- function(go_res, n_cat = 10, font_size = 9) {
  barplot(go_res, showCategory = n_cat, split = "ONTOLOGY", font.size = font_size) +
    facet_grid(ONTOLOGY ~ ., scales = "free")
}

plot_go_cnet <- function(go_res, n_cat = 20) {
  cnetplot(go_res, showCategory = n_cat, color_edge = "category") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}


