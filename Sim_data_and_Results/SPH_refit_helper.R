# ================================================================
# SPHERE simulations: helper functions for SPHERE_sim_refit.R
# ----------------------------------------------------------------
# Only the functions the refit script needs, copied unchanged from SPH_final_helper.R:
#   spark_mymodel, spark_x_mymodel, heartsvg_mymodel   run the competing methods
#   standardize_method_output                          one p-value per gene for each method
#   close_new_connections                              used by heartsvg_mymodel
# Needs the packages dplyr, SPARK and HEARTSVG.
# ================================================================

library(dplyr)

close_new_connections <- function() {
  before <- as.integer(rownames(showConnections(all = TRUE)))
  function() {
    now <- as.integer(rownames(showConnections(all = TRUE)))
    for (con in setdiff(now, before)) try(close(getConnection(con)), silent = TRUE)
  }
}

spark_mymodel <- function(count, loc) {
  cleanup <- close_new_connections()
  on.exit(cleanup(), add = TRUE)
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
                    num_core = getOption("sphere.spark_cores", 1), verbose = FALSE
  )
  spark <- spark.test(spark,
                      check_positive = T,
                      verbose = FALSE
  )
  tictoc::toc()
  spark@res_mtest[, c("combined_pvalue", "adjusted_pvalue")]
}

spark_x_mymodel <- function(count, loc) {
  cleanup <- close_new_connections()
  on.exit(cleanup(), add = TRUE)
  tictoc::tic()
  n <- nrow(loc)
  countdata           <- as(t(count), "sparseMatrix")
  colnames(countdata) <- paste0("loc",1:n)
  location            <- as.matrix(loc)
  
  sparkx      <- sparkx(countdata,location,numCores=1,option="mixture", verbose = FALSE)
  tictoc::toc()
  round(sparkx$res_mtest, 5)
}

heartsvg_mymodel <- function(count, loc) {
  cleanup <- close_new_connections()
  on.exit(cleanup(), add = TRUE)
  tictoc::tic()
  # Rename x -> row and y -> col
  loc <- loc %>% dplyr::rename(row = x, col = y)
  
  n <- nrow(loc)
  full_hsg <- cbind(loc, count)
  rownames(full_hsg) <- paste0("loc", 1:n)
  
  # Run HEARTSVG
  h_svg <- heartsvg(full_hsg, scale = TRUE)
  
  tictoc::toc()
  
  # Round numeric output
  h_svg %>% dplyr::mutate(across(where(is.numeric), ~ round(.x, 4)))
}

standardize_method_output <- function(res, method, gene_names) {
  method <- match.arg(method, c("SPHERE", "SPARK", "SPARK-X", "HEARTSVG", "BOOST-GP", "nnSVG"))
  if (anyDuplicated(gene_names)) stop("gene_names must be unique.", call. = FALSE)
  P <- length(gene_names)
  if (method == "SPHERE") {
    if (length(res) != P) stop("SPHERE prob_SE must have one value per gene, in gene_names order.", call. = FALSE)
    out <- data.frame(
      gene = gene_names, pval = NA_real_, prob = as.numeric(res), padj_native = NA_real_,
      key1 = -as.numeric(res), key2 = 0
    )
  } else {
    res <- as.data.frame(res, stringsAsFactors = FALSE)
    gene <- if ("gene" %in% colnames(res)) as.character(res$gene) else rownames(res)
    pick <- function(nm, required = TRUE) {
      if (nm %in% colnames(res)) {
        return(as.numeric(res[[nm]]))
      }
      if (required) {
        stop(sprintf(
          "%s output has no column '%s'. Columns: %s", method, nm,
          paste(colnames(res), collapse = ", ")
        ), call. = FALSE)
      }
      rep(0, nrow(res))
    }
    out <- switch(method,
                  "SPARK" = data.frame(
                    gene = gene, pval = pick("combined_pvalue"), prob = NA_real_, padj_native = pick("adjusted_pvalue"),
                    key1 = pick("combined_pvalue"), key2 = 0),
                  "SPARK-X" = data.frame(
                    gene = gene, pval = pick("combinedPval"), prob = NA_real_, padj_native = pick("adjustedPval"),
                    key1 = pick("combinedPval"), key2 = 0),
                  "HEARTSVG" = data.frame(
                    gene = gene, pval = pick("pval"), prob = NA_real_, padj_native = pick("p_adj"),
                    key1 = pick("pval"), key2 = pick("rank", required = FALSE)),
                  "BOOST-GP" = data.frame(
                    gene = gene, pval = pick("pval"), prob = pick("PPI"), padj_native = NA_real_,
                    key1 = -pick("PPI"), key2 = 0),
                  "nnSVG" = data.frame(
                    gene = gene, pval = pick("pval"), prob = NA_real_, padj_native = pick("padj"),
                    key1 = pick("pval"), key2 = -pick("LR_stat", required = FALSE) )
    )
  }
  extra <- setdiff(out$gene, gene_names)
  if (length(extra) > 0) {
    warning(sprintf(
      "%s: %d result rows do not match any gene name (e.g. %s) and are ignored.",
      method, length(extra), extra[1]
    ), call. = FALSE)
  }
  m <- match(gene_names, out$gene)
  a <- out[m, , drop = FALSE]
  a$gene <- gene_names
  a$missing <- is.na(m) | is.na(a$key1)
  if (any(a$missing)) {
    warning(sprintf(
      "%s: no result for %d of %d genes; treated as not detected.",
      method, sum(a$missing), P
    ), call. = FALSE)
  }
  # Missing genes go to the bottom of the ranking and are never called.
  a$key1[a$missing] <- Inf
  a$key2[is.na(a$key2)] <- 0
  if (method != "SPHERE") a$pval[a$missing] <- 1
  if (method %in% c("SPHERE", "BOOST-GP")) a$prob[a$missing] <- 0
  # Score = minus rank position (ascending key1, then key2); exact ties share the average position.
  o <- order(a$key1, a$key2)
  pos <- numeric(P)
  pos[o] <- seq_len(P)
  pos <- ave(pos, paste(a$key1, a$key2), FUN = mean)
  a$score <- if (method %in% c("SPHERE", "BOOST-GP")) a$prob else -pos
  a$method_type <- method
  a[, c("gene", "score", "pval", "prob", "padj_native", "missing", "method_type")]
}

