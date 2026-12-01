# ================================================================
# SPHERE final helper: SPH_final_helper.R
# ----------------------------------------------------------------
# ONE helper file for BOTH the model-based and the pattern-based simulations.
# (It replaces help_func_P2.R and pattern_help.R; source only this file.)
#
#   A. Pathways and gene network
#        generate_pathway_membership, build_pathway_network,
#        permute_network, rewire_network, prepare_sparse_car_W
#   B. Simulated data
#        generate_spatial_spots, simulate_full_gp, create_car_u,
#        assign_pathway_se_status, assign_gp_parameters,
#        generate_genedata_model, summarize_pathway_se,
#        resolve_n_hot, place_se_hot_pathways, make_sim_design,
#        simulate_counts  (model-based AND pattern-based), design_label
#   C. Spatial basis for the Stan model
#        make_rbf_knots
#   D. SPHERE detection metrics
#        auc_rank, avg_precision, bayes_fdr_select, mcc_score, detection_metrics
#   E. Competing methods
#        spark_mymodel, spark_x_mymodel, heartsvg_mymodel, boostgp_mymodel, load_boostgp
#   F. Comparing all methods
#        standardize_method_output, make_se_calls, evaluate_method,
#        roc_pr_curve, compare_methods
#   G. Exclusive pathway structures
#        generate_exclusive_pathway_membership, validate_exclusive_pathways
#   H. Exclupath design + pathway composition
#        generate_exclupath_membership, validate_exclupath,
#        pathway_composition, print_composition
#   I. Pattern-based signal
#        draw_pattern_shape, simulate_pattern, assign_pattern_parameters,
#        make_pattern_design, plot_sim_patterns
#
# Recommended for replicates: make_sim_design() (model-based) or make_pattern_design()
# (pattern-based) once per scenario, then simulate_counts() once per replicate.
#
# How SE status is simulated with se_design = "car" (and generate_genedata_model):
#   pathway network -> pathway effect u (Leroux CAR, rho_u, sigma_u)
#   -> chance pi_j = plogis(alpha0 + u_j) -> coin flip Z_j ~ Bernoulli(pi_j)
#   -> SE genes (Z_j = 1) get a spatial pattern (GP draw, or a fixed shape in the
#      pattern version) of random strength; non-SE genes get none.
#   The pathway changes WHICH genes are SE, not the shape or strength of
#   their patterns. This is exactly what the Stan model assumes.
# ================================================================


# ==============================================================
# A1. OVERLAPPING PATHWAY MEMBERSHIP
# ==============================================================
# A value of 1 means that the gene belongs to that pathway.
# min_membership and max_membership control how many pathways each gene belongs to.
# prob_multi (optional): probability that a gene belongs to more than min_membership pathways.
generate_pathway_membership <- function(num_genes,num_pathways,min_membership=1,max_membership=3,
                                        prob_multi=NULL,balanced=FALSE,seed=NULL){
  if(!is.null(seed)) set.seed(seed)
  if(num_genes<2) stop("num_genes must be at least 2.")
  if(num_pathways<1) stop("num_pathways must be at least 1.")
  if(min_membership<1) stop("min_membership must be at least 1.")
  if(max_membership<min_membership) stop("max_membership must be >= min_membership.")
  if(max_membership>num_pathways) stop("max_membership cannot exceed num_pathways.")
  if(!is.null(prob_multi)&&(prob_multi<0||prob_multi>1)) stop("prob_multi must be in [0,1].")
  M <- matrix(0,num_genes,num_pathways)
  if(balanced) first_pw <- sample(rep_len(seq_len(num_pathways),num_genes))
  for(j in 1:num_genes){
    if(is.null(prob_multi)||max_membership==min_membership){
      k <- if(max_membership==min_membership) min_membership else sample(min_membership:max_membership,1)
    }else{
      # min_membership with prob 1-prob_multi, otherwise uniform on the larger sizes
      extra <- (min_membership+1):max_membership
      k <- if(runif(1)<prob_multi) extra[sample.int(length(extra),1)] else min_membership
    }
    if(balanced){
      rest <- setdiff(seq_len(num_pathways),first_pw[j])
      idx <- c(first_pw[j],rest[sample.int(length(rest),k-1)])
    }else{
      idx <- sample(seq_len(num_pathways),k)
    }
    M[j,idx] <- 1
  }
  for(k in 1:num_pathways){
    if(sum(M[,k])<2){
      idx <- sample(seq_len(num_genes),2)
      M[idx,k] <- 1
    }
  }
  rownames(M) <- paste0("Gene",seq_len(num_genes))
  colnames(M) <- paste0("Pathway",seq_len(num_pathways))
  M
}


# ==============================================================
# A2. PATHWAY NETWORK: genes sharing a pathway are neighbours
# ==============================================================
# Option 1: gene_grp reproduces the original simulation where each gene belongs to one pathway.
# Option 2: pathway_membership allows genes to belong to multiple pathways.
build_pathway_network <- function(num_genes,gene_grp=NULL,pathway_membership=NULL){
  if(is.null(gene_grp)&&is.null(pathway_membership)) stop("Provide either gene_grp or pathway_membership.")
  if(!is.null(gene_grp)&&!is.null(pathway_membership)) stop("Provide gene_grp or pathway_membership, not both.")
  if(!is.null(gene_grp)){
    if(length(gene_grp)!=num_genes) stop("gene_grp must have length num_genes.")
    groups <- unique(gene_grp)
    M <- matrix(0,num_genes,length(groups))
    for(k in seq_along(groups)) M[,k] <- as.integer(gene_grp==groups[k])
    colnames(M) <- paste0("Pathway_",groups)
  }else{
    M <- as.matrix(pathway_membership)
    if(nrow(M)!=num_genes) stop("pathway_membership must have num_genes rows.")
    if(any(!M%in%c(0,1))) stop("pathway_membership must contain only 0 and 1.")
    if(any(rowSums(M)==0)) stop("Every gene must belong to at least one pathway.")
  }
  shared <- tcrossprod(M)
  W <- 1L*(shared>0)
  diag(W) <- 0L
  degree <- rowSums(W)
  list(W=W,degree=degree,membership=M,shared_pathways=shared)
}


# ==============================================================
# A3. PERMUTED NETWORK: gene labels shuffled (wrong biology)
# ==============================================================
permute_network<-function(W,seed=NULL){
  if(!is.null(seed))set.seed(seed)
  P<-nrow(W)
  perm<-sample(seq_len(P))
  W_perm<-W[perm,perm,drop=FALSE]
  dimnames(W_perm)<-dimnames(W)
  return(W_perm)
}


# ==============================================================
# A4. PARTIALLY MISSPECIFIED NETWORK:edges moved to random pairs
# ==============================================================
rewire_network<-function(W,proportion=0.2,seed=NULL){
  if(!is.null(seed))set.seed(seed)
  W<-as.matrix(W)
  if(nrow(W)!=ncol(W))stop("W must be square.")
  if(!isTRUE(all(W==t(W))))stop("W must be symmetric.")
  if(!all(W%in%c(0,1)))stop("W must contain only 0 and 1.")
  if(proportion<0||proportion>1)stop("proportion must be between 0 and 1.")
  diag(W)<-0
  edges<-which(upper.tri(W)&W==1,arr.ind=TRUE)
  n_edges<-nrow(edges)
  n_change<-round(proportion*n_edges)
  if(n_change==0)return(W)
  remove_idx<-sample(seq_len(n_edges),n_change)
  removed<-edges[remove_idx,,drop=FALSE]
  W[cbind(removed[,1],removed[,2])]<-0
  W[cbind(removed[,2],removed[,1])]<-0
  available<-which(upper.tri(W)&W==0,arr.ind=TRUE)
  removed_keys<-paste(removed[,1],removed[,2],sep="_")
  available_keys<-paste(available[,1],available[,2],sep="_")
  available<-available[!(available_keys%in%removed_keys),,drop=FALSE]
  if(nrow(available)<n_change)stop("Not enough new connections available.")
  add_idx<-sample(seq_len(nrow(available)),n_change)
  added<-available[add_idx,,drop=FALSE]
  W[cbind(added[,1],added[,2])]<-1
  W[cbind(added[,2],added[,1])]<-1
  return(W)
}


# ==============================================================
# A5. SPARSE CAR FOR STAN (edges, degrees, Laplacian eigenvalues)
# ==============================================================
prepare_sparse_car_W<-function(W){
  W<-as.matrix(W)
  # Check that W is a square symmetric adjacency matrix.
  if(nrow(W)!=ncol(W))stop("W must be a square matrix.")
  if(any(W!=t(W)))stop("W must be symmetric.")
  # The Stan CAR uses an unweighted graph with D_sparse = neighbour count.
  if(any(!W%in%c(0,1)))stop("W must be binary (0/1). Use W <- 1*(W>0).")
  # Remove any self-connections.
  diag(W)<-0
  # Number of pathway neighbors for each gene.
  degree<-rowSums(W)
  # Genes with at least one pathway neighbor are included in CAR.
  car_index<-which(degree>0)
  # Genes with no pathway neighbors receive an independent prior.
  iso_index<-which(degree==0)
  P_car<-length(car_index)
  P_iso<-length(iso_index)
  # Extract the connected portion of the pathway graph.
  W_car<-W[car_index,car_index,drop=FALSE]
  # Degree within the connected CAR graph.
  D_sparse<-rowSums(W_car)
  # Store each undirected edge only once.
  edge_index<-which(upper.tri(W_car)&W_car!=0,arr.ind=TRUE)
  W_n<-nrow(edge_index)
  W_sparse<-matrix(as.integer(edge_index),nrow=W_n,ncol=2)
  if(P_car>0){
    # Laplacian eigenvalues for the Leroux CAR log determinant:
    # log|(1-rho)I + rho(D - W)| = sum log(1 + rho(lap_eig - 1)).
    # Smallest is 0 per connected component (numerically ~ -1e-15): clamp at 0.
    lap_eig<-eigen(diag(D_sparse,nrow=P_car)-W_car,symmetric=TRUE,only.values=TRUE)$values
    lap_eig<-pmax(lap_eig,0)
  }else{
    lap_eig<-numeric(0)
  }
  # Return everything required by Stan.
  list(
    P_car=P_car,
    car_index=as.integer(car_index),
    P_iso=P_iso,
    iso_index=as.integer(iso_index),
    W_n=W_n,
    W_sparse=W_sparse,
    D_sparse=as.numeric(D_sparse),
    lap_eig=as.numeric(lap_eig)
  )
}



# ==============================================================
# B1. SPOT LOCATIONS
# ==============================================================
generate_spatial_spots <- function(num_spots,x1=0,x2=1,y1=0,y2=1,seed=NULL){
  if(!is.null(seed)) set.seed(seed)
  data.frame(x=runif(num_spots,x1,x2),y=runif(num_spots,y1,y2))
}


# ==============================================================
# B2. ONE GP SPATIAL PATTERN
# ==============================================================
# sigma_eta controls the magnitude/strength of the spatial signal.
# ell controls (small --> localized) (large --> smoother)
simulate_full_gp <- function(spots,sigma_eta,ell,nugget=1e-8){
  n <- nrow(spots)
  if(sigma_eta<=0) stop("sigma_eta must be positive.")
  if(ell<=0) stop("ell must be positive.")
  d2 <- as.matrix(dist(spots))^2
  K <- sigma_eta^2*exp(-d2/(2*ell^2))
  diag(K) <- diag(K)+nugget
  R <- chol(K)
  eta <- as.vector(t(R)%*%rnorm(n))
  eta
}


# ==============================================================
# B3. PATHWAY EFFECT u (Leroux CAR)
# ==============================================================
# car_type="leroux" (default): u ~ N(0, s^2 [(1-rho)I + rho(D-W)]^{-1}),
# car_type="proper" reproduces the old generator (D - rho W).
create_car_u<-function(num_genes,gene_grp=NULL,pathway_membership=NULL,rho_u=0.8,sigma_u=1,
                       car_type=c("leroux","proper"),standardize=TRUE,seed=NULL){
  car_type<-match.arg(car_type)
  if(!is.null(seed))set.seed(seed)
  if(rho_u<0||rho_u>=1)stop("rho_u must satisfy 0 <= rho_u < 1.")
  if(sigma_u<=0)stop("sigma_u must be positive.")
  net<-build_pathway_network(num_genes,gene_grp,pathway_membership)
  W<-net$W
  degree<-net$degree
  D<-diag(degree,nrow=num_genes)
  if(car_type=="leroux"){
    Q0<-(1-rho_u)*diag(num_genes)+rho_u*(D-W)
  }else{
    Q0<-D-rho_u*W
  }
  iso<-which(degree==0)
  if(length(iso)>0)diag(Q0)[iso]<-1
  Q0<-(Q0+t(Q0))/2
  R<-tryCatch(chol(Q0),error=function(e)stop("CAR precision is not positive definite.",call.=FALSE))
  Sigma0<-chol2inv(R)
  if(standardize){
    C<-diag(num_genes)-matrix(1/num_genes,num_genes,num_genes)
    scale<-sigma_u/sqrt(mean(diag(C%*%Sigma0%*%C)))
  }else{
    scale<-sigma_u
  }
  u<-scale*as.numeric(backsolve(R,rnorm(num_genes)))
  Sigma_u<-scale^2*Sigma0
  list(u=u,W=W,D=D,Q0=Q0,Sigma_u=Sigma_u,scale=scale,degree=degree,membership=net$membership,
       shared_pathways=net$shared_pathways,rho_u=rho_u,sigma_u=sigma_u,car_type=car_type,standardize=standardize)
}


# ==============================================================
# B4. SE STATUS Z
# ==============================================================
# Passes car_type / standardize through, and returns two diagnostics of
# how much detection information the pathway actually carries:
#   nbr_corr : corr(u_j, mean of neighbours' u) -- what a CAR prior can exploit
#   sd_logit_pi : SD of the SE log-odds across genes
assign_pathway_se_status <- function(num_genes, gene_grp = NULL, pathway_membership = NULL, 
                                     base_se_prob = 0.2, rho_u = 0.8, sigma_u = 1,
                                     car_type = c("leroux", "proper"), standardize = TRUE, seed = NULL) {
  car_type <- match.arg(car_type)
  if (!is.null(seed)) set.seed(seed)
  if (base_se_prob <= 0 || base_se_prob >= 1) stop("base_se_prob must satisfy 0 < base_se_prob < 1.")
  # alpha0 <- qlogis(base_se_prob)
  # car <- create_car_u(num_genes, gene_grp, pathway_membership, rho_u, sigma_u, car_type = car_type, standardize = standardize)
  # u <- car$u
  # u_centered <- u - mean(u)
  # pi <- plogis(alpha0 + u_centered)
  car <- create_car_u(num_genes, gene_grp, pathway_membership, rho_u, sigma_u, car_type = car_type, standardize = standardize)
  u <- car$u
  u_centered <- u - mean(u)
  # Choose alpha0 so the average SE probability equals base_se_prob (whatever sigma_u and rho_u are)
  alpha0 <- uniroot(function(a) mean(plogis(a + u_centered)) - base_se_prob, c(-30, 30))$root
  pi <- plogis(alpha0 + u_centered)
  Z <- rbinom(num_genes, 1, pi)
  se_idx <- which(Z == 1)
  nonse_idx <- which(Z == 0)
  has_nb <- car$degree > 0
  nbr_mean <- rep(NA_real_, num_genes)
  nbr_mean[has_nb] <- as.vector(car$W %*% u_centered)[has_nb] / car$degree[has_nb]
  nbr_corr <- if (sum(has_nb) > 2) cor(u_centered[has_nb], nbr_mean[has_nb]) else NA_real_
  list(
    Z = Z, se_idx = se_idx, nonse_idx = nonse_idx, n_se = length(se_idx), alpha0 = alpha0, u = u, u_centered = u_centered, pi = pi,
    W = car$W, D = car$D, Q0 = car$Q0, Sigma_u = car$Sigma_u, degree = car$degree, membership = car$membership,
    shared_pathways = car$shared_pathways, rho_u = rho_u, sigma_u = sigma_u, car_type = car_type,
    nbr_corr = nbr_corr, sd_logit_pi = sd(qlogis(pi))
  )
}


# ==============================================================
# B5. PATTERN STRENGTH AND WIDTH FOR SE GENES
# ==============================================================
assign_gp_parameters <- function(P, se_idx, signal_scenario = "mixed", sigma_eta_range = c(0.4, 0.7), 
                                 weak_range = c(0.20, 0.35), moderate_range = c(0.35, 0.55), 
                                 strong_range = c(0.55, 0.80), ell_range = c(0.15, 0.35), 
                                 signal_probs = c(weak = 0.3, moderate = 0.3, strong = 0.4)) {
  valid <- c("weak", "moderate", "strong", "mixed", "custom")
  if (!signal_scenario %in% valid) stop("signal_scenario must be weak, moderate, strong, mixed, or custom.")
  if (length(ell_range) != 2 || ell_range[1] <= 0 || ell_range[2] < ell_range[1]) stop("Invalid ell_range.")
  sigma_eta <- rep(0, P)
  ell <- rep(NA_real_, P)
  signal_class <- rep("NonSE", P)
  n_se <- length(se_idx)
  if (n_se == 0) {
    return(list(sigma_eta = sigma_eta, ell = ell, signal_class = signal_class))
  }
  if (signal_scenario == "weak") {
    sigma_eta[se_idx] <- runif(n_se, weak_range[1], weak_range[2])
    signal_class[se_idx] <- "weak"
  }
  if (signal_scenario == "moderate") {
    sigma_eta[se_idx] <- runif(n_se, moderate_range[1], moderate_range[2])
    signal_class[se_idx] <- "moderate"
  }
  if (signal_scenario == "strong") {
    sigma_eta[se_idx] <- runif(n_se, strong_range[1], strong_range[2])
    signal_class[se_idx] <- "strong"
  }
  if (signal_scenario == "custom") {
    sigma_eta[se_idx] <- runif(n_se, sigma_eta_range[1], sigma_eta_range[2])
    signal_class[se_idx] <- "custom"
  }
  if (signal_scenario == "mixed") {
    if (length(signal_probs) != 3 || any(signal_probs < 0) || abs(sum(signal_probs) - 1) > 1e-8) stop("signal_probs must contain weak, moderate, strong probabilities summing to 1.")
    cls <- sample(c("weak", "moderate", "strong"), n_se, replace = TRUE, prob = signal_probs)
    signal_class[se_idx] <- cls
    weak_idx <- se_idx[cls == "weak"]
    moderate_idx <- se_idx[cls == "moderate"]
    strong_idx <- se_idx[cls == "strong"]
    if (length(weak_idx) > 0) sigma_eta[weak_idx] <- runif(length(weak_idx), weak_range[1], weak_range[2])
    if (length(moderate_idx) > 0) sigma_eta[moderate_idx] <- runif(length(moderate_idx), moderate_range[1], moderate_range[2])
    if (length(strong_idx) > 0) sigma_eta[strong_idx] <- runif(length(strong_idx), strong_range[1], strong_range[2])
  }
  ell[se_idx] <- runif(n_se, ell_range[1], ell_range[2])
  list(sigma_eta = sigma_eta, ell = ell, signal_class = signal_class)
}


# ==============================================================
# B6. GENERATE ONE SIMULATED DATASET
# ==============================================================
generate_genedata_model <- function(num_spots, num_genes, gene_grp = NULL, pathway_membership = NULL, 
                                    base_se_prob = 0.2, rho_u = 0.8, sigma_u = 1, sigma_beta = 0.3, 
                                    eps_sd = 0.25, signal_scenario = "mixed", weak_range = c(0.10, 0.25), 
                                    moderate_range = c(0.25, 0.45), strong_range = c(0.45, 0.70),
                                    custom_range = c(0.4, 0.7), ell_range = c(0.15, 0.35), 
                                    signal_probs = c(weak = 0.4, moderate = 0.3, strong = 0.3),
                                    depth_median = 5000, depth_log_sd = 0.35, baseline_mean = 5, 
                                    x1 = 0, x2 = 1, y1 = 0, y2 = 1, nugget = 1e-8, car_type = c("leroux", "proper"),
                                    standardize_u = TRUE, seed = NULL, verbose = TRUE) {
  car_type <- match.arg(car_type)
  if (!is.null(seed)) set.seed(seed)
  n <- num_spots
  P <- num_genes
  spots <- generate_spatial_spots(n, x1, x2, y1, y2)
  coords <- as.matrix(spots[, c("x", "y")])
  domain_scale <- sqrt((x2 - x1) * (y2 - y1))
  ell_range_scaled <- ell_range * domain_scale
  N_i <- round(exp(rnorm(n, log(depth_median), depth_log_sd)))
  N_i <- pmax(N_i, 1L)
  
  # Generate pathway-informed SE status.
  status <- assign_pathway_se_status(P, gene_grp, pathway_membership, base_se_prob, rho_u, sigma_u,
                                     car_type = car_type, standardize = standardize_u
  )
  Z <- status$Z
  se_idx <- status$se_idx
  nonse_idx <- status$nonse_idx
  n_se <- status$n_se
  alpha0 <- status$alpha0
  u <- status$u
  u_centered <- status$u_centered
  pi <- status$pi
  
  # Generate independent gene-level baseline effects.
  Beta <- rnorm(P, 0, sigma_beta)
  
  gp <- assign_gp_parameters(P = P, se_idx = se_idx, signal_scenario = signal_scenario, 
                             sigma_eta_range = custom_range, weak_range = weak_range, 
                             moderate_range = moderate_range, strong_range = strong_range, 
                             signal_probs = signal_probs, ell_range = ell_range_scaled)
  sigma_eta <- gp$sigma_eta
  ell <- gp$ell
  signal_class <- gp$signal_class
  epsilon <- matrix(rnorm(n * P, 0, eps_sd), n, P)
  eta <- matrix(0, n, P)
  if (n_se > 0) {
    for (j in se_idx) eta[, j] <- simulate_full_gp(coords, sigma_eta[j], ell[j], nugget)
  }
  mu0 <- log(baseline_mean / depth_median)
  loglambda <- matrix(mu0, n, P) + matrix(Beta, n, P, byrow = TRUE) + epsilon + eta
  lambda <- exp(loglambda)
  Y_mean <- lambda * N_i
  Y <- matrix(rpois(n * P, as.vector(Y_mean)), n, P)
  gene_names <- character(P)
  gene_names[nonse_idx] <- paste0("Gene", nonse_idx, "_NonSE")
  gene_names[se_idx] <- paste0("Gene", se_idx, "_SE_", signal_class[se_idx])
  colnames(Y) <- gene_names
  colnames(loglambda) <- gene_names
  colnames(eta) <- gene_names
  if (verbose) {
    cat("---- Pathway-Informed SPHERE Simulation ----\n")
    cat("Spots:", n, " Genes:", P, "\n")
    cat("SE genes:", n_se, "(", round(100 * n_se / P, 1), "%)\n")
    cat("Pathways:", ncol(status$membership), "\n")
    cat("Mean pathways per gene:", round(mean(rowSums(status$membership)), 2), "\n")
    cat("Genes in multiple pathways:", sum(rowSums(status$membership) > 1), "\n")
    cat("Mean network degree:", round(mean(status$degree), 2), "\n")
    cat("CAR type:", car_type, " standardized u:", standardize_u, "\n")
    cat("rho_u:", rho_u, " sigma_u:", sigma_u, "\n")
    cat("alpha0:", round(alpha0, 4), " baseline SE probability:", base_se_prob, "\n")
    cat("Mean pi:", round(mean(pi), 4), "\n")
    cat("Range pi:", paste(round(range(pi), 4), collapse = "-"), "\n")
    cat("SD of SE log-odds across genes:", round(status$sd_logit_pi, 3), "\n")
    cat(
      "corr(u_j, neighbour mean u):", round(status$nbr_corr, 3),
      " <- pathway information available to the CAR prior\n"
    )
    cat("Realized SE proportion:", round(mean(Z), 4), "\n")
    cat("sigma_beta:", sigma_beta, "\n")
    cat("Signal scenario:", signal_scenario, "\n")
    cat("Scaled ell range:", paste(round(ell_range_scaled, 3), collapse = "-"), "\n")
    if (n_se > 0) cat("Signal classes:", paste(names(table(signal_class[se_idx])), table(signal_class[se_idx]), collapse = ", "), "\n")
    cat("eps_sd:", eps_sd, "\n")
    cat("Depth median:", median(N_i), "\n")
    cat("Mean count:", round(mean(Y), 3), "\n")
  }
  list(
    Y = Y, spots = spots, N_i = N_i, mu0 = mu0, Beta = Beta, epsilon = epsilon, 
    eta = eta, loglambda = loglambda, lambda = lambda, Y_mean = Y_mean, Z = Z, 
    se_idx = se_idx, nonse_idx = nonse_idx, alpha0 = alpha0, u = u, 
    u_centered = u_centered, pi = pi, W = status$W, D = status$D, 
    Q0 = status$Q0, Sigma_u = status$Sigma_u, degree = status$degree, 
    pathway_membership = status$membership, shared_pathways = status$shared_pathways, 
    sigma_eta = sigma_eta, ell = ell, signal_class = signal_class, domain_scale = domain_scale, 
    ell_range_scaled = ell_range_scaled,
    nbr_corr = status$nbr_corr, sd_logit_pi = status$sd_logit_pi,
    param = list(n = n, p = P, base_se_prob = base_se_prob, rho_u = rho_u, sigma_u = sigma_u, 
                 sigma_beta = sigma_beta, eps_sd = eps_sd, signal_scenario = signal_scenario, 
                 weak_range = weak_range, moderate_range = moderate_range, strong_range = strong_range,
                 signal_probs = signal_probs, ell_range = ell_range, domain_scale = domain_scale, 
                 ell_range_scaled = ell_range_scaled, car_type = car_type, standardize_u = standardize_u, seed = seed)
  )
}


# ==============================================================
# B7. CHECK THE PATHWAY -> SE LINK IN A SIMULATED DATASET
# ==============================================================
# Checks how strongly a simulated dataset (or a design) ties the pathway network
summarize_pathway_se <- function(d, verbose = TRUE) {
  Z <- d$Z
  W <- d$W
  deg <- rowSums(W)
  M <- d$pathway_membership
  has_nb <- deg > 0
  nb_se <- rep(NA_real_, length(Z))
  nb_se[has_nb] <- as.vector(W %*% Z)[has_nb] / deg[has_nb]
  pattern <- if (!is.null(d$eta)) apply(d$eta, 2, sd) > 0 else d$sigma_eta > 0
  se <- Z == 1
  per_pathway <- data.frame(
    pathway = colnames(M), n_genes = colSums(M), n_SE = colSums(M * Z),
    SE_share = colSums(M * Z) / colSums(M), row.names = NULL
  )
  u_ok <- !is.null(d$u_centered) && all(is.finite(d$u_centered))
  out <- list(
    n_SE = sum(Z), SE_share = mean(Z),
    SE_with_pattern = sum(pattern[se]), nonSE_with_pattern = sum(pattern[!se]),
    nb_SE_share_SEgenes = mean(nb_se[se], na.rm = TRUE),
    nb_SE_share_nonSEgenes = mean(nb_se[!se], na.rm = TRUE),
    pathways_with_SE = sum(per_pathway$n_SE > 0),
    nbr_corr = if (is.null(d$nbr_corr)) NA_real_ else d$nbr_corr,
    cor_u_strength = if (u_ok && sum(se) > 2) cor(d$u_centered[se], d$sigma_eta[se]) else NA_real_,
    per_pathway = per_pathway
  )
  if (verbose) {
    cat("SE genes:", out$n_SE, sprintf("(%.0f%%)", 100 * out$SE_share), "\n")
    cat(
      "Genes with a spatial pattern: SE", out$SE_with_pattern, "of", out$n_SE,
      "| non-SE", out$nonSE_with_pattern, "\n"
    )
    cat(sprintf(
      "Share of neighbours that are SE: SE genes %.2f vs non-SE genes %.2f\n",
      out$nb_SE_share_SEgenes, out$nb_SE_share_nonSEgenes
    ))
    cat("Pathways containing SE genes:", out$pathways_with_SE, "of", nrow(per_pathway), "\n")
    cat("SE share per pathway:", paste(sprintf("%.0f%%", 100 * sort(per_pathway$SE_share)), collapse = " "), "\n")
    if (u_ok) cat(sprintf("corr(pathway effect u, pattern strength) among SE genes: %.2f\n", out$cor_u_strength))
  }
  invisible(out)
}


# ==============================================================
# B8. FIXED DESIGN + REPLICATES
# ==============================================================
# Two steps, so every replicate of a scenario compares the SAME truth:
#   design <- make_sim_design(..., design_seed = 138)    # once per scenario (model-based signal)
#   design <- make_pattern_design(..., design_seed = 138) # once per scenario (pattern signal, section I)
#   d_r    <- simulate_counts(design, seed = 1000 + r)   # once per replicate r (either design)
# Turns n_hot ("all", "half" or a number) into a number of pathways.
resolve_n_hot <- function(n_hot, K) {
  if (is.character(n_hot)) {
    n_hot <- switch(match.arg(n_hot, c("all", "half")),
                    "all" = K,
                    "half" = ceiling(K / 2)
    )
  }
  n_hot <- as.integer(n_hot)
  if (length(n_hot) != 1 || is.na(n_hot) || n_hot < 1 || n_hot > K) {
    stop("n_hot must be 'all', 'half' or a number between 1 and ", K, " (the number of pathways).", call. = FALSE)
  }
  n_hot
}

# Places n_se SE genes inside the hot pathways, 
#   Genes that belong ONLY to hot pathways are used first. If there are not enough:
#     strict = TRUE  -> stop with an error (literally only the hot pathways contain SE genes)
#     strict = FALSE -> also use hot-pathway genes that ALSO belong to another pathway
place_se_hot_pathways <- function(M, n_se, n_hot = 2, hot_pathways = NULL, strict = FALSE, prop_outside = 0) {
  M <- as.matrix(M)
  P <- nrow(M)
  K <- ncol(M)
  if (is.null(hot_pathways)) {
    hot <- sort(sample(K, resolve_n_hot(n_hot, K)))
  } else {
    hot <- if (is.character(hot_pathways)) match(hot_pathways, colnames(M)) else as.integer(hot_pathways)
    if (anyNA(hot) || any(hot < 1 | hot > K)) {
      stop("hot_pathways must be pathway names or column numbers of pathway_membership.", call. = FALSE)
    }
    hot <- sort(unique(hot))
  }
  if (prop_outside < 0 || prop_outside >= 1) stop("prop_outside must be in [0, 1).", call. = FALSE)
  n_out <- round(prop_outside * n_se)
  n_in <- n_se - n_out
  in_hot <- rowSums(M[, hot, drop = FALSE]) > 0
  in_cold <- if (length(hot) < K) rowSums(M[, -hot, drop = FALSE]) > 0 else rep(FALSE, P)
  only_hot <- which(in_hot & !in_cold)
  shared <- which(in_hot & in_cold)
  available <- length(only_hot) + if (strict) 0L else length(shared)
  if (available < n_in) {
    stop(sprintf(
      paste0(
        "The %d hot pathway(s) have only %d usable genes (%d only in hot pathways, %d shared ",
        "with other pathways%s), but %d SE genes must go there. Use fewer SE genes (n_se / prop_se), ",
        "more hot pathways (n_hot), fewer and larger pathways (num_pathways)%s."
      ),
      length(hot), available, length(only_hot), length(shared),
      if (strict) ", not allowed with strict = TRUE" else "",
      n_in, if (strict) ", or strict = FALSE" else ""
    ), call. = FALSE)
  }
  hot_order <- if (length(hot) > 1) sample(hot) else hot
  # Take the hot pathways in turn, adding one gene from `pool` to each, until `need` genes are chosen.
  take_in_turn <- function(pool, chosen, need) {
    repeat{
      added <- FALSE
      for (k in hot_order) {
        if (length(chosen) >= need) break
        cand <- setdiff(pool[M[pool, k] == 1], chosen)
        if (length(cand) > 0) {
          chosen <- c(chosen, cand[sample.int(length(cand), 1)])
          added <- TRUE
        }
      }
      if (length(chosen) >= need || !added) {
        return(chosen)
      }
    }
  }
  chosen <- take_in_turn(only_hot, integer(0), n_in)
  if (length(chosen) < n_in && !strict) chosen <- take_in_turn(shared, chosen, n_in)
  if (length(chosen) < n_in) stop("Could not place all SE genes in the hot pathways.", call. = FALSE)
  outside <- integer(0)
  if (n_out > 0) {
    pool_out <- which(!in_hot)
    if (length(pool_out) < n_out) stop("Not enough genes outside the hot pathways for prop_outside.", call. = FALSE)
    outside <- pool_out[sample.int(length(pool_out), n_out)]
  }
  Z <- integer(P)
  Z[c(chosen, outside)] <- 1L
  list(Z = Z, hot = hot, n_in = n_in, n_out = n_out, n_shared_used = sum(chosen %in% shared))
}


# Generate a fixed simulation design for CAR, hotspot, random or exclusive pathways.
make_sim_design <- function(
    num_spots, num_genes, pathway_membership,
    se_design = c("car", "hot_pathways", "random", "exclusive_pathways", "exclupath"), fix_Z = FALSE,
    base_se_prob = 0.2, rho_u = 0.9, sigma_u = 1.5, car_type = c("leroux", "proper"), standardize_u = TRUE,
    n_se = NULL, prop_se = 0.2, n_hot = 2, hot_pathways = NULL, strict = FALSE, prop_outside = 0,
    true_Z = NULL, se_pathways = NULL,
    sigma_beta = 0.3, eps_sd = 0.25, signal_scenario = "mixed",
    weak_range = c(0.10, 0.25), moderate_range = c(0.25, 0.45), strong_range = c(0.45, 0.70),
    custom_range = c(0.4, 0.7), signal_probs = c(weak = 0.4, moderate = 0.3, strong = 0.3),
    ell_range = c(0.15, 0.35), depth_median = 5000, depth_log_sd = 0.35, baseline_mean = 5,
    x1 = 0, x2 = 1, y1 = 0, y2 = 1, nugget = 1e-8, design_seed = NULL, verbose = TRUE
) {
  se_design <- match.arg(se_design)
  car_type <- match.arg(car_type)
  
  if (!is.logical(fix_Z) || length(fix_Z) != 1 || is.na(fix_Z)) {
    stop("fix_Z must be TRUE or FALSE.", call. = FALSE)
  }
  
  # Exclusive pathway membership and SE status must remain fixed together.
  if (se_design %in% c("exclusive_pathways", "exclupath")) {
    if (!isTRUE(fix_Z)) stop("exclusive_pathways requires fix_Z=TRUE.", call. = FALSE)
    if (is.null(true_Z)) stop("Provide true_Z from generate_exclusive_pathway_membership().", call. = FALSE)
    if (is.null(se_pathways)) stop("Provide se_pathways from generate_exclusive_pathway_membership().", call. = FALSE)
  }
  
  if (!is.null(design_seed)) set.seed(design_seed)
  
  n <- num_spots
  P <- num_genes
  M <- as.matrix(pathway_membership)
  
  if (nrow(M) != P) stop("pathway_membership must have num_genes rows.", call. = FALSE)
  
  # Spots and sequencing depth (same order of random draws as generate_genedata_model).
  spots <- generate_spatial_spots(n, x1, x2, y1, y2)
  domain_scale <- sqrt((x2 - x1) * (y2 - y1))
  ell_range_scaled <- ell_range * domain_scale
  N_i <- round(exp(rnorm(n, log(depth_median), depth_log_sd)))
  N_i <- pmax(N_i, 1L)
  net <- build_pathway_network(P, pathway_membership = M)
  
  # Which genes are SE.
  alpha0 <- NA_real_
  u <- u_centered <- pi <- rep(NA_real_, P)
  nbr_corr <- NA_real_
  sd_logit_pi <- NA_real_
  hot <- integer(0)
  exclusive_se_pathways <- integer(0)
  n_target <- NA_integer_
  
  if (se_design == "car") {
    status <- assign_pathway_se_status(P, NULL, M, base_se_prob, rho_u, sigma_u, car_type = car_type, standardize = standardize_u)
    Z <- status$Z
    alpha0 <- status$alpha0
    u <- status$u
    u_centered <- status$u_centered
    pi <- status$pi
    nbr_corr <- status$nbr_corr
    sd_logit_pi <- status$sd_logit_pi
  } else if (se_design == "exclupath") {
    Z <- as.integer(true_Z)
    if (length(Z) != P || anyNA(Z) || any(!Z %in% c(0, 1))) stop("true_Z must be a binary vector of length num_genes.", call. = FALSE)
    check <- validate_exclupath(M, Z, se_pathways)
    if (!isTRUE(check$valid)) stop(paste("Invalid exclupath structure:", paste(names(check$checks)[!check$checks], collapse = ", ")), call. = FALSE)
    exclusive_se_pathways <- sort(unique(as.integer(se_pathways)))
    n_target <- sum(Z)
    exclupath_se_per <- median(colSums(M[Z == 1, exclusive_se_pathways, drop = FALSE]))
    exclupath_nonse_per <- median(colSums(M[Z == 0, exclusive_se_pathways, drop = FALSE]))  
  } else if (se_design == "exclusive_pathways") {
    # Use the SE indicators generated jointly with the pathway membership.
    Z <- as.integer(true_Z)
    
    if (length(Z) != P || anyNA(Z) || any(!Z %in% c(0, 1))) {
      stop("true_Z must be a binary vector of length num_genes.", call. = FALSE)
    }
    
    # Verify that SE and non-SE genes belong exclusively to their designated pathways.
    check <- validate_exclusive_pathways(M, Z, se_pathways)
    
    if (!isTRUE(check$valid)) {
      stop(paste("Invalid exclusive pathway structure:", paste(names(check$checks)[!check$checks], collapse = ", ")), call. = FALSE)
    }
    
    exclusive_se_pathways <- if (is.character(se_pathways)) {
      match(se_pathways, colnames(M))
    } else {
      as.integer(se_pathways)
    }
    
    exclusive_se_pathways <- sort(unique(exclusive_se_pathways))
    n_target <- sum(Z)
    
    if (!is.null(n_se) && n_se != n_target) {
      stop("n_se does not match the number of SE genes in true_Z.", call. = FALSE)
    }
  } else {
    n_target <- as.integer(if (is.null(n_se)) round(prop_se * P) else n_se)
    
    if (length(n_target) != 1 || is.na(n_target) || n_target < 1 || n_target >= P) {
      stop("n_se must be between 1 and num_genes-1.", call. = FALSE)
    }
    
    if (se_design == "hot_pathways") {
      pl <- place_se_hot_pathways(M, n_target, n_hot, hot_pathways, strict, prop_outside)
      Z <- pl$Z
      hot <- pl$hot
    } else {
      Z <- integer(P)
      Z[sample.int(P, n_target)] <- 1L
    }
  }
  
  se_idx <- which(Z == 1)
  nonse_idx <- which(Z == 0)
  
  # Gene levels and SE signal strength / width (fixed when fix_Z=TRUE).
  Beta <- rnorm(P, 0, sigma_beta)
  gp <- assign_gp_parameters(
    P = P, se_idx = se_idx, signal_scenario = signal_scenario, sigma_eta_range = custom_range,
    weak_range = weak_range, moderate_range = moderate_range, strong_range = strong_range,
    signal_probs = signal_probs, ell_range = ell_range_scaled
  )
  
  # Gene names remain the same even when SE status changes.
  gene_names <- paste0("Gene", seq_len(P))
  
  design <- list(
    type = "sphere_design",
    fix_Z = fix_Z,
    spots = spots, N_i = N_i, gene_names = gene_names,
    Z = Z, se_idx = se_idx, nonse_idx = nonse_idx,
    alpha0 = alpha0, u = u, u_centered = u_centered, pi = pi, nbr_corr = nbr_corr, sd_logit_pi = sd_logit_pi,
    hot_pathways = if (length(hot)) colnames(M)[hot] else character(0),
    hot_pathway_idx = hot,
    se_pathways = exclusive_se_pathways,
    W = net$W, degree = net$degree, pathway_membership = M, shared_pathways = net$shared_pathways,
    Beta = Beta, sigma_eta = gp$sigma_eta, ell = gp$ell, signal_class = gp$signal_class,
    domain_scale = domain_scale, ell_range_scaled = ell_range_scaled,
    param = list(
      n = n, p = P, se_design = se_design, fix_Z = fix_Z,
      design_seed = if (is.null(design_seed)) NA else design_seed,
      base_se_prob = if (se_design == "car") base_se_prob else NA,
      rho_u = if (se_design == "car") rho_u else NA,
      sigma_u = if (se_design == "car") sigma_u else NA,
      car_type = if (se_design == "car") car_type else NA,
      standardize_u = standardize_u,
      n_se = sum(Z), n_se_target = n_target,
      n_hot = if (se_design == "hot_pathways") length(hot) else NA,
      n_se_pathways = if (se_design %in% c("exclusive_pathways", "exclupath")) length(exclusive_se_pathways) else NA,
      se_per_pathway = if (se_design == "exclupath") exclupath_se_per else NA,
      nonse_per_se_pathway = if (se_design == "exclupath") exclupath_nonse_per else NA,
      strict = strict, prop_outside = if (se_design == "hot_pathways") prop_outside else NA,
      n_pathways = ncol(M), sigma_beta = sigma_beta, eps_sd = eps_sd,
      signal_scenario = signal_scenario, weak_range = weak_range, moderate_range = moderate_range,
      strong_range = strong_range, custom_range = custom_range,
      signal_probs = signal_probs, ell_range = ell_range,
      domain_scale = domain_scale, ell_range_scaled = ell_range_scaled, depth_median = depth_median,
      baseline_mean = baseline_mean, nugget = nugget
    )
  )
  
  if (verbose) {
    cat("---- SPHERE simulation design:", design_label(design$param), "----\n")
    cat("Fix Z:", fix_Z, "\n")
    cat("Spots:", n, " Genes:", P, " Pathways:", ncol(M), " Mean network degree:", round(mean(net$degree), 2), "\n")
    if (length(hot)) cat("Hot pathways:", paste(design$hot_pathways, collapse = ", "), "\n")
    if (se_design %in% c("exclusive_pathways", "exclupath")) {
      cat("SE-only pathways:", paste(colnames(M)[exclusive_se_pathways], collapse = ", "), "\n")
      cat("Exclusive structure valid:", TRUE, "\n")
    }
    if (sum(Z) > 0) cat("Signal classes:", paste(names(table(gp$signal_class[se_idx])), table(gp$signal_class[se_idx]), collapse = ", "), "\n")
    invisible(summarize_pathway_se(design))
  }
  design
}


# One replicate (model-based OR pattern-based design).
# Redraws SE status and other quantities when fix_Z=FALSE; otherwise redraws only
# spatial patterns, noise and counts. Exclusive pathways always preserve the fixed
# membership and SE indicators.
# For model-based designs the random draws are made in the same order as before, so old
# results reproduce exactly. For pattern designs (from make_pattern_design()) the GP draw is
# replaced by the fixed shapes of section I.
simulate_counts <- function(design, seed = NULL, rep_id = NA, verbose = FALSE) {
  if (!identical(design$type, "sphere_design")) stop("design must come from make_sim_design() or make_pattern_design().", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  
  pr <- design$param
  is_pattern <- identical(pr$signal_model, "pattern")
  n <- nrow(design$spots)
  P <- length(design$Z)
  coords <- as.matrix(design$spots[, c("x", "y")])
  
  # Exclusive pathway membership requires fixed SE status.
  if (pr$se_design %in% c("exclusive_pathways", "exclupath") && !isTRUE(design$fix_Z)) {
    stop("exclusive_pathways requires fix_Z=TRUE.", call. = FALSE)
  }
  
  # Work on a replicate-specific copy without changing the fixed design.
  d <- design
  
  if (!isTRUE(design$fix_Z)) {
    # Regenerate SE status using the same fixed pathway membership and network.
    if (pr$se_design == "car") {
      status <- assign_pathway_se_status(
        P, NULL, design$pathway_membership,
        pr$base_se_prob, pr$rho_u, pr$sigma_u,
        car_type = pr$car_type, standardize = pr$standardize_u
      )
      d$Z <- status$Z
      d$alpha0 <- status$alpha0
      d$u <- status$u
      d$u_centered <- status$u_centered
      d$pi <- status$pi
      d$nbr_corr <- status$nbr_corr
      d$sd_logit_pi <- status$sd_logit_pi
    } else if (pr$se_design == "hot_pathways") {
      pl <- place_se_hot_pathways(
        design$pathway_membership, pr$n_se_target,
        n_hot = pr$n_hot,
        hot_pathways = design$hot_pathway_idx,
        strict = pr$strict, prop_outside = pr$prop_outside
      )
      d$Z <- pl$Z
    } else {
      d$Z <- integer(P)
      d$Z[sample.int(P, pr$n_se_target)] <- 1L
    }
    
    d$se_idx <- which(d$Z == 1)
    d$nonse_idx <- which(d$Z == 0)
    
    # Regenerate gene levels and SE signal strength / width (or pattern parameters).
    d$Beta <- rnorm(P, 0, pr$sigma_beta)
    if (is_pattern) {
      pp <- assign_pattern_parameters(P, d$se_idx, pr$pattern_types, pr$signal_scenario,
                                      pr$weak_range, pr$moderate_range, pr$strong_range, pr$custom_range,
                                      pr$signal_probs, pr$high_prop_range, design$pathway_membership,
                                      pr$pathway_patterns)
      d[c("pattern_type", "pattern_amp", "pattern_prop", "pattern_module")] <- pp[c("pattern_type", "pattern_amp", "pattern_prop", "pattern_module")]
      d$sigma_eta <- pp$pattern_amp
      d$signal_class <- pp$signal_class
      d$pattern_shapes <- NULL                 # new SE genes -> new shapes
    } else {
      gp <- assign_gp_parameters(
        P = P, se_idx = d$se_idx, signal_scenario = pr$signal_scenario,
        sigma_eta_range = pr$custom_range,
        weak_range = pr$weak_range, moderate_range = pr$moderate_range,
        strong_range = pr$strong_range, signal_probs = pr$signal_probs,
        ell_range = pr$ell_range_scaled
      )
      d$sigma_eta <- gp$sigma_eta
      d$ell <- gp$ell
      d$signal_class <- gp$signal_class
    }
  }
  
  # Update the realized number of SE genes for this replicate.
  d$param$n_se <- sum(d$Z)
  
  epsilon <- matrix(rnorm(n * P, 0, pr$eps_sd), n, P)
  eta <- matrix(0, n, P)
  
  if (is_pattern) {
    # One shape per pattern module (one gene, or one shared pathway module); a new location in each
    # replicate unless the design fixed the shapes.
    mods <- sort(unique(stats::na.omit(d$pattern_module[d$se_idx])))
    shapes <- if (!is.null(d$pattern_shapes)) d$pattern_shapes else setNames(lapply(mods, function(m) draw_pattern_shape()), mods)
    for (j in d$se_idx) {
      m <- as.character(d$pattern_module[j])
      e <- simulate_pattern(design$spots, d$pattern_type[j], d$pattern_prop[j], pr$grad_start, shapes[[m]])$eta
      eta[, j] <- d$pattern_amp[j] * (e - if (isTRUE(pr$center_pattern)) mean(e) else 0)
    }
    d$pattern_shapes <- shapes
  } else {
    for (j in d$se_idx) eta[, j] <- simulate_full_gp(coords, d$sigma_eta[j], d$ell[j], pr$nugget)
  }
  
  mu0 <- log(pr$baseline_mean / pr$depth_median)
  loglambda <- matrix(mu0, n, P) + matrix(d$Beta, n, P, byrow = TRUE) + epsilon + eta
  lambda <- exp(loglambda)
  Y_mean <- lambda * d$N_i
  Y <- matrix(rpois(n * P, as.vector(Y_mean)), n, P)
  if (is_pattern && isTRUE(pr$zero_inflation > 0)) Y[matrix(runif(n * P) < pr$zero_inflation, n, P)] <- 0L
  gene_names <- character(P)
  gene_names[d$nonse_idx] <- paste0("Gene", d$nonse_idx, "_NonSE")
  gene_names[d$se_idx] <- paste0("Gene", d$se_idx, "_SE_", d$signal_class[d$se_idx])
  colnames(Y) <- gene_names
  colnames(loglambda) <- gene_names
  colnames(eta) <- gene_names
  
  if (verbose) cat("Replicate", rep_id, "| seed", seed, "| SE genes", sum(d$Z), "| mean count", round(mean(Y), 3), "\n")
  
  keep <- c(
    "spots", "N_i", "Beta", "Z", "se_idx", "nonse_idx", "alpha0", "u", "u_centered", "pi", "W", "degree",
    "pathway_membership", "shared_pathways", "sigma_eta", "ell", "signal_class", "domain_scale",
    "ell_range_scaled", "nbr_corr", "sd_logit_pi", "hot_pathways", "gene_names", "fix_Z", "se_pathways",
    if (is_pattern) c("pattern_type", "pattern_amp", "pattern_prop", "pattern_module", "pattern_shapes")
  )
  
  c(
    list(Y = Y, mu0 = mu0, epsilon = epsilon, eta = eta, loglambda = loglambda, lambda = lambda, Y_mean = Y_mean),
    d[intersect(keep, names(d))],
    list(param = c(d$param, list(seed = if (is.null(seed)) NA else seed, rep_id = rep_id)))
  )
}


# Short label of a scenario for file names.
# Model-based examples: "car-rho0.90-su1.5", "hot2-nse20", "random-nse20", "exclusive5-nse20".
# Pattern-based designs get "-pattern" at the end, plus any setting that is not the default,
# so different pattern runs never overwrite each other:
#   all five shapes, independent, mixed strengths -> "exclupath2-nse10-se5-ns4-pattern"
#   pattern_types = "hotspot", shared               -> "exclupath2-nse10-se5-ns4-pattern-hotspot-shared"
#   pattern_types = c("hotspot","streak"), weak     -> "...-pattern-hotspot+streak-weak"
design_label <- function(param) {
  se_design <- if (is.null(param$se_design)) "car" else param$se_design
  base <- switch(se_design,
                 "car" = sprintf("car-rho%s-su%s", formatC(param$rho_u, format = "f", digits = 2), format(param$sigma_u)),
                 "hot_pathways" = paste0(
                   sprintf("hot%d-nse%d", param$n_hot, param$n_se),
                   if (isTRUE(param$prop_outside > 0)) sprintf("-out%02d", round(100 * param$prop_outside)) else ""
                 ),
                 "random" = sprintf("random-nse%d", param$n_se),
                 "exclusive_pathways" = sprintf("exclusive%d-nse%d", param$n_se_pathways, param$n_se),
                 "exclupath" = sprintf("exclupath%d-nse%d-se%g-ns%g", param$n_se_pathways, param$n_se, param$se_per_pathway, param$nonse_per_se_pathway)
  )
  if (identical(param$signal_model, "pattern")) {
    pt <- param$pattern_types
    base <- paste0(base, "-pattern",
                   if (!is.null(pt) && !identical(pt, "mixed")) paste0("-", paste(pt, collapse = "+")) else "",
                   if (identical(param$pathway_patterns, "shared")) "-shared" else "",
                   if (!is.null(param$signal_scenario) && param$signal_scenario != "mixed") paste0("-", param$signal_scenario) else "")
  }
  base
}



# ==============================================================
# C. KNOTS, DISTANCES AND RBF BASIS FROM ONE SEEDED K-MEANS
# ==============================================================
make_rbf_knots <- function(coords, r = 30, lengthscale = NULL, ls_mult = 1.5, 
                           seed = NULL, nstart = 10) {
  coords <- as.matrix(coords)
  N <- nrow(coords)
  if (r >= N) stop("r must be smaller than the number of spots.")
  if (!is.null(seed)) set.seed(seed)
  km <- kmeans(coords, centers = r, nstart = nstart, iter.max = 100)
  knots <- km$centers
  D <- as.matrix(dist(rbind(coords, knots)))[1:N, (N + 1):(N + r), drop = FALSE]
  if (is.null(lengthscale)) {
    dk <- as.matrix(dist(knots))
    diag(dk) <- Inf
    lengthscale <- ls_mult * median(apply(dk, 1, min))
  }
  Phi <- exp(-(D^2) / (2 * lengthscale^2))
  list(knots = knots, D = D, Phi = Phi, lengthscale = lengthscale)
}


# ==============================================================
# D. SPHERE DETECTION METRICS
# ==============================================================
# Rank-based AUC 
auc_rank <- function(score, truth) {
  truth <- as.integer(truth)
  n1 <- sum(truth)
  n0 <- sum(1 - truth)
  if (n1 == 0 || n0 == 0) {return(NA_real_)}
  r <- rank(score)
  (sum(r[truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)}

# Average precision (area under the precision-recall curve).
avg_precision <- function(score, truth) {
  truth <- as.integer(truth)
  if (sum(truth) == 0) {return(NA_real_)}
  o <- order(score, decreasing = TRUE)
  t <- truth[o]
  sum((cumsum(t) / seq_along(t))[t == 1]) / sum(t)
}

# Bayesian FDR : same nominal-FDR for competitors.
bayes_fdr_select <- function(prob, alpha = 0.05) {
  o <- order(prob, decreasing = TRUE)
  efdr <- cumsum(1 - prob[o]) / seq_along(o)
  k <- sum(efdr <= alpha)
  sel <- integer(length(prob))
  if (k > 0) sel[o[seq_len(k)]] <- 1L
  sel}

# Matthews correlation coefficient.
mcc_score <- function(TP, FP, TN, FN) {
  den <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  if (den == 0) return(0)
  ((TP * TN) - (FP * FN)) / den
}

# Full metric set. signal_class (optional) gives TPR by weak/moderate/strong:
detection_metrics <- function(prob, truth, signal_class = NULL, threshold = 0.5, fdr_alpha = 0.05) {
  truth <- as.integer(truth)
  rates <- function(pred) {
    TP <- sum(pred == 1 & truth == 1)
    FP <- sum(pred == 1 & truth == 0)
    TN <- sum(pred == 0 & truth == 0)
    FN <- sum(pred == 0 & truth == 1)
    TPR <- TP / (TP + FN)
    FPR <- FP / (FP + TN)
    prec <- if (TP + FP > 0) TP / (TP + FP) else NA_real_
    # Same conventions as evaluate_method(): nothing called -> FDR 0, F1 0, Precision NA.
    F1 <- 2 * TP / (2 * TP + FP + FN)
    c(TPR = TPR, FPR = FPR, Precision = prec,
      FDR = if (TP + FP > 0) FP / (TP + FP) else 0,
      F1 = F1, MCC = mcc_score(TP, FP, TN, FN))
  }
  thr <- rates(as.integer(prob >= threshold))
  sel <- bayes_fdr_select(prob, fdr_alpha)
  bf <- rates(sel)
  out <- data.frame(
    AUC = auc_rank(prob, truth), AP = avg_precision(prob, truth),
    t(setNames(thr, paste0(names(thr), "_thr"))),
    t(setNames(bf, paste0(names(bf), "_bfdr"))), check.names = FALSE
  )
  if (!is.null(signal_class)) {
    for (cl in c("weak", "moderate", "strong")) {
      idx <- which(signal_class == cl)
      out[[paste0("TPR_bfdr_", cl)]] <- if (length(idx) > 0) mean(sel[idx] == 1) else NA_real_
    }
  }
  out
}



# ==============================================================
# E. COMPETING METHODS
# ==============================================================
# ==============================================================
# COMPETITOR WRAPPERS: SAFE INSIDE PARALLEL WORKERS
# ==============================================================
# WHY: the old wrappers ended with closeAllConnections(). Inside a future::multisession
# worker, one of those "connections" is the socket back to your main R session, and
# future's output capture is another. Closing them makes the main session stop hearing from
# the worker (FutureInterruptError), the worker's printing leaks to your console, and at the
# end the worker cannot send its result back ("invalid connection ... sendData.SOCK0node",
# "no sink to remove", "Execution halted").
#
# FIX: close only the connections that the method itself opened while it ran.
# SPARK cores: set options(sphere.spark_cores = k) to change; default is 1 so that
# (workers x chains) plus SPARK does not use more cores than the computer has.

# Records the connections open now; call the returned function to close only newer ones.
close_new_connections <- function() {
  before <- as.integer(rownames(showConnections(all = TRUE)))
  function() {
    now <- as.integer(rownames(showConnections(all = TRUE)))
    for (con in setdiff(now, before)) try(close(getConnection(con)), silent = TRUE)
  }
}

# SPARK
#-----------------------------------------------------------------------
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

# SPARK-X
#-----------------------------------------------------------------------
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

# HEARTSVG
#-----------------------------------------------------------------------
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

#BOOST-GP
#-----------------------------------------------------------------------
boostgp_mymodel <- function(count, loc, iter = 1000, burn = 500) {
  tictoc::tic()
  m <- as.matrix(loc[, 1:2])
  rg <- apply(m, 2, function(z) diff(range(z)))
  h <- sqrt(prod(rg) / nrow(m))                   # average spacing between spots
  loc_s <- sweep(m, 2, apply(m, 2, min)) / h      # now spacing ~ 1, like a grid
  if (is.null(colnames(count))) colnames(count) <- paste0("Gene", seq_len(ncol(count)))
  keep <- colSums(count > 0) >= 2                 # BOOST-GP needs some non-zero counts per gene
  res <- boost.gp(Y = as.matrix(count[, keep, drop = FALSE]), loc = loc_s, iter = iter, burn = burn)
  tictoc::toc()
  res
}


# BOOST-GP
#-----------------------------------------------------------------------
# load_boostgp <- function(dir = "/Users/esarfofosu/Library/CloudStorage/OneDrive-
#                          UniversityofWisconsin-LaCrosse/RESEARCH/Project 2/SPHERE_Manuscript_codes/
#                          Simulation_Study/R codes for running simulation analysis/BOOST-GP") {
#   old <- setwd(dir); on.exit(setwd(old))
#   source("R/boost.gp.R")
# 
# }
load_boostgp <- function(dir = "BOOST-GP") {
  old <- setwd(dir); on.exit(setwd(old))
  source("R/boost.gp.R")
}
load_boostgp()


# ==============================================================
# F. COMPARING ALL METHODS ON ONE DATASET
# ==============================================================

# res for SPHERE: numeric vector of posterior mean prob_SE in gene_names order.
# output: SPARK combined_pvalue/adjusted_pvalue; SPARK-X combinedPval/adjustedPval;
# HEARTSVG gene/pval/p_adj/rank; BOOST-GP BF/PPI/pval; nnSVG pval/padj/LR_stat).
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

# SE calls for one standardized method.
#   rule="common": same nominal FDR alpha for every method.
#   rule="native": each method's own default rule.
make_se_calls<-function(std,alpha=0.05,rule=c("common","native"),p_adjust="BH",
                        boostgp_common=c("bayes_fdr","pvalue")){
  rule<-match.arg(rule); boostgp_common<-match.arg(boostgp_common)
  type<-std$method_type[1]
  use_prob<-type=="SPHERE"||(type=="BOOST-GP"&&(rule=="native"||boostgp_common=="bayes_fdr"))
  if(use_prob){
    if(type=="BOOST-GP"){
      call<-bayes_fdr_select(std$prob,alpha)
    }else{
      call<-if(rule=="common")bayes_fdr_select(std$prob,alpha) else as.integer(std$prob>=0.5)
    }
  }else{
    call<-if(rule=="common")as.integer(p.adjust(std$pval,method=p_adjust)<=alpha)
    else as.integer(!is.na(std$padj_native)&std$padj_native<=alpha)
  }
  call[std$missing]<-0L
  call
}

# Metrics for one method given its standardized output and calls.
evaluate_method <- function(std, call, truth, signal_class = NULL) {
  truth <- as.integer(truth)
  call <- as.integer(call)
  TP <- sum(call == 1 & truth == 1)
  FP <- sum(call == 1 & truth == 0)
  TN <- sum(call == 0 & truth == 0)
  FN <- sum(call == 0 & truth == 1)
  out <- data.frame(
    AUC = auc_rank(std$score, truth), AP = avg_precision(std$score, truth),
    n_called = TP + FP, TPR = TP / (TP + FN), FPR = FP / (FP + TN),
    Precision = if (TP + FP > 0) TP / (TP + FP) else NA_real_,
    FDR = if (TP + FP > 0) FP / (TP + FP) else 0, # empirical FDR (0 if nothing called)
    F1 = 2 * TP / (2 * TP + FP + FN),
    MCC = mcc_score(TP, FP, TN, FN),
    n_missing = sum(std$missing)
  )
  if (!is.null(signal_class)) {
    for (cl in c("weak", "moderate", "strong")) {
      idx <- which(signal_class == cl)
      out[[paste0("TPR_", cl)]] <- if (length(idx) > 0) mean(call[idx] == 1) else NA_real_
    }
  }
  out
}

# ROC and precision-recall curve points (one point per distinct score threshold).
roc_pr_curve <- function(score, truth) {
  truth <- as.integer(truth)
  o <- order(score, decreasing = TRUE)
  s <- score[o]
  t <- truth[o]
  last <- c(diff(s) != 0, TRUE) # end of each tie group
  tp <- cumsum(t)[last]
  fp <- cumsum(1 - t)[last]
  data.frame(
    FPR = c(0, fp / sum(1 - t)), TPR = c(0, tp / sum(t)),
    Recall = c(0, tp / sum(t)), Precision = c(1, tp / (tp + fp))
  )
}

# Full comparison across methods on ONE dataset.
compare_methods <- function(outputs, types, truth, gene_names, signal_class = NULL, alpha = 0.05,
                            p_adjust = "BH", runtime = NULL, boostgp_common = c("bayes_fdr", "pvalue")) {
  boostgp_common <- match.arg(boostgp_common)
  if (length(outputs) != length(types)) stop("outputs and types must have the same length.", call. = FALSE)
  std <- Map(function(res, ty) standardize_method_output(res, ty, gene_names), outputs, types)
  names(std) <- names(outputs)
  tab <- do.call(rbind, lapply(names(std), function(m) {
    do.call(rbind, lapply(c("common", "native"), function(rl) {
      call <- make_se_calls(std[[m]], alpha = alpha, rule = rl, p_adjust = p_adjust, boostgp_common = boostgp_common)
      cbind(
        method = m, rule = rl, evaluate_method(std[[m]], call, truth, signal_class),
        runtime_sec = if (!is.null(runtime) && m %in% names(runtime)) unname(runtime[m]) else NA_real_
      )
    }))
  }))
  rownames(tab) <- NULL
  curves <- do.call(rbind, lapply(names(std), function(m) cbind(method = m, roc_pr_curve(std[[m]]$score, truth))))
  calls <- sapply(names(std), function(m) {
    make_se_calls(std[[m]],
                  alpha = alpha, rule = "common", p_adjust = p_adjust,
                  boostgp_common = boostgp_common
    )
  })
  rownames(calls) <- gene_names
  list(table = tab, curves = curves, standardized = std, calls_common = calls, alpha = alpha, p_adjust = p_adjust)
}



# ==============================================================
# G. GENERATING EXCLUSIVE SE AND NON-SE PATHWAY STRUCTURES
# ==============================================================
# Creates a controlled gene-pathway membership matrix where selected
# pathways contain only SE genes or only non-SE genes.

# Generate gene-pathway membership and true SE indicators.
generate_exclusive_pathway_membership <- function(num_genes, num_pathways, n_se = NULL,
                                                  prop_se = 0.4, n_se_pathways = NULL, prop_se_pathways = NULL, se_pathways = NULL,
                                                  min_membership = 1, max_membership = 4, balanced = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  P <- num_genes
  K <- num_pathways
  if (is.null(n_se)) n_se <- round(prop_se * P)
  n_se <- as.integer(n_se)
  if (is.null(se_pathways)) {
    if (is.null(n_se_pathways)) {
      if (is.null(prop_se_pathways)) stop("Specify n_se_pathways, prop_se_pathways or se_pathways.")
      n_se_pathways <- round(prop_se_pathways * K)
    }
    n_se_pathways <- as.integer(n_se_pathways)
    if (length(n_se_pathways) != 1 || is.na(n_se_pathways) || n_se_pathways < 1 || n_se_pathways >= K) stop("n_se_pathways must be between 1 and num_pathways-1.")
    se_pathways <- sort(sample.int(K, n_se_pathways))
  } else {
    if (is.character(se_pathways)) se_pathways <- match(se_pathways, paste0("Pathway", seq_len(K)))
    se_pathways <- sort(unique(as.integer(se_pathways)))
  }
  if (length(se_pathways) == 0 || anyNA(se_pathways) || any(se_pathways < 1 | se_pathways > K) || length(se_pathways) >= K) stop("Invalid se_pathways.")
  if (length(n_se) != 1 || is.na(n_se) || n_se < 1 || n_se >= P) stop("n_se must be between 1 and num_genes-1.")
  if (length(min_membership) != 1 || length(max_membership) != 1 || is.na(min_membership) || is.na(max_membership) || min_membership < 1 || max_membership < min_membership || min_membership != as.integer(min_membership) || max_membership != as.integer(max_membership)) stop("Invalid membership limits.")
  nonse_pathways <- setdiff(seq_len(K), se_pathways)
  n_nonse <- P - n_se
  if (n_se < length(se_pathways) || n_nonse < length(nonse_pathways)) stop("Each pathway needs at least one gene. Increase the group size or reduce its number of pathways.")
  if (min_membership > length(se_pathways) || min_membership > length(nonse_pathways)) stop("min_membership exceeds the number of pathways available to one gene group.")
  
  # Safe sampling: sample(x,n) with a single number x draws from 1:x, so pick from the vector itself.
  pick <- function(x, n) x[sample.int(length(x), n)]
  
  # Allocate genes to pathways within their own SE class.
  make_group <- function(n_genes, pathways) {
    k <- length(pathways)
    A <- matrix(0L, n_genes, k)
    
    # Guarantee that every pathway contains at least one gene.
    order_genes <- sample.int(n_genes)
    order_pathways <- sample.int(k)
    for (i in seq_len(k)) A[order_genes[i], order_pathways[i]] <- 1L
    
    # Ensure every gene has at least min_membership pathways.
    for (i in seq_len(n_genes)) {
      need <- min_membership - sum(A[i, ])
      if (need > 0) {
        available <- which(A[i, ] == 0)
        selected <- pick(available, need)
        A[i, selected] <- 1L
      }
    }
    
    # Assign additional memberships up to max_membership.
    upper <- min(max_membership, k)
    if (upper > min_membership) {
      for (i in seq_len(n_genes)) {
        target <- sample(min_membership:upper, 1)
        need <- target - sum(A[i, ])
        if (need > 0) {
          available <- which(A[i, ] == 0)
          if (balanced) {
            selected <- integer(0)
            for (h in seq_len(need)) {
              remaining <- setdiff(available, selected)
              loads <- colSums(A)[remaining]
              candidates <- remaining[loads == min(loads)]
              selected <- c(selected, pick(candidates, 1))
            }
          } else {
            selected <- pick(available, need)
          }
          A[i, selected] <- 1L
        }
      }
    }
    colnames(A) <- paste0("Pathway", pathways)
    A
  }
  
  # Randomly assign exactly n_se genes as SE.
  Z <- integer(P)
  Z[sample.int(P, n_se)] <- 1L
  se_idx <- which(Z == 1)
  nonse_idx <- which(Z == 0)
  M <- matrix(0L, P, K)
  colnames(M) <- paste0("Pathway", seq_len(K))
  rownames(M) <- paste0("Gene", seq_len(P))
  M[se_idx, se_pathways] <- make_group(n_se, se_pathways)
  M[nonse_idx, nonse_pathways] <- make_group(n_nonse, nonse_pathways)
  list(M = M, Z = Z, se_idx = se_idx, nonse_idx = nonse_idx, se_pathways = se_pathways, nonse_pathways = nonse_pathways, n_se = n_se, n_nonse = n_nonse, n_se_pathways = length(se_pathways), prop_se_pathways = length(se_pathways) / K)
}


# Verify that SE and non-SE genes belong exclusively to their designated pathways.
validate_exclusive_pathways <- function(M, Z, se_pathways) {
  M <- as.matrix(M)
  P <- nrow(M)
  K <- ncol(M)
  if (length(Z) != P) stop("Z must have one value per gene.")
  if (is.character(se_pathways)) se_pathways <- match(se_pathways, colnames(M))
  se_pathways <- sort(unique(as.integer(se_pathways)))
  if (length(se_pathways) == 0 || anyNA(se_pathways) || any(se_pathways < 1 | se_pathways > K)) stop("Invalid se_pathways.")
  nonse_pathways <- setdiff(seq_len(K), se_pathways)
  se_idx <- which(Z == 1)
  nonse_idx <- which(Z == 0)
  checks <- c(
    every_gene_has_pathway = all(rowSums(M) > 0),
    every_pathway_has_gene = all(colSums(M) > 0),
    se_only_in_se_pathways = all(M[se_idx, nonse_pathways, drop = FALSE] == 0),
    nonse_only_in_nonse_pathways = all(M[nonse_idx, se_pathways, drop = FALSE] == 0),
    all_se_pathways_have_se = all(colSums(M[se_idx, se_pathways, drop = FALSE]) > 0),
    all_nonse_pathways_have_nonse = all(colSums(M[nonse_idx, nonse_pathways, drop = FALSE]) > 0)
  )
  summary <- data.frame(
    pathway = colnames(M),
    type = ifelse(seq_len(K) %in% se_pathways, "SE", "NonSE"),
    total_genes = colSums(M),
    se_genes = colSums(M[se_idx, , drop = FALSE]),
    nonse_genes = colSums(M[nonse_idx, , drop = FALSE])
  )
  list(valid = all(checks), checks = checks, summary = summary)
}



# ==============================================================
# H. EXCLUPATH DESIGN + PATHWAY COMPOSITION SUMMARY
# ==============================================================
# exclupath = "exclusive pathways with non-SE genes mixed in":
#   * n_se_pathways of the pathways are SE pathways; the rest are non-SE pathways.
#   * SE genes appear ONLY in SE pathways (never in a non-SE pathway).
#   * Each SE pathway holds exactly `se_per_pathway` SE genes (balanced), plus
#     `nonse_per_se_pathway` non-SE genes (at least 1), so SE pathways are never SE-only.
#     [CHANGED 1] Every pathway may be an SE pathway (e.g. 10 SE genes spread one per pathway);
#     the non-SE genes then all sit inside the SE pathways.
#   * Non-SE pathways hold only non-SE genes, with balanced sizes.
# Example: 50 genes, 10 SE, 10 pathways, 5 SE pathways, se_per_pathway = 4,
#   nonse_per_se_pathway = 1  ->  each SE pathway: 4 SE + 1 non-SE (80% SE);
#   each SE gene sits in 2 SE pathways (4 x 5 = 20 places / 10 SE genes);
#   the other 35 non-SE genes fill the 5 non-SE pathways, 7 each.

# --------------------------------------------------------------
# 1. GENERATOR
# --------------------------------------------------------------
#   num_genes, num_pathways, n_se       : sizes
#   n_se_pathways / prop_se_pathways    : how many pathways are SE pathways (or give se_pathways)
#   se_per_pathway                      : SE genes in EACH SE pathway (balanced). Must satisfy
#                                         n_se <= se_per_pathway * n_se_pathways <= n_se * n_se_pathways
#   nonse_per_se_pathway                : non-SE genes added to EACH SE pathway (>= 1). [CHANGED 2]
#                                         (num_genes - n_se) / num_pathways spreads the non-SE genes
#                                         evenly over all pathways (e.g. 40 / 10 = 4).
#   contam_bridge                       : FALSE = those non-SE genes belong only to the SE pathway;
#                                         TRUE  = they also keep a non-SE pathway (link SE and non-SE pathways)
#   nonse_prob_multi                    : chance a non-SE gene also joins a second non-SE pathway
generate_exclupath_membership <- function(num_genes, num_pathways, n_se, n_se_pathways = NULL, prop_se_pathways = 0.5,
                                          se_pathways = NULL, se_per_pathway = NULL, nonse_per_se_pathway = 1,
                                          contam_bridge = FALSE, nonse_prob_multi = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  P <- as.integer(num_genes); K <- as.integer(num_pathways); n_se <- as.integer(n_se)
  pick <- function(x, n) x[sample.int(length(x), n)]
  # which pathways are SE pathways
  if (is.null(se_pathways)) {
    if (is.null(n_se_pathways)) n_se_pathways <- round(prop_se_pathways * K)
    se_pathways <- sort(sample.int(K, n_se_pathways))
  } else se_pathways <- sort(unique(as.integer(se_pathways)))
  k_se <- length(se_pathways); nonse_pathways <- setdiff(seq_len(K), se_pathways); k_non <- length(nonse_pathways)
  # [CHANGED 3] non-SE pathways are no longer required (all pathways can be SE pathways), and
  # every SE pathway must hold at least one non-SE gene.
  if (k_se < 1) stop("Need at least one SE pathway.", call. = FALSE)
  if (nonse_per_se_pathway < 1 || nonse_per_se_pathway != round(nonse_per_se_pathway))
    stop("nonse_per_se_pathway must be a whole number >= 1 (every SE pathway needs a non-SE gene).", call. = FALSE)
  if (is.null(se_per_pathway)) se_per_pathway <- ceiling(n_se / k_se)
  if (se_per_pathway * k_se < n_se) stop("se_per_pathway x n_se_pathways must be >= n_se so every SE gene has a pathway.", call. = FALSE)
  if (se_per_pathway > n_se) stop("se_per_pathway cannot exceed n_se.", call. = FALSE)
  n_non <- P - n_se
  n_contam <- nonse_per_se_pathway * k_se
  if ((if (contam_bridge) 0 else n_contam) + k_non > n_non) stop("Not enough non-SE genes for the SE pathways and non-SE pathways.", call. = FALSE)
  # [CHANGED 4] with no non-SE pathways, every non-SE gene must go inside the SE pathways
  if (k_non == 0 && (contam_bridge || n_contam != n_non))
    stop(sprintf("All %d pathways are SE pathways, so the %d non-SE genes must all go into them: set nonse_per_se_pathway = %g.",
                 K, n_non, n_non / k_se), call. = FALSE)
  
  Z <- integer(P); Z[sample.int(P, n_se)] <- 1L
  se_idx <- which(Z == 1); non_idx <- which(Z == 0)
  M <- matrix(0L, P, K, dimnames = list(paste0("Gene", seq_len(P)), paste0("Pathway", seq_len(K))))
  
  # SE genes -> SE pathways: exactly se_per_pathway each, spreading genes evenly
  # (always pick the least-used SE genes not yet in this pathway).
  use <- setNames(integer(n_se), se_idx)
  for (k in se_pathways[sample.int(k_se)]) {
    cand <- se_idx
    chosen <- integer(0)
    for (h in seq_len(se_per_pathway)) {
      left <- setdiff(cand, chosen)
      u <- use[as.character(left)]
      g <- pick(left[u == min(u)], 1)
      chosen <- c(chosen, g); use[as.character(g)] <- use[as.character(g)] + 1L
    }
    M[chosen, k] <- 1L
  }
  
  # Non-SE genes placed in SE pathways ("contamination"), the same number in each.
  contam <- if (n_contam > 0) pick(non_idx, n_contam) else integer(0)
  if (n_contam > 0) M[cbind(contam, rep(se_pathways, each = nonse_per_se_pathway))] <- 1L
  
  # Remaining non-SE genes -> non-SE pathways, balanced (dealt out in turn).
  rest <- if (contam_bridge) non_idx else setdiff(non_idx, contam)
  rest <- rest[sample.int(length(rest))]
  M[cbind(rest, rep_len(nonse_pathways[sample.int(k_non)], length(rest)))] <- 1L
  # Optional second non-SE pathway for some non-SE genes (to the least-loaded one).
  if (nonse_prob_multi > 0 && k_non > 1) for (g in rest) if (runif(1) < nonse_prob_multi) {
    free <- nonse_pathways[M[g, nonse_pathways] == 0]
    load <- colSums(M)[free]; M[g, pick(free[load == min(load)], 1)] <- 1L
  }
  list(M = M, Z = Z, se_idx = se_idx, nonse_idx = non_idx, se_pathways = se_pathways, nonse_pathways = nonse_pathways,
       contaminants = contam, se_per_pathway = se_per_pathway, nonse_per_se_pathway = nonse_per_se_pathway,
       n_se = n_se, n_se_pathways = k_se)
}

# Check: SE genes only in SE pathways; every gene and pathway used; every SE pathway has >= 1 non-SE gene.
validate_exclupath <- function(M, Z, se_pathways) {
  M <- as.matrix(M); se_pathways <- as.integer(se_pathways); non_pw <- setdiff(seq_len(ncol(M)), se_pathways)
  checks <- c(every_gene_has_pathway = all(rowSums(M) > 0),
              every_pathway_has_gene = all(colSums(M) > 0),
              se_only_in_se_pathways = all(M[Z == 1, non_pw, drop = FALSE] == 0),
              nonse_pathways_have_no_se = all(colSums(M[Z == 1, non_pw, drop = FALSE]) == 0),
              # [CHANGED 5] was "SE pathways mostly SE"; now "at least one non-SE gene in every SE pathway"
              se_pathways_have_nonse = all(colSums(M[Z == 0, se_pathways, drop = FALSE]) >= 1))
  list(valid = all(checks), checks = checks)
}

# --------------------------------------------------------------
# 2. PATHWAY COMPOSITION (works for every design, and on saved .rds files)
# --------------------------------------------------------------
# One row per pathway: genes, SE genes, non-SE genes, % SE, and its designated type
# when se_pathways is known. attr(., "genes") counts genes by number of pathways.
pathway_composition <- function(M, Z, se_pathways = NULL) {
  M <- as.matrix(M); Z <- as.integer(Z)
  if (is.null(colnames(M))) colnames(M) <- paste0("Pathway", seq_len(ncol(M)))
  out <- data.frame(pathway = colnames(M), n_genes = colSums(M), n_SE = colSums(M[Z == 1, , drop = FALSE]),
                    n_nonSE = colSums(M[Z == 0, , drop = FALSE]), row.names = NULL)
  out$pct_SE <- round(100 * out$n_SE / pmax(out$n_genes, 1), 1)
  out$type <- if (!is.null(se_pathways) && length(se_pathways)) {
    sp <- if (is.character(se_pathways)) match(se_pathways, colnames(M)) else as.integer(se_pathways)
    ifelse(seq_len(ncol(M)) %in% sp, "SE pathway", "non-SE pathway")
  } else ifelse(out$n_SE == out$n_genes, "all SE", ifelse(out$n_SE == 0, "no SE", "mixed"))
  out <- out[order(-out$pct_SE, out$pathway), ]
  k <- rowSums(M)
  attr(out, "genes") <- as.data.frame.matrix(table(status = ifelse(Z == 1, "SE", "non-SE"),
                                                   pathways_per_gene = factor(k, levels = sort(unique(k)))))
  out
}


print_composition <- function(pc) {
  cat("\n==== PATHWAY COMPOSITION ====\n"); print(pc, row.names = FALSE)
  cat("\nGenes by number of pathways they belong to:\n"); print(attr(pc, "genes"))
  cat(sprintf("\nTotal: %d SE and %d non-SE genes\n", sum(attr(pc, "genes")["SE", ]), sum(attr(pc, "genes")["non-SE", ])))
  invisible(pc)
}

# From a saved replicate file (any design):
# x <- readRDS("SPHERE_....rds")
# print_composition(pathway_composition(x$data$pathway_membership, x$data$truth, x$data$se_pathways))



# ==============================================================
# I. PATTERN-BASED, PATHWAY-AWARE SIGNAL
# ==============================================================
# Idea: exactly the same SE layout as the model-based simulation (exclusive, exclupath, car,
# hot_pathways, random: which genes are SE and which pathways they sit in come from
# make_sim_design()), but the spatial signal of each SE gene is a fixed SHAPE (hotspot, streak,
# gradient, ring, wave) instead of a draw from a Gaussian-process kernel. Counts are then
# generated the same way:  log lambda = mu0 + Beta_j + eps_ij + eta_ij,  Y ~ Poisson(N_i lambda).
#
# Functions: draw_pattern_shape(), simulate_pattern(), assign_pattern_parameters(),
#            make_pattern_design(), plot_sim_patterns().
# simulate_counts() and design_label() (section B8) already handle pattern designs.
# --------------------------------------------------------------


# ==============================================================
# I1. ONE SPATIAL SHAPE
# ==============================================================
# Random location / orientation of one pattern, in coordinates rescaled to [0, 1].
# Centres stay away from the edges so hotspots and rings are not cut off.
draw_pattern_shape <- function() {
  list(cx = runif(1, 0.25, 0.75), cy = runif(1, 0.25, 0.75),   # centre
       angle = runif(1, 0, 2 * pi),                              # direction (streak, gradient, wave); full circle so gradients can point any way
       radius = runif(1, 0.20, 0.30),                            # ring radius
       freq = runif(1, 1, 2), phase = runif(1, 0, 2 * pi),      # wave: cycles across the slide, offset
       wave_amp = runif(1, 0.10, 0.20))                          # wave: height of the curve
}

# Returns eta in [0, 1] for every spot (1 = high-expression region, 0 = background).
#   hotspot  : disc of the `high_prop` spots closest to the centre
#   streak   : band of the `high_prop` spots closest to a line through the centre (any angle)
#   ring     : the `high_prop` spots closest to a circle around the centre
#   wave     : the `high_prop` spots closest to a sine curve (any orientation)
#   gradient : linear ramp along a random direction: 0 before `grad_start`, rising to 1
# Shapes get a random orientation, randomness does not depend on gene_id, and the shape can be
# reused (shape = ...) so genes of one pathway can share it.
simulate_pattern <- function(spots, pat_type = c("hotspot", "streak", "gradient", "ring", "wave"),
                             high_prop = 0.3, grad_start = 0.3, shape = NULL) {
  pat_type <- match.arg(pat_type)
  xy <- as.matrix(spots[, c("x", "y")])
  u <- (xy[, 1] - min(xy[, 1])) / diff(range(xy[, 1]))
  v <- (xy[, 2] - min(xy[, 2])) / diff(range(xy[, 2]))
  n <- nrow(xy)
  n_high <- max(1L, round(high_prop * n))
  if (is.null(shape)) shape <- draw_pattern_shape()
  along  <-  (u - shape$cx) * cos(shape$angle) + (v - shape$cy) * sin(shape$angle)
  across <- -(u - shape$cx) * sin(shape$angle) + (v - shape$cy) * cos(shape$angle)
  closest <- function(score) { e <- numeric(n); e[order(score)[seq_len(n_high)]] <- 1; e }
  eta <- switch(pat_type,
                hotspot  = closest((u - shape$cx)^2 + (v - shape$cy)^2),
                streak   = closest(abs(across)),
                ring     = closest(abs(sqrt((u - shape$cx)^2 + (v - shape$cy)^2) - shape$radius)),
                wave     = closest(abs(across - shape$wave_amp * sin(2 * pi * shape$freq * along + shape$phase))),
                gradient = { t <- (along - min(along)) / diff(range(along)); pmin(1, pmax(0, (t - grad_start) / (1 - grad_start))) })
  mark <- if (pat_type == "gradient") ifelse(eta >= 0.75, "high", ifelse(eta <= 0.40, "low", "medium")) else
    ifelse(eta >= 0.5, "high", "low")
  list(eta = eta, mark = mark, shape = shape)
}


# ==============================================================
# I2. PATTERN TYPE, STRENGTH AND SIZE FOR EACH SE GENE
# ==============================================================
# Strength = log fold change between the high region and the background (eta = 1 vs 0).
# Classes weak / moderate / strong are drawn exactly like the model-based signal classes,
# so TPR by signal class works the same in every results table.
#   pattern_types    : "mixed" (all five shapes in turn) or a subset, e.g. c("hotspot", "streak")
#   pathway_patterns : "independent" = every SE gene has its own shape and location;
#                      "shared"      = SE genes of the same SE pathway share ONE shape, location and
#                                      high_prop (a co-expressed pathway module); strengths differ by gene.
#                      With overlap, a gene follows the SE pathway that holds most SE genes.
assign_pattern_parameters <- function(P, se_idx, pattern_types = "mixed", signal_scenario = "mixed",
                                      weak_range = c(0.5, 0.8), moderate_range = c(0.8, 1.1),
                                      strong_range = c(1.1, 1.5), custom_range = c(0.8, 1.2),
                                      signal_probs = c(weak = 0.4, moderate = 0.3, strong = 0.3),
                                      high_prop_range = c(0.2, 0.4), pathway_membership = NULL,
                                      pathway_patterns = c("independent", "shared")) {
  pathway_patterns <- match.arg(pathway_patterns)
  available <- c("hotspot", "streak", "gradient", "ring", "wave")
  types <- if (identical(pattern_types, "mixed")) available else match.arg(pattern_types, available, several.ok = TRUE)
  if (pathway_patterns == "shared" && is.null(pathway_membership))
    stop("pathway_patterns = 'shared' needs pathway_membership.", call. = FALSE)
  # Strength classes and values: same class sampling as the model-based signal.
  st <- assign_gp_parameters(P = P, se_idx = se_idx, signal_scenario = signal_scenario,
                             sigma_eta_range = custom_range, weak_range = weak_range,
                             moderate_range = moderate_range, strong_range = strong_range,
                             signal_probs = signal_probs, ell_range = c(1, 1))
  amp <- st$sigma_eta
  module <- rep(NA_integer_, P)
  if (length(se_idx)) {
    if (pathway_patterns == "shared") {
      M <- as.matrix(pathway_membership)
      n_se_pw <- colSums(M[se_idx, , drop = FALSE])
      module[se_idx] <- vapply(se_idx, function(j) {
        pw <- which(M[j, ] == 1)
        if (!length(pw)) return(-j)                         # gene without a pathway: its own module
        pw[which.max(n_se_pw[pw])]
      }, integer(1))
    } else module[se_idx] <- se_idx
  }
  mods <- sort(unique(module[se_idx]))
  # One shape type and one high-region size per module, shapes dealt out in turn so all are used.
  mod_type <- setNames(if (length(mods)) rep_len(types[sample.int(length(types))], length(mods)) else character(0), mods)
  mod_prop <- setNames(runif(length(mods), high_prop_range[1], high_prop_range[2]), mods)
  type <- rep("NonSE", P); prop <- rep(NA_real_, P)
  type[se_idx] <- mod_type[as.character(module[se_idx])]
  prop[se_idx] <- mod_prop[as.character(module[se_idx])]
  list(pattern_type = type, pattern_amp = amp, pattern_prop = prop, pattern_module = module,
       signal_class = st$signal_class)
}


# ==============================================================
# I3. FIXED PATTERN-BASED DESIGN
# ==============================================================
# Takes ALL the arguments of make_sim_design() (se_design, pathway_membership, true_Z,
# se_pathways, rho_u, sigma_u, fix_Z, ...) and builds the same design; then replaces the
# model-based signal settings with pattern settings. Use simulate_counts() on the result.
#   fix_pattern_shape : FALSE = new location / orientation in every replicate (like a new GP draw);
#                       TRUE  = the same shapes in every replicate.
#   center_pattern    : TRUE = eta is centred so a pattern moves expression around the slide
#                       without raising the gene's overall mean (as a GP pattern does).
#   zero_inflation    : extra share of counts set to 0 (0 = none, as in the model-based data).
make_pattern_design <- function(..., pattern_types = "mixed", pathway_patterns = c("independent", "shared"),
                                pattern_signal_scenario = NULL,
                                pattern_weak_range = c(0.5, 0.8), pattern_moderate_range = c(0.8, 1.1),
                                pattern_strong_range = c(1.1, 1.5), pattern_custom_range = c(0.8, 1.2),
                                pattern_signal_probs = NULL, high_prop_range = c(0.2, 0.4), grad_start = 0.3,
                                center_pattern = TRUE, fix_pattern_shape = FALSE, zero_inflation = 0) {
  pathway_patterns <- match.arg(pathway_patterns)
  args <- list(...)
  verbose <- if (is.null(args$verbose)) TRUE else isTRUE(args$verbose)
  args$verbose <- FALSE
  design <- do.call(make_sim_design, args)
  pr <- design$param
  P <- length(design$Z)
  scenario <- if (is.null(pattern_signal_scenario)) pr$signal_scenario else pattern_signal_scenario
  probs <- if (is.null(pattern_signal_probs)) pr$signal_probs else pattern_signal_probs
  pp <- assign_pattern_parameters(P, design$se_idx, pattern_types, scenario,
                                  pattern_weak_range, pattern_moderate_range, pattern_strong_range,
                                  pattern_custom_range, probs, high_prop_range,
                                  design$pathway_membership, pathway_patterns)
  design$signal_class <- pp$signal_class
  design$sigma_eta <- pp$pattern_amp          # pattern strength (kept under this name for summaries)
  design$ell <- rep(NA_real_, P)
  design[c("pattern_type", "pattern_amp", "pattern_prop", "pattern_module")] <- pp[c("pattern_type", "pattern_amp", "pattern_prop", "pattern_module")]
  mods <- sort(unique(stats::na.omit(pp$pattern_module)))
  design$pattern_shapes <- if (fix_pattern_shape) setNames(lapply(mods, function(m) draw_pattern_shape()), mods) else NULL
  drop <- c("weak_range", "moderate_range", "strong_range", "custom_range", "ell_range", "ell_range_scaled", "nugget",
            "signal_scenario", "signal_probs")   # replaced below; dropping them avoids two copies of the same setting
  design$param <- c(pr[setdiff(names(pr), drop)], list(
    signal_model = "pattern", signal_scenario = scenario, signal_probs = probs,
    pattern_types = pattern_types, pathway_patterns = pathway_patterns,
    weak_range = pattern_weak_range, moderate_range = pattern_moderate_range,
    strong_range = pattern_strong_range, custom_range = pattern_custom_range,
    high_prop_range = high_prop_range, grad_start = grad_start, center_pattern = center_pattern,
    fix_pattern_shape = fix_pattern_shape, zero_inflation = zero_inflation))
  if (verbose) {
    M <- design$pathway_membership
    cat("---- Pattern-based SPHERE design:", design_label(design$param), "----\n")
    cat("Fix Z:", design$fix_Z, " | Spots:", nrow(design$spots), " Genes:", P, " Pathways:", ncol(M), "\n")
    if (length(design$se_pathways)) cat("SE pathways:", paste(colnames(M)[design$se_pathways], collapse = ", "), "\n")
    se <- design$se_idx
    if (length(se)) {
      cat("Pattern types:", paste(names(table(pp$pattern_type[se])), table(pp$pattern_type[se]), collapse = ", "), "\n")
      cat("Signal classes:", paste(names(table(pp$signal_class[se])), table(pp$signal_class[se]), collapse = ", "), "\n")
      cat("Log fold change (high vs background):", paste(round(range(pp$pattern_amp[se]), 2), collapse = " - "), "\n")
      cat("Pathway patterns:", pathway_patterns, "(", length(mods), "pattern modules )\n")
    }
    invisible(summarize_pathway_se(design))
  }
  design
}


# ==============================================================
# I4. LOOK AT THE SIMULATED PATTERNS
# ==============================================================
# Spatial map of the signal (eta) of the SE genes in one replicate, one panel per gene,
# titled with the gene, its pattern, strength class and pathway(s).
#   what = "eta" (true signal) or "count" (log(1 + count / depth * median depth))
plot_sim_patterns <- function(d, genes = d$se_idx, what = c("eta", "count"), ncol = 5) {
  what <- match.arg(what)
  M <- d$pathway_membership
  lab <- vapply(genes, function(j) sprintf("Gene%d | %s, %s | %s", j,
                                           if (!is.null(d$pattern_type)) d$pattern_type[j] else "GP", d$signal_class[j],
                                           paste(colnames(M)[M[j, ] == 1], collapse = "+")), "")
  val <- if (what == "eta") d$eta[, genes, drop = FALSE] else log1p(d$Y[, genes, drop = FALSE] / d$N_i * stats::median(d$N_i))
  df <- data.frame(x = rep(d$spots$x, length(genes)), y = rep(d$spots$y, length(genes)),
                   value = as.vector(val), gene = factor(rep(lab, each = nrow(d$spots)), levels = lab))
  ggplot2::ggplot(df, ggplot2::aes(x, y, colour = value)) + ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_viridis_c(name = if (what == "eta") "signal" else "log count") +
    ggplot2::facet_wrap(~ gene, ncol = ncol) + ggplot2::coord_equal() + ggplot2::theme_bw(base_size = 8) +
    ggplot2::labs(x = NULL, y = NULL)
}
