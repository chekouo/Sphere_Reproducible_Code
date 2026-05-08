# ===================================================
# Simulation Data Generation for SPHERE
# ===================================================

library(SPHERE)

dir.create("SPHERE_sim_data", showWarnings = FALSE)

# ---------------------------------------------------
# 1. Define simulation grid
# ---------------------------------------------------
scenarios <- list(
  list(num_spots = 100, num_genes = 50),
  list(num_spots = 100, num_genes = 100),
  list(num_spots = 150, num_genes = 50),
  list(num_spots = 150, num_genes = 250),
  list(num_spots = 250, num_genes = 50),
  list(num_spots = 250, num_genes = 300)
)

patterns    <- c("hotspot", "gradient", "model")
K           <- 50
base_seed   <- 29
G           <- 10
rho         <- 0.9
prop        <- c(0.8, 0.2)

# ---------------------------------------------------
# 2. Generate data
# ---------------------------------------------------
for (sc in scenarios) {
  num_spots <- sc$num_spots
  num_genes <- sc$num_genes
  gene_grp  <- generate_gene_grp(num_genes, G)
  
  # GP parameters for SE genes (depends on num_genes)
  num_se <- prop[2] * num_genes
  t_gs   <- seq(1.5, by = 0.05, length.out = num_se)
  l_gs   <- seq(1.0, by = 0.03, length.out = num_se)
  
  for (pat in patterns) {
    for (rep in 1:K) {
      
      seed <- base_seed + rep
      
      spots <- SPHERE::generate_spatial_spots(
        num_spots, x1 = 2, x2 = 4, y1 = 5, y2 = 11, seed = seed
      )
      
      if (pat == "model") {
        
        full_dat <- SPHERE::generate_genedata_model(
          spots        = spots,
          num_genes    = num_genes,
          prop         = prop,
          G            = G,
          gene_grp     = gene_grp,
          rho          = rho,
          tau_beta     = 20,
          tau_gs       = t_gs,
          ell_gs       = l_gs,
          depth_model  = "negbin",
          depth_lambda = 5,
          depth_size   = 5,
          depth_fixed  = 1,
          target_mean  = 10,
          seed         = seed,
          verbose      = TRUE
        )
        
      } else {
        
        full_dat <- SPHERE::generate_genedata_pattern(
          spots         = spots,
          num_genes     = num_genes,
          prop          = prop,
          zero_prop     = 0.2,
          pat_type      = pat,
          G             = G,
          gene_grp      = gene_grp,
          rho           = rho,
          high_exp_prop = 0.3,
          grad_percent  = 0.3,
          eta_scale     = 5,
          target_mean   = 10,
          depth_model   = "negbin",
          depth_lambda  = 5,
          depth_size    = 5,
          seed          = seed,
          verbose       = TRUE
        )
      }
      
      # ---------------------------------------------------
      # 3. Bundle and save
      # ---------------------------------------------------
      sim_data <- full_dat
      
      fname <- sprintf(
        "spot%d_gene%d_prop%s_G%d_rho%s_seed%d_rep%02d_%s.RData",
        num_spots, num_genes,
        paste0(prop[1] * 100, "_", prop[2] * 100),
        G, gsub("\\.", "", as.character(rho)),
        seed, rep, pat
      )
      
      save(sim_data, file = file.path("SPHERE_sim_data", fname))
      cat(sprintf("Saved: %s\n", fname))
    }
  }
}

cat("\nDone. Generated", length(scenarios) * length(patterns) * K, "datasets.\n")










