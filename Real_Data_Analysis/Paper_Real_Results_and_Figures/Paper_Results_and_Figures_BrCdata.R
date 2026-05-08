# ============================================================================
# SPHERE: Spatial Expressed Gene Detection in Human Breast Cancer
# ============================================================================


# ---------------------------------------------------
# 0. Load packages
# ---------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  purrr, furrr, knitr, readr, parallel, rstan, dplyr, cmdstanr, posterior, clusterProfiler,
  ggplot2, magrittr, stringr, tibble, tidyr, SPARK, HEARTSVG, SPHERE
)
theme_set(theme_bw())
source("helper_func.R")

real_data_dir <- file.path("..", "Paper_real_data")
load(file.path(real_data_dir, "humanBrC_paper.RData"))

ct_mat <- human_BrC$BrC_paper_data |> as.matrix()
loc <- human_BrC$BrC_spots

####################################################################
###                     Proposed method:SPHERE                   ###
####################################################################
BC_SPHERE <- readRDS("Human_BrC_Results.rds")
BrC_SPHERE <- gsub("_Z$", "", BC_SPHERE$se_genes)
  

####################################################################
###                     Existing method:SPARK                    ###
####################################################################

BC_SPK <- spark_mymodel(ct_mat, loc) %>%  tibble::rownames_to_column("gene") 
BrC_SPARK  <- (BC_SPK |> filter(adjusted_pvalue< 0.05))$gene


####################################################################
###                     Existing method:SPARK                    ###
####################################################################
BC_HSE <- heartsvg_mymodel(ct_mat, loc)
BrC_HEARTSVG  <- (BC_HSE |>filter(p_adj < 0.05))$gene


####################################################################
###                     Existing method:SPARKX                   ###
####################################################################
BC_SPKX <- spark_x_mymodel(ct_mat, loc) %>% tibble::rownames_to_column("gene")
BrC_SPARKX  <- (BC_SPKX |> filter(adjustedPval < 0.05))$gene




####################################################################
###     FIGURE 12 - SE Genes Common to All Methods               ###
####################################################################

common_genes <- Reduce(intersect, list(BrC_SPHERE, BrC_SPARK, BrC_SPARKX, BrC_HEARTSVG))
common_subset <- c("B2M", "COL12A1", "COL1A1", "COL5A2", "COL6A2","CST3", "FXYD3", "GRINA", 
                   "HTRA1", "LUM", "POSTN", "RARRES1", "RPL29", "RPL37A", "RPL41", "RPLP2", 
                   "SFRP2", "TGM2", "TMSB4X", "TNC")

c1 <- plot_spatial_genes(human_BrC$BrC_paper_data, human_BrC$BrC_spot, common_subset, pal,
                         ncol = 5, point_size = 4)
c1
# ggsave("paper_figures/BrC_cmon.pdf", c1,  width = 12, height = 10, units = "in", dpi = 300)




###############################################################################
### FIGURE 13 -  SE genes detected by SPHERE but not common to all methods  ###
###############################################################################

sphere_not_common <- BrC_SPHERE[!BrC_SPHERE %in% common_genes]
sphere_subset <- c("AGT", "GBP1", "LOX", "MAFB", "TAX1BP1", "THBS2", "VCAN","ANTXR1")

c2 <- plot_spatial_genes(human_BrC$BrC_paper_data, human_BrC$BrC_spot, sphere_subset, pal,
                         ncol = 4, point_size = 8)
c2
# ggsave("paper_figures/BrC_pr_sp.pdf", c2,  width = 20, height = 10, units = "in", dpi = 300)


################################################################################
###  FIGURE 14 - SE genes detected by competing methods but not by SPHERE    ###
################################################################################

not_sphere <- setdiff(
  unique(c(BrC_SPARK, BrC_SPARKX, BrC_HEARTSVG)), BrC_SPHERE)

# Subset to plot
competing_subset <- c("CTPS2", "SUSD3", "ITGAX", "LSM1")

c3 <- plot_spatial_genes(human_BrC$BrC_paper_data, human_BrC$BrC_spot, competing_subset, pal, 
                         ncol = 4 , point_size = 6)
c3
# ggsave("paper_figures/BrC_un_pr.pdf", c3, width = 16, height = 4,  units = "in", dpi = 300)


#################################################
###  FIGURE 15 -  enrichment analysis         ###
#################################################


library(org.Hs.eg.db)

BrC_go <- run_go_enrichment(BrC_SPHERE,  org_db = org.Hs.eg.db, pval = 0.05, qval = 0.05)


## barplot
BrC_en_bar <- plot_go_bar(BrC_go, n_cat = 10, font_size = 9)
 # ggsave("paper_figures/BrC_en_bar.pdf", BrC_en_bar ,  width = 8, height = 10, units = "in", dpi = 300)


## network plot
 BrC_en_cnet <- plot_go_cnet(BrC_go, n_cat = 20)
# ggsave("paper_figures/BrC_en_cnet.pdf", plot = BrC_en_cnet, width = 12, height = 12, units = "in", dpi = 300)



























