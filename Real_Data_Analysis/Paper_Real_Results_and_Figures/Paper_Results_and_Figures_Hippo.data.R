# ============================================================================
# SPHERE: Spatial Expressed Gene Detection in Mouse Hippocampus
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
load(file.path(real_data_dir, "mousehippoSeH_paper.RData"))

ct_mat <- mousehippo_SeH$SeH_paper_data |> as.matrix()
loc <- mousehippo_SeH$SeH_spots

####################################################################
###                     Proposed method:SPHERE                   ###
####################################################################
MH_SPHERE <- readRDS("Mouse_Hippo_Results.rds")
SeH_SPHERE <- gsub("_Z$", "", MH_SPHERE$se_genes)


####################################################################
###                     Existing method:SPARK                    ###
####################################################################

MH_SPK <- spark_mymodel(ct_mat, loc) %>%  tibble::rownames_to_column("gene") 
SeH_SPARK  <- (MH_SPK |> filter(adjusted_pvalue< 0.05))$gene


####################################################################
###                     Existing method:SPARK                    ###
####################################################################
MH_HSE <- heartsvg_mymodel(ct_mat, loc)
SeH_HEARTSVG  <- (MH_HSE |>filter(p_adj < 0.05))$gene


####################################################################
###                     Existing method:SPARKX                   ###
####################################################################
MH_SPKX <- spark_x_mymodel(ct_mat, loc) %>% tibble::rownames_to_column("gene")
SeH_SPARKX  <- (MH_SPKX |> filter(adjustedPval < 0.05))$gene


# total of unique SE genes detected
#unique(c(SeH_SPHERE, SeH_SPARK, SeH_SPARKX, SeH_HEARTSVG))


####################################################################
###   FIGURE 7 - SE Genes Common to All Methods                 ###
####################################################################

common_genes <- Reduce(intersect, list(SeH_SPHERE, SeH_SPARK, SeH_SPARKX, SeH_HEARTSVG))

c1 <- plot_spatial_genes(mousehippo_SeH$SeH_paper_data, mousehippo_SeH$SeH_spots, common_genes, pal,
                         ncol =4, point_size = 6)
c1
 # ggsave("paper_figures/SeH_cmon.pdf", c1,  width = 12, height = 3, units = "in", dpi = 300)




####################################################################
### FIGURE 8 - SE genes detected by SPHERE, SPARK and HEARTSVG   ###
####################################################################

sphere_spk_hsvg <- Reduce(intersect, list(SeH_SPHERE, SeH_SPARK))
joint_not_common <- c("Gfi1", "Mfge8","Foxj1", "Igtp", "Camk2d" )


c2 <- plot_spatial_genes(mousehippo_SeH$SeH_paper_data, mousehippo_SeH$SeH_spot, joint_not_common, pal,
                         ncol = 5, point_size = 8)
c2
# ggsave("paper_figures/seh_pr_sp.pdf", c2,  width = 22, height = 5, units = "in", dpi = 300)


####################################################################
###  FIGURE 9a - SE genes detected by only by SPHERE            ###
####################################################################

only_sphere <- setdiff(SeH_SPHERE, unique(c(SeH_SPARK, SeH_SPARKX, SeH_HEARTSVG)))
only_sph <-  c("Ctnnb1", "Nr3c2" , "Zfp423")
c3 <- plot_spatial_genes(mousehippo_SeH$SeH_paper_data, mousehippo_SeH$SeH_spots, only_sph, pal, 
                         ncol = 5 , point_size = 6)
c3
# ggsave("paper_figures/seh_sph.pdf", c3, width = 12, height = 4,  units = "in", dpi = 300)


####################################################################
### FIGURE 9b - SE genes detected by only by SPARK               ###
####################################################################

only_sprk_hsvg <- setdiff( unique(c(SeH_SPARK, SeH_HEARTSVG)), unique(c(SeH_SPHERE, SeH_SPARKX)))
only_sp_hs <-  c("Pou4f1", "Sst",   "Mn1" )

c4 <- plot_spatial_genes(mousehippo_SeH$SeH_paper_data, mousehippo_SeH$SeH_spots, only_sp_hs, pal, 
                         ncol = 5 , point_size = 6)
c4
# ggsave("paper_figures/seh_on_sp.pdf", c4, width = 12, height = 4,  units = "in", dpi = 300)




###############################################
### FIGURE 10 - enrichment analysis         ###
###############################################


library(org.Mm.eg.db)

SeH_go <- run_go_enrichment(SeH_SPHERE,  org_db = org.Mm.eg.db, pval = 0.05, qval = 0.05)

## barplot
SeH_en_bar <- plot_go_bar(SeH_go, n_cat = 10, font_size = 9)
# ggsave("paper_figures/SeH_en_bar.pdf", plot = SeH_en_bar,  width = 8, height = 10, units = "in", dpi = 300)

## network plot
SeH_en_cnet <- plot_go_cnet(SeH_go, n_cat = 20)
# ggsave("paper_figures/SeH_en_cnet.pdf", plot = SeH_en_cnet, width = 12, height = 12, units = "in", dpi = 300)




















