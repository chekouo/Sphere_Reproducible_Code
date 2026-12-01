# ============================================================================
# SPHERE: Spatially Expressed Gene Detection in Mouse Hippocampus
# Figures and tables for the manuscript and the Supplementary Materials (SM)
# ============================================================================


# ---------------------------------------------------
# 0. Load packages and the slim results (made by SPHERE_SeH_prepare.R)
# ---------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(dplyr, tidyr, stringr, ggplot2, patchwork, clusterProfiler, org.Mm.eg.db)
theme_set(theme_bw())
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
dir.create("paper_figures_SeH", showWarnings = FALSE)

slim   <- readRDS("SPH_Real_results/Hippo_slim.rds")
genes  <- slim$data$gene_names
ct_mat <- slim$data$Y
loc    <- slim$data$spots
N_i    <- slim$data$N_i
expr_norm <- log1p(sweep(ct_mat, 1, N_i, "/") * median(N_i))   # depth-normalized, for the maps


####################################################################
###                    SE genes of every method                  ###
####################################################################
# SPHERE and SPHERE-NP: Bayesian FDR 0.05. Other methods: Benjamini-Hochberg on raw p-values, FDR 0.05.
bh_call <- function(p) genes[!is.na(p) & p.adjust(p, "BH") <= 0.05]
SeH_SPHERE    <- genes[slim$sphere$call]
SeH_SPHERE_NP <- genes[slim$sphere_np$call]
sets <- c(list(SPHERE = SeH_SPHERE, `SPHERE-NP` = SeH_SPHERE_NP), lapply(slim$competitors, function(z) bh_call(z$pval)))
lengths(sets)


# ---------------------------------------------------
# Plotting tools
# ---------------------------------------------------
method_cols <- c("SPHERE" = "#1f4e8c", "SPHERE-NP" = "#eb6834", "SPARK" = "#008300", "SPARK-X" = "#4896D4",
                 "HEARTSVG" = "#d9a400", "nnSVG" = "#e87ba4")
expr_cols   <- c("#00274c", "#00274c", "lightyellow2", "#ffcb05", "#ffcb05")

# Spatial maps: each gene scaled to its 5th-95th percentile
rel_expr <- function(x) { q <- quantile(x, c(0.05, 0.95)); if (q[2] <= q[1]) 0 * x else pmin(pmax((x - q[1]) / (q[2] - q[1]), 0), 1) }
plot_genes <- function(g, ncol = 5) {
  d <- bind_rows(lapply(g, function(k) data.frame(x = loc$x, y = loc$y, gene = k, value = rel_expr(expr_norm[, k]))))
  d$gene <- factor(d$gene, levels = g)
  ggplot(d, aes(x, y, colour = value)) + geom_point(size = 3) +
    scale_colour_gradientn(colours = expr_cols, limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Relative\nexpression") +
    facet_wrap(~ gene, ncol = min(ncol, length(g))) + coord_equal(clip = "off") +
    scale_x_continuous(expand = expansion(mult = 0.02)) + scale_y_continuous(expand = expansion(mult = 0.02)) +
    theme_void(base_size = 11) +
    theme(strip.text = element_text(face = "bold.italic", margin = margin(b = 2)), legend.title = element_text(size = 9),
          legend.box.spacing = unit(12, "pt"), panel.spacing.x = unit(0.3, "lines"), panel.spacing.y = unit(0.8, "lines"))
}
save_genes <- function(pl, file, width = 12, ncol = 5, extra = 0.3) {   # height follows the shape of the tissue
  n <- nlevels(pl$data$gene); nc <- min(ncol, n); nr <- ceiling(n / nc)
  ggsave(file, pl, width = width, height = nr * ((width - 1.2) / nc * diff(range(loc$y)) / diff(range(loc$x)) + 0.3) + extra)
}

# GO bar plot (one panel per ontology) and gene-concept network
plot_go_bar <- function(go_res, n_cat = 10, font_size = 9) {
  barplot(go_res, showCategory = n_cat, split = "ONTOLOGY", font.size = font_size) +
    facet_grid(ONTOLOGY ~ ., scales = "free")
}
plot_go_cnet <- function(go_res, n_cat = 20) {
  cnetplot(go_res, showCategory = n_cat, color_edge = "category") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

# UpSet plot: number of genes detected by exactly each combination of methods
plot_upset <- function(sets, n_max = 15) {
  all_g <- unique(unlist(sets)); M <- sapply(sets, function(s) all_g %in% s)
  key <- apply(M, 1, paste, collapse = ""); tab <- head(sort(table(key), decreasing = TRUE), n_max); ids <- names(tab)
  bars <- data.frame(id = factor(ids, levels = ids), n = as.integer(tab))
  dots <- expand.grid(id = factor(ids, levels = ids), method = factor(names(sets), levels = rev(names(sets))))
  dots$on <- M[match(as.character(dots$id), key), ][cbind(seq_len(nrow(dots)), match(as.character(dots$method), names(sets)))]
  segs <- dots %>% dplyr::filter(on) %>% group_by(id) %>% summarise(lo = min(as.integer(method)), hi = max(as.integer(method)))
  p_bar <- ggplot(bars, aes(id, n)) + geom_col(fill = "grey25", width = 0.65) + geom_text(aes(label = n), vjust = -0.4, size = 3) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + labs(x = NULL, y = "Genes") + theme_minimal(base_size = 11) +
    theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
  p_dot <- ggplot(dots, aes(id, method)) + geom_blank() +
    geom_segment(data = segs, aes(x = id, xend = id, y = lo, yend = hi), inherit.aes = FALSE, linewidth = 0.9, colour = "grey25") +
    geom_point(aes(colour = ifelse(on, as.character(method), "off")), size = 3.2) +
    scale_colour_manual(values = c(method_cols, off = "grey88"), guide = "none") + labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 11) + theme(axis.text.x = element_blank(), panel.grid = element_blank())
  p_set <- ggplot(data.frame(method = factor(names(sets), levels = rev(names(sets))), n = lengths(sets)), aes(n, method, fill = method)) +
    geom_col(width = 0.6) + scale_fill_manual(values = method_cols, guide = "none") + scale_x_reverse() +
    labs(x = "Detected", y = NULL) + theme_minimal(base_size = 10) + theme(axis.text.y = element_blank(), panel.grid = element_blank())
  wrap_plots(plot_spacer(), p_bar, p_set, p_dot, ncol = 2, widths = c(1, 4), heights = c(2, 1))
}


####################################################################
###       FIGURE 8 - Overlap of the SE genes among methods       ###
####################################################################
upset_SeH <- plot_upset(sets)
upset_SeH
ggsave("paper_figures_SeH/upset_real_SeH.pdf", upset_SeH, width = 9, height = 5)


####################################################################
###      FIGURE 7 - SE genes common to all five methods          ###
####################################################################
common_genes  <- Reduce(intersect, sets[c("SPHERE", "SPARK", "SPARK-X", "HEARTSVG", "nnSVG")])
common_subset <- c("Lyve1", "Mfge8", "Mog", "Myh14", "Ndnf")   # five of the seven genes, shown in the figure
stopifnot(all(common_subset %in% common_genes))
c1 <- plot_genes(common_subset, ncol = 5)
c1
save_genes(c1, "paper_figures_SeH/SeH_common_spatial.pdf", ncol = 5)


####################################################################
###      FIGURE 9a - SE genes detected only by SPHERE            ###
####################################################################
competitors <- unique(unlist(sets[c("SPARK", "SPARK-X", "HEARTSVG", "nnSVG")]))
only_sphere <- setdiff(SeH_SPHERE, competitors)
sphere_subset <- c("Lhx6", "Zic4", "Mnat1")                    # genes shown in the figure
stopifnot(all(sphere_subset %in% only_sphere))
c2 <- plot_genes(sphere_subset, ncol = 3)
c2
save_genes(c2, "paper_figures_SeH/SeH_sphere_spatial.pdf", width = 8, ncol = 3)


####################################################################
###   FIGURE 9b - SE genes detected only by competing methods    ###
####################################################################
not_sphere <- setdiff(competitors, SeH_SPHERE)
competing_subset <- c("Hoxd12", "Sp1", "Hltf")                 # genes shown in the figure
stopifnot(all(competing_subset %in% not_sphere))
c3 <- plot_genes(competing_subset, ncol = 3)
c3
save_genes(c3, "paper_figures_SeH/SeH_cope_spatial.pdf", width = 8, ncol = 3)


#################################################
###  FIGURE 10 - GO enrichment                ###
#################################################
# Background: the mouse genome (no term is enriched against the 249 tested genes)
to_id <- function(g) suppressMessages(bitr(g, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db))$ENTREZID
SeH_go <- enrichGO(gene = to_id(SeH_SPHERE), OrgDb = org.Mm.eg.db, ont = "ALL", keyType = "ENTREZID",
                   pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE, pool = TRUE)
SeH_go_bg <- enrichGO(gene = to_id(SeH_SPHERE), universe = to_id(genes), OrgDb = org.Mm.eg.db, ont = "ALL", keyType = "ENTREZID",
                      pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE, pool = TRUE)
nrow(as.data.frame(SeH_go_bg))               # 0: no term against the tested genes

SeH_en_bar <- plot_go_bar(SeH_go, n_cat = 10, font_size = 9)
SeH_en_bar
ggsave("paper_figures_SeH/SeH_en_bar.pdf", SeH_en_bar, width = 8, height = 10)


#################################################
###  SM - Gene-concept network                ###
#################################################
SeH_en_cnet <- plot_go_cnet(SeH_go, n_cat = 20)
SeH_en_cnet
ggsave("paper_figures_SeH/SeH_en_cnet.pdf", SeH_en_cnet, width = 12, height = 12)


#################################################
###  SM - Posterior of rho_u                  ###
#################################################
rho <- slim$sphere$rho_u
round(c(mean = mean(rho), quantile(rho, c(0.025, 0.975))), 2)
rho_dens <- ggplot(data.frame(rho), aes(rho)) +
  geom_density(fill = "#1f4e8c", alpha = 0.3, colour = "#1f4e8c") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +              # Beta(1, 1) prior
  scale_x_continuous(limits = c(0, 1)) + labs(x = expression(rho[u]), y = "Density")
rho_dens
ggsave("paper_figures_SeH/rho_posterior_dens_SeH.pdf", rho_dens, width = 3.5, height = 3.5)


# SPHERE and SPHERE-NP select the same genes in these data
identical(sort(SeH_SPHERE), sort(SeH_SPHERE_NP))
