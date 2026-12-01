# ============================================================================
# SPHERE: Spatially Expressed Gene Detection in Human Breast Cancer
# Figures and tables for the manuscript and the Supplementary Materials (SM)
# ============================================================================


# ---------------------------------------------------
# 0. Load packages and the slim results (made by SPHERE_BrC_prepare.R)
# ---------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(dplyr, tidyr, stringr, ggplot2, patchwork, xtable, clusterProfiler, org.Hs.eg.db)
theme_set(theme_bw())
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
dir.create("paper_figures_BrC", showWarnings = FALSE)

slim   <- readRDS("SPH_Real_results/BrC_slim.rds")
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
BrC_SPHERE    <- genes[slim$sphere$call]
BrC_SPHERE_NP <- genes[slim$sphere_np$call]
sets <- c(list(SPHERE = BrC_SPHERE, `SPHERE-NP` = BrC_SPHERE_NP), lapply(slim$competitors, function(z) bh_call(z$pval)))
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
###       FIGURE 13 - Overlap of the SE genes among methods      ###
####################################################################
upset_BrC <- plot_upset(sets)
upset_BrC
ggsave("paper_figures_BrC/upset_real_BrC.pdf", upset_BrC, width = 9, height = 5)


####################################################################
###     FIGURE 12 - SE genes common to all five methods          ###
####################################################################
common_genes  <- Reduce(intersect, sets[c("SPHERE", "SPARK", "SPARK-X", "HEARTSVG", "nnSVG")])
common_subset <- c("COL12A1", "FN1", "HTRA1", "LUM", "PPA1", "RPL29", "SFRP2", "TNC")   # genes shown in the figure
stopifnot(all(common_subset %in% common_genes))
c1 <- plot_genes(common_subset, ncol = 4)
c1
save_genes(c1, "paper_figures_BrC/BrC_comon_spatial.pdf", ncol = 4)


################################################################################
###  FIGURE 14 - SE genes detected by competing methods but not by SPHERE    ###
################################################################################
not_sphere <- setdiff(unique(unlist(sets[c("SPARK", "SPARK-X", "HEARTSVG", "nnSVG")])), BrC_SPHERE)
competing_subset <- c("ACTG1", "STAT2", "RBM39", "PABPC1", "ARL6IP5")   # genes shown in the figure
stopifnot(all(competing_subset %in% not_sphere))
c3 <- plot_genes(competing_subset, ncol = 5)
c3
save_genes(c3, "paper_figures_BrC/BrC_cope_common.pdf")


#################################################
###  FIGURE 15 - GO enrichment                ###
#################################################
# Background: the 517 tested genes
to_id <- function(g) suppressMessages(bitr(g, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))$ENTREZID
BrC_go <- enrichGO(gene = to_id(BrC_SPHERE), universe = to_id(genes), OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "ENTREZID",
                   pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE, pool = TRUE)

BrC_en_bar <- plot_go_bar(BrC_go, n_cat = 10, font_size = 9)
BrC_en_bar
ggsave("paper_figures_BrC/BrC_en_bar_bg.pdf", BrC_en_bar, width = 8, height = 10)


#################################################
###  SM - Gene-concept network                ###
#################################################
BrC_en_cnet <- plot_go_cnet(BrC_go, n_cat = 20)
BrC_en_cnet
ggsave("paper_figures_BrC/BrC_en_cnet_bg.pdf", BrC_en_cnet, width = 12, height = 12)


#################################################
###  SM - Top SPHERE GO terms across methods  ###
#################################################
go_all <- lapply(sets, function(g) tryCatch(as.data.frame(enrichGO(g, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "ALL",
                                                                   universe = genes, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, minGSSize = 5)), error = function(e) NULL))
top <- go_all$SPHERE %>% dplyr::filter(p.adjust < 0.05) %>% arrange(p.adjust) %>% head(10) %>%
  mutate(term = str_wrap(paste0(Description, " (", ONTOLOGY, ")"), 45))
gd <- bind_rows(lapply(names(sets), function(m) {
  d <- go_all[[m]]; i <- if (is.null(d) || !nrow(d)) rep(NA, nrow(top)) else match(top$ID, d$ID)
  data.frame(method = m, term = top$term, found = !is.na(i) & (if (all(is.na(i))) FALSE else d$p.adjust[i] < 0.05) %in% TRUE,
             count = if (all(is.na(i))) NA else d$Count[i], padj = if (all(is.na(i))) NA else d$p.adjust[i])
})) %>% mutate(method = factor(method, levels = names(sets)), term = factor(term, levels = rev(top$term)))
BrC_GO <- ggplot(gd, aes(method, term)) +
  geom_point(data = dplyr::filter(gd, !found), shape = 1, size = 2, colour = "grey70") +
  geom_point(data = dplyr::filter(gd, found), aes(size = count, colour = -log10(padj))) +
  scale_colour_gradient(low = "#9ecae1", high = "#08306b", name = expression(-log[10]~adj.~p)) +
  scale_size_area(max_size = 7, name = "Genes") + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid.minor = element_blank())
BrC_GO
ggsave("paper_figures_BrC/BrC_GO.pdf", BrC_GO, width = 8, height = 6)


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
ggsave("paper_figures_BrC/rho_posterior_dens_BrC.pdf", rho_dens, width = 3.5, height = 3.5)


##############################################################################
###  SM - Table C.1: genes called by only one of SPHERE and SPHERE-NP     ###
##############################################################################
W <- as.matrix(slim$data$W); dimnames(W) <- list(genes, genes)
disc <- c(setdiff(BrC_SPHERE, BrC_SPHERE_NP), setdiff(BrC_SPHERE_NP, BrC_SPHERE))
tab_disc <- data.frame(
  Gene = paste0("\\textit{", disc, "}"),
  `Detected by` = ifelse(disc %in% BrC_SPHERE, "SPHERE only", "SPHERE-NP only"),
  `$P(\\mathrm{SE})$ SPHERE`    = sprintf("%.3f", setNames(slim$sphere$prob_SE, genes)[disc]),
  `$P(\\mathrm{SE})$ SPHERE-NP` = sprintf("%.3f", setNames(slim$sphere_np$prob_SE, genes)[disc]),
  `Pathway neighbors` = rowSums(W[disc, , drop = FALSE] > 0),
  `SE neighbors`      = rowSums(W[disc, BrC_SPHERE_NP, drop = FALSE] > 0), check.names = FALSE)
print(xtable(tab_disc), include.rownames = FALSE, booktabs = TRUE, sanitize.text.function = identity,
      sanitize.colnames.function = identity, floating = FALSE)