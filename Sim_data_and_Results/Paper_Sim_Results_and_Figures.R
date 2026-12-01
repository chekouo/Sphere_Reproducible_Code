# ==============================================================
# SPHERE: simulation tables and figures for the manuscript and the Supplementary Materials (SM)
# ==============================================================
# Reads the replicate files of both designs, recomputes every metric from the gene tables,
# and writes the figures (fig_dir) and LaTeX tables (tab_dir) used in the paper.


library(dplyr); library(tidyr); library(ggplot2); library(future); library(future.apply); library(xtable)

# ---------------- 0. Settings ----------------
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
slim_dirs   <- c(model = "slim_reps_mod", pattern = "slim_reps_patt")
fig_dir <- "figures"; tab_dir <- "tables"
dir.create(fig_dir, showWarnings = FALSE); dir.create(tab_dir, showWarnings = FALSE)
pairs     <- c("n = 100, p = 250", "n = 100, p = 500", "n = 250, p = 250", "n = 250, p = 500")
net_pair  <- "n = 100, p = 250"                       # pair with the rewired and permuted networks
scen_ids  <- c("S1", "S2", "S3", "S4", "S5")
scen_new  <- c(E1 = "S1", E3 = "S2", C3 = "S3", E2 = "S4", E4 = "S5")   # file codes -> paper names
model_new <- c(M1 = "SPHERE", M3 = "SPHERE-NP")
methods   <- c("SPHERE", "SPHERE-NP", "SPARK", "SPARK-X", "HEARTSVG", "nnSVG")
n_workers <- min(8, parallelly::availableCores(omit = 1))

scen_code <- function(design, run_tag, rho, su) {
  if (identical(design, "car")) return(if (isTRUE(rho == 0.9 & su == 3)) "S3" else "other")
  m <- regmatches(run_tag, regexec("exclupath([0-9]+)-nse([0-9]+)-se([0-9.]+)-ns([0-9.]+)", run_tag))[[1]]
  if (!length(m)) return("other")
  v <- as.numeric(m[-1]); share <- round(v[1] / v[2], 1); per <- v[3] * v[1] / v[2]
  if (v[4] != if (share == 1) 4 else 2) return("other")
  code <- if (per == 1) c("0.2" = "E1", "0.5" = "E2", "1" = "E3")[format(share)] else if (per == 2) c("0.2" = "E4")[format(share)] else NA
  if (is.na(code) || !code %in% names(scen_new)) "other" else unname(scen_new[code])
}

# ---------------- 1. Read one replicate ----------------
read_rep <- function(f) {
  x <- readRDS(f); g <- x$tables$gene_results
  for (m in names(x$competitors$standardized)) {          # competitor scores and native adjusted p-values
    s <- x$competitors$standardized[[m]]; if (s$method_type[1] == "SPHERE") next
    cn <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", m)); s <- s[match(g$gene, s$gene), ]
    g[[paste0("score_", cn)]] <- s$score; g[[paste0("padj_", cn)]] <- s$padj_native; g[[paste0("missing_", cn)]] <- s$missing
  }
  gp <- if (is.null(x$generator)) x$settings$generator else x$generator
  car <- g$se_design[1] == "car"
  fam <- if (identical(gp$signal_model, "pattern")) "pattern" else "model"
  g <- cbind(g[, seq_len(which(names(g) == "gene") - 1), drop = FALSE],
             family = fam, pattern = if (fam == "pattern") paste(gp$pattern_types, collapse = "+") else "GP",
             pair = sprintf("n = %d, p = %d", as.integer(g$n[1]), as.integer(g$p[1])),
             scen_id = scen_code(g$se_design[1], x$run_tag, if (car) gp$rho_u else NA, if (car) gp$sigma_u else NA),
             g[, which(names(g) == "gene"):ncol(g), drop = FALSE])
  list(info = data.frame(run_tag = x$run_tag, file = basename(f), family = fam, pattern = g$pattern[1], pair = g$pair[1],
                         scen_id = g$scen_id[1], network = g$network_type[1]),
       genes = g, methods = x$tables$method_comparison, sphere = x$tables$sphere_performance)
}

# ---------------- 2. Read all replicates (both designs) ----------------
files <- normalizePath(unlist(lapply(slim_dirs, list.files, pattern = "^SPHERE.*\\.rds$", recursive = TRUE, full.names = TRUE)), winslash = "/")
plan(multisession, workers = n_workers)
reps <- future_lapply(files, function(f) tryCatch(read_rep(f), error = function(e) NULL), future.seed = TRUE, future.packages = "dplyr")
plan(sequential)
reps <- Filter(Negate(is.null), reps)
reps <- reps[!duplicated(vapply(reps, function(r) r$info$run_tag, ""))]
info <- bind_rows(lapply(reps, `[[`, "info"))
keep <- info$pair %in% pairs & info$scen_id %in% scen_ids
reps <- reps[keep]; info <- info[keep, ]
print(with(info, table(pattern, pair, scen_id, network)))

# ---------------- 3. Metrics ----------------
auc <- function(s, t) { n1 <- sum(t); n0 <- sum(1 - t); r <- rank(s); (sum(r[t == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ap  <- function(s, t) { o <- order(s, decreasing = TRUE); t <- t[o]; sum((cumsum(t) / seq_along(t))[t == 1]) / sum(t) }
bfdr <- function(p, a) { o <- order(p, decreasing = TRUE); k <- sum(cumsum(1 - p[o]) / seq_along(o) <= a)
z <- integer(length(p)); if (k) z[o[seq_len(k)]] <- 1L; z }
rates <- function(call, t) {
  TP <- as.numeric(sum(call & t)); FP <- as.numeric(sum(call & !t)); TN <- as.numeric(sum(!call & !t)); FN <- as.numeric(sum(!call & t))
  den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  c(TPR = TP / (TP + FN), FDR = if (TP + FP > 0) FP / (TP + FP) else 0, F1 = 2 * TP / (2 * TP + FP + FN),
    MCC = if (den > 0) (TP * TN - FP * FN) / den else 0)
}
roc_pr <- function(s, t) { o <- order(s, decreasing = TRUE); s <- s[o]; t <- t[o]; last <- c(diff(s) != 0, TRUE)
tp <- cumsum(t)[last]; fp <- cumsum(1 - t)[last]
data.frame(FPR = c(0, fp / sum(1 - t)), TPR = c(0, tp / sum(t)), Precision = c(1, tp / (tp + fp))) }

gene_methods <- function(g) {
  out <- list(); comp <- c(SPARK = "SPARK", SPARK_X = "SPARK-X", HEARTSVG = "HEARTSVG", nnSVG = "nnSVG")
  for (m in names(model_new)) if (paste0("prob_SE_", m) %in% names(g)) {
    p <- g[[paste0("prob_SE_", m)]]; out[[model_new[[m]]]] <- list(score = p, common = bfdr(p, 0.05), native = as.integer(p >= 0.5)) }
  for (cn in names(comp)) if (paste0("pval_", cn) %in% names(g)) {
    pv <- g[[paste0("pval_", cn)]]; miss <- if (paste0("missing_", cn) %in% names(g)) g[[paste0("missing_", cn)]] else is.na(pv)
    pa <- g[[paste0("padj_", cn)]]
    out[[comp[[cn]]]] <- list(score = if (paste0("score_", cn) %in% names(g)) g[[paste0("score_", cn)]] else -rank(ifelse(is.na(pv), Inf, pv)),
                              common = as.integer(p.adjust(ifelse(is.na(pv), 1, pv), "BH") <= 0.05 & !miss),
                              native = if (is.null(pa)) NULL else as.integer(!is.na(pa) & pa <= 0.05 & !miss))
  }
  out
}
lab_cols <- c("family", "pattern", "pair", "scen_id", "network_type", "network_prop", "base_seed", "rep_id", "n", "p")
one_rep <- function(r) {
  g <- r$genes; t <- as.integer(g$truth); ms <- gene_methods(g); lab <- g[1, intersect(lab_cols, names(g))]
  met <- bind_rows(lapply(names(ms), function(m) bind_rows(lapply(c("common", "native"), function(rl)
    if (is.null(ms[[m]][[rl]])) NULL else data.frame(method = m, rule = rl, AUC = auc(ms[[m]]$score, t), AP = ap(ms[[m]]$score, t),
                                                     t(rates(ms[[m]][[rl]], t)), n_SE = sum(t))))))
  rt <- if (!is.null(r$methods)) distinct(r$methods, method, runtime_sec) else data.frame(method = character(), runtime_sec = numeric())
  for (k in names(model_new)) rt$method[rt$method == paste0("SPHERE (", k, ")")] <- model_new[[k]]
  sp <- r$sphere %>% transmute(method = model_new[model], rho_u = rho_u_mean, div = n_divergent, treedepth = n_max_treedepth, sphere_sec = runtime_sec)
  met <- met %>% left_join(rt, by = "method") %>% left_join(sp, by = "method") %>%
    mutate(runtime_sec = coalesce(runtime_sec, sphere_sec)) %>% dplyr::select(-sphere_sec)
  cur <- bind_rows(lapply(names(ms), function(m) data.frame(method = m, roc_pr(ms[[m]]$score, t))))
  list(met = cbind(lab[rep(1, nrow(met)), ], met, row.names = NULL), cur = cbind(lab[rep(1, nrow(cur)), ], cur, row.names = NULL))
}
out  <- lapply(reps, one_rep)
net_lab <- function(type, prop) ifelse(type == "rewired", paste("rewired", prop), type)
met  <- bind_rows(lapply(out, `[[`, "met")) %>% mutate(network = net_lab(network_type, network_prop))
curv <- bind_rows(lapply(out, `[[`, "cur")) %>% mutate(network = net_lab(network_type, network_prop))
common <- dplyr::filter(met, rule == "common")


# ---------------- 4. Summary tables ----------------
ms_ <- function(x, d = 3) { x <- x[!is.na(x)]; if (length(x) < 2) sprintf(paste0("%.", d, "f"), mean(x)) else
  sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(x), sd(x) / sqrt(length(x))) }
ord_s <- function(x) factor(x, levels = scen_ids); ord_p <- function(x) factor(x, levels = pairs)

# Network table: SPHERE with true / rewired / permuted network and SPHERE-NP, at net_pair
network_tab <- common %>%
  dplyr::filter(pair == net_pair, (method == "SPHERE") | (method == "SPHERE-NP" & network_type == "true")) %>%
  mutate(Model = case_when(method == "SPHERE-NP" ~ "NP", network_type == "true" ~ "True",
                           network_type == "rewired" ~ "Rewired", TRUE ~ "Permuted"),
         Model = factor(Model, levels = c("True", "NP", "Rewired", "Permuted"))) %>%
  group_by(family, pattern, scen_id, Model) %>%
  summarise(AUC = ms_(AUC), AP = ms_(AP), TPR = ms_(TPR), FDR = ms_(FDR), F1 = ms_(F1), rho = ms_(rho_u), .groups = "drop") %>%
  mutate(rho = ifelse(Model == "NP", "-", rho)) %>% arrange(family, pattern, ord_s(scen_id), Model)

# Pathway gain: SPHERE - SPHERE-NP on the same data (true network)
key <- c("family", "pattern", "pair", "scen_id", "base_seed", "rep_id")
tn  <- dplyr::filter(common, network_type == "true")
pg  <- inner_join(dplyr::filter(tn, method == "SPHERE"), dplyr::filter(tn, method == "SPHERE-NP") %>% dplyr::select(all_of(key), AUC, AP, TPR, FDR),
                  by = key, suffix = c("", "_NP"))
gain_tab <- pg %>% group_by(family, pattern, pair, scen_id) %>%
  summarise(dAUC = ms_(AUC - AUC_NP), dAP = ms_(AP - AP_NP), dTPR = ms_(TPR - TPR_NP), dFDR = ms_(FDR - FDR_NP),
            better = sprintf("%.3f", mean(AUC > AUC_NP)), .groups = "drop") %>% arrange(family, pattern, ord_p(pair), ord_s(scen_id))

# Runtime: median seconds over replicates and scenarios (true network); minutes in brackets for SPHERE models
runtime_tab <- common %>% dplyr::filter(network_type == "true") %>% group_by(family, pattern, pair, method) %>%
  summarise(s = median(runtime_sec, na.rm = TRUE), .groups = "drop") %>%
  mutate(s = ifelse(is.na(s), "", ifelse(method %in% model_new, sprintf("%.1f (%.1f)", s, s / 60), sprintf("%.1f", s))),
         method = factor(method, levels = methods)) %>%
  arrange(method) %>% pivot_wider(names_from = method, values_from = s, values_fill = "") %>% arrange(family, pattern, ord_p(pair))

# Sampler: divergences and max treedepth per replicate, net_pair
sampler_tab <- met %>% dplyr::filter(rule == "common", pair == net_pair, method %in% model_new, method == "SPHERE" | network_type == "true") %>%
  group_by(family, pattern, scen_id, network, method) %>%
  summarise(pct_div = sprintf("%.0f", 100 * mean(div > 0)), div = ms_(div, 1), treedepth = ms_(treedepth, 1),
            time = ms_(runtime_sec / 60, 1), .groups = "drop") %>% arrange(family, pattern, ord_s(scen_id))

# ---------------- 5. Convergence (from the posterior summaries) ----------------
conv_groups <- c("prob_SE", "mu0", "sigma_beta", "Beta", "sig_eta_gs", "sigma_sd", "u")
conv_one <- function(f) { x <- readRDS(f); sm <- as.data.frame(x$sphere$M1$summary); grp <- sub("\\[.*$", "", sm$variable)
sm <- sm[grp %in% conv_groups, ]; grp <- grp[grp %in% conv_groups]
bind_rows(lapply(split(sm, grp), function(z) data.frame(run_tag = x$run_tag, group = sub("\\[.*$", "", z$variable[1]),
                                                        max_rhat = max(z$rhat, na.rm = TRUE), pct = 100 * mean(z$rhat <= 1.01, na.rm = TRUE), ess = median(z$ess_bulk, na.rm = TRUE)))) }
sel  <- info$network == "true" & info$pair == net_pair
conv <- bind_rows(lapply(files[match(info$file[sel], basename(files))], conv_one)) %>% left_join(info, by = "run_tag")
conv_tab <- conv %>% group_by(family, pattern, scen_id, group) %>%
  summarise(pct = sprintf("%.1f", mean(pct)), med_max = sprintf("%.3f", median(max_rhat)), ess = sprintf("%.0f", median(ess)), .groups = "drop") %>%
  arrange(family, pattern, ord_s(scen_id), factor(group, levels = conv_groups))

# ---------------- 6. LaTeX tables ----------------
par_tex <- c(mu0 = "$\\mu_0$", sigma_beta = "$\\sigma_\\beta$",
             Beta = "$\\beta_j$", sigma_sd = "$\\sigma_{\\epsilon_j}$", sig_eta_gs = "$\\sigma_{\\eta_j}$", u = "$u_j$",
             prob_SE = "$P(Z_j = 1 \\mid \\mathbf{y})$")
blank_rep <- function(x) ifelse(duplicated(x) & c(FALSE, x[-1] == x[-length(x)]), "", as.character(x))
bold_best <- function(d, cols, grp) { for (v in cols) { x <- suppressWarnings(as.numeric(sub(" .*", "", d[[v]])))
best <- ave(x, grp, FUN = function(z) max(z, na.rm = TRUE)); d[[v]] <- ifelse(!is.na(x) & x == best, paste0("\\textbf{", d[[v]], "}"), d[[v]]) }; d }
write_tab <- function(d, file, header) {
  names(d) <- header
  tex <- capture.output(print(xtable(d), include.rownames = FALSE, booktabs = TRUE, floating = FALSE,
                              sanitize.text.function = identity, sanitize.colnames.function = identity, comment = FALSE))
  writeLines(tex, file.path(tab_dir, file)); invisible(tex)
}
for (fm in c("model", "pattern")) {
  d <- dplyr::filter(network_tab, family == fm)
  d <- bold_best(d, c("AUC", "AP", "TPR", "F1"), interaction(d$pattern, d$scen_id))
  write_tab(d %>% mutate(scen_id = sub(".* ", "", blank_rep(paste(pattern, scen_id))), pattern = blank_rep(pattern)) %>% dplyr::select(if (fm == "pattern") "pattern", scen_id, Model, AUC, AP, TPR, FDR, F1, rho),
            paste0("network_", fm, ".tex"), c(if (fm == "pattern") "Pattern", "Scenario", "Model", "AUC", "AP", "TPR", "FDR", "F1", "$\\hat\\rho_u$"))
  d <- dplyr::filter(gain_tab, family == fm)
  write_tab(d %>% mutate(lead = if (fm == "pattern") blank_rep(pattern) else blank_rep(sub("n = ([0-9]+), p = ([0-9]+)", "(\\1, \\2)", pair))) %>%
              dplyr::select(lead, scen_id, dAUC, dAP, dTPR, dFDR, better),
            paste0("gain_", fm, ".tex"), c(if (fm == "pattern") "Pattern" else "$(n, p)$", "Scenario", "$\\Delta$AUC", "$\\Delta$AP",
                                           "$\\Delta$TPR", "$\\Delta$FDR", "SPHERE better (AUC)"))
  d <- dplyr::filter(runtime_tab, family == fm) %>% dplyr::select(-family) %>% mutate(pair = sub("n = ([0-9]+), p = ([0-9]+)", "(\\1, \\2)", pair))
  if (fm == "model") d <- dplyr::select(d, -pattern)
  write_tab(d,
            paste0("runtime_", fm, ".tex"), c(if (fm == "pattern") "Pattern", "$(n, p)$", intersect(methods, names(runtime_tab))))
  for (pt in unique(dplyr::filter(conv_tab, family == fm)$pattern)) {
    d <- dplyr::filter(conv_tab, family == fm, pattern == pt)
    write_tab(d %>% mutate(scen_id = blank_rep(scen_id), group = par_tex[group]) %>% dplyr::select(scen_id, group, pct, med_max, ess),
              paste0("convergence_", fm, if (pt != "GP") paste0("_", pt), ".tex"),
              c("Scenario", "Parameter", "\\% $\\hat R \\le 1.01$", "Median max $\\hat R$", "ESS"))
    d <- dplyr::filter(sampler_tab, family == fm, pattern == pt, if (fm == "model") scen_id == "S1" else TRUE)
    write_tab(d %>% mutate(scen_id = blank_rep(scen_id)) %>% dplyr::select(if (fm == "pattern") "scen_id", network, method, div, pct_div, treedepth, time),
              paste0("sampler_", fm, if (pt != "GP") paste0("_", pt), ".tex"),
              c(if (fm == "pattern") "Scenario", "Network", "Model", "Div.", "\\% reps with div.", "Max treedepth", "Time (min)"))
  }
}

# ---------------- 7. Figures ----------------
cols <- c("SPHERE" = "#00277c", "SPHERE-NP" = "tan4", "SPARK" = "#008300", "SPARK-X" = "cyan3", "HEARTSVG" = "#ffcb05", "nnSVG" = "deeppink")
ltys <- c("SPHERE" = "solid", "SPHERE-NP" = "dashed", "SPARK" = "solid", "SPARK-X" = "dotdash", "HEARTSVG" = "longdash", "nnSVG" = "twodash")
theme_sph <- theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold", size = 13), axis.text.x = element_text(face = "bold", size = 12),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 14),
        legend.key.size = unit(1.4, "lines"), legend.key.width = unit(2.2, "lines"), panel.spacing = unit(1.2, "lines"))
save_fig <- function(p, name, w, h) { ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h); invisible(p) }
tag <- function(pr, pt) paste0(gsub("n = ([0-9]+), p = ([0-9]+)", "N\\1_P\\2", pr), if (pt == "GP") "" else paste0("_", pt))
sq <- function(nc, nr, strip = FALSE) c(2.6 * nc + 0.8 + if (strip) 0.6 else 0, 2.6 * nr + 1.7)   # square panels

# Average ROC / PR curves over replicates on a common grid
avg_curve <- function(cv, x, y, roc) {
  grid <- seq(0, 1, length.out = 501)
  cv %>% dplyr::filter(is.finite(.data[[x]]), is.finite(.data[[y]])) %>%
    group_by(pattern, pair, scen_id, network, method, rep_id) %>%
    group_modify(function(d, k) { d <- d %>% group_by(xx = .data[[x]]) %>% summarise(v = max(.data[[y]]), .groups = "drop")
    if (nrow(d) < 2) return(data.frame(x = grid, y = NA))
    data.frame(x = grid, y = pmin(1, pmax(0, approx(d$xx, if (roc) cummax(d$v) else d$v, xout = grid, rule = 2)$y))) }) %>%
    group_by(pattern, pair, scen_id, network, method, x) %>% summarise(y = mean(y, na.rm = TRUE), .groups = "drop") %>%
    mutate(method = factor(method, levels = methods), scen_id = ord_s(scen_id), pair = ord_p(pair))
}
roc <- avg_curve(dplyr::filter(curv, network == "true" | method == "SPHERE"), "FPR", "TPR", TRUE)
prc <- avg_curve(dplyr::filter(curv, network == "true", !is.na(Precision)), "TPR", "Precision", FALSE)
base <- common %>% dplyr::filter(network == "true") %>% group_by(pattern, pair, scen_id) %>% summarise(b = mean(n_SE / p), .groups = "drop") %>%
  mutate(scen_id = ord_s(scen_id), pair = ord_p(pair))
curve_plot <- function(d, b, xl, yl, grid_rows) {
  ggplot(d, aes(x, y, colour = method, linetype = method)) +
    (if (is.null(b)) geom_abline(colour = "grey70", linetype = "dashed", linewidth = 0.3)
     else geom_hline(data = b, aes(yintercept = b), colour = "grey70", linetype = "dashed", linewidth = 0.3)) +
    geom_line(linewidth = 0.7) + (if (grid_rows) facet_grid(pair ~ scen_id) else facet_wrap(~ scen_id, nrow = 1)) +
    scale_colour_manual(values = cols) + scale_linetype_manual(values = ltys) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) + scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    coord_equal(xlim = c(0, 1.02), ylim = c(0, 1.02), expand = FALSE) + theme_sph +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2))) + labs(x = xl, y = yl)
}
for (pt in unique(info$pattern)) {
  r1 <- dplyr::filter(roc, network == "true", pattern == pt); p1 <- dplyr::filter(prc, pattern == pt); b1 <- dplyr::filter(base, pattern == pt)
  nsc <- n_distinct(r1$scen_id)
  w <- sq(nsc, 1)
  save_fig(curve_plot(dplyr::filter(r1, pair == net_pair), NULL, "False positive rate", "True positive rate", FALSE), paste0("roc_", tag(net_pair, pt)), w[1], w[2])
  save_fig(curve_plot(dplyr::filter(p1, pair == net_pair), dplyr::filter(b1, pair == net_pair), "Recall", "Precision", FALSE), paste0("pr_", tag(net_pair, pt)), w[1], w[2])
  ra <- droplevels(dplyr::filter(r1, pair != net_pair)); pa <- droplevels(dplyr::filter(p1, pair != net_pair))
  w <- sq(nlevels(ra$scen_id), nlevels(ra$pair), TRUE)
  save_fig(curve_plot(ra, NULL, "False positive rate", "True positive rate", TRUE), paste0("roc_all_pairs", if (pt == "GP") "" else paste0("_", pt)), w[1], w[2])
  save_fig(curve_plot(pa, droplevels(dplyr::filter(b1, pair != net_pair)), "Recall", "Precision", TRUE),
           paste0("pr_all_pairs", if (pt == "GP") "" else paste0("_", pt)), w[1], w[2])
  # Boxplots: one figure per pair
  for (pr in intersect(pairs, unique(common$pair[common$pattern == pt]))) {
    l <- common %>% dplyr::filter(network == "true", pattern == pt, pair == pr) %>%
      pivot_longer(c(AUC, FDR, AP, TPR, MCC, F1), names_to = "metric") %>%
      mutate(metric = factor(metric, levels = c("AUC", "FDR", "AP", "TPR", "MCC", "F1")), scen_id = ord_s(scen_id),
             method = factor(method, levels = methods))
    nl <- n_distinct(l$scen_id)
    p <- ggplot(l, aes(scen_id, value, fill = method)) +
      geom_hline(data = data.frame(metric = factor("FDR", levels = levels(l$metric)), y = 0.05), aes(yintercept = y),
                 linetype = "dashed", colour = "grey40", linewidth = 0.4) +
      geom_boxplot(position = position_dodge2(preserve = "single", padding = 0.2), width = 0.8, outlier.size = 0.5, linewidth = 0.3, colour = "grey20") +
      (if (nl > 1) geom_vline(xintercept = seq(1.5, nl - 0.5), colour = "grey10", linewidth = 0.4)) +
      facet_wrap(~ metric, ncol = 2, scales = "free_y") + scale_fill_manual(values = cols) + theme_sph +
      theme(axis.text.x = element_text(face = "bold", size = 14)) + guides(fill = guide_legend(nrow = 1)) + labs(x = NULL, y = NULL)
    save_fig(p, paste0("box_", tag(pr, pt)), 15, 10)
  }
}

# Pathway gain (model-based): SPHERE - SPHERE-NP, mean and 95% interval over replicates
gain <- pg %>% dplyr::filter(family == "model") %>%
  transmute(pair = ord_p(pair), scen_id = ord_s(scen_id), `Delta*AUC` = AUC - AUC_NP, `Delta*AP` = AP - AP_NP, `Delta*TPR` = TPR - TPR_NP) %>%
  pivot_longer(starts_with("Delta"), names_to = "metric", values_to = "d") %>%
  group_by(pair, scen_id, metric) %>% summarise(m = mean(d), se = sd(d) / sqrt(n()), .groups = "drop") %>%
  mutate(metric = factor(metric, levels = c("Delta*AUC", "Delta*AP", "Delta*TPR")))
save_fig(ggplot(gain, aes(scen_id, m, colour = pair, shape = pair)) +
           geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
           geom_pointrange(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), position = position_dodge(width = 0.6), size = 0.8, linewidth = 0.8) +
           facet_wrap(~ metric, nrow = 1, scales = "free_y", labeller = label_parsed) +
           scale_y_continuous(labels = function(x) sprintf("%.2f", x)) +
           scale_colour_manual(values = setNames(c("#00277c", "tan4", "#008300", "cyan3"), pairs)) +
           scale_shape_manual(values = setNames(c(16, 17, 15, 18), pairs)) + theme_sph +
           labs(x = NULL, y = "SPHERE - SPHERE-NP\n(mean and 95% interval)"), "pathway_gain", 12, 4)

# ROC of SPHERE with the true, rewired and permuted networks, with SPHERE-NP (model-based, net_pair)
ref <- roc %>% dplyr::filter(pattern == "GP", pair == net_pair, method == "SPHERE" | network == "true" & method == "SPHERE-NP") %>%
  mutate(curve = factor(ifelse(method == "SPHERE-NP", "NP", c(true = "True", permuted = "Permuted")[network] %>% coalesce("Rewired")),
                        levels = c("True", "Rewired", "Permuted", "NP")))
save_fig(ggplot(ref, aes(x, y, colour = curve, linetype = curve)) +
           geom_abline(colour = "grey70", linetype = "dashed", linewidth = 0.3) + geom_line(linewidth = 0.7) +
           facet_wrap(~ scen_id, nrow = 1) + scale_colour_manual(values = c(True = "#00277c", Rewired = "tan4", Permuted = "#008300", NP = "cyan3")) +
           coord_equal(xlim = c(0, 1.02), ylim = c(0, 1.02), expand = FALSE) + theme_sph +
           labs(x = "False positive rate", y = "True positive rate"), "roc_network", 14, 4.5)

