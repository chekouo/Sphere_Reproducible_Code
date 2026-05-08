#rm(list=ls())

##----------------------------
## Load Libraries
##----------------------------

#R packages
if (!require("pacman")) install.packages("pacman")
library("pacman")

# loads or install any package name not installed yet
pacman::p_load(
  dplyr, gridExtra, kableExtra, purrr, reshape, reshape2, knitr, readr, parallel,tidyverse,
  pROC, RColorBrewer, SPARK, HEARTSVG, cmdstanr, posterior, bayesplot, SPHERE)
options(scipen = 999)
theme_set(theme_bw())


 
results_dir <- file.path( "..","Paper_Sim_Results_and_Figures")
all_rds <- list.files(results_dir, pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)


metrics <- map_dfr(all_rds, \(f) {
  res   <- readRDS(f)
  fname <- basename(f)
  
  method <- case_when(
    grepl("_HEARTSVG\\.rds$", fname) ~ "HEARTSVG",
    grepl("_SPARKX\\.rds$", fname)   ~ "SPARKX",
    grepl("_SPARK\\.rds$", fname)    ~ "SPARK",
    TRUE                             ~ "SPHERE"
  )
  
  if (method == "SPHERE") {
    z_est  <- ifelse(res$z_summary$mean >= 1.5, 2, 1)
    z_true <- res$z_true
    TP <- sum(z_est == 2 & z_true == 2)
    FP <- sum(z_est == 2 & z_true == 1)
    FN <- sum(z_est == 1 & z_true == 2)
    TN <- sum(z_est == 1 & z_true == 1)
  } else {
    TP <- res$TP
    FP <- res$FP
    FN <- res$FN
    TN <- res$TN
  }
  
  tibble(
    n       = res$sim_par$n,
    p       = res$sim_par$p,
    G       = res$G,
    rho     = res$rho,
    pattern = res$sim_par$pattern,
    prop    = paste0(res$sim_par$prop[1] * 100, "/", res$sim_par$prop[2] * 100),
    seed    = as.integer(sub(".*_seed(\\d+)_.*", "\\1", fname)),  
    rep     = as.integer(sub(".*_rep(\\d+)_.*",  "\\1", fname)), 
    method  = method,
    TP      = TP,
    FP      = FP,
    TN      = TN,
    FN      = FN
  )
}) |>
  mutate(
    accuracy  = (TP + TN) / (TP + FN + FP + TN),
    precision = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
    recall    = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
    f1_score  = ifelse(!is.na(precision) & !is.na(recall) & (precision + recall) > 0,
                       2 * precision * recall / (precision + recall), NA),
    TPR = recall,
    FNR = ifelse((TP + FN) > 0, FN / (TP + FN), NA),
    FPR = ifelse((FP + TN) > 0, FP / (FP + TN), NA),
    TNR = ifelse((TN + FP) > 0, TN / (TN + FP), NA),
    FDR = ifelse((TP + FP) > 0, FP / (TP + FP), NA)
  )




avg_metrics <- metrics |>
  group_by(n, p, pattern, method) |>
  summarise(
    reps      = n(),
    accuracy  = mean(accuracy, na.rm = TRUE),
    precision = mean(precision, na.rm = TRUE),
    recall    = mean(recall, na.rm = TRUE),
    f1_score  = mean(f1_score, na.rm = TRUE),
    TPR       = mean(TPR, na.rm = TRUE),
    FNR       = mean(FNR, na.rm = TRUE),
    FPR       = mean(FPR, na.rm = TRUE),
    TNR       = mean(TNR, na.rm = TRUE),
    FDR       = mean(FDR, na.rm = TRUE),
    .groups   = "drop"
  )

avg_metrics



# ---------------------------------------------------
# ALL methods
# ---------------------------------------------------


# all_metrics <- bind_rows(metrics, spark_metrics, sparkx_metrics, heartsvg_metrics)
all_metrics <- metrics  # replace with bind_rows when you have all methods

# ---------------------------------------------------
# Compute means and standard errors
# ---------------------------------------------------
avg_metrics_er <- all_metrics |>
  group_by(n, p, pattern, method) |>
  summarise(
    across(c(TP, FP, FN, TN, precision, recall, FPR, f1_score),
           list(mean = ~mean(.x, na.rm = TRUE),
                se   = ~sd(.x, na.rm = TRUE) / sqrt(sum(!is.na(.x)))),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  ) |>
  rename_with(~sub("_mean$", "", .x), ends_with("_mean")) |>
  mutate(across(ends_with("_se"), ~replace_na(.x, 0))) |>
  mutate(
    scenario = paste(n, p, sep = ","),
    scenario = factor(scenario,
                      levels = c("100,50", "100,100", "150,50",
                                 "150,250", "250,50", "250,300"))
  )

# ---------------------------------------------------
# Filter by pattern and pivot for plotting
# ---------------------------------------------------
plot_pattern <- function(dat, pat, title_pat) {
  
  plot_df <- dat |>
    filter(pattern == pat) |>
    mutate(
      method = factor(method, levels = c("SPHERE", "HEARTSVG", "SPARK", "SPARKX")),
      TPR    = recall,
      TPR_se = recall_se,
      F1     = f1_score,
      F1_se  = f1_score_se
    ) |>
    pivot_longer(
      cols = c(FPR, TPR, F1),
      names_to = "metric", values_to = "value"
    ) |>
    pivot_longer(
      cols = c(FPR_se, TPR_se, F1_se),
      names_to = "metric_se", values_to = "se"
    ) |>
    filter(
      (metric == "FPR" & metric_se == "FPR_se") |
        (metric == "TPR" & metric_se == "TPR_se") |
        (metric == "F1"  & metric_se == "F1_se")
    ) |>
    mutate(metric = factor(metric, levels = c("FPR", "TPR", "F1")))
  
  coll <- c( "SPHERE" = "#00274c", "HEARTSVG" = "#ffcb05", "SPARK" = "forestgreen", "SPARKX" = "#4896D4" )
  
  ggplot(plot_df, aes(x = scenario, y = value, fill = method)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
    geom_errorbar(
      aes(ymin = value - se, ymax = value + se),
      position = position_dodge(width = 0.8),
      width = 0.25
    ) +
    facet_wrap(~ metric, nrow = 3, 
               labeller = as_labeller(c(FPR = "FPR", TPR = "TPR", F1 = "F1 Score"))) +
    geom_text(
      aes(label = sprintf("%.3f", value)),
      position = position_dodge(width = 0.8),
      vjust = -0.9, hjust = 0.25, size = 3, fontface = "bold"
    ) +
    labs(
      x = "No. of spots (n) and genes (p)",
      y = "Rate",
      fill = "Detection\nMethod",
      title = ""
    ) +
    scale_x_discrete(labels = c(
      "100,50"  = "n = 100, p = 50",  "100,100" = "n = 100, p = 100",
      "150,50"  = "n = 150, p = 50",  "150,250" = "n = 150, p = 250",
      "250,50"  = "n = 250, p = 50",  "250,300" = "n = 250, p = 300"
    )) +
    scale_fill_manual(name = "Detection Method", values = coll) +
    theme_bw() +
    theme(
      strip.text.x  = element_text(face = "bold", size = 14),
      strip.text.y  = element_text(face = "bold", size = 14),
      axis.title.x  = element_text(face = "bold", size = 12),
      axis.title.y  = element_text(face = "bold", size = 12),
      plot.title     = element_text(face = "bold", size = 14, hjust = 0.5)
    )
}

# ---------------------------------------------------
# 4. Generate plots for each pattern
# ---------------------------------------------------
p_model    <- plot_pattern(avg_metrics_er, "model",    "Model")
p_hotspot  <- plot_pattern(avg_metrics_er, "hotspot",  "Hotspot")
p_gradient <- plot_pattern(avg_metrics_er, "gradient", "Gradient")


##########################################
###  FIGURE 3  - Scenario 1 (Model)    ###
##########################################
p_model
#ggsave("figures/mode_err_all3.pdf", p_model, width = 18, height = 14, units = "in", dpi = 300)


##########################################
###  FIGURE 4 - Scenario 2 (Hotspot)   ###
##########################################

p_hotspot
#ggsave("figures/hots_err_all3.pdf", p_hotspot, width = 18, height = 14, units = "in", dpi = 300)


##########################################
###  FIGURE 5 - Scenario 2 (Gradient)  ###
##########################################

p_gradient
#ggsave("figures/grad_err_all3.pdf", p_gradient, width = 18, height = 14, units = "in", dpi = 300)