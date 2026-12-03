# ================================================================
# Binary diagnostic meta-analysis with 95% prediction intervals
#
# Primary models
#   1. Multilevel binomial GLMMs for sensitivity and specificity
#   2. Bivariate multilevel random-effects model on the logit scale
#
# Outputs
#   - Figure 4 replacement: GLMM sensitivity/specificity forest plots
#   - Supplementary Figure 4 replacement: bivariate forest plots
#   - Separate 600-dpi panels for flexible manuscript placement
#   - Machine-readable pooled results including 95% CIs and 95% PIs
#
# Interpretation of the prediction interval
#   The interval predicts the true sensitivity or specificity for a new
#   LLM-study observation in a new comparable study. It therefore includes
#   both study-level and observation-level random-effect variances.
# ================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(metafor)
  library(ggplot2)
  library(patchwork)
})

if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
  windowsFonts(Arial = windowsFont("Arial"))
}

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
if (length(file_arg) == 1) {
  script_file <- normalizePath(
    sub("^--file=", "", file_arg),
    winslash = "/",
    mustWork = TRUE
  )
  analysis_dir <- dirname(script_file)
} else {
  analysis_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

data_file <- file.path(analysis_dir, "数据提取.csv")
output_dir <- file.path(analysis_dir, "预测区间_更新版")
if (!file.exists(data_file)) stop("Input file not found: ", data_file)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ------------------------------ 1. Read and validate data
raw_dat <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# The source CSV contains a blank index column. Remove unnamed columns before
# using dplyr because recent dplyr versions reject empty column names.
raw_dat <- raw_dat[, nzchar(names(raw_dat)), drop = FALSE]

dat <- raw_dat %>%
  transmute(
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    TP = as.numeric(TP),
    FP = as.numeric(FP),
    FN = as.numeric(FN),
    TN = as.numeric(TN),
    Risk_Level = trimws(as.character(`Risk Level`))
  )

count_columns <- c("TP", "FP", "FN", "TN")
if (anyNA(dat[c("Study", "Model", count_columns)])) {
  stop("Missing Study, Model, TP, FP, FN, or TN values were detected.")
}
if (any(vapply(
  dat[count_columns],
  function(x) any(abs(x - round(x)) > 1e-8),
  logical(1)
))) {
  stop("All TP, FP, FN, and TN values must be integers.")
}
if (any(dat[count_columns] < 0)) stop("Negative cell counts were detected.")
if (any(dat$TP + dat$FN <= 0) || any(dat$TN + dat$FP <= 0)) {
  stop("Every row must contain at least one diseased and one control case.")
}

dat <- dat %>%
  mutate(
    across(all_of(count_columns), as.integer),
    obs_id = factor(sprintf("obs_%03d", row_number())),
    Study = factor(Study),
    label = paste(as.character(Study), Model, sep = " - "),
    Sensitivity = TP / (TP + FN),
    Specificity = TN / (TN + FP)
  )

exact_binomial_ci <- function(events, total) {
  as.numeric(binom.test(events, total)$conf.int)
}

se_ci <- t(mapply(
  exact_binomial_ci,
  dat$TP,
  dat$TP + dat$FN
))
sp_ci <- t(mapply(
  exact_binomial_ci,
  dat$TN,
  dat$TN + dat$FP
))

dat$Sensitivity_CI_lower <- se_ci[, 1]
dat$Sensitivity_CI_upper <- se_ci[, 2]
dat$Specificity_CI_lower <- sp_ci[, 1]
dat$Specificity_CI_upper <- sp_ci[, 2]

# ------------------------------ 2. Multilevel GLMMs
glmm_control <- glmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 200000)
)

model_se <- glmer(
  cbind(TP, FN) ~ 1 + (1 | Study) + (1 | obs_id),
  data = dat,
  family = binomial,
  control = glmm_control
)

model_sp <- glmer(
  cbind(TN, FP) ~ 1 + (1 | Study) + (1 | obs_id),
  data = dat,
  family = binomial,
  control = glmm_control
)

extract_glmm_summary <- function(model, outcome_label) {
  beta <- as.numeric(fixef(model)[1])
  se_mean <- sqrt(as.numeric(vcov(model)[1, 1]))
  vc <- as.data.frame(VarCorr(model))

  tau2_study <- sum(vc$vcov[vc$grp == "Study"])
  tau2_observation <- sum(vc$vcov[vc$grp == "obs_id"])
  tau2_total <- tau2_study + tau2_observation

  ci_margin <- qnorm(0.975) * se_mean
  pi_margin <- qnorm(0.975) * sqrt(se_mean^2 + tau2_total)

  data.frame(
    model = "Multilevel binomial GLMM",
    outcome = outcome_label,
    estimate_logit = beta,
    SE_pooled_mean = se_mean,
    estimate = plogis(beta),
    CI_lower = plogis(beta - ci_margin),
    CI_upper = plogis(beta + ci_margin),
    PI_lower = plogis(beta - pi_margin),
    PI_upper = plogis(beta + pi_margin),
    tau2_study = tau2_study,
    tau2_observation = tau2_observation,
    tau2_total = tau2_total,
    PI_target = "New LLM-study observation in a new comparable study",
    stringsAsFactors = FALSE
  )
}

glmm_results <- bind_rows(
  extract_glmm_summary(model_se, "Sensitivity"),
  extract_glmm_summary(model_sp, "Specificity")
)

# ------------------------------ 3. Bivariate multilevel model
# A +0.5 correction is retained to match the manuscript analysis.
# Sampling covariances between logit sensitivity and specificity were not
# available and are set to zero, as in the existing analysis.
biv_wide <- dat %>%
  mutate(
    TP_c = TP + 0.5,
    FP_c = FP + 0.5,
    FN_c = FN + 0.5,
    TN_c = TN + 0.5,
    logit_Se = log(TP_c / FN_c),
    logit_Sp = log(TN_c / FP_c),
    var_logit_Se = 1 / TP_c + 1 / FN_c,
    var_logit_Sp = 1 / TN_c + 1 / FP_c
  )

biv_long <- bind_rows(
  biv_wide %>%
    transmute(Study, obs_id, outcome = "Se", yi = logit_Se,
              vi = var_logit_Se),
  biv_wide %>%
    transmute(Study, obs_id, outcome = "Sp", yi = logit_Sp,
              vi = var_logit_Sp)
) %>%
  mutate(
    outcome = factor(outcome, levels = c("Se", "Sp")),
    Study = factor(Study),
    obs_id = factor(obs_id)
  ) %>%
  arrange(obs_id, outcome)

V_biv <- diag(biv_long$vi)

res_biv <- rma.mv(
  yi = yi,
  V = V_biv,
  mods = ~ outcome - 1,
  random = list(~ outcome | Study, ~ outcome | obs_id),
  struct = c("UN", "UN"),
  data = biv_long,
  method = "REML",
  control = list(optimizer = "optim", optmethod = "BFGS")
)

extract_bivariate_summary <- function(model, outcome_code, outcome_label) {
  coefficient_name <- paste0("outcome", outcome_code)
  term <- match(coefficient_name, names(coef(model)))
  if (is.na(term)) stop("Coefficient not found: ", coefficient_name)

  outcome_index <- match(outcome_code, c("Se", "Sp"))
  beta <- as.numeric(coef(model)[term])
  se_mean <- sqrt(as.numeric(vcov(model)[term, term]))

  if (length(model$tau2) < 2 || length(model$gamma2) < 2) {
    stop(
      "The bivariate model did not return both study- and observation-level ",
      "outcome-specific variance components."
    )
  }

  tau2_study <- as.numeric(model$tau2[outcome_index])
  tau2_observation <- as.numeric(model$gamma2[outcome_index])
  tau2_total <- tau2_study + tau2_observation

  ci_margin <- qnorm(0.975) * se_mean
  pi_margin <- qnorm(0.975) * sqrt(se_mean^2 + tau2_total)

  data.frame(
    model = "Bivariate multilevel model",
    outcome = outcome_label,
    estimate_logit = beta,
    SE_pooled_mean = se_mean,
    estimate = plogis(beta),
    CI_lower = plogis(beta - ci_margin),
    CI_upper = plogis(beta + ci_margin),
    PI_lower = plogis(beta - pi_margin),
    PI_upper = plogis(beta + pi_margin),
    tau2_study = tau2_study,
    tau2_observation = tau2_observation,
    tau2_total = tau2_total,
    PI_target = "New LLM-study observation in a new comparable study",
    stringsAsFactors = FALSE
  )
}

bivariate_results <- bind_rows(
  extract_bivariate_summary(res_biv, "Se", "Sensitivity"),
  extract_bivariate_summary(res_biv, "Sp", "Specificity")
)

pooled_results <- bind_rows(glmm_results, bivariate_results)

write.csv(
  pooled_results,
  file.path(output_dir, "pooled_sensitivity_specificity_with_95PI.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  dat,
  file.path(output_dir, "analysis_data_checked.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------ 4. Forest-plot helpers
format_interval <- function(estimate, lower, upper) {
  sprintf("%.3f (%.3f-%.3f)", estimate, lower, upper)
}

make_forest_panel <- function(data, pooled_row, outcome,
                              model_short, panel_letter) {
  if (outcome == "Sensitivity") {
    plot_df <- data %>%
      transmute(
        label,
        estimate = Sensitivity,
        lower = Sensitivity_CI_lower,
        upper = Sensitivity_CI_upper
      )
    point_colour <- "#2166AC"
  } else {
    plot_df <- data %>%
      transmute(
        label,
        estimate = Specificity,
        lower = Specificity_CI_lower,
        upper = Specificity_CI_upper
      )
    point_colour <- "#1B7837"
  }

  plot_df <- plot_df %>% arrange(label)
  pooled_label <- paste0("Overall (", model_short, ")")
  all_labels <- c(plot_df$label, pooled_label)
  factor_levels <- c(pooled_label, rev(plot_df$label))

  plot_df <- plot_df %>%
    mutate(
      label = factor(label, levels = factor_levels),
      value_text = format_interval(estimate, lower, upper)
    )

  pooled_plot <- data.frame(
    label = factor(pooled_label, levels = factor_levels),
    estimate = pooled_row$estimate,
    lower = pooled_row$CI_lower,
    upper = pooled_row$CI_upper,
    pi_lower = pooled_row$PI_lower,
    pi_upper = pooled_row$PI_upper,
    value_text = format_interval(
      pooled_row$estimate,
      pooled_row$CI_lower,
      pooled_row$CI_upper
    )
  )

  y_positions <- data.frame(
    label = factor(all_labels, levels = factor_levels),
    text = all_labels
  )

  label_plot <- ggplot(y_positions, aes(y = label, x = 0, label = text)) +
    geom_text(
      hjust = 0,
      size = 2.7,
      family = "Arial",
      fontface = ifelse(y_positions$text == pooled_label, "bold", "plain")
    ) +
    scale_y_discrete(limits = factor_levels, drop = FALSE) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    labs(title = paste0(panel_letter, ". ", outcome)) +
    theme_void(base_family = "Arial") +
    theme(
      plot.title = element_text(size = 11, face = "bold", hjust = 0),
      plot.margin = margin(5.5, 0, 5.5, 5.5)
    )

  forest_plot <- ggplot(plot_df, aes(y = label)) +
    geom_vline(xintercept = seq(0, 1, 0.2), colour = "#EEEEEE",
               linewidth = 0.35) +
    geom_errorbarh(
      aes(xmin = lower, xmax = upper),
      height = 0,
      linewidth = 0.55,
      colour = point_colour
    ) +
    geom_point(
      aes(x = estimate),
      size = 1.8,
      shape = 15,
      colour = point_colour
    ) +
    geom_segment(
      data = pooled_plot,
      aes(y = label, yend = label, x = pi_lower, xend = pi_upper),
      inherit.aes = FALSE,
      colour = "#686868",
      linewidth = 2.0,
      lineend = "butt"
    ) +
    geom_errorbarh(
      data = pooled_plot,
      aes(y = label, xmin = lower, xmax = upper),
      inherit.aes = FALSE,
      height = 0.22,
      linewidth = 0.9,
      colour = "#B2182B"
    ) +
    geom_point(
      data = pooled_plot,
      aes(y = label, x = estimate),
      inherit.aes = FALSE,
      size = 3.0,
      shape = 18,
      colour = "#B2182B"
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_discrete(limits = factor_levels, drop = FALSE) +
    labs(x = outcome, y = NULL) +
    theme_bw(base_size = 9, base_family = "Arial") +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_text(size = 9.5),
      plot.margin = margin(5.5, 3, 5.5, 3)
    )

  value_df <- bind_rows(
    plot_df %>% select(label, value_text),
    pooled_plot %>% select(label, value_text)
  )

  value_plot <- ggplot(value_df, aes(y = label, x = 0, label = value_text)) +
    geom_text(
      hjust = 0,
      size = 2.7,
      family = "Arial",
      fontface = ifelse(
        as.character(value_df$label) == pooled_label,
        "bold",
        "plain"
      )
    ) +
    scale_y_discrete(limits = factor_levels, drop = FALSE) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    labs(title = "Estimate (95% CI)") +
    theme_void(base_family = "Arial") +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
      plot.margin = margin(5.5, 5.5, 5.5, 0)
    )

  pi_df <- y_positions %>%
    mutate(
      pi_text = ifelse(
        text == pooled_label,
        sprintf("%.3f-%.3f", pooled_row$PI_lower, pooled_row$PI_upper),
        ""
      )
    )

  pi_plot <- ggplot(pi_df, aes(y = label, x = 0, label = pi_text)) +
    geom_text(
      hjust = 0,
      size = 2.7,
      family = "Arial",
      fontface = "bold"
    ) +
    scale_y_discrete(limits = factor_levels, drop = FALSE) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    labs(title = "95% PI") +
    theme_void(base_family = "Arial") +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
      plot.margin = margin(5.5, 5.5, 5.5, 0)
    )

  pi_caption <- sprintf(
    "Overall %s = %.3f (95%% CI %.3f-%.3f); 95%% PI %.3f-%.3f. Gray bar: 95%% PI; red diamond and whiskers: pooled estimate and 95%% CI.",
    tolower(outcome),
    pooled_row$estimate,
    pooled_row$CI_lower,
    pooled_row$CI_upper,
    pooled_row$PI_lower,
    pooled_row$PI_upper
  )

  assembled <- label_plot + forest_plot + value_plot + pi_plot +
    # Compact layout: reduce the empty space after study/model labels and
    # move the prediction-interval column left, away from the right edge.
    plot_layout(widths = c(2.15, 3.30, 1.45, 1.70)) +
    plot_annotation(
      caption = pi_caption,
      theme = theme(
        plot.caption = element_text(
          size = 8.5,
          hjust = 0,
          family = "Arial",
          margin = margin(t = 4)
        )
      )
    )

  assembled
}

glmm_se_plot <- make_forest_panel(
  dat,
  glmm_results %>% filter(outcome == "Sensitivity"),
  "Sensitivity",
  "GLMM",
  "A"
)
glmm_sp_plot <- make_forest_panel(
  dat,
  glmm_results %>% filter(outcome == "Specificity"),
  "Specificity",
  "GLMM",
  "B"
)

biv_se_plot <- make_forest_panel(
  dat,
  bivariate_results %>% filter(outcome == "Sensitivity"),
  "Sensitivity",
  "Bivariate model",
  "A"
)
biv_sp_plot <- make_forest_panel(
  dat,
  bivariate_results %>% filter(outcome == "Specificity"),
  "Specificity",
  "Bivariate model",
  "B"
)

glmm_composite <- (glmm_se_plot / glmm_sp_plot) +
  plot_annotation(
    title = "Sensitivity and specificity estimated using multilevel GLMMs",
    subtitle = paste0(
      "Prediction intervals include study-level and observation-level ",
      "random-effect variances"
    ),
    theme = theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0,
        family = "Arial"
      ),
      plot.subtitle = element_text(size = 10, hjust = 0, family = "Arial")
    )
  )

biv_composite <- (biv_se_plot / biv_sp_plot) +
  plot_annotation(
    title = "Sensitivity and specificity estimated using the bivariate multilevel model",
    subtitle = paste0(
      "Prediction intervals include study-level and observation-level ",
      "random-effect variances"
    ),
    theme = theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0,
        family = "Arial"
      ),
      plot.subtitle = element_text(size = 10, hjust = 0, family = "Arial")
    )
  )

save_600dpi <- function(filename, plot, width, height) {
  ggsave(
    filename = file.path(output_dir, filename),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white",
    device = "png"
  )
}

save_600dpi(
  "Figure_4_GLMM_with_95PI_600dpi.png",
  glmm_composite,
  width = 12,
  height = 15
)
save_600dpi(
  "Supplementary_Figure_4_Bivariate_with_95PI_600dpi.png",
  biv_composite,
  width = 12,
  height = 15
)

save_600dpi("GLMM_Sensitivity_with_95PI_600dpi.png",
            glmm_se_plot, width = 12, height = 7.3)
save_600dpi("GLMM_Specificity_with_95PI_600dpi.png",
            glmm_sp_plot, width = 12, height = 7.3)
save_600dpi("Bivariate_Sensitivity_with_95PI_600dpi.png",
            biv_se_plot, width = 12, height = 7.3)
save_600dpi("Bivariate_Specificity_with_95PI_600dpi.png",
            biv_sp_plot, width = 12, height = 7.3)

# ------------------------------ 5. Human-readable report
report_file <- file.path(output_dir, "prediction_interval_analysis_report.txt")
sink(report_file)
cat("BINARY DIAGNOSTIC META-ANALYSIS WITH 95% PREDICTION INTERVALS\n")
cat("================================================================\n\n")
cat("Input:", data_file, "\n")
cat("Studies:", n_distinct(dat$Study), "\n")
cat("LLM-study observations:", nrow(dat), "\n\n")
cat("Prediction target: a new LLM-study observation in a new comparable study.\n")
cat("Predictive variance = SE(pooled mean)^2 + study variance + observation variance.\n")
cat("Intervals were calculated on the logit scale and back-transformed.\n\n")
print(pooled_results, row.names = FALSE, digits = 6)
cat("\nGLMM SENSITIVITY MODEL\n")
print(summary(model_se))
cat("\nGLMM SPECIFICITY MODEL\n")
print(summary(model_sp))
cat("\nBIVARIATE MODEL\n")
print(summary(res_biv))
cat("\nSESSION INFORMATION\n")
print(sessionInfo())
sink()

cat("Analysis complete. Outputs written to:\n", output_dir, "\n", sep = "")
print(
  pooled_results %>%
    select(model, outcome, estimate, CI_lower, CI_upper,
           PI_lower, PI_upper, tau2_study,
           tau2_observation, tau2_total)
)
