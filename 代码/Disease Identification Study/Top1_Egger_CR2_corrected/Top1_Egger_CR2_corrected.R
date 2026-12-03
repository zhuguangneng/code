# ============================================================
# Top-1 funnel plot and cluster-robust Egger test
#
# Why this correction is needed:
# The primary Top-1 dataset contains several model/configuration effects
# from the same study. A conventional rma() + regtest() analysis treats
# all 193 effects as independent. Here, the effect-size/SE association is
# fitted with the same three-level structure as the primary meta-analysis,
# and inference for the SE coefficient uses CR2 with Study as the cluster.
#
# Default input: the locked primary dataset used in the manuscript
# (193 effect sizes nested within 40 studies).
# ============================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(metafor)
  library(clubSandwich)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) {
  args[1]
} else {
  "top1_primary_193_effects_40_studies.csv"
}
output_dir <- if (length(args) >= 2) args[2] else "."

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!file.exists(input_file)) stop("Input file not found: ", input_file)

dat_raw <- read.csv(input_file, check.names = FALSE)

required_columns <- c("Study", "Model", "Total", "Events")
missing_columns <- setdiff(required_columns, names(dat_raw))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

dat <- dat_raw %>%
  transmute(
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    PromptConfig = if ("PromptConfig" %in% names(dat_raw)) {
      trimws(as.character(PromptConfig))
    } else {
      "Only reported prompt"
    },
    Total = as.numeric(Total),
    Events = as.numeric(Events)
  ) %>%
  mutate(
    PromptConfig = if_else(
      is.na(PromptConfig) | PromptConfig == "",
      "Only reported prompt",
      PromptConfig
    )
  )

if (anyNA(dat[c("Study", "Model", "Total", "Events")])) {
  stop("Missing Study, Model, Total, or Events values were found.")
}
if (any(dat$Events != round(dat$Events))) {
  stop("Non-integer Events remain in the locked primary dataset.")
}
if (any(dat$Total <= 0) || any(dat$Events < 0) ||
    any(dat$Events > dat$Total)) {
  stop("Invalid Events or Total values were found.")
}

dat <- dat %>%
  mutate(
    study_id = factor(Study),
    configuration_id = factor(
      paste(Study, Model, PromptConfig, sep = "__")
    ),
    # Preserve the continuity-correction convention of the primary analysis.
    events_adj = Events + 0.5,
    total_adj = Total + 1,
    p_adj = events_adj / total_adj,
    yi = log(p_adj / (1 - p_adj)),
    vi = 1 / events_adj + 1 / (total_adj - events_adj),
    sei = sqrt(vi)
  ) %>%
  arrange(study_id, Model, PromptConfig)

n_studies <- n_distinct(dat$study_id)
n_effects <- nrow(dat)

if (n_studies != 40 || n_effects != 193) {
  warning(
    "The locked manuscript dataset is expected to contain 40 studies and ",
    "193 effects; found ", n_studies, " studies and ", n_effects, " effects."
  )
}

# Primary three-level intercept-only model, used to center the funnel.
model_primary <- rma.mv(
  yi = yi,
  V = vi,
  random = ~ 1 | study_id / configuration_id,
  data = dat,
  method = "REML"
)

# Cluster-aware Egger meta-regression. Funnel asymmetry is assessed by the
# coefficient of SE. The model preserves the three-level random-effects
# structure, and CR2/Satterthwaite inference clusters on Study.
model_egger <- rma.mv(
  yi = yi,
  V = vi,
  mods = ~ sei,
  random = ~ 1 | study_id / configuration_id,
  data = dat,
  method = "REML"
)

egger_cr2 <- coef_test(
  model_egger,
  vcov = "CR2",
  cluster = dat$study_id,
  test = "Satterthwaite"
)

egger_row <- egger_cr2[egger_cr2$Coef == "sei", , drop = FALSE]
if (nrow(egger_row) != 1) stop("Could not identify the SE coefficient.")

ci_egger <- conf_int(
  model_egger,
  vcov = "CR2",
  cluster = dat$study_id,
  test = "Satterthwaite"
)
ci_egger_row <- ci_egger[ci_egger$Coef == "sei", , drop = FALSE]

result_table <- data.frame(
  Analysis = "Multilevel Egger meta-regression with study-clustered CR2",
  Studies = n_studies,
  EffectSizes = n_effects,
  Coefficient = "SE slope",
  Estimate = egger_row$beta,
  SE_CR2 = egger_row$SE,
  t_CR2 = egger_row$tstat,
  df_Satterthwaite = egger_row$df_Satt,
  p_CR2 = egger_row$p_Satt,
  CI_lower_CR2 = ci_egger_row$CI_L,
  CI_upper_CR2 = ci_egger_row$CI_U
)

write.csv(
  result_table,
  file.path(output_dir, "Top1_Egger_CR2_results.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "Top1_Egger_CR2_results.txt"))
cat("Top-1 cluster-aware funnel-asymmetry analysis\n")
cat("===========================================\n\n")
cat("Studies:", n_studies, "\n")
cat("Effect sizes:", n_effects, "\n")
cat("Model: three-level meta-regression, yi ~ SE\n")
cat("Random effects: Study / model-configuration\n")
cat("Inference: CR2, clustered by Study, Satterthwaite df\n\n")
print(result_table, row.names = FALSE)
cat("\nInterpretation:\n")
if (result_table$p_CR2 < 0.05) {
  cat("The CR2 test detected a statistically significant association ",
      "between effect size and standard error.\n", sep = "")
} else {
  cat("The CR2 test did not detect a statistically significant association ",
      "between effect size and standard error. This does not prove the ",
      "absence of publication bias.\n", sep = "")
}
sink()

# Descriptive funnel geometry. All effects remain visible, but inferential
# text is taken from the multilevel CR2 model rather than a naive regtest().
mu <- as.numeric(coef(model_primary)[1])
se_grid <- seq(0, max(dat$sei) * 1.04, length.out = 300)
funnel_band <- data.frame(
  sei = se_grid,
  lower = mu - qnorm(0.975) * se_grid,
  upper = mu + qnorm(0.975) * se_grid
)

annotation <- sprintf(
  "Study-clustered CR2 Egger test: t(%.1f) = %.2f, p = %s",
  result_table$df_Satterthwaite,
  result_table$t_CR2,
  format.pval(result_table$p_CR2, digits = 3, eps = 0.001)
)

plot_funnel <- ggplot(dat, aes(x = yi, y = sei)) +
  geom_ribbon(
    data = funnel_band,
    aes(xmin = lower, xmax = upper, y = sei),
    inherit.aes = FALSE,
    fill = "#D9E6F2",
    alpha = 0.60
  ) +
  geom_line(
    data = funnel_band,
    aes(x = lower, y = sei),
    inherit.aes = FALSE,
    colour = "#5B7FA3",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  geom_line(
    data = funnel_band,
    aes(x = upper, y = sei),
    inherit.aes = FALSE,
    colour = "#5B7FA3",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  geom_vline(xintercept = mu, colour = "#B2182B", linewidth = 0.75) +
  geom_point(
    shape = 21,
    size = 2.2,
    stroke = 0.35,
    colour = "#1F1F1F",
    fill = "#2C7FB8",
    alpha = 0.58
  ) +
  scale_y_reverse(expand = expansion(mult = c(0.03, 0.08))) +
  labs(
    title = "Funnel plot for Top-1 diagnostic accuracy",
    subtitle = paste0(
      n_effects, " effect sizes nested within ", n_studies,
      " studies; inference accounts for within-study dependence"
    ),
    x = "Logit Top-1 accuracy",
    y = "Standard error",
    caption = paste0(
      annotation,
      "\nShaded region: conventional 95% pseudo-confidence limits around ",
      "the multilevel pooled estimate."
    )
  ) +
  theme_bw(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 9.5),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    plot.caption = element_text(size = 8.5, hjust = 0),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#ECECEC", linewidth = 0.35),
    plot.margin = margin(10, 12, 10, 10)
  )

ggsave(
  file.path(output_dir, "Supplementary_Figure_10_Top1_Funnel_CR2.png"),
  plot = plot_funnel,
  width = 7.2,
  height = 6.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(output_dir, "Supplementary_Figure_10_Top1_Funnel_CR2.pdf"),
  plot = plot_funnel,
  width = 7.2,
  height = 6.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

cat("Completed. Results written to: ", normalizePath(output_dir), "\n", sep = "")
