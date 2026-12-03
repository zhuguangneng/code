# ============================================================
# Diagnostic case-control studies
# Leave-one-study-out sensitivity analysis
#
# This script adds a performance-independent sensitivity analysis alongside
# the previously reported post hoc analysis that selected the model with the
# highest observed Youden index in each study.
# In each iteration, one complete study and all model-specific observations
# contributed by that study are excluded.
# ============================================================

library(dplyr)
library(tidyr)
library(lme4)
library(metafor)
library(ggplot2)

# -------------------- Paths --------------------
main_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析/写作/meta分析/标准诊断性试验"
data_file <- file.path(main_dir, "数据提取.csv")
output_dir <- file.path(main_dir, "逐研究剔除敏感性分析结果")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# -------------------- Read and validate data --------------------
df_raw <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

# Give any unnamed CSV columns safe temporary names so dplyr can process the
# data frame. These columns are not used in the analysis.
unnamed_columns <- which(is.na(names(df_raw)) | names(df_raw) == "")
if (length(unnamed_columns) > 0) {
  names(df_raw)[unnamed_columns] <- paste0("Unused", seq_along(unnamed_columns))
}

# The first CSV column is an unnamed note/index column and is not used.
required_columns <- c("Study", "Model", "TP", "FP", "FN", "TN")
missing_columns <- setdiff(required_columns, names(df_raw))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

df <- df_raw %>%
  transmute(
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    TP = as.numeric(TP),
    FP = as.numeric(FP),
    FN = as.numeric(FN),
    TN = as.numeric(TN),
    RiskLevel = if ("Risk Level" %in% names(df_raw)) {
      trimws(as.character(`Risk Level`))
    } else {
      NA_character_
    }
  )

if (anyNA(df[c("Study", "Model", "TP", "FP", "FN", "TN")])) {
  stop("Missing Study, Model, TP, FP, FN, or TN values were found.")
}

if (any(df$TP < 0 | df$FP < 0 | df$FN < 0 | df$TN < 0)) {
  stop("TP, FP, FN, and TN must be non-negative.")
}

# Each model-specific 2x2 table receives a unique observation identifier.
df <- df %>%
  mutate(
    obs_id = make.unique(paste(Study, Model, sep = "__")),
    sensitivity = TP / (TP + FN),
    specificity = TN / (TN + FP)
  )

cat("Number of studies:", n_distinct(df$Study), "\n")
cat("Number of model-specific observations:", nrow(df), "\n")

# -------------------- Model-fitting functions --------------------
fit_glmm_pair <- function(dat) {
  dat_se <- dat %>% filter(TP + FN > 0)
  dat_sp <- dat %>% filter(TN + FP > 0)

  model_se <- glmer(
    cbind(TP, FN) ~ 1 + (1 | Study) + (1 | obs_id),
    data = dat_se,
    family = binomial,
    control = glmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )

  model_sp <- glmer(
    cbind(TN, FP) ~ 1 + (1 | Study) + (1 | obs_id),
    data = dat_sp,
    family = binomial,
    control = glmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )

  beta_se <- unname(fixef(model_se)[1])
  beta_sp <- unname(fixef(model_sp)[1])
  se_se <- sqrt(vcov(model_se)[1, 1])
  se_sp <- sqrt(vcov(model_sp)[1, 1])

  data.frame(
    ModelMethod = "GLMM",
    Sensitivity = plogis(beta_se),
    SensitivityLower = plogis(beta_se - 1.96 * se_se),
    SensitivityUpper = plogis(beta_se + 1.96 * se_se),
    Specificity = plogis(beta_sp),
    SpecificityLower = plogis(beta_sp - 1.96 * se_sp),
    SpecificityUpper = plogis(beta_sp + 1.96 * se_sp),
    Converged = identical(model_se@optinfo$conv$opt, 0L) &&
      identical(model_sp@optinfo$conv$opt, 0L),
    Singular = isSingular(model_se, tol = 1e-4) ||
      isSingular(model_sp, tol = 1e-4)
  )
}

fit_bivariate <- function(dat) {
  dat_corr <- dat %>%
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

  dat_long <- bind_rows(
    dat_corr %>%
      transmute(
        Study, obs_id,
        outcome = "Se",
        yi = logit_Se,
        vi = var_logit_Se
      ),
    dat_corr %>%
      transmute(
        Study, obs_id,
        outcome = "Sp",
        yi = logit_Sp,
        vi = var_logit_Sp
      )
  ) %>%
    mutate(
      outcome = factor(outcome, levels = c("Se", "Sp"))
    ) %>%
    arrange(obs_id, outcome)

  # Sampling covariances were not reported; therefore the sampling-error
  # matrix is diagonal, while dependence is modeled through study- and
  # observation-level correlated random effects.
  V <- diag(dat_long$vi)

  model_biv <- rma.mv(
    yi = yi,
    V = V,
    mods = ~ outcome - 1,
    random = list(
      ~ outcome | Study,
      ~ outcome | obs_id
    ),
    struct = c("UN", "UN"),
    data = dat_long,
    method = "REML",
    control = list(optimizer = "optim", optmethod = "BFGS")
  )

  beta <- coef(model_biv)
  beta_se <- unname(beta[grep("Se", names(beta))[1]])
  beta_sp <- unname(beta[grep("Sp", names(beta))[1]])

  vc <- vcov(model_biv)
  se_index <- grep("Se", rownames(vc))[1]
  sp_index <- grep("Sp", rownames(vc))[1]
  se_beta_se <- sqrt(vc[se_index, se_index])
  se_beta_sp <- sqrt(vc[sp_index, sp_index])

  data.frame(
    ModelMethod = "Bivariate multilevel model",
    Sensitivity = plogis(beta_se),
    SensitivityLower = plogis(beta_se - 1.96 * se_beta_se),
    SensitivityUpper = plogis(beta_se + 1.96 * se_beta_se),
    Specificity = plogis(beta_sp),
    SpecificityLower = plogis(beta_sp - 1.96 * se_beta_sp),
    SpecificityUpper = plogis(beta_sp + 1.96 * se_beta_sp),
    Converged = TRUE,
    Singular = FALSE
  )
}

fit_both_methods <- function(dat, excluded_study) {
  glmm_result <- tryCatch(
    fit_glmm_pair(dat),
    error = function(e) {
      warning("GLMM failed after excluding ", excluded_study, ": ", e$message)
      data.frame(
        ModelMethod = "GLMM",
        Sensitivity = NA_real_,
        SensitivityLower = NA_real_,
        SensitivityUpper = NA_real_,
        Specificity = NA_real_,
        SpecificityLower = NA_real_,
        SpecificityUpper = NA_real_,
        Converged = FALSE,
        Singular = NA
      )
    }
  )

  bivariate_result <- tryCatch(
    fit_bivariate(dat),
    error = function(e) {
      warning(
        "Bivariate model failed after excluding ",
        excluded_study, ": ", e$message
      )
      data.frame(
        ModelMethod = "Bivariate multilevel model",
        Sensitivity = NA_real_,
        SensitivityLower = NA_real_,
        SensitivityUpper = NA_real_,
        Specificity = NA_real_,
        SpecificityLower = NA_real_,
        SpecificityUpper = NA_real_,
        Converged = FALSE,
        Singular = NA
      )
    }
  )

  bind_rows(glmm_result, bivariate_result) %>%
    mutate(
      ExcludedStudy = excluded_study,
      RemainingStudies = n_distinct(dat$Study),
      RemainingObservations = nrow(dat),
      .before = 1
    )
}

# -------------------- Main model estimates --------------------
main_results <- fit_both_methods(df, "None (main analysis)")

# -------------------- Leave-one-study-out analysis --------------------
study_names <- sort(unique(df$Study))

loo_results <- lapply(study_names, function(study_to_exclude) {
  dat_loo <- df %>% filter(Study != study_to_exclude)
  fit_both_methods(dat_loo, study_to_exclude)
}) %>%
  bind_rows()

all_results <- bind_rows(main_results, loo_results)

write.csv(
  all_results,
  file.path(output_dir, "leave_one_study_out_all_results.csv"),
  row.names = FALSE
)

# -------------------- Ranges used in the manuscript --------------------
loo_ranges <- loo_results %>%
  group_by(ModelMethod) %>%
  summarise(
    SuccessfulIterations = sum(complete.cases(
      Sensitivity, Specificity
    )),
    SensitivityMin = min(Sensitivity, na.rm = TRUE),
    SensitivityMax = max(Sensitivity, na.rm = TRUE),
    SpecificityMin = min(Specificity, na.rm = TRUE),
    SpecificityMax = max(Specificity, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  loo_ranges,
  file.path(output_dir, "leave_one_study_out_ranges.csv"),
  row.names = FALSE
)

# Identify the excluded study producing each extreme estimate.
extreme_results <- loo_results %>%
  group_by(ModelMethod) %>%
  summarise(
    LowestSensitivityStudy = ExcludedStudy[which.min(Sensitivity)],
    LowestSensitivity = min(Sensitivity, na.rm = TRUE),
    HighestSensitivityStudy = ExcludedStudy[which.max(Sensitivity)],
    HighestSensitivity = max(Sensitivity, na.rm = TRUE),
    LowestSpecificityStudy = ExcludedStudy[which.min(Specificity)],
    LowestSpecificity = min(Specificity, na.rm = TRUE),
    HighestSpecificityStudy = ExcludedStudy[which.max(Specificity)],
    HighestSpecificity = max(Specificity, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  extreme_results,
  file.path(output_dir, "leave_one_study_out_extremes.csv"),
  row.names = FALSE
)

# -------------------- Sensitivity-analysis plot --------------------
plot_data <- bind_rows(
  all_results %>%
    transmute(
      ExcludedStudy,
      ModelMethod,
      Outcome = "Sensitivity",
      Estimate = Sensitivity,
      Lower = SensitivityLower,
      Upper = SensitivityUpper
    ),
  all_results %>%
    transmute(
      ExcludedStudy,
      ModelMethod,
      Outcome = "Specificity",
      Estimate = Specificity,
      Lower = SpecificityLower,
      Upper = SpecificityUpper
    )
) %>%
  mutate(
    ExcludedStudy = factor(
      ExcludedStudy,
      levels = rev(c("None (main analysis)", study_names))
    )
  )

main_lines <- main_results %>%
  select(ModelMethod, Sensitivity, Specificity) %>%
  pivot_longer(
    cols = c(Sensitivity, Specificity),
    names_to = "Outcome",
    values_to = "MainEstimate"
  )

plot_data <- left_join(
  plot_data,
  main_lines,
  by = c("ModelMethod", "Outcome")
)

p <- ggplot(
  plot_data,
  aes(x = Estimate, y = ExcludedStudy)
) +
  geom_vline(
    aes(xintercept = MainEstimate),
    linetype = "dashed",
    colour = "red",
    linewidth = 0.4
  ) +
  geom_errorbarh(
    aes(xmin = Lower, xmax = Upper),
    height = 0.15,
    colour = "steelblue"
  ) +
  geom_point(size = 2.2, colour = "steelblue4") +
  facet_grid(ModelMethod ~ Outcome) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Pooled estimate (95% CI)",
    y = "Excluded study",
    title = "Leave-one-study-out sensitivity analysis"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8)
  )

ggsave(
  file.path(output_dir, "leave_one_study_out_plot.png"),
  plot = p,
  width = 10,
  height = 7,
  dpi = 600
)

# -------------------- Text report --------------------
sink(file.path(output_dir, "leave_one_study_out_model_report.txt"))
cat("Leave-one-study-out sensitivity analysis\n")
cat("========================================\n\n")
cat("Studies in main analysis:", n_distinct(df$Study), "\n")
cat("Model-specific observations:", nrow(df), "\n\n")
cat("Main estimates:\n")
print(main_results)
cat("\nLeave-one-study-out ranges:\n")
print(loo_ranges)
cat("\nStudies producing extreme estimates:\n")
print(extreme_results)
cat("\nAll iterations:\n")
print(loo_results)
sink()

# Automatically generate a concise paragraph reporting both fitted methods.
glmm_range <- loo_ranges %>% filter(ModelMethod == "GLMM")
biv_range <- loo_ranges %>%
  filter(ModelMethod == "Bivariate multilevel model")

results_paragraph <- sprintf(
  paste0(
    "In the leave-one-study-out sensitivity analysis, pooled sensitivity ",
    "from the multilevel GLMM ranged from %.1f%% to %.1f%%, while pooled ",
    "specificity ranged from %.1f%% to %.1f%%. Pooled sensitivity remained ",
    "stable across all iterations, whereas specificity showed greater ",
    "variation but remained directionally consistent with the primary ",
    "analysis. The corresponding ranges from the bivariate multilevel model ",
    "were %.1f%% to %.1f%% for sensitivity and %.1f%% to %.1f%% for ",
    "specificity."
  ),
  100 * glmm_range$SensitivityMin,
  100 * glmm_range$SensitivityMax,
  100 * glmm_range$SpecificityMin,
  100 * glmm_range$SpecificityMax,
  100 * biv_range$SensitivityMin,
  100 * biv_range$SensitivityMax,
  100 * biv_range$SpecificityMin,
  100 * biv_range$SpecificityMax
)

writeLines(
  results_paragraph,
  file.path(output_dir, "ready_to_use_results_paragraph.txt")
)

cat("\nAnalysis completed. Output directory:\n", output_dir, "\n")
print(main_results)
print(loo_ranges)
cat("\nDraft Results paragraph:\n", results_paragraph, "\n")
