# ================================================================
# Supplementary Table 11: sensitivity analysis excluding Zhang 2024
#
# Fits the same two models to:
#   1. The full diagnostic dataset
#   2. The dataset excluding all Zhang 2024 observations
#
# For each analysis, reports pooled sensitivity and specificity with
# 95% confidence intervals (CIs) and 95% prediction intervals (PIs).
# PIs are calculated on the logit scale and include both study-level
# and observation-level random-effect variances, then back-transformed.
# ================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(metafor)
})

if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
}

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
if (length(file_arg) == 1) {
  script_file <- normalizePath(
    sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE
  )
  analysis_dir <- dirname(script_file)
} else {
  analysis_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

data_file <- file.path(analysis_dir, "数据提取.csv")
output_dir <- file.path(analysis_dir, "Supplementary_Table_11_更新结果")
if (!file.exists(data_file)) stop("Input file not found: ", data_file)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

raw_dat <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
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
if (!any(dat$Study == "Zhang 2024")) stop("Study label 'Zhang 2024' not found.")

dat <- dat %>% mutate(across(all_of(count_columns), as.integer))

glmm_control <- glmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 200000)
)

extract_interval <- function(beta, se_mean, tau2_study,
                             tau2_observation, model, outcome) {
  ci_margin <- qnorm(0.975) * se_mean
  pi_margin <- qnorm(0.975) * sqrt(
    se_mean^2 + tau2_study + tau2_observation
  )
  data.frame(
    Statistical_model = model,
    Outcome = outcome,
    Estimate = plogis(beta),
    CI_lower = plogis(beta - ci_margin),
    CI_upper = plogis(beta + ci_margin),
    PI_lower = plogis(beta - pi_margin),
    PI_upper = plogis(beta + pi_margin),
    tau2_study = tau2_study,
    tau2_observation = tau2_observation,
    stringsAsFactors = FALSE
  )
}

fit_one_dataset <- function(input_dat, analysis_label) {
  d <- input_dat %>%
    mutate(
      Study = factor(Study),
      obs_id = factor(sprintf("obs_%03d", row_number()))
    )

  model_se <- glmer(
    cbind(TP, FN) ~ 1 + (1 | Study) + (1 | obs_id),
    data = d,
    family = binomial,
    control = glmm_control
  )
  model_sp <- glmer(
    cbind(TN, FP) ~ 1 + (1 | Study) + (1 | obs_id),
    data = d,
    family = binomial,
    control = glmm_control
  )

  get_glmm <- function(model, outcome) {
    vc <- as.data.frame(VarCorr(model))
    extract_interval(
      beta = as.numeric(fixef(model)[1]),
      se_mean = sqrt(as.numeric(vcov(model)[1, 1])),
      tau2_study = sum(vc$vcov[vc$grp == "Study"]),
      tau2_observation = sum(vc$vcov[vc$grp == "obs_id"]),
      model = "Multilevel binomial GLMM",
      outcome = outcome
    )
  }

  glmm_results <- bind_rows(
    get_glmm(model_se, "Sensitivity"),
    get_glmm(model_sp, "Specificity")
  )

  biv_wide <- d %>%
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
    biv_wide %>% transmute(
      Study, obs_id, outcome = "Se", yi = logit_Se, vi = var_logit_Se
    ),
    biv_wide %>% transmute(
      Study, obs_id, outcome = "Sp", yi = logit_Sp, vi = var_logit_Sp
    )
  ) %>%
    mutate(
      outcome = factor(outcome, levels = c("Se", "Sp")),
      Study = factor(Study),
      obs_id = factor(obs_id)
    ) %>%
    arrange(obs_id, outcome)

  res_biv <- rma.mv(
    yi = yi,
    V = diag(biv_long$vi),
    mods = ~ outcome - 1,
    random = list(~ outcome | Study, ~ outcome | obs_id),
    struct = c("UN", "UN"),
    data = biv_long,
    method = "REML",
    control = list(optimizer = "optim", optmethod = "BFGS")
  )

  get_bivariate <- function(outcome_code, outcome_label) {
    term <- match(paste0("outcome", outcome_code), names(coef(res_biv)))
    outcome_index <- match(outcome_code, c("Se", "Sp"))
    extract_interval(
      beta = as.numeric(coef(res_biv)[term]),
      se_mean = sqrt(as.numeric(vcov(res_biv)[term, term])),
      tau2_study = as.numeric(res_biv$tau2[outcome_index]),
      tau2_observation = as.numeric(res_biv$gamma2[outcome_index]),
      model = "Bivariate multilevel model",
      outcome = outcome_label
    )
  }

  bivariate_results <- bind_rows(
    get_bivariate("Se", "Sensitivity"),
    get_bivariate("Sp", "Specificity")
  )

  bind_rows(glmm_results, bivariate_results) %>%
    mutate(
      Analysis = analysis_label,
      n_observations = nrow(d),
      n_studies = nlevels(d$Study),
      .before = 1
    )
}

all_results <- bind_rows(
  fit_one_dataset(dat, "Main analysis (including Zhang et al. 2024)"),
  fit_one_dataset(
    filter(dat, Study != "Zhang 2024"),
    "Sensitivity analysis (excluding Zhang et al. 2024)"
  )
)

write.csv(
  all_results,
  file.path(output_dir, "Supplementary_Table_11_full_results.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

format_pct <- function(x) sprintf("%.1f", 100 * x)
table11 <- all_results %>%
  select(
    Analysis, Statistical_model, Outcome,
    Estimate, CI_lower, CI_upper, PI_lower, PI_upper
  ) %>%
  pivot_wider(
    names_from = Outcome,
    values_from = c(Estimate, CI_lower, CI_upper, PI_lower, PI_upper)
  ) %>%
  transmute(
    Analysis,
    Statistical_model,
    `Pooled sensitivity, % (95% CI; 95% PI)` = sprintf(
      "%s (95%% CI, %s–%s; 95%% PI, %s–%s)",
      format_pct(Estimate_Sensitivity),
      format_pct(CI_lower_Sensitivity), format_pct(CI_upper_Sensitivity),
      format_pct(PI_lower_Sensitivity), format_pct(PI_upper_Sensitivity)
    ),
    `Pooled specificity, % (95% CI; 95% PI)` = sprintf(
      "%s (95%% CI, %s–%s; 95%% PI, %s–%s)",
      format_pct(Estimate_Specificity),
      format_pct(CI_lower_Specificity), format_pct(CI_upper_Specificity),
      format_pct(PI_lower_Specificity), format_pct(PI_upper_Specificity)
    )
  )

write.csv(
  table11,
  file.path(output_dir, "Supplementary_Table_11_manuscript_ready.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

report_file <- file.path(output_dir, "Supplementary_Table_11_analysis_report.txt")
sink(report_file)
cat("SUPPLEMENTARY TABLE 11 ANALYSIS REPORT\n")
cat("Generated:", format(Sys.time()), "\n\n")
cat("Prediction target: a new LLM-study observation in a new comparable study.\n")
cat("Prediction intervals include study- and observation-level heterogeneity.\n\n")
print(as.data.frame(all_results), row.names = FALSE)
cat("\nMANUSCRIPT-READY TABLE\n")
print(as.data.frame(table11), row.names = FALSE)
cat("\nSESSION INFORMATION\n")
print(sessionInfo())
sink()

cat("Analysis complete. Outputs written to:\n", output_dir, "\n", sep = "")
