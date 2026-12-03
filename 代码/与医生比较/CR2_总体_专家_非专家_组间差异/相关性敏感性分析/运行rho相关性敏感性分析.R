# ============================================================
# Sensitivity analysis for assumed within-study sampling
# correlations: rho = 0, 0.25, 0.50, 0.75
#
# This analysis does not estimate the true correlations.
# It evaluates whether conclusions change under plausible assumed
# correlations among effect sizes from the same study.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(metafor)
  library(clubSandwich)
})

if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
}

project_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析"
parent_dir <- file.path(
  project_dir,
  "写作", "meta分析", "轨道C",
  "CR2_总体_专家_非专家_组间差异"
)
data_file <- file.path(parent_dir, "CR2_analysis_data_checked.csv")
output_dir <- file.path(parent_dir, "相关性敏感性分析")

if (!file.exists(data_file)) stop("Input file not found: ", data_file)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

analysis_data <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8"
)

required_columns <- c(
  "Study", "comparison_id", "logOR", "var_logOR", "subgroup"
)

missing_columns <- setdiff(required_columns, names(analysis_data))
if (length(missing_columns) > 0) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

if (nrow(analysis_data) != 38) {
  stop("Expected 38 Top-1 comparison pairs, found ", nrow(analysis_data))
}

analysis_data <- analysis_data %>%
  mutate(
    Study = as.character(Study),
    comparison_id = as.character(comparison_id),
    logOR = as.numeric(logOR),
    var_logOR = as.numeric(var_logOR),
    subgroup = factor(
      subgroup,
      levels = c("Experts", "Non-experts")
    )
  )

if (anyNA(analysis_data[c("logOR", "var_logOR", "subgroup")])) {
  stop("Missing or invalid analysis values were found.")
}

if (any(analysis_data$var_logOR <= 0)) {
  stop("All sampling variances must be positive.")
}

rho_values <- c(0, 0.25, 0.50, 0.75)

# Create a block-diagonal sampling covariance matrix.
# Within each study:
#   diagonal = sampling variance vi
#   off-diagonal = rho * sqrt(vi_i * vi_j)
# Between studies, covariance is fixed at zero.
make_sampling_covariance <- function(data, rho) {
  n_effects <- nrow(data)
  V <- matrix(0, nrow = n_effects, ncol = n_effects)

  for (study_id in unique(data$Study)) {
    index <- which(data$Study == study_id)
    standard_errors <- sqrt(data$var_logOR[index])

    block <- rho * tcrossprod(standard_errors)
    diag(block) <- data$var_logOR[index]

    V[index, index] <- block
  }

  eigenvalues <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigenvalues) <= 0) {
    stop(
      "The sampling covariance matrix is not positive definite at rho = ",
      rho
    )
  }

  V
}

fit_model <- function(data, V, moderators = NULL) {
  if (is.null(moderators)) {
    rma.mv(
      yi = logOR,
      V = V,
      random = ~ 1 | Study / comparison_id,
      data = data,
      method = "REML"
    )
  } else {
    rma.mv(
      yi = logOR,
      V = V,
      mods = moderators,
      random = ~ 1 | Study / comparison_id,
      data = data,
      method = "REML"
    )
  }
}

extract_cr2 <- function(model, data, analysis, rho, term = 1,
                        include_prediction_interval = TRUE) {
  robust_table <- coef_test(
    model,
    vcov = "CR2",
    cluster = data$Study,
    test = "Satterthwaite"
  )

  df_column <- intersect(c("df_Satt", "df"), names(robust_table))[1]
  p_column <- intersect(c("p_Satt", "p"), names(robust_table))[1]

  if (length(df_column) == 0 || length(p_column) == 0) {
    stop("Could not identify CR2 df or p-value columns.")
  }

  beta <- as.numeric(robust_table$beta[term])
  standard_error <- as.numeric(robust_table$SE[term])
  degrees_freedom <- as.numeric(robust_table[[df_column]][term])
  p_value <- as.numeric(robust_table[[p_column]][term])
  t_value <- beta / standard_error
  critical_t <- qt(0.975, df = degrees_freedom)
  se_model <- sqrt(as.numeric(vcov(model)[term, term]))
  tau2_total <- sum(model$sigma2)
  prediction_margin <- qnorm(0.975) *
    sqrt(se_model^2 + tau2_total)

  if (include_prediction_interval) {
    pi_lower <- exp(beta - prediction_margin)
    pi_upper <- exp(beta + prediction_margin)
  } else {
    pi_lower <- NA_real_
    pi_upper <- NA_real_
  }

  data.frame(
    rho = rho,
    analysis = analysis,
    beta = beta,
    SE_CR2 = standard_error,
    t_CR2 = t_value,
    df_Satterthwaite = degrees_freedom,
    p_CR2 = p_value,
    OR = exp(beta),
    CI_lower_CR2 = exp(beta - critical_t * standard_error),
    CI_upper_CR2 = exp(beta + critical_t * standard_error),
    PI_lower = pi_lower,
    PI_upper = pi_upper,
    tau2_total = tau2_total,
    n_study_clusters = length(unique(data$Study)),
    n_comparisons = nrow(data),
    stringsAsFactors = FALSE
  )
}

all_results <- list()
model_diagnostics <- list()
result_index <- 1
diagnostic_index <- 1

for (rho in rho_values) {
  # Overall model
  V_overall <- make_sampling_covariance(analysis_data, rho)
  overall_model <- fit_model(analysis_data, V_overall)

  all_results[[result_index]] <- extract_cr2(
    overall_model, analysis_data, "Overall", rho
  )
  result_index <- result_index + 1

  model_diagnostics[[diagnostic_index]] <- data.frame(
    rho = rho,
    analysis = "Overall",
    tau2_study = overall_model$sigma2[1],
    tau2_within_study = overall_model$sigma2[2],
    logLik = as.numeric(logLik(overall_model)),
    stringsAsFactors = FALSE
  )
  diagnostic_index <- diagnostic_index + 1

  # Expert subgroup
  expert_data <- analysis_data %>% filter(subgroup == "Experts")
  V_expert <- make_sampling_covariance(expert_data, rho)
  expert_model <- fit_model(expert_data, V_expert)

  all_results[[result_index]] <- extract_cr2(
    expert_model, expert_data, "Experts", rho
  )
  result_index <- result_index + 1

  model_diagnostics[[diagnostic_index]] <- data.frame(
    rho = rho,
    analysis = "Experts",
    tau2_study = expert_model$sigma2[1],
    tau2_within_study = expert_model$sigma2[2],
    logLik = as.numeric(logLik(expert_model)),
    stringsAsFactors = FALSE
  )
  diagnostic_index <- diagnostic_index + 1

  # Non-expert subgroup
  nonexpert_data <- analysis_data %>% filter(subgroup == "Non-experts")
  V_nonexpert <- make_sampling_covariance(nonexpert_data, rho)
  nonexpert_model <- fit_model(nonexpert_data, V_nonexpert)

  all_results[[result_index]] <- extract_cr2(
    nonexpert_model, nonexpert_data, "Non-experts", rho
  )
  result_index <- result_index + 1

  model_diagnostics[[diagnostic_index]] <- data.frame(
    rho = rho,
    analysis = "Non-experts",
    tau2_study = nonexpert_model$sigma2[1],
    tau2_within_study = nonexpert_model$sigma2[2],
    logLik = as.numeric(logLik(nonexpert_model)),
    stringsAsFactors = FALSE
  )
  diagnostic_index <- diagnostic_index + 1

  # Expert vs non-expert moderator contrast
  moderator_model <- fit_model(
    analysis_data,
    V_overall,
    moderators = ~ subgroup
  )

  all_results[[result_index]] <- extract_cr2(
    moderator_model,
    analysis_data,
    "Non-experts vs Experts",
    rho,
    term = 2,
    include_prediction_interval = FALSE
  )
  result_index <- result_index + 1

  model_diagnostics[[diagnostic_index]] <- data.frame(
    rho = rho,
    analysis = "Non-experts vs Experts",
    tau2_study = moderator_model$sigma2[1],
    tau2_within_study = moderator_model$sigma2[2],
    logLik = as.numeric(logLik(moderator_model)),
    stringsAsFactors = FALSE
  )
  diagnostic_index <- diagnostic_index + 1
}

sensitivity_results <- bind_rows(all_results) %>%
  arrange(analysis, rho)

diagnostic_results <- bind_rows(model_diagnostics) %>%
  arrange(analysis, rho)

write.csv(
  sensitivity_results,
  file.path(output_dir, "rho_sensitivity_CR2_results.csv"),
  row.names = FALSE
)

write.csv(
  diagnostic_results,
  file.path(output_dir, "rho_sensitivity_model_diagnostics.csv"),
  row.names = FALSE
)

# Wide table for convenient manuscript/supplementary reporting.
reporting_table <- sensitivity_results %>%
  mutate(
    estimate = sprintf(
      "%.3f (%.3f–%.3f)",
      OR, CI_lower_CR2, CI_upper_CR2
    ),
    prediction_interval = ifelse(
      is.na(PI_lower),
      "Not applicable",
      sprintf("%.3f–%.3f", PI_lower, PI_upper)
    ),
    p_formatted = ifelse(
      p_CR2 < 0.001,
      "<0.001",
      sprintf("%.4f", p_CR2)
    )
  ) %>%
  select(
    analysis, rho, estimate, prediction_interval,
    t_CR2, df_Satterthwaite, p_formatted
  )

write.csv(
  reporting_table,
  file.path(output_dir, "rho_sensitivity_reporting_table.csv"),
  row.names = FALSE
)

# Human-readable report.
report_file <- file.path(output_dir, "rho_sensitivity_analysis_report.txt")
sink(report_file)

cat("SENSITIVITY ANALYSIS FOR ASSUMED WITHIN-STUDY CORRELATIONS\n")
cat("==========================================================\n\n")
cat("Assumed rho values:", paste(rho_values, collapse = ", "), "\n")
cat("Sampling covariance within each study:\n")
cat("  Cov(y_i, y_j) = rho * sqrt(vi_i * vi_j)\n")
cat("Between-study sampling covariance = 0\n")
cat("Inference = CR2 clustered by Study with Satterthwaite df\n\n")

print(reporting_table, row.names = FALSE)

cat("\nDetailed numeric results\n")
cat("------------------------\n")
print(sensitivity_results, row.names = FALSE)

cat("\nModel diagnostics\n")
cat("-----------------\n")
print(diagnostic_results, row.names = FALSE)

cat("\nInterpretation rule\n")
cat("-------------------\n")
cat("For Overall, Experts, and Non-experts: OR > 1 favors LLMs.\n")
cat("For Non-experts vs Experts: OR is the ratio of subgroup ORs.\n")
cat("This analysis assesses robustness to assumed correlations;\n")
cat("it does not estimate the true case-level correlations.\n\n")

cat("Session information\n")
cat("-------------------\n")
print(sessionInfo())

sink()

cat("Correlation sensitivity analysis completed.\n")
cat("Output directory:\n", output_dir, "\n")
