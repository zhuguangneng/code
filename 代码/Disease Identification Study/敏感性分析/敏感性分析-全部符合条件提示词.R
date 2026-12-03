# ============================================================
# Sensitivity analysis: all eligible prompt/configuration results
# Purpose:
#   1. Include every eligible Top-1 prompt/configuration in the current dataset.
#   2. Preserve the dependence structure of configurations nested within studies.
#   3. Use study-clustered robust inference for the pooled estimate and 95% CI.
#   4. Produce a ready-to-use paragraph for the Results section.
#
# This analysis replaces the previous best-versus-worst prompt analysis.
# It must not be used to select the primary prompt according to performance.
# ============================================================

library(readxl)
library(dplyr)
library(metafor)

# -------------------- Paths --------------------
main_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析/写作/meta分析/鉴别诊断排名研究"
data_file <- file.path(main_dir, "率的效应量提取-好的一版.xlsx")
output_dir <- file.path(
  main_dir,
  "轨道B结果-全部",
  "整数数据结果",
  "全部提示词敏感性分析"
)

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# -------------------- Read and validate data --------------------
df_raw <- read_excel(data_file, sheet = "Sheet1")

required_columns <- c(
  "Study", "Model", "PromptConfig", "Total", "Events",
  "Accuracy Rate Type", "Risk Level"
)

missing_columns <- setdiff(required_columns, names(df_raw))
if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

df_all_prompts <- df_raw %>%
  transmute(
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    PromptConfig = trimws(as.character(PromptConfig)),
    Total = as.numeric(Total),
    Events = round(as.numeric(Events)),
    AccType = trimws(as.character(`Accuracy Rate Type`)),
    RiskLevel = trimws(as.character(`Risk Level`))
  ) %>%
  filter(AccType == "Top-1 Accuracy") %>%
  mutate(
    PromptConfig = if_else(
      is.na(PromptConfig) | PromptConfig == "",
      "Only reported prompt",
      PromptConfig
    )
  )

if (nrow(df_all_prompts) < 3) {
  stop("Fewer than three eligible Top-1 effect sizes were found.")
}

if (anyNA(df_all_prompts[c("Study", "Model", "Total", "Events")])) {
  stop("Missing Study, Model, Total, or Events values were found in Top-1 data.")
}

if (any(df_all_prompts$Total <= 0)) {
  stop("Total must be greater than zero for every effect size.")
}

if (any(df_all_prompts$Events < 0) ||
    any(df_all_prompts$Events > df_all_prompts$Total)) {
  stop("Events must be between zero and Total for every effect size.")
}

# Detect completely duplicated rows; these would incorrectly double-count data.
exact_duplicates <- df_all_prompts %>%
  count(Study, Model, PromptConfig, Total, Events, AccType, RiskLevel) %>%
  filter(n > 1)

if (nrow(exact_duplicates) > 0) {
  write.csv(
    exact_duplicates,
    file.path(output_dir, "exact_duplicate_rows_check.csv"),
    row.names = FALSE
  )
  warning(
    "Potential exact duplicate rows were found. Review ",
    "exact_duplicate_rows_check.csv before interpreting the model."
  )
}

# Save an audit table showing how many configurations were contributed by each study.
prompt_audit <- df_all_prompts %>%
  group_by(Study) %>%
  summarise(
    EffectSizes = n(),
    Models = n_distinct(Model),
    PromptConfigurations = n_distinct(PromptConfig),
    PromptLabels = paste(sort(unique(PromptConfig)), collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(desc(PromptConfigurations), Study)

write.csv(
  prompt_audit,
  file.path(output_dir, "prompt_configuration_audit.csv"),
  row.names = FALSE
)

# -------------------- Effect-size preparation --------------------
# The same continuity correction as the current primary code is retained so that
# the only intended difference between the primary and sensitivity analyses is
# inclusion of all eligible prompt/configuration results.
dat_all_prompts <- df_all_prompts %>%
  mutate(
    study_id = factor(Study),

    # Adding PromptConfig is essential: the same model assessed with different
    # prompts must not be assigned to the same level-2 configuration identifier.
    configuration_id = factor(
      paste(Study, Model, PromptConfig, sep = "__")
    ),

    events_adj = Events + 0.5,
    total_adj = Total + 1,
    p_adj = events_adj / total_adj,
    yi = log(p_adj / (1 - p_adj)),
    vi = 1 / events_adj + 1 / (total_adj - events_adj),
    configuration_label = paste(Study, Model, PromptConfig, sep = ": ")
  ) %>%
  arrange(study_id, Model, PromptConfig)

# -------------------- Three-level model --------------------
# Level 3: between-study heterogeneity
# Level 2: within-study heterogeneity across models/prompt configurations
# Level 1: sampling error
res_all_prompts <- rma.mv(
  yi = yi,
  V = vi,
  random = ~ 1 | study_id / configuration_id,
  data = dat_all_prompts,
  method = "REML",
  slab = configuration_label
)

# Study-clustered robust inference addresses unknown dependence among effect
# sizes obtained from the same study/case set.
res_all_prompts_robust <- robust(
  res_all_prompts,
  cluster = dat_all_prompts$study_id,
  clubSandwich = TRUE
)

# The robust object uses the same pooled coefficient but corrected uncertainty.
pooled_logit <- as.numeric(res_all_prompts_robust$beta[1])
lower_logit <- as.numeric(res_all_prompts_robust$ci.lb[1])
upper_logit <- as.numeric(res_all_prompts_robust$ci.ub[1])

pooled_accuracy <- plogis(pooled_logit)
ci_lower <- plogis(lower_logit)
ci_upper <- plogis(upper_logit)

# -------------------- Three-level I-squared --------------------
W <- diag(1 / dat_all_prompts$vi)
X <- model.matrix(res_all_prompts)
P <- W - W %*% X %*%
  solve(t(X) %*% W %*% X) %*%
  t(X) %*% W

sampling_component <-
  (res_all_prompts$k - res_all_prompts$p) / sum(diag(P))

total_variance <- sum(res_all_prompts$sigma2) + sampling_component

I2_between <- res_all_prompts$sigma2[1] / total_variance * 100
I2_within <- res_all_prompts$sigma2[2] / total_variance * 100
I2_sampling <- sampling_component / total_variance * 100
I2_total <- I2_between + I2_within

# -------------------- Save numerical outputs --------------------
summary_table <- data.frame(
  Analysis = "All eligible prompt/configuration results",
  Studies = n_distinct(dat_all_prompts$Study),
  EffectSizes = nrow(dat_all_prompts),
  Models = n_distinct(paste(dat_all_prompts$Study, dat_all_prompts$Model)),
  PromptConfigurations = n_distinct(
    paste(
      dat_all_prompts$Study,
      dat_all_prompts$Model,
      dat_all_prompts$PromptConfig
    )
  ),
  PooledAccuracy = pooled_accuracy,
  CI_lower = ci_lower,
  CI_upper = ci_upper,
  I2_between = I2_between,
  I2_within = I2_within,
  I2_sampling = I2_sampling,
  I2_total = I2_total
)

write.csv(
  summary_table,
  file.path(output_dir, "sensitivity_all_eligible_prompts.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "sensitivity_all_eligible_prompts_model.txt"))
cat("Sensitivity analysis: all eligible prompt/configuration results\n")
cat("===============================================================\n\n")
cat("Number of studies:", n_distinct(dat_all_prompts$Study), "\n")
cat("Number of effect sizes:", nrow(dat_all_prompts), "\n")
cat(
  "Number of study-model-prompt configurations:",
  n_distinct(
    paste(
      dat_all_prompts$Study,
      dat_all_prompts$Model,
      dat_all_prompts$PromptConfig
    )
  ),
  "\n\n"
)
cat("Three-level random-effects model:\n")
print(summary(res_all_prompts))
cat("\nStudy-clustered robust inference:\n")
print(res_all_prompts_robust)
cat("\nBack-transformed pooled result:\n")
cat(
  sprintf(
    "Pooled Top-1 accuracy: %.1f%% (95%% CI %.1f%%-%.1f%%)\n",
    100 * pooled_accuracy,
    100 * ci_lower,
    100 * ci_upper
  )
)
cat(sprintf("Between-study I2: %.1f%%\n", I2_between))
cat(sprintf("Within-study I2: %.1f%%\n", I2_within))
cat(sprintf("Total I2: %.1f%%\n", I2_total))
sink()

# -------------------- Ready-to-use Results paragraph --------------------
# This paragraph is intended to replace the former best-versus-worst prompt
# paragraph after the numerical output has been checked.
results_paragraph <- sprintf(
  paste0(
    "In a sensitivity analysis including all eligible prompt and model ",
    "configurations, %d effect sizes from %d studies were synthesized using ",
    "a three-level random-effects model with study-clustered robust inference. ",
    "The pooled Top-1 accuracy was %.1f%% (95%% CI, %.1f%%-%.1f%%). ",
    "Heterogeneity remained substantial (total I2=%.1f%%; between-study ",
    "I2=%.1f%%; within-study I2=%.1f%%)."
  ),
  nrow(dat_all_prompts),
  n_distinct(dat_all_prompts$Study),
  100 * pooled_accuracy,
  100 * ci_lower,
  100 * ci_upper,
  I2_total,
  I2_between,
  I2_within
)

writeLines(
  results_paragraph,
  file.path(output_dir, "ready_to_use_results_paragraph.txt")
)

cat("\nAnalysis completed.\n")
cat("Output directory:\n", output_dir, "\n\n")
print(summary_table)
cat("\nReady-to-use Results paragraph:\n")
cat(results_paragraph, "\n")
