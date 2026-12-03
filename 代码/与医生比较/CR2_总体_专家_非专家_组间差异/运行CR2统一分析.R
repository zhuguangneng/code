# ============================================================
# LLM vs clinicians: unified CR2 analysis
# Analyses: overall, domain-matched experts, non-experts,
#           and the expert vs non-expert moderator contrast
# Input: 写作/meta分析/轨道C/比较.xlsx
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(metafor)
  library(clubSandwich)
  library(magick)
})

# Ensure that Chinese Windows paths are resolved correctly even when
# Rscript inherits an incompatible C.UTF-8 locale from another shell.
if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
}

project_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析"
track_c_dir <- file.path(project_dir, "写作", "meta分析", "轨道C")
data_file <- file.path(track_c_dir, "比较.xlsx")
output_dir <- file.path(track_c_dir, "CR2_总体_专家_非专家_组间差异")

if (!file.exists(data_file)) stop("Input file not found: ", data_file)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- 1. Read and validate data --------------------
raw_data <- read_excel(data_file, sheet = "Sheet1") %>%
  rename(
    Study = Study,
    Disease_Domain = `Disease Domain`,
    Model = Model,
    llm_total = llm_total,
    llm_events = llm_events,
    human_total = human_total,
    human_events = human_events,
    Accuracy_Type = `Accuracy Rate Type`,
    Human_prof = `Human medical professionals`
  ) %>%
  mutate(across(
    c(llm_total, llm_events, human_total, human_events),
    as.numeric
  ))

count_columns <- c(
  "llm_total", "llm_events", "human_total", "human_events"
)

if (any(is.na(raw_data[count_columns]))) {
  stop("Missing or non-numeric values were found in the count columns.")
}

non_integer <- vapply(
  raw_data[count_columns],
  function(x) any(abs(x - round(x)) > 1e-8),
  logical(1)
)

if (any(non_integer)) {
  stop(
    "Non-integer counts remain in: ",
    paste(names(non_integer)[non_integer], collapse = ", ")
  )
}

raw_data <- raw_data %>%
  mutate(across(all_of(count_columns), as.integer))

invalid_counts <- raw_data %>%
  filter(
    llm_total <= 0 |
      human_total <= 0 |
      llm_events < 0 |
      human_events < 0 |
      llm_events > llm_total |
      human_events > human_total
  )

if (nrow(invalid_counts) > 0) {
  stop("Invalid event/total combinations were detected.")
}

top1_data <- raw_data %>%
  filter(Accuracy_Type == "Top-1 Accuracy")

if (nrow(top1_data) != 38) {
  stop(
    "Expected 38 Top-1 comparison pairs, but found ",
    nrow(top1_data), "."
  )
}

# -------------------- 2. Effect sizes --------------------
# OR = odds of a correct diagnosis for the LLM divided by the
#      corresponding odds for the clinician.
# OR > 1 favors the LLM; OR < 1 favors the clinician.
# The +0.5 correction is applied to all four cells to remain
# consistent with the manuscript's current analysis protocol.

calculate_or <- function(llm_events, llm_total,
                         human_events, human_total) {
  a <- llm_events + 0.5
  b <- llm_total - llm_events + 0.5
  c <- human_events + 0.5
  d <- human_total - human_events + 0.5

  log_or <- log((a * d) / (b * c))
  variance <- 1 / a + 1 / b + 1 / c + 1 / d

  tibble(
    logOR = log_or,
    var_logOR = variance,
    raw_OR = exp(log_or)
  )
}

analysis_data <- top1_data %>%
  rowwise() %>%
  mutate(effect = list(calculate_or(
    llm_events, llm_total, human_events, human_total
  ))) %>%
  unnest(effect) %>%
  ungroup() %>%
  mutate(
    comparison_id = paste0("comparison_", row_number()),
    subgroup = case_when(
      Human_prof %in% c(
        "Experts in the field of disease",
        "Specialist physicians in the field of disease"
      ) ~ "Experts",
      Human_prof == "Specialists in non-disease-related fields" ~
        "Non-experts",
      TRUE ~ NA_character_
    ),
    subgroup = factor(
      subgroup,
      levels = c("Experts", "Non-experts")
    )
  )

if (anyNA(analysis_data$subgroup)) {
  unexpected <- unique(
    analysis_data$Human_prof[is.na(analysis_data$subgroup)]
  )
  stop(
    "Unexpected clinician expertise categories: ",
    paste(unexpected, collapse = "; ")
  )
}

write.csv(
  analysis_data,
  file.path(output_dir, "CR2_analysis_data_checked.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# -------------------- 3. Model and CR2 helpers --------------------
fit_three_level <- function(data, moderators = NULL) {
  if (is.null(moderators)) {
    rma.mv(
      yi = logOR,
      V = var_logOR,
      random = ~ 1 | Study / comparison_id,
      data = data,
      method = "REML"
    )
  } else {
    rma.mv(
      yi = logOR,
      V = var_logOR,
      mods = moderators,
      random = ~ 1 | Study / comparison_id,
      data = data,
      method = "REML"
    )
  }
}

extract_conventional <- function(model, analysis, term = 1) {
  coefficient_table <- coef(summary(model))

  tibble(
    analysis = analysis,
    inference = "Conventional three-level model",
    beta = as.numeric(coefficient_table[term, "estimate"]),
    SE = as.numeric(coefficient_table[term, "se"]),
    statistic = as.numeric(coefficient_table[term, "zval"]),
    df = NA_real_,
    p = as.numeric(coefficient_table[term, "pval"]),
    OR = exp(as.numeric(coefficient_table[term, "estimate"])),
    CI_lower = exp(as.numeric(coefficient_table[term, "ci.lb"])),
    CI_upper = exp(as.numeric(coefficient_table[term, "ci.ub"]))
  )
}

extract_cr2 <- function(model, data, analysis, term = 1) {
  robust_table <- coef_test(
    model,
    vcov = "CR2",
    cluster = data$Study,
    test = "Satterthwaite"
  )

  df_column <- intersect(c("df_Satt", "df"), names(robust_table))[1]
  p_column <- intersect(c("p_Satt", "p"), names(robust_table))[1]

  if (length(df_column) == 0 || length(p_column) == 0) {
    stop("Could not identify the CR2 df or p-value column.")
  }

  beta <- as.numeric(robust_table$beta[term])
  standard_error <- as.numeric(robust_table$SE[term])
  degrees_freedom <- as.numeric(robust_table[[df_column]][term])
  p_value <- as.numeric(robust_table[[p_column]][term])
  t_value <- beta / standard_error
  critical_t <- qt(0.975, df = degrees_freedom)

  tibble(
    analysis = analysis,
    inference = "CR2 study-clustered, Satterthwaite df",
    beta = beta,
    SE = standard_error,
    statistic = t_value,
    df = degrees_freedom,
    p = p_value,
    OR = exp(beta),
    CI_lower = exp(beta - critical_t * standard_error),
    CI_upper = exp(beta + critical_t * standard_error)
  )
}

# Prediction intervals describe the expected distribution of a true effect
# in a future comparable LLM-clinician comparison. They are derived from the
# underlying REML model, while CR2 remains the primary method for inference
# about the pooled mean. For a future comparison in a new study, both random-
# effect variance components are included.
extract_prediction_interval <- function(model, analysis, term = 1) {
  beta <- as.numeric(coef(model)[term])
  se_model <- sqrt(as.numeric(vcov(model)[term, term]))
  tau2_total <- sum(model$sigma2)
  margin <- qnorm(0.975) * sqrt(se_model^2 + tau2_total)

  tibble(
    analysis = analysis,
    PI_lower = exp(beta - margin),
    PI_upper = exp(beta + margin),
    tau2_study = model$sigma2[1],
    tau2_within_study = model$sigma2[2],
    tau2_total = tau2_total,
    PI_target = "Future comparison in a new study"
  )
}

# -------------------- 4. Overall, expert, non-expert --------------------
expert_data <- analysis_data %>% filter(subgroup == "Experts")
nonexpert_data <- analysis_data %>% filter(subgroup == "Non-experts")

overall_model <- fit_three_level(analysis_data)
expert_model <- fit_three_level(expert_data)
nonexpert_model <- fit_three_level(nonexpert_data)

overall_conventional <- extract_conventional(overall_model, "Overall")
overall_cr2 <- extract_cr2(overall_model, analysis_data, "Overall")
expert_conventional <- extract_conventional(expert_model, "Experts")
expert_cr2 <- extract_cr2(expert_model, expert_data, "Experts")
nonexpert_conventional <- extract_conventional(nonexpert_model, "Non-experts")
nonexpert_cr2 <- extract_cr2(
  nonexpert_model, nonexpert_data, "Non-experts"
)

main_results <- bind_rows(
  overall_conventional,
  overall_cr2,
  expert_conventional,
  expert_cr2,
  nonexpert_conventional,
  nonexpert_cr2
)

prediction_results <- bind_rows(
  extract_prediction_interval(overall_model, "Overall"),
  extract_prediction_interval(expert_model, "Experts"),
  extract_prediction_interval(nonexpert_model, "Non-experts")
)

main_results <- main_results %>%
  left_join(prediction_results, by = "analysis")

write.csv(
  main_results,
  file.path(output_dir, "CR2_main_results.csv"),
  row.names = FALSE
)

write.csv(
  prediction_results,
  file.path(output_dir, "Prediction_intervals_overall_experts_nonexperts.csv"),
  row.names = FALSE
)

# -------------------- 5. Expert vs non-expert contrast --------------------
# Experts are the reference group. The subgroupNon-experts coefficient
# is the one-degree-of-freedom contrast between the two subgroups.

moderator_model <- fit_three_level(
  analysis_data,
  moderators = ~ subgroup
)

moderator_conventional <- extract_conventional(
  moderator_model,
  "Non-experts vs Experts",
  term = 2
)

moderator_cr2 <- extract_cr2(
  moderator_model,
  analysis_data,
  "Non-experts vs Experts",
  term = 2
)

moderator_results <- bind_rows(
  moderator_conventional,
  moderator_cr2
) %>%
  mutate(
    conventional_QM = as.numeric(moderator_model$QM),
    conventional_QM_df = as.numeric(moderator_model$QMdf[1]),
    conventional_QM_p = as.numeric(moderator_model$QMp)
  )

write.csv(
  moderator_results,
  file.path(output_dir, "CR2_subgroup_difference_results.csv"),
  row.names = FALSE
)

format_estimate <- function(estimate, lower, upper) {
  sprintf("%.3f (%.3f-%.3f)", estimate, lower, upper)
}

format_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.4f", p))
}

article_id <- function(x) sub("_exp[0-9]+$", "", x)

supplementary_table_14a <- tibble(
  Analysis = c(
    "Overall LLM vs clinicians",
    "LLM vs domain-matched experts",
    "LLM vs non-experts",
    "Non-experts vs experts"
  ),
  Articles = c(
    n_distinct(article_id(analysis_data$Study)),
    n_distinct(article_id(expert_data$Study)),
    n_distinct(article_id(nonexpert_data$Study)),
    n_distinct(article_id(analysis_data$Study))
  ),
  `Analytic study clusters` = c(
    n_distinct(analysis_data$Study),
    n_distinct(expert_data$Study),
    n_distinct(nonexpert_data$Study),
    n_distinct(analysis_data$Study)
  ),
  `Comparison pairs` = c(
    nrow(analysis_data), nrow(expert_data),
    nrow(nonexpert_data), nrow(analysis_data)
  ),
  `Effect measure` = c("OR", "OR", "OR", "Ratio of ORs"),
  `Conventional estimate (95% CI)` = c(
    format_estimate(overall_conventional$OR, overall_conventional$CI_lower,
                    overall_conventional$CI_upper),
    format_estimate(expert_conventional$OR, expert_conventional$CI_lower,
                    expert_conventional$CI_upper),
    format_estimate(nonexpert_conventional$OR,
                    nonexpert_conventional$CI_lower,
                    nonexpert_conventional$CI_upper),
    format_estimate(moderator_conventional$OR,
                    moderator_conventional$CI_lower,
                    moderator_conventional$CI_upper)
  ),
  `Conventional p` = c(
    format_p(overall_conventional$p), format_p(expert_conventional$p),
    format_p(nonexpert_conventional$p), format_p(moderator_conventional$p)
  ),
  `CR2 estimate (95% CI)` = c(
    format_estimate(overall_cr2$OR, overall_cr2$CI_lower,
                    overall_cr2$CI_upper),
    format_estimate(expert_cr2$OR, expert_cr2$CI_lower,
                    expert_cr2$CI_upper),
    format_estimate(nonexpert_cr2$OR, nonexpert_cr2$CI_lower,
                    nonexpert_cr2$CI_upper),
    format_estimate(moderator_cr2$OR, moderator_cr2$CI_lower,
                    moderator_cr2$CI_upper)
  ),
  `95% prediction interval` = c(
    sprintf("%.3f-%.3f", prediction_results$PI_lower[1],
            prediction_results$PI_upper[1]),
    sprintf("%.3f-%.3f", prediction_results$PI_lower[2],
            prediction_results$PI_upper[2]),
    sprintf("%.3f-%.3f", prediction_results$PI_lower[3],
            prediction_results$PI_upper[3]),
    "Not applicable"
  ),
  `CR2 t` = sprintf(
    "%.2f",
    c(overall_cr2$statistic, expert_cr2$statistic,
      nonexpert_cr2$statistic, moderator_cr2$statistic)
  ),
  `Satterthwaite df` = sprintf(
    "%.2f",
    c(overall_cr2$df, expert_cr2$df,
      nonexpert_cr2$df, moderator_cr2$df)
  ),
  `CR2 p` = c(
    format_p(overall_cr2$p), format_p(expert_cr2$p),
    format_p(nonexpert_cr2$p), format_p(moderator_cr2$p)
  )
)

table_14a_file <- file.path(
  output_dir, "Supplementary_Table_14A_CR2_with_prediction_intervals.csv"
)
write.csv(
  supplementary_table_14a, table_14a_file,
  row.names = FALSE, fileEncoding = "UTF-8"
)

# -------------------- 6. Figure 5 with subgroup prediction intervals -------
calculate_total_i2 <- function(model, data) {
  W <- diag(1 / data$var_logOR)
  X <- model.matrix(model)
  P <- W - W %*% X %*%
    solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling_component <- (model$k - model$p) / sum(diag(P))
  100 * sum(model$sigma2) /
    (sum(model$sigma2) + sampling_component)
}

plot_subgroup_with_pi <- function(model, data, cr2_result, pi_result,
                                  group_name, xlim = c(-17, 10)) {
  slab_full <- paste(data$Study, data$Model, sep = ": ")
  slab_short <- ifelse(
    nchar(slab_full) > 31,
    paste0(strtrim(slab_full, 28), "..."),
    slab_full
  )

  forest(
    model,
    xlim = xlim,
    alim = log(c(0.03, 10)),
    ylim = c(-8, nrow(data) + 3),
    at = log(c(0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)),
    atransf = exp,
    slab = slab_short,
    ilab = cbind(
      paste0(data$llm_events, "/", data$llm_total),
      paste0(data$human_events, "/", data$human_total)
    ),
    ilab.xpos = c(-10.5, -7.3),
    ilab.pos = 2,
    xlab = "Odds Ratio",
    header = c("Study / Model", "OR [95% CI]"),
    showweights = TRUE,
    refline = 0,
    addfit = FALSE,
    cex = 0.76,
    digits = 3
  )

  # CR2 confidence interval for the pooled mean (diamond).
  addpoly(
    x = as.numeric(cr2_result$beta),
    ci.lb = log(as.numeric(cr2_result$CI_lower)),
    ci.ub = log(as.numeric(cr2_result$CI_upper)),
    rows = -1,
    atransf = exp,
    mlab = paste0("CR2 Model (", group_name, ")"),
    annotate = TRUE,
    digits = 3,
    col = "black",
    border = "black",
    cex = 0.76
  )

  # Prediction interval for a true effect in a future comparison/new study.
  segments(
    log(pi_result$PI_lower), -2.15,
    log(pi_result$PI_upper), -2.15,
    lwd = 4.2,
    col = "#2C7FB8"
  )
  segments(
    log(pi_result$PI_lower), -2.38,
    log(pi_result$PI_lower), -1.92,
    lwd = 1.5,
    col = "#2C7FB8"
  )
  segments(
    log(pi_result$PI_upper), -2.38,
    log(pi_result$PI_upper), -1.92,
    lwd = 1.5,
    col = "#2C7FB8"
  )
  text(
    xlim[1], -2.15,
    paste0(
      "95% prediction interval: ",
      sprintf("%.3f", pi_result$PI_lower),
      " to ",
      sprintf("%.3f", pi_result$PI_upper)
    ),
    pos = 4,
    cex = 0.73,
    col = "#2C7FB8",
    font = 2
  )

  text(
    c(-10.5, -7.3), nrow(data) + 2,
    c("LLM Events/Total", "Clinician Events/Total"),
    cex = 0.76,
    font = 2
  )

  i2 <- calculate_total_i2(model, data)
  text(
    xlim[1], -3.35,
    paste0(
      "Heterogeneity: Q = ", round(model$QE, 2),
      ", df = ", model$k - model$p,
      ", p = ", format.pval(model$QEp, digits = 3),
      "; I\u00b2 = ", round(i2, 1), "%"
    ),
    pos = 4,
    cex = 0.73
  )
  text(
    xlim[1], -4.35,
    paste0(
      "Primary CR2 inference: OR = ", sprintf("%.3f", cr2_result$OR),
      " [", sprintf("%.3f", cr2_result$CI_lower),
      ", ", sprintf("%.3f", cr2_result$CI_upper), "]",
      ", t = ", sprintf("%.2f", cr2_result$statistic),
      ", df = ", sprintf("%.2f", cr2_result$df),
      ", p = ", format.pval(cr2_result$p, digits = 4)
    ),
    pos = 4,
    cex = 0.73
  )
  text(
    xlim[1], -5.35,
    paste0(
      "Prediction variance: tau\u00b2 study = ",
      sprintf("%.3f", pi_result$tau2_study),
      "; tau\u00b2 within study = ",
      sprintf("%.3f", pi_result$tau2_within_study)
    ),
    pos = 4,
    cex = 0.70
  )
}

figure5_file <- file.path(output_dir, "Figure5_CR2_with_prediction_intervals_600dpi.png")

png(
  filename = figure5_file,
  width = 12,
  height = 14,
  units = "in",
  res = 600,
  type = "cairo-png"
)

par(
  mfrow = c(2, 1),
  mar = c(4, 4, 3, 2),
  oma = c(3.5, 2, 2, 2),
  family = "Arial"
)

plot_subgroup_with_pi(
  expert_model, expert_data, expert_cr2,
  prediction_results %>% filter(analysis == "Experts"),
  "Experts (Domain-Matched)"
)

plot_subgroup_with_pi(
  nonexpert_model, nonexpert_data, nonexpert_cr2,
  prediction_results %>% filter(analysis == "Non-experts"),
  "Non-experts (Domain-Mismatched)"
)

mtext(
  "Subgroup Analysis by Physician Expertise",
  outer = TRUE, side = 3, line = 0.5, cex = 1.2, font = 2
)

mtext(
  paste0(
    "Expertise-group difference (primary CR2): ratio of ORs = ",
    sprintf("%.3f", moderator_cr2$OR),
    " [", sprintf("%.3f", moderator_cr2$CI_lower),
    ", ", sprintf("%.3f", moderator_cr2$CI_upper), "]",
    ", t = ", sprintf("%.2f", moderator_cr2$statistic),
    ", df = ", sprintf("%.2f", moderator_cr2$df),
    ", p = ", format.pval(moderator_cr2$p, digits = 4)
  ),
  outer = TRUE, side = 1, line = 0, adj = 0, cex = 0.76
)

dev.off()

# Some Windows PNG readers ignore the resolution argument written by the
# Cairo device. Re-write the density metadata through an ASCII temporary path
# without resampling the 7200 x 8400 pixel image.
density_temp <- file.path(tempdir(), "figure5_prediction_intervals_600dpi.png")
file.copy(figure5_file, density_temp, overwrite = TRUE)
density_image <- image_read(density_temp)
image_write(
  density_image,
  path = density_temp,
  format = "png",
  density = "600x600"
)
file.copy(density_temp, figure5_file, overwrite = TRUE)

# Keep the source-analysis folder and manuscript figure folder synchronized.
source_figure_copy <- file.path(
  track_c_dir, "亚组分析_按医生背景",
  "Figure5_CR2_with_prediction_intervals_600dpi.png"
)
file.copy(figure5_file, source_figure_copy, overwrite = TRUE)
file.copy(
  table_14a_file,
  file.path(track_c_dir, "亚组分析_按医生背景",
            "Supplementary_Table_14A_CR2_with_prediction_intervals.csv"),
  overwrite = TRUE
)
file.copy(
  file.path(output_dir, "Prediction_intervals_overall_experts_nonexperts.csv"),
  file.path(track_c_dir, "亚组分析_按医生背景",
            "Prediction_intervals_overall_experts_nonexperts.csv"),
  overwrite = TRUE
)

manuscript_figure_dir <- file.path(
  project_dir, "写作", "修改2",
  "A systematic review and meta-analysis of the Diagnostic Performance of Large Language Models in Rare Diseases",
  "Figures"
)
dir.create(manuscript_figure_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(
  figure5_file,
  file.path(manuscript_figure_dir, "Figure5.png"),
  overwrite = TRUE
)

# -------------------- 6. Human-readable report --------------------
report_file <- file.path(output_dir, "CR2_unified_analysis_report.txt")

sink(report_file)

cat("UNIFIED CR2 ANALYSIS: LLMs VS CLINICIANS\n")
cat("=========================================\n\n")
cat("Input file:", data_file, "\n")
cat("Top-1 comparison pairs:", nrow(analysis_data), "\n")
cat("Overall analytic study clusters:",
    n_distinct(analysis_data$Study), "\n")
cat("Expert comparisons:", nrow(expert_data), "in",
    n_distinct(expert_data$Study), "analytic study clusters\n")
cat("Non-expert comparisons:", nrow(nonexpert_data), "in",
    n_distinct(nonexpert_data$Study), "study clusters\n\n")

cat("OR definition: OR > 1 favors the LLM; OR < 1 favors clinicians.\n")
cat("CR2 clustering variable: Study\n")
cat("Small-sample test: Satterthwaite\n\n")

cat("MAIN RESULTS\n")
cat("------------\n")
print(main_results, n = Inf, width = Inf)

cat("\nEXPERT VS NON-EXPERT MODERATOR CONTRAST\n")
cat("---------------------------------------\n")
cat("Conventional moderator test: QM =",
    round(moderator_model$QM, 6),
    ", df =", moderator_model$QMdf[1],
    ", p =", format.pval(moderator_model$QMp, digits = 6), "\n\n")
print(moderator_results, n = Inf, width = Inf)

cat("\nFULL MODEL SUMMARIES\n")
cat("====================\n\n")

cat("OVERALL MODEL\n")
print(summary(overall_model))
cat("\nOVERALL CR2\n")
print(coef_test(
  overall_model,
  vcov = "CR2",
  cluster = analysis_data$Study,
  test = "Satterthwaite"
))

cat("\nEXPERT MODEL\n")
print(summary(expert_model))
cat("\nEXPERT CR2\n")
print(coef_test(
  expert_model,
  vcov = "CR2",
  cluster = expert_data$Study,
  test = "Satterthwaite"
))

cat("\nNON-EXPERT MODEL\n")
print(summary(nonexpert_model))
cat("\nNON-EXPERT CR2\n")
print(coef_test(
  nonexpert_model,
  vcov = "CR2",
  cluster = nonexpert_data$Study,
  test = "Satterthwaite"
))

cat("\nMODERATOR MODEL\n")
print(summary(moderator_model))
cat("\nMODERATOR CR2\n")
print(coef_test(
  moderator_model,
  vcov = "CR2",
  cluster = analysis_data$Study,
  test = "Satterthwaite"
))

cat("\nSESSION INFORMATION\n")
print(sessionInfo())

sink()

cat("CR2 analysis completed. Output directory:\n", output_dir, "\n")
cat("Figure 5 with prediction intervals:\n", figure5_file, "\n")
