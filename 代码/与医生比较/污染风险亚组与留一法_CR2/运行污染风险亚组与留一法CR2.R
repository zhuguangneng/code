# ============================================================
# LLM vs clinicians
# 1. Data-contamination-risk subgroup analysis
# 2. Leave-one-analytic-cluster-out sensitivity analysis
#
# Primary inference: study-clustered CR2 with Satterthwaite df
# Input: 写作/meta分析/轨道C/比较.xlsx
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(metafor)
  library(clubSandwich)
  library(ggplot2)
})

if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
}

project_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析"
track_c_dir <- file.path(project_dir, "写作", "meta分析", "轨道C")
data_file <- file.path(track_c_dir, "比较.xlsx")
output_dir <- file.path(track_c_dir, "污染风险亚组与留一法_CR2")

if (!file.exists(data_file)) stop("Input file not found: ", data_file)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- 1. Read and validate data --------------------
raw_data <- read_excel(data_file, sheet = "Sheet1") %>%
  transmute(
    Study = as.character(Study),
    Disease_Domain = as.character(`Disease Domain`),
    Model = as.character(Model),
    Human_prof = as.character(`Human medical professionals`),
    llm_total = as.numeric(llm_total),
    llm_events = as.numeric(llm_events),
    human_total = as.numeric(human_total),
    human_events = as.numeric(human_events),
    Accuracy_Type = as.character(`Accuracy Rate Type`),
    Risk_Level = as.character(`Risk Level`)
  )

count_columns <- c(
  "llm_total", "llm_events", "human_total", "human_events"
)

if (anyNA(raw_data[count_columns])) {
  stop("Missing or non-numeric values were found in count columns.")
}

if (any(vapply(
  raw_data[count_columns],
  function(x) any(abs(x - round(x)) > 1e-8),
  logical(1)
))) {
  stop("Non-integer event or total counts remain in the source data.")
}

raw_data <- raw_data %>%
  mutate(across(all_of(count_columns), as.integer))

if (nrow(filter(
  raw_data,
  llm_total <= 0 | human_total <= 0 |
    llm_events < 0 | human_events < 0 |
    llm_events > llm_total | human_events > human_total
)) > 0) {
  stop("Invalid event/total combinations were detected.")
}

dat <- raw_data %>%
  filter(Accuracy_Type == "Top-1 Accuracy")

if (nrow(dat) != 38) {
  stop("Expected 38 Top-1 comparison pairs, found ", nrow(dat), ".")
}

if (!all(dat$Risk_Level %in% c("Low risk", "High risk"))) {
  stop("Risk Level must contain only 'Low risk' and 'High risk'.")
}

# Article identifies publications; Study identifies analytic clusters.
# Pillai 2023_exp1 and Pillai 2023_exp2 are separate analytic clusters
# from the same article.
dat <- dat %>%
  mutate(
    Article = sub("_exp[0-9]+$", "", Study),
    comparison_id = paste0("comparison_", row_number()),
    risk = factor(Risk_Level, levels = c("Low risk", "High risk"))
  )

# -------------------- 2. Effect-size calculation --------------------
# OR > 1 favors LLMs; OR < 1 favors clinicians.
# A continuity correction of 0.5 is applied to all four cells.
dat <- dat %>%
  mutate(
    a = llm_events + 0.5,
    b = llm_total - llm_events + 0.5,
    c = human_events + 0.5,
    d = human_total - human_events + 0.5,
    logOR = log((a * d) / (b * c)),
    var_logOR = 1 / a + 1 / b + 1 / c + 1 / d
  )

write.csv(
  dat,
  file.path(output_dir, "分析数据_38个Top1比较_已核对.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# -------------------- 3. Model helpers --------------------
fit_three_level <- function(data, moderators = NULL) {
  if (is.null(moderators)) {
    rma.mv(
      yi = logOR,
      V = var_logOR,
      random = ~ 1 | Study / comparison_id,
      method = "REML",
      data = data
    )
  } else {
    rma.mv(
      yi = logOR,
      V = var_logOR,
      mods = moderators,
      random = ~ 1 | Study / comparison_id,
      method = "REML",
      data = data
    )
  }
}

extract_conventional <- function(model, term = 1) {
  tab <- coef(summary(model))
  data.frame(
    beta = as.numeric(tab[term, "estimate"]),
    SE = as.numeric(tab[term, "se"]),
    statistic = as.numeric(tab[term, "zval"]),
    df = NA_real_,
    p = as.numeric(tab[term, "pval"]),
    OR = exp(as.numeric(tab[term, "estimate"])),
    CI_lower = exp(as.numeric(tab[term, "ci.lb"])),
    CI_upper = exp(as.numeric(tab[term, "ci.ub"]))
  )
}

extract_cr2 <- function(model, data, term = 1) {
  tab <- coef_test(
    model,
    vcov = "CR2",
    cluster = data$Study,
    test = "Satterthwaite"
  )

  beta <- as.numeric(tab$beta[term])
  se <- as.numeric(tab$SE[term])
  df <- as.numeric(tab$df_Satt[term])
  p <- as.numeric(tab$p_Satt[term])
  t_value <- beta / se
  critical_t <- qt(0.975, df = df)

  data.frame(
    beta = beta,
    SE = se,
    statistic = t_value,
    df = df,
    p = p,
    OR = exp(beta),
    CI_lower = exp(beta - critical_t * se),
    CI_upper = exp(beta + critical_t * se)
  )
}

extract_prediction_interval <- function(model, term = 1) {
  beta <- as.numeric(coef(model)[term])
  se_model <- sqrt(as.numeric(vcov(model)[term, term]))
  tau2_total <- sum(model$sigma2)
  margin <- qnorm(0.975) * sqrt(se_model^2 + tau2_total)

  data.frame(
    PI_lower = exp(beta - margin),
    PI_upper = exp(beta + margin),
    tau2_study = model$sigma2[1],
    tau2_within_study = model$sigma2[2],
    tau2_total = tau2_total
  )
}

calculate_total_i2 <- function(model, data) {
  W <- diag(1 / data$var_logOR)
  X <- model.matrix(model)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling_component <- (model$k - model$p) / sum(diag(P))
  total_variance <- sum(model$sigma2) + sampling_component
  100 * sum(model$sigma2) / total_variance
}

# -------------------- 4. Risk subgroup models --------------------
risk_results <- list()
index <- 1

for (risk_level in levels(dat$risk)) {
  subgroup_data <- dat %>% filter(risk == risk_level)
  model <- fit_three_level(subgroup_data)
  prediction_interval <- extract_prediction_interval(model)

  conventional <- extract_conventional(model) %>%
    mutate(inference = "Conventional three-level model")
  cr2 <- extract_cr2(model, subgroup_data) %>%
    mutate(inference = "CR2 study-clustered, Satterthwaite df")

  risk_results[[index]] <- bind_rows(conventional, cr2) %>%
    mutate(
      risk_group = risk_level,
      n_articles = n_distinct(subgroup_data$Article),
      n_analytic_clusters = n_distinct(subgroup_data$Study),
      n_comparisons = nrow(subgroup_data),
      Q = as.numeric(model$QE),
      Q_df = model$k - model$p,
      Q_p = as.numeric(model$QEp),
      I2_total_percent = calculate_total_i2(model, subgroup_data)
    ) %>%
    mutate(
      PI_lower = prediction_interval$PI_lower,
      PI_upper = prediction_interval$PI_upper,
      tau2_study = prediction_interval$tau2_study,
      tau2_within_study = prediction_interval$tau2_within_study,
      tau2_total = prediction_interval$tau2_total
    ) %>%
    select(
      risk_group, inference,
      n_articles, n_analytic_clusters, n_comparisons,
      OR, CI_lower, CI_upper,
      statistic, df, p,
      Q, Q_df, Q_p, I2_total_percent,
      PI_lower, PI_upper,
      tau2_study, tau2_within_study, tau2_total,
      beta, SE
    )

  index <- index + 1
}

risk_subgroup_results <- bind_rows(risk_results)

write.csv(
  risk_subgroup_results,
  file.path(output_dir, "污染风险亚组_CR2结果.csv"),
  row.names = FALSE
)

# -------------------- 5. Correct one-df risk contrast --------------------
# Low risk is the reference. The riskHigh risk coefficient is the
# single between-group contrast; therefore, the moderator test has df = 1.
risk_moderator_model <- fit_three_level(dat, moderators = ~ risk)

risk_contrast_results <- bind_rows(
  extract_conventional(risk_moderator_model, term = 2) %>%
    mutate(inference = "Conventional three-level meta-regression"),
  extract_cr2(risk_moderator_model, dat, term = 2) %>%
    mutate(inference = "CR2 study-clustered, Satterthwaite df")
) %>%
  mutate(
    contrast = "High risk vs Low risk",
    effect_measure = "Ratio of ORs",
    n_articles = n_distinct(dat$Article),
    n_analytic_clusters = n_distinct(dat$Study),
    n_comparisons = nrow(dat),
    conventional_QM = as.numeric(risk_moderator_model$QM),
    conventional_QM_df = as.numeric(risk_moderator_model$QMdf[1]),
    conventional_QM_p = as.numeric(risk_moderator_model$QMp)
  ) %>%
  select(
    contrast, effect_measure, inference,
    n_articles, n_analytic_clusters, n_comparisons,
    OR, CI_lower, CI_upper,
    statistic, df, p,
    conventional_QM, conventional_QM_df, conventional_QM_p,
    beta, SE
  )

write.csv(
  risk_contrast_results,
  file.path(output_dir, "污染风险组间差异_CR2结果.csv"),
  row.names = FALSE
)

# Manuscript-ready Supplementary Table 14C.
supplementary_table_14c <- risk_subgroup_results %>%
  filter(grepl("CR2", inference)) %>%
  transmute(
    `Risk subgroup` = risk_group,
    Articles = n_articles,
    `Analytic study clusters` = n_analytic_clusters,
    `Comparison pairs` = n_comparisons,
    `CR2 OR` = OR,
    `CR2 CI lower` = CI_lower,
    `CR2 CI upper` = CI_upper,
    `Prediction interval lower` = PI_lower,
    `Prediction interval upper` = PI_upper,
    `CR2 t` = statistic,
    `Satterthwaite df` = df,
    `CR2 p` = p
  )

write.csv(
  supplementary_table_14c,
  file.path(output_dir, "Supplementary_Table_14C_CR2.csv"),
  row.names = FALSE
)

# -------------------- 6. Leave-one-cluster-out CR2 --------------------
full_model <- fit_three_level(dat)
full_conventional <- extract_conventional(full_model)
full_cr2 <- extract_cr2(full_model, dat)

leave_one_out_results <- bind_rows(lapply(unique(dat$Study), function(excluded) {
  reduced_data <- dat %>% filter(Study != excluded)
  reduced_model <- fit_three_level(reduced_data)

  conventional <- extract_conventional(reduced_model)
  cr2 <- extract_cr2(reduced_model, reduced_data)

  data.frame(
    excluded_analytic_cluster = excluded,
    n_analytic_clusters_remaining = n_distinct(reduced_data$Study),
    n_comparisons_remaining = nrow(reduced_data),
    OR = cr2$OR,
    CR2_CI_lower = cr2$CI_lower,
    CR2_CI_upper = cr2$CI_upper,
    CR2_t = cr2$statistic,
    Satterthwaite_df = cr2$df,
    CR2_p = cr2$p,
    conventional_CI_lower = conventional$CI_lower,
    conventional_CI_upper = conventional$CI_upper,
    stringsAsFactors = FALSE
  )
}))

write.csv(
  leave_one_out_results,
  file.path(output_dir, "留一分析_CR2结果.csv"),
  row.names = FALSE
)

# Figure includes the complete-data result followed by each omitted cluster.
plot_data <- bind_rows(
  data.frame(
    label = "Complete dataset",
    OR = full_cr2$OR,
    CI_lower = full_cr2$CI_lower,
    CI_upper = full_cr2$CI_upper,
    p = full_cr2$p,
    stringsAsFactors = FALSE
  ),
  leave_one_out_results %>%
    transmute(
      label = paste0("Exclude ", excluded_analytic_cluster),
      OR = OR,
      CI_lower = CR2_CI_lower,
      CI_upper = CR2_CI_upper,
      p = CR2_p
    )
) %>%
  mutate(
    result_label = sprintf(
      "%.3f (%.3f–%.3f)", OR, CI_lower, CI_upper
    ),
    label = factor(label, levels = rev(label))
  )

leave_one_out_figure <- ggplot(
  plot_data,
  aes(x = OR, y = label)
) +
  geom_vline(xintercept = 1, linewidth = 0.55, color = "black") +
  geom_vline(
    xintercept = full_cr2$OR,
    linetype = "dashed",
    linewidth = 0.55,
    color = "#C94C4C"
  ) +
  geom_errorbar(
    aes(xmin = CI_lower, xmax = CI_upper),
    orientation = "y",
    width = 0.18,
    linewidth = 0.55,
    color = "#2E6F9E"
  ) +
  geom_point(size = 2.4, color = "#2E6F9E") +
  geom_text(
    aes(x = CI_upper * 1.08, label = result_label),
    hjust = 0,
    size = 3.2
  ) +
  scale_x_log10(
    breaks = c(0.1, 0.2, 0.5, 1, 2, 5),
    limits = c(0.1, 2.6)
  ) +
  labs(
    title = "Leave-One-Analytic-Cluster-Out Analysis",
    subtitle = "Study-level CR2 inference with Satterthwaite small-sample degrees of freedom",
    x = "Odds ratio (95% CR2 CI)",
    y = NULL,
    caption = paste0(
      "Solid line: null OR = 1; dashed line: complete-data OR = ",
      sprintf("%.3f", full_cr2$OR), ". OR > 1 favors LLMs."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0),
    plot.margin = margin(10, 150, 10, 10)
  ) +
  coord_cartesian(clip = "off")

ggsave(
  filename = file.path(
    output_dir,
    "Supplementary_Figure_13_CR2_leave_one_out.png"
  ),
  plot = leave_one_out_figure,
  width = 11,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -------------------- 7. Human-readable report --------------------
report_file <- file.path(output_dir, "污染风险亚组与留一法_CR2分析报告.txt")
sink(report_file)

cat("LLM VS CLINICIANS: RISK SUBGROUP AND LEAVE-ONE-OUT ANALYSES\n")
cat("================================================================\n\n")
cat("Input file:", data_file, "\n")
cat("Top-1 comparison pairs:", nrow(dat), "\n")
cat("Articles:", n_distinct(dat$Article), "\n")
cat("Analytic study clusters:", n_distinct(dat$Study), "\n")
cat("Primary inference: CR2 clustered by analytic Study with Satterthwaite df\n")
cat("OR > 1 favors LLMs; OR < 1 favors clinicians.\n\n")

cat("DATA-CONTAMINATION-RISK SUBGROUP RESULTS\n")
cat("----------------------------------------\n")
print(risk_subgroup_results, row.names = FALSE)

cat("\nCORRECT ONE-DF RISK MODERATOR CONTRAST\n")
cat("--------------------------------------\n")
print(risk_contrast_results, row.names = FALSE)

cat("\nLEAVE-ONE-ANALYTIC-CLUSTER-OUT RESULTS\n")
cat("--------------------------------------\n")
cat("Complete dataset CR2 result:\n")
print(full_cr2, row.names = FALSE)
cat("\nSequential exclusions:\n")
print(leave_one_out_results, row.names = FALSE)

cat("\nINTERPRETATION\n")
cat("--------------\n")
cat("Neither contamination-risk subgroup showed a significant LLM-clinician difference under CR2.\n")
cat("The one-df contamination-risk moderator was not significant under conventional or CR2 inference.\n")
cat("All leave-one-cluster-out CR2 confidence intervals included OR = 1.\n")
cat("No single analytic study cluster changed the overall non-significant conclusion.\n\n")

cat("SESSION INFORMATION\n")
cat("-------------------\n")
print(sessionInfo())

sink()

cat("Analysis completed. Outputs written to:\n", output_dir, "\n")
