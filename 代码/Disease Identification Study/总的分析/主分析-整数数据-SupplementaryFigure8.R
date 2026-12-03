# ============================================================
# Primary Top-1 analysis after converting Events to integers
# Output: Supplementary Figure 8 and numerical model results
#
# Primary prompt rule (independent of observed performance):
#   - Only reported prompt
#   - Prompt 1 (Zelin 2024 standard/basic prompt)
#   - Approach 1 (Abdullahi 2023 primary approach)
# Other eligible prompt/configuration results are reserved for the
# all-configurations sensitivity analysis.
# ============================================================

options(stringsAsFactors = FALSE)
if (.Platform$OS.type == "windows") {
  try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  )
}

library(readxl)
library(dplyr)
library(metafor)

if (.Platform$OS.type == "windows") {
  windowsFonts(Arial = windowsFont("Arial"))
}

main_dir <- "C:/Users/xc/OneDrive/桌面/科研/数字医学Meta分析/写作/meta分析/鉴别诊断排名研究"
data_file <- file.path(main_dir, "率的效应量提取-好的一版.xlsx")
output_dir <- file.path(main_dir, "轨道B结果-全部", "整数数据结果", "主分析")

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

df_raw <- read_excel(data_file, sheet = "Sheet1")

required_columns <- c(
  "Study", "Model", "PromptConfig", "Total", "Events",
  "Accuracy Rate Type", "Risk Level"
)
missing_columns <- setdiff(required_columns, names(df_raw))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

primary_prompt_labels <- c(
  "Only reported prompt",
  "Prompt 1",
  "Approach 1"
)

df_primary <- df_raw %>%
  transmute(
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    PromptConfig = trimws(as.character(PromptConfig)),
    Total = as.numeric(Total),
    Events = as.numeric(Events),
    AccType = trimws(as.character(`Accuracy Rate Type`)),
    RiskLevel = trimws(as.character(`Risk Level`))
  ) %>%
  mutate(
    PromptConfig = if_else(
      is.na(PromptConfig) | PromptConfig == "",
      "Only reported prompt",
      PromptConfig
    )
  ) %>%
  filter(
    AccType == "Top-1 Accuracy",
    PromptConfig %in% primary_prompt_labels
  )

if (anyNA(df_primary[c("Study", "Model", "Total", "Events")])) {
  stop("Missing Study, Model, Total, or Events values were found.")
}
if (any(df_primary$Events != round(df_primary$Events))) {
  stop("Non-integer Events remain in the primary Top-1 dataset.")
}
if (any(df_primary$Total <= 0) ||
    any(df_primary$Events < 0) ||
    any(df_primary$Events > df_primary$Total)) {
  stop("Invalid Events or Total values were found.")
}

cat("Primary studies:", n_distinct(df_primary$Study), "\n")
cat("Primary effect sizes:", nrow(df_primary), "\n")
cat("Prompt labels:", paste(sort(unique(df_primary$PromptConfig)), collapse = "; "), "\n")

if (n_distinct(df_primary$Study) != 40 || nrow(df_primary) != 193) {
  warning(
    "Expected 40 studies and 193 effect sizes under the primary prompt rule; ",
    "found ", n_distinct(df_primary$Study), " studies and ", nrow(df_primary),
    " effect sizes. Review PromptConfig labels before interpretation."
  )
}

# Retain the transformation and continuity-correction convention used in the
# existing Track B code so that the integer-data update is the only change.
dat <- df_primary %>%
  mutate(
    study_id = factor(Study),
    configuration_id = factor(
      paste(Study, Model, PromptConfig, sep = "__")
    ),
    events_adj = Events + 0.5,
    total_adj = Total + 1,
    p_adj = events_adj / total_adj,
    logit_p = log(p_adj / (1 - p_adj)),
    var_logit = 1 / events_adj + 1 / (total_adj - events_adj),
    study_label = paste(Study, Model, sep = ": ")
  ) %>%
  arrange(study_id, Model)

res <- rma.mv(
  yi = logit_p,
  V = var_logit,
  random = ~ 1 | study_id / configuration_id,
  data = dat,
  method = "REML",
  slab = study_label
)

pred <- predict(res, transf = transf.ilogit)

# 95% prediction interval for a future LLM-study observation. The
# predictive variance includes uncertainty in the pooled mean together
# with both random-effect variance components from the three-level model.
prediction_margin <- qnorm(0.975) * sqrt(
  as.numeric(vcov(res)[1, 1]) + sum(res$sigma2)
)
pi_lower <- transf.ilogit(as.numeric(coef(res)[1]) - prediction_margin)
pi_upper <- transf.ilogit(as.numeric(coef(res)[1]) + prediction_margin)

# Three-level I-squared decomposition.
W <- diag(1 / dat$var_logit)
X <- model.matrix(res)
P <- W - W %*% X %*%
  solve(t(X) %*% W %*% X) %*%
  t(X) %*% W

sampling_component <- (res$k - res$p) / sum(diag(P))
total_variance <- sum(res$sigma2) + sampling_component
I2_between <- res$sigma2[1] / total_variance * 100
I2_within <- res$sigma2[2] / total_variance * 100
I2_sampling <- sampling_component / total_variance * 100
I2_total <- I2_between + I2_within

summary_table <- data.frame(
  Analysis = "Primary standard-prompt Top-1 analysis",
  Studies = n_distinct(dat$Study),
  EffectSizes = nrow(dat),
  PooledAccuracy = as.numeric(pred$pred),
  CI_lower = as.numeric(pred$ci.lb),
  CI_upper = as.numeric(pred$ci.ub),
  PI_lower = pi_lower,
  PI_upper = pi_upper,
  tau2_between = res$sigma2[1],
  tau2_within = res$sigma2[2],
  tau2_total = sum(res$sigma2),
  I2_between = I2_between,
  I2_within = I2_within,
  I2_sampling = I2_sampling,
  I2_total = I2_total
)

write.csv(
  summary_table,
  file.path(output_dir, "primary_integer_top1_summary.csv"),
  row.names = FALSE
)

write.csv(
  df_primary,
  file.path(output_dir, "primary_integer_top1_data_audit.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "primary_integer_top1_model.txt"))
cat("Primary Top-1 analysis after integer conversion\n")
cat("===============================================\n\n")
cat("Studies:", n_distinct(dat$Study), "\n")
cat("Effect sizes:", nrow(dat), "\n\n")
print(summary(res))
cat("\nBack-transformed pooled result:\n")
cat(sprintf(
  "Pooled Top-1 accuracy: %.1f%% (95%% CI %.1f%%-%.1f%%)\n",
  100 * pred$pred, 100 * pred$ci.lb, 100 * pred$ci.ub
))
cat(sprintf(
  "95%% prediction interval: %.1f%%-%.1f%%\n",
  100 * pi_lower, 100 * pi_upper
))
cat(sprintf("Between-study I2: %.1f%%\n", I2_between))
cat(sprintf("Within-study I2: %.1f%%\n", I2_within))
cat(sprintf("Sampling-error component: %.1f%%\n", I2_sampling))
cat(sprintf("Total I2: %.1f%%\n", I2_total))
sink()

# Supplementary Figure 8. The overall-effect P value is intentionally omitted
# because 50% is not a meaningful chance benchmark for open-ended diagnosis.
figure_height <- min(32, 0.145 * nrow(dat) + 5)
png(
  file.path(output_dir, "Supplementary_Figure_8.png"),
  width = 11,
  height = figure_height,
  units = "in",
  res = 600,
  family = "Arial"
)

# The lower panel presents the pooled estimate, its confidence interval,
# and the prediction interval on a clean 0-100% scale. Keeping the PI in a
# dedicated panel prevents it from becoming illegible among 193 rows.
layout(matrix(c(1, 2), nrow = 2), heights = c(12, 1.35))

par(mar = c(3, 4, 3, 2), cex.lab = 0.9, cex.axis = 0.75)
forest(
  res,
  transf = transf.ilogit,
  xlab = "Top-1 Accuracy (95% CI)",
  header = "Study / Model",
  cex = 0.55,
  ylim = c(-3, nrow(dat) + 4),
  mlab = "Pooled estimate",
  digits = 3
)

usr <- par("usr")
x_left <- usr[1]
y_bottom <- usr[3]
y_range <- diff(usr[3:4])
y1 <- y_bottom - 0.10 * y_range / 20
y2 <- y1 - 0.15 * y_range / 20

heterogeneity_text <- paste0(
  "Q = ", round(res$QE, 2),
  ", df = ", res$k - res$p,
  ", p = ", format.pval(res$QEp, digits = 3)
)
i2_text <- paste0(
  "I²_total = ", round(I2_total, 1),
  "%, I²_between = ", round(I2_between, 1),
  "%, I²_within = ", round(I2_within, 1), "%"
)

text(
  x = x_left, y = y1, labels = heterogeneity_text,
  pos = 4, cex = 0.65, xpd = NA, family = "Arial"
)
text(
  x = x_left, y = y2, labels = i2_text,
  pos = 4, cex = 0.65, xpd = NA, family = "Arial"
)

par(mar = c(4.2, 4, 1.0, 2))
plot(
  NA,
  xlim = c(0, 1), ylim = c(0.55, 1.45),
  xaxs = "i", yaxs = "i", yaxt = "n",
  xlab = "Top-1 accuracy",
  ylab = "",
  xaxt = "n",
  bty = "n"
)
axis(
  1,
  at = seq(0, 1, by = 0.2),
  labels = paste0(seq(0, 100, by = 20), "%"),
  cex.axis = 0.78
)
abline(v = seq(0, 1, by = 0.2), col = "#E6E6E6", lwd = 0.7)

# Prediction interval: thick grey line with end caps.
segments(pi_lower, 1, pi_upper, 1, col = "#666666", lwd = 4)
segments(pi_lower, 0.88, pi_lower, 1.12, col = "#666666", lwd = 1.3)
segments(pi_upper, 0.88, pi_upper, 1.12, col = "#666666", lwd = 1.3)

# Confidence interval and pooled point estimate.
segments(pred$ci.lb, 1, pred$ci.ub, 1, col = "#2166AC", lwd = 7)
points(pred$pred, 1, pch = 18, cex = 1.55, col = "#B2182B")

mtext(
  "Overall pooled estimate and 95% prediction interval",
  side = 3, line = -0.15, adj = 0, cex = 0.82, font = 2
)
text(
  0.5, 1.34,
  sprintf(
    "Pooled accuracy %.1f%% (95%% CI %.1f%%-%.1f%%); 95%% PI %.1f%%-%.1f%%",
    100 * pred$pred, 100 * pred$ci.lb, 100 * pred$ci.ub,
    100 * pi_lower, 100 * pi_upper
  ),
  cex = 0.76, family = "Arial"
)
dev.off()

# Submission-ready multi-page panels. These retain Supplementary Figure 8
# as one figure while allowing the 193 rows to be printed at a readable size.
# Every panel is exported at 600 dpi and repeats the column headings.
panel_indices <- split(
  seq_len(nrow(dat)),
  cut(seq_len(nrow(dat)), breaks = 4, labels = FALSE)
)
panel_letters <- LETTERS[seq_along(panel_indices)]

for (panel_number in seq_along(panel_indices)) {
  idx <- panel_indices[[panel_number]]
  is_last <- panel_number == length(panel_indices)
  panel_height <- if (is_last) 11 else 9

  png(
    file.path(
      output_dir,
      paste0("Supplementary_Figure_8_Panel_",
             panel_letters[panel_number], ".png")
    ),
    width = 11,
    height = panel_height,
    units = "in",
    res = 600,
    family = "Arial"
  )

  if (is_last) {
    layout(matrix(c(1, 2), nrow = 2), heights = c(8.2, 2.1))
  }

  par(mar = c(4.2, 4, 3.1, 2), cex.lab = 0.9, cex.axis = 0.78)
  forest(
    x = dat$logit_p[idx],
    vi = dat$var_logit[idx],
    slab = dat$study_label[idx],
    transf = transf.ilogit,
    xlab = "Top-1 Accuracy (95% CI)",
    header = c("Study / Model", "Estimate [95% CI]"),
    cex = 0.68,
    ylim = c(-2, length(idx) + 4),
    digits = 3,
    refline = NA
  )
  title(
    main = paste0(
      "Supplementary Figure 8",
      panel_letters[panel_number],
      if (panel_number > 1) " (continued)" else ""
    ),
    adj = 0,
    line = 1.35,
    cex.main = 0.95
  )

  if (is_last) {
    par(mar = c(4.2, 4, 1.2, 2))
    plot(
      NA,
      xlim = c(0, 1), ylim = c(0.45, 1.55),
      xaxs = "i", yaxs = "i", yaxt = "n",
      xlab = "Top-1 accuracy", ylab = "", xaxt = "n", bty = "n"
    )
    axis(
      1,
      at = seq(0, 1, by = 0.2),
      labels = paste0(seq(0, 100, by = 20), "%"),
      cex.axis = 0.82
    )
    abline(v = seq(0, 1, by = 0.2), col = "#E6E6E6", lwd = 0.7)
    segments(pi_lower, 1, pi_upper, 1, col = "#666666", lwd = 4)
    segments(pi_lower, 0.87, pi_lower, 1.13, col = "#666666", lwd = 1.3)
    segments(pi_upper, 0.87, pi_upper, 1.13, col = "#666666", lwd = 1.3)
    segments(pred$ci.lb, 1, pred$ci.ub, 1, col = "#2166AC", lwd = 7)
    points(pred$pred, 1, pch = 18, cex = 1.6, col = "#B2182B")
    mtext(
      "Overall pooled estimate and 95% prediction interval",
      side = 3, line = 0.1, adj = 0, cex = 0.88, font = 2
    )
    text(
      0.5, 1.42,
      sprintf(
        "Pooled accuracy %.1f%% (95%% CI %.1f%%-%.1f%%); 95%% PI %.1f%%-%.1f%%",
        100 * pred$pred, 100 * pred$ci.lb, 100 * pred$ci.ub,
        100 * pi_lower, 100 * pi_upper
      ),
      cex = 0.82, family = "Arial"
    )
    text(
      0.5, 0.58,
      sprintf(
        "Total I2 %.1f%% (between-study %.1f%%; within-study %.1f%%)",
        I2_total, I2_between, I2_within
      ),
      cex = 0.75, family = "Arial"
    )
  }

  dev.off()
}

results_paragraph <- sprintf(
  paste0(
    "Top-1 accuracy was synthesized from %d effect sizes across %d studies. ",
    "The pooled Top-1 accuracy was %.1f%% (95%% CI, %.1f%%-%.1f%%). ",
    "The 95%% prediction interval was %.1f%%-%.1f%%. ",
    "Heterogeneity was substantial (total I2=%.1f%%; between-study ",
    "I2=%.1f%%; within-study I2=%.1f%%)."
  ),
  nrow(dat), n_distinct(dat$Study),
  100 * pred$pred, 100 * pred$ci.lb, 100 * pred$ci.ub,
  100 * pi_lower, 100 * pi_upper,
  I2_total, I2_between, I2_within
)

writeLines(
  results_paragraph,
  file.path(output_dir, "ready_to_use_primary_results_paragraph.txt")
)

cat("\nPrimary integer-data analysis completed.\n")
cat("Output directory:\n", output_dir, "\n\n")
print(summary_table)
cat("\nReady-to-use Results paragraph:\n", results_paragraph, "\n")
