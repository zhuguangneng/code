# ================================================================
# Supplementary Figure 11
# LLM vs clinicians: 38 Top-1 comparisons with integer event counts
# Three-level random-effects model and analytic-cluster-level CR2
# ================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(metafor)
  library(clubSandwich)
  library(magick)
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
output_dir <- file.path(track_c_dir, "Supplementary_Figure_11_更新版")
manuscript_figure_dir <- file.path(
  project_dir,
  "写作", "修改2",
  "A systematic review and meta-analysis of the Diagnostic Performance of Large Language Models in Rare Diseases",
  "Figures"
)

if (!file.exists(data_file)) stop("Input file not found: ", data_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_figure_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- 1. Read and validate data --------------------
raw_data <- read_excel(data_file, sheet = "Sheet1") %>%
  rename(
    Study = Study,
    Model = Model,
    llm_total = llm_total,
    llm_events = llm_events,
    human_total = human_total,
    human_events = human_events,
    Accuracy_Type = `Accuracy Rate Type`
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

data <- raw_data %>%
  filter(Accuracy_Type == "Top-1 Accuracy") %>%
  mutate(
    across(all_of(count_columns), as.integer),
    comparison_id = paste0("comparison_", row_number())
  )

if (nrow(data) != 38) {
  stop("Expected 38 Top-1 comparison pairs, but found ", nrow(data), ".")
}

invalid_counts <- data %>%
  filter(
    llm_total <= 0 | human_total <= 0 |
      llm_events < 0 | human_events < 0 |
      llm_events > llm_total | human_events > human_total
  )

if (nrow(invalid_counts) > 0) {
  stop("Invalid event/total combinations were detected.")
}

# -------------------- 2. Effect sizes --------------------
# The continuity correction is applied to all four cells.
# OR > 1 favors LLMs; OR < 1 favors clinicians.
data <- data %>%
  mutate(
    a = llm_events + 0.5,
    b = llm_total - llm_events + 0.5,
    c = human_events + 0.5,
    d = human_total - human_events + 0.5,
    logOR = log((a * d) / (b * c)),
    var_logOR = 1 / a + 1 / b + 1 / c + 1 / d,
    SE = sqrt(var_logOR),
    OR = exp(logOR),
    CI_lower = exp(logOR - qnorm(0.975) * SE),
    CI_upper = exp(logOR + qnorm(0.975) * SE),
    study_model = paste0(Study, ": ", Model),
    llm_display = paste0(llm_events, "/", llm_total),
    human_display = paste0(human_events, "/", human_total)
  )

# -------------------- 3. Three-level model and CR2 --------------------
model <- rma.mv(
  yi = logOR,
  V = var_logOR,
  random = ~ 1 | Study / comparison_id,
  data = data,
  method = "REML"
)

conventional_beta <- as.numeric(coef(model)[1])
conventional_se <- as.numeric(model$se[1])
conventional_or <- exp(conventional_beta)
conventional_ci <- exp(
  conventional_beta + c(-1, 1) * qnorm(0.975) * conventional_se
)
conventional_p <- as.numeric(model$pval[1])

cr2_table <- coef_test(
  model,
  vcov = "CR2",
  cluster = data$Study,
  test = "Satterthwaite"
)

df_column <- intersect(c("df_Satt", "df"), names(cr2_table))[1]
p_column <- intersect(c("p_Satt", "p"), names(cr2_table))[1]
if (is.na(df_column) || is.na(p_column)) {
  stop("Could not identify CR2 Satterthwaite columns.")
}

cr2_beta <- as.numeric(cr2_table$beta[1])
cr2_se <- as.numeric(cr2_table$SE[1])
cr2_df <- as.numeric(cr2_table[[df_column]][1])
cr2_p <- as.numeric(cr2_table[[p_column]][1])
cr2_t <- cr2_beta / cr2_se
cr2_critical <- qt(0.975, df = cr2_df)
cr2_or <- exp(cr2_beta)
cr2_ci <- exp(cr2_beta + c(-1, 1) * cr2_critical * cr2_se)

data$weight <- as.numeric(weights(model))
data$weight_pct <- 100 * data$weight / sum(data$weight)

calculate_total_i2 <- function(model, analysis_data) {
  W <- diag(1 / analysis_data$var_logOR)
  X <- model.matrix(model)
  P <- W - W %*% X %*%
    solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling_component <- (model$k - model$p) / sum(diag(P))
  100 * sum(model$sigma2) /
    (sum(model$sigma2) + sampling_component)
}

total_i2 <- calculate_total_i2(model, data)

write.csv(
  data,
  file.path(output_dir, "Supplementary_Figure_11_plot_data_checked.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# -------------------- 4. Plot --------------------
plot_file <- file.path(
  output_dir,
  "Supplementary_Figure_11_updated_integer_counts_CR2_600dpi.png"
)

png(
  filename = plot_file,
  width = 8400,
  height = 10200,
  res = 600,
  type = "cairo-png"
)

op <- par(
  mar = c(6.0, 1.3, 4.2, 1.2),
  family = "Arial",
  xpd = NA
)

k <- nrow(data)
rows <- rev(seq_len(k))
plot_xlim <- c(-13.3, 5.6)
forest_left <- log(0.05)
forest_right <- log(12)

plot(
  NA,
  xlim = plot_xlim,
  ylim = c(-7.4, k + 4.4),
  xaxs = "i",
  yaxs = "i",
  axes = FALSE,
  xlab = "",
  ylab = ""
)

# Column positions on the log-OR plotting scale.
x_study <- -13.15
x_llm <- -7.15
x_human <- -5.25
x_weight <- -3.62
x_or_text <- 3.30

# Header and rules.
text(x_study, k + 2.65, "Study / Model", pos = 4, font = 2, cex = 0.88)
text(x_llm, k + 2.65, "LLM", font = 2, cex = 0.88)
text(x_llm, k + 1.83, "Events/Total", font = 2, cex = 0.82)
text(x_human, k + 2.65, "Clinician", font = 2, cex = 0.88)
text(x_human, k + 1.83, "Events/Total", font = 2, cex = 0.82)
text(x_weight, k + 2.25, "Weight", font = 2, cex = 0.86)
text(x_weight, k + 1.48, "(%)", font = 2, cex = 0.78)
text(x_or_text, k + 2.25, "OR [95% CI]", font = 2, cex = 0.88)
segments(plot_xlim[1], k + 1.05, plot_xlim[2], k + 1.05, lwd = 1.2)

# Correct null line: log(OR) = 0, corresponding to OR = 1.
abline(v = 0, lty = 2, col = "#666666", lwd = 1.3)

# Individual confidence intervals and estimates.
ci_log_lower <- log(data$CI_lower)
ci_log_upper <- log(data$CI_upper)
point_sizes <- 0.58 + 1.15 * sqrt(data$weight_pct / max(data$weight_pct))

for (i in seq_len(k)) {
  y <- rows[i]
  lower <- max(ci_log_lower[i], forest_left)
  upper <- min(ci_log_upper[i], forest_right)

  segments(lower, y, upper, y, col = "#3F3F3F", lwd = 1.05)
  segments(lower, y - 0.13, lower, y + 0.13, col = "#3F3F3F", lwd = 1.0)
  segments(upper, y - 0.13, upper, y + 0.13, col = "#3F3F3F", lwd = 1.0)

  if (ci_log_lower[i] < forest_left) {
    arrows(
      forest_left + 0.14, y, forest_left, y,
      length = 0.07, angle = 25, code = 2, lwd = 1.0
    )
  }
  if (ci_log_upper[i] > forest_right) {
    arrows(
      forest_right - 0.14, y, forest_right, y,
      length = 0.07, angle = 25, code = 2, lwd = 1.0
    )
  }

  points(
    data$logOR[i], y,
    pch = 15,
    cex = point_sizes[i],
    col = "#111111"
  )

  text(x_study, y, data$study_model[i], pos = 4, cex = 0.72)
  text(x_llm, y, data$llm_display[i], cex = 0.72)
  text(x_human, y, data$human_display[i], cex = 0.72)
  text(x_weight, y, sprintf("%.2f", data$weight_pct[i]), cex = 0.70)
  text(
    x_or_text, y,
    sprintf(
      "%.3f [%.3f, %.3f]",
      data$OR[i], data$CI_lower[i], data$CI_upper[i]
    ),
    cex = 0.70
  )
}

segments(plot_xlim[1], 0.42, plot_xlim[2], 0.42, lwd = 1.2)

draw_diamond <- function(center, lower, upper, y, color) {
  polygon(
    x = c(log(lower), log(center), log(upper), log(center)),
    y = c(y, y + 0.28, y, y - 0.28),
    col = color,
    border = color
  )
}

conv_y <- -1.00
cr2_y <- -2.50
draw_diamond(
  conventional_or, conventional_ci[1], conventional_ci[2],
  conv_y, "#333333"
)
draw_diamond(cr2_or, cr2_ci[1], cr2_ci[2], cr2_y, "#1F5A89")

text(x_study, conv_y, "Conventional three-level model", pos = 4,
     font = 2, cex = 0.76)
text(
  x_or_text, conv_y,
  sprintf(
    "%.3f [%.3f, %.3f]",
    conventional_or, conventional_ci[1], conventional_ci[2]
  ),
  cex = 0.72
)

text(x_study, cr2_y, "Primary CR2 inference", pos = 4,
     font = 2, col = "#1F5A89", cex = 0.76)
text(
  x_or_text, cr2_y,
  sprintf("%.3f [%.3f, %.3f]", cr2_or, cr2_ci[1], cr2_ci[2]),
  col = "#1F5A89", cex = 0.72
)

# Heterogeneity and inference notes.
q_text <- sprintf(
  "Heterogeneity: Q = %.2f, df = %d, p %s; total I² = %.1f%%",
  model$QE,
  model$k - model$p,
  ifelse(model$QEp < 0.001, "< 0.001", paste0("= ", sprintf("%.4f", model$QEp))),
  total_i2
)
tau_text <- sprintf(
  "Variance components: between-cluster τ² = %.3f; within-cluster τ² = %.3f",
  model$sigma2[1], model$sigma2[2]
)
conv_text <- sprintf(
  "Conventional inference: z = %.2f, p = %.4f",
  conventional_beta / conventional_se, conventional_p
)
cr2_text <- sprintf(
  "Primary CR2 inference: t = %.2f, df = %.2f, p = %.4f",
  cr2_t, cr2_df, cr2_p
)

text(x_study, -3.72, q_text, pos = 4, cex = 0.66)
text(x_study, -4.50, tau_text, pos = 4, cex = 0.66)
text(x_study, -5.28, conv_text, pos = 4, cex = 0.66)
text(x_study, -6.06, cr2_text, pos = 4, cex = 0.66,
     col = "#1F5A89")

# Log-scale OR axis.
axis_ticks <- c(0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)
axis(
  side = 1,
  at = log(axis_ticks),
  labels = format(axis_ticks, trim = TRUE, scientific = FALSE),
  line = 0.4,
  cex.axis = 0.78,
  tck = -0.012
)
mtext("Odds ratio (95% CI)", side = 1, line = 3.0, cex = 0.86)
mtext(
  "OR > 1 favors LLMs; OR < 1 favors clinicians",
  side = 1, line = 4.35, cex = 0.68, col = "#444444"
)

par(op)
dev.off()

# R's Cairo PNG device produces the requested 600-dpi pixel dimensions,
# but some Windows readers ignore its density metadata. Re-write the PNG
# density tag explicitly without resampling the image.
figure_image <- image_read(plot_file)
image_write(
  figure_image,
  path = plot_file,
  format = "png",
  density = "600x600"
)

# Copy a clearly named version into the manuscript figure folder without
# overwriting the old file. The old figure can be replaced manually after QA.
manuscript_copy <- file.path(
  manuscript_figure_dir,
  "Supplementary Figure 11_updated_600dpi.png"
)
file.copy(plot_file, manuscript_copy, overwrite = TRUE)

# -------------------- 5. Reproducibility report --------------------
report_file <- file.path(
  output_dir,
  "Supplementary_Figure_11_analysis_report.txt"
)

sink(report_file)
cat("SUPPLEMENTARY FIGURE 11 ANALYSIS REPORT\n")
cat("=======================================\n\n")
cat("Input:", data_file, "\n")
cat("Top-1 comparison pairs:", nrow(data), "\n")
cat("Analytic study clusters:", dplyr::n_distinct(data$Study), "\n")
cat("All count columns integer: YES\n")
cat("Null reference line: log(OR) = 0, equivalent to OR = 1\n\n")

cat("Conventional three-level model\n")
cat(sprintf(
  "OR = %.6f; 95%% CI %.6f to %.6f; z = %.6f; p = %.6f\n\n",
  conventional_or, conventional_ci[1], conventional_ci[2],
  conventional_beta / conventional_se, conventional_p
))

cat("Primary analytic-cluster-level CR2 inference\n")
cat(sprintf(
  "OR = %.6f; 95%% CI %.6f to %.6f; t = %.6f; df = %.6f; p = %.6f\n\n",
  cr2_or, cr2_ci[1], cr2_ci[2], cr2_t, cr2_df, cr2_p
))

cat("Variance components\n")
cat(sprintf("Between-cluster tau^2 = %.6f\n", model$sigma2[1]))
cat(sprintf("Within-cluster tau^2 = %.6f\n", model$sigma2[2]))
cat(sprintf("Total I^2 = %.6f%%\n", total_i2))
cat(sprintf("Q = %.6f; df = %d; p = %.6g\n\n",
            model$QE, model$k - model$p, model$QEp))

cat("Output figure:\n", plot_file, "\n\n")
cat("Manuscript-folder copy:\n", manuscript_copy, "\n\n")
cat("SESSION INFORMATION\n")
print(sessionInfo())
sink()

cat("Supplementary Figure 11 generated successfully.\n")
cat("Figure:", plot_file, "\n")
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg) > 0) {
  sub("^--file=", "", script_arg[1])
} else {
  "生成Supplementary_Figure_11_整数计数_CR2.R"
}
cat("Code:", normalizePath(script_path, winslash = "/", mustWork = FALSE), "\n")
