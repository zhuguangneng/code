# RAG-enhanced versus baseline LLM meta-analysis
# Primary inference: CR2 clustered by study with Satterthwaite df
# Sensitivity analysis: assumed within-study sampling correlations
# rho = 0, 0.25, 0.50, 0.75

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(metafor)
  library(clubSandwich)
})

# Preserve Chinese paths when Rscript is launched from a shell whose startup
# locale is C.UTF-8.
if (.Platform$OS.type == "windows") {
  invisible(try(
    Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"),
    silent = TRUE
  ))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript RAG_CR2_rho_analysis.R input.xlsx output_directory")
}

input_file <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[2], winslash = "/", mustWork = FALSE)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

raw <- read_excel(input_file, sheet = 1)

required_columns <- c(
  "Study", "Model", "Llm_events", "RAG llm_events",
  "Total", "Risk Level", "Accuracy Rate Type"
)
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns) > 0) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

dat <- raw %>%
  transmute(
    comparison_id = sprintf("pair_%03d", row_number()),
    Study = trimws(as.character(Study)),
    Model = trimws(as.character(Model)),
    baseline_events = as.numeric(Llm_events),
    rag_events = as.numeric(`RAG llm_events`),
    total = as.numeric(Total),
    risk = factor(trimws(as.character(`Risk Level`)),
                  levels = c("Low risk", "High risk")),
    accuracy_type = trimws(as.character(`Accuracy Rate Type`))
  )

if (nrow(dat) != 45) stop("Expected 45 comparison pairs; found ", nrow(dat))
if (anyNA(dat[c("Study", "Model", "baseline_events", "rag_events", "total", "risk")])) {
  stop("Missing or invalid analysis values detected.")
}
if (any(dat$total <= 0)) stop("All totals must be positive.")
if (any(dat$baseline_events < 0 | dat$baseline_events > dat$total)) {
  stop("Baseline event counts must lie between 0 and total.")
}
if (any(dat$rag_events < 0 | dat$rag_events > dat$total)) {
  stop("RAG event counts must lie between 0 and total.")
}
if (any(abs(dat$baseline_events - round(dat$baseline_events)) > 1e-8) ||
    any(abs(dat$rag_events - round(dat$rag_events)) > 1e-8) ||
    any(abs(dat$total - round(dat$total)) > 1e-8)) {
  stop("Event counts and totals must be integers.")
}
if (any(dat$accuracy_type != "Top-1 Accuracy")) {
  stop("All rows must report Top-1 Accuracy.")
}

# Marginal odds ratio reconstructed from marginal totals.
# A 0.5 continuity correction is applied to all four cells.
# OR > 1 favors RAG; OR < 1 favors the baseline model.
dat <- dat %>%
  mutate(
    rag_non_event = total - rag_events,
    baseline_non_event = total - baseline_events,
    a = rag_events + 0.5,
    b = rag_non_event + 0.5,
    c = baseline_events + 0.5,
    d = baseline_non_event + 0.5,
    logOR = log((a * d) / (b * c)),
    var_logOR = 1 / a + 1 / b + 1 / c + 1 / d,
    SE_logOR = sqrt(var_logOR),
    OR = exp(logOR),
    OR_CI_lower = exp(logOR - qnorm(0.975) * SE_logOR),
    OR_CI_upper = exp(logOR + qnorm(0.975) * SE_logOR)
  )

write.csv(dat, file.path(output_dir, "rag_analysis_data_checked.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

rho_values <- c(0, 0.25, 0.50, 0.75)

make_V <- function(data, rho) {
  V <- matrix(0, nrow(data), nrow(data))
  for (study in unique(data$Study)) {
    idx <- which(data$Study == study)
    se <- sqrt(data$var_logOR[idx])
    block <- rho * tcrossprod(se)
    diag(block) <- data$var_logOR[idx]
    V[idx, idx] <- block
  }
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0) stop("V is not positive definite at rho = ", rho)
  V
}

fit_mv <- function(data, V, mods = NULL) {
  if (is.null(mods)) {
    rma.mv(
      yi = logOR, V = V,
      random = ~ 1 | Study / comparison_id,
      data = data, method = "REML"
    )
  } else {
    rma.mv(
      yi = logOR, V = V, mods = mods,
      random = ~ 1 | Study / comparison_id,
      data = data, method = "REML"
    )
  }
}

calculate_i2 <- function(model, V) {
  W <- solve(V)
  X <- model.matrix(model)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling_component <- (model$k - model$p) / sum(diag(P))
  total_component <- sum(model$sigma2) + sampling_component
  c(
    I2_study = 100 * model$sigma2[1] / total_component,
    I2_comparison = 100 * model$sigma2[2] / total_component,
    I2_total = 100 * sum(model$sigma2) / total_component
  )
}

extract_cr2 <- function(model, data, analysis, rho, term = 1,
                        effect_label = "OR",
                        include_prediction_interval = TRUE) {
  tab <- coef_test(
    model, vcov = "CR2", cluster = data$Study,
    test = "Satterthwaite"
  )
  df_name <- intersect(c("df_Satt", "df"), names(tab))[1]
  p_name <- intersect(c("p_Satt", "p"), names(tab))[1]
  if (is.na(df_name) || is.na(p_name)) stop("CR2 df/p columns not found.")
  beta <- as.numeric(tab$beta[term])
  se <- as.numeric(tab$SE[term])
  df <- as.numeric(tab[[df_name]][term])
  p <- as.numeric(tab[[p_name]][term])
  crit <- qt(0.975, df)

  # The CR2 confidence interval quantifies uncertainty in the pooled mean.
  # The prediction interval instead describes the expected distribution of
  # a true effect from a future comparable study/comparison. Consistent with
  # the reviewer's re-analysis, the PI is calculated from the underlying
  # three-level REML model on the log-OR scale, using the model-based SE and
  # both estimated heterogeneity components. It is therefore deliberately
  # not labelled as a "CR2 prediction interval".
  model_se <- sqrt(diag(vcov(model)))[term]
  tau2_study <- if (length(model$sigma2) >= 1) model$sigma2[1] else NA_real_
  tau2_comparison <- if (length(model$sigma2) >= 2) model$sigma2[2] else 0
  tau2_total <- sum(model$sigma2)

  if (include_prediction_interval) {
    pi_margin <- qnorm(0.975) * sqrt(model_se^2 + tau2_total)
    pi_lower <- exp(beta - pi_margin)
    pi_upper <- exp(beta + pi_margin)
  } else {
    pi_lower <- NA_real_
    pi_upper <- NA_real_
  }

  data.frame(
    rho = rho,
    analysis = analysis,
    effect_measure = effect_label,
    beta = beta,
    SE_CR2 = se,
    t_CR2 = beta / se,
    df_Satterthwaite = df,
    p_CR2 = p,
    estimate = exp(beta),
    CI_lower_CR2 = exp(beta - crit * se),
    CI_upper_CR2 = exp(beta + crit * se),
    SE_model = model_se,
    tau2_study = tau2_study,
    tau2_comparison = tau2_comparison,
    tau2_total = tau2_total,
    PI_lower = pi_lower,
    PI_upper = pi_upper,
    PI_target = ifelse(
      include_prediction_interval,
      "Future comparable RAG-baseline comparison",
      NA_character_
    ),
    n_study_clusters = length(unique(data$Study)),
    n_comparisons = nrow(data),
    stringsAsFactors = FALSE
  )
}

extract_conventional <- function(model, analysis, effect_label = "OR", term = 1) {
  b <- as.numeric(coef(model)[term])
  se <- sqrt(diag(vcov(model)))[term]
  z <- b / se
  data.frame(
    analysis = analysis,
    effect_measure = effect_label,
    estimate = exp(b),
    CI_lower = exp(b - qnorm(0.975) * se),
    CI_upper = exp(b + qnorm(0.975) * se),
    statistic = z,
    p_value = 2 * pnorm(abs(z), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

results <- list()
diagnostics <- list()
idx <- 1
didx <- 1

for (rho in rho_values) {
  V_all <- make_V(dat, rho)
  m_all <- fit_mv(dat, V_all)
  i2_all <- calculate_i2(m_all, V_all)
  results[[idx]] <- extract_cr2(m_all, dat, "Overall RAG vs baseline", rho)
  idx <- idx + 1
  diagnostics[[didx]] <- data.frame(
    rho = rho, analysis = "Overall RAG vs baseline",
    tau2_study = m_all$sigma2[1],
    tau2_comparison = m_all$sigma2[2],
    I2_study = i2_all["I2_study"],
    I2_comparison = i2_all["I2_comparison"],
    I2_total = i2_all["I2_total"],
    QE = m_all$QE, QE_df = m_all$k - m_all$p, QE_p = m_all$QEp,
    logLik = as.numeric(logLik(m_all)), stringsAsFactors = FALSE
  )
  didx <- didx + 1

  for (risk_level in levels(dat$risk)) {
    subdat <- droplevels(dat %>% filter(risk == risk_level))
    V_sub <- make_V(subdat, rho)
    m_sub <- fit_mv(subdat, V_sub)
    i2_sub <- calculate_i2(m_sub, V_sub)
    results[[idx]] <- extract_cr2(
      m_sub, subdat, paste0(risk_level, " subgroup"), rho
    )
    idx <- idx + 1
    diagnostics[[didx]] <- data.frame(
      rho = rho, analysis = paste0(risk_level, " subgroup"),
      tau2_study = m_sub$sigma2[1],
      tau2_comparison = m_sub$sigma2[2],
      I2_study = i2_sub["I2_study"],
      I2_comparison = i2_sub["I2_comparison"],
      I2_total = i2_sub["I2_total"],
      QE = m_sub$QE, QE_df = m_sub$k - m_sub$p, QE_p = m_sub$QEp,
      logLik = as.numeric(logLik(m_sub)), stringsAsFactors = FALSE
    )
    didx <- didx + 1
  }

  # Low risk is the reference category. The exponentiated moderator
  # coefficient is the ratio of ORs: High risk / Low risk.
  m_mod <- fit_mv(dat, V_all, mods = ~ risk)
  i2_mod <- calculate_i2(m_mod, V_all)
  results[[idx]] <- extract_cr2(
    m_mod, dat, "High-risk vs low-risk contrast", rho,
    term = 2, effect_label = "Ratio of ORs",
    include_prediction_interval = FALSE
  )
  idx <- idx + 1
  diagnostics[[didx]] <- data.frame(
    rho = rho, analysis = "High-risk vs low-risk contrast",
    tau2_study = m_mod$sigma2[1],
    tau2_comparison = m_mod$sigma2[2],
    I2_study = i2_mod["I2_study"],
    I2_comparison = i2_mod["I2_comparison"],
    I2_total = i2_mod["I2_total"],
    QE = m_mod$QE, QE_df = m_mod$k - m_mod$p, QE_p = m_mod$QEp,
    logLik = as.numeric(logLik(m_mod)), stringsAsFactors = FALSE
  )
  didx <- didx + 1
}

sensitivity <- bind_rows(results) %>% arrange(analysis, rho)
diagnostic_table <- bind_rows(diagnostics) %>% arrange(analysis, rho)

write.csv(sensitivity, file.path(output_dir, "rag_rho_sensitivity_CR2_results.csv"),
          row.names = FALSE)
write.csv(diagnostic_table, file.path(output_dir, "rag_model_diagnostics.csv"),
          row.names = FALSE)

# Prediction-interval outputs. Moderator contrasts are excluded because a PI
# for a difference between subgroup means does not represent a future true
# RAG-baseline effect.
prediction_intervals <- sensitivity %>%
  filter(analysis != "High-risk vs low-risk contrast") %>%
  transmute(
    rho = rho,
    analysis = analysis,
    effect_measure = effect_measure,
    n_study_clusters = n_study_clusters,
    n_comparisons = n_comparisons,
    pooled_OR = estimate,
    CR2_CI_lower = CI_lower_CR2,
    CR2_CI_upper = CI_upper_CR2,
    PI_lower = PI_lower,
    PI_upper = PI_upper,
    tau2_study = tau2_study,
    tau2_comparison = tau2_comparison,
    tau2_total = tau2_total,
    PI_target = PI_target
  ) %>%
  mutate(
    reporting_order = match(
      analysis,
      c(
        "Overall RAG vs baseline",
        "Low risk subgroup",
        "High risk subgroup"
      )
    )
  ) %>%
  arrange(rho, reporting_order) %>%
  select(-reporting_order)

write.csv(
  prediction_intervals,
  file.path(output_dir, "rag_prediction_intervals_all_rho.csv"),
  row.names = FALSE
)

write.csv(
  prediction_intervals %>% filter(rho == 0),
  file.path(output_dir, "rag_prediction_intervals_primary_rho0.csv"),
  row.names = FALSE
)

# Conventional versus CR2 results at rho = 0.
V0 <- make_V(dat, 0)
m0_all <- fit_mv(dat, V0)
low_dat <- droplevels(dat %>% filter(risk == "Low risk"))
high_dat <- droplevels(dat %>% filter(risk == "High risk"))
m0_low <- fit_mv(low_dat, make_V(low_dat, 0))
m0_high <- fit_mv(high_dat, make_V(high_dat, 0))
m0_mod <- fit_mv(dat, V0, mods = ~ risk)

conventional <- bind_rows(
  extract_conventional(m0_all, "Overall RAG vs baseline"),
  extract_conventional(m0_low, "Low risk subgroup"),
  extract_conventional(m0_high, "High risk subgroup"),
  extract_conventional(m0_mod, "High-risk vs low-risk contrast",
                       effect_label = "Ratio of ORs", term = 2)
)
cr2_rho0 <- sensitivity %>% filter(rho == 0)
primary_comparison <- left_join(
  conventional, cr2_rho0,
  by = c("analysis", "effect_measure"),
  suffix = c("_conventional", "_CR2")
)
write.csv(primary_comparison,
          file.path(output_dir, "rag_primary_conventional_vs_CR2.csv"),
          row.names = FALSE)

# Exploratory small-study-effect regression. With only seven study clusters,
# this analysis is underpowered and should not be described as definitive.
egger_model <- rma.mv(
  yi = logOR, V = V0, mods = ~ SE_logOR,
  random = ~ 1 | Study / comparison_id,
  data = dat, method = "REML"
)
egger_conventional <- extract_conventional(
  egger_model, "SE slope (small-study-effect test)",
  effect_label = "exp(beta_SE)", term = 2
)
egger_cr2 <- extract_cr2(
  egger_model, dat, "SE slope (small-study-effect test)",
  rho = 0, term = 2, effect_label = "exp(beta_SE)",
  include_prediction_interval = FALSE
)
write.csv(left_join(egger_conventional, egger_cr2,
                    by = c("analysis", "effect_measure"),
                    suffix = c("_conventional", "_CR2")),
          file.path(output_dir, "rag_small_study_effect_CR2.csv"),
          row.names = FALSE)

# Leave-one-study-out analysis, refitted with CR2 at rho = 0.
loo <- list()
li <- 1
for (excluded in unique(dat$Study)) {
  dd <- dat %>% filter(Study != excluded)
  fit <- tryCatch(fit_mv(dd, make_V(dd, 0)), error = function(e) NULL)
  if (!is.null(fit)) {
    out <- tryCatch(
      extract_cr2(
        fit, dd, "Overall RAG vs baseline", 0,
        include_prediction_interval = FALSE
      ),
      error = function(e) NULL
    )
    if (!is.null(out)) {
      out$excluded_study <- excluded
      loo[[li]] <- out
      li <- li + 1
    }
  }
}
loo_table <- bind_rows(loo) %>%
  select(excluded_study, everything())
write.csv(loo_table, file.path(output_dir, "rag_leave_one_study_out_CR2.csv"),
          row.names = FALSE)

# Plot 1: rho sensitivity of the pooled and subgroup estimates.
png(file.path(output_dir, "rag_rho_sensitivity_plot.png"),
    width = 4800, height = 3600, res = 600)
par(mar = c(5, 5, 2, 1))
plot(NULL, xlim = range(rho_values), ylim = range(
  sensitivity$CI_lower_CR2[sensitivity$analysis != "High-risk vs low-risk contrast"],
  sensitivity$CI_upper_CR2[sensitivity$analysis != "High-risk vs low-risk contrast"]
), log = "y", xlab = expression("Assumed within-study correlation (" * rho * ")"),
ylab = "Odds ratio (CR2 95% CI)", xaxt = "n")
axis(1, at = rho_values)
abline(h = 1, lty = 2, col = "grey40")
plot_groups <- c("Overall RAG vs baseline", "Low risk subgroup", "High risk subgroup")
cols <- c("black", "#1B9E77", "#D95F02")
pchs <- c(16, 17, 15)
for (j in seq_along(plot_groups)) {
  z <- sensitivity %>% filter(analysis == plot_groups[j]) %>% arrange(rho)
  lines(z$rho, z$estimate, col = cols[j], lwd = 2)
  points(z$rho, z$estimate, col = cols[j], pch = pchs[j], cex = 1.1)
  arrows(z$rho, z$CI_lower_CR2, z$rho, z$CI_upper_CR2,
         angle = 90, code = 3, length = 0.04, col = cols[j])
}
legend("topleft", legend = plot_groups, col = cols, pch = pchs,
       lty = 1, bty = "n", cex = 0.85)
dev.off()

# Plot 2: CR2 leave-one-study-out estimates.
if (nrow(loo_table) > 0) {
  ord <- order(loo_table$estimate)
  zz <- loo_table[ord, ]
  png(file.path(output_dir, "rag_leave_one_study_out_CR2.png"),
      width = 5400, height = 3600, res = 600)
  par(mar = c(5, 11, 2, 1))
  y <- seq_len(nrow(zz))
  plot(zz$estimate, y,
       xlim = range(c(zz$CI_lower_CR2, zz$CI_upper_CR2, 1)),
       log = "x", yaxt = "n", pch = 16,
       xlab = "Pooled odds ratio after excluding one study (CR2 95% CI)",
       ylab = "")
  axis(2, at = y, labels = paste("Excluding", zz$excluded_study), las = 1)
  abline(v = 1, lty = 2, col = "grey40")
  arrows(zz$CI_lower_CR2, y, zz$CI_upper_CR2, y,
         angle = 90, code = 3, length = 0.04)
  dev.off()
}

# Reporting table and human-readable report.
reporting <- sensitivity %>%
  mutate(
    estimate_CI = sprintf("%.3f (%.3f-%.3f)", estimate,
                          CI_lower_CR2, CI_upper_CR2),
    prediction_interval = ifelse(
      is.na(PI_lower),
      NA_character_,
      sprintf("%.3f-%.3f", PI_lower, PI_upper)
    ),
    p_report = ifelse(p_CR2 < 0.001, "<0.001", sprintf("%.4f", p_CR2))
  ) %>%
  select(analysis, rho, effect_measure, estimate_CI, prediction_interval,
         t_CR2, df_Satterthwaite, p_report,
         n_study_clusters, n_comparisons)
write.csv(reporting, file.path(output_dir, "rag_reporting_table.csv"),
          row.names = FALSE)

sink(file.path(output_dir, "rag_CR2_rho_analysis_report.txt"))
cat("RAG-ENHANCED VERSUS BASELINE LLM META-ANALYSIS\n")
cat("================================================\n\n")
cat("Data: 45 comparison pairs from 7 studies.\n")
cat("Effect: marginal odds ratio reconstructed from marginal totals.\n")
cat("Direction: OR > 1 favors RAG; OR < 1 favors baseline.\n")
cat("Primary inference: CR2 clustered by study, Satterthwaite df.\n")
cat("Sensitivity: equicorrelation within study at rho = 0, 0.25, 0.50, 0.75.\n")
cat("Cov(y_i,y_j) = rho * sqrt(vi_i * vi_j).\n\n")
cat("Prediction intervals were calculated from the underlying three-level REML model.\n")
cat("They include the model-based uncertainty in the pooled mean and both random-effect variance components.\n")
cat("They are not CR2 confidence intervals and are not calculated for moderator contrasts.\n\n")
cat("DATA DISTRIBUTION\n")
print(with(dat, table(Study, risk)))
cat("\nPRIMARY AND CORRELATION-SENSITIVITY RESULTS\n")
print(reporting, row.names = FALSE)
cat("\nPREDICTION INTERVALS FOR FUTURE COMPARABLE RAG-BASELINE COMPARISONS\n")
print(prediction_intervals, row.names = FALSE)
cat("\nCONVENTIONAL VERSUS CR2 AT RHO = 0\n")
print(primary_comparison, row.names = FALSE)
cat("\nSMALL-STUDY-EFFECT REGRESSION\n")
print(left_join(egger_conventional, egger_cr2,
                by = c("analysis", "effect_measure"),
                suffix = c("_conventional", "_CR2")), row.names = FALSE)
cat("\nLEAVE-ONE-STUDY-OUT CR2 RESULTS\n")
print(loo_table, row.names = FALSE)
cat("\nIMPORTANT LIMITATIONS\n")
cat("1. Case-level paired concordance was unavailable, so paired ORs based on discordant outcomes could not be calculated.\n")
cat("2. The assumed rho analysis evaluates robustness; it does not estimate the true correlations.\n")
cat("3. Only seven study clusters were available; CR2 df and confidence intervals are therefore central to interpretation.\n")
cat("4. Small-study-effect tests are not reliable with fewer than ten independent study clusters.\n")
cat("\nSESSION INFORMATION\n")
print(sessionInfo())
sink()

cat("Analysis completed. Outputs written to: ", output_dir, "\n", sep = "")
