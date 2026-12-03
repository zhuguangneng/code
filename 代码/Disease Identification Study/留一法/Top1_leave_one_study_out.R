# ============================================================
# Top-1 leave-one-study-out sensitivity analysis
# Locked primary dataset: 193 effect sizes nested within 40 studies.
# Each iteration removes one complete study and refits the same
# three-level REML model used in the primary Top-1 analysis.
# ============================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(metafor))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_file <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else ""
script_dir <- if (nzchar(script_file)) dirname(normalizePath(script_file, mustWork = TRUE)) else getwd()

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) {
  normalizePath(args[1], mustWork = TRUE)
} else {
  normalizePath(file.path(script_dir, "..", "Top1_Egger_CR2_corrected",
                          "top1_primary_193_effects_40_studies.csv"),
                mustWork = TRUE)
}
output_dir <- if (length(args) >= 2) args[2] else script_dir
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

raw <- read.csv(input_file, check.names = FALSE, encoding = "UTF-8")
required_columns <- c("Study", "Model", "Total", "Events")
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns)) stop("Missing required columns: ", paste(missing_columns, collapse = ", "))

prompt_config <- if ("PromptConfig" %in% names(raw)) trimws(as.character(raw$PromptConfig)) else rep("Only reported prompt", nrow(raw))
prompt_config[is.na(prompt_config) | prompt_config == ""] <- "Only reported prompt"

dat <- data.frame(
  Study = trimws(as.character(raw$Study)),
  Model = trimws(as.character(raw$Model)),
  PromptConfig = prompt_config,
  Total = as.numeric(raw$Total),
  Events = as.numeric(raw$Events),
  stringsAsFactors = FALSE
)

# Normalize non-breaking spaces while preserving the underlying study labels.
dat$Study <- trimws(gsub("\u00A0", " ", dat$Study, fixed = TRUE))

if (anyNA(dat[c("Study", "Model", "Total", "Events")])) stop("Missing Study, Model, Total, or Events values were found.")
if (any(dat$Events != round(dat$Events))) stop("Non-integer Events remain in the primary Top-1 dataset.")
if (any(dat$Total <= 0) || any(dat$Events < 0) || any(dat$Events > dat$Total)) stop("Invalid Events or Total values were found.")

dat$events_adj <- dat$Events + 0.5
dat$total_adj <- dat$Total + 1
dat$p_adj <- dat$events_adj / dat$total_adj
dat$yi <- qlogis(dat$p_adj)
dat$vi <- 1 / dat$events_adj + 1 / (dat$total_adj - dat$events_adj)
dat <- dat[order(dat$Study, dat$Model, dat$PromptConfig), ]
row.names(dat) <- NULL

if (nrow(dat) != 193L || length(unique(dat$Study)) != 40L) {
  stop("Expected 193 effects from 40 studies; found ", nrow(dat),
       " effects from ", length(unique(dat$Study)), " studies.")
}

fit_three_level <- function(x) {
  x$study_id <- factor(x$Study)
  x$configuration_id <- factor(paste(x$Study, x$Model, x$PromptConfig, sep = "__"))
  rma.mv(yi = yi, V = vi,
         random = ~ 1 | study_id / configuration_id,
         data = x, method = "REML")
}

extract_results <- function(model, x, excluded_study) {
  pred <- predict(model, transf = transf.ilogit)
  beta <- as.numeric(coef(model)[1])
  pi_margin <- qnorm(0.975) * sqrt(as.numeric(vcov(model)[1, 1]) + sum(model$sigma2))
  W <- diag(1 / x$vi)
  X <- model.matrix(model)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling <- (model$k - model$p) / sum(diag(P))
  total_variance <- sum(model$sigma2) + sampling
  data.frame(
    ExcludedStudy = excluded_study,
    StudiesRemaining = length(unique(x$Study)),
    EffectsRemaining = nrow(x),
    PooledAccuracy = as.numeric(pred$pred),
    CI_lower = as.numeric(pred$ci.lb),
    CI_upper = as.numeric(pred$ci.ub),
    PI_lower = plogis(beta - pi_margin),
    PI_upper = plogis(beta + pi_margin),
    tau2_between = model$sigma2[1],
    tau2_within = model$sigma2[2],
    I2_between = 100 * model$sigma2[1] / total_variance,
    I2_within = 100 * model$sigma2[2] / total_variance,
    I2_total = 100 * sum(model$sigma2) / total_variance,
    stringsAsFactors = FALSE
  )
}

main_model <- fit_three_level(dat)
main_result <- extract_results(main_model, dat, "None (main analysis)")
if (abs(main_result$PooledAccuracy - 0.448) > 0.002) {
  warning("Reconstructed main estimate differs from expected 44.8%: ",
          round(100 * main_result$PooledAccuracy, 2), "%")
}

study_names <- sort(unique(dat$Study))
loo_list <- vector("list", length(study_names))
for (i in seq_along(study_names)) {
  excluded <- study_names[i]
  dat_loo <- dat[dat$Study != excluded, , drop = FALSE]
  loo_list[[i]] <- extract_results(fit_three_level(dat_loo), dat_loo, excluded)
}

loo_results <- do.call(rbind, loo_list)
loo_results$AbsoluteChange <- abs(loo_results$PooledAccuracy - main_result$PooledAccuracy)
loo_results$PercentagePointChange <- 100 * (loo_results$PooledAccuracy - main_result$PooledAccuracy)
loo_results <- loo_results[order(loo_results$PooledAccuracy), ]
row.names(loo_results) <- NULL

write.csv(loo_results, file.path(output_dir, "Top1_leave_one_study_out_results.csv"), row.names = FALSE)
combined_results <- rbind(main_result, loo_results[, names(main_result), drop = FALSE])
write.csv(combined_results, file.path(output_dir, "Top1_main_and_leave_one_out_results.csv"), row.names = FALSE)

most_influential <- loo_results[which.max(loo_results$AbsoluteChange), ]
sink(file.path(output_dir, "Top1_leave_one_study_out_report.txt"))
cat("Top-1 leave-one-study-out sensitivity analysis\n")
cat("================================================\n\n")
cat("Input:", input_file, "\n")
cat("Primary dataset: 193 effects nested within 40 studies\n")
cat("Method: complete-study deletion and refitting of the three-level REML model\n\n")
cat(sprintf("Main pooled accuracy: %.1f%% (95%% CI %.1f%%-%.1f%%; 95%% PI %.1f%%-%.1f%%)\n",
            100 * main_result$PooledAccuracy, 100 * main_result$CI_lower,
            100 * main_result$CI_upper, 100 * main_result$PI_lower,
            100 * main_result$PI_upper))
cat(sprintf("Leave-one-study-out pooled estimates ranged from %.1f%% to %.1f%%.\n",
            100 * min(loo_results$PooledAccuracy), 100 * max(loo_results$PooledAccuracy)))
cat(sprintf("Largest absolute change: excluding %s produced %.1f%% (%+.2f percentage points).\n",
            most_influential$ExcludedStudy, 100 * most_influential$PooledAccuracy,
            most_influential$PercentagePointChange))
cat(sprintf("LOO 95%% CI lower limits: %.1f%%-%.1f%%; upper limits: %.1f%%-%.1f%%.\n\n",
            100 * min(loo_results$CI_lower), 100 * max(loo_results$CI_lower),
            100 * min(loo_results$CI_upper), 100 * max(loo_results$CI_upper)))
cat("Complete results:\n")
print(loo_results, row.names = FALSE)
sink()

display_studies <- loo_results$ExcludedStudy
# Correct a known typographic error in the display label only; the analysis
# continues to use the locked source identifier.
display_studies[display_studies == "Peretsr 2025"] <- "Perets 2025"
display_studies[grepl("^Lara", display_studies)] <- "Lara\u00f1a 2024"
display_studies[grepl("Guo 2026", display_studies)] <- "Guo 2026"
plot_labels <- c("Main analysis (none excluded)", paste0("Exclude ", display_studies))
plot_est <- c(main_result$PooledAccuracy, loo_results$PooledAccuracy)
plot_lb <- c(main_result$CI_lower, loo_results$CI_lower)
plot_ub <- c(main_result$CI_upper, loo_results$CI_upper)
is_main <- c(TRUE, rep(FALSE, nrow(loo_results)))
n_plot <- length(plot_labels)
y_pos <- n_plot:1
x_limits <- c(max(0, min(plot_lb) - 0.015), min(1, max(plot_ub) + 0.015))

draw_figure_9 <- function() {
  par(mar = c(6.2, 16.5, 4.8, 1.5), family = "sans", las = 1, xpd = FALSE)
  plot(NA, xlim = x_limits, ylim = c(0.5, n_plot + 0.5),
       xaxt = "n", yaxt = "n", xlab = "Pooled Top-1 accuracy (95% CI)",
       ylab = "", bty = "n", main = "")
  rect(main_result$CI_lower, 0.5, main_result$CI_upper, n_plot + 0.5,
       col = adjustcolor("#B2182B", alpha.f = 0.06), border = NA)
  abline(v = main_result$PooledAccuracy, col = "#B2182B", lty = 2, lwd = 1.2)
  abline(h = y_pos, col = "#EFEFEF", lwd = 0.55)
  axis_ticks <- pretty(x_limits, n = 6)
  axis_ticks <- axis_ticks[axis_ticks >= x_limits[1] & axis_ticks <= x_limits[2]]
  axis(1, at = axis_ticks, labels = paste0(round(100 * axis_ticks), "%"), cex.axis = 0.85)
  axis(2, at = y_pos, labels = plot_labels, tick = FALSE, cex.axis = 0.64, las = 1)
  cols <- ifelse(is_main, "#B2182B", "#2166AC")
  segments(plot_lb, y_pos, plot_ub, y_pos, col = cols, lwd = 1.3)
  segments(plot_lb, y_pos - 0.13, plot_lb, y_pos + 0.13, col = cols, lwd = 1.0)
  segments(plot_ub, y_pos - 0.13, plot_ub, y_pos + 0.13, col = cols, lwd = 1.0)
  points(plot_est, y_pos, pch = ifelse(is_main, 18, 16), col = cols,
         cex = ifelse(is_main, 1.15, 0.82))
  mtext("Leave-one-study-out analysis of Top-1 accuracy",
        side = 3, line = 2.5, adj = 0, cex = 0.98, font = 2)
  mtext("Forty complete-study deletions; each analysis refits the three-level REML model",
        side = 3, line = 1.0, adj = 0, cex = 0.76)
  mtext(sprintf("Red diamond/dashed line: main %.1f%%; shading: main 95%% CI %.1f%%-%.1f%%.",
                100 * main_result$PooledAccuracy, 100 * main_result$CI_lower,
                100 * main_result$CI_upper),
        side = 1, line = 4.4, adj = 0, cex = 0.68)
}

png(file.path(output_dir, "Supplementary_Figure_9_Top1_leave_one_out.png"),
    width = 8.2, height = 11.5, units = "in", res = 600,
    type = "cairo", family = "sans", bg = "white")
draw_figure_9()
dev.off()

if (capabilities("cairo")) {
  cairo_pdf(file.path(output_dir, "Supplementary_Figure_9_Top1_leave_one_out.pdf"),
            width = 8.2, height = 11.5, family = "sans")
  draw_figure_9()
  dev.off()
}

cat("Completed Top-1 leave-one-study-out analysis.\n")
cat(sprintf("Main pooled accuracy: %.1f%%\n", 100 * main_result$PooledAccuracy))
cat(sprintf("LOO range: %.1f%%-%.1f%%\n",
            100 * min(loo_results$PooledAccuracy),
            100 * max(loo_results$PooledAccuracy)))
cat("Outputs: ", normalizePath(output_dir), "\n", sep = "")
