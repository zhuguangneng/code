options(stringsAsFactors = FALSE)
if (.Platform$OS.type == "windows") {
  try(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"), silent = TRUE)
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(metafor)
})

data_file <- "current_top1_input.csv"
if (!file.exists(data_file)) stop("Input file not found: ", data_file)
raw <- read.csv(data_file, fileEncoding = "UTF-8", check.names = FALSE)
if (nrow(raw) != 193L || n_distinct(raw$Study) != 40L) {
  stop("Expected 193 Top-1 effects from 40 studies.")
}

dat <- raw %>%
  filter(AccType == "Top-1 Accuracy") %>%
  transmute(
    Study = as.character(Study),
    Model = as.character(Model),
    events = as.numeric(Events),
    total = as.numeric(Total)
  ) %>%
  filter(!is.na(Study), !is.na(Model), !is.na(events), !is.na(total),
         total > 0, events >= 0, events <= total) %>%
  mutate(
    Model = gsub("<U+FF0D>", "-", Model, fixed = TRUE),
    Model = gsub("<U+2013>", "-", Model, fixed = TRUE),
    Model = gsub("<U+2011>", "-", Model, fixed = TRUE),
    Model = ifelse(grepl("Claude", Model) & grepl("3.5", Model),
                   "Claude-3.5 Sonnet", Model)
  )

model_groups <- dat %>%
  group_by(Model) %>%
  summarise(N_studies = n_distinct(Study), .groups = "drop") %>%
  mutate(Group = ifelse(N_studies >= 2, Model, "Others"))

dat <- dat %>%
  left_join(select(model_groups, Model, Group), by = "Model") %>%
  mutate(
    Group = factor(Group, levels = c(sort(setdiff(unique(Group), "Others")),
                                     "Others"))
  ) %>%
  arrange(Study, Model) %>%
  group_by(Study) %>%
  mutate(effect_id = paste0(Study, "__", row_number())) %>%
  ungroup() %>%
  mutate(
    events_adj = events + 0.5,
    total_adj = total + 1,
    p_adj = events_adj / total_adj,
    yi = qlogis(p_adj),
    vi = 1 / events_adj + 1 / (total_adj - events_adj)
  )

if (nrow(dat) == 0L) stop("No eligible Top-1 observations were found.")

fit_three_level <- function(x, mods = NULL) {
  if (is.null(mods)) {
    rma.mv(yi = yi, V = vi, random = ~ 1 | Study / effect_id,
           data = x, method = "REML")
  } else {
    rma.mv(yi = yi, V = vi, mods = mods,
           random = ~ 1 | Study / effect_id,
           data = x, method = "REML")
  }
}

calc_i2 <- function(model, x) {
  W <- diag(1 / x$vi)
  X <- model.matrix(model)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  sampling <- (model$k - model$p) / sum(diag(P))
  total_var <- sum(model$sigma2) + sampling
  c(I2_between = 100 * model$sigma2[1] / total_var,
    I2_within = 100 * model$sigma2[2] / total_var)
}

calc_pi <- function(model) {
  beta <- as.numeric(coef(model)[1])
  se_mean <- sqrt(as.numeric(vcov(model)[1, 1]))
  tau2_total <- sum(model$sigma2)
  margin <- qnorm(0.975) * sqrt(se_mean^2 + tau2_total)
  c(
    PI_lower = plogis(beta - margin),
    PI_upper = plogis(beta + margin),
    tau2_total = tau2_total
  )
}

subgroup_results <- lapply(levels(dat$Group), function(level) {
  x <- droplevels(filter(dat, Group == level))
  model <- fit_three_level(x)
  pred <- predict(model, transf = plogis)
  i2 <- calc_i2(model, x)
  pi <- calc_pi(model)
  data.frame(
    Subgroup = level,
    N_studies = n_distinct(x$Study),
    N_effects = nrow(x),
    Accuracy = pred$pred,
    CI_lower = pred$ci.lb,
    CI_upper = pred$ci.ub,
    PI_lower = unname(pi["PI_lower"]),
    PI_upper = unname(pi["PI_upper"]),
    tau2_total = unname(pi["tau2_total"]),
    I2_between_percent = unname(i2["I2_between"]),
    I2_within_percent = unname(i2["I2_within"])
  )
}) %>% bind_rows()

# Correct omnibus subgroup-difference test. With G displayed groups,
# rma.mv tests the G-1 non-reference indicators and not all G means vs zero.
moderator_model <- fit_three_level(dat, mods = ~ Group)
omnibus <- data.frame(
  Number_of_groups = nlevels(dat$Group),
  QM = moderator_model$QM,
  df = moderator_model$QMdf[1],
  p = moderator_model$QMp
)

write.csv(dat, "model_analysis_data_checked.csv", row.names = FALSE)
write.csv(model_groups, "model_grouping_rule_checked.csv", row.names = FALSE)
write.csv(subgroup_results, "Top1_Accuracy_by_Model_Subgroup_corrected.csv",
          row.names = FALSE)
write.csv(omnibus, "Model_subgroup_difference_corrected.csv", row.names = FALSE)

sink("Model_subgroup_analysis_corrected.txt")
cat("TOP-1 ACCURACY BY MODEL\n\n")
cat("Grouping rule: models represented in >=2 independent studies are shown separately; all others are grouped as Others.\n\n")
print(subgroup_results, row.names = FALSE)
cat("\nCORRECT OMNIBUS BETWEEN-SUBGROUP TEST\n")
cat("Model: intercept + G-1 model-group indicators\n")
cat("Displayed groups =", nlevels(dat$Group), "\n")
cat("QM =", format(moderator_model$QM, digits = 7),
    ", df =", moderator_model$QMdf[1],
    ", p =", format.pval(moderator_model$QMp, digits = 5), "\n")
cat("\nFULL MODERATOR MODEL\n")
print(summary(moderator_model))
sink()

cat("Model subgroup analysis completed.\n")
print(omnibus)
print(subgroup_results)
