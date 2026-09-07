library(glmnet)
library(CoxAIPW)
library(survival)
library(dplyr)

setwd("/home/AD_NDORMS/albaq/DML")

data <- readRDS("aruum_covariates.rds")
data <- data[["trial_data"]]

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == 2L, 1L, 0L),
    event = if_else(!is.na(date_of_death), 1L, 0L),
    time  = if_else(!is.na(date_of_death), days_to_death, future_observation)
  )

cov_cols <- names(data)[startsWith(names(data), "cov_")]
X_lasso <- as.matrix(data[, cov_cols])
y_surv  <- Surv(data$time, data$event)

set.seed(123)
cv_lasso <- cv.glmnet(X_lasso, y_surv, family = "cox", alpha = 1)
lasso_coefs <- coef(cv_lasso, s = "lambda.min")
selected_vars <- rownames(lasso_coefs)[which(lasso_coefs[, 1] != 0)]

model_data <- data.frame(
  time      = data$time,
  event     = data$event,
  treatment = data$treatment,
  data[, selected_vars],
  age       = data$age
)

configs <- list(
  list(label = "Cox / Cox / logit  (con Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "logit", augmentation = "AIPTCW"),
  list(label = "Cox / Cox / RF     (con Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "RF",    augmentation = "AIPTCW"),
  list(label = "Cox / Cox / twang  (con Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "twang", augmentation = "AIPTCW"),
  list(label = "Cox / - / logit  (sin Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "logit", augmentation = "AIPTW"),
  list(label = "Cox / - / RF     (sin Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "RF",    augmentation = "AIPTW"),
  list(label = "Cox / -/ twang  (sin Cmod)", Tmod = "Cox", Cmod = "Cox", PSmod = "twang", augmentation = "AIPTW")
)

run_one <- function(cfg) {
  res <- CoxAIPW(model_data, Tmod = cfg$Tmod, Cmod = cfg$Cmod, PSmod = cfg$PSmod,
                 augmentation = cfg$augmentation, k = 5)
  ci <- exp(res$beta + c(-1.96, 1.96) * res$model_se)
  data.frame(config = cfg$label, HR = round(exp(res$beta), 3),
             CI_low = round(ci[1], 3), CI_high = round(ci[2], 3))
}

set.seed(123)
results_table <- bind_rows(lapply(configs, run_one))

print(results_table, row.names = FALSE)

saveRDS(results_table, "dml_comparison_results.rds")
write.csv(results_table, "dml_comparison_results.csv", row.names = FALSE)