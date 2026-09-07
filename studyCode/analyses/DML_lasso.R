library(glmnet)
library(CoxAIPW)
library(survival)

aruum <- readRDS("aruum_covariates.rds")
data <- aruum[["trial_data"]]           

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == 2L, 1L, 0L),
    event = if_else(!is.na(date_of_death), 1L, 0L),
    time  = if_else(!is.na(date_of_death), days_to_death, future_observation)
  )

cov_cols <- names(data)[startsWith(names(data), "cov_")]
names(data)
#lasso

X_lasso <- as.matrix(data[, cov_cols])
y_surv  <- Surv(data$time, data$event)

set.seed(123)
cv_lasso <- cv.glmnet(X_lasso, y_surv, family = "cox", alpha = 1)
lasso_coefs <- coef(cv_lasso, s = "lambda.min")
selected_vars <- rownames(lasso_coefs)[which(lasso_coefs[, 1] != 0)]

cat(length(selected_vars))


model_data <- data.frame(
  time      = data$time,
  event     = data$event,
  treatment = data$treatment,
  data[, selected_vars],
  age       = data$age
)

result <- CoxAIPW(
  data  = model_data,
  Tmod  = "Cox",
  Cmod  = "Cox",
  PSmod = "logit",
  k     = 5
)

result$beta
exp(result$beta)
se <- result$model_se
exp(result$beta + c(-1.96, 1.96) * se)





print(cv_lasso$lambda.min)
print(cv_lasso$lambda.1se)
