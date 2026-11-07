rm(list = ls())
library(dplyr)
library(tidyr)
library(survival)
library(torch)
library(broom)
setwd("/home/AD_NDORMS/albaq/DML")

pdf(file.path(getwd(), "ps_cox_plots.pdf"), width = 9, height = 7)
par(mar = c(5, 4, 4, 2) + 0.1)

RDS_PATH        <- "aruum_covariates.rds"
DATASET_NAME    <- "trial_data"          # "trial_data" or "rwd_data"
FUTURE_OBS_COL  <- "future_observation"  
TREATMENT_REF_1 <- 2L                  
# treatment=1 = RP, treatment=0 = EBRT 

GROUP_LABELS <- c("EBRT (0)", "Prostatectomy (1)")
GROUP_COLORS <- c("firebrick", "steelblue")

# QC

gold <- readRDS(RDS_PATH)
data <- gold[[DATASET_NAME]]

cat(nrow(data))
cat(ncol(data))
cat("Duplicated person_id:", sum(duplicated(data$person_id)))

cat("Treatment distribution before")
print(table(data$cohort_definition_id))

cat("Missing age:", sum(is.na(data$age)))
print(summary(data$age))

cov_check_cols <- names(data)[startsWith(names(data), "cov_")]

cov_values <- data |>
  select(all_of(cov_check_cols)) |>
  summarise(across(everything(), ~ all(.x %in% c(0L, 1L)))) |>
  unlist()

cat("Non-binary covariates", sum(!cov_values))

prevalence <- data |>
  select(all_of(cov_check_cols)) |>
  summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) |>
  unlist()


print(summary(prevalence))

# treatment

data <- data |>
  mutate(treatment = if_else(cohort_definition_id == TREATMENT_REF_1, 1L, 0L))

cat("Treatment distribution after")
print(table(data$treatment))

# time and event

data <- data |>
  mutate(
    event = if_else(!is.na(date_of_death), 1L, 0L),
    time  = if_else(!is.na(date_of_death), days_to_death, .data[[FUTURE_OBS_COL]])
  )

cat("Event distribution:")
print(table(data$event, data$treatment))

cat("Time summary:")
print(summary(data$time))

cat("N with time <= 0:", sum(data$time <= 0, na.rm = TRUE))
cat("N with missing time:", sum(is.na(data$time)))

#select covariates
id_cols <- c(
  "cohort_definition_id", "person_id", "cohort_start_date", "cohort_end_date",
  "psa_value", "date_of_death", "days_to_death", "treatment",
  "event", "time", FUTURE_OBS_COL,
  "age" 
)

cov_cols <- setdiff(names(data), id_cols)

variances <- data |>
  select(all_of(cov_cols)) |>
  summarise(across(everything(), ~ var(.x, na.rm = TRUE))) |>
  unlist()

zero_var_cols <- names(variances)[variances == 0 | is.na(variances)]

cat("Initial covariates:", length(cov_cols))
cat("Zero-variance covariates removed:", length(zero_var_cols))

cov_cols <- setdiff(cov_cols, zero_var_cols)

cat("Final covariates:", length(cov_cols))

#QC table

qc_table <- data.frame(
  metric = c(
    "Rows (patients)", "Total columns", "Duplicated person_id",
    "Missing age", "Non-binary covariates",
    "Initial covariates", "Excluded (zero variance)", "Final covariates used"
  ),
  value = c(
    nrow(data), ncol(data), sum(duplicated(data$person_id)),
    sum(is.na(data$age)), sum(!cov_values),
    length(cov_cols) + length(zero_var_cols), length(zero_var_cols), length(cov_cols)
  )
)

print(qc_table, row.names = FALSE)

#Table1

table1 <- data |>
  mutate(treatment_label = factor(treatment, levels = c(0, 1), labels = c("EBRT", "Prostatectomy"))) |>
  group_by(treatment_label) |>
  summarise(
    n                = n(),
    age_mean         = round(mean(age, na.rm = TRUE), 1),
    age_sd           = round(sd(age, na.rm = TRUE), 1),
    psa_mean         = round(mean(psa_value, na.rm = TRUE), 1),
    psa_sd           = round(sd(psa_value, na.rm = TRUE), 1),
    n_events         = sum(event),
    pct_events       = round(100 * mean(event), 1),
    time_median_days = median(time, na.rm = TRUE),
    time_min_days    = min(time, na.rm = TRUE),
    time_max_days    = max(time, na.rm = TRUE),
    .groups = "drop"
  )

print(as.data.frame(table1), row.names = FALSE)

X <- data |>
  select(all_of(cov_cols)) |>
  as.matrix()

y <- data$treatment
age <- data$age  

cat("n =", nrow(X))
cat("p =", ncol(X))
cat("p > n:", ncol(X) > nrow(X))
cat("Missing age:", sum(is.na(age)))

# logistic

model_data <- as.data.frame(X)
model_data$age <- age
model_data$treatment <- y

ps_logistic <- tryCatch(
  {
    glm(treatment ~ ., data = model_data, family = binomial())
  },
  warning = function(w) {
    cat("Warning:", conditionMessage(w), "\n")
    suppressWarnings(glm(treatment ~ ., data = model_data, family = binomial()))
  },
  error = function(e) {
    cat("Error:", conditionMessage(e), "\n")
    NULL
  }
)

data$or_logistic <- if (!is.null(ps_logistic)) {
  exp(predict(ps_logistic, type = "link"))
} else {
  NA_real_
}


print(summary(data$or_logistic))


# PCA + logistic

pca_fit <- prcomp(X, center = TRUE, scale. = TRUE)

var_explained <- cumsum(pca_fit$sdev^2) / sum(pca_fit$sdev^2)
EPV <- 10
n_components <- max(1, floor(min(table(data$treatment)) / EPV))

cat("PCs and latent dimension used:", n_components, "\n")
cat("Variance explained with", n_components, "PCs:", round(var_explained[n_components], 3))

pca_scores <- as.data.frame(pca_fit$x[, 1:n_components, drop = FALSE])
pca_scores$age <- age
pca_scores$treatment <- y

ps_pca <- glm(treatment ~ ., data = pca_scores, family = binomial())

data$or_pca <- exp(predict(ps_pca, type = "link"))

print(summary(data$or_pca))


print(broom::tidy(ps_pca, exponentiate = TRUE, conf.int = TRUE), n = Inf)

# PCA
plot(
  seq_along(var_explained),
  var_explained,
  type = "l",
  xlab = "# principal components",
  ylab = "Cumulative variance",
  main = "PCA cumulative explained variance"
)
abline(h = 0.90, lty = 2)
abline(v = n_components, lty = 2)

# PCA first two PCs by treatment
pca_plot <- as.data.frame(pca_fit$x[, 1:2])
pca_plot$treatment <- factor(y, levels = c(0, 1), labels = GROUP_LABELS)

plot(
  pca_plot$PC1,
  pca_plot$PC2,
  xlab = "PC1",
  ylab = "PC2",
  main = "PCA: first two components",
  pch = 19,
  col = GROUP_COLORS[y + 1]
)
legend("topright", legend = levels(pca_plot$treatment),
       col = GROUP_COLORS, pch = 19)



# autoencoder + logistic 

set.seed(123)
torch::torch_manual_seed(123)  

X_scaled <- scale(X)
n_features <- ncol(X_scaled)
n_bottleneck <- n_components   # same size as PCA

X_tensor <- torch_tensor(as.matrix(X_scaled), dtype = torch_float())

autoencoder <- nn_module(
  "Autoencoder",
  initialize = function(n_features, n_bottleneck) {
    h2 <- max(32, 2 * n_bottleneck)
    h1 <- max(64, 2 * h2)
    self$encoder <- nn_sequential(
      nn_linear(n_features, h1), nn_relu(),
      nn_linear(h1, h2), nn_relu(),
      nn_linear(h2, n_bottleneck)
    )
    self$decoder <- nn_sequential(
      nn_linear(n_bottleneck, h2), nn_relu(),
      nn_linear(h2, h1), nn_relu(),
      nn_linear(h1, n_features)
    )
  },
  forward = function(x) {
    encoded <- self$encoder(x)
    decoded <- self$decoder(encoded)
    list(encoded = encoded, decoded = decoded)
  }
)

model_ae <- autoencoder(n_features, n_bottleneck)
optimizer <- optim_adam(model_ae$parameters, lr = 0.001)

n_epochs <- 200
batch_size <- 256
n_obs <- nrow(X_scaled)

for (epoch in 1:n_epochs) {
  idx <- sample(n_obs)
  epoch_loss <- 0
  n_batches <- ceiling(n_obs / batch_size)
  
  for (b in 1:n_batches) {
    batch_idx <- idx[((b - 1) * batch_size + 1):min(b * batch_size, n_obs)]
    batch_x <- X_tensor[batch_idx, ]
    
    optimizer$zero_grad()
    out <- model_ae(batch_x)
    loss <- nnf_mse_loss(out$decoded, batch_x)
    loss$backward()
    optimizer$step()
    
    epoch_loss <- epoch_loss + loss$item()
  }
  
  if (epoch %% 20 == 0) {
    cat("Epoch", epoch, "- reconstruction loss:", epoch_loss / n_batches)
  }
}

model_ae$eval()
encoded_features <- as.matrix(model_ae$encoder(X_tensor))
colnames(encoded_features) <- paste0("AE", 1:n_bottleneck)

ae_scores <- as.data.frame(encoded_features)
ae_scores$age <- age
ae_scores$treatment <- y

ps_ae <- glm(treatment ~ ., data = ae_scores, family = binomial())

data$or_ae <- exp(predict(ps_ae, type = "link"))


print(summary(data$or_ae))


print(broom::tidy(ps_ae, exponentiate = TRUE, conf.int = TRUE), n = Inf)

# Autoencoder
ae_plot <- as.data.frame(encoded_features[, 1:2])
colnames(ae_plot) <- c("AE1", "AE2")

plot(
  ae_plot$AE1,
  ae_plot$AE2,
  xlab = "AE1",
  ylab = "AE2",
  main = "Autoencoder: first two dim",
  pch = 19,
  col = GROUP_COLORS[y + 1]
)
legend("topright", legend = GROUP_LABELS,
       col = GROUP_COLORS, pch = 19)



#comparison

comparison <- data |>
  select(person_id, treatment, or_logistic, or_pca, or_ae)

print(head(comparison, 10))




boxplot(or_logistic ~ treatment, data = data, main = "Logistic OR (EBRT vs Prostatectomy)", xlab = "Treatment", ylab = "OR ", log = "y", col = GROUP_COLORS, names = GROUP_LABELS)
boxplot(or_pca ~ treatment, data = data, main = "PCA + logistic OR (EBRT vs Prostatectomy)", xlab = "Treatment", ylab = "OR", log = "y", col = GROUP_COLORS, names = GROUP_LABELS)
boxplot(or_ae ~ treatment, data = data, main = "Autoencoder + logistic (EBRT vs Prostatectomy)", xlab = "Treatment", ylab = "OR", log = "y", col = GROUP_COLORS, names = GROUP_LABELS)

#WEIGHTS
#   EBRT (treatment=1):          weight = 1 / (1 + OR)   [= 1 - ps]
#   Prostatectomy (treatment=0): weight = OR / (1 + OR)  [= ps]

data <- data |>
  mutate(
    w_overlap_logistic = if_else(treatment == 1, 1 / (1 + or_logistic), or_logistic / (1 + or_logistic)),
    w_overlap_pca       = if_else(treatment == 1, 1 / (1 + or_pca),       or_pca       / (1 + or_pca)),
    w_overlap_ae        = if_else(treatment == 1, 1 / (1 + or_ae),        or_ae        / (1 + or_ae))
  )

print(summary(data$w_overlap_logistic))
print(summary(data$w_overlap_pca))
print(summary(data$w_overlap_ae))

#SMD of the covs

calc_smd <- function(x, treat, weights = NULL) {
  if (is.null(weights)) weights <- rep(1, length(x))
  idx1 <- treat == 1
  idx0 <- treat == 0
  x1 <- x[idx1]; w1 <- weights[idx1]
  x0 <- x[idx0]; w0 <- weights[idx0]
  m1 <- weighted.mean(x1, w1, na.rm = TRUE)
  m0 <- weighted.mean(x0, w0, na.rm = TRUE)
  v1 <- sum(w1 * (x1 - m1)^2, na.rm = TRUE) / sum(w1)
  v0 <- sum(w0 * (x0 - m0)^2, na.rm = TRUE) / sum(w0)
  pooled_sd <- sqrt((v1 + v0) / 2)
  if (pooled_sd == 0) return(0)
  (m1 - m0) / pooled_sd
}

balance_vars <- c(cov_cols, "age")
balance_data <- data |> select(all_of(balance_vars))
balance_data$age <- age

smd_table <- data.frame(
  variable            = balance_vars,
  Unweighted          = sapply(balance_vars, function(v) calc_smd(balance_data[[v]], data$treatment)),
  Overlap_logistic    = sapply(balance_vars, function(v) calc_smd(balance_data[[v]], data$treatment, data$w_overlap_logistic)),
  Overlap_pca         = sapply(balance_vars, function(v) calc_smd(balance_data[[v]], data$treatment, data$w_overlap_pca)),
  Overlap_ae          = sapply(balance_vars, function(v) calc_smd(balance_data[[v]], data$treatment, data$w_overlap_ae))
)

cat("Unweighted:      ", sum(abs(smd_table$Unweighted) > 0.1), nrow(smd_table))
cat("Overlap logistic:", sum(abs(smd_table$Overlap_logistic) > 0.1), nrow(smd_table))
cat("Overlap PCA:     ", sum(abs(smd_table$Overlap_pca) > 0.1), nrow(smd_table))
cat("Overlap AE:      ", sum(abs(smd_table$Overlap_ae) > 0.1), nrow(smd_table))



# KM

km_fit <- survfit(Surv(time, event) ~ treatment, data = data)

plot(
  km_fit,
  col = GROUP_COLORS,
  lty = 1,
  lwd = 2,
  xlab = "Days from cohort_start_date",
  ylab = "Survival",
  main = "KM: survival by treatment (EBRT vs Prostatectomy)"
)
legend("bottomleft",
       legend = GROUP_LABELS,
       col = GROUP_COLORS,
       lty = 1, lwd = 2, bty = "n")

print(km_fit)

# Cox models: crude vs overlap-weighted

surv_formula <- Surv(time, event) ~ treatment + age

cox_crude <- coxph(surv_formula, data = data)

cox_results <- list(
  crude             = cox_crude,
  logistic_overlap  = coxph(surv_formula, data = data, weights = w_overlap_logistic, robust = TRUE),
  pca_overlap       = coxph(surv_formula, data = data, weights = w_overlap_pca, robust = TRUE),
  ae_overlap        = coxph(surv_formula, data = data, weights = w_overlap_ae, robust = TRUE)
)

for (nm in names(cox_results)) {
  print(summary(cox_results[[nm]])$conf.int)
}

cox_table <- bind_rows(
  lapply(names(cox_results), function(nm) {
    broom::tidy(cox_results[[nm]], exponentiate = TRUE, conf.int = TRUE) |>
      mutate(model = nm, .before = 1)
  })
)
print(as.data.frame(cox_table), row.names = FALSE)

# Negative control outcomes

nco <- readRDS("nco_dates.rds")
stopifnot(identical(as.character(data$person_id), nco$person_id))

fu_end <- pmin(data$future_observation, data$days_to_death, na.rm = TRUE)

weight_cols <- c(crude = NA, logistic = "w_overlap_logistic", pca = "w_overlap_pca", ae = "w_overlap_ae")

run_nco <- function(col) {
  days <- as.integer(nco[[col]] - data$cohort_start_date)
  ev <- as.integer(!is.na(days) & days > 0 & days <= fu_end)
  d <- data
  d$nco_event <- ev
  d$nco_time <- ifelse(ev == 1L, days, fu_end)
  bind_rows(lapply(names(weight_cols), function(m) {
    d$w <- if (is.na(weight_cols[[m]])) 1 else d[[weight_cols[[m]]]]
    fit <- coxph(Surv(nco_time, nco_event) ~ treatment + age, data = d, weights = w, robust = TRUE)
    ci <- summary(fit)$conf.int["treatment", ]
    data.frame(nco = col, model = m, n_events = sum(ev),
               HR = round(ci[["exp(coef)"]], 3),
               CI_low = round(ci[["lower .95"]], 3),
               CI_high = round(ci[["upper .95"]], 3))
  }))
}

nco_results <- bind_rows(lapply(setdiff(names(nco), "person_id"), run_nco))
print(nco_results, row.names = FALSE)
write.csv(nco_results, "ps_nco_results.csv", row.names = FALSE)



saveRDS(
  list(
    data               = data,
    cov_cols_used      = cov_cols,
    ps_logistic_model  = ps_logistic,
    pca_fit            = pca_fit,
    pca_n_components   = n_components,
    autoencoder_model  = model_ae,
    cox_results        = cox_results,
    cox_table          = cox_table,
    smd_table          = smd_table,
    km_fit             = km_fit,
    qc_table           = qc_table,
    table1             = table1
  ),
  "ps_methods_trial.rds"
)

dev.off()