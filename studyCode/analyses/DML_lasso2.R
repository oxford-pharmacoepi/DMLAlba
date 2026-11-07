library(glmnet)
library(CoxAIPW)
library(survival)
library(dplyr)

setwd("/home/AD_NDORMS/albaq/DML")

data <- readRDS("aruum_covariates.rds")[["trial_data"]]

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == 2L, 1L, 0L),
    event = if_else(!is.na(date_of_death), 1L, 0L),
    time  = if_else(!is.na(date_of_death), days_to_death, future_observation),
    age_group = cut(age, breaks = c(-Inf, 60, 65, Inf), right = FALSE,
                    labels = c("lt60", "60_64", "65plus"))
  )

cov_cols   <- names(data)[startsWith(names(data), "cov_")]
EXTRA_COLS <- c("age", "psa_value")

X  <- as.matrix(data[, cov_cols])                    # covariates only
Xa <- cbind(X, as.matrix(data[, EXTRA_COLS]))        # covariates + age + psa

# settings
LAMBDAS   <- c("lambda.min", "lambda.1se")
PS_MODELS <- c("logit", "RF", "twang")
CAPS      <- c("none", "deaths10")   # none = unrestricted LASSO, deaths10 = at most deaths / 10 variables

# LASSO 
selected <- function(M, y, lambda, k_max = Inf) {
  set.seed(123)
  cv  <- cv.glmnet(M, y, family = "binomial", alpha = 1)
  fit <- cv$glmnet.fit
  lam <- cv[[lambda]]
  if (is.finite(k_max)) lam <- max(lam, min(fit$lambda[fit$df <= k_max]))
  co <- coef(fit, s = lam)
  setdiff(rownames(co)[which(co[, 1] != 0)], "(Intercept)")
}

# cov      = LASSO on covariates only, then age and psa are added to the DML model
# covextra = LASSO on covariates + age + psa, DML uses what LASSO selects
var_sets <- list()
group_counts <- list()
k_all <- floor(sum(data$event) / 10)

for (cap in CAPS) {
  suffix <- ifelse(cap == "none", "", "_cap10")
  for (type in c("cov", "covextra")) {
    M <- if (type == "cov") X else Xa
    for (lam in LAMBDAS) {
      tag <- sub("lambda.", "", lam, fixed = TRUE)
      
      v_all <- selected(M, data$treatment, lam, ifelse(cap == "none", Inf, k_all))
      
      v_by <- list()
      for (g in levels(data$age_group)) {
        i <- data$age_group == g
        k_g <- ifelse(cap == "none", Inf, max(1, floor(sum(data$event[i]) / 10)))
        v_by[[g]] <- selected(M[i, ], data$treatment[i], lam, k_g)
      }
      v_group <- unique(unlist(v_by))
      
      if (type == "cov") {
        v_all   <- union(v_all, EXTRA_COLS)
        v_group <- union(v_group, EXTRA_COLS)
      }
      
      var_sets[[paste0(type, "_all_", tag, suffix)]]   <- v_all
      var_sets[[paste0(type, "_group_", tag, suffix)]] <- v_group
      group_counts[[paste0(type, "_", tag, suffix)]] <-
        data.frame(selection = paste0(type, "_", tag, suffix),
                   lt60 = length(v_by[["lt60"]]),
                   g60_64 = length(v_by[["60_64"]]),
                   g65plus = length(v_by[["65plus"]]))
    }
  }
}

vars_table <- data.frame(selection = names(var_sets),
                         n_vars = sapply(var_sets, length),
                         age = sapply(var_sets, function(v) "age" %in% v),
                         psa = sapply(var_sets, function(v) "psa_value" %in% v),
                         row.names = NULL)
group_counts <- do.call(rbind, group_counts)

print(vars_table, row.names = FALSE)
print(group_counts, row.names = FALSE)

# DML: Cox AIPW without censoring model
results <- NULL
for (nm in names(var_sets)) {
  md_vars <- Xa[, var_sets[[nm]], drop = FALSE]
  md <- data.frame(time = data$time, event = data$event, treatment = data$treatment, md_vars)
  for (ps in PS_MODELS) {
    set.seed(123)
    res <- CoxAIPW(md, Tmod = "Cox", Cmod = "Cox", PSmod = ps, augmentation = "AIPTW", k = 5)
    ci <- exp(res$beta + c(-1.96, 1.96) * res$model_se)
    results <- rbind(results,
                     data.frame(lasso = nm, n_vars = length(var_sets[[nm]]), PSmod = ps,
                                HR = round(exp(res$beta), 3),
                                CI_low = round(ci[1], 3), CI_high = round(ci[2], 3)))
  }
}

print(results, row.names = FALSE)

# Table: HR (95% CI)
results$HR_CI <- sprintf("%.2f (%.2f to %.2f)", results$HR, results$CI_low, results$CI_high)
results_wide <- tidyr::pivot_wider(results[, c("lasso", "n_vars", "PSmod", "HR_CI")],
                                   names_from = PSmod, values_from = HR_CI)
print(as.data.frame(results_wide), row.names = FALSE)

# Forest plot
d <- results
d$label <- paste0(d$lasso, " (", d$n_vars, " vars)")
labs <- unique(d$label)
cols <- c(logit = "#2A6496", RF = "#C8601E", twang = "#6B7280")
dodge <- c(logit = -0.25, RF = 0, twang = 0.25)
d$y <- match(d$label, labs) + dodge[d$PSmod]
xl <- c(max(min(d$CI_low) * 0.9, 0.05), min(max(d$CI_high) * 1.1, 10))

pdf("dml_all_forest.pdf", width = 11, height = 12)
par(mar = c(5, 18, 4, 2))
plot(NA, xlim = xl, ylim = c(length(labs) + 0.5, 0.5), log = "x", yaxt = "n", ylab = "",
     xlab = "HR, prostatectomy vs EBRT (95% CI, log scale)",
     main = "Cox AIPW")
abline(v = 1, lty = 2)
segments(pmax(d$CI_low, xl[1]), d$y, pmin(d$CI_high, xl[2]), d$y, col = cols[d$PSmod], lwd = 2)
points(d$HR, d$y, pch = 19, col = cols[d$PSmod])
axis(2, at = seq_along(labs), labels = labs, las = 1, cex.axis = 0.8)
legend("bottomright", legend = names(cols), col = cols, pch = 19, lwd = 2, bty = "n")
dev.off()

write.csv(results, "dml_all_results.csv", row.names = FALSE)
write.csv(as.data.frame(results_wide), "dml_all_results_wide.csv", row.names = FALSE)
write.csv(vars_table, "dml_all_vars_table.csv", row.names = FALSE)
write.csv(group_counts, "dml_all_group_counts.csv", row.names = FALSE)
saveRDS(var_sets, "dml_all_vars.rds")