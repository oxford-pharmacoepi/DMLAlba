rm(list = ls())
library(dplyr)
library(tidyr)
library(ggplot2)
library(survival)
library(torch)
library(broom)
library(ragg)
library(grid)
library(gridExtra)
library(gtable)

setwd("/home/AD_NDORMS/albaq/DML")
OUT <- "ps_results"
dir.create(OUT, showWarnings = FALSE)




RDS_PATH        <- "aruum_covariates.rds"
DATASET_NAME    <- "trial_data"
FUTURE_OBS_COL  <- "future_observation"
TREATMENT_REF_1 <- 2L                      # cohort_definition_id 2 = prostatectomy (1), 1 = EBRT (0)
EPV             <- 10                      # events per variable

COLS        <- c(EBRT = "#C8601E", Prostatectomy = "#2A6496")
METHOD_COLS <- c(Unweighted = "#6B7280", PCA = "#2A6496", Autoencoder = "#C8601E")

theme_set(theme_minimal(base_size = 13) +
            theme(panel.grid.minor = element_blank(), legend.position = "top"))

save_fig <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "white", device = agg_png)
}

save_table <- function(df, name) {
  agg_png(tempfile(fileext = ".png"), width = 10, height = 10, units = "in", res = 300)
  tt <- ttheme_minimal(base_size = 11,
                       core    = list(fg_params = list(hjust = 1, x = 0.95)),
                       colhead = list(fg_params = list(hjust = 1, x = 0.95, fontface = "bold")))
  g <- tableGrob(df, rows = NULL, theme = tt)
  first_col <- g$layout$l == 1 & g$layout$name %in% c("core-fg", "colhead-fg")
  for (i in which(first_col)) {
    g$grobs[[i]]$hjust <- 0
    g$grobs[[i]]$x <- unit(0.05, "npc")
  }
  line <- function(y) segmentsGrob(x0 = 0, x1 = 1, y0 = y, y1 = y, gp = gpar(lwd = 1.5))
  g <- gtable_add_grob(g, line(unit(1, "npc")), t = 1, l = 1, r = ncol(g), name = "top_line")
  g <- gtable_add_grob(g, line(unit(0, "npc")), t = 1, l = 1, r = ncol(g), name = "header_line")
  g <- gtable_add_grob(g, line(unit(0, "npc")), t = nrow(g), l = 1, r = ncol(g), name = "bottom_line")
  w <- convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 0.2
  h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 0.2
  dev.off()
  agg_png(file.path(OUT, paste0(name, ".png")), width = w, height = h,
          units = "in", res = 300, background = "white")
  grid.newpage()
  grid.draw(g)
  dev.off()
}




rds <- readRDS(RDS_PATH)
data <- rds[[DATASET_NAME]]
cov_names <- rds[[paste0("covariatesNames_", sub("_data$", "", DATASET_NAME))]]

cov_label <- function(v) {
  l <- paste0(cov_names$concept_name, " [", cov_names$window, "]")[match(v, cov_names$covariate)]
  ifelse(is.na(l), sub("^cov_", "", v), l)
}

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == TREATMENT_REF_1, 1L, 0L),
    event     = if_else(!is.na(date_of_death), 1L, 0L),
    time      = if_else(!is.na(date_of_death), days_to_death, .data[[FUTURE_OBS_COL]]),
    years     = time / 365.25
  )

stopifnot("age has missing values"       = !anyNA(data$age),
          "psa_value has missing values" = !anyNA(data$psa_value),
          "duplicated person_id"         = !anyDuplicated(data$person_id),
          "time <= 0"                    = all(data$time > 0))

cov_cols <- names(data)[startsWith(names(data), "cov_")]
cat("Binary covariates:", all(sapply(data[, cov_cols], function(x) all(x %in% c(0L, 1L)))), "\n")

zero_var <- cov_cols[sapply(data[, cov_cols], var) == 0]
cov_cols <- setdiff(cov_cols, zero_var)

cat("Patients:", nrow(data), "\n")
print(table(treatment = data$treatment, event = data$event))
cat("Covariates used:", length(cov_cols), " (zero variance removed:", length(zero_var), ")\n")

X   <- as.matrix(data[, cov_cols])
age <- data$age
psa <- data$psa_value
y   <- data$treatment
tlab <- factor(y, levels = c(0, 1), labels = c("EBRT", "Prostatectomy"))


#PROPENSITY SCORE MODELS

# logistic with all covariates
model_data <- data.frame(X, age = age, psa_value = psa, treatment = y)
ps_logistic <- suppressWarnings(glm(treatment ~ ., data = model_data, family = binomial()))
cat("Logistic with all covariates:", ps_logistic$converged, "\n")

# number of dimensions: smaller treatment group / 10
n_components <- max(1, floor(min(table(y)) / EPV))
cat("Dimensions used:", n_components, "\n")

# PCA
pca_fit <- prcomp(X, center = TRUE, scale. = TRUE)
var_explained <- cumsum(pca_fit$sdev^2) / sum(pca_fit$sdev^2)
cat("Variance explained by", n_components, "components:", round(var_explained[n_components], 3), "\n")

pca_scores <- data.frame(pca_fit$x[, 1:n_components, drop = FALSE], age = age, psa_value = psa, treatment = y)
ps_pca <- glm(treatment ~ ., data = pca_scores, family = binomial())
data$ps_pca <- predict(ps_pca, type = "response")

# autoencoder
set.seed(123)
torch_manual_seed(123)

X_scaled <- scale(X)
X_tensor <- torch_tensor(as.matrix(X_scaled), dtype = torch_float())
n_features   <- ncol(X_scaled)
n_bottleneck <- n_components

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
    list(encoded = encoded, decoded = self$decoder(encoded))
  }
)

model_ae  <- autoencoder(n_features, n_bottleneck)
optimizer <- optim_adam(model_ae$parameters, lr = 0.001)

n_epochs   <- 200
batch_size <- 256
n_obs      <- nrow(X_scaled)
n_batches  <- ceiling(n_obs / batch_size)
ae_loss    <- numeric(n_epochs)

for (epoch in 1:n_epochs) {
  idx <- sample(n_obs)
  epoch_loss <- 0
  for (b in 1:n_batches) {
    batch_idx <- idx[((b - 1) * batch_size + 1):min(b * batch_size, n_obs)]
    batch_x <- X_tensor[batch_idx, ]
    optimizer$zero_grad()
    loss <- nnf_mse_loss(model_ae(batch_x)$decoded, batch_x)
    loss$backward()
    optimizer$step()
    epoch_loss <- epoch_loss + loss$item()
  }
  ae_loss[epoch] <- epoch_loss / n_batches
  if (epoch %% 20 == 0) cat("Epoch", epoch, "reconstruction loss:", round(ae_loss[epoch], 4), "\n")
}

model_ae$eval()
encoded <- as.matrix(model_ae$encoder(X_tensor))
colnames(encoded) <- paste0("AE", 1:n_bottleneck)

ae_scores <- data.frame(encoded, age = age, psa_value = psa, treatment = y)
ps_ae <- glm(treatment ~ ., data = ae_scores, family = binomial())
data$ps_ae <- predict(ps_ae, type = "response")

print(summary(data[, c("ps_pca", "ps_ae")]))


#OVERLAP WEIGHTS: prostatectomy gets 1 - ps, EBRT gets ps

overlap <- function(ps, t) ifelse(t == 1, 1 - ps, ps)
data$w_pca <- overlap(data$ps_pca, y)
data$w_ae  <- overlap(data$ps_ae, y)


# COVARIATE BALANCE

calc_smd <- function(x, treat, weights = NULL) {
  if (is.null(weights)) weights <- rep(1, length(x))
  x1 <- x[treat == 1]; w1 <- weights[treat == 1]
  x0 <- x[treat == 0]; w0 <- weights[treat == 0]
  m1 <- weighted.mean(x1, w1)
  m0 <- weighted.mean(x0, w0)
  v1 <- sum(w1 * (x1 - m1)^2) / sum(w1)
  v0 <- sum(w0 * (x0 - m0)^2) / sum(w0)
  pooled_sd <- sqrt((v1 + v0) / 2)
  if (pooled_sd == 0) pooled_sd <- sd(x)
  if (is.na(pooled_sd) || pooled_sd == 0) return(0)
  (m1 - m0) / pooled_sd
}

balance_vars <- c(cov_cols, "age", "psa_value")
smd_for <- function(w = NULL) {
  sapply(balance_vars, function(v) calc_smd(data[[v]], y, w), USE.NAMES = FALSE)
}

smd_table <- data.frame(variable = balance_vars,
                        Unweighted  = smd_for(),
                        PCA         = smd_for(data$w_pca),
                        Autoencoder = smd_for(data$w_ae))

balance_summary <- data.frame(
  Weighting = c("Unweighted", "Overlap weights, PCA", "Overlap weights, autoencoder"),
  `|SMD| > 0.1` = c(sum(abs(smd_table$Unweighted) > 0.1),
                    sum(abs(smd_table$PCA) > 0.1),
                    sum(abs(smd_table$Autoencoder) > 0.1)),
  Total = nrow(smd_table),
  check.names = FALSE
)
balance_summary$Percent <- sprintf("%.1f", 100 * balance_summary$`|SMD| > 0.1` / balance_summary$Total)
print(balance_summary, row.names = FALSE)


# MORTALITY: crude and overlap-weighted Cox models (treatment only)

surv_formula <- Surv(time, event) ~ treatment

cox_results <- list(
  crude = coxph(surv_formula, data = data),
  pca   = coxph(surv_formula, data = data, weights = w_pca, robust = TRUE),
  ae    = coxph(surv_formula, data = data, weights = w_ae,  robust = TRUE)
)

model_labels <- c(crude = "Crude (unadjusted)", pca = "Overlap weights, PCA", ae = "Overlap weights, autoencoder")

cox_table <- bind_rows(lapply(names(cox_results), function(m) {
  tidy(cox_results[[m]], exponentiate = TRUE, conf.int = TRUE) |>
    filter(term == "treatment") |>
    transmute(model = m, HR = estimate, CI_low = conf.low, CI_high = conf.high, p = p.value)
}))
print(as.data.frame(cox_table), row.names = FALSE)


#NEGATIVE CONTROL OUTCOMES

nco <- rds[["nco_dates_trial"]]
nco <- nco[match(as.character(data$person_id), as.character(nco$person_id)), ]
nco$person_id <- as.character(data$person_id)

names(nco)
dim(nco)
head(nco)

fu_end <- pmin(data$future_observation, data$days_to_death, na.rm = TRUE)
weights_list <- list(crude = rep(1, nrow(data)), pca = data$w_pca, ae = data$w_ae)

run_nco <- function(col) {
  days <- as.integer(nco[[col]] - data$cohort_start_date)
  ev <- as.integer(!is.na(days) & days > 0 & days <= fu_end)
  d <- data
  d$nco_event <- ev
  d$nco_time  <- ifelse(ev == 1L, days, fu_end)
  bind_rows(lapply(names(weights_list), function(m) {
    d$w <- weights_list[[m]]
    fit <- coxph(Surv(nco_time, nco_event) ~ treatment, data = d, weights = w, robust = TRUE)
    ci <- summary(fit)$conf.int["treatment", ]
    data.frame(nco = col, model = m, n_events = sum(ev),
               HR = ci[["exp(coef)"]], CI_low = ci[["lower .95"]], CI_high = ci[["upper .95"]])
  }))
}

nco_results <- bind_rows(lapply(setdiff(names(nco), "person_id"), run_nco))
nco_results$excludes_1 <- nco_results$CI_low > 1 | nco_results$CI_high < 1
nco_results$label <- nco_results$nco

nco_summary <- nco_results |>
  group_by(model) |>
  summarise(n_controls = n(), n_excluding_1 = sum(excludes_1),
            percent = round(100 * mean(excludes_1), 1), median_HR = round(median(HR), 2),
            .groups = "drop")
print(as.data.frame(nco_summary), row.names = FALSE)




write.csv(cox_table, file.path(OUT, "cox_results.csv"), row.names = FALSE)
write.csv(smd_table, file.path(OUT, "smd_table.csv"), row.names = FALSE)
write.csv(balance_summary, file.path(OUT, "balance_summary.csv"), row.names = FALSE)
write.csv(nco_results, file.path(OUT, "nco_results.csv"), row.names = FALSE)
write.csv(nco_summary, file.path(OUT, "nco_summary.csv"), row.names = FALSE)

save_table(balance_summary, "table_balance")

table_mortality <- data.frame(
  Model = model_labels[cox_table$model],
  Deaths = sum(data$event),
  `HR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", cox_table$HR, cox_table$CI_low, cox_table$CI_high),
  check.names = FALSE
)
save_table(table_mortality, "table_mortality")





diag_df <- bind_rows(
  data.frame(panel = "PCA: cumulative explained variance by component", x = seq_along(var_explained), y = var_explained),
  data.frame(panel = "Autoencoder: reconstruction loss by epoch", x = 1:n_epochs, y = ae_loss)
)
p <- ggplot(diag_df, aes(x, y)) +
  geom_line(linewidth = 1, colour = "#16233A") +
  geom_vline(data = data.frame(panel = unique(diag_df$panel)[1], x = n_components),
             aes(xintercept = x), linetype = 2, inherit.aes = FALSE) +
  facet_wrap(~panel, scales = "free") +
  labs(x = NULL, y = NULL)
save_fig(p, "01_dimension_reduction", w = 10, h = 4.5)

# propensity score overlap
ps_long <- bind_rows(data.frame(Method = "PCA", ps = data$ps_pca, treatment = tlab),
                     data.frame(Method = "Autoencoder", ps = data$ps_ae, treatment = tlab))
p <- ggplot(ps_long, aes(ps, fill = treatment)) +
  geom_density(alpha = 0.5, colour = NA) +
  facet_wrap(~Method) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "Propensity score", y = "Density")
save_fig(p, "02_ps_overlap", w = 9, h = 4.5)

# covariate balance: 20 largest imbalances before weighting
top <- smd_table |> arrange(desc(abs(Unweighted))) |> head(20)
top_long <- top |>
  pivot_longer(-variable, names_to = "Weighting", values_to = "SMD") |>
  mutate(variable = factor(cov_label(variable), levels = rev(cov_label(top$variable))),
         Weighting = factor(Weighting, levels = names(METHOD_COLS)))
n_bad <- balance_summary$`|SMD| > 0.1`
p <- ggplot(top_long, aes(SMD, variable, colour = Weighting)) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = 2, colour = "grey50") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(size = 2.5) +
  scale_colour_manual(values = METHOD_COLS, name = NULL) +
  labs(x = "Standardised mean difference", y = NULL,
       subtitle = sprintf("Variables with |SMD| > 0.1 (of %d): unweighted %d, PCA %d, autoencoder %d",
                          nrow(smd_table), n_bad[1], n_bad[2], n_bad[3]))
save_fig(p, "03_balance", w = 9, h = 6.5)

# mortality and negative control outcomes in one forest plot
forest <- bind_rows(
  cox_table |> transmute(model, label = "All-cause death", HR, CI_low, CI_high, group = "Outcome of interest"),
  nco_results |> transmute(model, label, HR, CI_low, CI_high, group = "Negative controls")
)
forest$model <- factor(recode(forest$model, crude = "Unweighted", pca = "PCA", ae = "Autoencoder"),
                       levels = names(METHOD_COLS))
forest$group <- factor(forest$group, levels = c("Outcome of interest", "Negative controls"))
nco_order <- nco_results |> filter(model == "crude") |> arrange(HR) |> pull(label)
forest$label <- factor(forest$label, levels = unique(c(nco_order, "All-cause death")))

p <- ggplot(forest, aes(HR, label, colour = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = CI_low, xmax = CI_high), size = 0.25,
                  position = position_dodge(width = 0.6)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10() +
  scale_colour_manual(values = METHOD_COLS, name = NULL) +
  labs(x = "Hazard ratio, prostatectomy vs EBRT (95% CI, log scale)", y = NULL)
save_fig(p, "04_mortality_and_negative_controls", w = 9, h = max(4, 0.3 * length(nco_order) + 2))




saveRDS(list(data = data, cov_cols_used = cov_cols, n_components = n_components,
             cox_table = cox_table, smd_table = smd_table, balance_summary = balance_summary,
             nco_results = nco_results, nco_summary = nco_summary),
        "ps_methods_trial.rds")
