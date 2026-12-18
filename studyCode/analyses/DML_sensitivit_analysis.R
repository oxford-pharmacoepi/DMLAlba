rm(list = ls())
library(glmnet)
library(CoxAIPW)
library(survival)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ragg)
library(grid)
library(gridExtra)
library(gtable)

setwd("/home/AD_NDORMS/albaq/DML")
OUT <- "dml_sensitivity"
dir.create(OUT, showWarnings = FALSE)


# 1. SETTINGS

RDS_PATH     <- "aurum_covariates.rds"
DATASET_NAME <- "trial_data"
EXTRA_COLS   <- c("age", "psa_value")

LAMBDAS   <- c("lambda.min", "lambda.1se")
CAPS      <- c("none", "arm")                          # none = no limit; arm = smaller treatment group / 10
PS_MODELS <- c("logit", "RF", "twang")
PS_LABELS <- c("Logistic", "Random forest", "Boosting")
EPV       <- 10

MAIN_RESULTS <- "dml_results/dml_results.rds"          # saved by dml_final.R, used only to compare

PS_COLS <- c(Logistic = "#2A6496", `Random forest` = "#C8601E", Boosting = "#6B7280")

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


# 2. DATA

data <- readRDS(RDS_PATH)[[DATASET_NAME]]

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == 2L, 1L, 0L),
    event     = if_else(!is.na(date_of_death), 1L, 0L),
    time      = if_else(!is.na(date_of_death), days_to_death, future_observation)
  )

stopifnot("age has missing values"       = !anyNA(data$age),
          "psa_value has missing values" = !anyNA(data$psa_value),
          "time <= 0"                    = all(data$time > 0))

cov_cols <- names(data)[startsWith(names(data), "cov_")]
cov_cols <- cov_cols[sapply(data[, cov_cols], var) > 0]

X  <- as.matrix(data[, cov_cols])
Xa <- cbind(X, as.matrix(data[, EXTRA_COLS]))


# 3. FUNCTIONS

k_max <- function(t, e, cap) {
  if (cap == "none") Inf else max(1, floor(min(table(t)) / EPV))
}

selected <- function(M, y, lambda, k) {
  set.seed(123)
  cv  <- cv.glmnet(M, y, family = "binomial", alpha = 1)
  fit <- cv$glmnet.fit
  lam <- cv[[lambda]]
  if (is.finite(k)) lam <- max(lam, min(fit$lambda[fit$df <= k]))
  co <- coef(fit, s = lam)
  setdiff(rownames(co)[which(co[, 1] != 0)], "(Intercept)")
}

run_dml <- function(vars, ps, rows) {
  md <- data.frame(time = data$time[rows], event = data$event[rows], treatment = data$treatment[rows],
                   Xa[rows, vars, drop = FALSE])
  set.seed(123)
  res <- CoxAIPW(md, Tmod = "Cox", Cmod = "Cox", PSmod = ps, augmentation = "AIPTW", k = 5)
  ci <- exp(res$beta + c(-1.96, 1.96) * res$model_se)
  data.frame(HR = exp(res$beta), CI_low = ci[1], CI_high = ci[2], beta = res$beta, se = res$model_se)
}

fmt_hr <- function(hr, lo, hi) {
  ifelse(hi > 100, sprintf("%.2f (CI not estimable)", hr), sprintf("%.2f (%.2f to %.2f)", hr, lo, hi))
}


# 4. SPLIT THE PATIENTS IN TWO HALVES (same number of patients and deaths per treatment in each)

set.seed(123)
half <- ave(seq_len(nrow(data)), data$treatment, data$event,
            FUN = function(i) sample(rep(1:2, length.out = length(i))))
cat("Patients per half:", table(half), " deaths per half:", tapply(data$event, half, sum), "\n")


# 5. LASSO ON ONE HALF, DML ON THE OTHER HALF, THEN SWAP

split_results <- bind_rows(lapply(CAPS, function(cap) {
  bind_rows(lapply(LAMBDAS, function(lam) {
    bind_rows(lapply(1:2, function(h) {
      sel <- which(half == h)
      est <- which(half != h)
      v <- selected(X[sel, ], data$treatment[sel], lam, k_max(data$treatment[sel], data$event[sel], cap))
      v <- union(v, EXTRA_COLS)
      bind_rows(lapply(PS_MODELS, function(ps) {
        cat("Selected on half", h, ":", cap, lam, ps, "\n")
        cbind(cap = cap, lambda = sub("lambda.", "", lam), selected_on = h, n_vars = length(v),
              PSmod = ps, run_dml(v, ps, est))
      }))
    }))
  }))
}))

# both halves combined with inverse-variance weights (approximate: the two estimates are treated as independent)
split_pooled <- split_results |>
  group_by(cap, lambda, PSmod) |>
  summarise(beta_pool = sum(beta / se^2) / sum(1 / se^2),
            se_pool = sqrt(1 / sum(1 / se^2)),
            n_vars = paste(n_vars, collapse = " / "), .groups = "drop") |>
  mutate(HR = exp(beta_pool), CI_low = exp(beta_pool - 1.96 * se_pool), CI_high = exp(beta_pool + 1.96 * se_pool))
print(as.data.frame(split_pooled), row.names = FALSE)


# 6. TABLE

cap_labels <- c(none = "No cap",
                arm  = "Cap: smaller treatment group / 10")

table_split <- split_pooled |>
  mutate(HR_CI = fmt_hr(HR, CI_low, CI_high),
         PSmod = factor(PSmod, levels = PS_MODELS, labels = PS_LABELS),
         cap = factor(cap, levels = CAPS, labels = cap_labels[CAPS])) |>
  select(cap, lambda, n_vars, PSmod, HR_CI) |>
  pivot_wider(names_from = PSmod, values_from = HR_CI) |>
  rename(Cap = cap, Lambda = lambda, `Variables (half 1 / half 2)` = n_vars) |>
  arrange(Cap) |>
  as.data.frame()
print(table_split, row.names = FALSE)

write.csv(split_results, file.path(OUT, "dml_split_results.csv"), row.names = FALSE)
write.csv(table_split, file.path(OUT, "dml_split_table.csv"), row.names = FALSE)
save_table(table_split, "table_dml_split")


# 7. PLOT: full sample against selection on one half and estimation on the other

spl <- split_pooled |>
  transmute(cap, lambda, PSmod, HR, CI_low, CI_high,
            Analysis = "Selection on one half, estimation on the other")

if (file.exists(MAIN_RESULTS)) {
  full <- readRDS(MAIN_RESULTS)$results |>
    filter(scope == "All patients", cap %in% CAPS) |>
    transmute(cap, lambda, PSmod, HR, CI_low, CI_high,
              Analysis = "Selection and estimation on the full sample")
  d <- bind_rows(full, spl)
} else {
  d <- spl
}

d <- d |>
  mutate(PS = factor(PSmod, levels = PS_MODELS, labels = PS_LABELS),
         cap = factor(cap, levels = CAPS, labels = cap_labels[CAPS]),
         CI_low = pmax(CI_low, 0.1), CI_high = pmin(CI_high, 10),
         lambda = paste0("lambda.", lambda))

p <- ggplot(d, aes(HR, lambda, colour = PS, shape = Analysis, group = interaction(PS, Analysis))) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = CI_low, xmax = CI_high), size = 0.35,
                  position = position_dodge(width = 0.8)) +
  facet_grid(cap ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10() +
  scale_colour_manual(values = PS_COLS, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  guides(shape = guide_legend(nrow = 2)) +
  labs(x = "Hazard ratio, prostatectomy vs EBRT (95% CI, log scale; intervals clipped at 0.1 and 10)", y = NULL)
save_fig(p, "01_dml_sample_split", w = 10, h = 6)

saveRDS(list(split_results = split_results, split_pooled = split_pooled, half = half),
        file.path(OUT, "dml_split_results.rds"))

cat("Saved in", file.path(getwd(), OUT), "\n")