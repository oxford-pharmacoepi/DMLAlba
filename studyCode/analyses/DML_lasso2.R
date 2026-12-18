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
OUT <- "dml_results"
dir.create(OUT, showWarnings = FALSE)




RDS_PATH     <- "aruum_covariates.rds"
DATASET_NAME <- "trial_data"
EXTRA_COLS   <- c("age", "psa_value")

INPUTS    <- "cov"                                     # "cov" = LASSO on covariates, age and PSA always added; add "covextra" to let LASSO also choose age and PSA
LAMBDAS   <- c("lambda.min", "lambda.1se")
CAPS      <- c("none", "arm")                          # none = no limit; arm = smaller treatment group / 10 (add "deaths" for deaths / 10)
PS_MODELS <- c("logit", "RF", "twang")
PS_LABELS <- c("Logistic", "Random forest", "Boosting")
EPV       <- 10

NCO_SET <- "cov_none_lambda.1se_all"                   # variable set used for the negative control outcomes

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




rds <- readRDS(RDS_PATH)
data <- rds[[DATASET_NAME]]
cov_names <- rds[[paste0("covariatesNames_", sub("_data$", "", DATASET_NAME))]]

cov_label <- function(v) {
  l <- paste0(cov_names$concept_name, " [", cov_names$window, "]")[match(v, cov_names$covariate)]
  ifelse(is.na(l), sub("^cov_", "", v), l)
}

data <- data |>
  mutate(
    treatment = if_else(cohort_definition_id == 2L, 1L, 0L),
    event     = if_else(!is.na(date_of_death), 1L, 0L),
    time      = if_else(!is.na(date_of_death), days_to_death, future_observation),
    age_group = cut(age, breaks = c(-Inf, 60, 65, Inf), right = FALSE,
                    labels = c("<60", "60-64", "65+"))
  )

stopifnot("age has missing values"       = !anyNA(data$age),
          "psa_value has missing values" = !anyNA(data$psa_value),
          "time <= 0"                    = all(data$time > 0))

cov_cols <- names(data)[startsWith(names(data), "cov_")]
cov_cols <- cov_cols[sapply(data[, cov_cols], var) > 0]

X  <- as.matrix(data[, cov_cols])
Xa <- cbind(X, as.matrix(data[, EXTRA_COLS]))

cat("Patients:", nrow(data), " deaths:", sum(data$event), " covariates:", length(cov_cols), "\n")


# LASSO ON TREATMENT

k_max <- function(t, e, cap) {
  if (cap == "none") Inf
  else if (cap == "arm") max(1, floor(min(table(t)) / EPV))
  else max(1, floor(sum(e) / EPV))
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

var_sets <- list()
meta <- list()
group_counts <- list()

for (type in INPUTS) {
  M <- if (type == "cov") X else Xa
  for (cap in CAPS) {
    for (lam in LAMBDAS) {
      
      v_all <- selected(M, data$treatment, lam, k_max(data$treatment, data$event, cap))
      
      v_by <- list()
      for (g in levels(data$age_group)) {
        i <- data$age_group == g
        v_by[[g]] <- selected(M[i, ], data$treatment[i], lam, k_max(data$treatment[i], data$event[i], cap))
      }
      v_group <- unique(unlist(v_by))
      
      if (type == "cov") {
        v_all   <- union(v_all, EXTRA_COLS)
        v_group <- union(v_group, EXTRA_COLS)
      }
      
      name <- paste(type, cap, lam, sep = "_")
      var_sets[[paste0(name, "_all")]]   <- v_all
      var_sets[[paste0(name, "_group")]] <- v_group
      group_counts[[name]] <- sapply(v_by, length)
      
      meta[[paste0(name, "_all")]]   <- data.frame(selection = paste0(name, "_all"), input = type, cap = cap,
                                                   lambda = sub("lambda.", "", lam), scope = "All patients", n_vars = length(v_all))
      meta[[paste0(name, "_group")]] <- data.frame(selection = paste0(name, "_group"), input = type, cap = cap,
                                                   lambda = sub("lambda.", "", lam), scope = "By age group", n_vars = length(v_group))
    }
  }
}

meta <- bind_rows(meta)
group_counts <- do.call(rbind, group_counts)
print(meta, row.names = FALSE)
print(group_counts)

selected_vars <- bind_rows(lapply(names(var_sets), function(nm) {
  data.frame(selection = nm, variable = var_sets[[nm]], label = cov_label(var_sets[[nm]]))
}))


# DML: Cox AIPW with 5-fold cross-fitting, no censoring model

run_dml <- function(time, event, vars, ps) {
  md <- data.frame(time = time, event = event, treatment = data$treatment, Xa[, vars, drop = FALSE])
  set.seed(123)
  res <- CoxAIPW(md, Tmod = "Cox", Cmod = "Cox", PSmod = ps, augmentation = "AIPTW", k = 5)
  ci <- exp(res$beta + c(-1.96, 1.96) * res$model_se)
  data.frame(HR = exp(res$beta), CI_low = ci[1], CI_high = ci[2])
}

# mortality
results <- bind_rows(lapply(names(var_sets), function(nm) {
  cat("Mortality:", nm, "\n")
  bind_rows(lapply(PS_MODELS, function(ps) {
    cbind(selection = nm, PSmod = ps, run_dml(data$time, data$event, var_sets[[nm]], ps))
  }))
}))
results <- left_join(meta, results, by = "selection")
print(results, row.names = FALSE)


# nco

nco <- rds[["nco_dates_trial"]]
nco <- nco[match(as.character(data$person_id), as.character(nco$person_id)), ]

fu_end <- pmin(data$future_observation, data$days_to_death, na.rm = TRUE)

nco_results <- bind_rows(lapply(setdiff(names(nco), "person_id"), function(col) {
  days <- as.integer(nco[[col]] - data$cohort_start_date)
  ev <- as.integer(!is.na(days) & days > 0 & days <= fu_end)
  tm <- ifelse(ev == 1L, days, fu_end)
  cat("NCO:", col, " events:", sum(ev), "\n")
  bind_rows(lapply(PS_MODELS, function(ps) {
    out <- tryCatch(run_dml(tm, ev, var_sets[[NCO_SET]], ps), error = function(e) NULL)
    if (is.null(out)) return(NULL)
    cbind(nco = col, n_events = sum(ev), PSmod = ps, out)
  }))
}))
nco_results$excludes_1 <- nco_results$CI_low > 1 | nco_results$CI_high < 1

nco_summary <- nco_results |>
  group_by(PSmod) |>
  summarise(n_controls = n(), n_excluding_1 = sum(excludes_1),
            percent = round(100 * mean(excludes_1), 1), median_HR = round(median(HR), 2),
            .groups = "drop")
print(as.data.frame(nco_summary), row.names = FALSE)




fmt_hr <- function(hr, lo, hi) {
  ifelse(hi > 100, sprintf("%.2f (CI not estimable)", hr), sprintf("%.2f (%.2f to %.2f)", hr, lo, hi))
}

cap_labels <- c(none   = "No cap",
                arm    = sprintf("Cap: smaller treatment group / %d = %d variables", EPV, k_max(data$treatment, data$event, "arm")),
                deaths = sprintf("Cap: deaths / %d = %d variables", EPV, k_max(data$treatment, data$event, "deaths")))

table_dml <- results |>
  mutate(HR_CI = fmt_hr(HR, CI_low, CI_high),
         PSmod = factor(PSmod, levels = PS_MODELS, labels = PS_LABELS),
         cap = factor(cap, levels = CAPS, labels = cap_labels[CAPS])) |>
  select(cap, lambda, scope, n_vars, PSmod, HR_CI) |>
  pivot_wider(names_from = PSmod, values_from = HR_CI) |>
  rename(Cap = cap, Lambda = lambda, Scope = scope, Variables = n_vars) |>
  arrange(Cap) |>
  as.data.frame()
print(table_dml, row.names = FALSE)

write.csv(results, file.path(OUT, "dml_results.csv"), row.names = FALSE)
write.csv(table_dml, file.path(OUT, "dml_table.csv"), row.names = FALSE)
write.csv(selected_vars, file.path(OUT, "dml_selected_variables.csv"), row.names = FALSE)
write.csv(group_counts, file.path(OUT, "dml_group_counts.csv"))
write.csv(nco_results, file.path(OUT, "dml_nco_results.csv"), row.names = FALSE)
write.csv(nco_summary, file.path(OUT, "dml_nco_summary.csv"), row.names = FALSE)
save_table(table_dml, "table_dml")




# Cox models1  and every DML selection
DML_NAMES <- paste("DML,", c("logistic PS", "random forest PS", "boosting PS"))
ALL_COLS <- c(setNames(unname(PS_COLS), DML_NAMES),
              `Crude Cox` = "#111827", `Weighted Cox, PCA` = "#7B3F98", `Weighted Cox, autoencoder` = "#2E8B57")
COX_FACET <- "Cox models"
DML_FACETS <- c(none = "DML, no limit on variables",
                arm  = sprintf("DML, up to %d variables", k_max(data$treatment, data$event, "arm")))

d <- results |>
  mutate(PS = DML_NAMES[match(PSmod, PS_MODELS)],
         cap = DML_FACETS[cap],
         label = paste0("Lambda ", lambda, ", ", tolower(scope), " (", n_vars, " variables)")) |>
  select(cap, label, PS, HR, CI_low, CI_high)

if (file.exists("ps_methods_trial.rds")) {
  m1 <- readRDS("ps_methods_trial.rds")$cox_table |>
    transmute(cap = COX_FACET, label = "Cox model",
              PS = recode(model, crude = "Crude Cox", pca = "Weighted Cox, PCA", ae = "Weighted Cox, autoencoder"),
              HR, CI_low, CI_high)
  d <- bind_rows(d, m1)
}

d$cap <- factor(d$cap, levels = c(COX_FACET, DML_FACETS[CAPS]))
d$PS  <- factor(d$PS, levels = names(ALL_COLS))
d$CI_low <- pmax(d$CI_low, 0.1)
d$CI_high <- pmin(d$CI_high, 10)

p <- ggplot(d, aes(HR, label, colour = PS)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = CI_low, xmax = CI_high), size = 0.3,
                  position = position_dodge(width = 0.6)) +
  facet_grid(cap ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(22)) +
  scale_x_log10() +
  scale_colour_manual(values = ALL_COLS, name = NULL, drop = TRUE) +
  guides(colour = guide_legend(nrow = 3)) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, face = "bold")) +
  labs(x = "Hazard ratio, prostatectomy vs EBRT (95% CI, log scale; intervals clipped at 0.1 and 10)", y = NULL)
save_fig(p, "01_all_hazard_ratios", w = 11, h = 10)

#  how many variables per selection
m <- meta |> mutate(cap = factor(cap, levels = CAPS, labels = cap_labels[CAPS]))
p <- ggplot(m, aes(scope, n_vars, fill = lambda)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n_vars), position = position_dodge(width = 0.8), vjust = -0.4) +
  facet_wrap(~cap) +
  scale_fill_manual(values = c(min = "#2A6496", `1se` = "#C8601E"), name = "lambda") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Variables in the DML model")
save_fig(p, "02_dml_variables_selected", w = 10, h = 4.5)

#mortality and nco for one variable set
mort <- results |> filter(selection == NCO_SET) |>
  transmute(PSmod, label = "All-cause death", HR, CI_low, CI_high, group = "Outcome of interest")
ncof <- nco_results |>
  transmute(PSmod, label = nco, HR, CI_low, CI_high, group = "Negative controls")
f <- bind_rows(mort, ncof) |>
  mutate(PS = factor(PSmod, levels = PS_MODELS, labels = PS_LABELS),
         group = factor(group, levels = c("Outcome of interest", "Negative controls")),
         CI_low = pmax(CI_low, 0.1), CI_high = pmin(CI_high, 10))
nco_order <- nco_results |> filter(PSmod == PS_MODELS[3]) |> arrange(HR) |> pull(nco)
f$label <- factor(f$label, levels = unique(c(nco_order, unique(ncof$label), "All-cause death")))

p <- ggplot(f, aes(HR, label, colour = PS)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = CI_low, xmax = CI_high), size = 0.25,
                  position = position_dodge(width = 0.6)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10() +
  scale_colour_manual(values = PS_COLS, name = NULL) +
  labs(x = "Hazard ratio, prostatectomy vs EBRT (95% CI, log scale)", y = NULL,
       subtitle = paste("DML variable set:", NCO_SET))
save_fig(p, "03_dml_mortality_and_negative_controls", w = 9,
         h = max(4, 0.3 * length(unique(ncof$label)) + 2))



saveRDS(list(var_sets = var_sets, meta = meta, results = results,
             nco_results = nco_results, nco_summary = nco_summary),
        file.path(OUT, "dml_results.rds"))
