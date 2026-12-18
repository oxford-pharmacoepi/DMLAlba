library(dplyr)
library(ggplot2)
library(survival)
library(broom)
library(ggalluvial)
library(ragg)
library(grid)
library(gridExtra)   # install.packages("gridExtra") if you do not have it
library(gtable)

setwd("/home/AD_NDORMS/albaq/DML")
dir.create("descriptive", showWarnings = FALSE)

rds <- readRDS("aruum_covariates.rds")
data <- rds[["trial_data"]]
cov_names <- rds[["covariatesNames_trial"]]

cov_label <- function(v) {
  l <- paste0(cov_names$concept_name, " [", cov_names$window, "]")[match(v, cov_names$covariate)]
  ifelse(is.na(l), sub("^cov_", "", v), l)
}

data <- data |>
  mutate(
    treatment = factor(if_else(cohort_definition_id == 2L, 1L, 0L),
                       levels = c(0, 1), labels = c("EBRT", "Prostatectomy")),
    event     = if_else(!is.na(date_of_death), 1L, 0L),
    time      = if_else(!is.na(date_of_death), days_to_death, future_observation),
    years     = time / 365,
    year      = as.integer(format(as.Date(cohort_start_date), "%Y")),
    age_group = cut(age, breaks = c(-Inf, 60, 65, Inf), right = FALSE,
                    labels = c("<60", "60-64", "65+")),
    status    = factor(event, levels = c(0, 1), labels = c("Alive / censored", "Died"))
  )

cov_cols <- names(data)[startsWith(names(data), "cov_")]
t_num    <- as.integer(data$treatment == "Prostatectomy")
COLS     <- c(EBRT = "#C8601E", Prostatectomy = "#2A6496")

theme_set(theme_minimal(base_size = 13) +
            theme(panel.grid.minor = element_blank(), legend.position = "top"))

save_png <- function(p, name, w = 7, h = 5) {
  ggsave(file.path("descriptive", paste0(name, ".png")), p, width = w, height = h,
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
  agg_png(file.path("descriptive", paste0(name, ".png")), width = w, height = h,
          units = "in", res = 300, background = "white")
  grid.newpage()
  grid.draw(g)
  dev.off()
}


# SMD, prostatectomy - EBRT
smd <- function(x, t) {
  m1 <- mean(x[t == 1], na.rm = TRUE)
  m0 <- mean(x[t == 0], na.rm = TRUE)
  s  <- sqrt((var(x[t == 1], na.rm = TRUE) + var(x[t == 0], na.rm = TRUE)) / 2)
  if (is.na(s) || s == 0) s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) 0 else (m1 - m0) / s
}


# TABLE 1
fmt_mean <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
fmt_med  <- function(x, d = 1) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
  sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), q[1], q[2], q[3])
}
fmt_n    <- function(x) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))

groups <- list(Total = data,
               EBRT = filter(data, treatment == "EBRT"),
               Prostatectomy = filter(data, treatment == "Prostatectomy"))

row <- function(label, f, x = NULL) {
  c(label, sapply(groups, f), if (is.null(x)) "" else sprintf("%.2f", smd(x, t_num)))
}

rows <- list(
  row("N", function(d) as.character(nrow(d))),
  row("Age, mean (SD)", function(d) fmt_mean(d$age), data$age)
)
for (g in levels(data$age_group)) {
  rows[[length(rows) + 1]] <- row(paste0("Age ", g, ", n (%)"),
                                  function(d) fmt_n(d$age_group == g),
                                  as.numeric(data$age_group == g))
}
rows <- c(rows, list(
  row("PSA, mean (SD)", function(d) fmt_mean(d$psa_value), data$psa_value),
  row("PSA missing, n (%)", function(d) fmt_n(is.na(d$psa_value)), as.numeric(is.na(data$psa_value))),
  row("Year of cohort entry, median (IQR)", function(d) fmt_med(d$year, 0), data$year),
  row("Covariates per patient, median (IQR)", function(d) fmt_med(rowSums(d[, cov_cols])), rowSums(data[, cov_cols])),
  row("Deaths, n (%)", function(d) fmt_n(d$event == 1), data$event),
  row("Follow-up in years, median (IQR)", function(d) fmt_med(d$years), data$years)
))

table1 <- as.data.frame(do.call(rbind, rows))
names(table1) <- c("Characteristic", names(groups), "SMD")
print(table1, row.names = FALSE)
write.csv(table1, "descriptive/table1.csv", row.names = FALSE)
save_table(table1, "table1")


# TABLE 2: the covariates that differ most between groups
cov_table <- data.frame(
  covariate = cov_cols,
  EBRT_pct  = 100 * colMeans(data[t_num == 0, cov_cols]),
  RP_pct    = 100 * colMeans(data[t_num == 1, cov_cols]),
  SMD       = sapply(cov_cols, function(v) smd(data[[v]], t_num)),
  row.names = NULL
)
cov_table <- cov_table[order(-abs(cov_table$SMD)), ]
write.csv(cov_table, "descriptive/table_all_covariates_smd.csv", row.names = FALSE)

top20 <- head(cov_table, 20)
top20[, 2:4] <- round(top20[, 2:4], 2)
print(top20, row.names = FALSE)
write.csv(top20, "descriptive/table2_top20_covariates.csv", row.names = FALSE)

table2 <- data.frame(
  Covariate = sapply(cov_label(top20$covariate), function(x) paste(strwrap(x, 50), collapse = "\n")),
  `EBRT (%)` = sprintf("%.1f", top20$EBRT_pct),
  `Prostatectomy (%)` = sprintf("%.1f", top20$RP_pct),
  SMD = sprintf("%.2f", top20$SMD),
  check.names = FALSE
)
save_table(table2, "table2")

cat("Covariates with |SMD| > 0.1:", sum(abs(cov_table$SMD) > 0.1), "of", nrow(cov_table), "\n")


# PLOTS

# age
p <- ggplot(data, aes(age, fill = treatment)) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "Age at cohort entry (years)", y = "Density")
save_png(p, "01_age")

# PSA
p <- ggplot(filter(data, psa_value > 0), aes(psa_value, fill = treatment)) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_x_log10() +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "PSA at diagnosis (log scale)", y = "Density")
save_png(p, "02_psa")

# year of cohort entry
p <- ggplot(data, aes(year, fill = treatment)) +
  geom_bar() +
  scale_x_continuous(breaks = seq(min(data$year), max(data$year), by = 1)) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "Year of cohort entry", y = "Patients") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_png(p, "03_entry_year")

# follow-up
p <- ggplot(data, aes(years, fill = treatment)) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "Follow-up (years)", y = "Density")
save_png(p, "04_follow_up")

# Kaplan-Meier
km <- survfit(Surv(years, event) ~ treatment, data = data)
km_df <- tidy(km) |> mutate(treatment = sub("treatment=", "", strata))
p <- ggplot(km_df, aes(time, estimate, colour = treatment, fill = treatment)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA) +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = COLS, name = NULL) +
  scale_fill_manual(values = COLS, name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(0.7, 1)) +
  labs(x = "Years since cohort entry", y = "Survival")
save_png(p, "05_kaplan_meier")

# unweighted standardised differences, top 20 covariates
d20 <- head(cov_table, 20)
d20$covariate <- factor(cov_label(d20$covariate), levels = rev(cov_label(d20$covariate)))
p <- ggplot(d20, aes(SMD, covariate)) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = 2, colour = "grey50") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(size = 2.5, colour = "#16233A") +
  labs(x = "Standardised mean difference (prostatectomy - EBRT)", y = NULL)
save_png(p, "06_top20_smd", w = 10, h = 6)

# sparsity of the covs
prev <- data.frame(prevalence = 100 * colMeans(data[, cov_cols]))
p <- ggplot(prev, aes(prevalence)) +
  geom_histogram(bins = 40, fill = "#2A6496", colour = "white") +
  labs(x = "Prevalence of each covariate (%)", y = "Number of covariates")
save_png(p, "07_covariate_prevalence")

# number of covariates per patient
cnt <- data.frame(n_cov = rowSums(data[, cov_cols]), treatment = data$treatment)
p <- ggplot(cnt, aes(n_cov, fill = treatment)) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "Number of covariates present per patient", y = "Density")
save_png(p, "08_covariates_per_patient")


# SANKEY
flow <- data |> count(age_group, treatment, status)

p <- ggplot(flow, aes(axis1 = age_group, axis2 = treatment, axis3 = status, y = n)) +
  geom_alluvium(aes(fill = treatment), width = 1/5, alpha = 0.7) +
  geom_stratum(width = 1/5, fill = "grey95", colour = "grey40") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
  scale_x_discrete(limits = c("Age group", "Treatment", "Status"), expand = c(0.05, 0.05)) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(y = "Patients") +
  theme(panel.grid = element_blank())
save_png(p, "09_sankey_age_treatment_status", w = 9, h = 6)
