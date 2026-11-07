setwd("/home/AD_NDORMS/albaq/DML")

con <- DBI::dbConnect(
  drv      = RPostgres::Postgres(),
  dbname   = "dataset",
  host     = ,
  port     = 5432,
  user     = "username",
  password = "password"
)

dbName <- "dataset"

cdm <- CDMConnector::cdmFromCon(
  con             = con,
  cdmSchema       = "public",
  writeSchema     = "results",
  writePrefix     = "prefix", 
  .softValidation = TRUE
)

cdm$observation_period <- cdm$observation_period |>
  dplyr::filter(.data$period_type_concept_id == 32882)




trial <- readRDS("aruum_covariates.rds")[["trial_data"]]
ids <- as.numeric(trial$person_id)

idx <- trial |> transmute(person_id = as.numeric(person_id), cohort_start_date)

# all conditions of the trial patients after the index date
cond_all <- cdm$condition_occurrence |>
  filter(person_id %in% ids) |>
  select(person_id, concept_id = condition_concept_id, condition_start_date) |>
  collect() |>
  mutate(person_id = as.numeric(person_id)) |>
  inner_join(idx, by = "person_id") |>
  mutate(condition_start_date = as.Date(condition_start_date),
         days = as.numeric(condition_start_date - as.Date(cohort_start_date))) |>
  filter(concept_id != 0, days >= 1)

# first date of each condition for each patient
first_events <- cond_all |>
  group_by(person_id, concept_id) |>
  summarise(first_date = min(condition_start_date), .groups = "drop")

# top 100 conditions by number of patients
top100 <- first_events |>
  count(concept_id, name = "n_patients", sort = TRUE) |>
  slice_head(n = 100)

concept_names <- cdm$concept |>
  filter(concept_id %in% top100$concept_id) |>
  select(concept_id, concept_name) |>
  collect()

top100 <- top100 |> left_join(concept_names, by = "concept_id")
print(top100, n = 100)
write.csv(top100, "nco_top100.csv", row.names = FALSE)


nco_dates <- data.frame(person_id = as.character(trial$person_id))
for (cid in top100$concept_id) {
  fd <- first_events[first_events$concept_id == cid, ]
  nco_dates[[paste0("nco_", cid)]] <- fd$first_date[match(ids, fd$person_id)]
}
colSums(!is.na(nco_dates[, -1]))
saveRDS(nco_dates, "nco_dates_top100.rds")
