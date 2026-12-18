library(DBI)
library(RPostgres)
library(dplyr)
library(dbplyr)
library(here)
library(tibble)
library(tidyr)
library(omopgenerics)
library(CohortConstructor)
library(PatientProfiles)
library(CDMConnector)



#Connect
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



# import concepts
folder_path <- file.path(getwd(), "InclusionCriteria")
omopgenerics::logMessage(paste0("Reading codelists from: ", folder_path))
codelist <- omopgenerics::importCodelist(paste0(folder_path), "csv")

codelist_treatment <- list("ebrt" = codelist$ebrt, "radical_prostatectomy" = codelist$radical_prostatectomy)
codelist_early_stage <- list("t1_t2" = c(codelist$t1, codelist$t2), "stage1_2" = codelist$stage1_2)
codelist_advanced_stage <- list("t3_t4" = codelist$t3_t4, "stage3_4" = codelist$stage3_4)

# negative control outcomes: one csv per outcome in the NCO folder
codelist_nco <- omopgenerics::importCodelist(file.path(getwd(), "NCO"), "csv")

if (grepl("gold", dbName)) {
  dir_excluded_subjects <- file.path(getwd(), "cdm_gold_p22_001867_person_id_all.csv")
  excluded_subjects <- utils::read.csv(dir_excluded_subjects, header = TRUE)$person_id
} else if (grepl("aurum", dbName)) {
  dir_excluded_subjects <- file.path(getwd(), "cdm_aurum_p22_001867_person_id_all.csv")
  excluded_subjects <- utils::read.csv(dir_excluded_subjects, header = TRUE)$person_id
} else {
  excluded_subjects <- character(0)
}

# Cohort construction

omopgenerics::logMessage("Building age restricted prostate cancer cohort (50-69)")
cdm$prostate_cancer_age_50_69 <- CohortConstructor::conceptCohort(cdm,
                                                                  conceptSet = list("prostate_cancer" = codelist$prostate_cancer),
                                                                  name = "prostate_cancer_age_50_69") |>
  CohortConstructor::requireIsFirstEntry() |>
  CohortConstructor::requireDemographics(sex = "Male",
                                         ageRange = list(c(50, 69)),
                                         minPriorObservation = 365,
                                         indexDate = "cohort_start_date")

omopgenerics::logMessage("Building PSA measurements cohort")
cdm[["psa_values"]] <- cdm$measurement |>
  dplyr::filter(.data$measurement_concept_id %in% codelist$psa) |>
  dplyr::select("person_id", "measurement_date", "value_as_number") |>
  dplyr::mutate(measurement_date = as.Date(.data$measurement_date)) |>
  dplyr::group_by(.data$person_id, .data$measurement_date) |>
  dplyr::summarise(
    min_val = min(.data$value_as_number, na.rm = TRUE),
    max_val = max(.data$value_as_number, na.rm = TRUE),
    all_na  = dplyr::if_else(sum(as.integer(!is.na(.data$value_as_number))) == 0L, TRUE, FALSE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    value_as_number = dplyr::case_when(
      all_na ~ NA_real_,
      min_val == max_val ~ min_val,
      TRUE ~ NA_real_
    )
  ) |>
  dplyr::filter(!is.na(.data$value_as_number)) |>
  dplyr::select("subject_id" = "person_id", "cohort_start_date" = "measurement_date",
                "cohort_end_date" = "measurement_date", "psa_value" = "value_as_number") |>
  dplyr::mutate("cohort_definition_id" = 1L) |>
  dplyr::group_by(.data$subject_id, .data$cohort_start_date) |>
  dplyr::filter(dplyr::row_number() == 1) |>
  dplyr::ungroup() |>
  PatientProfiles::filterInObservation(indexDate = "cohort_start_date") |>
  dplyr::compute(name = "psa_values") |>
  omopgenerics::newCohortTable(cohortSetRef = tibble::tibble(cohort_definition_id = 1,
                                                             cohort_name = "psa_values"))

cdm[["psa_values_rwd"]] <- cdm[["psa_values"]] |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("treatment" = unname(unlist(codelist_treatment))),
                                             name = "psa_values_rwd",
                                             window = c(0, 180)) |>
  CohortConstructor::requireIsLastEntry() |>
  PatientProfiles::addCategories(variable = "psa_value",
                                 categories = list("latest_psa_value" = list(
                                   "<3"        = c(0, 2.99),
                                   "3 to 5.99" = c(3, 5.99),
                                   "6 to 9.99" = c(6, 9.99),
                                   "10 to 19.99" = c(10, 19.99),
                                   "20 to 39.99" = c(20, 39.99),
                                   ">40"       = c(40, Inf)
                                 )),
                                 name = "psa_values_rwd")

cdm[["psa_values_trial"]] <- cdm[["psa_values"]] |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("treatment" = unname(unlist(codelist_treatment))),
                                             name = "psa_values_trial",
                                             window = c(0, 180)) |>
  CohortConstructor::requireIsLastEntry() |>
  PatientProfiles::addCategories(variable = "psa_value",
                                 categories = list("latest_psa_value" = list(
                                   "<3"        = c(0, 2.99),
                                   "3 to 5.99" = c(3, 5.99),
                                   "6 to 9.99" = c(6, 9.99),
                                   "10 to 19.99" = c(10, 19.99),
                                   "20 to 39.99" = c(20, 39.99),
                                   ">40"       = c(40, Inf)
                                 )),
                                 name = "psa_values_trial")

cdm$psa_trial <- cdm$psa_values_trial |>
  dplyr::filter(.data$psa_value <= 19.99 & .data$psa_value >= 3) |>
  dplyr::compute(name = "psa_trial")

omopgenerics::logMessage("Building early-stage cohort")
cdm$early_stage <- CohortConstructor::conceptCohort(cdm, conceptSet = codelist_early_stage, name = "early_stage") |>
  PatientProfiles::addConceptIntersectDate(conceptSet = list("treatment" = unname(unlist(codelist_treatment))),
                                           nameStyle = "treatment_date", name = "early_stage")

cdm$early_stage_trial <- cdm$early_stage |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("m0" = codelist$m0),
                                             window = c(-180, 0),
                                             indexDate = "treatment_date",
                                             cohortId = "t1_t2",
                                             intersections = c(1, Inf),
                                             name = "early_stage_trial") |>
  CohortConstructor::unionCohorts(name = "early_stage_trial")

cdm$early_stage_rwd <- cdm$early_stage |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("m0" = codelist$m0),
                                             window = c(-Inf, 0),
                                             indexDate = "treatment_date",
                                             cohortId = "t1_t2",
                                             intersections = c(1, Inf),
                                             name = "early_stage_rwd") |>
  CohortConstructor::unionCohorts(name = "early_stage_rwd")

omopgenerics::logMessage("Building advanced-stage cohort")
cdm$advanced_stage <- CohortConstructor::conceptCohort(cdm, conceptSet = codelist_advanced_stage, name = "advanced_stage") |>
  PatientProfiles::addConceptIntersectDate(conceptSet = list("treatment" = unname(unlist(codelist_treatment))),
                                           nameStyle = "{concept_name}_date", name = "advanced_stage")

cdm$advanced_stage_trial <- cdm$advanced_stage |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("m1" = codelist$m1),
                                             window = c(-180, 0),
                                             indexDate = "treatment_date",
                                             cohortId = "t3_t4",
                                             intersections = c(1, Inf),
                                             name = "advanced_stage_trial") |>
  CohortConstructor::unionCohorts(name = "advanced_stage_trial")

cdm$advanced_stage_rwd <- cdm$advanced_stage |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("m1" = codelist$m1),
                                             window = c(-Inf, 0),
                                             indexDate = "treatment_date",
                                             cohortId = "t3_t4",
                                             intersections = c(1, Inf),
                                             name = "advanced_stage_rwd") |>
  CohortConstructor::unionCohorts(name = "advanced_stage_rwd")

omopgenerics::logMessage("Instatiating trial cohort with all eligibility checks")
cdm$optima_pc_trial <- CohortConstructor::conceptCohort(cdm, conceptSet = codelist_treatment, name = "optima_pc_trial") |>
  CohortConstructor::requireIsFirstEntry() |>
  dplyr::compute(name = "optima_pc_trial_tmp") |>
  dplyr::group_by(.data$subject_id) |>
  dplyr::slice_min(.data$cohort_start_date) |>
  dplyr::ungroup() |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("rp_to_exclude" = codelist$rp_exclude),
                                             window = c(-Inf, 0),
                                             intersections = c(0, 0),
                                             cohortId = "radical_prostatectomy") |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "prostate_cancer_age_50_69",
                                            window = c(-180, 0),
                                            intersections = c(1, Inf)) |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("pc_to_exclude" = codelist$prostate_cancer_exclude),
                                             window = c(-Inf, 0),
                                             intersections = c(0, 0)) |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "early_stage_trial",
                                            window = c(-180, 0),
                                            intersections = c(1, Inf),
                                            cohortId = NULL,
                                            indexDate = "cohort_start_date",
                                            targetStartDate = "cohort_start_date",
                                            targetEndDate = "cohort_start_date") |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "advanced_stage_trial",
                                            window = c(-Inf, 0),
                                            intersections = 0,
                                            cohortId = NULL,
                                            indexDate = "cohort_start_date",
                                            targetStartDate = "cohort_start_date",
                                            targetEndDate = "cohort_start_date") |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "psa_trial",
                                            window = c(-180, 0),
                                            intersections = c(1, Inf),
                                            cohortId = NULL,
                                            targetCohortId = NULL,
                                            indexDate = "cohort_start_date",
                                            targetStartDate = "cohort_start_date",
                                            targetEndDate = "cohort_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("adt_or_antiandrogens" = codelist$adt_or_antiandrogens),
                                             window = c(-Inf, 0),
                                             intersections = 0,
                                             cohortId = "radical_prostatectomy",
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_end_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("adt_or_antiandrogens" = codelist$adt_or_antiandrogens),
                                             window = c(-Inf, -181),
                                             intersections = 0,
                                             cohortId = "ebrt",
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_end_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("other hormones" = codelist$other_hormones),
                                             window = c(-Inf, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_end_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("Malignancy except non-melanoma skin cancer" = codelist$`Malignancy except non-melanoma`),
                                             window = c(-Inf, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("copd" = codelist$copd),
                                             window = c(-365, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("heart failure" = codelist$heart_failure),
                                             window = c(-365, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("mi" = codelist$mi),
                                             window = c(-365, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("stroke" = codelist$stroke),
                                             window = c(-365, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("Kidney dialysis or transplantation" = codelist$kidney_dialysis_transplantation),
                                             window = c(-Inf, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("Bilateral hip replacement" = codelist$bilateral_hip_replacement),
                                             window = c(-Inf, 0),
                                             intersections = 0,
                                             cohortId = NULL,
                                             indexDate = "cohort_start_date",
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date") |>
  dplyr::filter(!(.data$subject_id %in% excluded_subjects)) |>
  omopgenerics::recordCohortAttrition(reason = "Exclude subjects with records related to female conditions") |>
  dplyr::group_by(subject_id) |>
  dplyr::filter(dplyr::n() == 1) |>
  dplyr::ungroup() |>
  omopgenerics::recordCohortAttrition(reason = "Exclude subjects both treatment the same day") |>
  dplyr::left_join(cdm$psa_trial |> dplyr::select("subject_id", "psa_value"), by = "subject_id") |>
  dplyr::compute(name = "optima_pc_trial") |>
  CohortConstructor::renameCohort(cohortId = c("ebrt", "radical_prostatectomy"),
                                  newCohortName = c("rt_optima_pc_trial", "rp_optima_pc_trial"))

omopgenerics::logMessage("Completed: optima_pc_trial")

print(omopgenerics::settings(cdm$optima_pc_trial)) 

omopgenerics::logMessage("Adding age and death columns to optima_pc_trial")
cdm$optima_pc_trial <- cdm$optima_pc_trial |>
  PatientProfiles::addAge(indexDate = "cohort_start_date", name = "optima_pc_trial") |>
  PatientProfiles::addDeathDate(name = "optima_pc_trial") |>
  PatientProfiles::addDeathDays(name = "optima_pc_trial") |>
  PatientProfiles::addFutureObservation(indexDate = "cohort_start_date", name = "optima_pc_trial")

omopgenerics::logMessage("Constructing rwd cohort with eligibility checks")
cdm$optima_pc_rwd <- CohortConstructor::conceptCohort(cdm, conceptSet = codelist_treatment, name = "optima_pc_rwd") |>
  CohortConstructor::requireSex(sex = "Male") |>
  CohortConstructor::requireIsFirstEntry() |>
  dplyr::group_by(.data$subject_id) |>
  dplyr::slice_min(.data$cohort_start_date) |>
  dplyr::ungroup() |>
  dplyr::compute(name = "optima_pc_rwd") |>
  CohortConstructor::requirePriorObservation(minPriorObservation = 365) |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("rp_to_exclude" = codelist$rp_exclude),
                                             window = c(-Inf, 0),
                                             intersections = c(0, 0),
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date",
                                             cohortId = "radical_prostatectomy") |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("Prostate cancer conditions" = codelist$prostate_cancer),
                                             window = c(-Inf, 0),
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date",
                                             intersections = c(1, Inf)) |>
  CohortConstructor::requireConceptIntersect(conceptSet = list("pc_to_exclude" = codelist$prostate_cancer_exclude),
                                             targetStartDate = "event_start_date",
                                             targetEndDate = "event_start_date",
                                             window = c(-Inf, 0),
                                             intersections = c(0, 0)) |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "early_stage_rwd",
                                            targetStartDate = "cohort_start_date",
                                            targetEndDate = "cohort_start_date",
                                            window = c(-Inf, 0),
                                            intersections = c(1, Inf)) |>
  CohortConstructor::requireCohortIntersect(targetCohortTable = "advanced_stage_rwd",
                                            targetStartDate = "cohort_start_date",
                                            targetEndDate = "cohort_start_date",
                                            window = c(-Inf, 0),
                                            intersections = 0) |>
  dplyr::filter(!(.data$subject_id %in% excluded_subjects)) |>
  omopgenerics::recordCohortAttrition(reason = "Exclude subjects with records related to female conditions") |>
  dplyr::group_by(subject_id) |>
  dplyr::filter(dplyr::n() == 1) |>
  dplyr::ungroup() |>
  omopgenerics::recordCohortAttrition(reason = "Exclude subjects both treatment the same day") |>
  dplyr::compute(name = "optima_pc_rwd") |>
  CohortConstructor::renameCohort(cohortId = c("ebrt", "radical_prostatectomy"),
                                  newCohortName = c("rt_optima_pc_rwd", "rp_optima_pc_rwd"))

omopgenerics::logMessage("Completed: optima_pc_rwd")

omopgenerics::logMessage("Adding age and death columns to optima_pc_rwd")
cdm$optima_pc_rwd <- cdm$optima_pc_rwd |>
  PatientProfiles::addAge(indexDate = "cohort_start_date", name = "optima_pc_rwd") |>
  PatientProfiles::addDeathDate(name = "optima_pc_rwd") |>
  PatientProfiles::addDeathDays(name = "optima_pc_rwd") |>
  PatientProfiles::addFutureObservation(indexDate = "cohort_start_date", name = "optima_pc_rwd")

omopgenerics::logMessage("Splitting rwd cohort by age: 50-69")
cdm$optima_pc_rwd_50_69 <- cdm$optima_pc_rwd |>
  CohortConstructor::requireAge(ageRange = list(c(50, 69)), name = "optima_pc_rwd_50_69") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_rwd", "rp_optima_pc_rwd"),
                                  newCohortName = c("rt_optima_pc_rwd_50_69", "rp_optima_pc_rwd_50_69"))

omopgenerics::logMessage("Splitting rwd cohort by age: 70+")
cdm$optima_pc_rwd_70_inf <- cdm$optima_pc_rwd |>
  CohortConstructor::requireAge(ageRange = list(c(70, Inf)), name = "optima_pc_rwd_70_inf") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_rwd", "rp_optima_pc_rwd"),
                                  newCohortName = c("rt_optima_pc_rwd_70_inf", "rp_optima_pc_rwd_70_inf"))

omopgenerics::logMessage("Creating calendar-restricted subsets: 2010-2020")
cdm$optima_pc_trial_2010_2020 <- cdm$optima_pc_trial |>
  CohortConstructor::requireInDateRange(dateRange = as.Date(c("2010-01-01", "2019-12-31")),
                                        name = "optima_pc_trial_2010_2020") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_trial", "rp_optima_pc_trial"),
                                  newCohortName = c("rt_optima_pc_trial_2010_2020", "rp_optima_pc_trial_2010_2020"))

cdm$optima_pc_rwd_2010_2020 <- cdm$optima_pc_rwd |>
  CohortConstructor::requireInDateRange(dateRange = as.Date(c("2010-01-01", "2019-12-31")),
                                        name = "optima_pc_rwd_2010_2020") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_rwd", "rp_optima_pc_rwd"),
                                  newCohortName = c("rt_optima_pc_rwd_2010_2020", "rp_optima_pc_rwd_2010_2020"))

cdm$optima_pc_rwd_50_69_2010_2020 <- cdm$optima_pc_rwd_50_69 |>
  CohortConstructor::requireInDateRange(dateRange = as.Date(c("2010-01-01", "2019-12-31")),
                                        name = "optima_pc_rwd_50_69_2010_2020") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_rwd_50_69", "rp_optima_pc_rwd_50_69"),
                                  newCohortName = c("rt_optima_pc_rwd_50_69_2010_2020", "rp_optima_pc_rwd_50_69_2010_2020"))

cdm$optima_pc_rwd_70_inf_2010_2020 <- cdm$optima_pc_rwd_70_inf |>
  CohortConstructor::requireInDateRange(dateRange = as.Date(c("2010-01-01", "2019-12-31")),
                                        name = "optima_pc_rwd_70_inf_2010_2020") |>
  CohortConstructor::renameCohort(cohortId = c("rt_optima_pc_rwd_70_inf", "rp_optima_pc_rwd_70_inf"),
                                  newCohortName = c("rt_optima_pc_rwd_70_inf_2010_2020", "rp_optima_pc_rwd_70_inf_2010_2020"))

omopgenerics::logMessage("All cohort constructions finished")

# extracting drugs and conditions of covariates
# ara es fa per cada cohort per separat, amb el seu propi llindar del 0.5%

build_covariates_for_cohort <- function(cdm, cohort_table, table_label) {
  
  logMessage(paste0("Building covariates for: ", table_label))
  
  tp <- tmpPrefix() # table creation with a common prefix. All tables will start in the same way.
  nm <- uniqueTableName(prefix = tp)
  
  individuals <- cohort_table |>
    rename("person_id" = "subject_id") |>
    select("person_id", "cohort_start_date") |>
    distinct() |>
    compute(name = uniqueTableName(prefix = tp))
  
  minRecords <- individuals |>
    tally() |>
    pull() * 0.005
  # condicio de que tots els individus que tinguin menys d'aquest 0.5% fora
  # (calculat sobre aquesta cohort en concret, no sobre la poblacio base)
  
  logMessage("Extract conditions")
  conditions <- cdm$condition_occurrence |>
    select("person_id", "concept_id" = "condition_concept_id", "condition_start_date") |>
    inner_join(
      individuals |>
        select("person_id", "cohort_start_date"),
      by = "person_id"
    ) |>
    filter(condition_start_date < cohort_start_date) |>
    mutate(days = date_count_between(start = cohort_start_date, end = condition_start_date)) |>
    select("person_id", "concept_id", "days") |>
    compute(name = nm)
  
  conditions <- conditions |>
    inner_join(
      conditions |>
        group_by(concept_id) |>
        summarise(n = n_distinct(person_id)) |>
        filter(n > minRecords & concept_id != 0) |> # concept id: no a ommop
        select("concept_id"),
      by = "concept_id"
    ) |>
    compute(name = nm) |>
    mutate(window = case_when(
      days < -365 ~ "any_to_m366",
      days < -30 ~ "m365_to_m31",
      .default = "m30_to_m1"
    )) |>
    distinct(person_id, concept_id, window) |>
    collect()
  
  # conditions, ho puc guardar en csv i després fer servir python
  logMessage("Extract drugs")
  drugs <- cdm$drug_exposure |>
    select("person_id", "concept_id" = "drug_concept_id", "drug_exposure_start_date") |>
    inner_join(
      individuals |>
        select("person_id", "cohort_start_date"),
      by = "person_id"
    ) |>
    filter(drug_exposure_start_date < cohort_start_date) |>
    mutate(days = date_count_between(start = cohort_start_date, end = drug_exposure_start_date)) |>
    select("person_id", "concept_id", "days") |>
    filter(days >= -365) |>
    compute(name = nm)
  
  drugs <- drugs |>
    inner_join(
      drugs |>
        group_by(concept_id) |>
        summarise(n = n_distinct(person_id)) |>
        filter(n > minRecords & concept_id != 0) |>
        select("concept_id"),
      by = "concept_id"
    ) |>
    compute(name = nm) |>
    mutate(window = case_when(
      days < -30 ~ "m365_to_m31",
      .default = "m30_to_m1"
    )) |>
    distinct(person_id, concept_id, window) |>
    collect()
  
  covariates <- drugs |>
    union_all(conditions) |>
    mutate(covariate = paste0("cov_", concept_id, "_win_", window))
  rm(drugs, conditions)
  
  logMessage("Covariates names")
  covs <- covariates |>
    distinct(concept_id) |>
    pull()
  
  covariatesNames <- covariates |>
    distinct(covariate, concept_id, window) |>
    inner_join(
      cdm$concept |>
        filter(concept_id %in% covs) |>
        select("concept_id", "concept_name") |>
        collect(),
      by = "concept_id"
    ) |>
    mutate(
      concept_name = paste0(concept_name, " (", concept_id, ")"),
      window = case_when(
        window == "any_to_m366" ~ "-Inf to -366",
        window == "m365_to_m31" ~ "-365 to -31",
        window == "m30_to_m1" ~ "-30 to -1"
      )
    ) |>
    select("covariate", "concept_name", "window")
  
  covariates <- covariates |>
    select(!c("concept_id", "window")) |>
    distinct()
  
  # Binary Matrix
  logMessage("Building 0/1 covariate matrix")
  
  covariate_matrix <- covariates |>
    mutate(value = 1L) |>
    tidyr::pivot_wider(
      id_cols     = person_id,
      names_from  = covariate,
      values_from = value,
      values_fill = 0L
    )
  
  all_ids <- individuals |>
    select(person_id) |>
    distinct() |>
    collect()
  
  covariate_matrix <- all_ids |>
    left_join(covariate_matrix, by = "person_id") |>
    mutate(across(-person_id, ~ tidyr::replace_na(.x, 0L)))
  
  logMessage("Joining covariates to cohort")
  
  final_data <- cohort_table |>
    collect() |>
    rename("person_id" = "subject_id") |>
    left_join(covariate_matrix, by = "person_id") |>
    mutate(across(starts_with("cov_"), ~ tidyr::replace_na(.x, 0L)))
  
  CDMConnector::dropSourceTable(cdm, dplyr::starts_with(tp))
  
  list(
    data             = final_data,
    covariate_matrix = covariate_matrix,
    covariatesNames  = covariatesNames
  )
}

# first date after the index date of each negative control outcome

build_nco_dates <- function(cdm, cohort_table, codelists) {
  
  logMessage("Building negative control outcome dates")
  
  tp <- tmpPrefix()
  
  individuals <- cohort_table |>
    rename("person_id" = "subject_id") |>
    select("person_id", "cohort_start_date") |>
    distinct() |>
    compute(name = uniqueTableName(prefix = tp))
  
  # the concepts of each outcome and all their descendants
  descendants <- cdm$concept_ancestor |>
    filter(ancestor_concept_id %in% !!unique(unlist(codelists))) |>
    select("ancestor_concept_id", "descendant_concept_id") |>
    collect()
  
  # first date of each condition after the index date
  events <- cdm$condition_occurrence |>
    select("person_id", "concept_id" = "condition_concept_id", "condition_start_date") |>
    filter(concept_id %in% !!unique(descendants$descendant_concept_id)) |>
    inner_join(individuals, by = "person_id") |>
    filter(condition_start_date > cohort_start_date) |>
    group_by(person_id, concept_id) |>
    summarise(first_date = min(condition_start_date, na.rm = TRUE), .groups = "drop") |>
    collect() |>
    mutate(person_id = as.numeric(person_id), first_date = as.Date(first_date))
  
  nco_dates <- individuals |>
    select("person_id") |>
    distinct() |>
    collect() |>
    mutate(person_id = as.numeric(person_id))
  
  for (nm in names(codelists)) {
    concepts <- descendants$descendant_concept_id[descendants$ancestor_concept_id %in% codelists[[nm]]]
    fd <- events |>
      filter(concept_id %in% concepts) |>
      group_by(person_id) |>
      summarise(first_date = min(first_date), .groups = "drop")
    nco_dates[[nm]] <- fd$first_date[match(nco_dates$person_id, fd$person_id)]
  }
  
  CDMConnector::dropSourceTable(cdm, dplyr::starts_with(tp))
  
  nco_dates
}

# cohorts
result_trial <- build_covariates_for_cohort(cdm, cdm$optima_pc_trial, "optima_pc_trial")
result_rwd   <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd, "optima_pc_rwd")

nco_dates_trial <- build_nco_dates(cdm, cdm$optima_pc_trial, codelist_nco)

# subgroups per age
result_rwd_50_69  <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd_50_69, "optima_pc_rwd_50_69")
result_rwd_70_inf <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd_70_inf, "optima_pc_rwd_70_inf")

# subgroups per period (2010-2020)
result_trial_2010_2020 <- build_covariates_for_cohort(cdm, cdm$optima_pc_trial_2010_2020, "optima_pc_trial_2010_2020")
result_rwd_2010_2020   <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd_2010_2020, "optima_pc_rwd_2010_2020")

# subgroups per age and period
result_rwd_50_69_2010_2020  <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd_50_69_2010_2020, "optima_pc_rwd_50_69_2010_2020")
result_rwd_70_inf_2010_2020 <- build_covariates_for_cohort(cdm, cdm$optima_pc_rwd_70_inf_2010_2020, "optima_pc_rwd_70_inf_2010_2020")

#save
saveRDS(
  list(
    trial_data                = result_trial$data,
    nco_dates_trial           = nco_dates_trial,
    rwd_data                  = result_rwd$data,
    rwd_data_50_69             = result_rwd_50_69$data,
    rwd_data_70_inf            = result_rwd_70_inf$data,
    trial_data_2010_2020       = result_trial_2010_2020$data,
    rwd_data_2010_2020         = result_rwd_2010_2020$data,
    rwd_data_50_69_2010_2020   = result_rwd_50_69_2010_2020$data,
    rwd_data_70_inf_2010_2020  = result_rwd_70_inf_2010_2020$data,
    
    covariate_matrix_trial               = result_trial$covariate_matrix,
    covariate_matrix_rwd                 = result_rwd$covariate_matrix,
    covariate_matrix_rwd_50_69           = result_rwd_50_69$covariate_matrix,
    covariate_matrix_rwd_70_inf          = result_rwd_70_inf$covariate_matrix,
    covariate_matrix_trial_2010_2020     = result_trial_2010_2020$covariate_matrix,
    covariate_matrix_rwd_2010_2020       = result_rwd_2010_2020$covariate_matrix,
    covariate_matrix_rwd_50_69_2010_2020 = result_rwd_50_69_2010_2020$covariate_matrix,
    covariate_matrix_rwd_70_inf_2010_2020 = result_rwd_70_inf_2010_2020$covariate_matrix,
    
    covariatesNames_trial               = result_trial$covariatesNames,
    covariatesNames_rwd                 = result_rwd$covariatesNames,
    covariatesNames_rwd_50_69           = result_rwd_50_69$covariatesNames,
    covariatesNames_rwd_70_inf          = result_rwd_70_inf$covariatesNames,
    covariatesNames_trial_2010_2020     = result_trial_2010_2020$covariatesNames,
    covariatesNames_rwd_2010_2020       = result_rwd_2010_2020$covariatesNames,
    covariatesNames_rwd_50_69_2010_2020 = result_rwd_50_69_2010_2020$covariatesNames,
    covariatesNames_rwd_70_inf_2010_2020 = result_rwd_70_inf_2010_2020$covariatesNames
  ),
  "aruum_covariates.rds"
)



CDMConnector::cdmDisconnect(cdm)