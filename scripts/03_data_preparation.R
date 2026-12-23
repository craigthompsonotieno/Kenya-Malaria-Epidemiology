
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 03_data_preparation.R
# PURPOSE: Data preparation, harmonisation and integration
# ============================================================
# 1. Initialise Data Preparation ----
## 1.1. Load Required Libraries ----
library(tidyverse)
library(haven)
library(labelled)
library(janitor)
library(lubridate)
library(sf)
library(survey)
library(here)

## 1.2. Load Acquired Datasets ----
if (!exists("all_datasets") || !exists("survey_datasets")) source(here("scripts/01_data_acquisition.R"))
stopifnot(length(all_datasets) == 17L)

## 1.3. Configure Output Directories ----
processed_dir <- here("data/processed/analytical")
spatial_dir <- here("data/processed/spatial")
preparation_dir <- here("outputs/tables/preparation")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(spatial_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preparation_dir, recursive = TRUE, showWarnings = FALSE)

## 1.4. Record Execution Start ----
preparation_start <- Sys.time()


# 2. Define Data Preparation Functions ----
## 2.1. Define Numeric Conversion Function ----
to_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

## 2.2. Define County Name Normalisation Function ----
normalise_county <- function(x) {
  x <- str_to_lower(str_squish(as.character(x)))
  x <- str_remove(x, "\\s+county$")
  x <- str_replace_all(x, "[^a-z0-9]", "")
  x[x == ""] <- NA_character_
  x
}

## 2.3. Define Cluster Identifier Normalisation Function ----
normalise_cluster <- function(x) {
  x <- str_trim(as.character(x))
  x[x == ""] <- NA_character_
  numeric_id <- !is.na(x) & str_detect(x, "^[0-9]+$")
  x[numeric_id] <- str_replace(x[numeric_id], "^0+(?=[0-9])", "")
  x
}

## 2.4. Define Identifier Detection Function ----
find_identifier <- function(data, candidates) {
  matched <- names(data)[match(tolower(candidates), tolower(names(data)))]
  matched <- matched[!is.na(matched)]
  if (!length(matched)) return(NA_character_)
  matched[1]
}

## 2.5. Define Variable Label Extraction Function ----
get_label <- function(x) {
  label <- attr(x, "label")
  if (is.null(label)) return(NA_character_)
  as.character(label)
}

## 2.6. Define Value Label Extraction Function ----
extract_value_labels <- function(data, dataset_name, variables) {
  variables <- intersect(variables, names(data))
  map_dfr(variables, function(variable) {
    labels <- attr(data[[variable]], "labels")
    if (is.null(labels)) return(tibble(Dataset = dataset_name, Variable = variable, Value = NA_real_, Value_Label = NA_character_))
    tibble(Dataset = dataset_name, Variable = variable, Value = as.numeric(labels), Value_Label = names(labels))
  })
}

## 2.7. Define Record Identifier Validation Function ----
assert_unique_keys <- function(data, keys, dataset_name) {
  if (inherits(data, "sf")) data <- st_drop_geometry(data)
  if (!all(keys %in% names(data))) stop("Missing identifiers in ", dataset_name)
  key_data <- dplyr::select(data, all_of(keys))
  if (any(!complete.cases(key_data))) stop("Missing record identifiers in ", dataset_name)
  if (anyDuplicated(key_data) > 0) stop("Duplicate record identifiers in ", dataset_name)
  invisible(TRUE)
}

## 2.8. Define Required Variable Validation Function ----
require_variables <- function(data, variables, dataset_name) {
  missing_variables <- setdiff(variables, names(data))
  if (length(missing_variables)) stop(dataset_name, ": missing variables: ", paste(missing_variables, collapse = ", "))
  invisible(TRUE)
}

## 2.9. Define Dataset Inventory Function ----
generate_inventory <- function(datasets) {
  tibble(Dataset = names(datasets), Observations = map_int(datasets, nrow), Variables = map_int(datasets, ncol), Size_MB = map_dbl(datasets, ~ round(as.numeric(object.size(.x)) / 1024^2, 2)))
}


# 3. Prepare Administrative Boundaries ----
## 3.1. Identify County Name Variable ----
county_name_variable <- find_identifier(kenya_adm1, c("ADM1_EN", "ADM1_NAME", "COUNTY", "COUNTY_NAM", "NAME_1", "NAME"))
if (is.na(county_name_variable)) stop("County name variable unavailable.")

## 3.2. Standardise County Identifiers ----
county_boundaries <- kenya_adm1 %>% mutate(county_name = as.character(.data[[county_name_variable]]), county_id = normalise_county(county_name))

## 3.3. Identify Surveillance Counties ----
surveillance_county_names <- malaria_surveillance %>% clean_names() %>% pull(county) %>% normalise_county() %>% unique()
stopifnot(length(surveillance_county_names) == 47L, !anyNA(surveillance_county_names))

## 3.4. Identify Excluded Territorial Features ----
excluded_boundaries <- county_boundaries %>% filter(!county_id %in% surveillance_county_names)
excluded_boundary_inventory <- excluded_boundaries %>% st_drop_geometry() %>% select(county_name, county_id)
print(excluded_boundary_inventory)

## 3.5. Construct Analytical County Boundaries ----
kenya_counties_clean <- county_boundaries %>% filter(county_id %in% surveillance_county_names) %>% select(county_id, county_name)
stopifnot(nrow(kenya_counties_clean) == 47L)
assert_unique_keys(kenya_counties_clean, "county_id", "County boundaries")

## 3.6. Repair County Geometries ----
stopifnot(!is.na(st_crs(kenya_counties_clean)))
kenya_counties_clean <- kenya_counties_clean %>% st_transform(4326) %>% st_make_valid()
kenya_counties_clean <- st_collection_extract(kenya_counties_clean, "POLYGON", warn = FALSE)
kenya_counties_clean <- kenya_counties_clean %>% group_by(county_id, county_name) %>% summarise(.groups = "drop") %>% st_make_valid()
kenya_counties_clean <- st_cast(kenya_counties_clean, "MULTIPOLYGON", warn = FALSE)

## 3.7. Construct National Analytical Boundary ----
kenya_national_clean <- st_sf(country = "Kenya", geometry = st_union(st_geometry(kenya_counties_clean)))
kenya_national_clean <- st_make_valid(kenya_national_clean)

## 3.8. Repair Sub-County Geometries ----
kenya_subcounties_clean <- kenya_adm2 %>% st_transform(4326) %>% st_make_valid()

## 3.9. Validate Prepared Spatial Boundaries ----
prepared_boundaries <- list(National = kenya_national_clean, County = kenya_counties_clean, Subcounty = kenya_subcounties_clean)
boundary_preparation_summary <- imap_dfr(prepared_boundaries, function(data, dataset_name) {
  validity <- st_is_valid(data)
  tibble(Dataset = dataset_name, Features = nrow(data), Valid_Geometries = sum(validity, na.rm = TRUE), Invalid_Geometries = sum(!validity, na.rm = TRUE), Unknown_Validity = sum(is.na(validity)), Empty_Geometries = sum(st_is_empty(data)), EPSG = st_crs(data)$epsg)
})
print(boundary_preparation_summary, n = Inf)
stopifnot(nrow(kenya_counties_clean) == 47L)
stopifnot(all(st_is_valid(kenya_counties_clean)))
stopifnot(!any(st_is_empty(kenya_counties_clean)))


# 4. Prepare Malaria Surveillance Data ----
## 4.1. Standardise Variable Names ----
malaria_county_month <- malaria_surveillance %>% clean_names()

## 4.2. Validate Required Variables ----
required_surveillance_variables <- c("county", "year", "month", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "incidence_per_1000", "transmission_state")
require_variables(malaria_county_month, required_surveillance_variables, "Malaria surveillance")

## 4.3. Standardise County and Temporal Identifiers ----
malaria_county_month <- malaria_county_month %>% mutate(county = str_squish(as.character(county)), county_id = normalise_county(county), year = to_numeric(year), month = to_numeric(month))
stopifnot(all(is.finite(malaria_county_month$year)))
stopifnot(all(malaria_county_month$year == floor(malaria_county_month$year)))
stopifnot(all(malaria_county_month$month %in% 1:12))
malaria_county_month <- malaria_county_month %>% mutate(date = make_date(year, month, 1)) %>% arrange(county_id, date)

## 4.4. Standardise Numerical Variables ----
surveillance_numeric_variables <- c("temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "incidence_per_1000", "transmission_state")
malaria_county_month <- malaria_county_month %>% mutate(across(all_of(surveillance_numeric_variables), to_numeric))

## 4.5. Preserve Original ITN Coverage ----
malaria_county_month <- malaria_county_month %>% mutate(itn_coverage_original = itn_coverage)
itn_values <- malaria_county_month$itn_coverage_original
stopifnot(all(is.finite(itn_values)), all(itn_values >= 0 & itn_values <= 100))

## 4.6. Standardise ITN Coverage Scale ----
itn_scale <- if (all(itn_values <= 1)) "Proportion" else if (all(itn_values > 1)) "Percentage" else "Ambiguous"
if (itn_scale == "Ambiguous") stop("ITN coverage scale requires manual verification.")
malaria_county_month <- malaria_county_month %>% mutate(itn_coverage = if (itn_scale == "Percentage") itn_coverage_original / 100 else itn_coverage_original)
itn_scale_summary <- tibble(Detected_Scale = itn_scale, Original_Minimum = min(itn_values), Original_Maximum = max(itn_values), Converted_Minimum = min(malaria_county_month$itn_coverage), Converted_Maximum = max(malaria_county_month$itn_coverage))
print(itn_scale_summary)

## 4.7. Validate Epidemiological Variable Ranges ----
surveillance_range_validation <- tibble(
  Variable = c("temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "incidence_per_1000", "transmission_state"),
  Invalid_Values = c(
    sum(!is.finite(malaria_county_month$temperature)),
    sum(!is.finite(malaria_county_month$precipitation) | malaria_county_month$precipitation < 0),
    sum(!is.finite(malaria_county_month$ndvi) | abs(malaria_county_month$ndvi) > 1),
    sum(!is.finite(malaria_county_month$itn_coverage) | malaria_county_month$itn_coverage < 0 | malaria_county_month$itn_coverage > 1),
    sum(!is.finite(malaria_county_month$elevation)),
    sum(!is.finite(malaria_county_month$population_density) | malaria_county_month$population_density < 0),
    sum(!is.finite(malaria_county_month$incidence_per_1000) | malaria_county_month$incidence_per_1000 < 0),
    sum(!malaria_county_month$transmission_state %in% 0:3)
  )
)
print(surveillance_range_validation, n = Inf)
stopifnot(all(surveillance_range_validation$Invalid_Values == 0))

## 4.8. Validate County-Month Record Identifiers ----
assert_unique_keys(malaria_county_month, c("county_id", "date"), "Malaria surveillance")

## 4.9. Assess Observed Temporal Coverage ----
observed_panel <- malaria_county_month %>% distinct(county_id, date)
expected_panel <- expand_grid(county_id = sort(surveillance_county_names), date = seq(min(observed_panel$date), max(observed_panel$date), by = "month"))
missing_panel_records <- anti_join(expected_panel, observed_panel, by = c("county_id", "date"))
stopifnot(nrow(missing_panel_records) == 0L)

## 4.10. Compare Published and Observed Coverage ----
published_panel <- expand_grid(county_id = sort(surveillance_county_names), date = seq(as.Date("2015-01-01"), as.Date("2025-12-01"), by = "month"))
missing_published_records <- anti_join(published_panel, observed_panel, by = c("county_id", "date"))
unexpected_period_records <- anti_join(observed_panel, published_panel, by = c("county_id", "date"))
temporal_preparation_summary <- tibble(Published_Records = nrow(published_panel), Observed_Records = nrow(observed_panel), Missing_Published_Records = nrow(missing_published_records), Unexpected_Records = nrow(unexpected_period_records), Observed_Start = min(observed_panel$date), Observed_End = max(observed_panel$date))
print(temporal_preparation_summary)


# 5. Prepare Temporal Modelling Features ----
## 5.1. Register Lagged Variables ----
lag_variables <- c("temperature", "precipitation", "ndvi", "itn_coverage", "transmission_state", "incidence_per_1000")

## 5.2. Recalculate County-Specific Temporal Lags ----
malaria_county_month <- malaria_county_month %>% arrange(county_id, date) %>% group_by(county_id) %>% mutate(across(all_of(lag_variables), list(recalc_lag1 = ~ lag(.x, 1), recalc_lag2 = ~ lag(.x, 2)), .names = "{.col}_{.fn}")) %>% ungroup()

## 5.3. Compare Original and Recalculated Lags ----
lag_validation <- map_dfr(lag_variables, function(variable) {
  map_dfr(1:2, function(k) {
    original_name <- paste0(variable, "_lag", k)
    recalculated_name <- paste0(variable, "_recalc_lag", k)
    if (!original_name %in% names(malaria_county_month)) return(tibble(Variable = variable, Lag = k, Original_Available = FALSE, Compared_Records = 0L, Mean_Absolute_Difference = NA_real_, Maximum_Absolute_Difference = NA_real_))
    original <- to_numeric(malaria_county_month[[original_name]])
    recalculated <- malaria_county_month[[recalculated_name]]
    if (variable == "itn_coverage" && itn_scale == "Percentage") original <- original / 100
    valid <- is.finite(original) & is.finite(recalculated)
    difference <- abs(original[valid] - recalculated[valid])
    tibble(Variable = variable, Lag = k, Original_Available = TRUE, Compared_Records = sum(valid), Mean_Absolute_Difference = if (length(difference)) mean(difference) else NA_real_, Maximum_Absolute_Difference = if (length(difference)) max(difference) else NA_real_)
  })
})
print(lag_validation, n = Inf)

## 5.4. Generate Seasonal and Temporal Features ----
malaria_county_month <- malaria_county_month %>% mutate(month_factor = factor(month, levels = 1:12, labels = month.abb), seasonal_sin = sin(2 * pi * (month - 1) / 12), seasonal_cos = cos(2 * pi * (month - 1) / 12), time_index = year * 12 + month - min(year * 12 + month) + 1)

## 5.5. Label Transmission States ----
malaria_county_month <- malaria_county_month %>% mutate(transmission_state_label = factor(transmission_state, levels = 0:3, labels = c("No/Low", "Moderate", "High", "Epidemic"), ordered = TRUE))

## 5.6. Assess Transmission State Distribution ----
transmission_state_summary <- malaria_county_month %>% count(transmission_state, transmission_state_label, name = "Observations") %>% mutate(Percentage = round(Observations / sum(Observations) * 100, 2))
print(transmission_state_summary)

## 5.7. Assess Incidence Ranges by Transmission State ----
transmission_threshold_summary <- malaria_county_month %>% group_by(transmission_state, transmission_state_label) %>% summarise(Observations = n(), Minimum_Incidence = min(incidence_per_1000), Maximum_Incidence = max(incidence_per_1000), Median_Incidence = median(incidence_per_1000), .groups = "drop")
print(transmission_threshold_summary)

## 5.8. Register Candidate Prediction Features ----
candidate_prediction_features <- c("county_id", "time_index", "seasonal_sin", "seasonal_cos", "elevation", "population_density", paste0(rep(lag_variables, each = 2), "_recalc_lag", rep(1:2, times = length(lag_variables))))
prediction_feature_inventory <- tibble(Variable = candidate_prediction_features, Available = candidate_prediction_features %in% names(malaria_county_month), Role = "Candidate predictor; forecast-origin availability requires verification")

## 5.9. Register Potential Target Leakage Variables ----
target_leakage_inventory <- tibble(Variable = c("incidence_per_1000", "transmission_state", "transmission_state_label"), Restriction = c("Exclude contemporaneous incidence when predicting transmission state", "Classification outcome", "Derived classification outcome"))


# 6. Prepare Household Survey Datasets ----
## 6.1. Register Household Variables ----
household_variables <- c("hv001", "hv002", "hv005", "hv006", "hv007", "hv008", "hv009", "hv012", "hv013", "hv021", "hv022", "hv023", "hv024", "hv025", "hv201", "hv205", "hv206", "hv213", "hv214", "hv215", "hv226", "hv270", "hv271", "hml1", "hml1a")

## 6.2. Define Household Preparation Function ----
prepare_household <- function(data, survey_name) {
  require_variables(data, c("hv001", "hv002", "hv005"), survey_name)
  assert_unique_keys(data, c("hv001", "hv002"), survey_name)
  data %>% select(any_of(household_variables)) %>% mutate(survey = survey_name, cluster_id = normalise_cluster(hv001), household_id = as.character(hv002), household_weight = to_numeric(hv005) / 1000000, .before = 1)
}

## 6.3. Prepare DHS Household Data ----
dhs_household <- prepare_household(dhs_hr, "DHS_2022")

## 6.4. Prepare KMIS Household Data ----
kmis_household <- prepare_household(kmis_hr, "KMIS_2020")

## 6.5. Preserve Household Value Labels ----
household_value_labels <- bind_rows(extract_value_labels(dhs_hr, "DHS_HR", household_variables), extract_value_labels(kmis_hr, "KMIS_HR", household_variables))

## 6.6. Generate Household Preparation Summary ----
household_preparation_summary <- generate_inventory(list(DHS_Household = dhs_household, KMIS_Household = kmis_household))
print(household_preparation_summary)


# 7. Prepare Household Member Datasets ----
## 7.1. Register Household Member Variables ----
member_variables <- unique(c(household_variables, "hvidx", "hv101", "hv102", "hv103", "hv104", "hv105", "hv106", "hv109", "hc1", "hml12", "hml13", "hml14", "hml15", "hml16", "hml16a", "hml18", "hml19", "hml20", "hml30", "hml31", "hml32", "hml33", "hml35"))

## 7.2. Identify Additional Biomarker Weight Variables ----
kmis_member_dictionary <- tibble(Variable = names(kmis_pr), Label = map_chr(kmis_pr, get_label))
biomarker_weight_candidates <- kmis_member_dictionary %>% filter(str_detect(coalesce(Label, ""), regex("sampling weight|sample weight|biomarker weight|malaria weight|household weight", ignore_case = TRUE)))
member_variables <- union(member_variables, biomarker_weight_candidates$Variable)
print(biomarker_weight_candidates, n = Inf)

## 7.3. Define Household Member Preparation Function ----
prepare_members <- function(data, survey_name) {
  require_variables(data, c("hv001", "hv002", "hvidx", "hv005"), survey_name)
  assert_unique_keys(data, c("hv001", "hv002", "hvidx"), survey_name)
  data %>% select(any_of(member_variables)) %>% mutate(survey = survey_name, cluster_id = normalise_cluster(hv001), household_id = as.character(hv002), member_id = as.character(hvidx), standard_weight = to_numeric(hv005) / 1000000, .before = 1)
}

## 7.4. Prepare DHS Household Members ----
dhs_household_members <- prepare_members(dhs_pr, "DHS_2022")

## 7.5. Prepare KMIS Household Members ----
kmis_household_members <- prepare_members(kmis_pr, "KMIS_2020")

## 7.6. Preserve Household Member Value Labels ----
member_value_labels <- bind_rows(extract_value_labels(dhs_pr, "DHS_PR", member_variables), extract_value_labels(kmis_pr, "KMIS_PR", member_variables))

## 7.7. Generate Member Preparation Summary ----
member_preparation_summary <- generate_inventory(list(DHS_Members = dhs_household_members, KMIS_Members = kmis_household_members))
print(member_preparation_summary)


# 8. Prepare Malaria Biomarker Data ----
## 8.1. Register Diagnostic Variables ----
diagnostic_variables <- c("hml30", "hml31", "hml32", "hml33", "hml35")
require_variables(kmis_household_members, c("hml32", "hml35"), "KMIS biomarkers")

## 8.2. Extract Diagnostic Value Labels ----
diagnostic_value_labels <- extract_value_labels(kmis_pr, "KMIS_PR", diagnostic_variables)
print(diagnostic_value_labels, n = Inf)

## 8.3. Define Diagnostic Recoding Function ----
recode_diagnostic <- function(x) {
  labels <- attr(x, "labels")
  if (is.null(labels)) stop("Diagnostic value labels unavailable.")
  label_text <- str_to_lower(str_squish(names(labels)))
  positive_codes <- unname(labels[label_text %in% c("positive", "malaria positive")])
  negative_codes <- unname(labels[label_text %in% c("negative", "malaria negative")])
  if (length(positive_codes) != 1L || length(negative_codes) != 1L) stop("Diagnostic codes require manual verification.")
  values <- to_numeric(x)
  case_when(values %in% positive_codes ~ 1L, values %in% negative_codes ~ 0L, TRUE ~ NA_integer_)
}

## 8.4. Verify Biomarker Eligibility Variables ----
required_biomarker_variables <- c("hv103", "hv105", "hml16a", "hml32", "hml35")
require_variables(kmis_household_members, required_biomarker_variables, "KMIS biomarker eligibility")

## 8.5. Inspect Biomarker Eligibility Variable Labels ----
eligibility_variable_dictionary <- tibble(Variable = required_biomarker_variables, Label = map_chr(kmis_pr[required_biomarker_variables], get_label))
print(eligibility_variable_dictionary, n = Inf)

## 8.6. Prepare Candidate Eligibility Indicators ----
kmis_malaria_biomarkers <- kmis_household_members %>% mutate(age_years = to_numeric(hv105), age_months_candidate = to_numeric(hml16a), slept_previous_night_candidate = to_numeric(hv103) == 1, eligible_under_five_candidate = slept_previous_night_candidate & age_years %in% 0:4 & age_months_candidate %in% 6:59, eligible_older_child_candidate = slept_previous_night_candidate & age_years %in% 5:14, candidate_eligible = eligible_under_five_candidate | eligible_older_child_candidate)

## 8.7. Recode Malaria Diagnostic Outcomes ----
kmis_malaria_biomarkers <- kmis_malaria_biomarkers %>% mutate(malaria_microscopy = recode_diagnostic(hml32), malaria_rdt = recode_diagnostic(hml35))

## 8.8. Define Candidate Analytical Age Groups ----
kmis_malaria_biomarkers <- kmis_malaria_biomarkers %>% mutate(age_group_candidate = case_when(eligible_under_five_candidate ~ "6-59 months", eligible_older_child_candidate & age_years %in% 5:9 ~ "5-9 years", eligible_older_child_candidate & age_years %in% 10:14 ~ "10-14 years", TRUE ~ NA_character_))

## 8.9. Assess Diagnostic Availability ----
diagnostic_availability <- kmis_malaria_biomarkers %>% group_by(candidate_eligible) %>% summarise(Individuals = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), Positive_Microscopy = sum(malaria_microscopy == 1, na.rm = TRUE), Positive_RDT = sum(malaria_rdt == 1, na.rm = TRUE), .groups = "drop")
print(diagnostic_availability)

## 8.10. Generate Candidate Biomarker Summary ----
biomarker_preparation_summary <- kmis_malaria_biomarkers %>% filter(candidate_eligible %in% TRUE) %>% group_by(age_group_candidate) %>% summarise(Candidate_Eligible_Records = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), Positive_Microscopy = sum(malaria_microscopy == 1, na.rm = TRUE), Positive_RDT = sum(malaria_rdt == 1, na.rm = TRUE), .groups = "drop")
print(biomarker_preparation_summary)

## 8.11. Preserve Diagnostic Records for Eligibility Review ----
kmis_malaria_biomarkers <- kmis_malaria_biomarkers %>% filter(candidate_eligible %in% TRUE | !is.na(malaria_microscopy) | !is.na(malaria_rdt))

## 8.12. Record Biomarker Methodological Restrictions ----
biomarker_methodology <- tibble(Component = c("Diagnostic coding", "Age eligibility", "De facto residence", "Sampling weights", "Survey strata", "Analytical population"), Status = c("Recoded from original value labels", "Requires survey documentation verification", "Candidate indicator requires verification", "Outcome-specific weights require verification", "Requires survey documentation verification", "Provisional; not yet suitable for prevalence estimation"))


# 9. Prepare Geospatial Environmental Covariates ----
## 9.1. Identify Environmental Variables ----
geocov_variable_names <- union(names(dhs_geocov), names(kmis_geocov))
environmental_pattern <- "rainfall|precipitation|temperature|elevation|vegetation|ndvi|evi|population.density|aridity|wet.days|evapotranspiration|irrigation|travel.time|night.light|nightlight|human.footprint|drought"
environmental_variables <- geocov_variable_names[str_detect(geocov_variable_names, regex(environmental_pattern, ignore_case = TRUE))]
environmental_variables <- environmental_variables[!str_detect(environmental_variables, regex("malaria|plasmodium|parasite|itn|bed.?net", ignore_case = TRUE))]

## 9.2. Assess Environmental Variable Availability ----
environmental_variable_availability <- tibble(Variable = environmental_variables, DHS_Available = environmental_variables %in% names(dhs_geocov), KMIS_Available = environmental_variables %in% names(kmis_geocov))
print(environmental_variable_availability, n = Inf)

## 9.3. Define Environmental Preparation Function ----
prepare_environment <- function(data, survey_name) {
  cluster_variable <- find_identifier(data, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))
  if (is.na(cluster_variable)) stop("GEOCOV cluster identifier unavailable.")
  result <- data %>% mutate(cluster_id = normalise_cluster(.data[[cluster_variable]]), survey = survey_name) %>% select(survey, cluster_id, any_of(environmental_variables))
  assert_unique_keys(result, c("survey", "cluster_id"), survey_name)
  result
}

## 9.4. Prepare DHS Environmental Covariates ----
dhs_cluster_environment <- prepare_environment(dhs_geocov, "DHS_2022")

## 9.5. Prepare KMIS Environmental Covariates ----
kmis_cluster_environment <- prepare_environment(kmis_geocov, "KMIS_2020")

## 9.6. Register Environmental Reference Years ----
environmental_reference_inventory <- tibble(Variable = environmental_variables, Reference_Year = str_extract(environmental_variables, "(?:19|20)[0-9]{2}$")) %>% mutate(Interpretation = if_else(is.na(Reference_Year), "Reference period requires documentation", "Year indicated by variable name; verify temporal meaning"))

## 9.7. Register Excluded Malaria-Derived Covariates ----
excluded_environmental_variables <- tibble(Variable = geocov_variable_names) %>% filter(str_detect(Variable, regex("malaria|plasmodium|parasite|itn|bed.?net", ignore_case = TRUE))) %>% mutate(Reason = "Excluded from initial independent environmental predictor set")

## 9.8. Generate Environmental Preparation Summary ----
environmental_preparation_summary <- generate_inventory(list(DHS_GEOCOV = dhs_cluster_environment, KMIS_GEOCOV = kmis_cluster_environment))
print(environmental_preparation_summary)


# 10. Prepare Survey Cluster GPS Data ----
## 10.1. Define GPS Preparation Function ----
prepare_gps <- function(data, survey_name) {
  cluster_variable <- find_identifier(data, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))
  if (is.na(cluster_variable)) stop("GPS cluster identifier unavailable.")
  stopifnot(!is.na(st_crs(data)))
  result <- data %>% st_transform(4326) %>% mutate(survey = survey_name, cluster_id = normalise_cluster(.data[[cluster_variable]])) %>% select(survey, cluster_id)
  assert_unique_keys(result, c("survey", "cluster_id"), survey_name)
  result
}

## 10.2. Prepare DHS Cluster GPS ----
dhs_cluster_gps <- prepare_gps(dhs_gps, "DHS_2022")

## 10.3. Prepare KMIS Cluster GPS ----
kmis_cluster_gps <- prepare_gps(kmis_gps, "KMIS_2020")

## 10.4. Define GPS Quality Assessment Function ----
assess_gps_quality <- function(data, survey_name) {
  empty <- st_is_empty(data)
  nonempty <- data[!empty, , drop = FALSE]
  if (!nrow(nonempty)) return(tibble(Survey = survey_name, Clusters = nrow(data), Empty_Geometries = sum(empty), Zero_Coordinates = 0L, Invalid_Coordinates = 0L))
  coordinates <- st_coordinates(nonempty)
  stopifnot(nrow(coordinates) == nrow(nonempty))
  tibble(Survey = survey_name, Clusters = nrow(data), Empty_Geometries = sum(empty), Zero_Coordinates = sum(coordinates[, 1] == 0 & coordinates[, 2] == 0, na.rm = TRUE), Invalid_Coordinates = sum(!is.finite(coordinates[, 1]) | !is.finite(coordinates[, 2]) | abs(coordinates[, 1]) > 180 | abs(coordinates[, 2]) > 90))
}

## 10.5. Assess GPS Quality ----
gps_preparation_summary <- bind_rows(assess_gps_quality(dhs_cluster_gps, "DHS_2022"), assess_gps_quality(kmis_cluster_gps, "KMIS_2020"))
print(gps_preparation_summary)

## 10.6. Integrate GPS and Environmental Covariates ----
dhs_cluster_spatial <- dhs_cluster_gps %>% left_join(dhs_cluster_environment, by = c("survey", "cluster_id"), relationship = "one-to-one")
kmis_cluster_spatial <- kmis_cluster_gps %>% left_join(kmis_cluster_environment, by = c("survey", "cluster_id"), relationship = "one-to-one")

## 10.7. Record Spatial Linkage Limitations ----
spatial_linkage_notes <- tibble(Issue = c("GPS displacement", "County assignment", "Environmental exposure", "Public disclosure"), Treatment = c("Retain geographical displacement uncertainty", "Do not infer exact administrative membership from displaced coordinates", "Use documented cluster-level environmental estimates", "Keep restricted cluster-level GPS data private"))


# 11. Integrate Household and Environmental Risk Factors ----
## 11.1. Register Linkage Keys ----
household_linkage_keys <- c("survey", "cluster_id", "household_id")
cluster_linkage_keys <- c("survey", "cluster_id")

## 11.2. Register Household Risk Factor Variables ----
household_risk_variables <- c("hv009", "hv012", "hv013", "hv201", "hv205", "hv206", "hv213", "hv214", "hv215", "hv226", "hv270", "hv271", "hml1", "hml1a")

## 11.3. Prepare Household Risk Factor Lookup ----
kmis_household_lookup <- kmis_household %>% select(all_of(household_linkage_keys), any_of(household_risk_variables)) %>% rename_with(~ paste0("hh_", .x), any_of(household_risk_variables))
assert_unique_keys(kmis_household_lookup, household_linkage_keys, "KMIS household lookup")

## 11.4. Assess Household Linkage Completeness ----
unmatched_household_records <- anti_join(kmis_malaria_biomarkers, kmis_household_lookup, by = household_linkage_keys)
household_linkage_summary <- tibble(Biomarker_Records = nrow(kmis_malaria_biomarkers), Unmatched_Records = nrow(unmatched_household_records), Matched_Records = nrow(kmis_malaria_biomarkers) - nrow(unmatched_household_records))
print(household_linkage_summary)

## 11.5. Assess Environmental Linkage Completeness ----
unmatched_environment_records <- anti_join(kmis_malaria_biomarkers, kmis_cluster_environment, by = cluster_linkage_keys)
environmental_linkage_summary <- tibble(Biomarker_Records = nrow(kmis_malaria_biomarkers), Unmatched_Records = nrow(unmatched_environment_records), Matched_Records = nrow(kmis_malaria_biomarkers) - nrow(unmatched_environment_records))
print(environmental_linkage_summary)

## 11.6. Construct Integrated Malaria Risk Dataset ----
malaria_risk_analysis <- kmis_malaria_biomarkers %>% left_join(kmis_household_lookup, by = household_linkage_keys, relationship = "many-to-one") %>% left_join(kmis_cluster_environment, by = cluster_linkage_keys, relationship = "many-to-one")
stopifnot(nrow(malaria_risk_analysis) == nrow(kmis_malaria_biomarkers))
assert_unique_keys(malaria_risk_analysis, c("survey", "cluster_id", "household_id", "member_id"), "Integrated malaria risk dataset")

## 11.7. Assess Integrated Risk Factor Missingness ----
risk_missingness <- tibble(Variable = names(malaria_risk_analysis), Missing_Count = map_int(malaria_risk_analysis, ~ sum(is.na(.x))), Missing_Percentage = if (nrow(malaria_risk_analysis) > 0) round(Missing_Count / nrow(malaria_risk_analysis) * 100, 2) else NA_real_) %>% arrange(desc(Missing_Percentage))
print(risk_missingness, n = 20)

## 11.8. Generate Integration Summary ----
integration_summary <- tibble(Dataset = "KMIS malaria risk analysis", Observations = nrow(malaria_risk_analysis), Variables = ncol(malaria_risk_analysis), Clusters = n_distinct(malaria_risk_analysis$cluster_id), Unmatched_Households = nrow(unmatched_household_records), Unmatched_Environmental_Records = nrow(unmatched_environment_records))
print(integration_summary)


# 12. Prepare Malaria Intervention Analysis Inputs ----
## 12.1. Register Individual ITN Variables ----
itn_member_variables <- c("survey", "cluster_id", "household_id", "member_id", "standard_weight", "hv021", "hv022", "hv023", "hv024", "hv025", "hv103", "hv104", "hv105", "hv270", "hml12", "hml13", "hml14", "hml15", "hml18", "hml19", "hml20")

## 12.2. Prepare DHS ITN Member Inputs ----
dhs_itn_members <- dhs_household_members %>% select(any_of(itn_member_variables))

## 12.3. Prepare KMIS ITN Member Inputs ----
kmis_itn_members <- kmis_household_members %>% select(any_of(itn_member_variables))

## 12.4. Register Household Net Roster Variables ----
net_roster_pattern <- "^hml"
net_core_variables <- c("hv001", "hv002", "hv005", "hv012", "hv013", "hv021", "hv022", "hv023", "hv024", "hv025", "hv270")

## 12.5. Preserve DHS Household Net Rosters ----
dhs_net_roster <- dhs_hr %>% select(any_of(net_core_variables), matches(net_roster_pattern))

## 12.6. Preserve KMIS Household Net Rosters ----
kmis_net_roster <- kmis_hr %>% select(any_of(net_core_variables), matches(net_roster_pattern))

## 12.7. Register Maternal Malaria Prevention Variables ----
maternal_keywords <- "malaria|sulfadoxine|pyrimethamine|fansidar|intermittent preventive|antimalarial|anti.malarial"
maternal_core_variables <- c("v001", "v002", "v003", "v005", "v008", "v021", "v022", "v023", "v024", "v025", "v012", "v106", "v190", "v201", "v208", "v213")

## 12.8. Define Maternal Prevention Preparation Function ----
prepare_maternal <- function(data, survey_name) {
  require_variables(data, c("v001", "v002", "v003", "v005"), survey_name)
  labels <- map_chr(data, get_label)
  matched_variables <- names(data)[str_detect(coalesce(labels, ""), regex(maternal_keywords, ignore_case = TRUE))]
  data %>% select(any_of(unique(c(maternal_core_variables, matched_variables)))) %>% mutate(survey = survey_name, cluster_id = normalise_cluster(v001), household_id = as.character(v002), respondent_id = as.character(v003), standard_weight = to_numeric(v005) / 1000000, .before = 1)
}

## 12.9. Prepare Maternal Prevention Inputs ----
dhs_maternal_prevention <- prepare_maternal(dhs_ir, "DHS_2022")
kmis_maternal_prevention <- prepare_maternal(kmis_ir, "KMIS_2020")

## 12.10. Generate Intervention Preparation Summary ----
intervention_datasets <- list(DHS_ITN_Members = dhs_itn_members, KMIS_ITN_Members = kmis_itn_members, DHS_Net_Roster = dhs_net_roster, KMIS_Net_Roster = kmis_net_roster, DHS_Maternal_Prevention = dhs_maternal_prevention, KMIS_Maternal_Prevention = kmis_maternal_prevention)
intervention_preparation_summary <- generate_inventory(intervention_datasets)
print(intervention_preparation_summary)

## 12.11. Record Intervention Indicator Limitations ----
intervention_methodology <- tibble(Indicator = c("Household ITN ownership", "Population ITN access", "Individual ITN utilisation", "IPTp coverage", "Indoor residual spraying"), Status = "Requires survey-specific indicator definition, eligibility and weighting verification")


# 13. Generate County-Level Spatial Analytical Data ----
## 13.1. Generate County-Level Incidence Summaries ----
county_incidence_summary <- malaria_county_month %>% group_by(county_id) %>% summarise(Observed_Months = n(), Mean_Monthly_Incidence = mean(incidence_per_1000), Median_Monthly_Incidence = median(incidence_per_1000), Maximum_Monthly_Incidence = max(incidence_per_1000), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop")

## 13.2. Integrate County Boundaries and Incidence Summaries ----
malaria_county_spatial <- kenya_counties_clean %>% left_join(county_incidence_summary, by = "county_id", relationship = "one-to-one")
stopifnot(nrow(malaria_county_spatial) == 47L)

## 13.3. Validate County Spatial Integration ----
county_spatial_summary <- tibble(Counties = nrow(malaria_county_spatial), Matched_Counties = sum(!is.na(malaria_county_spatial$Mean_Monthly_Incidence)), Unmatched_Counties = sum(is.na(malaria_county_spatial$Mean_Monthly_Incidence)))
print(county_spatial_summary)


# 14. Document Data Provenance and Methodological Limitations ----
## 14.1. Register Surveillance Data Provenance ----
surveillance_source_inventory <- tibble(
  Variable = c("incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "transmission_state"),
  Reported_Source = c("KHIS and NMCP", "ERA5", "CHIRPS", "MODIS", "NMCP surveys and distribution data", "SRTM", "WorldPop and KNBS", "Derived from malaria incidence thresholds"),
  Unit = c("Cases per 1000 population per month", "Degrees Celsius", "Millimetres per month", "Dimensionless index", "Proportion", "Metres", "Persons per square kilometre", "Ordinal category"),
  Immediate_Source = "Wanyonyi (2026), Zenodo record 20051237",
  Verification = "Repository description; underlying records not independently verified"
)

## 14.2. Register Methodological Limitations ----
methodological_limitations <- tibble(
  Component = c("Surveillance provenance", "Temporal coverage", "Transmission thresholds", "DHS diagnostic outcomes", "KMIS eligibility", "KMIS sampling weights", "GEOCOV reference periods", "GPS displacement", "Missing data", "Causal inference", "Case counts", "Subcounty boundaries"),
  Limitation = c("Original surveillance records not independently verified", "Observed coverage differs from published description", "Exact classification thresholds require documentation", "Standard diagnostic variables contain no usable results", "Candidate eligibility requires reconciliation with survey documentation", "Outcome-specific weighting and strata require confirmation", "Reference periods and measurement units require verification", "Survey cluster locations are geographically displaced", "No imputation performed during preparation", "Observational associations do not establish causality", "Do not reconstruct counts without verified population denominators", "Geometry repaired but administrative coverage not yet reconciled")
)

## 14.3. Register Modelling Restrictions ----
modelling_restrictions <- tibble(
  Model_Component = c("Transmission classification", "Incidence forecasting", "Survey prevalence", "Spatial risk modelling", "Transmission simulation"),
  Restriction = c("Exclude contemporaneous incidence and target-derived predictors", "Use chronological validation and predictors available at the forecast origin", "Verify eligibility, diagnostic codes, sampling weights and strata", "Exclude potentially circular malaria-derived covariates initially", "Do not equate incidence directly with infectious prevalence")
)


# 15. Export Prepared Analytical Datasets ----
## 15.1. Register Analytical Datasets ----
analytical_datasets <- list(
  dhs_household = dhs_household,
  kmis_household = kmis_household,
  dhs_household_members = dhs_household_members,
  kmis_household_members = kmis_household_members,
  kmis_malaria_biomarkers = kmis_malaria_biomarkers,
  dhs_cluster_environment = dhs_cluster_environment,
  kmis_cluster_environment = kmis_cluster_environment,
  malaria_risk_analysis = malaria_risk_analysis,
  malaria_county_month = malaria_county_month,
  dhs_itn_members = dhs_itn_members,
  kmis_itn_members = kmis_itn_members,
  dhs_net_roster = dhs_net_roster,
  kmis_net_roster = kmis_net_roster,
  dhs_maternal_prevention = dhs_maternal_prevention,
  kmis_maternal_prevention = kmis_maternal_prevention
)

## 15.2. Export Analytical Datasets ----
iwalk(analytical_datasets, function(data, dataset_name) {
  message("Saving analytical dataset: ", dataset_name)
  saveRDS(data, file.path(processed_dir, paste0(dataset_name, ".rds")), compress = FALSE)
})

## 15.3. Register Spatial Datasets ----
prepared_spatial_datasets <- list(
  kenya_national_clean = kenya_national_clean,
  kenya_counties_clean = kenya_counties_clean,
  kenya_subcounties_clean = kenya_subcounties_clean,
  dhs_cluster_spatial = dhs_cluster_spatial,
  kmis_cluster_spatial = kmis_cluster_spatial,
  malaria_county_spatial = malaria_county_spatial
)

## 15.4. Export Spatial Datasets ----
iwalk(prepared_spatial_datasets, function(data, dataset_name) {
  message("Saving spatial dataset: ", dataset_name)
  saveRDS(data, file.path(spatial_dir, paste0(dataset_name, ".rds")), compress = FALSE)
})

## 15.5. Generate Analytical Dataset Inventory ----
analytical_inventory <- generate_inventory(analytical_datasets)
print(analytical_inventory, n = Inf, width = Inf)

## 15.6. Generate Spatial Dataset Inventory ----
prepared_spatial_inventory <- generate_inventory(prepared_spatial_datasets)
print(prepared_spatial_inventory, n = Inf, width = Inf)


# 16. Generate Consolidated Preparation Summary ----
## 16.1. Define Preparation Status Function ----
preparation_status <- function(condition) {
  if (isTRUE(condition)) "Pass" else "Review"
}

## 16.2. Assess Original Lag Consistency ----
available_lag_checks <- lag_validation %>% filter(Original_Available, Compared_Records > 0)
lag_consistency_status <- if (nrow(available_lag_checks) == 0) "Not assessed" else preparation_status(all(available_lag_checks$Maximum_Absolute_Difference <= 1e-6))

## 16.3. Consolidate Preparation Results ----
preparation_summary <- tibble(
  Assessment = c(
    "Analytical county boundaries",
    "County geometry validity",
    "Observed surveillance panel",
    "Published temporal coverage",
    "ITN coverage standardisation",
    "Surveillance variable ranges",
    "Original lag consistency",
    "Household record identifiers",
    "Malaria diagnostic recoding",
    "Malaria testing eligibility",
    "Household integration",
    "Environmental integration",
    "GPS quality",
    "County spatial integration",
    "Survey weight specification",
    "Environmental variable definitions",
    "Surveillance provenance",
    "Intervention indicator definitions"
  ),
  Status = c(
    preparation_status(nrow(kenya_counties_clean) == 47L),
    preparation_status(all(st_is_valid(kenya_counties_clean))),
    preparation_status(nrow(missing_panel_records) == 0L),
    preparation_status(nrow(missing_published_records) == 0L && nrow(unexpected_period_records) == 0L),
    preparation_status(all(malaria_county_month$itn_coverage >= 0 & malaria_county_month$itn_coverage <= 1)),
    preparation_status(all(surveillance_range_validation$Invalid_Values == 0)),
    lag_consistency_status,
    "Pass",
    "Recoded from value labels; verify against documentation",
    "Requires eligibility verification",
    preparation_status(nrow(unmatched_household_records) == 0L),
    preparation_status(nrow(unmatched_environment_records) == 0L),
    preparation_status(all(gps_preparation_summary$Empty_Geometries == 0 & gps_preparation_summary$Zero_Coordinates == 0 & gps_preparation_summary$Invalid_Coordinates == 0)),
    preparation_status(county_spatial_summary$Unmatched_Counties == 0L),
    "Requires outcome-specific verification",
    "Requires reference period and unit verification",
    "Repository description available; independent verification outstanding",
    "Requires survey-specific verification"
  )
)
print(preparation_summary, n = Inf, width = Inf)


# 17. Export Preparation Results ----
## 17.1. Register Preparation Tables ----
preparation_tables <- list(
  excluded_boundary_inventory = excluded_boundary_inventory,
  boundary_preparation_summary = boundary_preparation_summary,
  itn_scale_summary = itn_scale_summary,
  surveillance_range_validation = surveillance_range_validation,
  temporal_preparation_summary = temporal_preparation_summary,
  missing_published_records = missing_published_records,
  unexpected_period_records = unexpected_period_records,
  lag_validation = lag_validation,
  transmission_state_summary = transmission_state_summary,
  transmission_threshold_summary = transmission_threshold_summary,
  prediction_feature_inventory = prediction_feature_inventory,
  target_leakage_inventory = target_leakage_inventory,
  household_value_labels = household_value_labels,
  household_preparation_summary = household_preparation_summary,
  member_value_labels = member_value_labels,
  member_preparation_summary = member_preparation_summary,
  diagnostic_value_labels = diagnostic_value_labels,
  eligibility_variable_dictionary = eligibility_variable_dictionary,
  diagnostic_availability = diagnostic_availability,
  biomarker_preparation_summary = biomarker_preparation_summary,
  biomarker_weight_candidates = biomarker_weight_candidates,
  biomarker_methodology = biomarker_methodology,
  environmental_variable_availability = environmental_variable_availability,
  environmental_reference_inventory = environmental_reference_inventory,
  excluded_environmental_variables = excluded_environmental_variables,
  environmental_preparation_summary = environmental_preparation_summary,
  gps_preparation_summary = gps_preparation_summary,
  spatial_linkage_notes = spatial_linkage_notes,
  household_linkage_summary = household_linkage_summary,
  environmental_linkage_summary = environmental_linkage_summary,
  risk_missingness = risk_missingness,
  integration_summary = integration_summary,
  intervention_preparation_summary = intervention_preparation_summary,
  intervention_methodology = intervention_methodology,
  county_incidence_summary = county_incidence_summary,
  county_spatial_summary = county_spatial_summary,
  surveillance_source_inventory = surveillance_source_inventory,
  methodological_limitations = methodological_limitations,
  modelling_restrictions = modelling_restrictions,
  analytical_inventory = analytical_inventory,
  prepared_spatial_inventory = prepared_spatial_inventory,
  preparation_summary = preparation_summary
)

## 17.2. Export Preparation Tables ----
iwalk(preparation_tables, ~ write_csv(.x, file.path(preparation_dir, paste0(.y, ".csv"))))

## 17.3. Record Session Information ----
capture.output(sessionInfo(), file = file.path(preparation_dir, "session_info.txt"))

## 17.4. Calculate Execution Time ----
preparation_runtime <- as.numeric(difftime(Sys.time(), preparation_start, units = "secs"))

## 17.5. Release Unused Memory ----
invisible(gc())

## 17.6. Confirm Completion ----
cat("Data preparation completed successfully.\n")
cat("Analytical datasets:", length(analytical_datasets), "\n")
cat("Spatial datasets:", length(prepared_spatial_datasets), "\n")
cat("Preparation tables:", length(preparation_tables), "\n")
cat("Analytical dataset size:", round(sum(analytical_inventory$Size_MB), 2), "MiB\n")
cat("Execution time:", round(preparation_runtime, 2), "seconds\n")
cat("Output directory:", preparation_dir, "\n")
