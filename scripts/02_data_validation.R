
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 02_data_validation.R
# PURPOSE: Optimised data quality assessment and validation
# ============================================================
# 1. Initialise Validation ----------------------------------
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
if (!exists("all_datasets") || !exists("survey_dictionary") || !exists("selected_variables")) source(here("scripts/01_data_acquisition.R"))
stopifnot(length(all_datasets) == 17L)

## 1.3. Create Validation Output Directory ----
validation_dir <- here("outputs/tables/validation")
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)

## 1.4. Record Start Time ----
validation_start <- Sys.time()


# 2. Assess Variable-Level Data Quality ---------------------
## 2.1. Define Variable Quality Function ----
assess_variable_quality <- function(data, dataset_name) {
  message("Assessing variable quality: ", dataset_name)
  if (inherits(data, "sf")) data <- st_drop_geometry(data)
  observations <- nrow(data)
  missing_counts <- map_int(data, ~ sum(is.na(.x)))
  tibble(Dataset = dataset_name, Variable = names(data), Observations = observations, Missing_Count = missing_counts, Non_Missing_Count = observations - missing_counts, Missing_Percentage = if (observations > 0) round(missing_counts / observations * 100, 2) else NA_real_)
}

## 2.2. Assess All Imported Datasets ----
missingness_inventory <- imap_dfr(all_datasets, assess_variable_quality)

## 2.3. Identify Completely Missing Variables ----
empty_variables <- missingness_inventory %>% filter(Observations > 0, Non_Missing_Count == 0)

## 2.4. Identify Variables with High Missingness ----
high_missingness <- missingness_inventory %>% filter(Missing_Percentage >= 50, Non_Missing_Count > 0) %>% arrange(Dataset, desc(Missing_Percentage))

## 2.5. Summarise Dataset Quality ----
data_quality_summary <- missingness_inventory %>%
  group_by(Dataset) %>%
  summarise(
    Observations = first(Observations),
    Variables = n(),
    Missing_Values = sum(as.double(Missing_Count)),
    Total_Cells = sum(as.double(Observations)),
    Missing_Percentage = if_else(Total_Cells > 0, round(Missing_Values / Total_Cells * 100, 2), NA_real_),
    Empty_Variables = sum(Non_Missing_Count == 0),
    .groups = "drop"
  )
print(data_quality_summary, n = Inf, width = Inf)

## 2.6. Summarise Missingness ----
missingness_summary <- missingness_inventory %>%
  group_by(Dataset) %>%
  summarise(
    Total_Variables = n(),
    Complete_Variables = sum(Missing_Count == 0),
    Partially_Missing = sum(Missing_Count > 0 & Non_Missing_Count > 0),
    Completely_Missing = sum(Non_Missing_Count == 0),
    High_Missingness = sum(Missing_Percentage >= 50 & Non_Missing_Count > 0, na.rm = TRUE),
    .groups = "drop"
  )
print(missingness_summary, n = Inf)

## 2.7. Release Unused Memory ----
invisible(gc())


# 3. Validate Survey Variable Selection ----------------------
## 3.1. Generate Imported Variable Dictionary ----
imported_dictionary <- imap_dfr(survey_datasets, function(data, dataset_name) {
  tibble(Dataset = dataset_name, Variable = names(data), Label = map_chr(data, get_variable_label), Data_Type = map_chr(data, ~ paste(class(.x), collapse = ", ")))
})

## 3.2. Verify Selected Variables Were Imported ----
missing_selected_variables <- anti_join(selected_variables, imported_dictionary, by = c("Dataset", "Variable"))

## 3.3. Identify Malaria Variables ----
malaria_variables <- imported_dictionary %>% filter(str_detect(coalesce(Label, ""), regex(paste(malaria_keywords, collapse = "|"), ignore_case = TRUE)) | str_detect(Variable, regex("^(hml|ml|sml|shml)", ignore_case = TRUE)))

## 3.4. Identify Socioeconomic Variables ----
socioeconomic_variables <- imported_dictionary %>% filter(str_detect(coalesce(Label, ""), regex(paste(socioeconomic_keywords, collapse = "|"), ignore_case = TRUE)))

## 3.5. Identify Environmental Variables ----
environmental_variables <- imported_dictionary %>% filter(str_detect(coalesce(Label, ""), regex(paste(environmental_keywords, collapse = "|"), ignore_case = TRUE)))

## 3.6. Summarise Malaria Variable Availability ----
malaria_variable_summary <- malaria_variables %>% count(Dataset, name = "Malaria_Variables")
print(malaria_variable_summary, n = Inf)


# 4. Validate Survey Record Identifiers ----------------------
## 4.1. Define Survey Record Keys ----
survey_keys <- list(
  DHS_HR = c("hv001", "hv002"),
  DHS_PR = c("hv001", "hv002", "hvidx"),
  DHS_IR = c("v001", "v002", "v003"),
  DHS_KR = c("v001", "v002", "v003", "bidx"),
  DHS_MR = c("mv001", "mv002", "mv003"),
  KMIS_HR = c("hv001", "hv002"),
  KMIS_PR = c("hv001", "hv002", "hvidx"),
  KMIS_IR = c("v001", "v002", "v003"),
  KMIS_KR = c("v001", "v002", "v003", "bidx")
)

## 4.2. Define Record Identifier Validation Function ----
validate_identifiers <- function(data, dataset_name) {
  keys <- survey_keys[[dataset_name]]
  missing_keys <- setdiff(keys, names(data))
  if (length(missing_keys) > 0) return(tibble(Dataset = dataset_name, Identifiers = paste(keys, collapse = ", "), Missing_Identifiers = paste(missing_keys, collapse = ", "), Missing_Key_Records = NA_integer_, Duplicate_Keys = NA_integer_, Status = "Review"))
  key_data <- dplyr::select(data, all_of(keys))
  complete_keys <- complete.cases(key_data)
  missing_records <- sum(!complete_keys)
  duplicate_keys <- sum(duplicated(key_data[complete_keys, , drop = FALSE]))
  tibble(Dataset = dataset_name, Identifiers = paste(keys, collapse = ", "), Missing_Identifiers = NA_character_, Missing_Key_Records = missing_records, Duplicate_Keys = duplicate_keys, Status = if_else(missing_records == 0 & duplicate_keys == 0, "Pass", "Review"))
}

## 4.3. Validate All Survey Identifiers ----
identifier_validation <- imap_dfr(survey_datasets, validate_identifiers)
print(identifier_validation, n = Inf, width = Inf)


# 5. Validate Survey Sampling Design -------------------------
## 5.1. Define Expected Design Variables ----
design_variables <- list(
  DHS_HR = c("hv005", "hv021", "hv022", "hv023"),
  DHS_PR = c("hv005", "hv021", "hv022", "hv023"),
  DHS_IR = c("v005", "v021", "v022", "v023"),
  DHS_KR = c("v005", "v021", "v022", "v023"),
  DHS_MR = c("mv005", "mv021", "mv022", "mv023"),
  KMIS_HR = c("hv005", "hv021", "hv022", "hv023"),
  KMIS_PR = c("hv005", "hv021", "hv022", "hv023"),
  KMIS_IR = c("v005", "v021", "v022", "v023"),
  KMIS_KR = c("v005", "v021", "v022", "v023")
)

## 5.2. Define Sampling Design Validation Function ----
validate_design <- function(data, dataset_name) {
  variables <- design_variables[[dataset_name]]
  tibble(
    Dataset = dataset_name,
    Variable = variables,
    Available = variables %in% names(data),
    Label = map_chr(variables, ~ if (.x %in% names(data)) get_variable_label(data[[.x]]) else NA_character_),
    Missing_Count = map_int(variables, ~ if (.x %in% names(data)) sum(is.na(data[[.x]])) else NA_integer_),
    Unique_Values = map_int(variables, ~ if (.x %in% names(data)) n_distinct(data[[.x]], na.rm = TRUE) else NA_integer_)
  )
}

## 5.3. Validate Sampling Design Variables ----
survey_design_validation <- imap_dfr(survey_datasets, validate_design)
print(survey_design_validation, n = Inf, width = Inf)

## 5.4. Define Sampling Weight Validation Function ----
validate_weights <- function(data, dataset_name) {
  variable <- design_variables[[dataset_name]][1]
  if (!variable %in% names(data)) return(tibble(Dataset = dataset_name, Weight_Variable = variable, Status = "Missing"))
  weights <- as.numeric(data[[variable]])
  valid_weights <- weights[is.finite(weights)]
  tibble(
    Dataset = dataset_name,
    Weight_Variable = variable,
    Missing_Weights = sum(is.na(weights)),
    Infinite_Weights = sum(is.infinite(weights)),
    Zero_Weights = sum(weights == 0, na.rm = TRUE),
    Negative_Weights = sum(weights < 0, na.rm = TRUE),
    Minimum_Weight = if (length(valid_weights)) min(valid_weights) else NA_real_,
    Maximum_Weight = if (length(valid_weights)) max(valid_weights) else NA_real_,
    Mean_Weight = if (length(valid_weights)) mean(valid_weights) else NA_real_,
    Status = if_else(all(is.finite(weights) & weights > 0), "Pass", "Review")
  )
}

## 5.5. Validate Standard Sampling Weights ----
weight_validation <- imap_dfr(survey_datasets, validate_weights)
print(weight_validation, n = Inf, width = Inf)

## 5.6. Identify Biomarker-Specific Weights ----
biomarker_weights <- imported_dictionary %>% filter(str_detect(coalesce(Label, ""), regex("weight", ignore_case = TRUE)), str_detect(coalesce(Label, ""), regex("malaria|biomarker|blood|anaemia|anemia|test|subsample", ignore_case = TRUE)))
print(biomarker_weights, n = Inf)

## 5.7. Release Unused Memory ----
invisible(gc())


# 6. Validate Geospatial Covariates --------------------------
## 6.1. Register GEOCOV Datasets ----
geocov_datasets <- list(DHS_GEOCOV = dhs_geocov, KMIS_GEOCOV = kmis_geocov)

## 6.2. Define Environmental Variable Keywords ----
geocov_keywords <- "rainfall|precipitation|temperature|elevation|vegetation|ndvi|evi|population|malaria|itn|aridity|irrigation|wet.days|drought|night.light|travel.time"

## 6.3. Extract Relevant GEOCOV Variables ----
geocov_variables <- missingness_inventory %>% filter(Dataset %in% names(geocov_datasets), str_detect(Variable, regex(geocov_keywords, ignore_case = TRUE)))

## 6.4. Assess GEOCOV Compatibility ----
common_geocov_variables <- intersect(names(dhs_geocov), names(kmis_geocov))
geocov_only_dhs <- setdiff(names(dhs_geocov), names(kmis_geocov))
geocov_only_kmis <- setdiff(names(kmis_geocov), names(dhs_geocov))
geocov_compatibility <- tibble(DHS_Variables = ncol(dhs_geocov), KMIS_Variables = ncol(kmis_geocov), Common_Variables = length(common_geocov_variables), DHS_Only = length(geocov_only_dhs), KMIS_Only = length(geocov_only_kmis))
print(geocov_compatibility)

## 6.5. Identify GEOCOV Reference Years ----
geocov_reference_years <- geocov_variables %>% mutate(Reference_Year = str_extract(Variable, "(?:19|20)[0-9]{2}$")) %>% filter(!is.na(Reference_Year)) %>% count(Dataset, Reference_Year, name = "Variables")
print(geocov_reference_years, n = Inf)

## 6.6. Define Numerical Range Function ----
assess_numeric_ranges <- function(data, dataset_name) {
  numeric_data <- dplyr::select(data, where(is.numeric))
  imap_dfr(numeric_data, function(x, variable_name) {
    valid <- x[is.finite(x)]
    tibble(
      Dataset = dataset_name,
      Variable = variable_name,
      Minimum = if (length(valid)) min(valid) else NA_real_,
      Maximum = if (length(valid)) max(valid) else NA_real_,
      Mean = if (length(valid)) mean(valid) else NA_real_,
      Standard_Deviation = if (length(valid) > 1) sd(valid) else NA_real_,
      Missing_Count = sum(is.na(x)),
      Infinite_Count = sum(is.infinite(x)),
      Negative_Count = sum(x < 0, na.rm = TRUE)
    )
  })
}

## 6.7. Assess GEOCOV Numerical Ranges ----
geocov_ranges <- imap_dfr(geocov_datasets, assess_numeric_ranges)


# 7. Validate Spatial Datasets ------------------------------
## 7.1. Register Spatial Datasets ----
spatial_datasets <- list(DHS_GPS = dhs_gps, KMIS_GPS = kmis_gps, Kenya_ADM0 = kenya_adm0, Kenya_ADM1 = kenya_adm1, Kenya_ADM2 = kenya_adm2)

## 7.2. Define Spatial Validation Function ----
validate_spatial <- function(data, dataset_name) {
  message("Validating spatial dataset: ", dataset_name)
  validity <- st_is_valid(data)
  tibble(
    Dataset = dataset_name,
    Features = nrow(data),
    Geometry_Type = paste(unique(as.character(st_geometry_type(data))), collapse = ", "),
    CRS_Available = !is.na(st_crs(data)),
    EPSG = st_crs(data)$epsg,
    Geographic_CRS = st_is_longlat(data),
    Empty_Geometries = sum(st_is_empty(data)),
    Invalid_Geometries = sum(!validity, na.rm = TRUE),
    Unknown_Validity = sum(is.na(validity))
  )
}

## 7.3. Validate Spatial Geometry and CRS ----
spatial_validation <- imap_dfr(spatial_datasets, validate_spatial)
print(spatial_validation, n = Inf, width = Inf)

## 7.4. Assess Spatial Extent ----
spatial_extent <- imap_dfr(spatial_datasets, function(data, dataset_name) {
  bbox <- st_bbox(data)
  tibble(Dataset = dataset_name, X_Min = unname(bbox["xmin"]), Y_Min = unname(bbox["ymin"]), X_Max = unname(bbox["xmax"]), Y_Max = unname(bbox["ymax"]))
})

## 7.5. Validate Administrative Boundary Counts ----
administrative_validation <- tibble(Level = c("ADM0", "ADM1", "ADM2"), Expected_Features = c(1L, 47L, NA_integer_), Observed_Features = c(nrow(kenya_adm0), nrow(kenya_adm1), nrow(kenya_adm2))) %>% mutate(Status = case_when(is.na(Expected_Features) ~ "Review reference", Expected_Features == Observed_Features ~ "Pass", TRUE ~ "Review"))
print(administrative_validation)


# 8. Validate Survey Cluster Compatibility ------------------
## 8.1. Define Identifier Detection Function ----
find_identifier <- function(data, candidates) {
  matched <- names(data)[match(tolower(candidates), tolower(names(data)))]
  matched <- matched[!is.na(matched)]
  if (!length(matched)) return(NA_character_)
  matched[1]
}

## 8.2. Identify GEOCOV Cluster Variables ----
dhs_geocov_id <- find_identifier(dhs_geocov, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))
kmis_geocov_id <- find_identifier(kmis_geocov, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))

## 8.3. Identify GPS Cluster Variables ----
dhs_gps_id <- find_identifier(dhs_gps, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))
kmis_gps_id <- find_identifier(kmis_gps, c("DHSCLUST", "DHSCLUSTER", "CLUSTER"))

## 8.4. Generate Cluster Identifier Inventory ----
cluster_identifiers <- tibble(Dataset = c("DHS_GEOCOV", "KMIS_GEOCOV", "DHS_GPS", "KMIS_GPS"), Cluster_Variable = c(dhs_geocov_id, kmis_geocov_id, dhs_gps_id, kmis_gps_id))
print(cluster_identifiers)

## 8.5. Define Cluster Identifier Normalisation Function ----
normalise_cluster <- function(x) {
  x <- str_trim(as.character(x))
  x[x == ""] <- NA_character_
  numeric_id <- !is.na(x) & str_detect(x, "^[0-9]+$")
  x[numeric_id] <- str_replace(x[numeric_id], "^0+(?=[0-9])", "")
  x
}

## 8.6. Define Cluster Comparison Function ----
compare_clusters <- function(survey_data, geocov_data, gps_data, survey_id, geocov_id, gps_id, survey_name) {
  if (anyNA(c(survey_id, geocov_id, gps_id))) return(tibble(Survey = survey_name, Status = "Identifier requires review"))
  if (!survey_id %in% names(survey_data)) return(tibble(Survey = survey_name, Status = "Survey identifier missing"))
  survey_values <- normalise_cluster(survey_data[[survey_id]])
  geocov_values <- normalise_cluster(geocov_data[[geocov_id]])
  gps_values <- normalise_cluster(gps_data[[gps_id]])
  survey_clusters <- unique(na.omit(survey_values))
  geocov_clusters <- unique(na.omit(geocov_values))
  gps_clusters <- unique(na.omit(gps_values))
  missing_geocov <- length(setdiff(survey_clusters, geocov_clusters))
  missing_gps <- length(setdiff(survey_clusters, gps_clusters))
  duplicate_geocov <- sum(duplicated(na.omit(geocov_values)))
  duplicate_gps <- sum(duplicated(na.omit(gps_values)))
  tibble(
    Survey = survey_name,
    Survey_Clusters = length(survey_clusters),
    GEOCOV_Clusters = length(geocov_clusters),
    GPS_Clusters = length(gps_clusters),
    Survey_GEOCOV_Matches = length(intersect(survey_clusters, geocov_clusters)),
    Survey_GPS_Matches = length(intersect(survey_clusters, gps_clusters)),
    GEOCOV_GPS_Matches = length(intersect(geocov_clusters, gps_clusters)),
    Survey_Without_GEOCOV = missing_geocov,
    Survey_Without_GPS = missing_gps,
    GEOCOV_Duplicate_IDs = duplicate_geocov,
    GPS_Duplicate_IDs = duplicate_gps,
    GEOCOV_Missing_IDs = sum(is.na(geocov_values)),
    GPS_Missing_IDs = sum(is.na(gps_values)),
    Status = if_else(missing_geocov + missing_gps + duplicate_geocov + duplicate_gps + sum(is.na(geocov_values)) + sum(is.na(gps_values)) == 0, "Pass", "Review")
  )
}

## 8.7. Compare Survey Cluster Identifiers ----
cluster_validation <- bind_rows(
  compare_clusters(dhs_hr, dhs_geocov, dhs_gps, "hv001", dhs_geocov_id, dhs_gps_id, "DHS_2022"),
  compare_clusters(kmis_hr, kmis_geocov, kmis_gps, "hv001", kmis_geocov_id, kmis_gps_id, "KMIS_2020")
)
print(cluster_validation, n = Inf, width = Inf)


# 9. Validate Malaria Surveillance Data ---------------------
## 9.1. Create Validation Copy ----
surveillance_check <- malaria_surveillance %>% clean_names()

## 9.2. Generate Surveillance Variable Dictionary ----
surveillance_dictionary <- tibble(Variable = names(surveillance_check), Data_Type = map_chr(surveillance_check, ~ paste(class(.x), collapse = ", ")), Missing_Count = map_int(surveillance_check, ~ sum(is.na(.x))))
print(surveillance_dictionary, n = Inf)

## 9.3. Identify Expected Variables ----
expected_surveillance_variables <- c("county", "year", "month", "date", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "incidence_per_1000", "transmission_state")

## 9.4. Validate Variable Availability ----
surveillance_variable_validation <- tibble(Variable = expected_surveillance_variables, Available = expected_surveillance_variables %in% names(surveillance_check))
print(surveillance_variable_validation, n = Inf)

## 9.5. Assess Numerical Variable Ranges ----
surveillance_ranges <- assess_numeric_ranges(surveillance_check, "Malaria_Surveillance")
print(surveillance_ranges, n = Inf, width = Inf)

## 9.6. Initialise Temporal Validation Tables ----
annual_coverage <- tibble(Year = numeric(), Observations = integer())
monthly_coverage <- tibble(Year = numeric(), Month = numeric(), Observations = integer())
duplicate_county_months <- tibble(County = character(), Period = as.Date(character()), Records = integer())
missing_county_months <- tibble(County = character(), Period = as.Date(character()))
invalid_period_summary <- tibble(Total_Records = integer(), Invalid_Records = integer())
panel_validation <- tibble(Status = "Required variables unavailable")

## 9.7. Validate County-Month Panel ----
if (all(c("county", "year", "month") %in% names(surveillance_check))) {
  surveillance_panel <- surveillance_check %>% transmute(County = str_to_lower(str_squish(as.character(county))), Year = suppressWarnings(as.numeric(as.character(year))), Month = suppressWarnings(as.numeric(as.character(month))))
  valid_period <- with(surveillance_panel, !is.na(County) & County != "" & is.finite(Year) & Year == floor(Year) & Year >= 1900 & Year <= 2100 & Month %in% 1:12)
  invalid_period_summary <- tibble(Total_Records = nrow(surveillance_panel), Invalid_Records = sum(!valid_period))
  valid_panel <- surveillance_panel[valid_period, , drop = FALSE] %>% mutate(Period = make_date(Year, Month, 1))
  annual_coverage <- valid_panel %>% count(Year, name = "Observations")
  monthly_coverage <- valid_panel %>% count(Year, Month, name = "Observations")
  duplicate_county_months <- valid_panel %>% count(County, Period, name = "Records") %>% filter(Records > 1)
  observed_panel <- valid_panel %>% distinct(County, Period)
  if (nrow(observed_panel) > 0) {
    expected_panel <- expand_grid(County = sort(unique(observed_panel$County)), Period = seq(min(observed_panel$Period), max(observed_panel$Period), by = "month"))
    missing_county_months <- anti_join(expected_panel, observed_panel, by = c("County", "Period"))
    panel_validation <- tibble(
      Counties = n_distinct(observed_panel$County),
      Start_Date = min(observed_panel$Period),
      End_Date = max(observed_panel$Period),
      Expected_Records = nrow(expected_panel),
      Observed_Records = nrow(observed_panel),
      Missing_Records = nrow(missing_county_months),
      Duplicate_County_Months = nrow(duplicate_county_months),
      Coverage_Percentage = round(nrow(observed_panel) / nrow(expected_panel) * 100, 2),
      Status = if_else(nrow(missing_county_months) == 0 & nrow(duplicate_county_months) == 0 & sum(!valid_period) == 0, "Pass within observed panel", "Review")
    )
  } else {
    panel_validation <- tibble(Status = "No valid county-month records")
  }
}
print(panel_validation, width = Inf)

## 9.8. Validate Non-Negative Malaria Incidence ----
incidence_validation <- tibble(Status = "Incidence variable unavailable")
if ("incidence_per_1000" %in% names(surveillance_check)) {
  incidence <- suppressWarnings(as.numeric(as.character(surveillance_check$incidence_per_1000)))
  incidence_validation <- tibble(Observations = length(incidence), Missing = sum(is.na(incidence)), Infinite = sum(is.infinite(incidence)), Negative = sum(incidence < 0, na.rm = TRUE), Zero = sum(incidence == 0, na.rm = TRUE), Status = if_else(all(is.finite(incidence) & incidence >= 0), "Pass", "Review"))
}
print(incidence_validation)

## 9.9. Record Surveillance Provenance Requirements ----
surveillance_provenance <- tibble(
  Requirement = c("Original data source", "Observed or simulated records", "Malaria case definition", "Incidence denominator", "Reporting completeness", "Environmental data sources", "Geographical coverage", "Temporal coverage", "Licence and attribution"),
  Status = "Requires documentary verification"
)


# 10. Validate County Compatibility -------------------------
## 10.1. Identify County Name Variable ----
county_name_variable <- find_identifier(kenya_adm1, c("ADM1_EN", "ADM1_NAME", "COUNTY", "COUNTY_NAM", "NAME_1", "NAME"))

## 10.2. Define County Name Normalisation Function ----
normalise_county <- function(x) {
  x <- str_to_lower(str_squish(as.character(x)))
  x <- str_remove(x, "\\s+county$")
  x <- str_replace_all(x, "[^a-z0-9]", "")
  x[x == ""] <- NA_character_
  x
}

## 10.3. Initialise County Validation Tables ----
county_name_validation <- tibble(Status = "County variable unavailable")
unmatched_counties <- tibble(County = character(), Source = character())

## 10.4. Compare County Names ----
if (!is.na(county_name_variable) && "county" %in% names(surveillance_check)) {
  boundary_names <- unique(na.omit(normalise_county(kenya_adm1[[county_name_variable]])))
  surveillance_names <- unique(na.omit(normalise_county(surveillance_check$county)))
  boundary_only <- setdiff(boundary_names, surveillance_names)
  surveillance_only <- setdiff(surveillance_names, boundary_names)
  county_name_validation <- tibble(
    Boundary_Counties = length(boundary_names),
    Surveillance_Counties = length(surveillance_names),
    Matched_Counties = length(intersect(boundary_names, surveillance_names)),
    Boundary_Only = length(boundary_only),
    Surveillance_Only = length(surveillance_only),
    Status = if_else(length(boundary_only) + length(surveillance_only) == 0 & length(boundary_names) == 47, "Pass", "Review")
  )
  unmatched_counties <- bind_rows(tibble(County = boundary_only, Source = rep("Boundary only", length(boundary_only))), tibble(County = surveillance_only, Source = rep("Surveillance only", length(surveillance_only))))
}
print(county_name_validation)
print(unmatched_counties, n = Inf)


# 11. Generate Consolidated Validation Summary ---------------
## 11.1. Define Validation Status Function ----
validation_status <- function(condition) {
  if (isTRUE(condition)) "Pass" else "Review"
}

## 11.2. Consolidate Validation Results ----
validation_summary <- tibble(
  Assessment = c(
    "Dataset import",
    "Selected variable availability",
    "Survey record identifiers",
    "Standard sampling weights",
    "Survey sampling design",
    "GEOCOV compatibility",
    "Survey cluster compatibility",
    "Spatial geometry",
    "Administrative boundaries",
    "County compatibility",
    "Surveillance temporal coverage",
    "Malaria incidence values",
    "Surveillance provenance"
  ),
  Status = c(
    validation_status(length(all_datasets) == 17 && all(map_int(all_datasets, nrow) > 0)),
    validation_status(nrow(missing_selected_variables) == 0),
    validation_status(all(identifier_validation$Status == "Pass")),
    validation_status(all(weight_validation$Status == "Pass")),
    "Requires survey documentation review",
    "Requires definition and reference year review",
    validation_status(all(cluster_validation$Status == "Pass")),
    validation_status(all(spatial_validation$CRS_Available & spatial_validation$Empty_Geometries == 0 & spatial_validation$Invalid_Geometries == 0 & spatial_validation$Unknown_Validity == 0)),
    validation_status(all(administrative_validation$Status[1:2] == "Pass")),
    validation_status(all(county_name_validation$Status == "Pass")),
    panel_validation$Status[1],
    incidence_validation$Status[1],
    "Requires documentary verification"
  )
)
print(validation_summary, n = Inf, width = Inf)


# 12. Export Validation Results -----------------------------
## 12.1. Register Validation Tables ----
validation_tables <- list(
  data_quality_summary = data_quality_summary,
  missingness_inventory = missingness_inventory,
  missingness_summary = missingness_summary,
  empty_variables = empty_variables,
  high_missingness = high_missingness,
  imported_dictionary = imported_dictionary,
  missing_selected_variables = missing_selected_variables,
  malaria_variables = malaria_variables,
  socioeconomic_variables = socioeconomic_variables,
  environmental_variables = environmental_variables,
  malaria_variable_summary = malaria_variable_summary,
  identifier_validation = identifier_validation,
  survey_design_validation = survey_design_validation,
  weight_validation = weight_validation,
  biomarker_weights = biomarker_weights,
  geocov_variables = geocov_variables,
  geocov_compatibility = geocov_compatibility,
  geocov_reference_years = geocov_reference_years,
  geocov_ranges = geocov_ranges,
  spatial_validation = spatial_validation,
  spatial_extent = spatial_extent,
  administrative_validation = administrative_validation,
  cluster_identifiers = cluster_identifiers,
  cluster_validation = cluster_validation,
  surveillance_dictionary = surveillance_dictionary,
  surveillance_variable_validation = surveillance_variable_validation,
  surveillance_ranges = surveillance_ranges,
  annual_coverage = annual_coverage,
  monthly_coverage = monthly_coverage,
  duplicate_county_months = duplicate_county_months,
  missing_county_months = missing_county_months,
  invalid_period_summary = invalid_period_summary,
  panel_validation = panel_validation,
  incidence_validation = incidence_validation,
  surveillance_provenance = surveillance_provenance,
  county_name_validation = county_name_validation,
  unmatched_counties = unmatched_counties,
  validation_summary = validation_summary
)

## 12.2. Export Validation Tables ----
iwalk(validation_tables, ~ write_csv(.x, file.path(validation_dir, paste0(.y, ".csv"))))

## 12.3. Record Session Information ----
capture.output(sessionInfo(), file = file.path(validation_dir, "session_info.txt"))

## 12.4. Record Execution Time ----
validation_runtime <- as.numeric(difftime(Sys.time(), validation_start, units = "secs"))

## 12.5. Release Unused Memory ----
invisible(gc())

## 12.6. Confirm Completion ----
cat("Data validation completed successfully.\n")
cat("Validation tables exported:", length(validation_tables), "\n")
cat("Execution time:", round(validation_runtime, 2), "seconds\n")
cat("Output directory:", validation_dir, "\n")
