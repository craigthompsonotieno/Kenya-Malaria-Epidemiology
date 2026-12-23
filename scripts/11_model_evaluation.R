# ==============================================================================
# KENYA MALARIA EPIDEMIOLOGY AND TRANSMISSION MODELLING
# Script 11: Integrated Model Evaluation and Shiny Data Preparation
# Author: Craig Thompson Omondi Otieno
# Version: 1.0
# ==============================================================================
# 1. Environment Setup ----
## 1.1. Packages and Settings ----
required_packages <- c("tidyverse", "here", "lubridate", "sf", "deSolve", "scales")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages(invisible(lapply(required_packages, library, character.only = TRUE)))
script_start_time <- Sys.time()
script_version <- "1.0"
options(scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(2026)

## 1.2. Directories ----
root <- here::here()
table_root <- file.path(root, "outputs", "tables")
evaluation_table_dir <- file.path(table_root, "evaluation")
evaluation_figure_dir <- file.path(root, "outputs", "figures", "evaluation")
evaluation_data_dir <- file.path(root, "data", "processed", "evaluation")
app_dir <- file.path(root, "app")
invisible(lapply(c(evaluation_table_dir, evaluation_figure_dir, evaluation_data_dir, app_dir, file.path(app_dir, c("data", "models", "R", "www"))), dir.create, recursive = TRUE, showWarnings = FALSE))

## 1.3. Helpers ----
read_table <- function(stage, name) {
  path <- file.path(table_root, stage, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing input: ", path)
  readr::read_csv(path, show_col_types = FALSE, guess_max = 100000)
}
read_project_rds <- function(...) {
  path <- file.path(root, ...)
  if (!file.exists(path)) stop("Missing input: ", path)
  readRDS(path)
}
check <- function(name, passed) tibble(Check = name, Passed = isTRUE(passed), Status = ifelse(isTRUE(passed), "Passed", "Review required"))
require_columns <- function(x, cols) {
  if (!all(cols %in% names(x))) stop("Missing columns: ", paste(setdiff(cols, names(x)), collapse = ", "))
  x
}
plot_theme <- function() theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom", panel.grid.minor = element_blank())
save_plot <- function(p, name, width = 10, height = 6) ggsave(file.path(evaluation_figure_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")


# 2. Consolidate Previous Results ----
## 2.1. Explicit Input Registry ----
registry <- list(eda = c("eda_execution_summary", "eda_methodological_notes", "annual_incidence_summary", "county_epidemiological_summary", "seasonal_incidence_summary", "within_county_lag_correlations"), survey = c("survey_execution_summary", "survey_methodological_notes", "weighted_malaria_overall", "weighted_malaria_age", "weighted_household_itn", "weighted_population_itn", "overall_indicator_checks", "benchmark_comparison"), spatial = c("spatial_execution_summary", "spatial_methodological_notes", "spatial_validation_checks", "global_spatial_results", "annual_spatial_autocorrelation", "hotspot_persistence"), statistical = c("statistical_execution_summary", "statistical_methodological_notes", "statistical_validation_checks", "county_model_comparison", "county_model_selection", "county_vif", "survey_weighted_coefficients", "survey_validation_performance"), spatiotemporal = c("spatiotemporal_execution_summary", "spatiotemporal_methodological_notes", "spatiotemporal_validation_checks", "spatiotemporal_model_comparison", "spatiotemporal_model_selection", "rolling_model_comparison", "geographical_model_comparison", "autoregressive_model_comparison", "recursive_model_performance", "prediction_interval_summary", "selected_monthly_predictions", "spatiotemporal_county_performance"), transmission = c("transmission_execution_summary", "transmission_methodological_notes", "transmission_validation_checks", "baseline_simulation_summary", "scenario_comparison", "global_sensitivity_results", "local_sensitivity_results", "uncertainty_distribution_summary", "parameter_provenance"), intervention = c("intervention_execution_summary", "intervention_methodological_notes", "intervention_validation_checks", "intervention_comparison", "intervention_coverage_thresholds", "intervention_threshold_uncertainty", "intervention_uncertainty_summary", "seasonal_intervention_comparison", "implementation_comparison", "survey_coverage_context"))
input_inventory <- imap_dfr(registry, function(names, stage) tibble(Stage = stage, Table = names, Path = file.path(table_root, stage, paste0(names, ".csv")))) %>% mutate(Available = file.exists(Path))
if (!all(input_inventory$Available)) stop("Missing analytical tables: ", paste(input_inventory$Path[!input_inventory$Available], collapse = "\n"))
results <- imap(registry, function(names, stage) set_names(map(names, ~ read_table(stage, .x)), names))

## 2.2. Execution and Validation Inventory ----
execution_results <- imap(results, function(x, stage) x[[paste0(stage, "_execution_summary")]])
validation_stages <- c("spatial", "statistical", "spatiotemporal", "transmission", "intervention")
previous_validation <- map_dfr(validation_stages, function(stage) results[[stage]][[paste0(stage, "_validation_checks")]] %>% require_columns(c("Check", "Passed")) %>% transmute(Stage = stage, Check = as.character(Check), Passed = as.logical(Passed)))
validation_summary <- previous_validation %>% group_by(Stage) %>% summarise(Checks = n(), Passed_Checks = sum(Passed %in% TRUE), Failed_Checks = sum(!Passed %in% TRUE), .groups = "drop")
if (any(!previous_validation$Passed %in% TRUE)) stop("Earlier validation checks require review before packaging.")
if (nrow(results$intervention$intervention_validation_checks) < 36) stop("Use corrected Script 10 version 1.1 outputs.")


# 3. Data Quality and Epidemiological Evaluation ----
## 3.1. County Surveillance Panel ----
county_panel <- read_project_rds("data", "processed", "analytical", "malaria_county_month.rds") %>% require_columns(c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "population_density")) %>% select(county_id, county, date, year, month, incidence_per_1000, temperature, precipitation, ndvi, itn_coverage, population_density) %>% mutate(date = as.Date(date)) %>% arrange(county_id, date)
county_coverage <- county_panel %>% group_by(county_id, county) %>% summarise(Months = n(), First_Month = min(date), Last_Month = max(date), Missing_Months = length(seq(min(date), max(date), by = "month")) - n_distinct(date), .groups = "drop")
annual_overview <- county_panel %>% group_by(year) %>% summarise(County_Months = n(), Counties = n_distinct(county_id), Months = n_distinct(date), Mean_Incidence = mean(incidence_per_1000), Mean_ITN_Coverage = mean(itn_coverage), Complete_Year = Months == 12 & County_Months == 12 * Counties, .groups = "drop")
county_overview <- county_panel %>% group_by(county_id, county) %>% summarise(Mean_Incidence = mean(incidence_per_1000), Mean_Temperature = mean(temperature), Mean_Precipitation = mean(precipitation), Mean_NDVI = mean(ndvi), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop")
monthly_overview <- county_panel %>% group_by(date) %>% summarise(Counties = n_distinct(county_id), Mean_Incidence = mean(incidence_per_1000), Mean_Temperature = mean(temperature), Mean_Precipitation = mean(precipitation), Mean_NDVI = mean(ndvi), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop")

## 3.2. County Geography ----
county_geometry <- read_project_rds("data", "processed", "spatial", "kenya_counties_clean.rds")
if (!inherits(county_geometry, "sf")) stop("Expected sf county boundaries.")
require_columns(county_geometry, "county_id")
county_geometry <- county_geometry %>% select(county_id) %>% st_transform(4326) %>% st_make_valid()
county_geometry$county_id <- as.character(county_geometry$county_id)
county_panel$county_id <- as.character(county_panel$county_id)
county_geometry <- county_geometry %>% left_join(county_overview %>% mutate(county_id = as.character(county_id)), by = "county_id")

## 3.3. Data Quality Register ----
data_quality_register <- tribble(~Issue, ~Status, ~Decision, "Surveillance provenance", "Review", "Supplied Zenodo dataset; original reporting records not independently verified", "Incomplete 2015", "Review", "Flag partial year; exclude from full-year trend comparisons", "Missing case counts and population denominators", "Limitation", "Report equal-weight county means, not national population-weighted incidence", "Elevation provenance", "Review", "Exclude elevation from public predictors and primary spatiotemporal model", "Survey diagnostic eligibility", "Review", "Use provisional weighted KMIS estimates with denominator information", "Maternal IPTp coding", "Review", "Exclude IPTp comparisons from public application pending recode verification", "Survey GPS displacement", "Restriction", "Do not export cluster locations or individual records", "Survey benchmarks", "Review", "Published indicator agreement not fully established")


# 4. Survey Evaluation ----
## 4.1. Aggregate Survey Indicators ----
# Public candidates only; no microdata, subgroup geography or fitted survey objects.
public_survey_columns <- c("Survey", "Indicator", "Group", "Unweighted_N", "Missing_N", "Estimate", "SE", "Lower_CI", "Upper_CI", "Design_DF", "Reliability", "Population", "Status")
prepare_survey_summary <- function(x, source) {
  x %>% select(any_of(public_survey_columns)) %>% filter(Unweighted_N >= 100) %>% mutate(Source = source, Interpretation = "Provisional survey-weighted estimate; not independently benchmarked")
}
survey_indicators <- bind_rows(prepare_survey_summary(results$survey$weighted_malaria_overall, "KMIS 2020"), prepare_survey_summary(results$survey$weighted_malaria_age, "KMIS 2020"), prepare_survey_summary(results$survey$weighted_household_itn, "KMIS 2020 / KDHS 2022"), prepare_survey_summary(results$survey$weighted_population_itn, "KMIS 2020 / KDHS 2022"))

## 4.2. Adjusted Risk Associations ----
survey_associations <- results$statistical$survey_weighted_coefficients %>% filter(Specification == "Intervention", term != "(Intercept)") %>% select(Model, Outcome, Specification, term, estimate, conf.low, conf.high, p.value) %>% rename(Odds_Ratio = estimate, Lower_CI = conf.low, Upper_CI = conf.high) %>% mutate(Interpretation = "Adjusted association; not a causal effect")
survey_performance <- results$statistical$survey_validation_performance


# 5. Statistical and Spatiotemporal Model Evaluation ----
## 5.1. Model Performance ----
statistical_performance <- results$statistical$county_model_comparison %>% mutate(Family = "Statistical", Evaluation = "2024-2025 retrospective holdout")
spatiotemporal_performance <- results$spatiotemporal$spatiotemporal_model_comparison %>% mutate(Family = "Spatiotemporal", Evaluation = "2024-2025 retrospective holdout")
rolling_performance <- results$spatiotemporal$rolling_model_comparison %>% mutate(Family = "Spatiotemporal", Evaluation = "2021-2023 rolling origin")
geographical_performance <- results$spatiotemporal$geographical_model_comparison %>% mutate(Family = "Geographical", Evaluation = "Historical spatial folds", Deployment_Eligible = Eligible & Model != "Geo_Spatial_Surface")
model_performance <- bind_rows(statistical_performance, spatiotemporal_performance, rolling_performance, geographical_performance) %>% select(Family, Evaluation, Model, N, RMSE, MAE, R_Squared, Bias, Eligible, any_of(c("Includes_Elevation", "Deployment_Eligible")))

## 5.2. Selected Models ----
selected_statistical <- results$statistical$county_model_selection$Selected_Model
selected_spatiotemporal <- results$spatiotemporal$spatiotemporal_model_selection$Selected_Model
stopifnot(length(selected_statistical) == 1, length(selected_spatiotemporal) == 1)
selected_performance <- bind_rows(statistical_performance %>% filter(Model == selected_statistical), spatiotemporal_performance %>% filter(Model == selected_spatiotemporal)) %>% select(Family, Model, N, RMSE, MAE, R_Squared, Bias)
if (nrow(selected_performance) != 2) stop("Selected model performance missing.")
model_comparison_summary <- tibble(Statistical_Model = selected_statistical, Spatiotemporal_Model = selected_spatiotemporal, Statistical_RMSE = selected_performance$RMSE[1], Spatiotemporal_RMSE = selected_performance$RMSE[2], Relative_RMSE_Reduction = 100 * (1 - Spatiotemporal_RMSE / Statistical_RMSE), R_Squared_Difference = selected_performance$R_Squared[2] - selected_performance$R_Squared[1], Interpretation = "Descriptive comparison; training samples and selection procedures differ")

## 5.3. Deployment Decisions ----
model_decisions <- tribble(~Model, ~Role, ~Public_Mode, ~Reason, selected_statistical, "Statistical benchmark", "Precomputed evaluation only", "Holdout-selected; elevation provenance unresolved", selected_spatiotemporal, "Primary spatiotemporal model", "Precomputed retrospective predictions", "Selected using rolling-origin validation without elevation", "ST_County_RE", "Alternative model", "Precomputed evaluation only", "Similar performance to MRF", "Geo_Temporal", "Geographical benchmark", "Precomputed evaluation only", "Historical spatial-fold generalisation", "Geo_Spatial_Surface", "Excluded", "None", "Unstable geographical extrapolation", "Survey weighted logistic regression", "Risk associations", "Aggregate coefficients only", "Complex survey design; no individual predictions", "Ross-Macdonald SIS-SEI", "Transmission simulator", "Live exploratory simulation", "Numerically verified; uncalibrated", "Intervention SIS-SEI", "Intervention simulator", "Live exploratory simulation", "Numerically verified; assumed effectiveness")

## 5.4. Retrospective Predictions ----
# The exported monthly predictions contain averages across counties, not national prediction intervals.
monthly_predictions <- results$spatiotemporal$selected_monthly_predictions %>% mutate(date = as.Date(date), Model = selected_spatiotemporal, Interpretation = "Retrospective conditional predictions; bounds are averages of county-level bounds")
interval_evaluation <- results$spatiotemporal$prediction_interval_summary


# 6. Spatial Epidemiological Evaluation ----
## 6.1. Spatial Results ----
spatial_global <- results$spatial$global_spatial_results
spatial_annual <- results$spatial$annual_spatial_autocorrelation
spatial_interpretation <- tribble(~Topic, ~Interpretation, "Global spatial dependence", "No robust overall positive spatial clustering established", "Local hotspots", "Exploratory local tests; verify zero permutation p-values and multiple-testing adjustments", "Persistent hotspots", "Do not interpret exploratory classifications as permanent risk zones", "Spatial prediction", "MRF does not demonstrate a substantial improvement over county random effects")


# 7. Transmission and Intervention Evaluation ----
## 7.1. Load Mechanistic Bundles ----
transmission_bundle <- read_project_rds("models", "transmission", "transmission_model_bundle.rds")
intervention_bundle <- read_project_rds("models", "intervention", "intervention_model_bundle.rds")
if (!identical(as.character(intervention_bundle$Script_Version), "1.1")) stop("Expected corrected intervention model bundle version 1.1.")
transmission_baseline <- results$transmission$baseline_simulation_summary
intervention_comparison <- results$intervention$intervention_comparison
intervention_thresholds <- results$intervention$intervention_threshold_uncertainty

## 7.2. Independent Derived Indicator Checks ----
reference <- intervention_comparison %>% filter(Scenario == "No_Intervention")
stopifnot(nrow(reference) == 1, reference$Cumulative_Infections > 0, reference$Infectious_Person_Days > 0)
intervention_audit <- intervention_comparison %>% transmute(Scenario, Infection_Percentage_Error = abs(Infection_Reduction_Percent - 100 * (reference$Cumulative_Infections - Cumulative_Infections) / reference$Cumulative_Infections), Person_Day_Percentage_Error = abs(Person_Day_Reduction_Percent - 100 * (reference$Infectious_Person_Days - Infectious_Person_Days) / reference$Infectious_Person_Days))
threshold_audit <- intervention_thresholds %>% transmute(Scenario, Fraction_Error = abs(Fraction_Below_Threshold - Below_Threshold / Iterations))

## 7.3. Mechanistic Trajectories ----
transmission_trajectory <- read_project_rds("data", "processed", "transmission", "baseline_transmission_simulation.rds")
transmission_scenarios <- read_project_rds("data", "processed", "transmission", "transmission_scenario_trajectories.rds")
intervention_trajectory <- read_project_rds("data", "processed", "intervention", "intervention_trajectories.rds")
trajectory_columns <- c("Scenario", "Day", "S_h", "I_h", "S_m", "E_m", "I_m", "Human_Prevalence", "Mosquito_Prevalence", "Mosquito_Human_Ratio", "Daily_New_Infections", "Daily_Incidence_per_1000", "Cumulative_Infections", "Infectious_Person_Days", "Instantaneous_R0", "Instantaneous_Re", "Control_R0")
transmission_trajectory <- select(transmission_trajectory, any_of(trajectory_columns))
transmission_scenarios <- select(transmission_scenarios, any_of(trajectory_columns))
intervention_trajectory <- select(intervention_trajectory, any_of(trajectory_columns))


# 8. Methodological Documentation ----
## 8.1. Consolidated Limitations ----
methodological_notes <- imap_dfr(results, function(x, stage) {
  note <- x[[paste0(stage, "_methodological_notes")]]
  if (is.null(note)) return(tibble())
  tibble(Stage = stage, Note = apply(as.data.frame(note), 1, function(row) paste(row, collapse = " | ")))
})
application_disclaimers <- tribble(~Module, ~Disclaimer, "Overview", "Equal-weight county incidence summaries; supplied surveillance provenance not independently verified.", "Spatial", "Exploratory spatial associations; local hotspot classifications require caution.", "Survey", "Provisional weighted survey estimates; no causal interpretation or individual risk prediction.", "Statistical", "Retrospective model evaluation; not independent prospective validation.", "Spatiotemporal", "Predictions condition on observed covariates; not operational forecasts.", "Transmission", "Uncalibrated mechanistic simulations; simulated infection episodes are not reported clinical cases.", "Intervention", "Assumed intervention effectiveness; uncertainty ranges are not probabilities of elimination.", "Deployment", "Survey aggregate publication and surveillance redistribution require confirmation of applicable permissions.")


# 9. Public Application Data Preparation ----
## 9.1. Explicit Data Allowlist ----
# These are candidate public outputs, pending licence and disclosure review.
app_data <- list(county_panel = county_panel, county_geometry = county_geometry, annual_overview = annual_overview, monthly_overview = monthly_overview, county_overview = county_overview, survey_indicators = survey_indicators, survey_associations = survey_associations, survey_performance = survey_performance, model_performance = model_performance, selected_performance = selected_performance, model_decisions = model_decisions, monthly_predictions = monthly_predictions, interval_evaluation = interval_evaluation, spatial_global = spatial_global, spatial_annual = spatial_annual, spatial_interpretation = spatial_interpretation, transmission_baseline = transmission_baseline, transmission_trajectory = transmission_trajectory, transmission_scenarios = transmission_scenarios, transmission_scenario_comparison = results$transmission$scenario_comparison, transmission_sensitivity = results$transmission$global_sensitivity_results, transmission_uncertainty = results$transmission$uncertainty_distribution_summary, intervention_trajectory = intervention_trajectory, intervention_comparison = intervention_comparison, intervention_coverage_thresholds = results$intervention$intervention_coverage_thresholds, intervention_threshold_uncertainty = intervention_thresholds, intervention_uncertainty_summary = results$intervention$intervention_uncertainty_summary, intervention_seasonal_comparison = results$intervention$seasonal_intervention_comparison, intervention_implementation_comparison = results$intervention$implementation_comparison, data_quality_register = data_quality_register, application_disclaimers = application_disclaimers, validation_summary = validation_summary)

## 9.2. Disclosure Screening ----
restricted_column_pattern <- "^(hv[0-9]|hml[0-9]|v[0-9]|caseid$|hhid$|cluster_id$|dhsid$|latitude$|longitude$|gps_|household_id$|respondent_id$)"
disclosure_audit <- imap_dfr(app_data, function(x, name) tibble(Dataset = name, Rows = nrow(x), Columns = ncol(x), Restricted_Columns = paste(grep(restricted_column_pattern, names(x), ignore.case = TRUE, value = TRUE), collapse = "; "), Passed = !any(grepl(restricted_column_pattern, names(x), ignore.case = TRUE))))
if (!all(disclosure_audit$Passed)) stop("Potential restricted fields detected; inspect disclosure audit.")

## 9.3. Minimal Mechanistic Model Bundles ----
public_transmission_bundle <- transmission_bundle[c("Script_Version", "Model_Status", "baseline_parameters", "baseline_initial_state", "baseline_R0", "simulation_days", "national_monthly_climatology", "parameter_ranges", "parameter_definitions")]
public_intervention_bundle <- intervention_bundle[c("Script_Version", "Model_Status", "baseline_parameters", "baseline_R0", "baseline_initial_state", "default_intervention", "scenario_interventions", "parameter_definitions", "simulation_days", "national_monthly_climatology")]
model_sources <- c(transmission_model_functions.R = file.path(root, "models", "transmission", "transmission_model_functions.R"), intervention_model_functions.R = file.path(root, "models", "intervention", "intervention_model_functions.R"))
stopifnot(all(file.exists(model_sources)))

## 9.4. Model Function Smoke Tests ----
transmission_environment <- new.env(parent = globalenv())
sys.source(model_sources[[1]], envir = transmission_environment)
intervention_environment <- new.env(parent = globalenv())
intervention_environment$transmission_environment <- transmission_environment
sys.source(model_sources[[2]], envir = intervention_environment)
transmission_smoke <- transmission_environment$simulate_transmission(public_transmission_bundle$baseline_parameters, days = 30)
intervention_smoke <- intervention_environment$simulate_intervention(public_intervention_bundle$baseline_parameters, public_intervention_bundle$scenario_interventions$Combined_High, days = 30)


# 10. Integrated Validation ----
## 10.1. Validation Checks ----
evaluation_validation_checks <- bind_rows(check("All required analytical tables available", all(input_inventory$Available)), check("Previous numerical checks passed", all(previous_validation$Passed)), check("Corrected intervention validation available", nrow(results$intervention$intervention_validation_checks) >= 36), check("County panel contains 6110 records", nrow(county_panel) == 6110), check("County panel contains 47 counties", n_distinct(county_panel$county_id) == 47), check("County-month keys unique", !anyDuplicated(county_panel[c("county_id", "date")])), check("County panel has no missing values", !anyNA(county_panel)), check("County time series complete within observed period", all(county_coverage$Missing_Months == 0)), check("Incidence non-negative", all(is.finite(county_panel$incidence_per_1000) & county_panel$incidence_per_1000 >= 0)), check("County geometries valid", all(st_is_valid(county_geometry))), check("County geography matches panel", nrow(county_geometry) == 47 && setequal(county_geometry$county_id, county_panel$county_id)), check("Selected spatiotemporal model is elevation-free MRF", identical(selected_spatiotemporal, "ST_MRF")), check("Selected performance finite", all(is.finite(selected_performance$RMSE))), check("Survey aggregate estimates bounded", all(is.finite(survey_indicators$Estimate) & between(survey_indicators$Estimate, 0, 1))), check("Survey aggregate sample sizes at least 100", nrow(survey_indicators) > 0 && all(survey_indicators$Unweighted_N >= 100)), check("Intervention percentages independently verified", max(intervention_audit$Infection_Percentage_Error, intervention_audit$Person_Day_Percentage_Error) < 1e-6), check("Threshold fractions independently verified", max(threshold_audit$Fraction_Error) < 1e-6 && all(between(intervention_thresholds$Fraction_Below_Threshold, 0, 1))), check("Transmission smoke test complete", nrow(transmission_smoke) == 31 && all(is.finite(transmission_smoke$Human_Prevalence))), check("Intervention smoke test complete", nrow(intervention_smoke) == 31 && all(is.finite(intervention_smoke$Human_Prevalence))), check("Public candidate column screening passed", all(disclosure_audit$Passed)), check("No elevation in public county panel", !"elevation" %in% names(county_panel)))
write_csv(evaluation_validation_checks, file.path(evaluation_table_dir, "evaluation_validation_checks.csv"))
if (any(!evaluation_validation_checks$Passed)) stop("Evaluation checks failed; inspect evaluation_validation_checks.csv before packaging.")

## 10.2. Export Candidate Application Assets ----
iwalk(app_data, function(x, name) saveRDS(x, file.path(app_dir, "data", paste0(name, ".rds"))))
saveRDS(public_transmission_bundle, file.path(app_dir, "models", "transmission_model_bundle.rds"))
saveRDS(public_intervention_bundle, file.path(app_dir, "models", "intervention_model_bundle.rds"))
stopifnot(all(file.copy(unname(model_sources), file.path(app_dir, "models", names(model_sources)), overwrite = TRUE)))

## 10.3. Explicit Deployment Manifest ----
asset_paths <- c(file.path("data", paste0(names(app_data), ".rds")), file.path("models", c("transmission_model_bundle.rds", "intervention_model_bundle.rds", names(model_sources))))
asset_manifest <- tibble(File = asset_paths, Size_Bytes = file.info(file.path(app_dir, asset_paths))$size, MD5 = unname(tools::md5sum(file.path(app_dir, asset_paths))), Publication_Status = "Candidate; permissions review required")
write_csv(asset_manifest, file.path(app_dir, "asset_manifest.csv"))
writeLines(c("Candidate application assets only. Do not deploy before reviewing data licences and survey aggregate publication permissions.", "Use an explicit appFiles allowlist when deploying. Do not deploy the parent research project.", "No fitted statistical or survey models are included; predictive displays use precomputed results.", "The manifest is not a substitute for manual disclosure review."), file.path(app_dir, "DEPLOYMENT_REVIEW.txt"))


# 11. Evaluation Figures ----
## 11.1. Predictive Performance ----
p <- selected_performance %>% ggplot(aes(Model, RMSE, fill = Family)) + geom_col() + labs(title = "Selected model holdout performance", subtitle = "Different training samples and model selection procedures", x = NULL, y = "RMSE (incidence per 1,000)") + plot_theme()
save_plot(p, "01_selected_model_performance")
p <- rolling_performance %>% filter(Eligible, !Includes_Elevation) %>% ggplot(aes(reorder(Model, RMSE), RMSE)) + geom_col(fill = "#397BA8") + coord_flip() + labs(title = "Rolling-origin validation", x = NULL, y = "RMSE") + plot_theme()
save_plot(p, "02_rolling_validation")
p <- geographical_performance %>% filter(is.finite(RMSE), RMSE > 0) %>% ggplot(aes(reorder(Model, RMSE), RMSE, colour = Deployment_Eligible)) + geom_point(size = 3) + scale_y_log10() + coord_flip() + labs(title = "Geographical validation", subtitle = "Logarithmic RMSE axis includes unstable spatial surface model", x = NULL, y = "RMSE (log scale)") + plot_theme()
save_plot(p, "03_geographical_validation")

## 11.2. Retrospective Prediction and Epidemiology ----
p <- monthly_predictions %>% ggplot(aes(date)) + geom_line(aes(y = Observed, colour = "Observed")) + geom_line(aes(y = Predicted, colour = "Predicted")) + labs(title = "Retrospective monthly predictions", x = NULL, y = "Mean county incidence per 1,000", colour = NULL) + plot_theme()
save_plot(p, "04_retrospective_predictions")
p <- annual_overview %>% filter(Complete_Year) %>% ggplot(aes(year, Mean_Incidence)) + geom_line() + geom_point() + labs(title = "Annual mean county incidence", subtitle = "Complete years only; equal-weight county-month means", x = NULL, y = "Incidence per 1,000") + plot_theme()
save_plot(p, "05_annual_incidence")

## 11.3. Intervention and Validation ----
p <- intervention_comparison %>% filter(Scenario %in% c("ITN_High", "IRS_High", "Treatment_High", "LSM_High", "Combined_High")) %>% ggplot(aes(reorder(Scenario, Person_Day_Reduction_Percent), Person_Day_Reduction_Percent)) + geom_col(fill = "#397BA8") + coord_flip() + labs(title = "Simulated intervention comparison", subtitle = "Exploratory assumptions, not estimated causal effects", x = NULL, y = "Infectious person-day reduction (%)") + plot_theme()
save_plot(p, "06_intervention_comparison")
p <- validation_summary %>% ggplot(aes(Stage, Passed_Checks)) + geom_col(fill = "#397BA8") + coord_flip() + labs(title = "Previously passed numerical validation checks", x = NULL, y = "Checks passed") + plot_theme()
save_plot(p, "07_validation_summary")


# 12. Export Evaluation Results ----
## 12.1. Analytical Tables ----
evaluation_tables <- list(input_inventory = input_inventory, previous_validation = previous_validation, validation_summary = validation_summary, county_coverage = county_coverage, annual_overview = annual_overview, data_quality_register = data_quality_register, survey_indicators = survey_indicators, survey_associations = survey_associations, survey_performance = survey_performance, model_performance = model_performance, selected_performance = selected_performance, model_comparison_summary = model_comparison_summary, model_decisions = model_decisions, interval_evaluation = interval_evaluation, spatial_interpretation = spatial_interpretation, intervention_audit = intervention_audit, threshold_audit = threshold_audit, methodological_notes = methodological_notes, application_disclaimers = application_disclaimers, disclosure_audit = disclosure_audit, asset_manifest = asset_manifest, evaluation_validation_checks = evaluation_validation_checks)
iwalk(evaluation_tables, function(x, name) {
  if (any(vapply(x, is.list, logical(1)))) stop("Non-atomic table: ", name)
  write_csv(x, file.path(evaluation_table_dir, paste0(name, ".csv")))
})
saveRDS(list(Script_Version = script_version, execution_results = execution_results, selected_models = model_decisions, validation_checks = evaluation_validation_checks, asset_manifest = asset_manifest, Publication_Approved = FALSE), file.path(evaluation_data_dir, "evaluation_bundle.rds"))

## 12.2. Execution Summary ----
evaluation_execution_summary <- tibble(Script_Version = script_version, Input_Tables = nrow(input_inventory), Previous_Checks = nrow(previous_validation), Previous_Failed_Checks = sum(!previous_validation$Passed), Validation_Checks = nrow(evaluation_validation_checks), Failed_Validation_Checks = sum(!evaluation_validation_checks$Passed), Analytical_Tables = length(evaluation_tables), Figures = 7L, Candidate_Data_Files = length(app_data), Candidate_Model_Files = 4L, Publication_Approved = FALSE, Runtime_Seconds = as.numeric(difftime(Sys.time(), script_start_time, units = "secs")))
write_csv(evaluation_execution_summary, file.path(evaluation_table_dir, "evaluation_execution_summary.csv"))
capture.output(sessionInfo(), file = file.path(evaluation_table_dir, "session_info.txt"))
evaluation_table_files <- list.files(evaluation_table_dir, pattern = "\\.(csv|txt)$", full.names = TRUE)
evaluation_figure_files <- list.files(evaluation_figure_dir, pattern = "\\.png$", full.names = TRUE)
cat("\nSCRIPT 11: INTEGRATED MODEL EVALUATION\n")
print(evaluation_execution_summary, width = Inf)
print(evaluation_validation_checks, n = Inf)
cat("\nCandidate Shiny assets:", app_dir, "\nPublication approval remains pending.\n")
