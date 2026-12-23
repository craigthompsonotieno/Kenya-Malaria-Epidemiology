# ==============================================================================
# KENYA MALARIA EPIDEMIOLOGY AND TRANSMISSION MODELLING
# Script 10: Malaria Intervention Simulation
# Author: Craig Thompson Omondi Otieno
# Version: 1.1
# Revision: Corrected percentage reductions and threshold aggregation; added five validation checks.
# Description: Mechanistic intervention scenarios and uncertainty analysis
# ==============================================================================


# 1. Environment Setup ----
## 1.1. Required Packages ----
required_packages <- c("tidyverse", "here", "lubridate", "deSolve", "scales")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages) > 0) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages(invisible(lapply(required_packages, library, character.only = TRUE)))

## 1.2. Global Settings ----
script_start_time <- Sys.time()
script_version <- "1.1"
set.seed(2026)
options(scipen = 999, dplyr.summarise.inform = FALSE)
intervention_days <- 1095L
intervention_uncertainty_iterations <- 200L
intervention_start_day <- 0
numerical_tolerance <- 1e-6
solver_rtol <- 1e-8
solver_atol <- 1e-8

## 1.3. Input and Output Directories ----
transmission_model_dir <- here("models", "transmission")
intervention_model_dir <- here("models", "intervention")
intervention_data_dir <- here("data", "processed", "intervention")
intervention_table_dir <- here("outputs", "tables", "intervention")
intervention_figure_dir <- here("outputs", "figures", "intervention")
invisible(lapply(c(intervention_model_dir, intervention_data_dir, intervention_table_dir, intervention_figure_dir), dir.create, recursive = TRUE, showWarnings = FALSE))
model_bundle_path <- file.path(transmission_model_dir, "transmission_model_bundle.rds")
model_source_path <- file.path(transmission_model_dir, "transmission_model_functions.R")
parameter_samples_path <- file.path(transmission_model_dir, "transmission_parameter_samples.rds")
required_paths <- c(model_bundle_path, model_source_path, parameter_samples_path)
if (!all(file.exists(required_paths))) stop("Missing Script 09 outputs: ", paste(required_paths[!file.exists(required_paths)], collapse = ", "))

## 1.4. Load Transmission Model ----
transmission_bundle <- readRDS(model_bundle_path)
transmission_parameter_samples <- readRDS(parameter_samples_path)
transmission_environment <- new.env(parent = globalenv())
sys.source(model_source_path, envir = transmission_environment)
baseline_parameters <- transmission_bundle$baseline_parameters
human_population <- baseline_parameters[["N_h"]]
baseline_R0 <- transmission_environment$calculate_reproduction_number(baseline_parameters)
baseline_equilibrium <- transmission_environment$calculate_endemic_equilibrium(baseline_parameters)
if (!transmission_environment$validate_parameters(baseline_parameters)) stop("Invalid Script 09 baseline parameters.")

## 1.5. Plotting and Utility Functions ----
theme_intervention <- function() {
  theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 10, colour = "grey35"), plot.caption = element_text(size = 9, colour = "grey40"), panel.grid.minor = element_blank(), legend.position = "bottom", legend.title = element_blank(), strip.text = element_text(face = "bold"), axis.title = element_text(face = "bold"))
}
save_intervention_plot <- function(plot, filename, width = 10, height = 6) {
  ggsave(file.path(intervention_figure_dir, filename), plot = plot, width = width, height = height, dpi = 300, bg = "white")
}
make_check <- function(check, passed) {
  tibble(Check = check, Passed = isTRUE(passed), Status = ifelse(isTRUE(passed), "Passed", "Review required"))
}
safe_quantile <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(quantile(x, probability, names = FALSE))
}
safe_percentage_reduction <- function(reference, intervention) {
  result <- 100 * (reference - intervention) / reference
  valid <- is.finite(reference) & reference > 1e-8 & is.finite(intervention)
  result[!valid] <- NA_real_
  result
}
prepare_csv_table <- function(data) {
  data <- as.data.frame(data)
  data[] <- lapply(data, function(x) {
    if (is.matrix(x) && ncol(x) == 1) return(as.vector(x))
    x
  })
  invalid <- vapply(data, function(x) is.list(x) || is.matrix(x) || is.array(x), logical(1))
  if (any(invalid)) stop("Invalid CSV columns: ", paste(names(data)[invalid], collapse = ", "))
  as_tibble(data)
}
cat("\nStarting Script 10: Malaria Intervention Simulation\n")


# 2. Intervention Parameterisation ----
## 2.1. Default Intervention Parameters ----
default_intervention <- c(itn_coverage = 0, itn_biting_effectiveness = 0.50, itn_mortality_effectiveness = 0.30, irs_coverage = 0, irs_mortality_effectiveness = 0.50, treatment_coverage = 0, treatment_duration = 14, lsm_coverage = 0, lsm_effectiveness = 0.50, start_day = 0, scaleup_days = 0, half_life_days = 0)
intervention_parameter_definitions <- tibble(Parameter = names(default_intervention), Default = as.numeric(default_intervention), Description = c("Population ITN coverage", "Proportional biting reduction at full effective ITN coverage", "Additional mortality relative to baseline mortality at full ITN coverage", "IRS coverage", "Additional mortality relative to baseline mortality at full IRS coverage", "Fraction of infectious humans receiving improved treatment in the effective-rate approximation", "Mean infectious duration under improved treatment", "Larval source management coverage", "Recruitment reduction at full LSM coverage", "Intervention initiation day", "Days required to reach target coverage", "Protection half-life after scale-up; zero disables deterioration"), Evidence_Status = "Analyst-defined exploratory assumption; not an estimated intervention effect")

## 2.2. Intervention Parameter Validation ----
validate_intervention <- function(intervention) {
  if (!all(names(default_intervention) %in% names(intervention))) return(FALSE)
  if (any(!is.finite(intervention[names(default_intervention)]))) return(FALSE)
  probability_parameters <- c("itn_coverage", "itn_biting_effectiveness", "itn_mortality_effectiveness", "irs_coverage", "irs_mortality_effectiveness", "treatment_coverage", "lsm_coverage", "lsm_effectiveness")
  if (any(intervention[probability_parameters] < 0 | intervention[probability_parameters] > 1)) return(FALSE)
  if (intervention[["treatment_duration"]] <= 0) return(FALSE)
  if (any(intervention[c("start_day", "scaleup_days", "half_life_days")] < 0)) return(FALSE)
  TRUE
}
modify_intervention <- function(intervention = default_intervention, updates) {
  if (!all(names(updates) %in% names(intervention))) stop("Unknown intervention parameter.")
  intervention[names(updates)] <- updates
  if (!validate_intervention(intervention)) stop("Invalid intervention parameters.")
  intervention
}

## 2.3. Intervention Assumptions ----
intervention_assumptions <- tibble(Intervention = c("ITNs", "IRS", "Improved treatment", "Larval source management", "Combined interventions", "Scale-up", "Deterioration"), Mechanism = c("Reduced effective biting and additional adult mosquito mortality", "Additional adult mosquito mortality", "Increased effective human recovery rate", "Reduced adult mosquito recruitment", "Simultaneous changes to biological rates", "Linear increase towards target coverage", "Exponential decline in effective protection after scale-up"), Limitation = c("No explicit net usage behaviour, resistance or physical durability", "No insecticide resistance or indoor resting heterogeneity", "Single effective recovery rate; no separate treated compartment", "No explicit aquatic mosquito life cycle", "No empirically estimated interaction effects", "Illustrative implementation schedule", "Illustrative protection decay"), Causal_Effect_Estimated = FALSE)

## 2.4. Survey Coverage Context ----
survey_coverage_context <- tibble(Survey = c("KMIS 2020", "KDHS 2022"), Household_ITN_Ownership = c(0.49031412, 0.54212697), Population_ITN_Access = c(0.39643014, 0.49629487), Population_ITN_Use = c(0.34878999, 0.42707478), Source = "Previously derived Script 05 survey-weighted estimates", Interpretation = "Descriptive survey coverage context; not biological intervention effectiveness")


# 3. Time-Dependent Intervention Functions ----
## 3.1. Intervention Implementation Schedule ----
intervention_schedule <- function(time, intervention) {
  start <- intervention[["start_day"]]
  scaleup <- intervention[["scaleup_days"]]
  half_life <- intervention[["half_life_days"]]
  if (time < start) return(0)
  elapsed <- time - start
  scaleup_multiplier <- if (scaleup > 0) min(1, elapsed / scaleup) else 1
  decay_time <- max(0, elapsed - scaleup)
  decay_multiplier <- if (half_life > 0) exp(-log(2) * decay_time / half_life) else 1
  scaleup_multiplier * decay_multiplier
}

## 3.2. Effective Biological Parameters ----
effective_intervention_parameters <- function(time, parameters, intervention, climate_function = NULL) {
  environment <- transmission_environment$environmental_parameters(time, parameters, climate_function)
  implementation <- intervention_schedule(time, intervention)
  itn <- intervention[["itn_coverage"]] * implementation
  irs <- intervention[["irs_coverage"]] * implementation
  treatment <- intervention[["treatment_coverage"]] * implementation
  lsm <- intervention[["lsm_coverage"]] * implementation
  biting_multiplier <- 1 - itn * intervention[["itn_biting_effectiveness"]]
  mortality_multiplier <- 1 + itn * intervention[["itn_mortality_effectiveness"]] + irs * intervention[["irs_mortality_effectiveness"]]
  recruitment_multiplier <- 1 - lsm * intervention[["lsm_effectiveness"]]
  improved_recovery <- max(parameters[["gamma"]], 1 / intervention[["treatment_duration"]])
  effective_recovery <- (1 - treatment) * parameters[["gamma"]] + treatment * improved_recovery
  c(a = environment[["a"]] * biting_multiplier, b = environment[["b"]], c = environment[["c"]], gamma = effective_recovery, mu_m = environment[["mu_m"]] * mortality_multiplier, sigma_m = environment[["sigma_m"]], Recruitment = environment[["Recruitment"]] * recruitment_multiplier, Implementation = implementation, ITN_Coverage = itn, IRS_Coverage = irs, Treatment_Coverage = treatment, LSM_Coverage = lsm)
}

## 3.3. Intervention Reproduction Number ----
calculate_intervention_R0 <- function(parameters, intervention, time = 0, climate_function = NULL) {
  effective <- effective_intervention_parameters(time, parameters, intervention, climate_function)
  equilibrium_mosquito_ratio <- effective[["Recruitment"]] / (effective[["mu_m"]] * parameters[["N_h"]])
  transmission_environment$calculate_dynamic_reproduction(effective[["a"]], effective[["b"]], effective[["c"]], effective[["gamma"]], effective[["mu_m"]], effective[["sigma_m"]], equilibrium_mosquito_ratio)
}

## 3.4. Constant Intervention Equilibrium ----
calculate_intervention_equilibrium <- function(parameters, intervention) {
  effective <- effective_intervention_parameters(0, parameters, intervention)
  adjusted <- parameters
  adjusted[c("a", "b", "c", "gamma", "mu_m", "sigma_m")] <- effective[c("a", "b", "c", "gamma", "mu_m", "sigma_m")]
  adjusted[["m"]] <- effective[["Recruitment"]] / (effective[["mu_m"]] * parameters[["N_h"]])
  if (adjusted[["a"]] == 0 || adjusted[["m"]] == 0) return(c(R0 = 0, Human_Prevalence = 0, Mosquito_Human_Ratio = adjusted[["m"]]))
  equilibrium <- transmission_environment$calculate_endemic_equilibrium(adjusted)
  c(R0 = transmission_environment$calculate_reproduction_number(adjusted), Human_Prevalence = equilibrium[["I_h"]] / adjusted[["N_h"]], Mosquito_Human_Ratio = adjusted[["m"]])
}


# 4. Intervention Differential Equation System ----
## 4.1. Initial Conditions ----
create_intervention_state <- function(parameters, equilibrium = TRUE) {
  state <- if (equilibrium) transmission_environment$calculate_endemic_equilibrium(parameters) else transmission_environment$create_initial_state(parameters)
  c(state, Infectious_Person_Days = 0)
}
baseline_intervention_state <- create_intervention_state(baseline_parameters)

## 4.2. Intervention Transmission Equations ----
intervention_transmission_model <- function(time, state, parameters, intervention, climate_function = NULL) {
  effective <- effective_intervention_parameters(time, parameters, intervention, climate_function)
  S_h <- state[["S_h"]]
  I_h <- state[["I_h"]]
  S_m <- state[["S_m"]]
  E_m <- state[["E_m"]]
  I_m <- state[["I_m"]]
  N_h <- parameters[["N_h"]]
  lambda_h <- effective[["a"]] * effective[["b"]] * I_m / N_h
  lambda_m <- effective[["a"]] * effective[["c"]] * I_h / N_h
  human_infections <- lambda_h * S_h
  mosquito_infections <- lambda_m * S_m
  recoveries <- effective[["gamma"]] * I_h
  dS_h <- -human_infections + recoveries
  dI_h <- human_infections - recoveries
  dS_m <- effective[["Recruitment"]] - mosquito_infections - effective[["mu_m"]] * S_m
  dE_m <- mosquito_infections - (effective[["sigma_m"]] + effective[["mu_m"]]) * E_m
  dI_m <- effective[["sigma_m"]] * E_m - effective[["mu_m"]] * I_m
  list(c(dS_h, dI_h, dS_m, dE_m, dI_m, human_infections, I_h))
}

## 4.3. Numerical Intervention Simulation ----
simulate_intervention <- function(parameters, intervention, days = intervention_days, initial_state = NULL, output_step = 1, climate_function = NULL) {
  if (!transmission_environment$validate_parameters(parameters)) stop("Invalid biological parameters.")
  if (!validate_intervention(intervention)) stop("Invalid intervention parameters.")
  if (is.null(initial_state)) initial_state <- create_intervention_state(parameters)
  expected_names <- c("S_h", "I_h", "S_m", "E_m", "I_m", "Cumulative_Infections", "Infectious_Person_Days")
  if (!all(expected_names %in% names(initial_state))) stop("Incomplete initial state.")
  initial_state <- initial_state[expected_names]
  if (any(!is.finite(initial_state)) || any(initial_state < 0)) stop("Invalid initial state.")
  if (abs(sum(initial_state[c("S_h", "I_h")]) - parameters[["N_h"]]) > numerical_tolerance) stop("Incorrect initial human population.")
  if (!is.finite(days) || days <= 0 || !is.finite(output_step) || output_step <= 0) stop("Invalid simulation duration.")
  change_points <- c(intervention[["start_day"]], intervention[["start_day"]] + intervention[["scaleup_days"]])
  change_points <- change_points[change_points >= 0 & change_points <= days]
  times <- sort(unique(c(seq(0, days, by = output_step), days, change_points)))
  solution <- deSolve::ode(y = initial_state, times = times, func = intervention_transmission_model, parms = parameters, method = "lsoda", rtol = solver_rtol, atol = solver_atol, intervention = intervention, climate_function = climate_function)
  solution <- as_tibble(as.data.frame(solution)) %>% rename(Day = time)
  if (nrow(solution) != length(times)) stop("Incomplete numerical solution.")
  if (any(!is.finite(as.matrix(solution)))) stop("Non-finite numerical solution.")
  if (any(as.matrix(solution[, expected_names[1:5]]) < -numerical_tolerance)) stop("Negative compartment values.")
  solution <- solution %>% mutate(across(all_of(expected_names[1:5]), ~ pmax(0, .x)))
  effective <- map_dfr(solution$Day, function(day) as_tibble_row(as.list(effective_intervention_parameters(day, parameters, intervention, climate_function))))
  solution <- bind_cols(solution, effective) %>% mutate(Human_Population = S_h + I_h, Mosquito_Population = S_m + E_m + I_m, Human_Prevalence = I_h / Human_Population, Mosquito_Prevalence = if_else(Mosquito_Population > 0, I_m / Mosquito_Population, 0), Mosquito_Human_Ratio = Mosquito_Population / Human_Population, Daily_New_Infections = a * b * I_m * S_h / Human_Population, Daily_Incidence_per_1000 = 1000 * Daily_New_Infections / Human_Population, Cumulative_Incidence_per_1000 = 1000 * Cumulative_Infections / Human_Population, Equilibrium_Vector_Ratio = Recruitment / (mu_m * Human_Population), Instantaneous_R0 = transmission_environment$calculate_dynamic_reproduction(a, b, c, gamma, mu_m, sigma_m, Mosquito_Human_Ratio), Instantaneous_Re = transmission_environment$calculate_dynamic_reproduction(a, b, c, gamma, mu_m, sigma_m, Mosquito_Human_Ratio, S_h / Human_Population, if_else(Mosquito_Population > 0, S_m / Mosquito_Population, 0)), Control_R0 = transmission_environment$calculate_dynamic_reproduction(a, b, c, gamma, mu_m, sigma_m, Equilibrium_Vector_Ratio))
  solution
}

## 4.4. Safe Simulation Wrapper ----
safe_simulate_intervention <- function(parameters, intervention, days = intervention_days, initial_state = NULL, output_step = 1, climate_function = NULL) {
  tryCatch(simulate_intervention(parameters, intervention, days, initial_state, output_step, climate_function), error = function(e) e)
}

## 4.5. Simulation Summary ----
summarise_intervention <- function(solution, scenario) {
  if (inherits(solution, "error")) return(tibble(Scenario = scenario, Successful = FALSE, Status = conditionMessage(solution)))
  final <- slice_tail(solution, n = 1)
  threshold_days <- solution$Day[solution$Control_R0 < 1]
  tibble(Scenario = scenario, Successful = TRUE, Status = "Completed", Simulation_Days = final$Day, Initial_Prevalence = first(solution$Human_Prevalence), Final_Prevalence = final$Human_Prevalence, Final_Mosquito_Prevalence = final$Mosquito_Prevalence, Final_Mosquito_Human_Ratio = final$Mosquito_Human_Ratio, Cumulative_Infections = final$Cumulative_Infections, Infectious_Person_Days = final$Infectious_Person_Days, Mean_Prevalence = final$Infectious_Person_Days / (final$Human_Population * final$Day), Final_Control_R0 = final$Control_R0, Final_Instantaneous_Re = final$Instantaneous_Re, First_Day_Control_R0_Below_One = if (length(threshold_days) > 0) min(threshold_days) else NA_real_, Maximum_Human_Population_Error = max(abs(solution$Human_Population - first(solution$Human_Population))))
}


# 5. Intervention Scenario Construction ----
## 5.1. Individual Intervention Scenarios ----
scenario_interventions <- list(No_Intervention = default_intervention, ITN_Low = modify_intervention(updates = c(itn_coverage = 0.40)), ITN_Moderate = modify_intervention(updates = c(itn_coverage = 0.60)), ITN_High = modify_intervention(updates = c(itn_coverage = 0.80)), IRS_Moderate = modify_intervention(updates = c(irs_coverage = 0.60)), IRS_High = modify_intervention(updates = c(irs_coverage = 0.80)), Treatment_Moderate = modify_intervention(updates = c(treatment_coverage = 0.60)), Treatment_High = modify_intervention(updates = c(treatment_coverage = 0.80)), LSM_Moderate = modify_intervention(updates = c(lsm_coverage = 0.60)), LSM_High = modify_intervention(updates = c(lsm_coverage = 0.80)))

## 5.2. Combined Intervention Scenarios ----
scenario_interventions$ITN_IRS <- modify_intervention(updates = c(itn_coverage = 0.80, irs_coverage = 0.80))
scenario_interventions$ITN_Treatment <- modify_intervention(updates = c(itn_coverage = 0.80, treatment_coverage = 0.80))
scenario_interventions$IRS_Treatment <- modify_intervention(updates = c(irs_coverage = 0.80, treatment_coverage = 0.80))
scenario_interventions$Combined_Moderate <- modify_intervention(updates = c(itn_coverage = 0.60, irs_coverage = 0.60, treatment_coverage = 0.60, lsm_coverage = 0.60))
scenario_interventions$Combined_High <- modify_intervention(updates = c(itn_coverage = 0.80, irs_coverage = 0.80, treatment_coverage = 0.80, lsm_coverage = 0.80))

## 5.3. Survey-Informed Coverage Scenarios ----
scenario_interventions$ITN_KMIS_2020 <- modify_intervention(updates = c(itn_coverage = survey_coverage_context$Population_ITN_Use[1]))
scenario_interventions$ITN_KDHS_2022 <- modify_intervention(updates = c(itn_coverage = survey_coverage_context$Population_ITN_Use[2]))

## 5.4. Implementation Schedule Scenarios ----
scenario_interventions$Combined_Gradual <- modify_intervention(scenario_interventions$Combined_High, c(scaleup_days = 180))
scenario_interventions$Combined_Delayed <- modify_intervention(scenario_interventions$Combined_High, c(start_day = 180))
scenario_interventions$Combined_Deterioration <- modify_intervention(scenario_interventions$Combined_High, c(half_life_days = 365))
scenario_interventions$Combined_Gradual_Deterioration <- modify_intervention(scenario_interventions$Combined_High, c(scaleup_days = 180, half_life_days = 365))
scenario_parameter_table <- imap_dfr(scenario_interventions, function(intervention, scenario) bind_cols(tibble(Scenario = scenario), as_tibble_row(as.list(intervention))))


# 6. Intervention Scenario Simulations ----
## 6.1. Execute Scenario Simulations ----
cat("\nRunning intervention scenarios...\n")
intervention_simulations <- imap(scenario_interventions, function(intervention, scenario) {
  cat("Scenario:", scenario, "\n")
  safe_simulate_intervention(baseline_parameters, intervention, initial_state = baseline_intervention_state)
})
intervention_scenario_summary <- imap_dfr(intervention_simulations, summarise_intervention)
intervention_scenario_status <- intervention_scenario_summary %>% select(Scenario, Successful, Status)
if (inherits(intervention_simulations$No_Intervention, "error")) stop("No-intervention reference simulation failed.")
successful_scenarios <- names(intervention_simulations)[map_lgl(intervention_simulations, ~ !inherits(.x, "error"))]
intervention_trajectories <- map_dfr(successful_scenarios, function(scenario) intervention_simulations[[scenario]] %>% mutate(Scenario = scenario, .before = 1))

## 6.2. Counterfactual Scenario Comparison ----
reference_summary <- intervention_scenario_summary %>% filter(Scenario == "No_Intervention")
intervention_comparison <- intervention_scenario_summary %>% filter(Successful) %>% mutate(Infections_Averted = reference_summary$Cumulative_Infections - Cumulative_Infections, Infection_Reduction_Percent = safe_percentage_reduction(reference_summary$Cumulative_Infections, Cumulative_Infections), Infectious_Person_Days_Averted = reference_summary$Infectious_Person_Days - Infectious_Person_Days, Person_Day_Reduction_Percent = safe_percentage_reduction(reference_summary$Infectious_Person_Days, Infectious_Person_Days), Final_Prevalence_Reduction_pp = 100 * (reference_summary$Final_Prevalence - Final_Prevalence), Final_Prevalence_Reduction_Percent = safe_percentage_reduction(reference_summary$Final_Prevalence, Final_Prevalence), Control_R0_Reduction_Percent = safe_percentage_reduction(baseline_R0, Final_Control_R0), Below_Transmission_Threshold = Final_Control_R0 < 1) %>% arrange(desc(Person_Day_Reduction_Percent))

## 6.3. Monthly Aggregation ----
aggregate_intervention_monthly <- function(solution, start_date = as.Date("2026-01-01")) {
  if (any(abs(diff(solution$Day) - 1) > numerical_tolerance)) stop("Daily simulation output required.")
  solution %>% mutate(New_Infections = Cumulative_Infections - lag(Cumulative_Infections), New_Infectious_Person_Days = Infectious_Person_Days - lag(Infectious_Person_Days), Date = start_date + as.integer(Day) - 1L) %>% filter(Day > 0) %>% mutate(Month = floor_date(Date, "month")) %>% group_by(Month) %>% summarise(Days = n(), New_Infections = sum(New_Infections), Infectious_Person_Days = sum(New_Infectious_Person_Days), Mean_Prevalence = sum(New_Infectious_Person_Days) / (first(Human_Population) * n()), Incidence_per_1000 = 1000 * sum(New_Infections) / first(Human_Population), Standardised_30_Day_Incidence = 30000 * sum(New_Infections) / (first(Human_Population) * n()), Mean_Control_R0 = mean(Control_R0), .groups = "drop")
}
intervention_monthly_results <- map_dfr(successful_scenarios, function(scenario) aggregate_intervention_monthly(intervention_simulations[[scenario]]) %>% mutate(Scenario = scenario, .before = 1))

## 6.4. Annual Aggregation ----
intervention_annual_results <- intervention_monthly_results %>% mutate(Year = year(Month)) %>% group_by(Scenario, Year) %>% summarise(Mean_Prevalence = weighted.mean(Mean_Prevalence, Days), Mean_Control_R0 = weighted.mean(Mean_Control_R0, Days), New_Infections = sum(New_Infections), Infectious_Person_Days = sum(Infectious_Person_Days), Incidence_per_1000 = sum(Incidence_per_1000), Days = sum(Days), .groups = "drop")

## 6.5. Monthly Counterfactual Differences ----
reference_monthly <- intervention_monthly_results %>% filter(Scenario == "No_Intervention") %>% select(Month, Reference_Infections = New_Infections, Reference_Person_Days = Infectious_Person_Days)
intervention_monthly_comparison <- intervention_monthly_results %>% left_join(reference_monthly, by = "Month") %>% mutate(Infections_Averted = Reference_Infections - New_Infections, Infectious_Person_Days_Averted = Reference_Person_Days - Infectious_Person_Days)


# 7. Coverage and Effectiveness Analysis ----
## 7.1. Coverage-Effectiveness Grid ----
cat("\nEvaluating coverage-effectiveness combinations...\n")
coverage_values <- seq(0, 1, by = 0.05)
effectiveness_values <- seq(0, 1, by = 0.05)
coverage_effectiveness_grid <- expand_grid(Intervention = c("ITN", "IRS", "LSM"), Coverage = coverage_values, Effectiveness = effectiveness_values) %>% pmap_dfr(function(Intervention, Coverage, Effectiveness) {
  intervention <- switch(Intervention, ITN = modify_intervention(updates = c(itn_coverage = Coverage, itn_biting_effectiveness = Effectiveness, itn_mortality_effectiveness = 0.30)), IRS = modify_intervention(updates = c(irs_coverage = Coverage, irs_mortality_effectiveness = Effectiveness)), LSM = modify_intervention(updates = c(lsm_coverage = Coverage, lsm_effectiveness = Effectiveness)))
  equilibrium <- calculate_intervention_equilibrium(baseline_parameters, intervention)
  tibble(Intervention = Intervention, Coverage = Coverage, Effectiveness = Effectiveness, R0 = equilibrium[["R0"]], Equilibrium_Prevalence = equilibrium[["Human_Prevalence"]], Mosquito_Human_Ratio = equilibrium[["Mosquito_Human_Ratio"]], Below_Threshold = equilibrium[["R0"]] < 1)
})

## 7.2. Treatment Coverage and Duration Grid ----
treatment_coverage_grid <- expand_grid(Coverage = coverage_values, Treatment_Duration = seq(7, 60, by = 1)) %>% pmap_dfr(function(Coverage, Treatment_Duration) {
  intervention <- modify_intervention(updates = c(treatment_coverage = Coverage, treatment_duration = Treatment_Duration))
  equilibrium <- calculate_intervention_equilibrium(baseline_parameters, intervention)
  tibble(Coverage = Coverage, Treatment_Duration = Treatment_Duration, R0 = equilibrium[["R0"]], Equilibrium_Prevalence = equilibrium[["Human_Prevalence"]], Below_Threshold = equilibrium[["R0"]] < 1)
})

## 7.3. Individual Intervention Coverage Curves ----
individual_coverage_results <- expand_grid(Intervention = c("ITN", "IRS", "Treatment", "LSM", "Combined"), Coverage = seq(0, 1, by = 0.01)) %>% pmap_dfr(function(Intervention, Coverage) {
  intervention <- switch(Intervention, ITN = modify_intervention(updates = c(itn_coverage = Coverage)), IRS = modify_intervention(updates = c(irs_coverage = Coverage)), Treatment = modify_intervention(updates = c(treatment_coverage = Coverage)), LSM = modify_intervention(updates = c(lsm_coverage = Coverage)), Combined = modify_intervention(updates = c(itn_coverage = Coverage, irs_coverage = Coverage, treatment_coverage = Coverage, lsm_coverage = Coverage)))
  equilibrium <- calculate_intervention_equilibrium(baseline_parameters, intervention)
  tibble(Intervention = Intervention, Coverage = Coverage, R0 = equilibrium[["R0"]], Equilibrium_Prevalence = equilibrium[["Human_Prevalence"]], Below_Threshold = equilibrium[["R0"]] < 1)
})

## 7.4. Minimum Coverage Thresholds ----
intervention_coverage_thresholds <- individual_coverage_results %>% group_by(Intervention) %>% summarise(Minimum_Coverage_Below_One = if (any(Below_Threshold)) min(Coverage[Below_Threshold]) else NA_real_, R0_at_Full_Coverage = R0[which.max(Coverage)], Threshold_Achievable = any(Below_Threshold), Coverage_Grid_Resolution = 0.01, .groups = "drop")

## 7.5. Combined Intervention Coverage Surface ----
combined_coverage_grid <- expand_grid(ITN_Coverage = coverage_values, Treatment_Coverage = coverage_values) %>% pmap_dfr(function(ITN_Coverage, Treatment_Coverage) {
  intervention <- modify_intervention(updates = c(itn_coverage = ITN_Coverage, treatment_coverage = Treatment_Coverage))
  equilibrium <- calculate_intervention_equilibrium(baseline_parameters, intervention)
  tibble(ITN_Coverage = ITN_Coverage, Treatment_Coverage = Treatment_Coverage, R0 = equilibrium[["R0"]], Equilibrium_Prevalence = equilibrium[["Human_Prevalence"]], Below_Threshold = equilibrium[["R0"]] < 1)
})


# 8. Combined Intervention Effects ----
## 8.1. Combined Effect Comparison ----
combination_definitions <- tribble(~Combination, ~Intervention_A, ~Intervention_B, "ITN_IRS", "ITN_High", "IRS_High", "ITN_Treatment", "ITN_High", "Treatment_High", "IRS_Treatment", "IRS_High", "Treatment_High")
combined_effect_results <- pmap_dfr(combination_definitions, function(Combination, Intervention_A, Intervention_B) {
  a <- intervention_comparison %>% filter(Scenario == Intervention_A)
  b <- intervention_comparison %>% filter(Scenario == Intervention_B)
  combined <- intervention_comparison %>% filter(Scenario == Combination)
  if (nrow(a) != 1 || nrow(b) != 1 || nrow(combined) != 1) return(tibble(Combination = Combination, Available = FALSE))
  reference <- reference_summary$Infectious_Person_Days
  expected_remaining <- a$Infectious_Person_Days * b$Infectious_Person_Days / reference
  expected_reduction <- 100 * (1 - expected_remaining / reference)
  tibble(Combination = Combination, Available = TRUE, Intervention_A = Intervention_A, Intervention_B = Intervention_B, Individual_A_Reduction = a$Person_Day_Reduction_Percent, Individual_B_Reduction = b$Person_Day_Reduction_Percent, Expected_Multiplicative_Reduction = expected_reduction, Simulated_Combined_Reduction = combined$Person_Day_Reduction_Percent, Difference_pp = combined$Person_Day_Reduction_Percent - expected_reduction, Interpretation = "Comparison with an illustrative multiplicative benchmark; not empirical evidence of synergy")
})

## 8.2. Implementation Timing Comparison ----
implementation_scenarios <- c("No_Intervention", "Combined_High", "Combined_Gradual", "Combined_Delayed", "Combined_Deterioration", "Combined_Gradual_Deterioration")
implementation_comparison <- intervention_comparison %>% filter(Scenario %in% implementation_scenarios)
implementation_trajectories <- intervention_trajectories %>% filter(Scenario %in% implementation_scenarios)


# 9. Seasonal Intervention Sensitivity ----
## 9.1. Climate-Driven Biological Parameters ----
seasonal_parameters <- baseline_parameters
seasonal_parameters[["climate_enabled"]] <- 1
national_climate_function <- transmission_environment$make_climate_function(transmission_bundle$national_monthly_climatology)
seasonal_burnin <- transmission_environment$simulate_transmission(seasonal_parameters, days = 3650, initial_state = transmission_environment$create_initial_state(seasonal_parameters), climate_function = national_climate_function, output_step = 365)
seasonal_initial_state <- as.numeric(unlist(slice_tail(seasonal_burnin, n = 1)[c("S_h", "I_h", "S_m", "E_m", "I_m")], use.names = FALSE))
names(seasonal_initial_state) <- c("S_h", "I_h", "S_m", "E_m", "I_m")
seasonal_initial_state <- c(seasonal_initial_state, Cumulative_Infections = 0, Infectious_Person_Days = 0)

## 9.2. Seasonal Intervention Scenarios ----
seasonal_scenario_names <- c("No_Intervention", "ITN_High", "IRS_High", "Treatment_High", "LSM_High", "Combined_High")
seasonal_intervention_simulations <- map(set_names(seasonal_scenario_names), function(scenario) safe_simulate_intervention(seasonal_parameters, scenario_interventions[[scenario]], initial_state = seasonal_initial_state, climate_function = national_climate_function))
seasonal_intervention_summary <- imap_dfr(seasonal_intervention_simulations, summarise_intervention)
seasonal_intervention_status <- seasonal_intervention_summary %>% select(Scenario, Successful, Status)
if (inherits(seasonal_intervention_simulations$No_Intervention, "error")) stop("Seasonal reference simulation failed.")
seasonal_reference <- seasonal_intervention_summary %>% filter(Scenario == "No_Intervention")
seasonal_intervention_comparison <- seasonal_intervention_summary %>% filter(Successful) %>% mutate(Infections_Averted = seasonal_reference$Cumulative_Infections - Cumulative_Infections, Person_Days_Averted = seasonal_reference$Infectious_Person_Days - Infectious_Person_Days, Person_Day_Reduction_Percent = safe_percentage_reduction(seasonal_reference$Infectious_Person_Days, Infectious_Person_Days))
seasonal_successful <- names(seasonal_intervention_simulations)[map_lgl(seasonal_intervention_simulations, ~ !inherits(.x, "error"))]
seasonal_intervention_trajectories <- map_dfr(seasonal_successful, function(scenario) seasonal_intervention_simulations[[scenario]] %>% mutate(Scenario = scenario, .before = 1))


# 10. Intervention Uncertainty Analysis ----
## 10.1. Biological Parameter Sample Selection ----
cat("\nPreparing paired intervention uncertainty simulations...\n")
biological_parameter_names <- transmission_bundle$parameter_ranges$Parameter
if (!all(biological_parameter_names %in% names(transmission_parameter_samples))) stop("Script 09 parameter sample columns are incomplete.")
eligible_parameter_samples <- transmission_parameter_samples %>% filter(if_all(all_of(biological_parameter_names), is.finite))
if (nrow(eligible_parameter_samples) < intervention_uncertainty_iterations) stop("Insufficient biological parameter samples.")
set.seed(2026)
intervention_parameter_samples <- eligible_parameter_samples %>% slice_sample(n = intervention_uncertainty_iterations) %>% rename(Source_Iteration = Iteration) %>% mutate(Iteration = row_number(), .before = 1)

## 10.2. Intervention Effectiveness Uncertainty ----
intervention_parameter_samples <- intervention_parameter_samples %>% mutate(ITN_Biting_Effectiveness = runif(n(), 0.30, 0.70), ITN_Mortality_Effectiveness = runif(n(), 0.10, 0.50), IRS_Mortality_Effectiveness = runif(n(), 0.25, 0.75), Treatment_Duration = runif(n(), 7, 21), LSM_Effectiveness = runif(n(), 0.25, 0.75))
uncertainty_effectiveness_ranges <- tibble(Parameter = c("ITN_Biting_Effectiveness", "ITN_Mortality_Effectiveness", "IRS_Mortality_Effectiveness", "Treatment_Duration", "LSM_Effectiveness"), Minimum = c(0.30, 0.10, 0.25, 7, 0.25), Maximum = c(0.70, 0.50, 0.75, 21, 0.75), Distribution = "Uniform", Evidence_Status = "Illustrative uncertainty range")

## 10.3. Paired Numerical Simulations ----
uncertainty_scenarios <- c("No_Intervention", "ITN_High", "IRS_High", "Treatment_High", "LSM_High", "Combined_High")
uncertainty_result_list <- vector("list", intervention_uncertainty_iterations)
uncertainty_status_list <- vector("list", intervention_uncertainty_iterations)
for (i in seq_len(intervention_uncertainty_iterations)) {
  sample <- intervention_parameter_samples[i, ]
  parameters <- baseline_parameters
  parameters[biological_parameter_names] <- as.numeric(unlist(sample[biological_parameter_names], use.names = FALSE))
  initial_state <- create_intervention_state(parameters, equilibrium = FALSE)
  iteration_results <- map_dfr(uncertainty_scenarios, function(scenario) {
    intervention <- modify_intervention(scenario_interventions[[scenario]], c(itn_biting_effectiveness = sample$ITN_Biting_Effectiveness, itn_mortality_effectiveness = sample$ITN_Mortality_Effectiveness, irs_mortality_effectiveness = sample$IRS_Mortality_Effectiveness, treatment_duration = sample$Treatment_Duration, lsm_effectiveness = sample$LSM_Effectiveness))
    solution <- safe_simulate_intervention(parameters, intervention, days = 365, initial_state = initial_state, output_step = 30)
    summarise_intervention(solution, scenario) %>% mutate(Iteration = i, Reference_R0 = transmission_environment$calculate_reproduction_number(parameters), .before = 1)
  })
  uncertainty_status_list[[i]] <- iteration_results %>% select(Iteration, Scenario, Successful, Status)
  uncertainty_result_list[[i]] <- iteration_results
  if (i %% 20 == 0) cat("Completed", i, "of", intervention_uncertainty_iterations, "paired parameter samples\n")
}
intervention_uncertainty_status <- bind_rows(uncertainty_status_list)
intervention_uncertainty_results <- bind_rows(uncertainty_result_list)

## 10.4. Paired Counterfactual Comparisons ----
uncertainty_reference <- intervention_uncertainty_results %>% filter(Scenario == "No_Intervention", Successful) %>% select(Iteration, Reference_Infections = Cumulative_Infections, Reference_Person_Days = Infectious_Person_Days, Reference_Prevalence = Final_Prevalence)
intervention_uncertainty_comparison <- intervention_uncertainty_results %>% filter(Successful) %>% inner_join(uncertainty_reference, by = "Iteration") %>% mutate(Infections_Averted = Reference_Infections - Cumulative_Infections, Person_Days_Averted = Reference_Person_Days - Infectious_Person_Days, Infection_Reduction_Percent = safe_percentage_reduction(Reference_Infections, Cumulative_Infections), Person_Day_Reduction_Percent = safe_percentage_reduction(Reference_Person_Days, Infectious_Person_Days), Prevalence_Reduction_pp = 100 * (Reference_Prevalence - Final_Prevalence), Below_Threshold = Final_Control_R0 < 1)

## 10.5. Uncertainty Summary ----
intervention_uncertainty_summary <- intervention_uncertainty_comparison %>% select(Iteration, Scenario, Final_Control_R0, Final_Prevalence, Infections_Averted, Person_Days_Averted, Infection_Reduction_Percent, Person_Day_Reduction_Percent, Prevalence_Reduction_pp) %>% pivot_longer(-c(Iteration, Scenario), names_to = "Indicator", values_to = "Value") %>% group_by(Scenario, Indicator) %>% summarise(Iterations = sum(is.finite(Value)), Lower_2_5 = safe_quantile(Value, 0.025), Median = safe_quantile(Value, 0.50), Upper_97_5 = safe_quantile(Value, 0.975), .groups = "drop")

## 10.6. Transmission Threshold Uncertainty ----
intervention_threshold_uncertainty <- intervention_uncertainty_comparison %>% group_by(Scenario) %>% summarise(Iterations = n(), Below_Threshold_Count = sum(Below_Threshold), Fraction_Below_Threshold = mean(Below_Threshold), Reference_Above_Threshold = sum(Reference_R0 > 1), Reference_Above_And_Control_Below = sum(Reference_R0 > 1 & Below_Threshold), Fraction_Crossing_Threshold = ifelse(Reference_Above_Threshold > 0, Reference_Above_And_Control_Below / Reference_Above_Threshold, NA_real_), .groups = "drop") %>% rename(Below_Threshold = Below_Threshold_Count)


# 11. Visualisation ----
## 11.1. Individual Intervention Prevalence ----
individual_plot_scenarios <- c("No_Intervention", "ITN_High", "IRS_High", "Treatment_High", "LSM_High")
plot_individual_prevalence <- intervention_trajectories %>% filter(Scenario %in% individual_plot_scenarios) %>% ggplot(aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Human infection prevalence under individual interventions", subtitle = "Common endemic initial conditions", x = "Simulation day", y = "Human prevalence") + theme_intervention()
save_intervention_plot(plot_individual_prevalence, "01_individual_intervention_prevalence.png")

## 11.2. Combined Intervention Prevalence ----
combined_plot_scenarios <- c("No_Intervention", "ITN_IRS", "ITN_Treatment", "IRS_Treatment", "Combined_Moderate", "Combined_High")
plot_combined_prevalence <- intervention_trajectories %>% filter(Scenario %in% combined_plot_scenarios) %>% ggplot(aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Combined malaria intervention scenarios", x = "Simulation day", y = "Human prevalence") + theme_intervention()
save_intervention_plot(plot_combined_prevalence, "02_combined_intervention_prevalence.png")

## 11.3. Mosquito Abundance ----
plot_mosquito_abundance <- intervention_trajectories %>% filter(Scenario %in% c(individual_plot_scenarios, "Combined_High")) %>% ggplot(aes(Day, Mosquito_Human_Ratio, colour = Scenario)) + geom_line(linewidth = 0.9) + labs(title = "Intervention effects on mosquito abundance", x = "Simulation day", y = "Mosquito-to-human ratio") + theme_intervention()
save_intervention_plot(plot_mosquito_abundance, "03_mosquito_abundance.png")

## 11.4. Control Reproduction Number ----
plot_control_R0 <- intervention_trajectories %>% filter(Scenario %in% c(individual_plot_scenarios, "Combined_High")) %>% ggplot(aes(Day, Control_R0, colour = Scenario)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.9) + labs(title = "Control reproduction number by intervention", x = "Simulation day", y = "Control reproduction number") + theme_intervention()
save_intervention_plot(plot_control_R0, "04_control_reproduction_number.png")

## 11.5. Effective Reproduction Number ----
plot_effective_Re <- intervention_trajectories %>% filter(Scenario %in% c(individual_plot_scenarios, "Combined_High")) %>% ggplot(aes(Day, Instantaneous_Re, colour = Scenario)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.9) + labs(title = "Effective reproduction number following intervention", x = "Simulation day", y = "Instantaneous effective reproduction number") + theme_intervention()
save_intervention_plot(plot_effective_Re, "05_effective_reproduction_number.png")

## 11.6. Standardised Monthly Incidence ----
plot_monthly_incidence <- intervention_monthly_results %>% filter(Scenario %in% c(individual_plot_scenarios, "Combined_High")) %>% ggplot(aes(Month, Standardised_30_Day_Incidence, colour = Scenario)) + geom_line(linewidth = 0.8) + labs(title = "Standardised monthly simulated infection incidence", x = "Illustrative simulation calendar", y = "Infections per 1,000 per 30 days", caption = "Simulated infection episodes, not reported clinical cases.") + theme_intervention()
save_intervention_plot(plot_monthly_incidence, "06_monthly_infection_incidence.png")

## 11.7. Cumulative Infections Averted ----
plot_infections_averted <- intervention_comparison %>% ggplot(aes(reorder(Scenario, Infections_Averted), Infections_Averted)) + geom_col(fill = "#2166AC") + coord_flip() + scale_y_continuous(labels = comma) + labs(title = "Simulated infection episodes averted", x = NULL, y = "Infections averted relative to reference") + theme_intervention()
save_intervention_plot(plot_infections_averted, "07_infections_averted.png", height = 9)

## 11.8. Infectious Person-Days Averted ----
plot_person_days_averted <- intervention_comparison %>% ggplot(aes(reorder(Scenario, Person_Day_Reduction_Percent), Person_Day_Reduction_Percent)) + geom_col(fill = "#2166AC") + coord_flip() + labs(title = "Reduction in infectious person-days", x = NULL, y = "Reduction relative to reference (%)") + theme_intervention()
save_intervention_plot(plot_person_days_averted, "08_infectious_person_days_averted.png", height = 9)

## 11.9. Final Prevalence Comparison ----
plot_final_prevalence <- intervention_comparison %>% ggplot(aes(reorder(Scenario, Final_Prevalence), Final_Prevalence)) + geom_col(fill = "#2166AC") + coord_flip() + scale_y_continuous(labels = percent_format()) + labs(title = "Final human prevalence across intervention scenarios", x = NULL, y = "Simulated prevalence") + theme_intervention()
save_intervention_plot(plot_final_prevalence, "09_final_prevalence_comparison.png", height = 9)

## 11.10. Coverage Response Curves ----
plot_coverage_response <- ggplot(individual_coverage_results, aes(Coverage, R0, colour = Intervention)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.9) + scale_x_continuous(labels = percent_format()) + labs(title = "Intervention coverage and transmission thresholds", x = "Intervention coverage", y = "Control reproduction number") + theme_intervention()
save_intervention_plot(plot_coverage_response, "10_coverage_response_curves.png")

## 11.11. Coverage and Effectiveness Surfaces ----
plot_coverage_effectiveness <- ggplot(coverage_effectiveness_grid, aes(Coverage, Effectiveness, fill = R0)) + geom_tile() + facet_wrap(~ Intervention) + scale_fill_viridis_c() + scale_x_continuous(labels = percent_format()) + scale_y_continuous(labels = percent_format()) + labs(title = "Coverage and effectiveness sensitivity", x = "Coverage", y = "Effectiveness", fill = "Control R0") + theme_intervention()
save_intervention_plot(plot_coverage_effectiveness, "11_coverage_effectiveness_surfaces.png", width = 12)

## 11.12. Treatment Coverage and Duration ----
plot_treatment_grid <- ggplot(treatment_coverage_grid, aes(Coverage, Treatment_Duration, fill = R0)) + geom_tile() + geom_contour(aes(z = R0), breaks = 1, colour = "white", linewidth = 0.8) + scale_fill_viridis_c() + scale_x_continuous(labels = percent_format()) + labs(title = "Treatment coverage and infectious duration", x = "Treatment coverage", y = "Treated infectious duration (days)", fill = "Control R0") + theme_intervention()
save_intervention_plot(plot_treatment_grid, "12_treatment_coverage_duration.png")

## 11.13. Combined Coverage Surface ----
plot_combined_grid <- ggplot(combined_coverage_grid, aes(ITN_Coverage, Treatment_Coverage, fill = R0)) + geom_tile() + geom_contour(aes(z = R0), breaks = 1, colour = "white", linewidth = 0.9) + scale_fill_viridis_c() + scale_x_continuous(labels = percent_format()) + scale_y_continuous(labels = percent_format()) + labs(title = "Combined ITN and treatment coverage", subtitle = "White contour indicates the theoretical transmission threshold", x = "ITN coverage", y = "Treatment coverage", fill = "Control R0") + theme_intervention()
save_intervention_plot(plot_combined_grid, "13_combined_coverage_surface.png")

## 11.14. Implementation Timing ----
plot_implementation <- ggplot(implementation_trajectories, aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.8) + scale_y_continuous(labels = percent_format()) + labs(title = "Intervention timing and durability", x = "Simulation day", y = "Human prevalence") + theme_intervention()
save_intervention_plot(plot_implementation, "14_implementation_timing.png")

## 11.15. Protection Deterioration ----
plot_deterioration <- implementation_trajectories %>% filter(Scenario != "No_Intervention") %>% ggplot(aes(Day, ITN_Coverage, colour = Scenario)) + geom_line(linewidth = 0.8) + scale_y_continuous(labels = percent_format()) + labs(title = "Effective protection over time", x = "Simulation day", y = "Effective ITN coverage") + theme_intervention()
save_intervention_plot(plot_deterioration, "15_protection_deterioration.png")

## 11.16. Seasonal Intervention Dynamics ----
plot_seasonal_intervention <- ggplot(seasonal_intervention_trajectories, aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.8) + scale_y_continuous(labels = percent_format()) + labs(title = "Intervention performance under seasonal climate forcing", x = "Simulation day", y = "Human prevalence", caption = "Exploratory climate-driven scenarios; not calibrated forecasts.") + theme_intervention()
save_intervention_plot(plot_seasonal_intervention, "16_seasonal_intervention_dynamics.png")

## 11.17. Survey-Informed Coverage Context ----
plot_survey_coverage <- survey_coverage_context %>% select(Survey, Household_ITN_Ownership, Population_ITN_Access, Population_ITN_Use) %>% pivot_longer(-Survey, names_to = "Indicator", values_to = "Coverage") %>% ggplot(aes(Indicator, Coverage, fill = Survey)) + geom_col(position = "dodge") + scale_y_continuous(labels = percent_format()) + labs(title = "Survey-weighted ITN coverage indicators", subtitle = "Previously derived KMIS 2020 and KDHS 2022 estimates", x = NULL, y = "Coverage") + theme_intervention() + theme(axis.text.x = element_text(angle = 15, hjust = 1))
save_intervention_plot(plot_survey_coverage, "17_survey_coverage_context.png")

## 11.18. Intervention Uncertainty ----
plot_uncertainty <- intervention_uncertainty_summary %>% filter(Indicator == "Person_Day_Reduction_Percent", Scenario != "No_Intervention") %>% ggplot(aes(reorder(Scenario, Median), Median)) + geom_errorbar(aes(ymin = Lower_2_5, ymax = Upper_97_5), width = 0.2) + geom_point(size = 3, colour = "#2166AC") + coord_flip() + labs(title = "Intervention outcomes under parameter uncertainty", subtitle = "Median and central 95% simulation ranges", x = NULL, y = "Infectious person-day reduction (%)") + theme_intervention()
save_intervention_plot(plot_uncertainty, "18_intervention_uncertainty.png")

## 11.19. Reproduction Number Uncertainty ----
plot_R0_uncertainty <- ggplot(intervention_uncertainty_comparison, aes(Scenario, Final_Control_R0)) + geom_boxplot(fill = "#92C5DE", outlier.alpha = 0.3) + geom_hline(yintercept = 1, linetype = "dashed") + coord_flip() + labs(title = "Control reproduction number uncertainty", x = NULL, y = "Control reproduction number") + theme_intervention()
save_intervention_plot(plot_R0_uncertainty, "19_reproduction_number_uncertainty.png")

## 11.20. Transmission Threshold Uncertainty ----
plot_threshold_uncertainty <- ggplot(intervention_threshold_uncertainty, aes(reorder(Scenario, Fraction_Below_Threshold), Fraction_Below_Threshold)) + geom_col(fill = "#2166AC") + coord_flip() + scale_y_continuous(labels = percent_format()) + labs(title = "Sampled scenarios below the transmission threshold", x = NULL, y = "Fraction of parameter samples", caption = "Not an estimated probability of malaria elimination.") + theme_intervention()
save_intervention_plot(plot_threshold_uncertainty, "20_transmission_threshold_uncertainty.png")

## 11.21. Combined Effect Benchmark ----
plot_combined_effect <- combined_effect_results %>% filter(Available) %>% select(Combination, Expected_Multiplicative_Reduction, Simulated_Combined_Reduction) %>% pivot_longer(-Combination, names_to = "Method", values_to = "Reduction") %>% ggplot(aes(Combination, Reduction, fill = Method)) + geom_col(position = "dodge") + labs(title = "Combined intervention effects and multiplicative benchmark", x = NULL, y = "Infectious person-day reduction (%)") + theme_intervention()
save_intervention_plot(plot_combined_effect, "21_combined_effect_benchmark.png")


# 12. Numerical and Methodological Validation ----
## 12.1. Population Conservation ----
intervention_population_validation <- intervention_trajectories %>% group_by(Scenario) %>% summarise(Maximum_Human_Population_Error = max(abs(Human_Population - human_population)), Minimum_Compartment = min(c(S_h, I_h, S_m, E_m, I_m)), Minimum_Prevalence = min(Human_Prevalence), Maximum_Prevalence = max(Human_Prevalence), Minimum_Mosquito_Prevalence = min(Mosquito_Prevalence), Maximum_Mosquito_Prevalence = max(Mosquito_Prevalence), Minimum_Infection_Increment = min(diff(Cumulative_Infections)), Minimum_Person_Day_Increment = min(diff(Infectious_Person_Days)), .groups = "drop")

## 12.2. No-Intervention Reference Verification ----
reference_solution <- intervention_simulations$No_Intervention
reference_equilibrium_error <- max(abs(reference_solution$Human_Prevalence - baseline_equilibrium[["I_h"]] / human_population))
reference_R0_error <- abs(calculate_intervention_R0(baseline_parameters, default_intervention) - baseline_R0)

## 12.3. Script 09 Model Equivalence ----
equivalence_initial_state <- transmission_environment$create_initial_state(baseline_parameters)
original_solution <- transmission_environment$simulate_transmission(baseline_parameters, days = 365, initial_state = equivalence_initial_state)
intervention_equivalent_solution <- simulate_intervention(baseline_parameters, default_intervention, days = 365, initial_state = c(equivalence_initial_state, Infectious_Person_Days = 0))
model_equivalence_results <- map_dfr(c("S_h", "I_h", "S_m", "E_m", "I_m", "Cumulative_Infections"), function(variable) tibble(Variable = variable, Maximum_Absolute_Difference = max(abs(original_solution[[variable]] - intervention_equivalent_solution[[variable]])), Population_Scaled_Difference = max(abs(original_solution[[variable]] - intervention_equivalent_solution[[variable]])) / human_population))

## 12.4. Analytical Intervention Equilibrium Verification ----
equilibrium_test_intervention <- scenario_interventions$ITN_High
equilibrium_test_analytical <- calculate_intervention_equilibrium(baseline_parameters, equilibrium_test_intervention)
equilibrium_test_numerical <- simulate_intervention(baseline_parameters, equilibrium_test_intervention, days = 10000, output_step = 100)
intervention_equilibrium_validation <- tibble(Indicator = c("Human prevalence", "Mosquito-to-human ratio", "Control reproduction number"), Analytical = c(equilibrium_test_analytical[["Human_Prevalence"]], equilibrium_test_analytical[["Mosquito_Human_Ratio"]], equilibrium_test_analytical[["R0"]]), Numerical = c(last(equilibrium_test_numerical$Human_Prevalence), last(equilibrium_test_numerical$Mosquito_Human_Ratio), last(equilibrium_test_numerical$Control_R0))) %>% mutate(Absolute_Difference = abs(Analytical - Numerical))

## 12.5. Monthly Aggregation Validation ----
intervention_aggregation_validation <- intervention_monthly_results %>% group_by(Scenario) %>% summarise(Monthly_Infections = sum(New_Infections), Monthly_Person_Days = sum(Infectious_Person_Days), Total_Days = sum(Days), .groups = "drop") %>% left_join(intervention_scenario_summary %>% select(Scenario, Cumulative_Infections, Infectious_Person_Days), by = "Scenario") %>% mutate(Infection_Difference = abs(Monthly_Infections - Cumulative_Infections), Person_Day_Difference = abs(Monthly_Person_Days - Infectious_Person_Days))

## 12.6. Coverage Monotonicity ----
coverage_monotonicity_validation <- individual_coverage_results %>% arrange(Intervention, Coverage) %>% group_by(Intervention) %>% summarise(Maximum_R0_Increase = max(diff(R0)), Maximum_Equilibrium_Prevalence_Increase = max(diff(Equilibrium_Prevalence)), .groups = "drop")

## 12.7. Schedule Validation ----
schedule_test <- modify_intervention(updates = c(start_day = 30, scaleup_days = 60, half_life_days = 365))
schedule_validation <- tibble(Day = c(0, 30, 60, 90, 455), Expected = c(0, 0, 0.5, 1, 0.5)) %>% mutate(Actual = map_dbl(Day, ~ intervention_schedule(.x, schedule_test)), Difference = abs(Expected - Actual))

## 12.8. Mosquito Recruitment and Mortality Verification ----
reference_effective <- effective_intervention_parameters(0, baseline_parameters, default_intervention)
irs_effective <- effective_intervention_parameters(0, baseline_parameters, scenario_interventions$IRS_High)
lsm_effective <- effective_intervention_parameters(0, baseline_parameters, scenario_interventions$LSM_High)
recruitment_mortality_validation <- tibble(Scenario = c("No_Intervention", "IRS_High", "LSM_High"), Recruitment = c(reference_effective[["Recruitment"]], irs_effective[["Recruitment"]], lsm_effective[["Recruitment"]]), Mortality = c(reference_effective[["mu_m"]], irs_effective[["mu_m"]], lsm_effective[["mu_m"]])) %>% mutate(Equilibrium_Mosquito_Ratio = Recruitment / (Mortality * human_population))

## 12.9. Comprehensive Validation Checks ----
intervention_validation_checks <- bind_rows(
  make_check("Required Script 09 outputs available", all(file.exists(required_paths))),
  make_check("Baseline biological parameters valid", transmission_environment$validate_parameters(baseline_parameters)),
  make_check("All intervention parameters valid", all(map_lgl(scenario_interventions, validate_intervention))),
  make_check("All main scenarios completed", all(intervention_scenario_status$Successful)),
  make_check("All seasonal scenarios completed", all(seasonal_intervention_status$Successful)),
  make_check("Common initial prevalence across main scenarios", max(intervention_scenario_summary$Initial_Prevalence) - min(intervention_scenario_summary$Initial_Prevalence) < numerical_tolerance),
  make_check("Human population conserved", all(intervention_population_validation$Maximum_Human_Population_Error < 1e-4)),
  make_check("All main compartments non-negative", all(intervention_population_validation$Minimum_Compartment >= 0)),
  make_check("Human prevalence within bounds", all(intervention_population_validation$Minimum_Prevalence >= 0 & intervention_population_validation$Maximum_Prevalence <= 1 + numerical_tolerance)),
  make_check("Mosquito prevalence within bounds", all(intervention_population_validation$Minimum_Mosquito_Prevalence >= 0 & intervention_population_validation$Maximum_Mosquito_Prevalence <= 1 + numerical_tolerance)),
  make_check("Cumulative infections non-decreasing", all(intervention_population_validation$Minimum_Infection_Increment >= -numerical_tolerance)),
  make_check("Infectious person-days non-decreasing", all(intervention_population_validation$Minimum_Person_Day_Increment >= -numerical_tolerance)),
  make_check("Reference endemic prevalence remains constant", reference_equilibrium_error < numerical_tolerance),
  make_check("Reference reproduction number agrees with Script 09", reference_R0_error < numerical_tolerance),
  make_check("Zero-intervention equations agree with Script 09", max(model_equivalence_results$Population_Scaled_Difference) < 1e-5),
  make_check("Analytical intervention equilibrium verified", max(intervention_equilibrium_validation$Absolute_Difference) < 1e-4),
  make_check("Monthly infection aggregation consistent", all(intervention_aggregation_validation$Infection_Difference < 1e-4)),
  make_check("Monthly person-day aggregation consistent", all(intervention_aggregation_validation$Person_Day_Difference < 1e-4)),
  make_check("All simulation days accounted for", all(intervention_aggregation_validation$Total_Days == intervention_days)),
  make_check("Coverage increases do not increase control R0", all(coverage_monotonicity_validation$Maximum_R0_Increase < numerical_tolerance)),
  make_check("Intervention schedule verified", all(schedule_validation$Difference < numerical_tolerance)),
  make_check("IRS increases mortality without increasing recruitment", irs_effective[["mu_m"]] > reference_effective[["mu_m"]] && abs(irs_effective[["Recruitment"]] - reference_effective[["Recruitment"]]) < numerical_tolerance),
  make_check("LSM reduces recruitment", lsm_effective[["Recruitment"]] < reference_effective[["Recruitment"]]),
  make_check("All uncertainty parameter samples available", nrow(intervention_parameter_samples) == intervention_uncertainty_iterations),
  make_check("All uncertainty simulations completed", nrow(intervention_uncertainty_status) == intervention_uncertainty_iterations * length(uncertainty_scenarios) && all(intervention_uncertainty_status$Successful)),
  make_check("All uncertainty comparisons paired", nrow(intervention_uncertainty_comparison) == intervention_uncertainty_iterations * length(uncertainty_scenarios)),
  make_check("Uncertainty ranges correctly ordered", all(intervention_uncertainty_summary$Lower_2_5 <= intervention_uncertainty_summary$Median & intervention_uncertainty_summary$Median <= intervention_uncertainty_summary$Upper_97_5)),
  make_check("Threshold fractions within probability bounds", all(intervention_threshold_uncertainty$Fraction_Below_Threshold >= 0 & intervention_threshold_uncertainty$Fraction_Below_Threshold <= 1)),
  make_check("Combined high intervention reduces control R0", intervention_comparison$Final_Control_R0[intervention_comparison$Scenario == "Combined_High"] < baseline_R0),
  make_check("Reference infections averted equal zero", abs(intervention_comparison$Infections_Averted[intervention_comparison$Scenario == "No_Intervention"]) < numerical_tolerance)
)

## 12.10. Derived Indicator Validation ----
intervention_validation_checks <- bind_rows(
  intervention_validation_checks,
  make_check("Percentage reduction function correctly vectorised", isTRUE(all.equal(safe_percentage_reduction(100, c(100, 80, 50, 0)), c(0, 20, 50, 100))) && isTRUE(all.equal(safe_percentage_reduction(c(100, 200), c(50, 150)), c(50, 25))) && all(is.na(safe_percentage_reduction(0, c(0, 10))))),
  make_check("Infection reduction percentages consistent", all(abs(intervention_comparison$Infection_Reduction_Percent - 100 * intervention_comparison$Infections_Averted / reference_summary$Cumulative_Infections) < numerical_tolerance)),
  make_check("Person-day reduction percentages consistent", all(abs(intervention_comparison$Person_Day_Reduction_Percent - 100 * intervention_comparison$Infectious_Person_Days_Averted / reference_summary$Infectious_Person_Days) < numerical_tolerance)),
  make_check("Threshold fractions consistent with counts", all(abs(intervention_threshold_uncertainty$Fraction_Below_Threshold - intervention_threshold_uncertainty$Below_Threshold / intervention_threshold_uncertainty$Iterations) < numerical_tolerance)),
  make_check("Conditional threshold fractions within bounds", all(with(intervention_threshold_uncertainty, ifelse(Reference_Above_Threshold > 0, is.finite(Fraction_Crossing_Threshold) & Fraction_Crossing_Threshold >= 0 & Fraction_Crossing_Threshold <= 1 & abs(Fraction_Crossing_Threshold - Reference_Above_And_Control_Below / Reference_Above_Threshold) < numerical_tolerance, is.na(Fraction_Crossing_Threshold)))))
)


# 13. Methodological Documentation ----
## 13.1. Methodological Limitations ----
intervention_methodological_notes <- tibble(Topic = c("Calibration", "Intervention effectiveness", "Coverage", "Counterfactual comparison", "Initial conditions", "Treatment mechanism", "Mosquito mortality", "Larval source management", "Combined interventions", "Intervention deterioration", "Infection episodes", "Infectious person-days", "Reproduction number", "Seasonal threshold", "Uncertainty", "Survey context", "Costs", "Policy interpretation"), Note = c("The underlying transmission model is not calibrated to Kenyan clinical incidence or prevalence.", "All effectiveness assumptions are illustrative and are not estimated causal effects.", "Coverage is represented as a homogeneous effective population fraction.", "Comparisons use the same biological parameters and initial conditions within each experiment.", "Main constant-parameter scenarios begin at endemic equilibrium; uncertainty scenarios begin with common non-zero infection proportions within each parameter sample.", "Treatment uses a weighted effective recovery rate rather than explicit treatment compartments.", "Additional mosquito mortality reduces abundance because recruitment is not increased to compensate.", "LSM reduces adult mosquito recruitment without explicitly representing aquatic stages.", "Combined effects arise from the specified nonlinear equations, not estimated interaction effects.", "Protection decays exponentially under an illustrative half-life assumption.", "New infection episodes include reinfections and are not equivalent to reported clinical cases.", "Infectious person-days measure simulated duration of infection burden, not disability-adjusted life years.", "Control R0 uses equilibrium mosquito abundance under frozen intervention conditions.", "Instantaneous seasonal reproduction numbers do not establish a formal periodic invasion threshold.", "Central simulation ranges depend on analyst-defined biological and effectiveness distributions.", "Previously derived survey coverage estimates are descriptive and have not been independently benchmarked here.", "No cost-effectiveness analysis is performed because reliable intervention cost data are unavailable.", "Results support exploratory scenario comparison, not operational intervention recommendations."))

## 13.2. Model Readiness Summary ----
intervention_readiness_summary <- tibble(Component = c("Individual intervention simulations", "Combined intervention simulations", "Coverage-effectiveness analysis", "Implementation timing analysis", "Seasonal sensitivity", "Paired uncertainty analysis", "Numerical verification", "Empirical causal effectiveness", "Cost-effectiveness", "Policy-ready forecasts", "Shiny intervention simulator"), Status = c("Implemented", "Implemented", "Implemented", "Implemented", ifelse(all(seasonal_intervention_status$Successful), "Completed", "Review required"), ifelse(all(intervention_uncertainty_status$Successful), "Completed", "Review required"), ifelse(all(intervention_validation_checks$Passed), "Passed", "Review required"), "Not estimated", "Not performed", "Not established", "Exploratory use only"))


# 14. Export Reusable Model Functions ----
## 14.1. Reusable Function Source ----
intervention_function_source_path <- file.path(intervention_model_dir, "intervention_model_functions.R")
intervention_source_objects <- c("intervention_days", "numerical_tolerance", "solver_rtol", "solver_atol", "default_intervention", "validate_intervention", "modify_intervention", "intervention_schedule", "effective_intervention_parameters", "calculate_intervention_R0", "calculate_intervention_equilibrium", "create_intervention_state", "intervention_transmission_model", "simulate_intervention", "safe_simulate_intervention", "summarise_intervention", "aggregate_intervention_monthly", "safe_percentage_reduction")
writeLines(c("# Reusable exploratory malaria intervention functions", "# Load the Script 09 transmission functions before using this source.", "# A transmission_environment containing those functions must be available.", "suppressPackageStartupMessages(library(tidyverse))", "suppressPackageStartupMessages(library(lubridate))", "suppressPackageStartupMessages(library(deSolve))", ""), intervention_function_source_path)
dump(intervention_source_objects, file = intervention_function_source_path, append = TRUE, envir = environment())

## 14.2. Reusable Source Verification ----
intervention_test_environment <- new.env(parent = globalenv())
intervention_test_environment$transmission_environment <- transmission_environment
intervention_source_test <- tryCatch({
  sys.source(intervention_function_source_path, envir = intervention_test_environment)
  intervention_test_environment$simulate_intervention(baseline_parameters, scenario_interventions$Combined_High, days = 10)
}, error = function(e) e)
intervention_source_validation <- tibble(Source = basename(intervention_function_source_path), Successful = !inherits(intervention_source_test, "error"), Status = if (inherits(intervention_source_test, "error")) conditionMessage(intervention_source_test) else "Reusable intervention source executed successfully")
intervention_validation_checks <- bind_rows(intervention_validation_checks, make_check("Reusable intervention source executes successfully", intervention_source_validation$Successful))
intervention_readiness_summary$Status[intervention_readiness_summary$Component == "Numerical verification"] <- ifelse(all(intervention_validation_checks$Passed), "Passed", "Review required")

## 14.3. Intervention Model Bundle ----
intervention_model_bundle <- list(Script_Version = script_version, Model_Status = "Exploratory and uncalibrated", baseline_parameters = baseline_parameters, baseline_R0 = baseline_R0, baseline_initial_state = baseline_intervention_state, default_intervention = default_intervention, scenario_interventions = scenario_interventions, parameter_definitions = intervention_parameter_definitions, uncertainty_effectiveness_ranges = uncertainty_effectiveness_ranges, survey_coverage_context = survey_coverage_context, simulation_days = intervention_days, national_monthly_climatology = transmission_bundle$national_monthly_climatology, methodological_notes = intervention_methodological_notes, validation_checks = intervention_validation_checks)
saveRDS(intervention_model_bundle, file.path(intervention_model_dir, "intervention_model_bundle.rds"))
saveRDS(intervention_parameter_samples, file.path(intervention_model_dir, "intervention_parameter_samples.rds"))

## 14.4. Processed Intervention Datasets ----
intervention_datasets <- list(intervention_trajectories = intervention_trajectories, intervention_comparison = intervention_comparison, intervention_monthly_results = intervention_monthly_results, intervention_annual_results = intervention_annual_results, intervention_monthly_comparison = intervention_monthly_comparison, intervention_coverage_effectiveness = coverage_effectiveness_grid, intervention_treatment_grid = treatment_coverage_grid, intervention_coverage_curves = individual_coverage_results, intervention_coverage_thresholds = intervention_coverage_thresholds, intervention_combined_grid = combined_coverage_grid, intervention_combined_effects = combined_effect_results, intervention_implementation_trajectories = implementation_trajectories, intervention_seasonal_trajectories = seasonal_intervention_trajectories, intervention_seasonal_comparison = seasonal_intervention_comparison, intervention_uncertainty_results = intervention_uncertainty_comparison, intervention_uncertainty_summary = intervention_uncertainty_summary, intervention_threshold_uncertainty = intervention_threshold_uncertainty, intervention_validation_checks = intervention_validation_checks)
iwalk(intervention_datasets, function(data, name) saveRDS(data, file.path(intervention_data_dir, paste0(name, ".rds"))))


# 15. Export Analytical Tables ----
## 15.1. Input Inventory ----
intervention_input_inventory <- tibble(Input = c("Transmission model bundle", "Reusable transmission functions", "Biological parameter samples"), Path = required_paths, Available = file.exists(required_paths))

## 15.2. Analytical Table Collection ----
intervention_tables <- list(intervention_input_inventory = intervention_input_inventory, intervention_parameter_definitions = intervention_parameter_definitions, intervention_assumptions = intervention_assumptions, survey_coverage_context = survey_coverage_context, scenario_parameter_table = scenario_parameter_table, intervention_scenario_status = intervention_scenario_status, intervention_scenario_summary = intervention_scenario_summary, intervention_comparison = intervention_comparison, intervention_monthly_results = intervention_monthly_results, intervention_annual_results = intervention_annual_results, intervention_monthly_comparison = intervention_monthly_comparison, coverage_effectiveness_grid = coverage_effectiveness_grid, treatment_coverage_grid = treatment_coverage_grid, individual_coverage_results = individual_coverage_results, intervention_coverage_thresholds = intervention_coverage_thresholds, combined_coverage_grid = combined_coverage_grid, combined_effect_results = combined_effect_results, implementation_comparison = implementation_comparison, seasonal_intervention_status = seasonal_intervention_status, seasonal_intervention_summary = seasonal_intervention_summary, seasonal_intervention_comparison = seasonal_intervention_comparison, intervention_parameter_samples = intervention_parameter_samples, uncertainty_effectiveness_ranges = uncertainty_effectiveness_ranges, intervention_uncertainty_status = intervention_uncertainty_status, intervention_uncertainty_comparison = intervention_uncertainty_comparison, intervention_uncertainty_summary = intervention_uncertainty_summary, intervention_threshold_uncertainty = intervention_threshold_uncertainty, intervention_population_validation = intervention_population_validation, model_equivalence_results = model_equivalence_results, intervention_equilibrium_validation = intervention_equilibrium_validation, intervention_aggregation_validation = intervention_aggregation_validation, coverage_monotonicity_validation = coverage_monotonicity_validation, schedule_validation = schedule_validation, recruitment_mortality_validation = recruitment_mortality_validation, intervention_source_validation = intervention_source_validation, intervention_validation_checks = intervention_validation_checks, intervention_methodological_notes = intervention_methodological_notes, intervention_readiness_summary = intervention_readiness_summary)

## 15.3. CSV Structure Validation ----
intervention_csv_validation <- imap_dfr(intervention_tables, function(data, name) {
  result <- tryCatch(prepare_csv_table(data), error = function(e) e)
  tibble(Table = name, Valid = !inherits(result, "error"), Rows = nrow(data), Columns = ncol(data), Status = if (inherits(result, "error")) conditionMessage(result) else "Valid CSV structure")
})
intervention_tables$intervention_csv_validation <- intervention_csv_validation
if (any(!intervention_csv_validation$Valid)) stop("Invalid intervention table structures detected.")

## 15.4. Export CSV Tables ----
iwalk(intervention_tables, function(data, name) write_csv(prepare_csv_table(data), file.path(intervention_table_dir, paste0(name, ".csv"))))


# 16. Output Inventories and Execution Summary ----
## 16.1. File Inventory Function ----
create_file_inventory <- function(directory, pattern) {
  files <- list.files(directory, pattern = pattern, full.names = TRUE)
  tibble(File = basename(files), Path = files, Size_Bytes = file.info(files)$size, Size_MiB = round(file.info(files)$size / 1024^2, 4))
}

## 16.2. Output Inventories ----
intervention_data_inventory <- create_file_inventory(intervention_data_dir, "\\.rds$")
intervention_model_inventory <- create_file_inventory(intervention_model_dir, "\\.(rds|R)$")
intervention_table_inventory <- create_file_inventory(intervention_table_dir, "\\.csv$") %>% filter(!File %in% c("intervention_data_inventory.csv", "intervention_model_inventory.csv", "intervention_table_inventory.csv", "intervention_figure_inventory.csv", "intervention_execution_summary.csv"))
intervention_figure_inventory <- create_file_inventory(intervention_figure_dir, "\\.png$")
write_csv(intervention_data_inventory, file.path(intervention_table_dir, "intervention_data_inventory.csv"))
write_csv(intervention_model_inventory, file.path(intervention_table_dir, "intervention_model_inventory.csv"))
write_csv(intervention_table_inventory, file.path(intervention_table_dir, "intervention_table_inventory.csv"))
write_csv(intervention_figure_inventory, file.path(intervention_table_dir, "intervention_figure_inventory.csv"))

## 16.3. Execution Summary ----
intervention_execution_summary <- tibble(Script_Version = script_version, Simulation_Days = intervention_days, Baseline_R0 = baseline_R0, Main_Scenarios_Attempted = length(scenario_interventions), Main_Scenarios_Completed = sum(intervention_scenario_status$Successful), Seasonal_Scenarios_Attempted = length(seasonal_scenario_names), Seasonal_Scenarios_Completed = sum(seasonal_intervention_status$Successful), Coverage_Effectiveness_Combinations = nrow(coverage_effectiveness_grid), Treatment_Grid_Combinations = nrow(treatment_coverage_grid), Combined_Coverage_Combinations = nrow(combined_coverage_grid), Uncertainty_Parameter_Samples = intervention_uncertainty_iterations, Uncertainty_Simulations_Attempted = nrow(intervention_uncertainty_status), Uncertainty_Simulations_Completed = sum(intervention_uncertainty_status$Successful), Analytical_Tables = length(intervention_tables), Figures = nrow(intervention_figure_inventory), Model_Files = nrow(intervention_model_inventory), Modelling_Datasets = nrow(intervention_data_inventory), Validation_Checks = nrow(intervention_validation_checks), Failed_Validation_Checks = sum(!intervention_validation_checks$Passed), Invalid_CSV_Columns = sum(!intervention_csv_validation$Valid), Calibration_Performed = FALSE, Runtime_Seconds = as.numeric(difftime(Sys.time(), script_start_time, units = "secs")))
write_csv(intervention_execution_summary, file.path(intervention_table_dir, "intervention_execution_summary.csv"))
capture.output(sessionInfo(), file = file.path(intervention_table_dir, "session_info.txt"))

## 16.4. Final Output File Lists ----
intervention_table_files <- list.files(intervention_table_dir, pattern = "\\.(csv|txt)$", full.names = TRUE)
intervention_figure_files <- list.files(intervention_figure_dir, pattern = "\\.png$", full.names = TRUE)
intervention_model_files <- list.files(intervention_model_dir, pattern = "\\.(rds|R)$", full.names = TRUE)
intervention_data_files <- list.files(intervention_data_dir, pattern = "\\.rds$", full.names = TRUE)

## 16.5. Final Console Summary ----
cat("\n============================================================\n")
cat("SCRIPT 10: MALARIA INTERVENTION SIMULATION\n")
cat("Version:", script_version, "\n")
cat("============================================================\n")
cat("Baseline R0:", round(baseline_R0, 4), "\n")
cat("Main scenarios completed:", sum(intervention_scenario_status$Successful), "/", length(scenario_interventions), "\n")
cat("Seasonal scenarios completed:", sum(seasonal_intervention_status$Successful), "/", length(seasonal_scenario_names), "\n")
cat("Uncertainty parameter samples:", intervention_uncertainty_iterations, "\n")
cat("Uncertainty simulations completed:", sum(intervention_uncertainty_status$Successful), "/", nrow(intervention_uncertainty_status), "\n")
cat("Validation checks passed:", sum(intervention_validation_checks$Passed), "/", nrow(intervention_validation_checks), "\n")
cat("Analytical tables:", length(intervention_tables), "\n")
cat("Total table files:", length(intervention_table_files), "\n")
cat("Figures:", length(intervention_figure_files), "\n")
cat("Model files:", length(intervention_model_files), "\n")
cat("Modelling datasets:", length(intervention_data_files), "\n")
cat("Runtime:", round(intervention_execution_summary$Runtime_Seconds, 2), "seconds\n")
cat("Calibration performed: NO\n")
cat("Model status: Exploratory intervention simulation\n")
cat("============================================================\n")
print(intervention_comparison %>% select(Scenario, Final_Prevalence, Final_Control_R0, Infection_Reduction_Percent, Person_Day_Reduction_Percent), n = Inf, width = Inf)
if (any(!intervention_validation_checks$Passed)) warning("One or more intervention validation checks require review.")
