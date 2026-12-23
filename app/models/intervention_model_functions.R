# Reusable exploratory malaria intervention functions
# Load the Script 09 transmission functions before using this source.
# A transmission_environment containing those functions must be available.
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(lubridate))
suppressPackageStartupMessages(library(deSolve))

intervention_days <-
1095L
numerical_tolerance <-
9.9999999999999995e-07
solver_rtol <-
1e-08
solver_atol <-
1e-08
default_intervention <-
c(itn_coverage = 0, itn_biting_effectiveness = 0.5, itn_mortality_effectiveness = 0.29999999999999999, 
irs_coverage = 0, irs_mortality_effectiveness = 0.5, treatment_coverage = 0, 
treatment_duration = 14, lsm_coverage = 0, lsm_effectiveness = 0.5, 
start_day = 0, scaleup_days = 0, half_life_days = 0)
validate_intervention <-
function(intervention) {
  if (!all(names(default_intervention) %in% names(intervention))) return(FALSE)
  if (any(!is.finite(intervention[names(default_intervention)]))) return(FALSE)
  probability_parameters <- c("itn_coverage", "itn_biting_effectiveness", "itn_mortality_effectiveness", "irs_coverage", "irs_mortality_effectiveness", "treatment_coverage", "lsm_coverage", "lsm_effectiveness")
  if (any(intervention[probability_parameters] < 0 | intervention[probability_parameters] > 1)) return(FALSE)
  if (intervention[["treatment_duration"]] <= 0) return(FALSE)
  if (any(intervention[c("start_day", "scaleup_days", "half_life_days")] < 0)) return(FALSE)
  TRUE
}
modify_intervention <-
function(intervention = default_intervention, updates) {
  if (!all(names(updates) %in% names(intervention))) stop("Unknown intervention parameter.")
  intervention[names(updates)] <- updates
  if (!validate_intervention(intervention)) stop("Invalid intervention parameters.")
  intervention
}
intervention_schedule <-
function(time, intervention) {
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
effective_intervention_parameters <-
function(time, parameters, intervention, climate_function = NULL) {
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
calculate_intervention_R0 <-
function(parameters, intervention, time = 0, climate_function = NULL) {
  effective <- effective_intervention_parameters(time, parameters, intervention, climate_function)
  equilibrium_mosquito_ratio <- effective[["Recruitment"]] / (effective[["mu_m"]] * parameters[["N_h"]])
  transmission_environment$calculate_dynamic_reproduction(effective[["a"]], effective[["b"]], effective[["c"]], effective[["gamma"]], effective[["mu_m"]], effective[["sigma_m"]], equilibrium_mosquito_ratio)
}
calculate_intervention_equilibrium <-
function(parameters, intervention) {
  effective <- effective_intervention_parameters(0, parameters, intervention)
  adjusted <- parameters
  adjusted[c("a", "b", "c", "gamma", "mu_m", "sigma_m")] <- effective[c("a", "b", "c", "gamma", "mu_m", "sigma_m")]
  adjusted[["m"]] <- effective[["Recruitment"]] / (effective[["mu_m"]] * parameters[["N_h"]])
  if (adjusted[["a"]] == 0 || adjusted[["m"]] == 0) return(c(R0 = 0, Human_Prevalence = 0, Mosquito_Human_Ratio = adjusted[["m"]]))
  equilibrium <- transmission_environment$calculate_endemic_equilibrium(adjusted)
  c(R0 = transmission_environment$calculate_reproduction_number(adjusted), Human_Prevalence = equilibrium[["I_h"]] / adjusted[["N_h"]], Mosquito_Human_Ratio = adjusted[["m"]])
}
create_intervention_state <-
function(parameters, equilibrium = TRUE) {
  state <- if (equilibrium) transmission_environment$calculate_endemic_equilibrium(parameters) else transmission_environment$create_initial_state(parameters)
  c(state, Infectious_Person_Days = 0)
}
intervention_transmission_model <-
function(time, state, parameters, intervention, climate_function = NULL) {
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
simulate_intervention <-
function(parameters, intervention, days = intervention_days, initial_state = NULL, output_step = 1, climate_function = NULL) {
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
safe_simulate_intervention <-
function(parameters, intervention, days = intervention_days, initial_state = NULL, output_step = 1, climate_function = NULL) {
  tryCatch(simulate_intervention(parameters, intervention, days, initial_state, output_step, climate_function), error = function(e) e)
}
summarise_intervention <-
function(solution, scenario) {
  if (inherits(solution, "error")) return(tibble(Scenario = scenario, Successful = FALSE, Status = conditionMessage(solution)))
  final <- slice_tail(solution, n = 1)
  threshold_days <- solution$Day[solution$Control_R0 < 1]
  tibble(Scenario = scenario, Successful = TRUE, Status = "Completed", Simulation_Days = final$Day, Initial_Prevalence = first(solution$Human_Prevalence), Final_Prevalence = final$Human_Prevalence, Final_Mosquito_Prevalence = final$Mosquito_Prevalence, Final_Mosquito_Human_Ratio = final$Mosquito_Human_Ratio, Cumulative_Infections = final$Cumulative_Infections, Infectious_Person_Days = final$Infectious_Person_Days, Mean_Prevalence = final$Infectious_Person_Days / (final$Human_Population * final$Day), Final_Control_R0 = final$Control_R0, Final_Instantaneous_Re = final$Instantaneous_Re, First_Day_Control_R0_Below_One = if (length(threshold_days) > 0) min(threshold_days) else NA_real_, Maximum_Human_Population_Error = max(abs(solution$Human_Population - first(solution$Human_Population))))
}
aggregate_intervention_monthly <-
function(solution, start_date = as.Date("2026-01-01")) {
  if (any(abs(diff(solution$Day) - 1) > numerical_tolerance)) stop("Daily simulation output required.")
  solution %>% mutate(New_Infections = Cumulative_Infections - lag(Cumulative_Infections), New_Infectious_Person_Days = Infectious_Person_Days - lag(Infectious_Person_Days), Date = start_date + as.integer(Day) - 1L) %>% filter(Day > 0) %>% mutate(Month = floor_date(Date, "month")) %>% group_by(Month) %>% summarise(Days = n(), New_Infections = sum(New_Infections), Infectious_Person_Days = sum(New_Infectious_Person_Days), Mean_Prevalence = sum(New_Infectious_Person_Days) / (first(Human_Population) * n()), Incidence_per_1000 = 1000 * sum(New_Infections) / first(Human_Population), Standardised_30_Day_Incidence = 30000 * sum(New_Infections) / (first(Human_Population) * n()), Mean_Control_R0 = mean(Control_R0), .groups = "drop")
}
safe_percentage_reduction <-
function(reference, intervention) {
  result <- 100 * (reference - intervention) / reference
  valid <- is.finite(reference) & reference > 1e-8 & is.finite(intervention)
  result[!valid] <- NA_real_
  result
}
