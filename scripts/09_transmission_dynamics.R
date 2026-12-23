
# ==============================================================================
# KENYA MALARIA EPIDEMIOLOGY AND TRANSMISSION MODELLING
# Script 09: Malaria Transmission Dynamics
# Author: Craig Thompson Omondi Otieno
# Version: 1.0
# Description: Extended Ross-Macdonald SIS-SEI mechanistic transmission model
# ==============================================================================

# 1. Environment Setup ----
## 1.1. Required Packages ----
required_packages <- c("tidyverse", "here", "lubridate", "deSolve", "lhs", "scales", "patchwork")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages) > 0) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages(invisible(lapply(required_packages, library, character.only = TRUE)))

## 1.2. Global Settings ----
script_start_time <- Sys.time()
script_version <- "1.0"
set.seed(2026)
options(scipen = 999, dplyr.summarise.inform = FALSE)
simulation_days <- 1095L
equilibrium_days <- 10000L
uncertainty_iterations <- 500L
sensitivity_change <- 0.01
human_population <- 10000
reference_temperature <- 27
numerical_tolerance <- 1e-6
equilibrium_tolerance <- 1e-7
solver_rtol <- 1e-8
solver_atol <- 1e-8

## 1.3. Input and Output Directories ----
analytical_dir <- here("data", "processed", "analytical")
survey_dir <- here("data", "processed", "survey")
spatiotemporal_dir <- here("data", "processed", "spatiotemporal")
transmission_data_dir <- here("data", "processed", "transmission")
transmission_model_dir <- here("models", "transmission")
transmission_table_dir <- here("outputs", "tables", "transmission")
transmission_figure_dir <- here("outputs", "figures", "transmission")
output_directories <- c(transmission_data_dir, transmission_model_dir, transmission_table_dir, transmission_figure_dir)
invisible(lapply(output_directories, dir.create, recursive = TRUE, showWarnings = FALSE))
surveillance_path <- file.path(analytical_dir, "malaria_county_month.rds")
spatiotemporal_path <- file.path(spatiotemporal_dir, "selected_spatiotemporal_predictions.rds")
if (!file.exists(surveillance_path)) stop("Required surveillance dataset is missing: ", surveillance_path)

## 1.4. Plotting Theme ----
theme_transmission <- function() {
  theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 10, colour = "grey35"), plot.caption = element_text(size = 9, colour = "grey40"), panel.grid.minor = element_blank(), legend.position = "bottom", legend.title = element_blank(), strip.text = element_text(face = "bold"), axis.title = element_text(face = "bold"))
}
save_transmission_plot <- function(plot, filename, width = 10, height = 6) {
  ggsave(filename = file.path(transmission_figure_dir, filename), plot = plot, width = width, height = height, dpi = 300, bg = "white")
}

## 1.5. Utility Functions ----
safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}
safe_quantile <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(quantile(x, probs = probability, names = FALSE))
}
safe_cor <- function(x, y, method = "spearman") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3 || sd(x[valid]) == 0 || sd(y[valid]) == 0) return(NA_real_)
  cor(x[valid], y[valid], method = method)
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
make_check <- function(check, passed) {
  tibble(Check = check, Passed = isTRUE(passed), Status = ifelse(isTRUE(passed), "Passed", "Review required"))
}
cat("\nStarting Script 09: Malaria Transmission Dynamics\n")

# 2. Input Data and Empirical Context ----
## 2.1. Load Surveillance Data ----
surveillance_data <- readRDS(surveillance_path)
required_columns <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage")
missing_columns <- setdiff(required_columns, names(surveillance_data))
if (length(missing_columns) > 0) stop("Missing surveillance variables: ", paste(missing_columns, collapse = ", "))
surveillance_data <- surveillance_data %>% mutate(county_id = as.character(county_id), date = as.Date(date), year = as.integer(year), month = as.integer(month)) %>% arrange(county_id, date)
if (anyDuplicated(surveillance_data[c("county_id", "date")]) > 0) stop("Duplicate county-month observations detected.")
if (any(surveillance_data$incidence_per_1000 < 0, na.rm = TRUE)) stop("Negative incidence detected.")
if (any(surveillance_data$month < 1 | surveillance_data$month > 12, na.rm = TRUE)) stop("Invalid month values detected.")
selected_statistical_predictions <- if (file.exists(spatiotemporal_path)) readRDS(spatiotemporal_path) else NULL

## 2.2. Input Inventory ----
transmission_input_inventory <- tibble(Input = c("County-month surveillance data", "Selected spatiotemporal predictions"), Path = c(surveillance_path, spatiotemporal_path), Available = c(file.exists(surveillance_path), file.exists(spatiotemporal_path)), Required = c(TRUE, FALSE), Observations = c(nrow(surveillance_data), if (is.null(selected_statistical_predictions)) NA_integer_ else nrow(selected_statistical_predictions)), Role = c("Descriptive environmental and epidemiological context", "Statistical modelling context only; not used to estimate mechanistic parameters"))

## 2.3. County Epidemiological Context ----
county_epidemiological_context <- surveillance_data %>% group_by(county_id, county) %>% summarise(Observations = n(), Mean_Incidence = safe_mean(incidence_per_1000), Mean_Temperature = safe_mean(temperature), Mean_Precipitation = safe_mean(precipitation), Mean_NDVI = safe_mean(ndvi), Mean_ITN_Coverage = safe_mean(itn_coverage), .groups = "drop") %>% arrange(desc(Mean_Incidence))
national_monthly_context <- surveillance_data %>% group_by(date, year, month) %>% summarise(Counties = n_distinct(county_id), Mean_County_Incidence = safe_mean(incidence_per_1000), Mean_Temperature = safe_mean(temperature), Mean_Precipitation = safe_mean(precipitation), Mean_NDVI = safe_mean(ndvi), Mean_ITN_Coverage = safe_mean(itn_coverage), .groups = "drop") %>% arrange(date)
county_monthly_climatology <- surveillance_data %>% filter(year <= 2023) %>% group_by(county_id, county, month) %>% summarise(Mean_Temperature = safe_mean(temperature), Mean_Precipitation = safe_mean(precipitation), Mean_NDVI = safe_mean(ndvi), Mean_Incidence = safe_mean(incidence_per_1000), Observations = n(), .groups = "drop")
national_monthly_climatology <- county_monthly_climatology %>% group_by(month) %>% summarise(Mean_Temperature = safe_mean(Mean_Temperature), Mean_Precipitation = safe_mean(Mean_Precipitation), Mean_NDVI = safe_mean(Mean_NDVI), Mean_County_Incidence = safe_mean(Mean_Incidence), .groups = "drop") %>% arrange(month)

## 2.4. Empirical Context Summary ----
empirical_context_summary <- tibble(Indicator = c("County-month observations", "Counties", "First observation", "Last observation", "Mean county incidence per 1000", "Mean temperature", "Mean precipitation", "Mean ITN coverage"), Value = c(as.character(nrow(surveillance_data)), as.character(n_distinct(surveillance_data$county_id)), as.character(min(surveillance_data$date)), as.character(max(surveillance_data$date)), as.character(round(safe_mean(surveillance_data$incidence_per_1000), 4)), as.character(round(safe_mean(surveillance_data$temperature), 4)), as.character(round(safe_mean(surveillance_data$precipitation), 4)), as.character(round(safe_mean(surveillance_data$itn_coverage), 4))))

# 3. Transmission Model Parameterisation ----
## 3.1. Baseline Biological Parameters ----
baseline_parameters <- c(N_h = human_population, a = 0.25, b = 0.30, c = 0.20, gamma = 1 / 60, mu_m = 1 / 14, sigma_m = 1 / 12, m = 2, seasonal_amplitude = 0.30, seasonal_peak_day = 120, temperature_mean = reference_temperature, temperature_amplitude = 2, temperature_peak_day = 60, temperature_enabled = 0, seasonal_enabled = 0, climate_enabled = 0, precipitation_strength = 0.30)
parameter_definitions <- tibble(Parameter = c("N_h", "a", "b", "c", "gamma", "mu_m", "sigma_m", "m", "seasonal_amplitude", "seasonal_peak_day", "temperature_mean", "temperature_amplitude", "temperature_peak_day", "temperature_enabled", "seasonal_enabled", "climate_enabled", "precipitation_strength"), Description = c("Reference human population", "Mosquito biting rate", "Mosquito-to-human transmission probability", "Human-to-mosquito transmission probability", "Human recovery rate", "Adult mosquito mortality rate", "Extrinsic incubation progression rate", "Target mosquito-to-human ratio", "Seasonal mosquito recruitment amplitude", "Peak mosquito recruitment day", "Mean environmental temperature", "Annual temperature amplitude", "Peak temperature day", "Temperature dependence switch", "Sinusoidal seasonality switch", "Empirical climatology switch", "Illustrative precipitation recruitment response"), Unit = c("Individuals", "Per day", "Probability", "Probability", "Per day", "Per day", "Per day", "Ratio", "Proportion", "Day", "Degrees Celsius", "Degrees Celsius", "Day", "Binary", "Binary", "Binary", "Dimensionless"), Baseline = as.numeric(baseline_parameters), Evidence_Status = c("Normalised simulation population", rep("Illustrative biological assumption; not locally estimated", 7), rep("Exploratory scenario assumption", 9)))

## 3.2. Parameter Uncertainty Ranges ----
parameter_ranges <- tibble(Parameter = c("a", "b", "c", "gamma", "mu_m", "sigma_m", "m"), Minimum = c(0.10, 0.10, 0.05, 1 / 180, 1 / 21, 1 / 25, 0.25), Baseline = as.numeric(baseline_parameters[c("a", "b", "c", "gamma", "mu_m", "sigma_m", "m")]), Maximum = c(0.50, 0.60, 0.50, 1 / 20, 1 / 7, 1 / 8, 5), Distribution = "Uniform", Evidence_Status = "Illustrative uncertainty range; not an estimated confidence interval")
parameter_duration_summary <- tibble(Parameter = c("Human infectious duration", "Mosquito life expectancy", "Extrinsic incubation duration"), Baseline_Days = c(1 / baseline_parameters[["gamma"]], 1 / baseline_parameters[["mu_m"]], 1 / baseline_parameters[["sigma_m"]]), Minimum_Days = c(20, 7, 8), Maximum_Days = c(180, 21, 25))

## 3.3. Parameter Validation ----
validate_parameters <- function(parameters) {
  required <- names(baseline_parameters)
  if (!all(required %in% names(parameters))) return(FALSE)
  if (any(!is.finite(parameters[required]))) return(FALSE)
  if (parameters[["N_h"]] <= 0 || parameters[["a"]] <= 0 || parameters[["gamma"]] <= 0 || parameters[["mu_m"]] <= 0 || parameters[["sigma_m"]] <= 0 || parameters[["m"]] <= 0) return(FALSE)
  if (any(parameters[c("b", "c")] < 0 | parameters[c("b", "c")] > 1)) return(FALSE)
  if (parameters[["seasonal_amplitude"]] < 0 || parameters[["seasonal_amplitude"]] >= 1) return(FALSE)
  if (parameters[["temperature_amplitude"]] < 0 || parameters[["precipitation_strength"]] < 0) return(FALSE)
  if (!all(parameters[c("temperature_enabled", "seasonal_enabled", "climate_enabled")] %in% c(0, 1))) return(FALSE)
  TRUE
}
if (!validate_parameters(baseline_parameters)) stop("Baseline parameter validation failed.")

## 3.4. Parameter Provenance ----
parameter_provenance <- tibble(Source = c("Ross, 1911", "Macdonald, 1957", "Smith et al., 2012", "Mordecai et al., 2013", "Current surveillance dataset", "Analyst-defined scenario assumptions"), Reference = c("The Prevention of Malaria", "The Epidemiology and Control of Malaria", "Ross, Macdonald, and a Theory for the Dynamics and Control of Mosquito-Transmitted Pathogens", "Optimal temperature for malaria transmission is dramatically lower than previously predicted", "Kenya county-month malaria surveillance dataset", "Baseline values, uncertainty bounds and simplified thermal functions"), DOI = c(NA_character_, NA_character_, "10.1371/journal.ppat.1002588", "10.1111/ele.12015", NA_character_, NA_character_), Application = c("Historical theoretical framework", "Vector-borne transmission framework", "Transmission model structure and interpretation", "Motivation for nonlinear temperature dependence", "Descriptive climate and incidence context", "Exploratory numerical simulations"), Limitation = c("Not a source of locally estimated parameters", "Not a source of locally estimated parameters", "Specific numerical assumptions not extracted from this paper", "Thermal functions in this script are illustrative and not fitted from this paper", "Surveillance provenance and denominators require verification", "Requires literature review and local calibration before policy application"))

# 4. Environmental and Seasonal Functions ----
## 4.1. Periodic Climatology Interpolation ----
make_climate_function <- function(climatology) {
  climatology <- climatology %>% arrange(month)
  if (nrow(climatology) != 12 || !identical(as.integer(climatology$month), 1:12)) stop("Climatology must contain all 12 calendar months.")
  if (any(!is.finite(climatology$Mean_Temperature)) || any(!is.finite(climatology$Mean_Precipitation))) stop("Climatology contains non-finite values.")
  month_midpoints <- c(15.5, 45, 74.5, 105, 135.5, 166, 196.5, 227.5, 258, 288.5, 319, 349.5)
  interpolation_days <- c(tail(month_midpoints, 1) - 365, month_midpoints, head(month_midpoints, 1) + 365)
  temperature_values <- c(tail(climatology$Mean_Temperature, 1), climatology$Mean_Temperature, head(climatology$Mean_Temperature, 1))
  precipitation_values <- c(tail(climatology$Mean_Precipitation, 1), climatology$Mean_Precipitation, head(climatology$Mean_Precipitation, 1))
  temperature_function <- approxfun(interpolation_days, temperature_values, rule = 2)
  precipitation_function <- approxfun(interpolation_days, precipitation_values, rule = 2)
  mean_precipitation <- mean(climatology$Mean_Precipitation)
  precipitation_sd <- sd(climatology$Mean_Precipitation)
  if (!is.finite(precipitation_sd) || precipitation_sd <= 0) precipitation_sd <- 1
  function(time) {
    day <- time %% 365
    temperature <- temperature_function(day)
    precipitation <- precipitation_function(day)
    c(Temperature = temperature, Precipitation = precipitation, Precipitation_Z = (precipitation - mean_precipitation) / precipitation_sd)
  }
}
national_climate_function <- make_climate_function(national_monthly_climatology)

## 4.2. Illustrative Temperature Response Functions ----
thermal_response <- function(temperature, parameters) {
  reference <- reference_temperature
  biting_multiplier <- exp(-((temperature - 28) / 8)^2) / exp(-((reference - 28) / 8)^2)
  mortality_multiplier <- exp(((temperature - 25) / 10)^2 - ((reference - 25) / 10)^2)
  incubation_multiplier <- pmax(0.10, (temperature - 16) / (reference - 16))
  transmission_multiplier <- exp(-((temperature - 25) / 7)^2) / exp(-((reference - 25) / 7)^2)
  c(a = parameters[["a"]] * biting_multiplier, b = pmin(1, parameters[["b"]] * transmission_multiplier), c = pmin(1, parameters[["c"]] * transmission_multiplier), mu_m = parameters[["mu_m"]] * mortality_multiplier, sigma_m = parameters[["sigma_m"]] * incubation_multiplier)
}

## 4.3. Time-Varying Environmental Parameters ----
environmental_parameters <- function(time, parameters, climate_function = NULL) {
  temperature <- parameters[["temperature_mean"]]
  precipitation <- NA_real_
  recruitment_multiplier <- 1
  if (parameters[["seasonal_enabled"]] == 1) recruitment_multiplier <- 1 + parameters[["seasonal_amplitude"]] * cos(2 * pi * (time - parameters[["seasonal_peak_day"]]) / 365)
  if (parameters[["temperature_enabled"]] == 1) temperature <- parameters[["temperature_mean"]] + parameters[["temperature_amplitude"]] * cos(2 * pi * (time - parameters[["temperature_peak_day"]]) / 365)
  if (parameters[["climate_enabled"]] == 1) {
    if (is.null(climate_function)) stop("Empirical climate function is required.")
    climate <- climate_function(time)
    temperature <- climate[["Temperature"]]
    precipitation <- climate[["Precipitation"]]
    recruitment_multiplier <- recruitment_multiplier * exp(parameters[["precipitation_strength"]] * pmax(-3, pmin(3, climate[["Precipitation_Z"]])))
  }
  biological <- parameters[c("a", "b", "c", "mu_m", "sigma_m")]
  if (parameters[["temperature_enabled"]] == 1 || parameters[["climate_enabled"]] == 1) biological <- thermal_response(temperature, parameters)
  recruitment <- parameters[["mu_m"]] * parameters[["m"]] * parameters[["N_h"]] * recruitment_multiplier
  c(biological, Temperature = temperature, Precipitation = precipitation, Recruitment_Multiplier = recruitment_multiplier, Recruitment = recruitment)
}

## 4.4. Temperature Response Evaluation ----
temperature_response_table <- map_dfr(seq(16, 36, by = 0.25), function(temperature) {
  response <- thermal_response(temperature, baseline_parameters)
  tibble(Temperature = temperature, Biting_Rate = response[["a"]], Mosquito_to_Human_Probability = response[["b"]], Human_to_Mosquito_Probability = response[["c"]], Mosquito_Mortality = response[["mu_m"]], Mosquito_Incubation_Rate = response[["sigma_m"]], Mosquito_Life_Expectancy = 1 / response[["mu_m"]], Incubation_Duration = 1 / response[["sigma_m"]])
})

# 5. Ross-Macdonald Transmission Model ----
## 5.1. Reproduction Number Functions ----
calculate_reproduction_number <- function(parameters) {
  if (!validate_parameters(parameters)) return(NA_real_)
  sqrt(parameters[["m"]] * parameters[["a"]]^2 * parameters[["b"]] * parameters[["c"]] * parameters[["sigma_m"]] / (parameters[["gamma"]] * parameters[["mu_m"]] * (parameters[["sigma_m"]] + parameters[["mu_m"]])))
}
calculate_dynamic_reproduction <- function(a, b, c, gamma, mu_m, sigma_m, mosquito_ratio, susceptible_human = 1, susceptible_mosquito = 1) {
  sqrt(pmax(0, mosquito_ratio * a^2 * b * c * sigma_m * susceptible_human * susceptible_mosquito / (gamma * mu_m * (sigma_m + mu_m))))
}
calculate_critical_mosquito_ratio <- function(parameters) {
  denominator <- parameters[["a"]]^2 * parameters[["b"]] * parameters[["c"]] * parameters[["sigma_m"]]
  if (denominator <= 0) return(Inf)
  parameters[["gamma"]] * parameters[["mu_m"]] * (parameters[["sigma_m"]] + parameters[["mu_m"]]) / denominator
}

## 5.2. Initial Population Conditions ----
create_initial_state <- function(parameters, human_prevalence = 0.05, mosquito_exposed = 0.01, mosquito_infectious = 0.01) {
  if (!validate_parameters(parameters)) stop("Invalid model parameters.")
  if (any(!is.finite(c(human_prevalence, mosquito_exposed, mosquito_infectious)))) stop("Non-finite initial conditions.")
  if (human_prevalence < 0 || human_prevalence > 1 || mosquito_exposed < 0 || mosquito_infectious < 0 || mosquito_exposed + mosquito_infectious > 1) stop("Invalid initial prevalence.")
  N_h <- parameters[["N_h"]]
  N_m <- parameters[["m"]] * N_h
  c(S_h = N_h * (1 - human_prevalence), I_h = N_h * human_prevalence, S_m = N_m * (1 - mosquito_exposed - mosquito_infectious), E_m = N_m * mosquito_exposed, I_m = N_m * mosquito_infectious, Cumulative_Infections = 0)
}
baseline_initial_state <- create_initial_state(baseline_parameters)

## 5.3. Differential Equation System ----
ross_macdonald_model <- function(time, state, parameters, climate_function = NULL) {
  environment <- environmental_parameters(time, parameters, climate_function)
  S_h <- state[["S_h"]]
  I_h <- state[["I_h"]]
  S_m <- state[["S_m"]]
  E_m <- state[["E_m"]]
  I_m <- state[["I_m"]]
  N_h <- parameters[["N_h"]]
  gamma <- parameters[["gamma"]]
  a <- environment[["a"]]
  b <- environment[["b"]]
  c <- environment[["c"]]
  mu_m <- environment[["mu_m"]]
  sigma_m <- environment[["sigma_m"]]
  recruitment <- environment[["Recruitment"]]
  lambda_h <- a * b * I_m / N_h
  lambda_m <- a * c * I_h / N_h
  new_human_infections <- lambda_h * S_h
  new_mosquito_infections <- lambda_m * S_m
  dS_h <- -new_human_infections + gamma * I_h
  dI_h <- new_human_infections - gamma * I_h
  dS_m <- recruitment - new_mosquito_infections - mu_m * S_m
  dE_m <- new_mosquito_infections - (sigma_m + mu_m) * E_m
  dI_m <- sigma_m * E_m - mu_m * I_m
  derivatives <- c(dS_h, dI_h, dS_m, dE_m, dI_m, new_human_infections)
  list(derivatives)
}

## 5.4. Numerical Simulation Function ----
simulate_transmission <- function(parameters, days = simulation_days, initial_state = NULL, climate_function = NULL, output_step = 1) {
  if (!validate_parameters(parameters)) stop("Invalid transmission parameters.")
  if (is.null(initial_state)) initial_state <- create_initial_state(parameters)
  if (!all(names(create_initial_state(parameters)) %in% names(initial_state))) stop("Initial state is missing required compartments.")
  if (any(!is.finite(initial_state)) || any(initial_state < 0)) stop("Invalid initial state.")
  if (abs(sum(initial_state[c("S_h", "I_h")]) - parameters[["N_h"]]) > numerical_tolerance) stop("Initial human population does not match N_h.")
  times <- sort(unique(c(seq(0, days, by = output_step), days)))
  solution <- deSolve::ode(y = initial_state, times = times, func = ross_macdonald_model, parms = parameters, method = "lsoda", rtol = solver_rtol, atol = solver_atol, climate_function = climate_function)
  solution <- as_tibble(as.data.frame(solution)) %>% rename(Day = time)
  if (nrow(solution) != length(times) || abs(max(solution$Day) - days) > numerical_tolerance) stop("Numerical solver did not complete the requested simulation.")
  if (any(!is.finite(as.matrix(solution)))) stop("Non-finite numerical solution.")
  if (any(as.matrix(solution[, c("S_h", "I_h", "S_m", "E_m", "I_m")]) < -numerical_tolerance)) stop("Materially negative compartment values detected.")
  solution <- solution %>% mutate(across(c(S_h, I_h, S_m, E_m, I_m), ~ pmax(0, .x)))
  environment <- map_dfr(solution$Day, function(day) as_tibble_row(as.list(environmental_parameters(day, parameters, climate_function))))
  solution <- bind_cols(solution, environment) %>% mutate(Human_Population = S_h + I_h, Mosquito_Population = S_m + E_m + I_m, Human_Prevalence = I_h / Human_Population, Mosquito_Prevalence = if_else(Mosquito_Population > 0, I_m / Mosquito_Population, 0), Human_Susceptible_Fraction = S_h / Human_Population, Mosquito_Susceptible_Fraction = if_else(Mosquito_Population > 0, S_m / Mosquito_Population, 0), Mosquito_Human_Ratio = Mosquito_Population / Human_Population, Human_Force_of_Infection = a * b * I_m / Human_Population, Mosquito_Force_of_Infection = a * c * I_h / Human_Population, Daily_New_Infections = Human_Force_of_Infection * S_h, Daily_Incidence_per_1000 = 1000 * Daily_New_Infections / Human_Population, Cumulative_Incidence_per_1000 = 1000 * Cumulative_Infections / Human_Population, Instantaneous_R0 = calculate_dynamic_reproduction(a, b, c, parameters[["gamma"]], mu_m, sigma_m, Mosquito_Human_Ratio), Instantaneous_Re = calculate_dynamic_reproduction(a, b, c, parameters[["gamma"]], mu_m, sigma_m, Mosquito_Human_Ratio, Human_Susceptible_Fraction, Mosquito_Susceptible_Fraction))
  solution
}

## 5.5. Safe Simulation Wrapper ----
safe_simulate_transmission <- function(parameters, days = simulation_days, initial_state = NULL, climate_function = NULL, output_step = 1) {
  tryCatch(simulate_transmission(parameters, days, initial_state, climate_function, output_step), error = function(e) e)
}

## 5.6. Simulation Summary Function ----
summarise_simulation <- function(solution, scenario, parameters) {
  if (inherits(solution, "error")) return(tibble(Scenario = scenario, Successful = FALSE, Status = conditionMessage(solution)))
  final <- slice_tail(solution, n = 1)
  tibble(Scenario = scenario, Successful = TRUE, Status = "Completed", Simulation_Days = max(solution$Day), Initial_Human_Prevalence = first(solution$Human_Prevalence), Final_Human_Prevalence = final$Human_Prevalence, Peak_Human_Prevalence = max(solution$Human_Prevalence), Peak_Prevalence_Day = solution$Day[which.max(solution$Human_Prevalence)], Final_Mosquito_Prevalence = final$Mosquito_Prevalence, Mean_Human_Prevalence = mean(solution$Human_Prevalence), Cumulative_Infections = final$Cumulative_Infections, Cumulative_Incidence_per_1000 = final$Cumulative_Incidence_per_1000, Reference_R0 = calculate_reproduction_number(parameters), Mean_Instantaneous_R0 = mean(solution$Instantaneous_R0), Final_Instantaneous_Re = final$Instantaneous_Re, Maximum_Human_Population_Error = max(abs(solution$Human_Population - parameters[["N_h"]])))
}

# 6. Baseline Transmission Simulation ----
## 6.1. Baseline Model Execution ----
cat("\nRunning baseline transmission simulation...\n")
baseline_simulation <- simulate_transmission(baseline_parameters, initial_state = baseline_initial_state)
baseline_simulation_summary <- summarise_simulation(baseline_simulation, "Baseline", baseline_parameters)

## 6.2. Baseline Reproduction Number ----
baseline_R0 <- calculate_reproduction_number(baseline_parameters)
critical_mosquito_ratio <- calculate_critical_mosquito_ratio(baseline_parameters)
baseline_reproduction_summary <- tibble(Indicator = c("Next-generation matrix R0", "Complete transmission-cycle reproduction quantity", "Critical mosquito-to-human ratio", "Reference mosquito-to-human ratio", "Transmission threshold"), Value = c(baseline_R0, baseline_R0^2, critical_mosquito_ratio, baseline_parameters[["m"]], 1), Interpretation = c("Square-root convention", "Squared R0 convention", "Mosquito ratio at R0 equal to one", "Illustrative baseline mosquito abundance", "Threshold for invasion under constant conditions"))

## 6.3. Baseline Compartment Trajectories ----
baseline_compartment_data <- baseline_simulation %>% select(Day, S_h, I_h, S_m, E_m, I_m) %>% pivot_longer(-Day, names_to = "Compartment", values_to = "Population") %>% mutate(Population_Type = if_else(Compartment %in% c("S_h", "I_h"), "Humans", "Mosquitoes"))
baseline_compartment_proportions <- baseline_simulation %>% transmute(Day, S_h = S_h / Human_Population, I_h = I_h / Human_Population, S_m = S_m / Mosquito_Population, E_m = E_m / Mosquito_Population, I_m = I_m / Mosquito_Population) %>% pivot_longer(-Day, names_to = "Compartment", values_to = "Proportion") %>% mutate(Population_Type = if_else(Compartment %in% c("S_h", "I_h"), "Humans", "Mosquitoes"))

## 6.4. Monthly Simulation Aggregation ----
aggregate_simulation_monthly <- function(solution, start_date = as.Date("2026-01-01")) {
  if (nrow(solution) < 2) return(tibble())
  if (any(abs(diff(solution$Day) - 1) > numerical_tolerance)) stop("Monthly aggregation requires daily simulation output.")
  solution %>% mutate(Interval_Infections = Cumulative_Infections - lag(Cumulative_Infections), Date = start_date + as.integer(Day) - 1L) %>% filter(Day > 0) %>% mutate(Month = floor_date(Date, "month")) %>% group_by(Month) %>% summarise(Days = n(), Mean_Human_Prevalence = mean(Human_Prevalence), Mean_Mosquito_Prevalence = mean(Mosquito_Prevalence), New_Infections = sum(Interval_Infections), Incidence_per_1000 = 1000 * sum(Interval_Infections) / first(Human_Population), Mean_Instantaneous_R0 = mean(Instantaneous_R0), Mean_Instantaneous_Re = mean(Instantaneous_Re), .groups = "drop")
}
baseline_monthly_simulation <- aggregate_simulation_monthly(baseline_simulation)

# 7. Equilibrium and Threshold Analysis ----
## 7.1. Analytical Disease-Free Equilibrium ----
calculate_disease_free_equilibrium <- function(parameters) {
  if (any(parameters[c("temperature_enabled", "seasonal_enabled", "climate_enabled")] != 0)) stop("Constant parameters required for equilibrium analysis.")
  c(S_h = parameters[["N_h"]], I_h = 0, S_m = parameters[["m"]] * parameters[["N_h"]], E_m = 0, I_m = 0, Cumulative_Infections = 0)
}
disease_free_equilibrium <- calculate_disease_free_equilibrium(baseline_parameters)

## 7.2. Analytical Endemic Equilibrium ----
calculate_endemic_equilibrium <- function(parameters) {
  if (any(parameters[c("temperature_enabled", "seasonal_enabled", "climate_enabled")] != 0)) stop("Constant parameters required for equilibrium analysis.")
  R0 <- calculate_reproduction_number(parameters)
  if (R0 <= 1) return(calculate_disease_free_equilibrium(parameters))
  N_h <- parameters[["N_h"]]
  a <- parameters[["a"]]
  b <- parameters[["b"]]
  c <- parameters[["c"]]
  gamma <- parameters[["gamma"]]
  mu_m <- parameters[["mu_m"]]
  sigma_m <- parameters[["sigma_m"]]
  m <- parameters[["m"]]
  K <- R0^2
  human_prevalence <- mu_m * (K - 1) / (K * mu_m + a * c)
  lambda_m <- a * c * human_prevalence
  N_m <- m * N_h
  S_m <- mu_m * N_m / (lambda_m + mu_m)
  E_m <- lambda_m * S_m / (sigma_m + mu_m)
  I_m <- sigma_m * E_m / mu_m
  c(S_h = N_h * (1 - human_prevalence), I_h = N_h * human_prevalence, S_m = S_m, E_m = E_m, I_m = I_m, Cumulative_Infections = 0)
}
endemic_equilibrium <- calculate_endemic_equilibrium(baseline_parameters)

## 7.3. Numerical Equilibrium Verification ----
equilibrium_simulation <- simulate_transmission(baseline_parameters, days = equilibrium_days, output_step = 10)
equilibrium_compartments <- c("S_h", "I_h", "S_m", "E_m", "I_m")
numerical_equilibrium <- as.numeric(unlist(slice_tail(equilibrium_simulation, n = 1)[equilibrium_compartments], use.names = FALSE))
names(numerical_equilibrium) <- equilibrium_compartments
equilibrium_comparison <- tibble(Compartment = equilibrium_compartments, Disease_Free_Equilibrium = as.numeric(disease_free_equilibrium[equilibrium_compartments]), Analytical_Endemic_Equilibrium = as.numeric(endemic_equilibrium[equilibrium_compartments]), Numerical_Endemic_Equilibrium = as.numeric(numerical_equilibrium), Absolute_Difference = abs(Analytical_Endemic_Equilibrium - Numerical_Endemic_Equilibrium), Relative_Difference = Absolute_Difference / pmax(1, Analytical_Endemic_Equilibrium))
disease_free_derivatives <- ross_macdonald_model(0, disease_free_equilibrium, baseline_parameters)[[1]][1:5]
endemic_derivatives <- ross_macdonald_model(0, endemic_equilibrium, baseline_parameters)[[1]][1:5]
equilibrium_derivative_checks <- tibble(Compartment = equilibrium_compartments, Disease_Free_Derivative = disease_free_derivatives, Endemic_Derivative = endemic_derivatives)

## 7.4. Reduced-System Jacobian and Local Stability ----
reduced_transmission_model <- function(state, parameters) {
  I_h <- state[1]
  E_m <- state[2]
  I_m <- state[3]
  N_m <- state[4]
  N_h <- parameters[["N_h"]]
  S_h <- N_h - I_h
  S_m <- N_m - E_m - I_m
  a <- parameters[["a"]]
  b <- parameters[["b"]]
  c <- parameters[["c"]]
  gamma <- parameters[["gamma"]]
  mu_m <- parameters[["mu_m"]]
  sigma_m <- parameters[["sigma_m"]]
  lambda_h <- a * b * I_m / N_h
  lambda_m <- a * c * I_h / N_h
  c(lambda_h * S_h - gamma * I_h, lambda_m * S_m - (sigma_m + mu_m) * E_m, sigma_m * E_m - mu_m * I_m, mu_m * (parameters[["m"]] * N_h - N_m))
}
calculate_jacobian <- function(state, parameters) {
  dimension <- length(state)
  jacobian <- matrix(0, nrow = dimension, ncol = dimension)
  for (i in seq_len(dimension)) {
    step <- 1e-5 * max(1, abs(state[i]))
    upper <- lower <- state
    upper[i] <- upper[i] + step
    lower[i] <- lower[i] - step
    jacobian[, i] <- (reduced_transmission_model(upper, parameters) - reduced_transmission_model(lower, parameters)) / (2 * step)
  }
  jacobian
}
equilibrium_to_reduced <- function(state) c(state[["I_h"]], state[["E_m"]], state[["I_m"]], sum(state[c("S_m", "E_m", "I_m")]))
disease_free_jacobian <- calculate_jacobian(equilibrium_to_reduced(disease_free_equilibrium), baseline_parameters)
endemic_jacobian <- calculate_jacobian(equilibrium_to_reduced(endemic_equilibrium), baseline_parameters)
equilibrium_eigenvalues <- bind_rows(tibble(Equilibrium = "Disease-free", Real = Re(eigen(disease_free_jacobian)$values), Imaginary = Im(eigen(disease_free_jacobian)$values)), tibble(Equilibrium = "Endemic", Real = Re(eigen(endemic_jacobian)$values), Imaginary = Im(eigen(endemic_jacobian)$values)))
equilibrium_stability <- equilibrium_eigenvalues %>% group_by(Equilibrium) %>% summarise(Maximum_Real_Eigenvalue = max(Real), Stability = case_when(Maximum_Real_Eigenvalue < -equilibrium_tolerance ~ "Locally asymptotically stable", Maximum_Real_Eigenvalue > equilibrium_tolerance ~ "Unstable", TRUE ~ "Inconclusive near threshold"), .groups = "drop")

## 7.5. Transmission Threshold Scenarios ----
threshold_ratios <- critical_mosquito_ratio * c(0.25, 0.50, 0.80, 1, 1.20, 1.50, 2, 3)
threshold_analysis <- map_dfr(threshold_ratios, function(ratio) {
  parameters <- baseline_parameters
  parameters[["m"]] <- ratio
  equilibrium <- calculate_endemic_equilibrium(parameters)
  R0 <- calculate_reproduction_number(parameters)
  tibble(Mosquito_Human_Ratio = ratio, R0 = R0, Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]], Endemic_Mosquito_Prevalence = equilibrium[["I_m"]] / (parameters[["m"]] * parameters[["N_h"]]), Transmission_Regime = case_when(R0 < 1 - 1e-8 ~ "Below threshold", R0 > 1 + 1e-8 ~ "Above threshold", TRUE ~ "At threshold"))
})

# 8. Environmental and Transmission Scenarios ----
## 8.1. Scenario Parameter Construction ----
modify_parameters <- function(parameters, updates) {
  if (!all(names(updates) %in% names(parameters))) stop("Unknown parameter in scenario.")
  parameters[names(updates)] <- updates
  if (!validate_parameters(parameters)) stop("Invalid scenario parameters.")
  parameters
}
scenario_parameters <- list(Baseline = baseline_parameters, Low_Vector_Abundance = modify_parameters(baseline_parameters, c(m = 0.5)), High_Vector_Abundance = modify_parameters(baseline_parameters, c(m = 4)), Faster_Human_Recovery = modify_parameters(baseline_parameters, c(gamma = 1 / 30)), Slower_Human_Recovery = modify_parameters(baseline_parameters, c(gamma = 1 / 120)), Seasonal_Recruitment = modify_parameters(baseline_parameters, c(seasonal_enabled = 1)), Temperature_Dependent = modify_parameters(baseline_parameters, c(temperature_enabled = 1)), Seasonal_Temperature = modify_parameters(baseline_parameters, c(seasonal_enabled = 1, temperature_enabled = 1)), Empirical_Climatology = modify_parameters(baseline_parameters, c(climate_enabled = 1)), Below_Threshold = modify_parameters(baseline_parameters, c(m = critical_mosquito_ratio * 0.5)))
scenario_parameter_table <- imap_dfr(scenario_parameters, function(parameters, scenario) bind_cols(tibble(Scenario = scenario), as_tibble_row(as.list(parameters))))

## 8.2. Scenario Simulation ----
cat("\nRunning environmental and transmission scenarios...\n")
scenario_simulations <- imap(scenario_parameters, function(parameters, scenario) {
  cat("Scenario:", scenario, "\n")
  climate <- if (parameters[["climate_enabled"]] == 1) national_climate_function else NULL
  safe_simulate_transmission(parameters, climate_function = climate)
})
scenario_simulation_summary <- imap_dfr(scenario_simulations, function(solution, scenario) summarise_simulation(solution, scenario, scenario_parameters[[scenario]]))
scenario_simulation_status <- scenario_simulation_summary %>% select(Scenario, Successful, Status)
successful_scenarios <- names(scenario_simulations)[map_lgl(scenario_simulations, ~ !inherits(.x, "error"))]
scenario_trajectories <- map_dfr(successful_scenarios, function(scenario) scenario_simulations[[scenario]] %>% mutate(Scenario = scenario, .before = 1))
scenario_monthly_results <- map_dfr(successful_scenarios, function(scenario) aggregate_simulation_monthly(scenario_simulations[[scenario]]) %>% mutate(Scenario = scenario, .before = 1))


## 8.3. Scenario Comparison ----
scenario_comparison <- scenario_simulation_summary %>% filter(Successful) %>% mutate(Prevalence_Difference_pp = 100 * (Final_Human_Prevalence - baseline_simulation_summary$Final_Human_Prevalence), Cumulative_Infection_Difference = Cumulative_Infections - baseline_simulation_summary$Cumulative_Infections, Cumulative_Infection_Change_Percent = 100 * Cumulative_Infection_Difference / baseline_simulation_summary$Cumulative_Infections) %>% arrange(Final_Human_Prevalence)
scenario_annual_results <- scenario_monthly_results %>% mutate(Year = year(Month)) %>% group_by(Scenario, Year) %>% summarise(Mean_Human_Prevalence = weighted.mean(Mean_Human_Prevalence, Days), Mean_Instantaneous_R0 = weighted.mean(Mean_Instantaneous_R0, Days), New_Infections = sum(New_Infections), Incidence_per_1000 = sum(Incidence_per_1000), Days = sum(Days), .groups = "drop") %>% select(Scenario, Year, Days, Mean_Human_Prevalence, New_Infections, Incidence_per_1000, Mean_Instantaneous_R0)


# 9. Temperature and Vector Abundance Analysis ----
## 9.1. Temperature-Specific Reproduction Numbers ----
temperature_reproduction_results <- map_dfr(seq(16, 36, by = 0.25), function(temperature) {
  thermal <- thermal_response(temperature, baseline_parameters)
  parameters <- baseline_parameters
  parameters[names(thermal)] <- thermal
  parameters[["m"]] <- baseline_parameters[["mu_m"]] * baseline_parameters[["m"]] / parameters[["mu_m"]]
  R0 <- calculate_reproduction_number(parameters)
  equilibrium <- calculate_endemic_equilibrium(parameters)
  tibble(Temperature = temperature, Equilibrium_Mosquito_Human_Ratio = parameters[["m"]], R0 = R0, Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]])
})
temperature_reproduction_summary <- temperature_reproduction_results %>% summarise(Minimum_Temperature = min(Temperature), Maximum_Temperature = max(Temperature), Maximum_R0 = max(R0), Temperature_at_Maximum_R0 = Temperature[which.max(R0)], Maximum_Equilibrium_Prevalence = max(Endemic_Human_Prevalence))

## 9.2. Temperature and Mosquito Abundance Grid ----
temperature_vector_grid <- expand_grid(Temperature = seq(18, 34, by = 0.5), Reference_Mosquito_Human_Ratio = seq(0.25, 5, by = 0.25)) %>% pmap_dfr(function(Temperature, Reference_Mosquito_Human_Ratio) {
  thermal <- thermal_response(Temperature, baseline_parameters)
  parameters <- baseline_parameters
  parameters[names(thermal)] <- thermal
  parameters[["m"]] <- baseline_parameters[["mu_m"]] * Reference_Mosquito_Human_Ratio / parameters[["mu_m"]]
  equilibrium <- calculate_endemic_equilibrium(parameters)
  tibble(Temperature = Temperature, Reference_Mosquito_Human_Ratio = Reference_Mosquito_Human_Ratio, Equilibrium_Mosquito_Human_Ratio = parameters[["m"]], R0 = calculate_reproduction_number(parameters), Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]])
})

## 9.3. County Climate Context Simulations ----
cat("\nRunning county-specific climate context simulations...\n")
county_climate_results <- map_dfr(unique(county_monthly_climatology$county_id), function(id) {
  county_climate <- county_monthly_climatology %>% filter(county_id == id)
  county_name <- first(county_climate$county)
  parameters <- modify_parameters(baseline_parameters, c(climate_enabled = 1))
  result <- tryCatch({
    climate_function <- make_climate_function(county_climate)
    simulate_transmission(parameters, days = simulation_days, climate_function = climate_function, output_step = 7)
  }, error = function(e) e)
  summarise_simulation(result, county_name, parameters) %>% mutate(county_id = id, county = county_name, .before = 1)
})
county_climate_status <- county_climate_results %>% select(county_id, county, Successful, Status)
county_climate_comparison <- county_climate_results %>% filter(Successful) %>% left_join(county_epidemiological_context, by = c("county_id", "county")) %>% mutate(Interpretation = "Illustrative climate-only simulation; not a calibrated county malaria risk estimate")
county_climate_association <- tibble(Comparison = c("Simulated prevalence versus observed incidence", "Mean instantaneous R0 versus observed incidence"), Spearman_Correlation = c(safe_cor(county_climate_comparison$Final_Human_Prevalence, county_climate_comparison$Mean_Incidence), safe_cor(county_climate_comparison$Mean_Instantaneous_R0, county_climate_comparison$Mean_Incidence)), Counties = nrow(county_climate_comparison), Interpretation = "Exploratory comparison between different epidemiological quantities; not validation")

# 10. Initial Condition Sensitivity ----
## 10.1. Initial Prevalence Scenarios ----
initial_prevalence_values <- c(0.001, 0.01, 0.05, 0.10, 0.20)
initial_condition_simulations <- map(initial_prevalence_values, function(prevalence) {
  initial_state <- create_initial_state(baseline_parameters, human_prevalence = prevalence)
  safe_simulate_transmission(baseline_parameters, initial_state = initial_state)
})
names(initial_condition_simulations) <- paste0("Initial_", initial_prevalence_values)
initial_condition_summary <- map2_dfr(initial_condition_simulations, initial_prevalence_values, function(solution, prevalence) summarise_simulation(solution, paste0("Initial prevalence ", 100 * prevalence, "%"), baseline_parameters) %>% mutate(Initial_Prevalence_Setting = prevalence, .before = 1))
initial_condition_trajectories <- map2_dfr(initial_condition_simulations, initial_prevalence_values, function(solution, prevalence) {
  if (inherits(solution, "error")) return(tibble())
  solution %>% mutate(Initial_Prevalence_Setting = prevalence, .before = 1)
})

## 10.2. Disease-Free Initial Condition Test ----
disease_free_simulation <- simulate_transmission(baseline_parameters, days = 365, initial_state = disease_free_equilibrium)
disease_free_test_summary <- tibble(Maximum_Human_Infections = max(disease_free_simulation$I_h), Maximum_Exposed_Mosquitoes = max(disease_free_simulation$E_m), Maximum_Infectious_Mosquitoes = max(disease_free_simulation$I_m), Cumulative_Infections = last(disease_free_simulation$Cumulative_Infections))

# 11. Local Parameter Sensitivity Analysis ----
## 11.1. Normalised Sensitivity Indices ----
analytical_R0_sensitivity <- tibble(Parameter = c("a", "b", "c", "gamma", "mu_m", "sigma_m", "m"), Analytical_Elasticity = c(1, 0.5, 0.5, -0.5, -0.5 * (1 + baseline_parameters[["mu_m"]] / (baseline_parameters[["sigma_m"]] + baseline_parameters[["mu_m"]])), 0.5 * baseline_parameters[["mu_m"]] / (baseline_parameters[["sigma_m"]] + baseline_parameters[["mu_m"]]), 0.5))
local_sensitivity_results <- map_dfr(parameter_ranges$Parameter, function(parameter) {
  lower_parameters <- upper_parameters <- baseline_parameters
  lower_parameters[[parameter]] <- baseline_parameters[[parameter]] * (1 - sensitivity_change)
  upper_parameters[[parameter]] <- baseline_parameters[[parameter]] * (1 + sensitivity_change)
  lower_R0 <- calculate_reproduction_number(lower_parameters)
  upper_R0 <- calculate_reproduction_number(upper_parameters)
  elasticity <- (log(upper_R0) - log(lower_R0)) / (log(upper_parameters[[parameter]]) - log(lower_parameters[[parameter]]))
  lower_equilibrium <- calculate_endemic_equilibrium(lower_parameters)[["I_h"]] / lower_parameters[["N_h"]]
  upper_equilibrium <- calculate_endemic_equilibrium(upper_parameters)[["I_h"]] / upper_parameters[["N_h"]]
  baseline_prevalence <- endemic_equilibrium[["I_h"]] / baseline_parameters[["N_h"]]
  prevalence_elasticity <- if (baseline_prevalence > 0) ((upper_equilibrium - lower_equilibrium) / (2 * sensitivity_change)) / baseline_prevalence else NA_real_
  tibble(Parameter = parameter, Baseline_Value = baseline_parameters[[parameter]], Lower_Value = lower_parameters[[parameter]], Upper_Value = upper_parameters[[parameter]], Lower_R0 = lower_R0, Upper_R0 = upper_R0, Numerical_R0_Elasticity = elasticity, Equilibrium_Prevalence_Elasticity = prevalence_elasticity)
}) %>% left_join(analytical_R0_sensitivity, by = "Parameter") %>% mutate(Elasticity_Difference = abs(Numerical_R0_Elasticity - Analytical_Elasticity)) %>% arrange(desc(abs(Numerical_R0_Elasticity)))

## 11.2. One-Way Parameter Sensitivity ----
one_way_sensitivity <- map_dfr(seq_len(nrow(parameter_ranges)), function(i) {
  parameter <- parameter_ranges$Parameter[i]
  values <- seq(parameter_ranges$Minimum[i], parameter_ranges$Maximum[i], length.out = 41)
  map_dfr(values, function(value) {
    parameters <- baseline_parameters
    parameters[[parameter]] <- value
    equilibrium <- calculate_endemic_equilibrium(parameters)
    tibble(Parameter = parameter, Value = value, Relative_to_Baseline = value / baseline_parameters[[parameter]], R0 = calculate_reproduction_number(parameters), Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]])
  })
})
one_way_sensitivity_summary <- one_way_sensitivity %>% group_by(Parameter) %>% summarise(Minimum_R0 = min(R0), Maximum_R0 = max(R0), R0_Range = Maximum_R0 - Minimum_R0, Minimum_Endemic_Prevalence = min(Endemic_Human_Prevalence), Maximum_Endemic_Prevalence = max(Endemic_Human_Prevalence), .groups = "drop") %>% arrange(desc(R0_Range))

# 12. Global Sensitivity and Parameter Uncertainty ----
## 12.1. Latin Hypercube Sampling ----
cat("\nGenerating Latin hypercube parameter samples...\n")
set.seed(2026)
lhs_matrix <- lhs::randomLHS(uncertainty_iterations, nrow(parameter_ranges))
colnames(lhs_matrix) <- parameter_ranges$Parameter
parameter_sample_matrix <- lhs_matrix
for (i in seq_len(nrow(parameter_ranges))) {
  parameter_sample_matrix[, i] <- parameter_ranges$Minimum[i] + lhs_matrix[, i] * (parameter_ranges$Maximum[i] - parameter_ranges$Minimum[i])
}
parameter_samples <- as_tibble(parameter_sample_matrix) %>% mutate(Iteration = row_number(), .before = 1)

## 12.2. Analytical Uncertainty Evaluation ----
uncertainty_equilibrium_results <- map_dfr(seq_len(nrow(parameter_samples)), function(i) {
  parameters <- baseline_parameters
  parameters[parameter_ranges$Parameter] <- as.numeric(unlist(parameter_samples[i, parameter_ranges$Parameter], use.names = FALSE))
  R0 <- calculate_reproduction_number(parameters)
  equilibrium <- calculate_endemic_equilibrium(parameters)
  tibble(Iteration = i, R0 = R0, Transmission_Cycle_Reproduction = R0^2, Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]], Endemic_Mosquito_Prevalence = equilibrium[["I_m"]] / (parameters[["m"]] * parameters[["N_h"]]), Above_Transmission_Threshold = R0 > 1)
})
uncertainty_parameter_results <- left_join(parameter_samples, uncertainty_equilibrium_results, by = "Iteration")

## 12.3. Numerical Uncertainty Simulations ----
cat("\nRunning", uncertainty_iterations, "uncertainty simulations...\n")
uncertainty_simulations <- vector("list", uncertainty_iterations)
uncertainty_status_list <- vector("list", uncertainty_iterations)
for (i in seq_len(uncertainty_iterations)) {
  parameters <- baseline_parameters
  parameters[parameter_ranges$Parameter] <- as.numeric(unlist(parameter_samples[i, parameter_ranges$Parameter], use.names = FALSE))
  result <- safe_simulate_transmission(parameters, days = 365, output_step = 7)
  if (inherits(result, "error")) {
    uncertainty_status_list[[i]] <- tibble(Iteration = i, Successful = FALSE, Status = conditionMessage(result))
  } else {
    uncertainty_status_list[[i]] <- tibble(Iteration = i, Successful = TRUE, Status = "Completed")
    uncertainty_simulations[[i]] <- result %>% select(Day, Human_Prevalence, Mosquito_Prevalence, Cumulative_Incidence_per_1000, Instantaneous_R0, Instantaneous_Re) %>% mutate(Iteration = i, .before = 1)
  }
  if (i %% 50 == 0) cat("Completed", i, "of", uncertainty_iterations, "uncertainty simulations\n")
}
uncertainty_simulation_status <- bind_rows(uncertainty_status_list)
uncertainty_trajectories <- bind_rows(uncertainty_simulations)
if (nrow(uncertainty_trajectories) == 0) stop("All uncertainty simulations failed.")

## 12.4. Uncertainty Distribution Summary ----
uncertainty_distribution_summary <- uncertainty_equilibrium_results %>% select(R0, Endemic_Human_Prevalence, Endemic_Mosquito_Prevalence) %>% pivot_longer(everything(), names_to = "Indicator", values_to = "Value") %>% group_by(Indicator) %>% summarise(Iterations = n(), Mean = mean(Value), SD = sd(Value), Minimum = min(Value), Lower_2_5 = safe_quantile(Value, 0.025), Median = median(Value), Upper_97_5 = safe_quantile(Value, 0.975), Maximum = max(Value), .groups = "drop")
uncertainty_threshold_summary <- uncertainty_equilibrium_results %>% summarise(Iterations = n(), Below_or_Equal_Threshold = sum(!Above_Transmission_Threshold), Above_Threshold = sum(Above_Transmission_Threshold), Fraction_Above_Threshold = mean(Above_Transmission_Threshold))

## 12.5. Simulation Uncertainty Envelopes ----
uncertainty_trajectory_summary <- uncertainty_trajectories %>% pivot_longer(cols = c(Human_Prevalence, Mosquito_Prevalence, Cumulative_Incidence_per_1000, Instantaneous_R0, Instantaneous_Re), names_to = "Indicator", values_to = "Value") %>% group_by(Day, Indicator) %>% summarise(Iterations = n_distinct(Iteration), Mean = mean(Value), Lower_2_5 = safe_quantile(Value, 0.025), Lower_25 = safe_quantile(Value, 0.25), Median = median(Value), Upper_75 = safe_quantile(Value, 0.75), Upper_97_5 = safe_quantile(Value, 0.975), .groups = "drop")
uncertainty_final_results <- uncertainty_trajectories %>% group_by(Iteration) %>% slice_max(Day, n = 1, with_ties = FALSE) %>% ungroup() %>% rename(Final_Day = Day, Final_Human_Prevalence = Human_Prevalence, Final_Mosquito_Prevalence = Mosquito_Prevalence, Final_Cumulative_Incidence = Cumulative_Incidence_per_1000) %>% left_join(uncertainty_parameter_results, by = "Iteration")

## 12.6. Partial Rank Correlation Coefficients ----
calculate_prcc <- function(data, parameter_names, outcome_name) {
  selected <- data %>% select(all_of(c(parameter_names, outcome_name))) %>% drop_na()
  selected <- selected[apply(as.matrix(selected), 1, function(x) all(is.finite(x))), , drop = FALSE]
  if (nrow(selected) <= length(parameter_names) + 2) return(tibble(Parameter = parameter_names, Outcome = outcome_name, PRCC = NA_real_, Observations = nrow(selected)))
  ranked <- as.data.frame(lapply(selected, rank, ties.method = "average"))
  map_dfr(parameter_names, function(parameter) {
    other_parameters <- setdiff(parameter_names, parameter)
    x_model <- lm(reformulate(other_parameters, response = parameter), data = ranked)
    y_model <- lm(reformulate(other_parameters, response = outcome_name), data = ranked)
    coefficient <- safe_cor(residuals(x_model), residuals(y_model), method = "pearson")
    tibble(Parameter = parameter, Outcome = outcome_name, PRCC = coefficient, Observations = nrow(ranked))
  })
}
global_sensitivity_results <- bind_rows(calculate_prcc(uncertainty_parameter_results, parameter_ranges$Parameter, "R0"), calculate_prcc(uncertainty_parameter_results, parameter_ranges$Parameter, "Endemic_Human_Prevalence"), calculate_prcc(uncertainty_final_results, parameter_ranges$Parameter, "Final_Human_Prevalence"), calculate_prcc(uncertainty_final_results, parameter_ranges$Parameter, "Final_Cumulative_Incidence")) %>% group_by(Outcome) %>% arrange(desc(abs(PRCC)), .by_group = TRUE) %>% mutate(Sensitivity_Rank = row_number()) %>% ungroup()

# 13. Calibration and Identifiability Assessment ----
## 13.1. Available Calibration Information ----
calibration_data_inventory <- tibble(Data_Requirement = c("County-month reported incidence rates", "Verified malaria case counts", "Verified population denominators", "Longitudinal human infection prevalence", "Cross-sectional malaria prevalence", "Adult mosquito density", "Mosquito biting rate measurements", "Mosquito sporozoite prevalence", "Human recovery duration", "Mosquito survival measurements", "Temperature and precipitation", "Intervention coverage", "Case reporting completeness"), Availability = c("Available", "Not established", "Not established", "Unavailable", "Available from KMIS 2020", "Unavailable", "Unavailable", "Unavailable", "Unavailable", "Unavailable", "Available; provenance review required", "Available; provenance review required", "Unavailable"), Required_for_Full_Calibration = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE), Current_Use = c("Descriptive context", "Not used", "Not used", "Not used", "Independent descriptive survey evidence", "Scenario assumption", "Scenario assumption", "Scenario assumption", "Scenario assumption", "Scenario assumption", "Exploratory environmental forcing", "Descriptive context; no causal effect estimated", "Not estimated"))

## 13.2. Structural Parameter Confounding ----
identifiability_assessment <- tibble(Parameter = c("a", "b", "c", "gamma", "mu_m", "sigma_m", "m", "Reporting_Fraction"), Directly_Observed = FALSE, Estimated_From_Surveillance = FALSE, Confounding = c("Transmission probabilities and mosquito abundance", "Biting rate and infectious mosquito abundance", "Biting rate and human infectious prevalence", "Infection duration and incidence-prevalence relationship", "Mosquito recruitment and survival", "Incubation duration and mosquito mortality", "Biting rate and transmission probabilities", "True infection incidence and clinical disease probability"), Decision = c(rep("Retain as exploratory scenario parameter", 7), "Not included in observation model"))

## 13.3. Equivalent Reproduction Number Demonstration ----
equivalent_R0_parameters <- expand_grid(Biting_Multiplier = c(0.5, 0.75, 1, 1.25, 1.5, 2), Mosquito_to_Human_Probability = c(0.15, 0.30, 0.45)) %>% pmap_dfr(function(Biting_Multiplier, Mosquito_to_Human_Probability) {
  parameters <- baseline_parameters
  parameters[["a"]] <- baseline_parameters[["a"]] * Biting_Multiplier
  parameters[["b"]] <- Mosquito_to_Human_Probability
  parameters[["m"]] <- baseline_parameters[["m"]] * (baseline_parameters[["a"]] / parameters[["a"]])^2 * baseline_parameters[["b"]] / parameters[["b"]]
  equilibrium <- calculate_endemic_equilibrium(parameters)
  tibble(Biting_Rate = parameters[["a"]], Mosquito_to_Human_Probability = parameters[["b"]], Mosquito_Human_Ratio = parameters[["m"]], R0 = calculate_reproduction_number(parameters), Endemic_Human_Prevalence = equilibrium[["I_h"]] / parameters[["N_h"]])
})

## 13.4. Calibration Readiness Decision ----
calibration_readiness <- tibble(Component = c("Mechanistic model implementation", "Numerical verification", "Local biological parameter estimation", "Observation model for reported clinical incidence", "Independent mechanistic validation", "Policy-ready transmission predictions"), Status = c("Implemented", "Subject to numerical checks", "Not established", "Not implemented", "Not established", "Not supported"), Decision = c("Proceed with exploratory simulation", "Review numerical validation outputs", "Require entomological and epidemiological data", "Require clinical progression and reporting information", "Require independent observed outcomes", "Do not present exploratory results as forecasts"))

# 14. Visualisation ----
## 14.1. Human Compartment Dynamics ----
plot_human_compartments <- baseline_compartment_proportions %>% filter(Population_Type == "Humans") %>% ggplot(aes(Day, Proportion, colour = Compartment)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Human malaria transmission dynamics", subtitle = "Baseline SIS model under constant transmission parameters", x = "Simulation day", y = "Population proportion", caption = "Exploratory simulation; not calibrated to observed Kenyan prevalence.") + theme_transmission()
save_transmission_plot(plot_human_compartments, "01_human_compartment_dynamics.png")

## 14.2. Mosquito Compartment Dynamics ----
plot_mosquito_compartments <- baseline_compartment_proportions %>% filter(Population_Type == "Mosquitoes") %>% ggplot(aes(Day, Proportion, colour = Compartment)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Mosquito infection dynamics", subtitle = "Susceptible, exposed and infectious mosquito compartments", x = "Simulation day", y = "Mosquito population proportion") + theme_transmission()
save_transmission_plot(plot_mosquito_compartments, "02_mosquito_compartment_dynamics.png")

## 14.3. Human and Mosquito Prevalence ----
plot_prevalence <- baseline_simulation %>% select(Day, Human_Prevalence, Mosquito_Prevalence) %>% pivot_longer(-Day, names_to = "Population", values_to = "Prevalence") %>% ggplot(aes(Day, Prevalence, colour = Population)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Human and mosquito infection prevalence", x = "Simulation day", y = "Infection prevalence") + theme_transmission()
save_transmission_plot(plot_prevalence, "03_human_mosquito_prevalence.png")

## 14.4. Simulated Infection Incidence ----
plot_incidence <- ggplot(baseline_monthly_simulation, aes(Month, Incidence_per_1000)) + geom_line(linewidth = 0.9, colour = "#2166AC") + geom_point(size = 1.5, colour = "#2166AC") + labs(title = "Monthly simulated malaria infections", subtitle = "All new infections, including possible reinfections", x = "Illustrative simulation calendar", y = "New infections per 1,000", caption = "Not equivalent to reported clinical malaria incidence.") + theme_transmission()
save_transmission_plot(plot_incidence, "04_simulated_monthly_incidence.png")

## 14.5. Cumulative Infection Incidence ----
plot_cumulative_incidence <- ggplot(baseline_simulation, aes(Day, Cumulative_Incidence_per_1000)) + geom_line(linewidth = 0.9, colour = "#B2182B") + labs(title = "Cumulative simulated malaria infections", x = "Simulation day", y = "Cumulative infections per 1,000", caption = "Individuals may experience multiple infections.") + theme_transmission()
save_transmission_plot(plot_cumulative_incidence, "05_cumulative_infections.png")

## 14.6. Reproduction Number Dynamics ----
plot_reproduction <- baseline_simulation %>% select(Day, Instantaneous_R0, Instantaneous_Re) %>% pivot_longer(-Day, names_to = "Indicator", values_to = "Reproduction_Number") %>% ggplot(aes(Day, Reproduction_Number, colour = Indicator)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.9) + labs(title = "Reproduction number dynamics", subtitle = "Next-generation matrix convention", x = "Simulation day", y = "Reproduction number") + theme_transmission()
save_transmission_plot(plot_reproduction, "06_reproduction_number_dynamics.png")

## 14.7. Equilibrium Verification ----
plot_equilibrium <- equilibrium_comparison %>% select(Compartment, Analytical_Endemic_Equilibrium, Numerical_Endemic_Equilibrium) %>% pivot_longer(-Compartment, names_to = "Method", values_to = "Population") %>% ggplot(aes(Compartment, Population, fill = Method)) + geom_col(position = "dodge") + labs(title = "Analytical and numerical equilibrium comparison", x = "Compartment", y = "Population") + theme_transmission()
save_transmission_plot(plot_equilibrium, "07_equilibrium_verification.png")

## 14.8. Transmission Threshold ----
plot_threshold <- ggplot(threshold_analysis, aes(R0, Endemic_Human_Prevalence)) + geom_vline(xintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.9, colour = "#2166AC") + geom_point(size = 2) + scale_y_continuous(labels = percent_format()) + labs(title = "Malaria transmission threshold", subtitle = "Analytical equilibrium under constant parameters", x = "Basic reproduction number", y = "Equilibrium human prevalence") + theme_transmission()
save_transmission_plot(plot_threshold, "08_transmission_threshold.png")

## 14.9. Vector Abundance Scenarios ----
plot_vector_scenarios <- scenario_trajectories %>% filter(Scenario %in% c("Baseline", "Low_Vector_Abundance", "High_Vector_Abundance", "Below_Threshold")) %>% ggplot(aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Human infection prevalence under different vector abundances", x = "Simulation day", y = "Human prevalence") + theme_transmission()
save_transmission_plot(plot_vector_scenarios, "09_vector_abundance_scenarios.png")

## 14.10. Human Recovery Scenarios ----
plot_recovery_scenarios <- scenario_trajectories %>% filter(Scenario %in% c("Baseline", "Faster_Human_Recovery", "Slower_Human_Recovery")) %>% ggplot(aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Effect of assumed human recovery duration", x = "Simulation day", y = "Human prevalence") + theme_transmission()
save_transmission_plot(plot_recovery_scenarios, "10_human_recovery_scenarios.png")

## 14.11. Seasonal Transmission ----
plot_seasonality <- scenario_trajectories %>% filter(Scenario %in% c("Baseline", "Seasonal_Recruitment", "Temperature_Dependent", "Seasonal_Temperature", "Empirical_Climatology")) %>% ggplot(aes(Day, Human_Prevalence, colour = Scenario)) + geom_line(linewidth = 0.8) + scale_y_continuous(labels = percent_format()) + labs(title = "Seasonal and environmental transmission scenarios", x = "Simulation day", y = "Human prevalence") + theme_transmission()
save_transmission_plot(plot_seasonality, "11_seasonal_transmission.png")

## 14.12. Environmental Reproduction Number ----
plot_seasonal_reproduction <- scenario_trajectories %>% filter(Scenario %in% c("Seasonal_Recruitment", "Temperature_Dependent", "Seasonal_Temperature", "Empirical_Climatology")) %>% ggplot(aes(Day, Instantaneous_R0, colour = Scenario)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 0.8) + labs(title = "Instantaneous reproduction numbers under environmental forcing", x = "Simulation day", y = "Instantaneous reproduction number") + theme_transmission()
save_transmission_plot(plot_seasonal_reproduction, "12_environmental_reproduction.png")

## 14.13. Temperature Response Functions ----
plot_temperature_response <- temperature_response_table %>% select(Temperature, Biting_Rate, Mosquito_Mortality, Mosquito_Incubation_Rate, Mosquito_to_Human_Probability, Human_to_Mosquito_Probability) %>% pivot_longer(-Temperature, names_to = "Parameter", values_to = "Value") %>% ggplot(aes(Temperature, Value)) + geom_line(linewidth = 0.9, colour = "#2166AC") + facet_wrap(~ Parameter, scales = "free_y") + labs(title = "Illustrative temperature-dependent transmission parameters", x = "Temperature (degrees Celsius)", y = "Parameter value", caption = "Simplified thermal functions; not fitted biological response curves.") + theme_transmission()
save_transmission_plot(plot_temperature_response, "13_temperature_response_functions.png", width = 12, height = 8)

## 14.14. Temperature and Reproduction Number ----
plot_temperature_R0 <- ggplot(temperature_reproduction_results, aes(Temperature, R0)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_line(linewidth = 1, colour = "#B2182B") + labs(title = "Illustrative thermal response of malaria transmission", x = "Temperature (degrees Celsius)", y = "Basic reproduction number") + theme_transmission()
save_transmission_plot(plot_temperature_R0, "14_temperature_reproduction_number.png")

## 14.15. Temperature and Vector Abundance Surface ----
plot_temperature_vector <- ggplot(temperature_vector_grid, aes(Temperature, Reference_Mosquito_Human_Ratio, fill = R0)) + geom_tile() + geom_contour(aes(z = R0), breaks = 1, colour = "white", linewidth = 0.9) + scale_fill_viridis_c() + labs(title = "Joint temperature and mosquito abundance sensitivity", subtitle = "White contour indicates the transmission threshold", x = "Temperature (degrees Celsius)", y = "Reference mosquito-to-human ratio", fill = "R0") + theme_transmission()
save_transmission_plot(plot_temperature_vector, "15_temperature_vector_surface.png")

## 14.16. County Climate Context ----
plot_county_climate <- ggplot(county_climate_comparison, aes(Mean_Incidence, Final_Human_Prevalence)) + geom_point(aes(colour = Mean_Temperature), size = 2.5, alpha = 0.8) + scale_y_continuous(labels = percent_format()) + scale_colour_viridis_c() + labs(title = "Observed incidence and illustrative climate-driven prevalence", subtitle = "County-level exploratory comparison, not model validation", x = "Observed mean incidence per 1,000", y = "Simulated final prevalence", colour = "Temperature") + theme_transmission()
save_transmission_plot(plot_county_climate, "16_county_climate_context.png")

## 14.17. Initial Condition Sensitivity ----
plot_initial_conditions <- ggplot(initial_condition_trajectories, aes(Day, Human_Prevalence, colour = factor(Initial_Prevalence_Setting))) + geom_line(linewidth = 0.8) + scale_y_continuous(labels = percent_format()) + labs(title = "Sensitivity to initial human infection prevalence", x = "Simulation day", y = "Human prevalence", colour = "Initial prevalence") + theme_transmission()
save_transmission_plot(plot_initial_conditions, "17_initial_condition_sensitivity.png")

## 14.18. Local Sensitivity Indices ----
plot_local_sensitivity <- ggplot(local_sensitivity_results, aes(reorder(Parameter, Numerical_R0_Elasticity), Numerical_R0_Elasticity, fill = Numerical_R0_Elasticity > 0)) + geom_col(show.legend = FALSE) + geom_hline(yintercept = 0) + coord_flip() + labs(title = "Local sensitivity of the basic reproduction number", subtitle = "Normalised parameter elasticity", x = "Parameter", y = "Elasticity") + theme_transmission()
save_transmission_plot(plot_local_sensitivity, "18_local_sensitivity_indices.png")

## 14.19. One-Way Parameter Sensitivity ----
plot_one_way_sensitivity <- ggplot(one_way_sensitivity, aes(Relative_to_Baseline, R0)) + geom_hline(yintercept = 1, linetype = "dashed") + geom_vline(xintercept = 1, linetype = "dotted") + geom_line(linewidth = 0.8, colour = "#2166AC") + facet_wrap(~ Parameter, scales = "free_x") + labs(title = "One-way transmission parameter sensitivity", x = "Parameter relative to baseline", y = "Basic reproduction number") + theme_transmission()
save_transmission_plot(plot_one_way_sensitivity, "19_one_way_parameter_sensitivity.png", width = 12, height = 8)

## 14.20. Reproduction Number Uncertainty ----
plot_R0_uncertainty <- ggplot(uncertainty_equilibrium_results, aes(R0)) + geom_histogram(bins = 35, fill = "#2166AC", colour = "white") + geom_vline(xintercept = 1, linetype = "dashed", colour = "#B2182B", linewidth = 0.9) + geom_vline(xintercept = baseline_R0, linetype = "dotted", linewidth = 0.9) + labs(title = "Reproduction number under parameter uncertainty", subtitle = "Latin hypercube sampling of illustrative parameter ranges", x = "Basic reproduction number", y = "Simulations") + theme_transmission()
save_transmission_plot(plot_R0_uncertainty, "20_reproduction_number_uncertainty.png")

## 14.21. Prevalence Uncertainty Envelope ----
plot_prevalence_uncertainty <- uncertainty_trajectory_summary %>% filter(Indicator == "Human_Prevalence") %>% ggplot(aes(Day, Median)) + geom_ribbon(aes(ymin = Lower_2_5, ymax = Upper_97_5), fill = "#92C5DE", alpha = 0.4) + geom_ribbon(aes(ymin = Lower_25, ymax = Upper_75), fill = "#4393C3", alpha = 0.4) + geom_line(colour = "#2166AC", linewidth = 0.9) + scale_y_continuous(labels = percent_format()) + labs(title = "Human infection prevalence under parameter uncertainty", subtitle = "Median, central 50% and central 95% simulation ranges", x = "Simulation day", y = "Human prevalence", caption = "Scenario uncertainty ranges, not statistical prediction intervals.") + theme_transmission()
save_transmission_plot(plot_prevalence_uncertainty, "21_prevalence_uncertainty_envelope.png")

## 14.22. Cumulative Infection Uncertainty ----
plot_incidence_uncertainty <- uncertainty_trajectory_summary %>% filter(Indicator == "Cumulative_Incidence_per_1000") %>% ggplot(aes(Day, Median)) + geom_ribbon(aes(ymin = Lower_2_5, ymax = Upper_97_5), fill = "#92C5DE", alpha = 0.4) + geom_line(colour = "#2166AC", linewidth = 0.9) + labs(title = "Cumulative infection uncertainty", subtitle = "Median and central 95% simulation range", x = "Simulation day", y = "Cumulative infections per 1,000") + theme_transmission()
save_transmission_plot(plot_incidence_uncertainty, "22_cumulative_infection_uncertainty.png")

## 14.23. Global Sensitivity Analysis ----
plot_global_sensitivity <- ggplot(global_sensitivity_results, aes(Parameter, PRCC, fill = PRCC > 0)) + geom_col(show.legend = FALSE) + geom_hline(yintercept = 0) + coord_flip() + facet_wrap(~ Outcome) + labs(title = "Global transmission parameter sensitivity", subtitle = "Partial rank correlation coefficients", x = "Parameter", y = "PRCC") + theme_transmission()
save_transmission_plot(plot_global_sensitivity, "23_global_sensitivity_analysis.png", width = 12, height = 8)

## 14.24. Scenario Performance Comparison ----
plot_scenario_comparison <- ggplot(scenario_comparison, aes(reorder(Scenario, Final_Human_Prevalence), Final_Human_Prevalence)) + geom_col(fill = "#2166AC") + coord_flip() + scale_y_continuous(labels = percent_format()) + labs(title = "Final human prevalence across transmission scenarios", x = NULL, y = "Simulated prevalence") + theme_transmission()
save_transmission_plot(plot_scenario_comparison, "24_scenario_comparison.png")

## 14.25. Parameter Confounding ----
plot_identifiability <- ggplot(equivalent_R0_parameters, aes(Biting_Rate, Mosquito_Human_Ratio, colour = factor(Mosquito_to_Human_Probability))) + geom_line(linewidth = 0.8) + geom_point(size = 2) + labs(title = "Different parameter combinations can produce the same R0", subtitle = "Illustration of parameter confounding", x = "Mosquito biting rate", y = "Mosquito-to-human ratio", colour = "Transmission probability") + theme_transmission()
save_transmission_plot(plot_identifiability, "25_parameter_identifiability.png")

# 15. Numerical and Epidemiological Validation ----
## 15.1. Population Conservation ----
population_conservation_results <- scenario_trajectories %>% group_by(Scenario) %>% summarise(Maximum_Human_Population_Error = max(abs(Human_Population - human_population)), Minimum_Human_Population = min(Human_Population), Maximum_Human_Population = max(Human_Population), Minimum_Mosquito_Population = min(Mosquito_Population), Maximum_Mosquito_Population = max(Mosquito_Population), .groups = "drop")

## 15.2. Compartment and Probability Checks ----
compartment_validation_results <- scenario_trajectories %>% group_by(Scenario) %>% summarise(Minimum_Compartment_Value = min(c(S_h, I_h, S_m, E_m, I_m)), Minimum_Human_Prevalence = min(Human_Prevalence), Maximum_Human_Prevalence = max(Human_Prevalence), Minimum_Mosquito_Prevalence = min(Mosquito_Prevalence), Maximum_Mosquito_Prevalence = max(Mosquito_Prevalence), Minimum_Cumulative_Increment = min(diff(Cumulative_Infections)), .groups = "drop")

## 15.3. Mosquito Population Balance ----
baseline_mosquito_balance <- baseline_simulation %>% summarise(Expected_Mosquito_Population = baseline_parameters[["m"]] * baseline_parameters[["N_h"]], Minimum_Mosquito_Population = min(Mosquito_Population), Maximum_Mosquito_Population = max(Mosquito_Population), Maximum_Absolute_Error = max(abs(Mosquito_Population - Expected_Mosquito_Population)))

## 15.4. Incidence Aggregation Validation ----
incidence_aggregation_validation <- tibble(Daily_Cumulative_Infections = last(baseline_simulation$Cumulative_Infections), Aggregated_Monthly_Infections = sum(baseline_monthly_simulation$New_Infections), Absolute_Difference = abs(Daily_Cumulative_Infections - Aggregated_Monthly_Infections))

## 15.5. Solver Tolerance Sensitivity ----
strict_solver_result <- deSolve::ode(y = baseline_initial_state, times = seq(0, 365, by = 1), func = ross_macdonald_model, parms = baseline_parameters, method = "lsoda", rtol = 1e-10, atol = 1e-10)
strict_solver_data <- as_tibble(as.data.frame(strict_solver_result)) %>% rename(Day = time)
solver_comparison <- baseline_simulation %>% filter(Day <= 365) %>% select(Day, all_of(equilibrium_compartments)) %>% inner_join(strict_solver_data %>% select(Day, all_of(equilibrium_compartments)), by = "Day", suffix = c("_Baseline", "_Strict"))
solver_sensitivity_summary <- map_dfr(equilibrium_compartments, function(compartment) {
  baseline <- solver_comparison[[paste0(compartment, "_Baseline")]]
  strict <- solver_comparison[[paste0(compartment, "_Strict")]]
  tibble(Compartment = compartment, Maximum_Absolute_Difference = max(abs(baseline - strict)), Maximum_Population_Scaled_Difference = max(abs(baseline - strict)) / human_population)
})

## 15.6. Comprehensive Validation Checks ----
transmission_validation_checks <- bind_rows(
  make_check("Required surveillance dataset available", file.exists(surveillance_path)),
  make_check("County-month identifiers unique", anyDuplicated(surveillance_data[c("county_id", "date")]) == 0),
  make_check("All 47 counties represented", n_distinct(surveillance_data$county_id) == 47),
  make_check("Baseline biological parameters valid", validate_parameters(baseline_parameters)),
  make_check("Baseline parameters within uncertainty bounds", all(parameter_ranges$Baseline >= parameter_ranges$Minimum & parameter_ranges$Baseline <= parameter_ranges$Maximum)),
  make_check("Initial human population conserved", abs(sum(baseline_initial_state[c("S_h", "I_h")]) - human_population) < numerical_tolerance),
  make_check("Initial mosquito population correct", abs(sum(baseline_initial_state[c("S_m", "E_m", "I_m")]) - baseline_parameters[["m"]] * human_population) < numerical_tolerance),
  make_check("Baseline simulation completed", nrow(baseline_simulation) == simulation_days + 1),
  make_check("All environmental scenarios completed", all(scenario_simulation_status$Successful)),
  make_check("All scenario human populations conserved", all(population_conservation_results$Maximum_Human_Population_Error < 1e-4)),
  make_check("All compartments non-negative", all(compartment_validation_results$Minimum_Compartment_Value >= 0)),
  make_check("Human prevalence within probability bounds", all(compartment_validation_results$Minimum_Human_Prevalence >= 0 & compartment_validation_results$Maximum_Human_Prevalence <= 1 + numerical_tolerance)),
  make_check("Mosquito prevalence within probability bounds", all(compartment_validation_results$Minimum_Mosquito_Prevalence >= 0 & compartment_validation_results$Maximum_Mosquito_Prevalence <= 1 + numerical_tolerance)),
  make_check("Cumulative infections non-decreasing", all(compartment_validation_results$Minimum_Cumulative_Increment >= -numerical_tolerance)),
  make_check("Baseline mosquito population conserved", baseline_mosquito_balance$Maximum_Absolute_Error < 1e-4),
  make_check("Disease-free equilibrium derivatives near zero", max(abs(disease_free_derivatives)) < equilibrium_tolerance),
  make_check("Endemic equilibrium derivatives near zero", max(abs(endemic_derivatives)) < equilibrium_tolerance),
  make_check("Analytical and numerical equilibria agree", max(equilibrium_comparison$Relative_Difference) < 1e-4),
  make_check("Disease-free state remains infection free", max(unlist(disease_free_test_summary)) < numerical_tolerance),
  make_check("Baseline disease-free equilibrium unstable above threshold", equilibrium_stability$Maximum_Real_Eigenvalue[equilibrium_stability$Equilibrium == "Disease-free"] > 0 && baseline_R0 > 1),
  make_check("Baseline endemic equilibrium locally stable", equilibrium_stability$Maximum_Real_Eigenvalue[equilibrium_stability$Equilibrium == "Endemic"] < 0),
  make_check("Threshold reproduction number correct", abs(calculate_reproduction_number(modify_parameters(baseline_parameters, c(m = critical_mosquito_ratio))) - 1) < numerical_tolerance),
  make_check("All initial condition scenarios completed", all(initial_condition_summary$Successful)),
  make_check("Analytical and numerical elasticities agree", all(local_sensitivity_results$Elasticity_Difference < 1e-3)),
  make_check("All uncertainty parameter samples generated", nrow(parameter_samples) == uncertainty_iterations),
  make_check("All uncertainty simulations completed", all(uncertainty_simulation_status$Successful)),
  make_check("Uncertainty envelopes correctly ordered", all(uncertainty_trajectory_summary$Lower_2_5 <= uncertainty_trajectory_summary$Median & uncertainty_trajectory_summary$Median <= uncertainty_trajectory_summary$Upper_97_5)),
  make_check("All county climate simulations completed", nrow(county_climate_status) == 47 && all(county_climate_status$Successful)),
  make_check("Monthly infection aggregation consistent", incidence_aggregation_validation$Absolute_Difference < 1e-4),
  make_check("Numerical solver tolerance sensitivity acceptable", max(solver_sensitivity_summary$Maximum_Population_Scaled_Difference) < 1e-5),
  make_check("Equivalent parameter combinations preserve R0", max(abs(equivalent_R0_parameters$R0 - baseline_R0)) < numerical_tolerance),
  make_check("Global sensitivity coefficients within bounds", all(is.finite(global_sensitivity_results$PRCC) & abs(global_sensitivity_results$PRCC) <= 1 + numerical_tolerance))
)

## 15.7. Methodological Limitations ----
transmission_methodological_notes <- tibble(Topic = c("Model structure", "Human immunity", "Human population", "Mosquito population", "Baseline parameters", "Parameter uncertainty", "Temperature dependence", "Precipitation dependence", "Surveillance incidence", "Survey prevalence", "Calibration", "Reproduction number convention", "Time-varying reproduction numbers", "County climate simulations", "Intervention interpretation", "Statistical model separation", "Seasonal calendar", "Sensitivity analysis"), Note = c("Deterministic SIS-SEI model with homogeneous mixing and exponential mosquito incubation.", "Acquired immunity, age structure, superinfection and asymptomatic compartments are not explicitly represented.", "Closed normalised human population; births, deaths and migration are omitted.", "Recruitment and mortality determine adult mosquito abundance; aquatic stages are not represented.", "Numerical values are illustrative assumptions rather than locally fitted biological estimates.", "Latin hypercube sampling assumes independent uniform parameter distributions; uncertainty ranges are not confidence intervals.", "Simplified analyst-defined thermal response functions are used for demonstration and are not empirically fitted.", "Precipitation modifies mosquito recruitment through an illustrative bounded exponential response.", "Simulated infection incidence includes reinfections and is not directly equivalent to reported clinical cases.", "KMIS prevalence is cross-sectional and is not treated as a longitudinal calibration target.", "No parameter calibration or independent predictive validation has been performed.", "R0 uses the square-root next-generation matrix convention; the complete transmission-cycle quantity is R0 squared.", "Instantaneous reproduction numbers use frozen-time conditions and are not formal periodic invasion thresholds.", "County simulations differ through historical climate profiles only; biological parameters remain shared and uncalibrated.", "Scenario parameter changes do not estimate causal intervention effectiveness.", "Spatiotemporal regression coefficients are not used as mechanistic transmission parameters.", "A repeating 365-day climatological cycle is used; leap-year effects are omitted.", "PRCC measures rank-based sensitivity under the assumed parameter distributions and does not establish causality."))

## 15.8. Transmission Model Readiness ----
transmission_readiness_summary <- tibble(Component = c("Mechanistic equation system", "Baseline numerical simulation", "Equilibrium analysis", "Environmental scenarios", "Parameter sensitivity", "Uncertainty simulation", "County climate exploration", "Calibration", "Intervention simulation readiness", "Operational forecasting readiness"), Status = c("Implemented", ifelse(all(is.finite(baseline_simulation$Human_Prevalence)), "Completed", "Review required"), ifelse(max(equilibrium_comparison$Relative_Difference) < 1e-4, "Verified numerically", "Review required"), ifelse(all(scenario_simulation_status$Successful), "Completed", "Review required"), "Completed", ifelse(all(uncertainty_simulation_status$Successful), "Completed", "Review required"), ifelse(all(county_climate_status$Successful), "Completed", "Review required"), "Not performed", ifelse(all(transmission_validation_checks$Passed), "Ready for exploratory scenarios", "Review required"), "Not established"))

# 16. Export Transmission Model Objects ----
## 16.1. Reusable Model Functions ----
transmission_model_functions <- list(validate_parameters = validate_parameters, thermal_response = thermal_response, environmental_parameters = environmental_parameters, make_climate_function = make_climate_function, calculate_reproduction_number = calculate_reproduction_number, calculate_dynamic_reproduction = calculate_dynamic_reproduction, calculate_critical_mosquito_ratio = calculate_critical_mosquito_ratio, create_initial_state = create_initial_state, ross_macdonald_model = ross_macdonald_model, simulate_transmission = simulate_transmission, safe_simulate_transmission = safe_simulate_transmission, calculate_disease_free_equilibrium = calculate_disease_free_equilibrium, calculate_endemic_equilibrium = calculate_endemic_equilibrium, modify_parameters = modify_parameters, summarise_simulation = summarise_simulation, aggregate_simulation_monthly = aggregate_simulation_monthly)

## 16.2. Self-Contained Model Function Source ----
model_function_source_path <- file.path(transmission_model_dir, "transmission_model_functions.R")
model_function_dependencies <- c("simulation_days", "reference_temperature", "numerical_tolerance", "solver_rtol", "solver_atol", "baseline_parameters", "safe_mean", "validate_parameters", "make_climate_function", "thermal_response", "environmental_parameters", "calculate_reproduction_number", "calculate_dynamic_reproduction", "calculate_critical_mosquito_ratio", "create_initial_state", "ross_macdonald_model", "simulate_transmission", "safe_simulate_transmission", "summarise_simulation", "aggregate_simulation_monthly", "calculate_disease_free_equilibrium", "calculate_endemic_equilibrium", "modify_parameters")
model_source_lines <- c("# Reusable exploratory malaria transmission functions", "# Generated by Script 09", "suppressPackageStartupMessages(library(tidyverse))", "suppressPackageStartupMessages(library(lubridate))", "suppressPackageStartupMessages(library(deSolve))", "")
writeLines(model_source_lines, model_function_source_path)
dump(model_function_dependencies, file = model_function_source_path, append = TRUE, envir = environment())

## 16.3. Transmission Model Bundle ----
transmission_model_bundle <- list(Script_Version = script_version, Model_Type = "Ross-Macdonald SIS-SEI", Model_Status = "Exploratory and uncalibrated", baseline_parameters = baseline_parameters, parameter_ranges = parameter_ranges, parameter_definitions = parameter_definitions, parameter_provenance = parameter_provenance, baseline_initial_state = baseline_initial_state, baseline_R0 = baseline_R0, critical_mosquito_ratio = critical_mosquito_ratio, disease_free_equilibrium = disease_free_equilibrium, endemic_equilibrium = endemic_equilibrium, scenario_parameters = scenario_parameters, national_monthly_climatology = national_monthly_climatology, county_monthly_climatology = county_monthly_climatology, simulation_days = simulation_days, solver_rtol = solver_rtol, solver_atol = solver_atol, methodological_notes = transmission_methodological_notes, validation_checks = transmission_validation_checks)
transmission_model_objects <- list(transmission_model_bundle = transmission_model_bundle, transmission_parameter_samples = parameter_samples, transmission_equilibrium_objects = list(disease_free_equilibrium = disease_free_equilibrium, endemic_equilibrium = endemic_equilibrium, disease_free_jacobian = disease_free_jacobian, endemic_jacobian = endemic_jacobian))
iwalk(transmission_model_objects, function(object, name) saveRDS(object, file.path(transmission_model_dir, paste0(name, ".rds"))))

## 16.4. Export Processed Modelling Datasets ----
transmission_datasets <- list(baseline_transmission_simulation = baseline_simulation, baseline_monthly_simulation = baseline_monthly_simulation, transmission_scenario_trajectories = scenario_trajectories, transmission_scenario_monthly = scenario_monthly_results, transmission_scenario_summary = scenario_simulation_summary, transmission_equilibrium_comparison = equilibrium_comparison, transmission_threshold_analysis = threshold_analysis, transmission_temperature_response = temperature_reproduction_results, transmission_temperature_vector_grid = temperature_vector_grid, transmission_county_climate_results = county_climate_comparison, transmission_initial_condition_trajectories = initial_condition_trajectories, transmission_local_sensitivity = local_sensitivity_results, transmission_one_way_sensitivity = one_way_sensitivity, transmission_uncertainty_parameter_results = uncertainty_parameter_results, transmission_uncertainty_trajectories = uncertainty_trajectories, transmission_uncertainty_envelopes = uncertainty_trajectory_summary, transmission_global_sensitivity = global_sensitivity_results, transmission_national_climatology = national_monthly_climatology, transmission_county_climatology = county_monthly_climatology, transmission_validation_checks = transmission_validation_checks)
iwalk(transmission_datasets, function(data, name) saveRDS(data, file.path(transmission_data_dir, paste0(name, ".rds"))))

## 16.5. Model Source Verification ----
model_test_environment <- new.env(parent = globalenv())
source_test <- tryCatch({
  sys.source(model_function_source_path, envir = model_test_environment)
  model_test_environment$simulate_transmission(model_test_environment$baseline_parameters, days = 10)
}, error = function(e) e)
model_source_validation <- tibble(Source_File = basename(model_function_source_path), Successful = !inherits(source_test, "error"), Status = if (inherits(source_test, "error")) conditionMessage(source_test) else "Reusable source loaded and simulated successfully")
transmission_validation_checks <- bind_rows(transmission_validation_checks, make_check("Reusable model source executes successfully", model_source_validation$Successful))
transmission_model_bundle$validation_checks <- transmission_validation_checks
saveRDS(transmission_model_bundle, file.path(transmission_model_dir, "transmission_model_bundle.rds"))
saveRDS(transmission_validation_checks, file.path(transmission_data_dir, "transmission_validation_checks.rds"))
transmission_readiness_summary$Status[transmission_readiness_summary$Component == "Intervention simulation readiness"] <- ifelse(all(transmission_validation_checks$Passed), "Ready for exploratory scenarios", "Review required")

# 17. Export Analytical Tables ----
## 17.1. Analytical Table Collection ----
transmission_tables <- list(transmission_input_inventory = transmission_input_inventory, empirical_context_summary = empirical_context_summary, county_epidemiological_context = county_epidemiological_context, national_monthly_context = national_monthly_context, county_monthly_climatology = county_monthly_climatology, national_monthly_climatology = national_monthly_climatology, parameter_definitions = parameter_definitions, parameter_ranges = parameter_ranges, parameter_duration_summary = parameter_duration_summary, parameter_provenance = parameter_provenance, temperature_response_table = temperature_response_table, baseline_simulation_summary = baseline_simulation_summary, baseline_reproduction_summary = baseline_reproduction_summary, baseline_monthly_simulation = baseline_monthly_simulation, equilibrium_comparison = equilibrium_comparison, equilibrium_derivative_checks = equilibrium_derivative_checks, equilibrium_eigenvalues = equilibrium_eigenvalues, equilibrium_stability = equilibrium_stability, threshold_analysis = threshold_analysis, scenario_parameter_table = scenario_parameter_table, scenario_simulation_status = scenario_simulation_status, scenario_simulation_summary = scenario_simulation_summary, scenario_comparison = scenario_comparison, scenario_monthly_results = scenario_monthly_results, scenario_annual_results = scenario_annual_results, temperature_reproduction_results = temperature_reproduction_results, temperature_reproduction_summary = temperature_reproduction_summary, temperature_vector_grid = temperature_vector_grid, county_climate_status = county_climate_status, county_climate_comparison = county_climate_comparison, county_climate_association = county_climate_association, initial_condition_summary = initial_condition_summary, disease_free_test_summary = disease_free_test_summary, analytical_R0_sensitivity = analytical_R0_sensitivity, local_sensitivity_results = local_sensitivity_results, one_way_sensitivity = one_way_sensitivity, one_way_sensitivity_summary = one_way_sensitivity_summary, uncertainty_parameter_results = uncertainty_parameter_results, uncertainty_simulation_status = uncertainty_simulation_status, uncertainty_distribution_summary = uncertainty_distribution_summary, uncertainty_threshold_summary = uncertainty_threshold_summary, uncertainty_trajectory_summary = uncertainty_trajectory_summary, uncertainty_final_results = uncertainty_final_results, global_sensitivity_results = global_sensitivity_results, calibration_data_inventory = calibration_data_inventory, identifiability_assessment = identifiability_assessment, equivalent_R0_parameters = equivalent_R0_parameters, calibration_readiness = calibration_readiness, population_conservation_results = population_conservation_results, compartment_validation_results = compartment_validation_results, baseline_mosquito_balance = baseline_mosquito_balance, incidence_aggregation_validation = incidence_aggregation_validation, solver_sensitivity_summary = solver_sensitivity_summary, model_source_validation = model_source_validation, transmission_validation_checks = transmission_validation_checks, transmission_methodological_notes = transmission_methodological_notes, transmission_readiness_summary = transmission_readiness_summary)

## 17.2. CSV Structure Validation ----
transmission_csv_validation <- imap_dfr(transmission_tables, function(data, name) {
  result <- tryCatch(prepare_csv_table(data), error = function(e) e)
  tibble(Table = name, Valid = !inherits(result, "error"), Rows = nrow(data), Columns = ncol(data), Status = if (inherits(result, "error")) conditionMessage(result) else "Valid CSV structure")
})
transmission_tables$transmission_csv_validation <- transmission_csv_validation
if (any(!transmission_csv_validation$Valid)) stop("Invalid transmission table structures detected.")

## 17.3. Export CSV Tables ----
iwalk(transmission_tables, function(data, name) write_csv(prepare_csv_table(data), file.path(transmission_table_dir, paste0(name, ".csv"))))

# 18. Output Inventories and Execution Summary ----
## 18.1. File Inventory Function ----
create_file_inventory <- function(directory, pattern) {
  files <- list.files(directory, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(tibble(File = character(), Path = character(), Size_Bytes = numeric(), Size_MiB = numeric()))
  tibble(File = basename(files), Path = files, Size_Bytes = file.info(files)$size, Size_MiB = round(file.info(files)$size / 1024^2, 4))
}

## 18.2. Output Inventories ----
transmission_data_inventory <- create_file_inventory(transmission_data_dir, "\\.rds$")
transmission_model_inventory <- create_file_inventory(transmission_model_dir, "\\.(rds|R)$")
transmission_table_inventory <- create_file_inventory(transmission_table_dir, "\\.csv$") %>% filter(!File %in% c("transmission_data_inventory.csv", "transmission_model_inventory.csv", "transmission_table_inventory.csv", "transmission_figure_inventory.csv", "transmission_execution_summary.csv"))
transmission_figure_inventory <- create_file_inventory(transmission_figure_dir, "\\.png$")
write_csv(transmission_data_inventory, file.path(transmission_table_dir, "transmission_data_inventory.csv"))
write_csv(transmission_model_inventory, file.path(transmission_table_dir, "transmission_model_inventory.csv"))
write_csv(transmission_table_inventory, file.path(transmission_table_dir, "transmission_table_inventory.csv"))
write_csv(transmission_figure_inventory, file.path(transmission_table_dir, "transmission_figure_inventory.csv"))

## 18.3. Execution Summary ----
transmission_execution_summary <- tibble(Script_Version = script_version, Surveillance_Observations = nrow(surveillance_data), Counties = n_distinct(surveillance_data$county_id), Simulation_Days = simulation_days, Baseline_R0 = baseline_R0, Baseline_R0_Squared = baseline_R0^2, Critical_Mosquito_Human_Ratio = critical_mosquito_ratio, Baseline_Final_Prevalence = baseline_simulation_summary$Final_Human_Prevalence, Analytical_Equilibrium_Prevalence = endemic_equilibrium[["I_h"]] / baseline_parameters[["N_h"]], Maximum_Equilibrium_Relative_Error = max(equilibrium_comparison$Relative_Difference), Scenarios_Attempted = length(scenario_parameters), Scenarios_Completed = sum(scenario_simulation_status$Successful), County_Simulations_Attempted = nrow(county_climate_status), County_Simulations_Completed = sum(county_climate_status$Successful), Initial_Condition_Simulations = nrow(initial_condition_summary), Uncertainty_Simulations_Attempted = uncertainty_iterations, Uncertainty_Simulations_Completed = sum(uncertainty_simulation_status$Successful), Fraction_Sampled_R0_Above_One = uncertainty_threshold_summary$Fraction_Above_Threshold, Analytical_Tables = length(transmission_tables), Figures = nrow(transmission_figure_inventory), Model_Files = nrow(transmission_model_inventory), Modelling_Datasets = nrow(transmission_data_inventory), Validation_Checks = nrow(transmission_validation_checks), Failed_Validation_Checks = sum(!transmission_validation_checks$Passed), Invalid_CSV_Columns = sum(!transmission_csv_validation$Valid), Calibration_Performed = FALSE, Runtime_Seconds = as.numeric(difftime(Sys.time(), script_start_time, units = "secs")))
write_csv(transmission_execution_summary, file.path(transmission_table_dir, "transmission_execution_summary.csv"))
capture.output(sessionInfo(), file = file.path(transmission_table_dir, "session_info.txt"))

## 18.4. Final Output File Lists ----
transmission_table_files <- list.files(transmission_table_dir, pattern = "\\.(csv|txt)$", full.names = TRUE)
transmission_figure_files <- list.files(transmission_figure_dir, pattern = "\\.png$", full.names = TRUE)
transmission_model_files <- list.files(transmission_model_dir, pattern = "\\.(rds|R)$", full.names = TRUE)
transmission_data_files <- list.files(transmission_data_dir, pattern = "\\.rds$", full.names = TRUE)

## 18.5. Final Console Summary ----
cat("\n============================================================\n")
cat("SCRIPT 09: MALARIA TRANSMISSION DYNAMICS\n")
cat("Version:", script_version, "\n")
cat("============================================================\n")
cat("Surveillance observations:", nrow(surveillance_data), "\n")
cat("Counties:", n_distinct(surveillance_data$county_id), "\n")
cat("Baseline R0:", round(baseline_R0, 4), "\n")
cat("Complete transmission-cycle quantity:", round(baseline_R0^2, 4), "\n")
cat("Critical mosquito-to-human ratio:", round(critical_mosquito_ratio, 4), "\n")
cat("Baseline final human prevalence:", round(100 * baseline_simulation_summary$Final_Human_Prevalence, 4), "%\n")
cat("Analytical equilibrium prevalence:", round(100 * endemic_equilibrium[["I_h"]] / baseline_parameters[["N_h"]], 4), "%\n")
cat("Environmental scenarios completed:", sum(scenario_simulation_status$Successful), "/", nrow(scenario_simulation_status), "\n")
cat("County simulations completed:", sum(county_climate_status$Successful), "/", nrow(county_climate_status), "\n")
cat("Uncertainty simulations completed:", sum(uncertainty_simulation_status$Successful), "/", uncertainty_iterations, "\n")
cat("Validation checks passed:", sum(transmission_validation_checks$Passed), "/", nrow(transmission_validation_checks), "\n")
cat("Analytical tables:", length(transmission_tables), "\n")
cat("Total table files:", length(transmission_table_files), "\n")
cat("Figures:", length(transmission_figure_files), "\n")
cat("Model files:", length(transmission_model_files), "\n")
cat("Modelling datasets:", length(transmission_data_files), "\n")
cat("Runtime:", round(transmission_execution_summary$Runtime_Seconds, 2), "seconds\n")
cat("Calibration performed: NO\n")
cat("Model status: Exploratory mechanistic simulation\n")
cat("============================================================\n")
if (any(!transmission_validation_checks$Passed)) warning("One or more transmission validation checks require review.")
if (any(!scenario_simulation_status$Successful)) warning("One or more transmission scenarios failed.")
if (any(!county_climate_status$Successful)) warning("One or more county climate simulations failed.")
if (any(!uncertainty_simulation_status$Successful)) warning("One or more uncertainty simulations failed.")