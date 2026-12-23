# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 04_exploratory_data_analysis.R
# PURPOSE: Exploratory Data Analysis and Epidemiological Profiling
# ============================================================
# 1. Initialisation and Data Import ----
## 1.1. Libraries and Configuration ----
library(tidyverse)
library(haven)
library(labelled)
library(lubridate)
library(sf)
library(here)
library(scales)
eda_start <- Sys.time()
set.seed(2026)
options(scipen = 999)
processed_dir <- here("data/processed/analytical")
spatial_dir <- here("data/processed/spatial")
eda_table_dir <- here("outputs/tables/eda")
eda_figure_dir <- here("outputs/figures/eda")
dir.create(eda_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(eda_figure_dir, recursive = TRUE, showWarnings = FALSE)

## 1.2. Data Import and Validation ----
analytical_files <- c(malaria_county_month = file.path(processed_dir, "malaria_county_month.rds"), malaria_risk_analysis = file.path(processed_dir, "malaria_risk_analysis.rds"), dhs_household = file.path(processed_dir, "dhs_household.rds"), kmis_household = file.path(processed_dir, "kmis_household.rds"), dhs_itn_members = file.path(processed_dir, "dhs_itn_members.rds"), kmis_itn_members = file.path(processed_dir, "kmis_itn_members.rds"), kenya_counties_clean = file.path(spatial_dir, "kenya_counties_clean.rds"))
missing_files <- analytical_files[!file.exists(analytical_files)]
if (length(missing_files)) stop("Missing prepared files: ", paste(missing_files, collapse = ", "))
eda_datasets <- map(analytical_files, readRDS)
malaria_county_month <- eda_datasets$malaria_county_month
malaria_risk_analysis <- eda_datasets$malaria_risk_analysis
dhs_household <- eda_datasets$dhs_household
kmis_household <- eda_datasets$kmis_household
dhs_itn_members <- eda_datasets$dhs_itn_members
kmis_itn_members <- eda_datasets$kmis_itn_members
kenya_counties_clean <- eda_datasets$kenya_counties_clean
eda_data_inventory <- tibble(Dataset = names(eda_datasets), Observations = map_int(eda_datasets, nrow), Variables = map_int(eda_datasets, ncol), Size_MB = map_dbl(eda_datasets, ~ round(as.numeric(object.size(.x)) / 1024^2, 2)))
print(eda_data_inventory, n = Inf, width = Inf)
required_surveillance_variables <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "transmission_state")
required_risk_variables <- c("candidate_eligible", "age_group_candidate", "age_years", "malaria_microscopy", "malaria_rdt", "cluster_id")
stopifnot(all(required_surveillance_variables %in% names(malaria_county_month)))
stopifnot(all(required_risk_variables %in% names(malaria_risk_analysis)))
stopifnot("county_id" %in% names(kenya_counties_clean))
malaria_county_month <- malaria_county_month %>% mutate(date = as.Date(date)) %>% arrange(county_id, date)
stopifnot(n_distinct(malaria_county_month$county_id) == 47L)
stopifnot(nrow(kenya_counties_clean) == 47L)
stopifnot(!anyDuplicated(kenya_counties_clean$county_id))
stopifnot(!anyDuplicated(malaria_county_month[c("county_id", "date")]))
stopifnot(!anyNA(malaria_county_month$date))
stopifnot(all(st_is_valid(kenya_counties_clean)))
stopifnot(all(is.finite(malaria_county_month$incidence_per_1000)))
stopifnot(all(malaria_county_month$incidence_per_1000 >= 0))
stopifnot(all(malaria_county_month$transmission_state %in% 0:3))
stopifnot(all(malaria_county_month$itn_coverage >= 0 & malaria_county_month$itn_coverage <= 1))
panel_continuity <- malaria_county_month %>% group_by(county_id) %>% summarise(Continuous = identical(as.Date(date), seq(min(date), max(date), by = "month")), .groups = "drop")
stopifnot(all(panel_continuity$Continuous))

## 1.3. Analytical and Visualisation Functions ----
to_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}
to_label <- function(x) {
  if (inherits(x, "haven_labelled")) return(as.character(haven::as_factor(x, levels = "default")))
  as.character(x)
}
get_label <- function(x) {
  label <- attr(x, "label")
  if (is.null(label)) return(NA_character_)
  as.character(label)
}
safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}
safe_correlation <- function(x, y, method = "spearman") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L) return(NA_real_)
  if (sd(x[valid]) == 0 || sd(y[valid]) == 0) return(NA_real_)
  suppressWarnings(cor(x[valid], y[valid], method = method))
}
describe_numeric <- function(data, variables, dataset_name) {
  variables <- intersect(variables, names(data))
  map_dfr(variables, function(variable) {
    x <- to_numeric(data[[variable]])
    valid <- x[is.finite(x)]
    tibble(Dataset = dataset_name, Variable = variable, Observations = length(x), Valid_Observations = length(valid), Missing_Or_Nonfinite = sum(!is.finite(x)), Mean = if (length(valid)) mean(valid) else NA_real_, Standard_Deviation = if (length(valid) > 1L) sd(valid) else NA_real_, Minimum = if (length(valid)) min(valid) else NA_real_, Q1 = if (length(valid)) unname(quantile(valid, 0.25)) else NA_real_, Median = if (length(valid)) median(valid) else NA_real_, Q3 = if (length(valid)) unname(quantile(valid, 0.75)) else NA_real_, Maximum = if (length(valid)) max(valid) else NA_real_)
  })
}
assess_missingness <- function(data, dataset_name) {
  if (inherits(data, "sf")) data <- st_drop_geometry(data)
  tibble(Dataset = dataset_name, Variable = names(data), Observations = nrow(data), Missing_Count = map_int(data, ~ sum(is.na(.x))), Missing_Percentage = if (nrow(data)) round(Missing_Count / nrow(data) * 100, 2) else NA_real_) %>% arrange(desc(Missing_Percentage))
}
theme_malaria <- function(base_size = 12) {
  theme_minimal(base_size = base_size) + theme(plot.title = element_text(face = "bold", size = base_size + 3, colour = "#17324D"), plot.subtitle = element_text(colour = "#52616B", size = base_size), plot.caption = element_text(colour = "#52616B", size = base_size - 2, hjust = 0), axis.title = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title.position = "plot", plot.caption.position = "plot", plot.margin = margin(15, 15, 15, 15))
}
primary_colour <- "#176B87"
secondary_colour <- "#C96A35"
diagnostic_colours <- c(Microscopy = "#176B87", RDT = "#C96A35")
state_colours <- c("No/Low" = "#43936C", "Moderate" = "#E9C46A", "High" = "#F4A261", "Epidemic" = "#B23A48")
state_levels <- names(state_colours)
surveillance_caption <- "Source: Wanyonyi (2026), Zenodo. Reported surveillance data; provenance not independently verified."
survey_caption <- "Source: Kenya MIS 2020. Exploratory unweighted positivity; not survey-weighted prevalence."
minimum_group_size <- 30L
high_correlation_threshold <- 0.80
maximum_lag <- 6L
saved_figures <- character()
save_eda_plot <- function(plot, filename, width = 10, height = 6) {
  output_file <- file.path(eda_figure_dir, paste0(filename, ".png"))
  ggsave(filename = output_file, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  saved_figures <<- unique(c(saved_figures, output_file))
  invisible(plot)
}
map_theme <- theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank())


# 2. Descriptive and Temporal Epidemiology ----
## 2.1. Descriptive Epidemiological Statistics ----
message("Conducting descriptive epidemiological analysis...")
surveillance_variables <- c("incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density")
surveillance_descriptive_statistics <- describe_numeric(malaria_county_month, surveillance_variables, "County-month surveillance")
epidemiological_summary <- malaria_county_month %>% summarise(Counties = n_distinct(county_id), Observations = n(), Start_Date = min(date), End_Date = max(date), Months = n_distinct(date), Mean_Monthly_Incidence = mean(incidence_per_1000), Median_Monthly_Incidence = median(incidence_per_1000), SD_Monthly_Incidence = sd(incidence_per_1000), Minimum_Incidence = min(incidence_per_1000), Maximum_Incidence = max(incidence_per_1000), Mean_ITN_Coverage_Percentage = mean(itn_coverage) * 100)
county_epidemiological_summary <- malaria_county_month %>% group_by(county_id, county) %>% summarise(Observed_Months = n(), Mean_Incidence = mean(incidence_per_1000), Median_Incidence = median(incidence_per_1000), SD_Incidence = sd(incidence_per_1000), Minimum_Incidence = min(incidence_per_1000), Maximum_Incidence = max(incidence_per_1000), Q1_Incidence = quantile(incidence_per_1000, 0.25), Q3_Incidence = quantile(incidence_per_1000, 0.75), Mean_Temperature = mean(temperature), Mean_Precipitation = mean(precipitation), Mean_NDVI = mean(ndvi), Mean_ITN_Coverage = mean(itn_coverage), Mean_Elevation = mean(elevation), Mean_Population_Density = mean(population_density), .groups = "drop") %>% mutate(Coefficient_Of_Variation = if_else(Mean_Incidence > 0, SD_Incidence / Mean_Incidence * 100, NA_real_)) %>% arrange(desc(Mean_Incidence)) %>% mutate(Incidence_Rank = min_rank(desc(Mean_Incidence)))
print(surveillance_descriptive_statistics, n = Inf, width = Inf)
print(epidemiological_summary, width = Inf)
print(county_epidemiological_summary, n = Inf, width = Inf)
plot_incidence_distribution <- ggplot(malaria_county_month, aes(x = incidence_per_1000)) + geom_histogram(bins = 40, fill = primary_colour, colour = "white") + geom_vline(xintercept = mean(malaria_county_month$incidence_per_1000), colour = secondary_colour, linewidth = 0.9, linetype = "dashed") + labs(title = "Distribution of monthly malaria incidence", subtitle = "County-month observations, March 2015 to December 2025", x = "Monthly incidence per 1,000 population", y = "County-month observations", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_incidence_distribution, "01_incidence_distribution")
plot_county_ranking <- ggplot(county_epidemiological_summary, aes(x = reorder(county, Mean_Incidence), y = Mean_Incidence)) + geom_col(fill = primary_colour, width = 0.75) + coord_flip() + labs(title = "Mean monthly malaria incidence by county", subtitle = "Unweighted temporal mean across observed months", x = NULL, y = "Mean monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_county_ranking, "02_county_incidence_ranking", 10, 13)
plot_county_boxplots <- ggplot(malaria_county_month, aes(x = reorder(county, incidence_per_1000, FUN = median), y = incidence_per_1000)) + geom_boxplot(fill = primary_colour, alpha = 0.65, outlier.alpha = 0.35, outlier.size = 0.8) + coord_flip() + labs(title = "Variation in monthly malaria incidence by county", x = NULL, y = "Monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_county_boxplots, "03_county_incidence_boxplots", 11, 13)

## 2.2. Monthly and Annual Incidence Trends ----
monthly_incidence_summary <- malaria_county_month %>% group_by(date, year, month) %>% summarise(Counties = n_distinct(county_id), Mean_Incidence = mean(incidence_per_1000), Median_Incidence = median(incidence_per_1000), SD_Incidence = sd(incidence_per_1000), Q1_Incidence = quantile(incidence_per_1000, 0.25), Q3_Incidence = quantile(incidence_per_1000, 0.75), Minimum_Incidence = min(incidence_per_1000), Maximum_Incidence = max(incidence_per_1000), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop") %>% arrange(date)
stopifnot(all(monthly_incidence_summary$Counties == 47L))
annual_incidence_summary <- malaria_county_month %>% group_by(year) %>% summarise(Counties = n_distinct(county_id), Observed_Months = n_distinct(month), Observations = n(), Mean_Monthly_Incidence = mean(incidence_per_1000), Median_Monthly_Incidence = median(incidence_per_1000), SD_Incidence = sd(incidence_per_1000), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop") %>% arrange(year) %>% mutate(Complete_Year = Observed_Months == 12L & Observations == 47L * 12L, Annual_Change_Percentage = if_else(Complete_Year & lag(Complete_Year, default = FALSE) & year - lag(year) == 1 & lag(Mean_Monthly_Incidence) > 0, (Mean_Monthly_Incidence / lag(Mean_Monthly_Incidence) - 1) * 100, NA_real_))
county_annual_incidence <- malaria_county_month %>% group_by(county_id, county, year) %>% summarise(Observed_Months = n_distinct(month), Mean_Monthly_Incidence = mean(incidence_per_1000), Median_Monthly_Incidence = median(incidence_per_1000), Maximum_Monthly_Incidence = max(incidence_per_1000), Mean_ITN_Coverage = mean(itn_coverage), .groups = "drop") %>% mutate(Complete_Year = Observed_Months == 12L)
monthly_incidence_summary <- monthly_incidence_summary %>% mutate(Moving_Average_12 = as.numeric(stats::filter(Mean_Incidence, rep(1 / 12, 12), sides = 1)))
print(annual_incidence_summary, n = Inf, width = Inf)
plot_monthly_trend <- ggplot(monthly_incidence_summary, aes(x = date)) + geom_ribbon(aes(ymin = Q1_Incidence, ymax = Q3_Incidence), fill = primary_colour, alpha = 0.15) + geom_line(aes(y = Mean_Incidence, colour = "Monthly mean"), linewidth = 0.65) + geom_line(aes(y = Moving_Average_12, colour = "12-month moving average"), linewidth = 1, na.rm = TRUE) + scale_colour_manual(values = c("Monthly mean" = primary_colour, "12-month moving average" = secondary_colour)) + scale_x_date(date_breaks = "1 year", date_labels = "%Y") + labs(title = "Monthly malaria incidence trends across Kenyan counties", subtitle = "Equal-weight county mean and interquartile range", x = "Year", y = "Monthly incidence per 1,000", colour = NULL, caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_monthly_trend, "04_monthly_incidence_trend", 13, 6)
plot_annual_trend <- ggplot(annual_incidence_summary, aes(x = year, y = Mean_Monthly_Incidence)) + geom_line(colour = primary_colour, linewidth = 0.9) + geom_point(aes(shape = Complete_Year), colour = primary_colour, size = 3) + scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), labels = c("TRUE" = "Complete year", "FALSE" = "Partial year")) + scale_x_continuous(breaks = sort(unique(annual_incidence_summary$year))) + labs(title = "Annual trends in mean monthly malaria incidence", subtitle = "2015 contains March to December only", x = "Year", y = "Mean monthly incidence per 1,000", shape = NULL, caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_annual_trend, "05_annual_incidence_trend", 12, 6)
highest_incidence_counties <- county_epidemiological_summary %>% slice_max(Mean_Incidence, n = 10, with_ties = FALSE) %>% pull(county_id)
plot_high_incidence_trends <- malaria_county_month %>% filter(county_id %in% highest_incidence_counties) %>% ggplot(aes(x = date, y = incidence_per_1000)) + geom_line(colour = primary_colour, linewidth = 0.45) + facet_wrap(~ county, ncol = 2) + scale_x_date(date_breaks = "3 years", date_labels = "%Y") + labs(title = "Monthly incidence in the ten highest-mean-incidence counties", subtitle = "Counties selected using the full observed period", x = "Year", y = "Monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_high_incidence_trends, "06_high_incidence_county_trends", 13, 13)
plot_county_year_heatmap <- ggplot(county_annual_incidence, aes(x = factor(year), y = reorder(county, Mean_Monthly_Incidence, FUN = mean), fill = Mean_Monthly_Incidence)) + geom_tile(colour = "white", linewidth = 0.15) + scale_fill_viridis_c(option = "C") + labs(title = "County-level malaria incidence by year", subtitle = "Mean monthly incidence; 2015 is a partial year", x = "Year", y = NULL, fill = "Incidence per 1,000", caption = surveillance_caption) + theme_malaria() + theme(panel.grid = element_blank())
save_eda_plot(plot_county_year_heatmap, "07_county_year_heatmap", 13, 13)

## 2.3. Seasonal Transmission Patterns ----
complete_years <- annual_incidence_summary %>% filter(Complete_Year) %>% pull(year)
stopifnot(length(complete_years) > 0L)
seasonal_data <- malaria_county_month %>% filter(year %in% complete_years)
seasonal_incidence_summary <- seasonal_data %>% group_by(month) %>% summarise(Observations = n(), Mean_Incidence = mean(incidence_per_1000), Median_Incidence = median(incidence_per_1000), SD_Incidence = sd(incidence_per_1000), Q1_Incidence = quantile(incidence_per_1000, 0.25), Q3_Incidence = quantile(incidence_per_1000, 0.75), Mean_Temperature = mean(temperature), Mean_Precipitation = mean(precipitation), Mean_NDVI = mean(ndvi), .groups = "drop") %>% mutate(Month = factor(month, levels = 1:12, labels = month.abb))
county_seasonal_summary <- seasonal_data %>% group_by(county_id, county, month) %>% summarise(Observations = n(), Mean_Incidence = mean(incidence_per_1000), Mean_Temperature = mean(temperature), Mean_Precipitation = mean(precipitation), .groups = "drop") %>% mutate(Month = factor(month, levels = 1:12, labels = month.abb))
county_peak_months <- county_seasonal_summary %>% group_by(county_id, county) %>% slice_max(Mean_Incidence, n = 1, with_ties = TRUE) %>% ungroup() %>% rename(Peak_Month = Month, Peak_Mean_Incidence = Mean_Incidence)
county_seasonal_amplitude <- county_seasonal_summary %>% group_by(county_id, county) %>% summarise(Peak_Incidence = max(Mean_Incidence), Trough_Incidence = min(Mean_Incidence), Seasonal_Amplitude = Peak_Incidence - Trough_Incidence, Peak_To_Trough_Ratio = if_else(Trough_Incidence > 0, Peak_Incidence / Trough_Incidence, NA_real_), .groups = "drop")
print(seasonal_incidence_summary, n = Inf, width = Inf)
print(county_peak_months, n = Inf)
plot_seasonal_incidence <- ggplot(seasonal_incidence_summary, aes(x = month, y = Mean_Incidence)) + geom_ribbon(aes(ymin = Q1_Incidence, ymax = Q3_Incidence), fill = primary_colour, alpha = 0.15) + geom_line(colour = primary_colour, linewidth = 1) + geom_point(colour = primary_colour, size = 2.8) + scale_x_continuous(breaks = 1:12, labels = month.abb) + labs(title = "Seasonal patterns in malaria incidence", subtitle = "Complete calendar years only; shaded area represents the interquartile range", x = "Calendar month", y = "Monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_seasonal_incidence, "08_seasonal_incidence")
plot_seasonal_boxplots <- seasonal_data %>% mutate(Month = factor(month, levels = 1:12, labels = month.abb)) %>% ggplot(aes(x = Month, y = incidence_per_1000)) + geom_boxplot(fill = primary_colour, alpha = 0.65, outlier.alpha = 0.25) + labs(title = "Distribution of malaria incidence by calendar month", x = "Calendar month", y = "Monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_seasonal_boxplots, "09_seasonal_boxplots")
plot_county_seasonal_heatmap <- ggplot(county_seasonal_summary, aes(x = Month, y = reorder(county, Mean_Incidence, FUN = mean), fill = Mean_Incidence)) + geom_tile(colour = "white", linewidth = 0.15) + scale_fill_viridis_c(option = "C") + labs(title = "Seasonal malaria incidence across Kenyan counties", subtitle = "County-specific monthly means across complete years", x = "Calendar month", y = NULL, fill = "Incidence per 1,000", caption = surveillance_caption) + theme_malaria() + theme(panel.grid = element_blank())
save_eda_plot(plot_county_seasonal_heatmap, "10_county_seasonal_heatmap", 13, 13)

## 2.4. Time-Series Decomposition and Autocorrelation ----
expected_dates <- seq(min(monthly_incidence_summary$date), max(monthly_incidence_summary$date), by = "month")
stopifnot(identical(as.Date(monthly_incidence_summary$date), as.Date(expected_dates)))
stopifnot(all(is.finite(monthly_incidence_summary$Mean_Incidence)))
incidence_ts <- ts(monthly_incidence_summary$Mean_Incidence, start = c(year(min(monthly_incidence_summary$date)), month(min(monthly_incidence_summary$date))), frequency = 12)
incidence_stl <- stl(incidence_ts, s.window = "periodic", robust = TRUE)
stl_components <- tibble(Date = monthly_incidence_summary$date, Observed = as.numeric(incidence_ts), Trend = as.numeric(incidence_stl$time.series[, "trend"]), Seasonal = as.numeric(incidence_stl$time.series[, "seasonal"]), Remainder = as.numeric(incidence_stl$time.series[, "remainder"]))
incidence_acf <- acf(incidence_ts, lag.max = 36, plot = FALSE)
acf_summary <- tibble(Lag_Months = round(as.numeric(incidence_acf$lag) * frequency(incidence_ts)), Autocorrelation = as.numeric(incidence_acf$acf))
incidence_pacf <- pacf(incidence_ts, lag.max = 36, plot = FALSE)
pacf_summary <- tibble(Lag_Months = round(as.numeric(incidence_pacf$lag) * frequency(incidence_ts)), Partial_Autocorrelation = as.numeric(incidence_pacf$acf))
remainder_acf <- acf(stl_components$Remainder, lag.max = 36, plot = FALSE)
remainder_acf_summary <- tibble(Lag_Months = as.numeric(remainder_acf$lag), Autocorrelation = as.numeric(remainder_acf$acf))
plot_stl_decomposition <- stl_components %>% pivot_longer(-Date, names_to = "Component", values_to = "Value") %>% mutate(Component = factor(Component, levels = c("Observed", "Trend", "Seasonal", "Remainder"))) %>% ggplot(aes(x = Date, y = Value)) + geom_line(colour = primary_colour, linewidth = 0.55) + facet_wrap(~ Component, ncol = 1, scales = "free_y") + scale_x_date(date_breaks = "2 years", date_labels = "%Y") + labs(title = "Seasonal-trend decomposition of monthly incidence", subtitle = "Robust STL decomposition of the equal-weight county mean", x = "Year", y = "Component value", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_stl_decomposition, "11_stl_decomposition", 12, 10)
plot_acf <- acf_summary %>% filter(Lag_Months > 0) %>% ggplot(aes(x = Lag_Months, y = Autocorrelation)) + geom_hline(yintercept = 0, colour = "grey40") + geom_segment(aes(xend = Lag_Months, yend = 0), colour = primary_colour, linewidth = 0.8) + scale_x_continuous(breaks = seq(0, 36, 3)) + labs(title = "Autocorrelation of monthly malaria incidence", subtitle = "Raw time series; trend and seasonality may influence correlations", x = "Lag in months", y = "Autocorrelation", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_acf, "12_incidence_acf")
plot_pacf <- ggplot(pacf_summary, aes(x = Lag_Months, y = Partial_Autocorrelation)) + geom_hline(yintercept = 0, colour = "grey40") + geom_segment(aes(xend = Lag_Months, yend = 0), colour = primary_colour, linewidth = 0.8) + scale_x_continuous(breaks = seq(0, 36, 3)) + labs(title = "Partial autocorrelation of monthly malaria incidence", x = "Lag in months", y = "Partial autocorrelation", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_pacf, "13_incidence_pacf")
plot_remainder_acf <- remainder_acf_summary %>% filter(Lag_Months > 0) %>% ggplot(aes(x = Lag_Months, y = Autocorrelation)) + geom_hline(yintercept = 0, colour = "grey40") + geom_segment(aes(xend = Lag_Months, yend = 0), colour = primary_colour, linewidth = 0.8) + scale_x_continuous(breaks = seq(0, 36, 3)) + labs(title = "Autocorrelation after seasonal-trend decomposition", subtitle = "Exploratory assessment of remaining temporal dependence", x = "Lag in months", y = "Remainder autocorrelation", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_remainder_acf, "14_remainder_acf")


# 3. Malaria Transmission State Analysis ----
## 3.1. Transmission State Distribution ----
message("Analysing malaria transmission states...")
malaria_county_month <- malaria_county_month %>% mutate(transmission_state_label = factor(transmission_state, levels = 0:3, labels = state_levels, ordered = TRUE))
transmission_state_distribution <- malaria_county_month %>% count(transmission_state_label, name = "Observations", .drop = FALSE) %>% mutate(Percentage = Observations / sum(Observations) * 100)
annual_transmission_states <- malaria_county_month %>% count(year, transmission_state_label, name = "Observations", .drop = FALSE) %>% group_by(year) %>% mutate(Percentage = Observations / sum(Observations) * 100) %>% ungroup()
county_transmission_states <- malaria_county_month %>% count(county_id, county, transmission_state_label, name = "Observations", .drop = FALSE) %>% group_by(county_id, county) %>% mutate(Percentage = Observations / sum(Observations) * 100) %>% ungroup()
monthly_transmission_states <- malaria_county_month %>% count(date, transmission_state_label, name = "Observations", .drop = FALSE) %>% group_by(date) %>% mutate(Percentage = Observations / sum(Observations) * 100) %>% ungroup()
print(transmission_state_distribution)

## 3.2. Transition Probabilities and Persistence ----
transmission_transitions <- malaria_county_month %>% arrange(county_id, date) %>% group_by(county_id) %>% mutate(Previous_State = lag(transmission_state), Previous_Date = lag(date), Consecutive_Month = date == (Previous_Date %m+% months(1))) %>% ungroup() %>% filter(!is.na(Previous_State), Consecutive_Month) %>% mutate(From_State = factor(Previous_State, levels = 0:3, labels = state_levels), To_State = factor(transmission_state, levels = 0:3, labels = state_levels))
transition_counts <- transmission_transitions %>% count(From_State, To_State, name = "Transitions", .drop = FALSE)
transition_probabilities <- transition_counts %>% group_by(From_State) %>% mutate(Total_Origin_Transitions = sum(Transitions), Probability = if_else(Total_Origin_Transitions > 0, Transitions / Total_Origin_Transitions, NA_real_)) %>% ungroup()
transition_probability_matrix <- transition_probabilities %>% select(From_State, To_State, Probability) %>% pivot_wider(names_from = To_State, values_from = Probability)
state_persistence_summary <- transition_probabilities %>% filter(as.character(From_State) == as.character(To_State)) %>% transmute(Transmission_State = From_State, Same_State_Transitions = Transitions, Total_Transitions = Total_Origin_Transitions, Persistence_Probability = Probability)
transition_direction_summary <- transmission_transitions %>% mutate(Direction = case_when(transmission_state > Previous_State ~ "Increasing", transmission_state < Previous_State ~ "Decreasing", TRUE ~ "Unchanged")) %>% count(Direction, name = "Transitions") %>% mutate(Percentage = Transitions / sum(Transitions) * 100)
print(transition_probability_matrix)
print(state_persistence_summary)
print(transition_direction_summary)

## 3.3. Transmission State Visualisations ----
plot_transmission_distribution <- ggplot(transmission_state_distribution, aes(x = transmission_state_label, y = Percentage, fill = transmission_state_label)) + geom_col(width = 0.65) + geom_text(aes(label = sprintf("%.2f%%", Percentage)), vjust = -0.4, size = 3.7) + scale_fill_manual(values = state_colours, drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + labs(title = "Distribution of malaria transmission states", subtitle = "Repository-defined transmission categories", x = "Transmission state", y = "County-month observations (%)", caption = surveillance_caption) + theme_malaria() + theme(legend.position = "none")
save_eda_plot(plot_transmission_distribution, "15_transmission_state_distribution")
plot_annual_transmission_states <- ggplot(annual_transmission_states, aes(x = factor(year), y = Percentage, fill = transmission_state_label)) + geom_col(width = 0.8) + scale_fill_manual(values = state_colours, drop = FALSE) + labs(title = "Annual distribution of malaria transmission states", subtitle = "Proportion of observed county-month records; 2015 is partial", x = "Year", y = "County-month observations (%)", fill = "Transmission state", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_annual_transmission_states, "16_annual_transmission_states", 12, 6)
plot_county_transmission_states <- ggplot(county_transmission_states, aes(x = county, y = Percentage, fill = transmission_state_label)) + geom_col(width = 0.8) + coord_flip() + scale_fill_manual(values = state_colours, drop = FALSE) + labs(title = "Transmission state profiles by county", x = NULL, y = "Observed months (%)", fill = "Transmission state", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_county_transmission_states, "17_county_transmission_states", 12, 13)
plot_transmission_heatmap <- ggplot(malaria_county_month, aes(x = date, y = county, fill = transmission_state_label)) + geom_tile(width = 28) + scale_fill_manual(values = state_colours, drop = FALSE) + scale_x_date(date_breaks = "1 year", date_labels = "%Y") + labs(title = "Spatiotemporal distribution of transmission states", subtitle = "County-month classifications across the observed period", x = "Year", y = NULL, fill = "Transmission state", caption = surveillance_caption) + theme_malaria() + theme(panel.grid = element_blank())
save_eda_plot(plot_transmission_heatmap, "18_transmission_state_heatmap", 16, 13)
plot_transition_probabilities <- ggplot(transition_probabilities, aes(x = To_State, y = From_State, fill = Probability)) + geom_tile(colour = "white", linewidth = 1) + geom_text(aes(label = if_else(is.na(Probability), "NA", sprintf("%.1f%%", Probability * 100)), colour = Probability > 0.5), size = 4, show.legend = FALSE) + scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "#17324D"), na.value = "#17324D") + scale_fill_gradient(low = "#F0F5F7", high = primary_colour, limits = c(0, 1), labels = label_percent()) + labs(title = "Empirical malaria transmission state transitions", subtitle = "Observed consecutive-month transitions, pooled across counties", x = "Current month state", y = "Previous month state", fill = "Probability", caption = "Descriptive transition frequencies; not a fitted Markov model.") + theme_malaria() + theme(panel.grid = element_blank())
save_eda_plot(plot_transition_probabilities, "19_transition_probability_heatmap", 9, 7)


# 4. Climatic and Environmental Analysis ----
## 4.1. Environmental Characteristics and Associations ----
message("Analysing climatic and environmental associations...")
environmental_predictors <- c("temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density")
environmental_descriptive_statistics <- describe_numeric(malaria_county_month, environmental_predictors, "Surveillance environmental predictors")
environmental_correlations <- map_dfr(environmental_predictors, function(variable) {
  x <- malaria_county_month[[variable]]
  y <- malaria_county_month$incidence_per_1000
  tibble(Variable = variable, Valid_Pairs = sum(is.finite(x) & is.finite(y)), Pearson_Correlation = safe_correlation(x, y, "pearson"), Spearman_Correlation = safe_correlation(x, y, "spearman"))
})
county_environment_means <- malaria_county_month %>% group_by(county_id) %>% summarise(across(all_of(c(environmental_predictors, "incidence_per_1000")), safe_mean), .groups = "drop")
between_county_correlations <- map_dfr(environmental_predictors, function(variable) {
  x <- county_environment_means[[variable]]
  y <- county_environment_means$incidence_per_1000
  tibble(Variable = variable, Counties = nrow(county_environment_means), Valid_Pairs = sum(is.finite(x) & is.finite(y)), Pearson_Correlation = safe_correlation(x, y, "pearson"), Spearman_Correlation = safe_correlation(x, y, "spearman"))
})
within_county_data <- malaria_county_month %>% group_by(county_id) %>% mutate(across(all_of(c(environmental_predictors, "incidence_per_1000")), ~ .x - safe_mean(.x), .names = "{.col}_centred")) %>% ungroup()
within_county_correlations <- map_dfr(environmental_predictors, function(variable) {
  x <- within_county_data[[paste0(variable, "_centred")]]
  y <- within_county_data$incidence_per_1000_centred
  tibble(Variable = variable, Valid_Pairs = sum(is.finite(x) & is.finite(y)), Pearson_Correlation = safe_correlation(x, y, "pearson"), Spearman_Correlation = safe_correlation(x, y, "spearman"))
})
correlation_comparison <- bind_rows(environmental_correlations %>% mutate(Analysis = "Pooled county-month"), between_county_correlations %>% mutate(Analysis = "Between counties"), within_county_correlations %>% mutate(Analysis = "Within-county centred"))
print(correlation_comparison, n = Inf)
plot_environmental_distributions <- malaria_county_month %>% select(all_of(environmental_predictors)) %>% pivot_longer(everything(), names_to = "Variable", values_to = "Value") %>% ggplot(aes(x = Value)) + geom_histogram(bins = 30, fill = primary_colour, colour = "white") + facet_wrap(~ Variable, scales = "free", ncol = 2) + labs(title = "Distributions of environmental and intervention variables", subtitle = "County-month records; variables have different measurement units", x = "Observed value", y = "Frequency", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_environmental_distributions, "20_environmental_distributions", 12, 10)
plot_environmental_associations <- malaria_county_month %>% select(incidence_per_1000, all_of(environmental_predictors)) %>% pivot_longer(-incidence_per_1000, names_to = "Predictor", values_to = "Value") %>% ggplot(aes(x = Value, y = incidence_per_1000)) + geom_point(colour = primary_colour, alpha = 0.12, size = 0.8) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = secondary_colour, linewidth = 0.8) + facet_wrap(~ Predictor, scales = "free_x", ncol = 2) + labs(title = "Exploratory environmental associations with malaria incidence", subtitle = "Pooled descriptive relationships; not adjusted or causal effects", x = "Predictor value", y = "Monthly incidence per 1,000", caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_environmental_associations, "21_environmental_associations", 12, 11)
plot_correlation_comparison <- ggplot(correlation_comparison, aes(x = Variable, y = Spearman_Correlation, fill = Analysis)) + geom_hline(yintercept = 0, colour = "grey50") + geom_col(position = position_dodge(width = 0.8), width = 0.7, na.rm = TRUE) + coord_flip() + scale_fill_manual(values = c("Pooled county-month" = "#176B87", "Between counties" = "#C96A35", "Within-county centred" = "#43936C")) + labs(title = "Environmental associations at different analytical levels", subtitle = "Within-county centring does not remove temporal confounding", x = NULL, y = "Spearman correlation", fill = NULL, caption = surveillance_caption) + theme_malaria()
save_eda_plot(plot_correlation_comparison, "22_correlation_comparison", 11, 7)

## 4.2. Lagged Environmental Associations ----
lag_predictors <- c("temperature", "precipitation", "ndvi", "itn_coverage")
lag_analysis_data <- malaria_county_month %>% arrange(county_id, date) %>% group_by(county_id)
for (variable in lag_predictors) {
  for (k in 0:maximum_lag) {
    lag_name <- paste0(variable, "_eda_lag", k)
    lag_analysis_data <- lag_analysis_data %>% mutate(!!lag_name := dplyr::lag(.data[[variable]], n = k))
  }
}
lag_analysis_data <- ungroup(lag_analysis_data)
lagged_environmental_correlations <- map_dfr(lag_predictors, function(variable) {
  map_dfr(0:maximum_lag, function(k) {
    x <- lag_analysis_data[[paste0(variable, "_eda_lag", k)]]
    y <- lag_analysis_data$incidence_per_1000
    tibble(Variable = variable, Lag_Months = k, Valid_Pairs = sum(is.finite(x) & is.finite(y)), Pearson_Correlation = safe_correlation(x, y, "pearson"), Spearman_Correlation = safe_correlation(x, y, "spearman"))
  })
})
within_county_lag_correlations <- map_dfr(lag_predictors, function(variable) {
  map_dfr(0:maximum_lag, function(k) {
    lag_name <- paste0(variable, "_eda_lag", k)
    centred_data <- lag_analysis_data %>% filter(is.finite(.data[[lag_name]]), is.finite(incidence_per_1000)) %>% group_by(county_id) %>% mutate(X = .data[[lag_name]] - mean(.data[[lag_name]]), Y = incidence_per_1000 - mean(incidence_per_1000)) %>% ungroup()
    tibble(Variable = variable, Lag_Months = k, Valid_Pairs = nrow(centred_data), Pearson_Correlation = safe_correlation(centred_data$X, centred_data$Y, "pearson"), Spearman_Correlation = safe_correlation(centred_data$X, centred_data$Y, "spearman"))
  })
})
strongest_lag_associations <- within_county_lag_correlations %>% filter(is.finite(Spearman_Correlation)) %>% group_by(Variable) %>% slice_max(abs(Spearman_Correlation), n = 1, with_ties = TRUE) %>% ungroup()
print(lagged_environmental_correlations, n = Inf)
print(strongest_lag_associations)
plot_lagged_correlations <- bind_rows(lagged_environmental_correlations %>% mutate(Analysis = "Pooled"), within_county_lag_correlations %>% mutate(Analysis = "Within-county centred")) %>% ggplot(aes(x = Lag_Months, y = Spearman_Correlation, colour = Analysis)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.8) + geom_point(size = 2.5) + facet_wrap(~ Variable, ncol = 2) + scale_colour_manual(values = c("Pooled" = primary_colour, "Within-county centred" = secondary_colour)) + scale_x_continuous(breaks = 0:maximum_lag) + labs(title = "Lagged environmental associations with malaria incidence", subtitle = "Positive lags represent predictor measurements preceding the outcome month", x = "Predictor lag in months", y = "Spearman correlation", colour = NULL, caption = "Exploratory associations; lag selection for prediction must use training data only.") + theme_malaria()
save_eda_plot(plot_lagged_correlations, "23_lagged_environmental_correlations", 12, 8)

## 4.3. Predictor Correlation Analysis ----
correlation_variables <- c("incidence_per_1000", environmental_predictors)
surveillance_correlation_data <- malaria_county_month %>% select(all_of(correlation_variables))
surveillance_correlation_matrix <- cor(surveillance_correlation_data, use = "pairwise.complete.obs", method = "spearman")
surveillance_correlation_long <- as.data.frame(as.table(surveillance_correlation_matrix)) %>% as_tibble() %>% rename(Variable_1 = Var1, Variable_2 = Var2, Correlation = Freq)
high_surveillance_correlations <- surveillance_correlation_long %>% filter(as.character(Variable_1) < as.character(Variable_2), !Variable_1 %in% "incidence_per_1000", !Variable_2 %in% "incidence_per_1000", abs(Correlation) >= high_correlation_threshold) %>% arrange(desc(abs(Correlation)))
print(high_surveillance_correlations, n = Inf)
plot_surveillance_correlation <- ggplot(surveillance_correlation_long, aes(x = Variable_1, y = Variable_2, fill = Correlation)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", Correlation)), size = 3.2, na.rm = TRUE) + scale_fill_gradient2(low = "#B23A48", mid = "white", high = "#176B87", midpoint = 0, limits = c(-1, 1), na.value = "grey85") + labs(title = "Surveillance variable correlation matrix", subtitle = "Pairwise Spearman correlations", x = NULL, y = NULL, fill = "Correlation", caption = surveillance_caption) + theme_malaria() + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
save_eda_plot(plot_surveillance_correlation, "24_surveillance_correlation_heatmap", 10, 9)


# 5. Survey-Based Malaria Risk Analysis ----
## 5.1. Diagnostic Eligibility and Malaria Positivity ----
message("Conducting exploratory survey-based malaria risk analysis...")
stopifnot(all(na.omit(malaria_risk_analysis$malaria_microscopy) %in% 0:1))
stopifnot(all(na.omit(malaria_risk_analysis$malaria_rdt) %in% 0:1))
eligibility_review_summary <- malaria_risk_analysis %>% mutate(Eligibility_Status = case_when(candidate_eligible %in% TRUE ~ "Candidate eligible", candidate_eligible %in% FALSE ~ "Outside candidate eligibility", TRUE ~ "Unknown eligibility")) %>% group_by(Eligibility_Status) %>% summarise(Records = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), Valid_Either_Test = sum(!is.na(malaria_microscopy) | !is.na(malaria_rdt)), .groups = "drop")
eligibility_discrepancies <- malaria_risk_analysis %>% filter(!candidate_eligible %in% TRUE, !is.na(malaria_microscopy) | !is.na(malaria_rdt)) %>% mutate(Age_Category = case_when(age_years %in% 0:4 ~ "0-4 years", age_years %in% 5:9 ~ "5-9 years", age_years %in% 10:14 ~ "10-14 years", age_years >= 15 & age_years <= 95 ~ "15 years or older", TRUE ~ "Unknown or special code")) %>% group_by(Age_Category) %>% summarise(Records = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), .groups = "drop")
kmis_eda_population <- malaria_risk_analysis %>% filter(candidate_eligible %in% TRUE)
stopifnot(nrow(kmis_eda_population) > 0L)
kmis_diagnostic_long <- kmis_eda_population %>% select(any_of(c("cluster_id", "age_group_candidate", "age_years", "hv104", "hv025", "hv270", "hv024", "malaria_microscopy", "malaria_rdt"))) %>% pivot_longer(c(malaria_microscopy, malaria_rdt), names_to = "Diagnostic_Method", values_to = "Result") %>% mutate(Diagnostic_Method = recode(Diagnostic_Method, malaria_microscopy = "Microscopy", malaria_rdt = "RDT"))
diagnostic_positivity_summary <- kmis_diagnostic_long %>% group_by(Diagnostic_Method) %>% summarise(Candidate_Records = n(), Valid_Results = sum(!is.na(Result)), Missing_Results = sum(is.na(Result)), Positive_Results = sum(Result == 1, na.rm = TRUE), Negative_Results = sum(Result == 0, na.rm = TRUE), Positivity_Percentage = if_else(Valid_Results > 0, Positive_Results / Valid_Results * 100, NA_real_), .groups = "drop")
age_diagnostic_summary <- kmis_diagnostic_long %>% mutate(Age_Group = str_replace_all(as.character(age_group_candidate), "[\u2013\u2014]", "-"), Age_Group = factor(Age_Group, levels = c("6-59 months", "5-9 years", "10-14 years"))) %>% group_by(Age_Group, Diagnostic_Method) %>% summarise(Candidate_Records = n(), Valid_Results = sum(!is.na(Result)), Positive_Results = sum(Result == 1, na.rm = TRUE), Positivity_Percentage = if_else(Valid_Results > 0, Positive_Results / Valid_Results * 100, NA_real_), .groups = "drop")
if (anyNA(age_diagnostic_summary$Age_Group)) warning("Some candidate age-group labels require reconciliation.")
print(eligibility_review_summary)
print(eligibility_discrepancies)
print(diagnostic_positivity_summary)
print(age_diagnostic_summary)
plot_age_positivity <- ggplot(age_diagnostic_summary, aes(x = Age_Group, y = Positivity_Percentage, fill = Diagnostic_Method)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + geom_text(aes(label = sprintf("%.1f%%", Positivity_Percentage)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3.3) + scale_fill_manual(values = diagnostic_colours) + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + labs(title = "Malaria diagnostic positivity by age group", subtitle = "Candidate eligible children with valid diagnostic results", x = "Age group", y = "Unweighted positivity (%)", fill = "Diagnostic method", caption = survey_caption) + theme_malaria()
save_eda_plot(plot_age_positivity, "25_malaria_positivity_by_age")

## 5.2. Diagnostic Agreement ----
paired_diagnostics <- kmis_eda_population %>% filter(!is.na(malaria_microscopy), !is.na(malaria_rdt))
diagnostic_agreement_table <- paired_diagnostics %>% mutate(Microscopy = factor(malaria_microscopy, levels = 0:1, labels = c("Negative", "Positive")), RDT = factor(malaria_rdt, levels = 0:1, labels = c("Negative", "Positive"))) %>% count(Microscopy, RDT, name = "Observations", .drop = FALSE)
paired_n <- nrow(paired_diagnostics)
observed_agreement <- if (paired_n > 0) mean(paired_diagnostics$malaria_microscopy == paired_diagnostics$malaria_rdt) else NA_real_
microscopy_positive_fraction <- safe_mean(paired_diagnostics$malaria_microscopy)
rdt_positive_fraction <- safe_mean(paired_diagnostics$malaria_rdt)
expected_agreement <- microscopy_positive_fraction * rdt_positive_fraction + (1 - microscopy_positive_fraction) * (1 - rdt_positive_fraction)
cohen_kappa <- if (is.finite(expected_agreement) && expected_agreement < 1) (observed_agreement - expected_agreement) / (1 - expected_agreement) else NA_real_
diagnostic_agreement_summary <- tibble(Paired_Results = paired_n, Observed_Agreement = observed_agreement, Expected_Agreement = expected_agreement, Cohen_Kappa = cohen_kappa)
print(diagnostic_agreement_table)
print(diagnostic_agreement_summary)
plot_diagnostic_agreement <- ggplot(diagnostic_agreement_table, aes(x = RDT, y = Microscopy, fill = Observations)) + geom_tile(colour = "white", linewidth = 1) + geom_text(aes(label = comma(Observations)), size = 5) + scale_fill_gradient(low = "#F0F5F7", high = "#7FB3C8") + labs(title = "Agreement between malaria microscopy and RDT results", subtitle = "Children with both valid diagnostic results", x = "RDT result", y = "Microscopy result", fill = "Records", caption = "Unweighted agreement; neither diagnostic method is assumed to be a perfect reference standard.") + theme_malaria() + theme(panel.grid = element_blank())
save_eda_plot(plot_diagnostic_agreement, "26_diagnostic_agreement", 8, 7)

## 5.3. Demographic, Socioeconomic and Household Characteristics ----
categorical_risk_factors <- c(hv104 = "Sex", hv025 = "Place of residence", hv270 = "Household wealth quintile", hv024 = "Survey region")
available_categorical_factors <- categorical_risk_factors[names(categorical_risk_factors) %in% names(kmis_eda_population)]
risk_factor_value_dictionary <- map_dfr(names(available_categorical_factors), function(variable) {
  x <- kmis_eda_population[[variable]]
  labels <- attr(x, "labels")
  if (is.null(labels)) return(tibble(Variable = variable, Description = get_label(x), Code = NA_real_, Value_Label = NA_character_))
  tibble(Variable = variable, Description = get_label(x), Code = as.numeric(labels), Value_Label = names(labels))
})
summarise_categorical_positivity <- function(data, variable, variable_label) {
  data %>% mutate(Category = to_label(.data[[variable]])) %>% filter(!is.na(Category)) %>% select(Category, malaria_microscopy, malaria_rdt) %>% pivot_longer(c(malaria_microscopy, malaria_rdt), names_to = "Diagnostic_Method", values_to = "Result") %>% mutate(Diagnostic_Method = recode(Diagnostic_Method, malaria_microscopy = "Microscopy", malaria_rdt = "RDT")) %>% group_by(Category, Diagnostic_Method) %>% summarise(Candidate_Records = n(), Valid_Results = sum(!is.na(Result)), Positive_Results = sum(Result == 1, na.rm = TRUE), Positivity_Percentage = if_else(Valid_Results > 0, Positive_Results / Valid_Results * 100, NA_real_), .groups = "drop") %>% mutate(Variable = variable, Risk_Factor = variable_label, .before = 1)
}
categorical_risk_summary <- imap_dfr(available_categorical_factors, ~ summarise_categorical_positivity(kmis_eda_population, .y, .x))
if (nrow(categorical_risk_summary) > 0) {
  categorical_risk_summary <- categorical_risk_summary %>% mutate(Small_Group = Valid_Results < minimum_group_size)
  print(categorical_risk_summary, n = Inf, width = Inf)
  demographic_plot_data <- categorical_risk_summary %>% filter(Variable %in% c("hv104", "hv025", "hv270"), !Small_Group)
  if (nrow(demographic_plot_data) > 0) {
    plot_demographic_positivity <- ggplot(demographic_plot_data, aes(x = Category, y = Positivity_Percentage, fill = Diagnostic_Method)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + facet_wrap(~ Risk_Factor, scales = "free_x", ncol = 1) + scale_fill_manual(values = diagnostic_colours) + labs(title = "Malaria positivity by demographic and socioeconomic characteristics", subtitle = "Exploratory groups with at least 30 valid diagnostic results", x = NULL, y = "Unweighted positivity (%)", fill = "Diagnostic method", caption = survey_caption) + theme_malaria() + theme(axis.text.x = element_text(angle = 15, hjust = 1))
    save_eda_plot(plot_demographic_positivity, "27_demographic_socioeconomic_positivity", 12, 11)
  }
  region_plot_data <- categorical_risk_summary %>% filter(Variable == "hv024", !Small_Group)
  if (nrow(region_plot_data) > 0) {
    plot_region_positivity <- ggplot(region_plot_data, aes(x = Category, y = Positivity_Percentage, fill = Diagnostic_Method)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + coord_flip() + scale_fill_manual(values = diagnostic_colours) + labs(title = "Exploratory malaria positivity by survey region", subtitle = "Survey-defined categories; not representative county estimates", x = NULL, y = "Unweighted positivity (%)", fill = "Diagnostic method", caption = survey_caption) + theme_malaria()
    save_eda_plot(plot_region_positivity, "28_survey_region_positivity", 11, 9)
  }
}
household_eda_datasets <- list(DHS_2022 = dhs_household, KMIS_2020 = kmis_household)
household_characteristics <- c(hv025 = "Residence", hv270 = "Wealth quintile", hv201 = "Drinking water source", hv205 = "Toilet facility", hv206 = "Electricity", hv213 = "Floor material", hv226 = "Cooking fuel")
summarise_household_characteristics <- function(data, survey_name) {
  available <- household_characteristics[names(household_characteristics) %in% names(data)]
  imap_dfr(available, function(description, variable) {
    data %>% transmute(Category = to_label(.data[[variable]])) %>% count(Category, name = "Households") %>% mutate(Survey = survey_name, Variable = variable, Characteristic = description, Percentage = Households / sum(Households) * 100, .before = 1)
  })
}
household_characteristic_summary <- imap_dfr(household_eda_datasets, summarise_household_characteristics)
if (nrow(household_characteristic_summary) > 0 && any(household_characteristic_summary$Variable == "hv270")) {
  plot_household_wealth <- household_characteristic_summary %>% filter(Variable == "hv270", !is.na(Category)) %>% ggplot(aes(x = Category, y = Percentage, fill = Survey)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + scale_fill_manual(values = c(DHS_2022 = primary_colour, KMIS_2020 = secondary_colour)) + labs(title = "Household wealth distribution in DHS and KMIS", subtitle = "Unweighted sample composition; survey-specific relative wealth categories", x = "Wealth quintile", y = "Households (%)", fill = "Survey", caption = "Sources: Kenya DHS 2022 and Kenya MIS 2020. Not a population wealth trend.") + theme_malaria()
  save_eda_plot(plot_household_wealth, "29_household_wealth_distribution")
}

## 5.4. Intervention and Environmental Risk Factors ----
itn_eda_datasets <- list(DHS_2022 = dhs_itn_members, KMIS_2020 = kmis_itn_members)
itn_variable_dictionary <- imap_dfr(itn_eda_datasets, function(data, survey_name) {
  variables <- names(data)[str_detect(names(data), "^hml")]
  tibble(Survey = rep(survey_name, length(variables)), Variable = variables, Label = map_chr(data[variables], get_label), Observations = rep(nrow(data), length(variables)), Non_Missing = map_int(data[variables], ~ sum(!is.na(.x))), Missing_Percentage = map_dbl(data[variables], ~ mean(is.na(.x)) * 100))
})
itn_value_dictionary <- imap_dfr(itn_eda_datasets, function(data, survey_name) {
  variables <- names(data)[str_detect(names(data), "^hml")]
  map_dfr(variables, function(variable) {
    labels <- attr(data[[variable]], "labels")
    if (is.null(labels)) return(tibble(Survey = survey_name, Variable = variable, Code = NA_real_, Value_Label = NA_character_))
    tibble(Survey = survey_name, Variable = variable, Code = as.numeric(labels), Value_Label = names(labels))
  })
})
if (nrow(itn_variable_dictionary) > 0) {
  plot_itn_availability <- ggplot(itn_variable_dictionary, aes(x = Variable, y = 100 - Missing_Percentage, fill = Survey)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + coord_flip() + scale_fill_manual(values = c(DHS_2022 = primary_colour, KMIS_2020 = secondary_colour)) + labs(title = "Availability of malaria-related survey variables", subtitle = "Non-missing responses do not necessarily indicate intervention eligibility", x = "Survey variable", y = "Non-missing records (%)", fill = "Survey", caption = "ITN ownership, access and use indicators will be calculated in Script 05.") + theme_malaria()
  save_eda_plot(plot_itn_availability, "30_itn_variable_availability", 10, 8)
}
survey_environmental_candidates <- c("Elevation", "Rainfall_2020", "Precipitation_2020", "Mean_Temperature_2020", "Maximum_Temperature_2020", "Minimum_Temperature_2020", "Enhanced_Vegetation_Index_2020", "UN_Population_Density_2020", "Aridity_2020", "Wet_Days_2020", "Drought_Episodes", "Global_Human_Footprint", "Nightlights_Composite", "Travel_Times")
normalise_variable_name <- function(x) str_replace_all(str_to_lower(x), "[^a-z0-9]", "")
environmental_matches <- match(normalise_variable_name(survey_environmental_candidates), normalise_variable_name(names(kmis_eda_population)))
survey_environmental_availability <- tibble(Variable = survey_environmental_candidates, Matched_Variable = names(kmis_eda_population)[environmental_matches], Available = !is.na(environmental_matches), Reference_Year = str_extract(survey_environmental_candidates, "(?:19|20)[0-9]{2}$"))
available_survey_environment <- unique(na.omit(survey_environmental_availability$Matched_Variable))
kmis_cluster_environment_eda <- kmis_eda_population %>% select(cluster_id, all_of(available_survey_environment)) %>% distinct()
stopifnot(!anyDuplicated(kmis_cluster_environment_eda$cluster_id))
survey_environmental_statistics <- describe_numeric(kmis_cluster_environment_eda, available_survey_environment, "KMIS candidate population clusters")
survey_environmental_missingness <- assess_missingness(kmis_cluster_environment_eda, "KMIS candidate population clusters")
environmental_outcome_summary <- map_dfr(available_survey_environment, function(variable) {
  kmis_eda_population %>% transmute(Value = to_numeric(.data[[variable]]), malaria_microscopy, malaria_rdt) %>% pivot_longer(c(malaria_microscopy, malaria_rdt), names_to = "Diagnostic_Method", values_to = "Result") %>% filter(!is.na(Result), is.finite(Value)) %>% group_by(Diagnostic_Method, Result) %>% summarise(Records = n(), Mean = mean(Value), Median = median(Value), SD = sd(Value), Q1 = quantile(Value, 0.25), Q3 = quantile(Value, 0.75), .groups = "drop") %>% mutate(Variable = variable, Diagnostic_Method = recode(Diagnostic_Method, malaria_microscopy = "Microscopy", malaria_rdt = "RDT"), Result = factor(Result, levels = 0:1, labels = c("Negative", "Positive")), .before = 1)
})
selected_environmental_plots <- survey_environmental_availability %>% filter(Available, Variable %in% c("Elevation", "Rainfall_2020", "Mean_Temperature_2020", "Enhanced_Vegetation_Index_2020", "UN_Population_Density_2020", "Aridity_2020")) %>% pull(Matched_Variable) %>% unique()
if (length(selected_environmental_plots) > 0) {
  plot_environmental_outcomes <- kmis_eda_population %>% filter(!is.na(malaria_microscopy)) %>% select(malaria_microscopy, all_of(selected_environmental_plots)) %>% mutate(across(all_of(selected_environmental_plots), to_numeric)) %>% pivot_longer(-malaria_microscopy, names_to = "Variable", values_to = "Value") %>% mutate(Result = factor(malaria_microscopy, levels = 0:1, labels = c("Negative", "Positive"))) %>% ggplot(aes(x = Result, y = Value, fill = Result)) + geom_boxplot(alpha = 0.7, outlier.alpha = 0.15, na.rm = TRUE) + facet_wrap(~ Variable, scales = "free_y", ncol = 2) + scale_fill_manual(values = c(Negative = primary_colour, Positive = secondary_colour)) + labs(title = "Environmental characteristics by microscopy result", subtitle = "Individual records linked to cluster-level covariates; unadjusted comparisons", x = "Microscopy result", y = "Environmental covariate value", caption = survey_caption) + theme_malaria() + theme(legend.position = "none")
  save_eda_plot(plot_environmental_outcomes, "31_survey_environmental_outcomes", 12, 10)
}
cluster_numeric_data <- kmis_cluster_environment_eda %>% select(all_of(available_survey_environment)) %>% mutate(across(everything(), to_numeric))
usable_environmental_variables <- names(cluster_numeric_data)[map_lgl(cluster_numeric_data, ~ sum(is.finite(.x)) >= 3L && n_distinct(.x[is.finite(.x)]) > 1L)]
survey_environmental_correlation_long <- tibble(Variable_1 = character(), Variable_2 = character(), Correlation = double())
high_survey_environmental_correlations <- survey_environmental_correlation_long
if (length(usable_environmental_variables) >= 2L) {
  survey_environmental_correlation_matrix <- cor(cluster_numeric_data[usable_environmental_variables], method = "spearman", use = "pairwise.complete.obs")
  survey_environmental_correlation_long <- as.data.frame(as.table(survey_environmental_correlation_matrix)) %>% as_tibble() %>% rename(Variable_1 = Var1, Variable_2 = Var2, Correlation = Freq)
  high_survey_environmental_correlations <- survey_environmental_correlation_long %>% filter(as.character(Variable_1) < as.character(Variable_2), abs(Correlation) >= high_correlation_threshold) %>% arrange(desc(abs(Correlation)))
  plot_survey_environmental_correlation <- ggplot(survey_environmental_correlation_long, aes(x = Variable_1, y = Variable_2, fill = Correlation)) + geom_tile(colour = "white", linewidth = 0.3) + geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.7, na.rm = TRUE) + scale_fill_gradient2(low = "#B23A48", mid = "white", high = primary_colour, midpoint = 0, limits = c(-1, 1), na.value = "grey85") + labs(title = "Correlation structure of KMIS environmental covariates", subtitle = "One observation per represented survey cluster", x = NULL, y = NULL, fill = "Spearman correlation", caption = "Covariate reference periods and units require verification before modelling.") + theme_malaria() + theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
  save_eda_plot(plot_survey_environmental_correlation, "32_survey_environmental_correlation", 14, 12)
} else {
  warning("Fewer than two usable environmental covariates were identified.")
}
print(survey_environmental_availability, n = Inf)
print(high_survey_environmental_correlations, n = Inf)


# 6. Exploratory Spatial Epidemiology ----
## 6.1. Spatial Data Integration ----
message("Generating exploratory spatial epidemiological maps...")
county_eda_spatial <- kenya_counties_clean %>% left_join(county_epidemiological_summary %>% select(-county), by = "county_id", relationship = "one-to-one")
stopifnot(nrow(county_eda_spatial) == 47L)
stopifnot(!anyNA(county_eda_spatial$Mean_Incidence))
county_high_state_summary <- malaria_county_month %>% group_by(county_id, county) %>% summarise(Observed_Months = n(), High_State_Months = sum(transmission_state == 2), Epidemic_State_Months = sum(transmission_state == 3), High_Or_Epidemic_Months = sum(transmission_state %in% c(2, 3)), High_Or_Epidemic_Percentage = High_Or_Epidemic_Months / Observed_Months * 100, .groups = "drop")
county_high_state_spatial <- kenya_counties_clean %>% left_join(county_high_state_summary %>% select(-county), by = "county_id", relationship = "one-to-one")
stopifnot(!anyNA(county_high_state_spatial$High_Or_Epidemic_Percentage))

## 6.2. County-Level Epidemiological Maps ----
plot_county_incidence_map <- ggplot(county_eda_spatial) + geom_sf(aes(fill = Mean_Incidence), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "C", direction = -1) + labs(title = "Mean monthly malaria incidence across Kenya", subtitle = "March 2015 to December 2025", fill = "Incidence per 1,000", caption = surveillance_caption) + theme_malaria() + map_theme
save_eda_plot(plot_county_incidence_map, "33_county_mean_incidence_map", 9, 10)
plot_county_maximum_map <- ggplot(county_eda_spatial) + geom_sf(aes(fill = Maximum_Incidence), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "C", direction = -1) + labs(title = "Maximum observed monthly malaria incidence", subtitle = "Highest recorded monthly incidence within each county", fill = "Incidence per 1,000", caption = surveillance_caption) + theme_malaria() + map_theme
save_eda_plot(plot_county_maximum_map, "34_county_maximum_incidence_map", 9, 10)
plot_county_variability_map <- ggplot(county_eda_spatial) + geom_sf(aes(fill = Coefficient_Of_Variation), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "B", direction = -1) + labs(title = "Relative temporal variability in malaria incidence", subtitle = "County-specific coefficient of variation", fill = "Coefficient of variation (%)", caption = surveillance_caption) + theme_malaria() + map_theme
save_eda_plot(plot_county_variability_map, "35_county_incidence_variability_map", 9, 10)
plot_county_itn_map <- ggplot(county_eda_spatial) + geom_sf(aes(fill = Mean_ITN_Coverage), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "D", labels = label_percent(), limits = c(0, 1)) + labs(title = "Mean estimated ITN access across Kenyan counties", subtitle = "Repository-reported coverage averaged over observed months", fill = "ITN coverage", caption = surveillance_caption) + theme_malaria() + map_theme
save_eda_plot(plot_county_itn_map, "36_county_itn_coverage_map", 9, 10)
plot_high_state_map <- ggplot(county_high_state_spatial) + geom_sf(aes(fill = High_Or_Epidemic_Percentage), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "C", direction = -1) + labs(title = "Frequency of high or epidemic transmission classifications", subtitle = "Percentage of observed months within each county", fill = "Observed months (%)", caption = "Repository-defined categories; not independently verified epidemic declarations.") + theme_malaria() + map_theme
save_eda_plot(plot_high_state_map, "37_high_transmission_frequency_map", 9, 10)

## 6.3. Temporal Comparison of Spatial Patterns ----
selected_map_years <- intersect(c(2016, 2019, 2022, 2025), complete_years)
stopifnot(length(selected_map_years) > 0L)
county_annual_spatial <- do.call(rbind, map(selected_map_years, function(selected_year) {
  annual_data <- county_annual_incidence %>% filter(year == selected_year) %>% select(county_id, year, Mean_Monthly_Incidence)
  kenya_counties_clean %>% left_join(annual_data, by = "county_id", relationship = "one-to-one")
}))
stopifnot(inherits(county_annual_spatial, "sf"))
stopifnot(nrow(county_annual_spatial) == 47L * length(selected_map_years))
stopifnot(!anyNA(county_annual_spatial$Mean_Monthly_Incidence))
plot_annual_incidence_maps <- ggplot(county_annual_spatial) + geom_sf(aes(fill = Mean_Monthly_Incidence), colour = "white", linewidth = 0.2) + facet_wrap(~ year, ncol = 2) + scale_fill_viridis_c(option = "C", direction = -1) + labs(title = "Changes in county-level malaria incidence", subtitle = "Selected complete years using a common colour scale", fill = "Incidence per 1,000", caption = surveillance_caption) + theme_malaria() + map_theme
save_eda_plot(plot_annual_incidence_maps, "38_comparative_annual_incidence_maps", 12, 13)


# 7. Data Quality and Modelling Readiness ----
## 7.1. Missing Data Assessment ----
message("Assessing missing data and modelling readiness...")
surveillance_missingness <- assess_missingness(malaria_county_month, "County-month surveillance")
survey_risk_missingness <- assess_missingness(malaria_risk_analysis, "Integrated KMIS risk dataset")
candidate_population_missingness <- assess_missingness(kmis_eda_population, "KMIS candidate eligible population")
eda_missingness_inventory <- bind_rows(surveillance_missingness, survey_risk_missingness, candidate_population_missingness, survey_environmental_missingness)
completely_missing_variables <- eda_missingness_inventory %>% filter(Missing_Percentage == 100)
high_missingness_variables <- eda_missingness_inventory %>% filter(Missing_Percentage >= 30, Missing_Percentage < 100) %>% arrange(Dataset, desc(Missing_Percentage))
plot_risk_missingness <- candidate_population_missingness %>% filter(Missing_Count > 0) %>% slice_max(Missing_Percentage, n = 25, with_ties = FALSE) %>% ggplot(aes(x = reorder(Variable, Missing_Percentage), y = Missing_Percentage)) + geom_col(fill = secondary_colour) + coord_flip() + scale_y_continuous(limits = c(0, 100)) + labs(title = "Variables with the highest missingness in the KMIS candidate population", subtitle = "Missingness includes structural skips and unavailable measurements", x = NULL, y = "Missing observations (%)", caption = "No automatic deletion or imputation has been performed.") + theme_malaria()
save_eda_plot(plot_risk_missingness, "39_survey_risk_missingness", 11, 10)
if (length(available_survey_environment) > 0) {
  plot_environmental_missingness <- survey_environmental_missingness %>% filter(Variable != "cluster_id") %>% ggplot(aes(x = reorder(Variable, Missing_Percentage), y = Missing_Percentage)) + geom_col(fill = secondary_colour) + coord_flip() + scale_y_continuous(limits = c(0, 100)) + labs(title = "Missing environmental covariates across KMIS clusters", subtitle = "One record per represented cluster", x = NULL, y = "Missing clusters (%)", caption = "Missing covariate values require source-specific investigation.") + theme_malaria()
  save_eda_plot(plot_environmental_missingness, "40_environmental_missingness", 11, 8)
}

## 7.2. Class Imbalance and Candidate Predictors ----
class_imbalance_summary <- transmission_state_distribution %>% mutate(Majority_Class_Observations = max(Observations), Majority_To_Class_Ratio = if_else(Observations > 0, Majority_Class_Observations / Observations, NA_real_), Rare_Class = Percentage < 5)
surveillance_predictor_inventory <- tibble(Variable = c("county_id", "seasonal_sin", "seasonal_cos", "time_index", "elevation", "population_density", paste0(rep(lag_predictors, each = 2), "_recalc_lag", rep(1:2, times = length(lag_predictors))), "incidence_per_1000_recalc_lag1", "incidence_per_1000_recalc_lag2", "transmission_state_recalc_lag1", "transmission_state_recalc_lag2")) %>% mutate(Available = Variable %in% names(malaria_county_month), Status = "Candidate; verify availability at forecast origin and assess using training data")
survey_predictor_inventory <- tibble(Variable = unique(c(names(available_categorical_factors), "age_years", available_survey_environment, "hh_hv201", "hh_hv205", "hh_hv206", "hh_hv213", "hh_hv226", "hh_hml1", "hml12", "hml13", "hml14"))) %>% mutate(Available = Variable %in% names(kmis_eda_population), Status = "Candidate; verify coding, eligibility, reference period and missingness")
print(class_imbalance_summary)
print(surveillance_predictor_inventory, n = Inf)
print(survey_predictor_inventory, n = Inf)

## 7.3. Methodological Considerations ----
eda_methodological_notes <- tibble(
  Component = c("Surveillance incidence", "Annual summaries", "Seasonal analysis", "Time-series decomposition", "Transmission states", "Transition probabilities", "Environmental correlations", "Lagged associations", "KMIS diagnostic eligibility", "KMIS sampling weights", "Diagnostic agreement", "Household characteristics", "GEOCOV covariates", "Missingness", "Spatial analysis", "Prediction modelling"),
  Interpretation = c(
    "Equal-weight county means are not population-weighted national incidence estimates",
    "2015 contains only March to December and is excluded from complete-year change calculations",
    "Seasonal summaries use complete calendar years",
    "STL uses the full observed period for description and must not be reused as a forecasting feature",
    "Repository-defined categories are not independently verified epidemic declarations",
    "Empirical transitions do not establish the Markov property or transition stationarity",
    "Pooled and centred correlations do not establish causal relationships",
    "Full-period lag correlations are descriptive; model selection must occur within training data",
    "Candidate eligibility remains provisional and discrepancies require reconciliation",
    "No survey-weighted prevalence estimates are calculated in this script",
    "Observed agreement and Cohen kappa are unweighted; neither test is treated as a perfect reference",
    "Household distributions describe samples and are not representative population estimates",
    "Cluster covariate units and reference periods require verification",
    "Structural skips are not treated automatically as ordinary missing observations",
    "Choropleth maps are descriptive and do not establish statistically significant hotspots",
    "Chronological validation and target leakage prevention are required"
  )
)
eda_readiness_summary <- tibble(
  Component = c("Prepared analytical datasets", "County boundary validity", "Surveillance descriptive analysis", "Temporal incidence analysis", "Seasonal analysis", "Time-series decomposition", "Transmission state analysis", "Environmental association analysis", "Lagged correlation analysis", "Survey diagnostic exploration", "Survey-weighted prevalence", "Intervention indicator estimation", "Exploratory county mapping", "Formal spatial clustering", "Statistical modelling", "Transmission modelling"),
  Status = c("Complete", "Complete", "Complete", "Complete", "Complete", "Complete", "Complete", "Complete", "Complete", "Complete - provisional population", "Pending Script 05", "Pending Script 05", "Complete", "Pending Script 06", "Pending", "Pending")
)
optional_figure_names <- c("27_demographic_socioeconomic_positivity.png", "28_survey_region_positivity.png", "29_household_wealth_distribution.png", "30_itn_variable_availability.png", "31_survey_environmental_outcomes.png", "32_survey_environmental_correlation.png", "40_environmental_missingness.png")
optional_figure_status <- tibble(Figure = optional_figure_names, Generated = optional_figure_names %in% basename(saved_figures))
print(eda_readiness_summary, n = Inf, width = Inf)
print(optional_figure_status, n = Inf)


# 8. Export Results and Execution Summary ----
## 8.1. Export Analytical Tables and Figures ----
message("Exporting exploratory analytical results...")
eda_tables <- list(
  eda_data_inventory = eda_data_inventory,
  surveillance_descriptive_statistics = surveillance_descriptive_statistics,
  epidemiological_summary = epidemiological_summary,
  county_epidemiological_summary = county_epidemiological_summary,
  monthly_incidence_summary = monthly_incidence_summary,
  annual_incidence_summary = annual_incidence_summary,
  county_annual_incidence = county_annual_incidence,
  seasonal_incidence_summary = seasonal_incidence_summary,
  county_seasonal_summary = county_seasonal_summary,
  county_peak_months = county_peak_months,
  county_seasonal_amplitude = county_seasonal_amplitude,
  stl_components = stl_components,
  acf_summary = acf_summary,
  pacf_summary = pacf_summary,
  remainder_acf_summary = remainder_acf_summary,
  transmission_state_distribution = transmission_state_distribution,
  annual_transmission_states = annual_transmission_states,
  county_transmission_states = county_transmission_states,
  monthly_transmission_states = monthly_transmission_states,
  transition_counts = transition_counts,
  transition_probabilities = transition_probabilities,
  transition_probability_matrix = transition_probability_matrix,
  state_persistence_summary = state_persistence_summary,
  transition_direction_summary = transition_direction_summary,
  environmental_descriptive_statistics = environmental_descriptive_statistics,
  environmental_correlations = environmental_correlations,
  between_county_correlations = between_county_correlations,
  within_county_correlations = within_county_correlations,
  correlation_comparison = correlation_comparison,
  lagged_environmental_correlations = lagged_environmental_correlations,
  within_county_lag_correlations = within_county_lag_correlations,
  strongest_lag_associations = strongest_lag_associations,
  surveillance_correlation_long = surveillance_correlation_long,
  high_surveillance_correlations = high_surveillance_correlations,
  eligibility_review_summary = eligibility_review_summary,
  eligibility_discrepancies = eligibility_discrepancies,
  diagnostic_positivity_summary = diagnostic_positivity_summary,
  age_diagnostic_summary = age_diagnostic_summary,
  diagnostic_agreement_table = diagnostic_agreement_table,
  diagnostic_agreement_summary = diagnostic_agreement_summary,
  risk_factor_value_dictionary = risk_factor_value_dictionary,
  categorical_risk_summary = categorical_risk_summary,
  household_characteristic_summary = household_characteristic_summary,
  itn_variable_dictionary = itn_variable_dictionary,
  itn_value_dictionary = itn_value_dictionary,
  survey_environmental_availability = survey_environmental_availability,
  survey_environmental_statistics = survey_environmental_statistics,
  survey_environmental_missingness = survey_environmental_missingness,
  environmental_outcome_summary = environmental_outcome_summary,
  survey_environmental_correlation_long = survey_environmental_correlation_long,
  high_survey_environmental_correlations = high_survey_environmental_correlations,
  county_high_state_summary = county_high_state_summary,
  eda_missingness_inventory = eda_missingness_inventory,
  completely_missing_variables = completely_missing_variables,
  high_missingness_variables = high_missingness_variables,
  class_imbalance_summary = class_imbalance_summary,
  surveillance_predictor_inventory = surveillance_predictor_inventory,
  survey_predictor_inventory = survey_predictor_inventory,
  eda_methodological_notes = eda_methodological_notes,
  eda_readiness_summary = eda_readiness_summary,
  optional_figure_status = optional_figure_status
)
iwalk(eda_tables, function(data, table_name) {
  if (ncol(data) == 0L) data <- tibble(Status = "No matching variables or observations available")
  write_csv(data, file.path(eda_table_dir, paste0(table_name, ".csv")))
})
eda_figure_files <- saved_figures[file.exists(saved_figures)]
eda_figure_inventory <- tibble(Figure = basename(eda_figure_files), Size_MB = round(file.info(eda_figure_files)$size / 1024^2, 2))
eda_table_inventory <- tibble(Table = names(eda_tables), Observations = map_int(eda_tables, nrow), Variables = map_int(eda_tables, ncol))
write_csv(eda_figure_inventory, file.path(eda_table_dir, "eda_figure_inventory.csv"))
write_csv(eda_table_inventory, file.path(eda_table_dir, "eda_table_inventory.csv"))

## 8.2. Export Spatial Outputs ----
eda_spatial_outputs <- list(county_eda_spatial = county_eda_spatial, county_high_state_spatial = county_high_state_spatial, county_annual_spatial = county_annual_spatial)
iwalk(eda_spatial_outputs, function(data, dataset_name) {
  saveRDS(data, file.path(spatial_dir, paste0(dataset_name, ".rds")), compress = TRUE)
})

## 8.3. Execution Summary and Session Information ----
capture.output(sessionInfo(), file = file.path(eda_table_dir, "session_info.txt"))
eda_runtime <- as.numeric(difftime(Sys.time(), eda_start, units = "secs"))
eda_execution_summary <- tibble(Analytical_Datasets_Loaded = length(eda_datasets), Surveillance_Observations = nrow(malaria_county_month), Candidate_Survey_Records = nrow(kmis_eda_population), Counties = n_distinct(malaria_county_month$county_id), Analytical_Tables = length(eda_tables), Figures = length(eda_figure_files), Spatial_Outputs = length(eda_spatial_outputs), Runtime_Seconds = round(eda_runtime, 2))
write_csv(eda_execution_summary, file.path(eda_table_dir, "eda_execution_summary.csv"))
print(eda_execution_summary, width = Inf)
invisible(gc())
cat("\nExploratory data analysis completed successfully.\n")
cat("Analytical datasets loaded:", length(eda_datasets), "\n")
cat("Surveillance observations:", nrow(malaria_county_month), "\n")
cat("Candidate survey records:", nrow(kmis_eda_population), "\n")
cat("Counties:", n_distinct(malaria_county_month$county_id), "\n")
cat("Analytical tables:", length(eda_tables), "\n")
cat("Figures:", length(eda_figure_files), "\n")
cat("Spatial outputs:", length(eda_spatial_outputs), "\n")
cat("Execution time:", round(eda_runtime, 2), "seconds\n")
cat("Tables directory:", eda_table_dir, "\n")
cat("Figures directory:", eda_figure_dir, "\n")
cat("Next stage: Script 05 - Complex Survey Analysis.\n")
