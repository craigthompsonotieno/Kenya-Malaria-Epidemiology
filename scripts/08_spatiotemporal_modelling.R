# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 08_spatiotemporal_modelling.R
# PURPOSE: Spatiotemporal Modelling of Malaria Incidence
# VERSION: 1.0
# ============================================================
# 1. Initialisation and Data Import ----
## 1.1. Libraries and Configuration ----
library(tidyverse)
library(here)
library(lubridate)
library(mgcv)
library(nlme)
library(sf)
library(spdep)
library(scales)
library(broom)
spatiotemporal_start <- Sys.time()
set.seed(2026)
options(scipen = 999)
analytical_dir <- here("data/processed/analytical")
spatial_model_dir <- here("data/processed/spatial_analysis")
statistical_data_dir <- here("data/processed/statistical")
statistical_table_dir <- here("outputs/tables/statistical")
spatiotemporal_model_dir <- here("models/spatiotemporal")
spatiotemporal_data_dir <- here("data/processed/spatiotemporal")
spatiotemporal_table_dir <- here("outputs/tables/spatiotemporal")
spatiotemporal_figure_dir <- here("outputs/figures/spatiotemporal")
output_directories <- c(spatiotemporal_model_dir, spatiotemporal_data_dir, spatiotemporal_table_dir, spatiotemporal_figure_dir)
walk(output_directories, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))
training_end_year <- 2023L
rolling_validation_years <- 2021:2023
number_permutations <- 999L
prediction_interval_level <- 0.95
primary_colour <- "#176B87"
secondary_colour <- "#C96A35"
analysis_caption <- "Exploratory analysis of supplied county-month data; surveillance provenance remains unverified."
saved_figures <- character()

## 1.2. Import Analytical and Spatial Datasets ----
input_paths <- c(malaria_county_month = file.path(analytical_dir, "malaria_county_month.rds"), spatial_weights_bundle = file.path(spatial_model_dir, "spatial_weights_bundle.rds"), county_spatial_model_data = file.path(spatial_model_dir, "county_spatial_model_data.rds"), statistical_predictions = file.path(statistical_data_dir, "county_all_predictions.rds"))
if (any(!file.exists(input_paths))) stop("Missing input files: ", paste(input_paths[!file.exists(input_paths)], collapse = ", "))
malaria_county_month <- readRDS(input_paths[["malaria_county_month"]])
spatial_weights_bundle <- readRDS(input_paths[["spatial_weights_bundle"]])
county_spatial_model_data <- readRDS(input_paths[["county_spatial_model_data"]])
statistical_predictions <- readRDS(input_paths[["statistical_predictions"]])
spatiotemporal_input_inventory <- tibble(Dataset = names(input_paths), Size_MB = round(file.info(input_paths)$size / 1024^2, 2), Available = file.exists(input_paths))
print(spatiotemporal_input_inventory)

## 1.3. Analytical Functions ----
safe_fit <- function(expression) {
  tryCatch(expression, error = function(e) e)
}
safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L || n_distinct(x[valid]) < 2L || n_distinct(y[valid]) < 2L) return(NA_real_)
  suppressWarnings(cor(x[valid], y[valid], method = method))
}
numeric_scalar <- function(x) {
  if (is.null(x) || length(x) != 1L) return(NA_real_)
  value <- suppressWarnings(as.numeric(x))
  if (!is.finite(value)) return(NA_real_)
  value
}
regression_metrics <- function(observed, predicted) {
  valid <- is.finite(observed) & is.finite(predicted)
  observed <- observed[valid]
  predicted <- predicted[valid]
  if (length(observed) < 2L) return(tibble(N = length(observed), RMSE = NA_real_, MAE = NA_real_, R_Squared = NA_real_, Bias = NA_real_, Correlation = NA_real_))
  denominator <- sum((observed - mean(observed))^2)
  tibble(N = length(observed), RMSE = sqrt(mean((observed - predicted)^2)), MAE = mean(abs(observed - predicted)), R_Squared = if (denominator > 0) 1 - sum((observed - predicted)^2) / denominator else NA_real_, Bias = mean(predicted - observed), Correlation = safe_cor(observed, predicted))
}
prepare_csv_table <- function(data, table_name) {
  if (inherits(data, "sf")) data <- st_drop_geometry(data)
  data <- as_tibble(data)
  if (ncol(data) == 0L) return(tibble(Status = character()))
  for (column_name in names(data)) {
    column <- data[[column_name]]
    if (is.matrix(column) && ncol(column) == 1L) data[[column_name]] <- as.vector(column)
  }
  invalid <- names(data)[vapply(data, function(x) is.matrix(x) || is.array(x) || is.list(x), logical(1))]
  if (length(invalid)) stop("Unsupported columns in ", table_name, ": ", paste(invalid, collapse = ", "))
  data
}
theme_spatiotemporal <- function(base_size = 12) {
  theme_minimal(base_size = base_size) + theme(plot.title = element_text(face = "bold", colour = "#17324D", size = base_size + 3), plot.subtitle = element_text(colour = "#52616B"), plot.caption = element_text(hjust = 0, size = base_size - 2), plot.title.position = "plot", panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"), plot.margin = margin(15, 15, 15, 15))
}
save_spatiotemporal_plot <- function(plot, filename, width = 11, height = 8) {
  output_file <- file.path(spatiotemporal_figure_dir, paste0(filename, ".png"))
  ggsave(output_file, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  saved_figures <<- unique(c(saved_figures, output_file))
  invisible(output_file)
}
estimate_scaling <- function(data, variables) {
  map_dfr(variables, function(variable) {
    tibble(Variable = variable, Centre = mean(data[[variable]], na.rm = TRUE), Scale = sd(data[[variable]], na.rm = TRUE))
  })
}
apply_scaling <- function(data, parameters) {
  for (i in seq_len(nrow(parameters))) {
    variable <- parameters$Variable[i]
    if (!is.finite(parameters$Scale[i]) || parameters$Scale[i] <= 0) stop("Invalid scaling parameter for ", variable)
    data[[paste0(variable, "_z")]] <- (data[[variable]] - parameters$Centre[i]) / parameters$Scale[i]
  }
  data
}
safe_prediction <- function(model, newdata, log_scale = TRUE, smearing = 1, ...) {
  if (inherits(model, "error")) return(rep(NA_real_, nrow(newdata)))
  prediction <- tryCatch(as.numeric(predict(model, newdata = newdata, ...)), error = function(e) rep(NA_real_, nrow(newdata)))
  if (length(prediction) != nrow(newdata)) return(rep(NA_real_, nrow(newdata)))
  if (log_scale) prediction <- exp(prediction) * smearing - 1
  prediction[!is.finite(prediction)] <- NA_real_
  pmax(prediction, 0)
}
model_smearing <- function(model) {
  if (inherits(model, "error")) return(NA_real_)
  residual_values <- tryCatch(as.numeric(residuals(model, type = "response")), error = function(e) as.numeric(residuals(model)))
  result <- mean(exp(residual_values[is.finite(residual_values)]))
  if (!is.finite(result)) return(NA_real_)
  result
}


# 2. Spatiotemporal Data Preparation ----
## 2.1. Validate County-Month Observations ----
message("Preparing spatiotemporal modelling data...")
required_variables <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density")
missing_variables <- setdiff(required_variables, names(malaria_county_month))
if (length(missing_variables)) stop("Missing required variables: ", paste(missing_variables, collapse = ", "))
spatiotemporal_data <- malaria_county_month %>% select(all_of(required_variables)) %>% mutate(county_id = as.character(county_id), date = as.Date(date), year = as.integer(year), month = as.integer(month)) %>% arrange(county_id, date)
stopifnot(!anyDuplicated(spatiotemporal_data[c("county_id", "date")]))
stopifnot(all(spatiotemporal_data$incidence_per_1000 >= 0, na.rm = TRUE))
stopifnot(all(spatiotemporal_data$month %in% 1:12))
county_order <- as.character(spatial_weights_bundle$county_order)
primary_neighbours <- spatial_weights_bundle$primary_neighbours
primary_weights <- spatial_weights_bundle$primary_weights
stopifnot(length(county_order) == length(primary_neighbours))
stopifnot(setequal(unique(spatiotemporal_data$county_id), county_order))
spatiotemporal_data <- spatiotemporal_data %>% mutate(time_index = 12L * (year - min(year)) + month, seasonal_sin = sin(2 * pi * month / 12), seasonal_cos = cos(2 * pi * month / 12), log_incidence = log1p(incidence_per_1000), county_factor = factor(county_id, levels = county_order))
county_panel_summary <- spatiotemporal_data %>% group_by(county_id, county) %>% summarise(Observations = n(), First_Date = min(date), Last_Date = max(date), Expected_Months = max(time_index) - min(time_index) + 1L, Missing_Months = Expected_Months - Observations, .groups = "drop")
stopifnot(all(county_panel_summary$Missing_Months == 0))

## 2.2. Construct Temporal Lag Variables ----
lagged_environmental_variables <- c("temperature", "precipitation", "ndvi", "itn_coverage")
spatiotemporal_data <- spatiotemporal_data %>% group_by(county_id) %>% arrange(date, .by_group = TRUE) %>% mutate(Month_Gap = time_index - lag(time_index), incidence_lag1 = if_else(Month_Gap == 1L, lag(incidence_per_1000), NA_real_), incidence_lag2 = if_else(time_index - lag(time_index, 2) == 2L, lag(incidence_per_1000, 2), NA_real_), incidence_lag12 = if_else(time_index - lag(time_index, 12) == 12L, lag(incidence_per_1000, 12), NA_real_), across(all_of(lagged_environmental_variables), list(lag1 = ~ if_else(Month_Gap == 1L, lag(.x), NA_real_), lag2 = ~ if_else(time_index - lag(time_index, 2) == 2L, lag(.x, 2), NA_real_)), .names = "{.col}_{.fn}")) %>% ungroup() %>% mutate(log_incidence_lag1 = log1p(incidence_lag1), log_incidence_lag2 = log1p(incidence_lag2), log_incidence_lag12 = log1p(incidence_lag12))
lag_variables <- c("incidence_lag1", "incidence_lag2", "incidence_lag12", paste0(rep(lagged_environmental_variables, each = 2), rep(c("_lag1", "_lag2"), times = length(lagged_environmental_variables))))
lag_variable_summary <- map_dfr(lag_variables, function(variable) {
  x <- spatiotemporal_data[[variable]]
  tibble(Variable = variable, Observations = length(x), Missing = sum(!is.finite(x)), Missing_Percentage = mean(!is.finite(x)) * 100, Spearman_Correlation = safe_cor(x, spatiotemporal_data$incidence_per_1000, method = "spearman"))
})
lag_correlation_results <- map_dfr(lagged_environmental_variables, function(variable) {
  map_dfr(0:2, function(lag_number) {
    predictor <- if (lag_number == 0) variable else paste0(variable, "_lag", lag_number)
    county_results <- spatiotemporal_data %>% group_by(county_id) %>% summarise(Correlation = safe_cor(.data[[predictor]], incidence_per_1000, method = "spearman"), .groups = "drop")
    tibble(Variable = variable, Lag_Months = lag_number, Pooled_Correlation = safe_cor(spatiotemporal_data[[predictor]], spatiotemporal_data$incidence_per_1000, method = "spearman"), Mean_Within_County_Correlation = mean(county_results$Correlation, na.rm = TRUE), Counties = sum(is.finite(county_results$Correlation)))
  })
})

## 2.3. Construct Spatial Neighbourhood Structure ----
mrf_neighbours <- lapply(primary_neighbours, function(neighbours) {
  neighbours <- as.integer(neighbours)
  neighbours[neighbours > 0L]
})
names(mrf_neighbours) <- county_order
stopifnot(all(lengths(mrf_neighbours) > 0L))
stopifnot(all(unlist(mrf_neighbours) %in% seq_along(county_order)))
spatial_neighbour_validation <- map_dfr(seq_along(county_order), function(i) {
  neighbours <- mrf_neighbours[[i]]
  symmetric <- all(vapply(neighbours, function(j) i %in% mrf_neighbours[[j]], logical(1)))
  tibble(county_id = county_order[i], Neighbours = length(neighbours), Symmetric = symmetric)
})
stopifnot(all(spatial_neighbour_validation$Symmetric))
spatial_neighbour_edges <- map_dfr(seq_along(county_order), function(i) {
  tibble(County_From = county_order[i], County_To = county_order[mrf_neighbours[[i]]])
})
county_geometry <- county_spatial_model_data %>% select(county_id) %>% mutate(county_id = as.character(county_id))
stopifnot(!anyDuplicated(county_geometry$county_id))
county_points <- county_geometry %>% st_transform(6933) %>% st_point_on_surface()
county_coordinates <- st_coordinates(county_points)
county_coordinate_table <- tibble(county_id = county_points$county_id, Spatial_X = county_coordinates[, 1] / 100000, Spatial_Y = county_coordinates[, 2] / 100000)
spatiotemporal_data <- spatiotemporal_data %>% left_join(county_coordinate_table, by = "county_id", relationship = "many-to-one")
stopifnot(all(is.finite(spatiotemporal_data$Spatial_X)), all(is.finite(spatiotemporal_data$Spatial_Y)))

## 2.4. Training and Testing Partitions ----
current_predictors <- c("temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "time_index")
lagged_predictors <- c("temperature_lag1", "precipitation_lag1", "ndvi_lag1", "itn_coverage_lag1", "temperature_lag2", "precipitation_lag2", "ndvi_lag2", "itn_coverage_lag2")
scaling_variables <- c(current_predictors, lagged_predictors)
complete_variables <- c("incidence_per_1000", scaling_variables, "seasonal_sin", "seasonal_cos", "Spatial_X", "Spatial_Y")
spatiotemporal_missingness <- map_dfr(complete_variables, function(variable) {
  x <- spatiotemporal_data[[variable]]
  tibble(Variable = variable, Observations = length(x), Missing = sum(!is.finite(x)), Missing_Percentage = mean(!is.finite(x)) * 100)
})
spatiotemporal_model_data <- spatiotemporal_data %>% filter(if_all(all_of(complete_variables), ~ is.finite(.x))) %>% mutate(Data_Partition = if_else(year <= training_end_year, "Training", "Testing"))
spatiotemporal_training <- spatiotemporal_model_data %>% filter(Data_Partition == "Training")
spatiotemporal_testing <- spatiotemporal_model_data %>% filter(Data_Partition == "Testing")
stopifnot(nrow(spatiotemporal_training) > 0L, nrow(spatiotemporal_testing) > 0L)
stopifnot(max(spatiotemporal_training$date) < min(spatiotemporal_testing$date))
spatiotemporal_scaling <- estimate_scaling(spatiotemporal_training, scaling_variables)
spatiotemporal_training <- apply_scaling(spatiotemporal_training, spatiotemporal_scaling)
spatiotemporal_testing <- apply_scaling(spatiotemporal_testing, spatiotemporal_scaling)
spatiotemporal_partition_summary <- bind_rows(spatiotemporal_training, spatiotemporal_testing) %>% group_by(Data_Partition) %>% summarise(Observations = n(), Counties = n_distinct(county_id), First_Date = min(date), Last_Date = max(date), Mean_Incidence = mean(incidence_per_1000), .groups = "drop")
print(spatiotemporal_partition_summary)
print(lag_correlation_results, n = Inf)


# 3. Spatiotemporal Exploratory Analysis ----
## 3.1. Temporal Autocorrelation ----
message("Assessing temporal and spatial dependencies...")
temporal_acf_results <- spatiotemporal_data %>% group_by(county_id, county) %>% group_modify(function(data, key) {
  data <- arrange(data, date)
  values <- data$log_incidence
  if (any(!is.finite(values)) || sd(values) == 0) return(tibble(Lag = integer(), ACF = numeric()))
  result <- acf(values, lag.max = 24, plot = FALSE)
  tibble(Lag = as.integer(result$lag), ACF = as.numeric(result$acf))
}) %>% ungroup()
temporal_acf_summary <- temporal_acf_results %>% group_by(Lag) %>% summarise(Mean_ACF = mean(ACF), Median_ACF = median(ACF), Lower_Quartile = quantile(ACF, 0.25), Upper_Quartile = quantile(ACF, 0.75), Counties = n(), .groups = "drop")
county_lag1_summary <- temporal_acf_results %>% filter(Lag == 1L) %>% arrange(desc(ACF))
plot_temporal_acf <- ggplot(temporal_acf_summary, aes(Lag, Mean_ACF)) + geom_ribbon(aes(ymin = Lower_Quartile, ymax = Upper_Quartile), fill = primary_colour, alpha = 0.2) + geom_line(colour = primary_colour, linewidth = 1) + geom_point(colour = primary_colour) + geom_hline(yintercept = 0, linetype = "dashed") + scale_x_continuous(breaks = seq(0, 24, 3)) + labs(title = "Temporal autocorrelation of county malaria incidence", subtitle = "Mean county ACF and interquartile range", x = "Lag in months", y = "Autocorrelation", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_temporal_acf, "01_temporal_autocorrelation", 11, 7)

## 3.2. Monthly Spatial Autocorrelation ----
monthly_spatial_autocorrelation <- spatiotemporal_data %>% group_by(date, year, month) %>% group_modify(function(data, key) {
  values <- data$incidence_per_1000[match(county_order, data$county_id)]
  if (any(!is.finite(values)) || sd(values) == 0) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = "Insufficient variation"))
  result <- tryCatch(moran.mc(values, primary_weights, nsim = number_permutations, alternative = "two.sided", zero.policy = TRUE), error = function(e) e)
  if (inherits(result, "error")) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(result)))
  tibble(Morans_I = numeric_scalar(result$statistic), P_Value = numeric_scalar(result$p.value), Status = "Estimated")
}) %>% ungroup() %>% mutate(Adjusted_P = p.adjust(P_Value, method = "BH"), Significant = !is.na(Adjusted_P) & Adjusted_P < 0.05)
monthly_spatial_summary <- monthly_spatial_autocorrelation %>% summarise(Months = n(), Valid_Tests = sum(is.finite(Morans_I)), Mean_Morans_I = mean(Morans_I, na.rm = TRUE), Significant_Months = sum(Significant))
plot_monthly_moran <- ggplot(monthly_spatial_autocorrelation, aes(date, Morans_I)) + geom_hline(yintercept = -1 / (length(county_order) - 1), linetype = "dashed", colour = "grey50") + geom_line(colour = primary_colour) + geom_point(aes(colour = Significant), size = 1.8) + scale_colour_manual(values = c("TRUE" = secondary_colour, "FALSE" = primary_colour)) + labs(title = "Monthly spatial autocorrelation", subtitle = "Global Moran's I with multiple-testing adjustment", x = NULL, y = "Moran's I", colour = "Significant", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_monthly_moran, "02_monthly_spatial_autocorrelation", 12, 7)

## 3.3. Lagged Environmental Associations ----
plot_lag_correlations <- lag_correlation_results %>% select(Variable, Lag_Months, Pooled_Correlation, Mean_Within_County_Correlation) %>% pivot_longer(c(Pooled_Correlation, Mean_Within_County_Correlation), names_to = "Association", values_to = "Correlation") %>% ggplot(aes(factor(Lag_Months), Correlation, fill = Association)) + geom_col(position = "dodge") + facet_wrap(~Variable, scales = "free_y") + geom_hline(yintercept = 0, colour = "grey50") + scale_fill_manual(values = c(primary_colour, secondary_colour)) + labs(title = "Lagged environmental associations", subtitle = "Pooled and mean within-county Spearman correlations", x = "Lag in months", y = "Correlation", fill = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_lag_correlations, "03_lagged_environmental_associations", 12, 9)
plot_county_heatmap <- ggplot(spatiotemporal_data, aes(date, reorder(county, incidence_per_1000, FUN = mean), fill = incidence_per_1000)) + geom_tile() + scale_fill_viridis_c(option = "magma", name = "Incidence") + labs(title = "County-month malaria incidence", subtitle = "Counties ordered by mean incidence", x = NULL, y = NULL, caption = analysis_caption) + theme_spatiotemporal() + theme(axis.text.y = element_text(size = 7), legend.position = "right")
save_spatiotemporal_plot(plot_county_heatmap, "04_county_month_incidence_heatmap", 15, 13)


# 4. Spatiotemporal Model Specifications ----
## 4.1. Generalised Additive Model Formulas ----
message("Constructing spatiotemporal model specifications...")
spatiotemporal_formulas <- list(
  ST_Temporal_GAM = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6),
  ST_Environmental_GAM = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + s(population_density_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6),
  ST_County_RE = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "re"),
  ST_MRF = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "mrf", xt = list(nb = mrf_neighbours)),
  ST_Spatial_Surface = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(Spatial_X, Spatial_Y, k = 20),
  ST_Space_Time = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(Spatial_X, Spatial_Y, k = 20) + ti(Spatial_X, Spatial_Y, time_index_z, d = c(2, 1), bs = c("tp", "cr"), k = c(12, 5)),
  ST_Lagged_MRF = log_incidence ~ s(temperature_lag1_z, k = 6) + s(precipitation_lag1_z, k = 6) + s(ndvi_lag1_z, k = 6) + s(itn_coverage_lag1_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "mrf", xt = list(nb = mrf_neighbours)),
  ST_Lag2_MRF = log_incidence ~ s(temperature_lag2_z, k = 6) + s(precipitation_lag2_z, k = 6) + s(ndvi_lag2_z, k = 6) + s(itn_coverage_lag2_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "mrf", xt = list(nb = mrf_neighbours)),
  ST_MRF_Elevation = log_incidence ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 5) + s(elevation_z, k = 6) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "mrf", xt = list(nb = mrf_neighbours))
)
spatiotemporal_formula_table <- imap_dfr(spatiotemporal_formulas, function(formula, model_name) {
  tibble(Model = model_name, Formula = paste(deparse(formula), collapse = " "), Response = "Log1p incidence", Includes_Elevation = str_detect(paste(deparse(formula), collapse = " "), "elevation_z"))
})

fit_spatiotemporal_gam <- function(formula, data, rho = 0, ar_start = NULL) {
  tryCatch({
    data <- as.data.frame(data)
    model_arguments <- list(formula = formula, data = data, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = 2L, drop.unused.levels = FALSE, rho = rho, na.action = na.fail)
    if (!is.null(ar_start)) {
      stopifnot(length(ar_start) == nrow(data))
      stopifnot(!anyNA(ar_start))
      model_arguments$AR.start <- as.logical(ar_start)
    }
    do.call(mgcv::bam, model_arguments)
  }, error = function(e) e)
}

## 4.2. Fit Spatiotemporal GAMs ----
spatiotemporal_gam_models <- list()
for (model_name in names(spatiotemporal_formulas)) {
  message("Fitting ", model_name, "...")
  spatiotemporal_gam_models[[model_name]] <- fit_spatiotemporal_gam(spatiotemporal_formulas[[model_name]], spatiotemporal_training)
}
spatiotemporal_gam_diagnostics <- imap_dfr(spatiotemporal_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  tibble(Model = model_name, Observations = nobs(model), R_Squared = numeric_scalar(summary(model)$r.sq), Deviance_Explained = numeric_scalar(summary(model)$dev.expl), Effective_DF = sum(model$edf), AIC = numeric_scalar(AIC(model)), Converged = isTRUE(model$converged), Status = "Fitted")
})
spatiotemporal_smooth_results <- imap_dfr(spatiotemporal_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  smooth_table <- summary(model)$s.table
  if (is.null(smooth_table)) return(tibble(Model = model_name, Status = "No smooth terms"))
  as.data.frame(smooth_table) %>% rownames_to_column("Term") %>% as_tibble() %>% mutate(Model = model_name, .before = 1)
})
spatiotemporal_basis_checks <- imap_dfr(spatiotemporal_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  result <- tryCatch(mgcv::k.check(model, subsample = 2500, n.rep = 100), error = function(e) NULL)
  if (is.null(result)) return(tibble(Model = model_name, Status = "Basis check unavailable"))
  as.data.frame(result) %>% rownames_to_column("Term") %>% as_tibble() %>% mutate(Model = model_name, .before = 1)
})

## 4.3. Autoregressive GAM ----
message("Estimating temporal residual dependence...")
spatiotemporal_training <- spatiotemporal_training %>% arrange(county_id, date) %>% group_by(county_id) %>% mutate(AR_Start = row_number() == 1L | time_index - lag(time_index, default = first(time_index)) != 1L) %>% ungroup()
ar_base_model <- spatiotemporal_gam_models[["ST_MRF"]]
estimated_rho <- 0
ar_rho_status <- "Default zero; base model unavailable"
if (!inherits(ar_base_model, "error")) {
  base_residual_data <- spatiotemporal_training %>% mutate(Residual = as.numeric(residuals(ar_base_model, type = "response"))) %>% group_by(county_id) %>% arrange(date, .by_group = TRUE) %>% mutate(Lagged_Residual = lag(Residual), Gap = time_index - lag(time_index)) %>% ungroup() %>% filter(Gap == 1L)
  estimated_rho <- safe_cor(base_residual_data$Residual, base_residual_data$Lagged_Residual)
  if (!is.finite(estimated_rho)) estimated_rho <- 0
  estimated_rho <- min(max(estimated_rho, -0.9), 0.9)
  ar_rho_status <- "Estimated from training residuals"
}
spatiotemporal_ar_model <- fit_spatiotemporal_gam(spatiotemporal_formulas[["ST_MRF"]], spatiotemporal_training, rho = estimated_rho, ar_start = spatiotemporal_training$AR_Start)
autoregressive_gam_summary <- tibble(Model = "ST_MRF_AR1", Rho = estimated_rho, Rho_Source = ar_rho_status, Fitted = !inherits(spatiotemporal_ar_model, "error"), Status = if (inherits(spatiotemporal_ar_model, "error")) conditionMessage(spatiotemporal_ar_model) else "Fitted")

## 4.4. Linear Mixed-Effects AR1 Models ----
message("Fitting linear mixed-effects autoregressive models...")
mixed_ar_formulas <- list(
  ST_Mixed_AR1 = log_incidence ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + seasonal_sin + seasonal_cos + time_index_z,
  ST_Mixed_AR1_Elevation = log_incidence ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + elevation_z + seasonal_sin + seasonal_cos + time_index_z
)
spatiotemporal_mixed_models <- map(mixed_ar_formulas, function(formula) {
  safe_fit(nlme::lme(fixed = formula, random = ~1 | county_factor, correlation = nlme::corAR1(form = ~time_index | county_factor), data = spatiotemporal_training, method = "ML", na.action = na.fail, control = nlme::lmeControl(maxIter = 100, msMaxIter = 100, opt = "optim")))
})
spatiotemporal_mixed_coefficients <- imap_dfr(spatiotemporal_mixed_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  coefficient_table <- as.data.frame(summary(model)$tTable) %>% rownames_to_column("Term") %>% as_tibble()
  coefficient_table %>% mutate(Model = model_name, .before = 1)
})
spatiotemporal_mixed_diagnostics <- imap_dfr(spatiotemporal_mixed_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  rho <- coef(model$modelStruct$corStruct, unconstrained = FALSE)
  tibble(Model = model_name, Observations = nobs(model), Rho = numeric_scalar(rho), Residual_SD = sigma(model), AIC = numeric_scalar(AIC(model)), Status = "Fitted")
})
print(spatiotemporal_gam_diagnostics, n = Inf)
print(autoregressive_gam_summary)
print(spatiotemporal_mixed_diagnostics, n = Inf)


# 5. Temporal Holdout Prediction ----
## 5.1. Historical Baselines ----
message("Evaluating spatiotemporal predictions...")
historical_overall_mean <- mean(spatiotemporal_training$incidence_per_1000)
historical_county_means <- spatiotemporal_training %>% group_by(county_id) %>% summarise(Historical_Mean = mean(incidence_per_1000), .groups = "drop")
historical_seasonal_means <- spatiotemporal_training %>% group_by(county_id, month) %>% summarise(Seasonal_Mean = mean(incidence_per_1000), .groups = "drop")
baseline_testing <- spatiotemporal_testing %>% left_join(historical_county_means, by = "county_id") %>% left_join(historical_seasonal_means, by = c("county_id", "month"))
spatiotemporal_baseline_predictions <- bind_rows(
  baseline_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = historical_overall_mean, Model = "ST_Historical_Overall"),
  baseline_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = Historical_Mean, Model = "ST_Historical_County"),
  baseline_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = Seasonal_Mean, Model = "ST_Historical_Seasonal")
)

## 5.2. Spatiotemporal Model Predictions ----
spatiotemporal_models <- c(spatiotemporal_gam_models, list(ST_MRF_AR1 = spatiotemporal_ar_model), spatiotemporal_mixed_models)
spatiotemporal_smearing <- imap_dfr(spatiotemporal_models, function(model, model_name) {
  tibble(Model = model_name, Smearing_Factor = model_smearing(model))
})
predict_spatiotemporal_model <- function(model, model_name, newdata) {
  smearing <- model_smearing(model)
  if (inherits(model, "lme")) return(safe_prediction(model, newdata, smearing = smearing, level = 1))
  safe_prediction(model, newdata, smearing = smearing, type = "response")
}
spatiotemporal_predictions <- imap_dfr(spatiotemporal_models, function(model, model_name) {
  predicted <- predict_spatiotemporal_model(model, model_name, spatiotemporal_testing)
  spatiotemporal_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = predicted, Model = model_name)
})
spatiotemporal_all_predictions <- bind_rows(spatiotemporal_baseline_predictions, spatiotemporal_predictions)
spatiotemporal_prediction_coverage <- spatiotemporal_all_predictions %>% group_by(Model) %>% summarise(Expected = n(), Available = sum(is.finite(Predicted)), Missing = sum(!is.finite(Predicted)), Zero_Predictions = sum(Predicted == 0, na.rm = TRUE), Negative_Predictions = sum(Predicted < 0, na.rm = TRUE), .groups = "drop")
spatiotemporal_model_comparison <- spatiotemporal_all_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup() %>% left_join(spatiotemporal_prediction_coverage, by = "Model") %>% mutate(Eligible = Available == Expected & Negative_Predictions == 0 & is.finite(RMSE)) %>% arrange(desc(Eligible), RMSE)
spatiotemporal_model_comparison <- spatiotemporal_model_comparison %>% mutate(Includes_Elevation = str_detect(Model, "Elevation"), Model_Family = case_when(str_detect(Model, "Historical") ~ "Historical baseline", str_detect(Model, "Mixed") ~ "Mixed-effects AR1", Model == "ST_MRF_AR1" ~ "Autoregressive GAM", TRUE ~ "Spatiotemporal GAM"))
print(spatiotemporal_model_comparison, n = Inf, width = Inf)

## 5.3. Compare Against Script 07 ----
script07_predictions <- statistical_predictions %>% mutate(county_id = as.character(county_id), date = as.Date(date)) %>% semi_join(spatiotemporal_testing %>% select(county_id, date), by = c("county_id", "date")) %>% mutate(Model = paste0("Script07_", Model))
combined_model_predictions <- bind_rows(spatiotemporal_all_predictions, script07_predictions)
combined_model_comparison <- combined_model_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
combined_prediction_coverage <- combined_model_predictions %>% group_by(Model) %>% summarise(Available = sum(is.finite(Predicted)), Negative_Predictions = sum(Predicted < 0, na.rm = TRUE), Unique_County_Months = n_distinct(paste(county_id, date)), .groups = "drop")
combined_model_comparison <- combined_model_comparison %>% left_join(combined_prediction_coverage, by = "Model") %>% mutate(Eligible = Available == nrow(spatiotemporal_testing) & Unique_County_Months == nrow(spatiotemporal_testing) & Negative_Predictions == 0 & is.finite(RMSE), Stage = if_else(str_starts(Model, "Script07_"), "Statistical", "Spatiotemporal")) %>% arrange(desc(Eligible), RMSE)
script07_reference_rmse <- combined_model_comparison %>% filter(Model == "Script07_LM_Log_Environment", Eligible) %>% pull(RMSE)
combined_model_comparison <- combined_model_comparison %>% mutate(RMSE_Improvement_vs_Script07 = if (length(script07_reference_rmse) == 1L && script07_reference_rmse > 0) 100 * (script07_reference_rmse - RMSE) / script07_reference_rmse else NA_real_)
print(combined_model_comparison, n = Inf, width = Inf)

## 5.4. Elevation Sensitivity Analysis ----
spatiotemporal_elevation_sensitivity <- tribble(
  ~Model_With_Elevation, ~Model_Without_Elevation,
  "ST_MRF_Elevation", "ST_MRF",
  "ST_Mixed_AR1_Elevation", "ST_Mixed_AR1"
) %>% left_join(spatiotemporal_model_comparison %>% select(Model_With_Elevation = Model, RMSE_With = RMSE, R2_With = R_Squared), by = "Model_With_Elevation") %>% left_join(spatiotemporal_model_comparison %>% select(Model_Without_Elevation = Model, RMSE_Without = RMSE, R2_Without = R_Squared), by = "Model_Without_Elevation") %>% mutate(RMSE_Difference = RMSE_Without - RMSE_With)
print(spatiotemporal_elevation_sensitivity)


# 6. Rolling-Origin Temporal Validation ----
## 6.1. Define Rolling Validation Specifications ----
message("Performing rolling-origin temporal validation...")
rolling_model_names <- c("ST_Temporal_GAM", "ST_County_RE", "ST_MRF", "ST_Lagged_MRF", "ST_MRF_Elevation")
rolling_predictions_list <- list()
rolling_status_list <- list()
for (validation_year in rolling_validation_years) {
  message("Rolling validation year: ", validation_year)
  fold_training <- spatiotemporal_model_data %>% filter(year < validation_year)
  fold_testing <- spatiotemporal_model_data %>% filter(year == validation_year)
  if (!nrow(fold_training) || !nrow(fold_testing)) next
  stopifnot(max(fold_training$date) < min(fold_testing$date))
  fold_scaling <- estimate_scaling(fold_training, scaling_variables)
  fold_training <- apply_scaling(fold_training, fold_scaling)
  fold_testing <- apply_scaling(fold_testing, fold_scaling)
  fold_baseline <- fold_training %>% group_by(county_id, month) %>% summarise(Predicted = mean(incidence_per_1000), .groups = "drop")
  rolling_predictions_list[[paste0(validation_year, "_Baseline")]] <- fold_testing %>% left_join(fold_baseline, by = c("county_id", "month")) %>% transmute(county_id, county, date, Validation_Year = validation_year, Model = "ST_Historical_Seasonal", Observed = incidence_per_1000, Predicted)
  for (model_name in rolling_model_names) {
    message("  Fitting ", model_name)
    fold_model <- fit_spatiotemporal_gam(spatiotemporal_formulas[[model_name]], fold_training)
    predicted <- safe_prediction(fold_model, fold_testing, smearing = model_smearing(fold_model), type = "response")
    result_name <- paste(validation_year, model_name, sep = "_")
    rolling_predictions_list[[result_name]] <- fold_testing %>% transmute(county_id, county, date, Validation_Year = validation_year, Model = model_name, Observed = incidence_per_1000, Predicted = predicted)
    rolling_status_list[[result_name]] <- tibble(Validation_Year = validation_year, Model = model_name, Training_Observations = nrow(fold_training), Testing_Observations = nrow(fold_testing), Training_End = max(fold_training$date), Testing_Start = min(fold_testing$date), Fitted = !inherits(fold_model, "error"), Status = if (inherits(fold_model, "error")) conditionMessage(fold_model) else "Fitted")
    rm(fold_model)
  }
  invisible(gc())
}
rolling_predictions <- bind_rows(rolling_predictions_list)
rolling_model_status <- bind_rows(rolling_status_list)
if (!nrow(rolling_predictions)) stop("No rolling-origin validation predictions were generated.")
rolling_annual_performance <- rolling_predictions %>% group_by(Model, Validation_Year) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
rolling_model_comparison <- rolling_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
rolling_prediction_coverage <- rolling_predictions %>% group_by(Model) %>% summarise(Expected = n(), Available = sum(is.finite(Predicted)), Validation_Years = n_distinct(Validation_Year), .groups = "drop")
rolling_model_comparison <- rolling_model_comparison %>% left_join(rolling_prediction_coverage, by = "Model") %>% mutate(Eligible = Expected == Available & Validation_Years == length(rolling_validation_years) & is.finite(RMSE), Includes_Elevation = str_detect(Model, "Elevation")) %>% arrange(desc(Eligible), RMSE)
print(rolling_model_comparison, n = Inf, width = Inf)

## 6.2. Select Primary Spatiotemporal Model ----
eligible_rolling_models <- rolling_model_comparison %>% filter(Eligible, !Includes_Elevation, Model %in% spatiotemporal_model_comparison$Model[spatiotemporal_model_comparison$Eligible])
if (!nrow(eligible_rolling_models)) stop("No eligible elevation-free model is available.")
selected_spatiotemporal_model <- eligible_rolling_models$Model[1]
selected_holdout_metrics <- spatiotemporal_model_comparison %>% filter(Model == selected_spatiotemporal_model)
spatiotemporal_model_selection <- tibble(Selected_Model = selected_spatiotemporal_model, Selection_Criterion = "Lowest pooled rolling-origin RMSE among eligible elevation-free candidates", Selection_Years = paste(rolling_validation_years, collapse = ", "), Holdout_Years = paste(sort(unique(spatiotemporal_testing$year)), collapse = ", "), Rolling_RMSE = eligible_rolling_models$RMSE[1], Holdout_RMSE = selected_holdout_metrics$RMSE[1], Holdout_R_Squared = selected_holdout_metrics$R_Squared[1], Elevation_Excluded = TRUE)
selected_spatiotemporal_predictions <- spatiotemporal_all_predictions %>% filter(Model == selected_spatiotemporal_model)
stopifnot(nrow(selected_spatiotemporal_predictions) == nrow(spatiotemporal_testing))
print(spatiotemporal_model_selection, width = Inf)


# 7. Geographical Holdout Validation ----
## 7.1. Construct Spatially Grouped County Folds ----
message("Constructing geographical validation folds...")
set.seed(2026)
geographical_fold_count <- 5L
coordinate_matrix <- as.matrix(county_coordinate_table[, c("Spatial_X", "Spatial_Y")])
geographical_clusters <- kmeans(coordinate_matrix, centers = geographical_fold_count, nstart = 50)
geographical_fold_assignment <- county_coordinate_table %>% mutate(Spatial_Fold = as.integer(geographical_clusters$cluster))
geographical_fold_summary <- geographical_fold_assignment %>% count(Spatial_Fold, name = "Counties")
geographical_data <- spatiotemporal_model_data %>% filter(year <= training_end_year) %>% left_join(geographical_fold_assignment %>% select(county_id, Spatial_Fold), by = "county_id")
stopifnot(!anyNA(geographical_data$Spatial_Fold))
geographical_formulas <- list(
  Geo_Temporal = spatiotemporal_formulas[["ST_Temporal_GAM"]],
  Geo_Environmental = spatiotemporal_formulas[["ST_Environmental_GAM"]],
  Geo_Spatial_Surface = spatiotemporal_formulas[["ST_Spatial_Surface"]]
)

## 7.2. Geographical Cross-Validation ----
geographical_predictions_list <- list()
geographical_status_list <- list()
for (fold in seq_len(geographical_fold_count)) {
  message("Geographical fold: ", fold)
  fold_training <- geographical_data %>% filter(Spatial_Fold != fold)
  fold_testing <- geographical_data %>% filter(Spatial_Fold == fold)
  stopifnot(length(intersect(unique(fold_training$county_id), unique(fold_testing$county_id))) == 0L)
  fold_scaling <- estimate_scaling(fold_training, scaling_variables)
  fold_training <- apply_scaling(fold_training, fold_scaling)
  fold_testing <- apply_scaling(fold_testing, fold_scaling)
  geographical_predictions_list[[paste0(fold, "_Baseline")]] <- fold_testing %>% transmute(county_id, county, date, Spatial_Fold = fold, Model = "Geo_Historical_Mean", Observed = incidence_per_1000, Predicted = mean(fold_training$incidence_per_1000))
  for (model_name in names(geographical_formulas)) {
    fold_model <- fit_spatiotemporal_gam(geographical_formulas[[model_name]], fold_training)
    predicted <- safe_prediction(fold_model, fold_testing, smearing = model_smearing(fold_model), type = "response")
    result_name <- paste(fold, model_name, sep = "_")
    geographical_predictions_list[[result_name]] <- fold_testing %>% transmute(county_id, county, date, Spatial_Fold = fold, Model = model_name, Observed = incidence_per_1000, Predicted = predicted)
    geographical_status_list[[result_name]] <- tibble(Spatial_Fold = fold, Model = model_name, Training_Counties = n_distinct(fold_training$county_id), Testing_Counties = n_distinct(fold_testing$county_id), Training_Observations = nrow(fold_training), Testing_Observations = nrow(fold_testing), Fitted = !inherits(fold_model, "error"), Status = if (inherits(fold_model, "error")) conditionMessage(fold_model) else "Fitted")
    rm(fold_model)
  }
  invisible(gc())
}
geographical_predictions <- bind_rows(geographical_predictions_list)
geographical_model_status <- bind_rows(geographical_status_list)
geographical_fold_performance <- geographical_predictions %>% group_by(Model, Spatial_Fold) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
geographical_model_comparison <- geographical_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
geographical_prediction_coverage <- geographical_predictions %>% group_by(Model) %>% summarise(Expected = n(), Available = sum(is.finite(Predicted)), Folds = n_distinct(Spatial_Fold), .groups = "drop")
geographical_model_comparison <- geographical_model_comparison %>% left_join(geographical_prediction_coverage, by = "Model") %>% mutate(Eligible = Expected == Available & Folds == geographical_fold_count & is.finite(RMSE)) %>% arrange(desc(Eligible), RMSE)
print(geographical_model_comparison, n = Inf, width = Inf)


# 8. One-Step-Ahead Autoregressive Prediction ----
## 8.1. Lagged Outcome Model ----
message("Evaluating one-step-ahead autoregressive prediction...")
autoregressive_formula <- log_incidence ~ log_incidence_lag1 + log_incidence_lag2 + s(temperature_lag1_z, k = 6) + s(precipitation_lag1_z, k = 6) + s(ndvi_lag1_z, k = 6) + s(itn_coverage_lag1_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "mrf", xt = list(nb = mrf_neighbours))
autoregressive_training <- spatiotemporal_training %>% filter(is.finite(log_incidence_lag1), is.finite(log_incidence_lag2))
autoregressive_testing <- spatiotemporal_testing %>% filter(is.finite(log_incidence_lag1), is.finite(log_incidence_lag2))
autoregressive_outcome_model <- fit_spatiotemporal_gam(autoregressive_formula, autoregressive_training)
autoregressive_predicted <- safe_prediction(autoregressive_outcome_model, autoregressive_testing, smearing = model_smearing(autoregressive_outcome_model), type = "response")
autoregressive_predictions <- bind_rows(
  autoregressive_testing %>% transmute(county_id, county, date, Observed = incidence_per_1000, Predicted = autoregressive_predicted, Model = "One_Step_AR_GAM"),
  autoregressive_testing %>% transmute(county_id, county, date, Observed = incidence_per_1000, Predicted = incidence_lag1, Model = "One_Step_Persistence"),
  autoregressive_testing %>% transmute(county_id, county, date, Observed = incidence_per_1000, Predicted = incidence_lag12, Model = "One_Step_Seasonal_Naive")
)
autoregressive_model_comparison <- autoregressive_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup() %>% mutate(Evaluation = "One-step-ahead with observed historical incidence") %>% arrange(RMSE)
print(autoregressive_model_comparison, n = Inf, width = Inf)

## 8.2. Recursive Multi-Step Prediction ----
recursive_data <- autoregressive_testing %>% arrange(date, county_id)
historical_incidence <- spatiotemporal_training %>% select(county_id, time_index, incidence_per_1000)
recursive_predictions_list <- list()
for (prediction_date in sort(unique(recursive_data$date))) {
  prediction_date <- as.Date(prediction_date, origin = "1970-01-01")
  month_data <- recursive_data %>% filter(date == prediction_date)
  lag1_data <- historical_incidence %>% transmute(county_id, time_index = time_index + 1L, Recursive_Lag1 = incidence_per_1000)
  lag2_data <- historical_incidence %>% transmute(county_id, time_index = time_index + 2L, Recursive_Lag2 = incidence_per_1000)
  month_data <- month_data %>% left_join(lag1_data, by = c("county_id", "time_index"), relationship = "one-to-one") %>% left_join(lag2_data, by = c("county_id", "time_index"), relationship = "one-to-one") %>% mutate(log_incidence_lag1 = log1p(Recursive_Lag1), log_incidence_lag2 = log1p(Recursive_Lag2))
  predicted <- safe_prediction(autoregressive_outcome_model, month_data, smearing = model_smearing(autoregressive_outcome_model), type = "response")
  month_data$Recursive_Prediction <- predicted
  recursive_predictions_list[[as.character(prediction_date)]] <- month_data %>% transmute(county_id, county, date, time_index, Observed = incidence_per_1000, Predicted = Recursive_Prediction, Model = "Recursive_AR_GAM")
  historical_incidence <- bind_rows(historical_incidence, month_data %>% transmute(county_id, time_index, incidence_per_1000 = Recursive_Prediction))
}
recursive_predictions <- bind_rows(recursive_predictions_list)
recursive_model_performance <- regression_metrics(recursive_predictions$Observed, recursive_predictions$Predicted) %>% mutate(Model = "Recursive_AR_GAM", Evaluation = "Recursive outcome prediction with observed environmental covariates", .before = 1)
recursive_monthly_performance <- recursive_predictions %>% group_by(date) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
print(recursive_model_performance, width = Inf)


# 9. Prediction Uncertainty and Residual Diagnostics ----
## 9.1. Empirical Prediction Intervals ----
message("Estimating empirical prediction intervals...")
calibration_residuals <- rolling_predictions %>% filter(Model == selected_spatiotemporal_model, is.finite(Observed), is.finite(Predicted)) %>% mutate(Absolute_Error = abs(Observed - Predicted))
calibration_n <- nrow(calibration_residuals)
if (calibration_n < 30L) stop("Insufficient rolling-origin residuals for interval calibration.")
interval_rank <- min(calibration_n, ceiling((calibration_n + 1) * prediction_interval_level))
interval_half_width <- sort(calibration_residuals$Absolute_Error)[interval_rank]
spatiotemporal_prediction_intervals <- selected_spatiotemporal_predictions %>% mutate(Lower_95 = pmax(Predicted - interval_half_width, 0), Upper_95 = Predicted + interval_half_width, Covered = Observed >= Lower_95 & Observed <= Upper_95, Interval_Width = Upper_95 - Lower_95)
prediction_interval_summary <- spatiotemporal_prediction_intervals %>% summarise(Model = first(Model), Nominal_Coverage = prediction_interval_level, Calibration_Observations = calibration_n, Empirical_Coverage = mean(Covered), Mean_Interval_Width = mean(Interval_Width), Calibration_Half_Width = interval_half_width, Holdout_Observations = n())
prediction_interval_annual <- spatiotemporal_prediction_intervals %>% group_by(year) %>% summarise(Observations = n(), Empirical_Coverage = mean(Covered), Mean_Interval_Width = mean(Interval_Width), .groups = "drop")
prediction_interval_geographical <- spatiotemporal_prediction_intervals %>% group_by(county_id, county) %>% summarise(Observations = n(), Empirical_Coverage = mean(Covered), Mean_Interval_Width = mean(Interval_Width), .groups = "drop")
print(prediction_interval_summary, width = Inf)

## 9.2. Temporal Residual Diagnostics ----
spatiotemporal_holdout_residuals <- spatiotemporal_all_predictions %>% filter(is.finite(Predicted)) %>% mutate(Residual = Observed - Predicted)
spatiotemporal_residual_summary <- spatiotemporal_holdout_residuals %>% group_by(Model) %>% summarise(Observations = n(), Mean_Residual = mean(Residual), Residual_SD = sd(Residual), Residual_Fitted_Correlation = safe_cor(Residual, Predicted), Absolute_Residual_Fitted_Correlation = safe_cor(abs(Residual), Predicted), .groups = "drop")
spatiotemporal_residual_temporal <- spatiotemporal_holdout_residuals %>% group_by(Model, county_id) %>% arrange(date, .by_group = TRUE) %>% mutate(Lagged_Residual = lag(Residual), Gap = 12 * (year - lag(year)) + month - lag(month)) %>% summarise(Lag1_Correlation = safe_cor(Residual[Gap %in% 1L], Lagged_Residual[Gap %in% 1L]), .groups = "drop")
spatiotemporal_temporal_summary <- spatiotemporal_residual_temporal %>% group_by(Model) %>% summarise(Mean_Lag1_Correlation = mean(Lag1_Correlation, na.rm = TRUE), Median_Lag1_Correlation = median(Lag1_Correlation, na.rm = TRUE), Counties = sum(is.finite(Lag1_Correlation)), .groups = "drop")

## 9.3. Spatial Residual Diagnostics ----
selected_residual_data <- spatiotemporal_holdout_residuals %>% filter(Model == selected_spatiotemporal_model)
monthly_residual_moran <- selected_residual_data %>% group_by(date) %>% group_modify(function(data, key) {
  values <- data$Residual[match(county_order, data$county_id)]
  if (any(!is.finite(values)) || sd(values) < 0.00000001) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = "Insufficient variation"))
  result <- tryCatch(moran.mc(values, primary_weights, nsim = number_permutations, alternative = "two.sided", zero.policy = TRUE), error = function(e) e)
  if (inherits(result, "error")) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(result)))
  tibble(Morans_I = numeric_scalar(result$statistic), P_Value = numeric_scalar(result$p.value), Status = "Estimated")
}) %>% ungroup() %>% mutate(Adjusted_P = p.adjust(P_Value, method = "BH"), Significant = !is.na(Adjusted_P) & Adjusted_P < 0.05)
overall_residual_moran <- spatiotemporal_holdout_residuals %>% group_by(Model, county_id) %>% summarise(Mean_Residual = mean(Residual), .groups = "drop") %>% group_by(Model) %>% group_modify(function(data, key) {
  values <- data$Mean_Residual[match(county_order, data$county_id)]
  if (any(!is.finite(values)) || sd(values) < 0.00000001) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = "Insufficient variation"))
  result <- tryCatch(moran.mc(values, primary_weights, nsim = number_permutations, alternative = "two.sided", zero.policy = TRUE), error = function(e) e)
  if (inherits(result, "error")) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(result)))
  tibble(Morans_I = numeric_scalar(result$statistic), P_Value = numeric_scalar(result$p.value), Status = "Estimated")
}) %>% ungroup() %>% mutate(Adjusted_P = p.adjust(P_Value, method = "BH"))
spatiotemporal_annual_performance <- spatiotemporal_all_predictions %>% group_by(Model, year) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
spatiotemporal_county_performance <- spatiotemporal_all_predictions %>% group_by(Model, county_id, county) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
selected_county_performance <- spatiotemporal_county_performance %>% filter(Model == selected_spatiotemporal_model)
selected_county_spatial <- county_geometry %>% left_join(selected_county_performance, by = "county_id", relationship = "one-to-one") %>% left_join(prediction_interval_geographical %>% select(county_id, Empirical_Coverage, Mean_Interval_Width), by = "county_id", relationship = "one-to-one")
print(overall_residual_moran, n = Inf)


# 10. Spatiotemporal Visualisation ----
## 10.1. Model Comparison Figures ----
message("Generating spatiotemporal figures...")
plot_model_comparison <- ggplot(spatiotemporal_model_comparison %>% filter(is.finite(RMSE)), aes(reorder(Model, RMSE), RMSE, fill = Model_Family)) + geom_col() + coord_flip() + labs(title = "Spatiotemporal model comparison", subtitle = "2024-2025 temporal holdout", x = NULL, y = "RMSE per 1,000", fill = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_model_comparison, "05_spatiotemporal_model_comparison", 12, 10)
plot_combined_comparison <- ggplot(combined_model_comparison %>% filter(Eligible), aes(reorder(Model, RMSE), RMSE, fill = Stage)) + geom_col() + coord_flip() + scale_fill_manual(values = c("Statistical" = secondary_colour, "Spatiotemporal" = primary_colour)) + labs(title = "Statistical and spatiotemporal model comparison", subtitle = "Common temporal holdout observations", x = NULL, y = "RMSE", fill = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_combined_comparison, "06_combined_model_comparison", 14, 12)
plot_rolling_comparison <- ggplot(rolling_annual_performance %>% filter(is.finite(RMSE)), aes(factor(Validation_Year), RMSE, colour = Model, group = Model)) + geom_line(linewidth = 0.8) + geom_point(size = 2.5) + labs(title = "Rolling-origin validation performance", subtitle = "Models fitted using observations preceding each validation year", x = "Validation year", y = "RMSE", colour = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_rolling_comparison, "07_rolling_origin_validation", 12, 8)
plot_geographical_comparison <- ggplot(geographical_model_comparison %>% filter(is.finite(RMSE)), aes(reorder(Model, RMSE), RMSE)) + geom_col(fill = primary_colour) + coord_flip() + labs(title = "Geographical holdout validation", subtitle = "Five spatially grouped county folds", x = NULL, y = "RMSE", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_geographical_comparison, "08_geographical_validation", 11, 7)
geographical_fold_spatial <- county_geometry %>% left_join(geographical_fold_assignment %>% select(county_id, Spatial_Fold), by = "county_id", relationship = "one-to-one")
plot_geographical_folds <- ggplot(geographical_fold_spatial) + geom_sf(aes(fill = factor(Spatial_Fold)), colour = "white", linewidth = 0.3) + labs(title = "Geographical validation folds", subtitle = "Spatially grouped counties", fill = "Fold", caption = analysis_caption) + theme_spatiotemporal() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank())
save_spatiotemporal_plot(plot_geographical_folds, "09_geographical_validation_folds", 10, 9)

## 10.2. Prediction and Uncertainty Figures ----
plot_selected_predictions <- ggplot(selected_spatiotemporal_predictions, aes(Observed, Predicted)) + geom_point(colour = primary_colour, alpha = 0.35) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = secondary_colour) + coord_equal() + labs(title = "Observed and predicted malaria incidence", subtitle = selected_spatiotemporal_model, x = "Observed incidence per 1,000", y = "Predicted incidence per 1,000", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_selected_predictions, "10_selected_observed_predicted", 9, 9)
selected_monthly_predictions <- spatiotemporal_prediction_intervals %>% group_by(date) %>% summarise(Observed = mean(Observed), Predicted = mean(Predicted), Mean_Lower_Bound = mean(Lower_95), Mean_Upper_Bound = mean(Upper_95), .groups = "drop")
plot_monthly_predictions <- ggplot(selected_monthly_predictions, aes(date)) + geom_line(aes(y = Observed, colour = "Observed"), linewidth = 1) + geom_line(aes(y = Predicted, colour = "Predicted"), linewidth = 1) + scale_colour_manual(values = c("Observed" = primary_colour, "Predicted" = secondary_colour)) + labs(title = "Monthly observed and predicted incidence", subtitle = paste(selected_spatiotemporal_model, "| Equal-weight county means"), x = NULL, y = "Mean incidence per 1,000", colour = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_monthly_predictions, "11_monthly_predictions", 12, 7)
illustrative_counties <- spatiotemporal_data %>% group_by(county_id) %>% summarise(Mean_Incidence = mean(incidence_per_1000), .groups = "drop") %>% arrange(Mean_Incidence) %>% slice(unique(round(seq(1, n(), length.out = 6)))) %>% pull(county_id)
plot_prediction_intervals <- ggplot(spatiotemporal_prediction_intervals %>% filter(county_id %in% illustrative_counties), aes(date)) + geom_ribbon(aes(ymin = Lower_95, ymax = Upper_95), fill = primary_colour, alpha = 0.18) + geom_line(aes(y = Observed, colour = "Observed"), linewidth = 0.8) + geom_line(aes(y = Predicted, colour = "Predicted"), linewidth = 0.8) + facet_wrap(~county, scales = "free_y") + scale_colour_manual(values = c("Observed" = primary_colour, "Predicted" = secondary_colour)) + labs(title = "County-level empirical prediction intervals", subtitle = "Six illustrative counties spanning the incidence distribution", x = NULL, y = "Incidence per 1,000", colour = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_prediction_intervals, "12_county_prediction_intervals", 14, 10)
plot_interval_coverage <- ggplot(prediction_interval_geographical, aes(reorder(county, Empirical_Coverage), Empirical_Coverage)) + geom_col(fill = primary_colour) + geom_hline(yintercept = prediction_interval_level, linetype = "dashed", colour = secondary_colour) + coord_flip() + scale_y_continuous(labels = label_percent(), limits = c(0, 1)) + labs(title = "Empirical prediction interval coverage", subtitle = "Nominal target: 95 percent", x = NULL, y = "Observed coverage", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_interval_coverage, "13_prediction_interval_coverage", 11, 13)

## 10.3. Geographical Prediction Performance ----
plot_rmse_map <- ggplot(selected_county_spatial) + geom_sf(aes(fill = RMSE), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "magma", name = "RMSE") + labs(title = "Spatial distribution of prediction errors", subtitle = selected_spatiotemporal_model, caption = analysis_caption) + theme_spatiotemporal() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save_spatiotemporal_plot(plot_rmse_map, "14_county_rmse_map", 10, 9)
plot_bias_map <- ggplot(selected_county_spatial) + geom_sf(aes(fill = Bias), colour = "white", linewidth = 0.25) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Bias") + labs(title = "Spatial distribution of prediction bias", subtitle = "Positive values indicate overprediction", caption = analysis_caption) + theme_spatiotemporal() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save_spatiotemporal_plot(plot_bias_map, "15_county_bias_map", 10, 9)
plot_coverage_map <- ggplot(selected_county_spatial) + geom_sf(aes(fill = Empirical_Coverage), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(limits = c(0, 1), labels = label_percent(), name = "Coverage") + labs(title = "Geographical prediction interval coverage", subtitle = "Empirical coverage during the temporal holdout", caption = analysis_caption) + theme_spatiotemporal() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save_spatiotemporal_plot(plot_coverage_map, "16_county_interval_coverage_map", 10, 9)

## 10.4. Residual and Autoregressive Figures ----
plot_residual_moran <- ggplot(monthly_residual_moran, aes(date, Morans_I)) + geom_hline(yintercept = -1 / (length(county_order) - 1), linetype = "dashed", colour = "grey50") + geom_line(colour = primary_colour) + geom_point(aes(colour = Significant), size = 2) + scale_colour_manual(values = c("TRUE" = secondary_colour, "FALSE" = primary_colour)) + labs(title = "Monthly residual spatial autocorrelation", subtitle = selected_spatiotemporal_model, x = NULL, y = "Residual Moran's I", colour = "Significant", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_residual_moran, "17_monthly_residual_moran", 12, 7)
plot_residual_temporal <- ggplot(spatiotemporal_temporal_summary %>% filter(is.finite(Mean_Lag1_Correlation)), aes(reorder(Model, Mean_Lag1_Correlation), Mean_Lag1_Correlation)) + geom_col(fill = primary_colour) + geom_hline(yintercept = 0, colour = "grey50") + coord_flip() + labs(title = "Residual temporal autocorrelation", subtitle = "Mean county-specific lag-one correlation", x = NULL, y = "Lag-one correlation", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_residual_temporal, "18_residual_temporal_autocorrelation", 12, 10)
plot_ar_comparison <- ggplot(autoregressive_model_comparison %>% filter(is.finite(RMSE)), aes(reorder(Model, RMSE), RMSE)) + geom_col(fill = primary_colour) + coord_flip() + labs(title = "One-step-ahead autoregressive prediction", subtitle = "Observed preceding incidence is available", x = NULL, y = "RMSE", caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_ar_comparison, "19_autoregressive_model_comparison", 11, 7)
recursive_monthly_predictions <- recursive_predictions %>% group_by(date) %>% summarise(Observed = mean(Observed), Predicted = if (all(is.finite(Predicted))) mean(Predicted) else NA_real_, .groups = "drop") %>% pivot_longer(c(Observed, Predicted), names_to = "Series", values_to = "Incidence")
plot_recursive_predictions <- ggplot(recursive_monthly_predictions, aes(date, Incidence, colour = Series)) + geom_line(linewidth = 1) + scale_colour_manual(values = c("Observed" = primary_colour, "Predicted" = secondary_colour)) + labs(title = "Recursive multi-step incidence prediction", subtitle = "Predicted incidence feeds subsequent outcome lags", x = NULL, y = "Equal-weight county mean incidence", colour = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_recursive_predictions, "20_recursive_predictions", 12, 7)
plot_elevation_sensitivity <- spatiotemporal_elevation_sensitivity %>% select(Model = Model_With_Elevation, With_Elevation = RMSE_With, Without_Elevation = RMSE_Without) %>% pivot_longer(-Model, names_to = "Specification", values_to = "RMSE") %>% ggplot(aes(Model, RMSE, fill = Specification)) + geom_col(position = "dodge") + coord_flip() + scale_fill_manual(values = c(primary_colour, secondary_colour)) + labs(title = "Spatiotemporal elevation sensitivity", subtitle = "Comparison using identical holdout observations", x = NULL, y = "RMSE", fill = NULL, caption = analysis_caption) + theme_spatiotemporal()
save_spatiotemporal_plot(plot_elevation_sensitivity, "21_elevation_sensitivity", 11, 7)


# 11. Validation and Methodological Review ----
## 11.1. Model Estimation Status ----
model_status_table <- function(models, family) {
  imap_dfr(models, function(model, model_name) {
    tibble(Model = model_name, Family = family, Fitted = !inherits(model, "error"), Status = if (inherits(model, "error")) conditionMessage(model) else "Fitted")
  })
}
spatiotemporal_model_status <- bind_rows(
  model_status_table(spatiotemporal_gam_models, "Spatiotemporal GAM"),
  model_status_table(list(ST_MRF_AR1 = spatiotemporal_ar_model), "Autoregressive GAM"),
  model_status_table(spatiotemporal_mixed_models, "Mixed-effects AR1"),
  model_status_table(list(One_Step_AR_GAM = autoregressive_outcome_model), "Lagged outcome GAM")
)
spatiotemporal_estimation_summary <- spatiotemporal_model_status %>% group_by(Family) %>% summarise(Attempted = n(), Fitted = sum(Fitted), Failed = sum(!Fitted), .groups = "drop")

## 11.2. Validation Checks ----
spatiotemporal_validation_checks <- tibble(
  Check = c(
    "County-month identifiers are unique",
    "County panels have no internal monthly gaps",
    "All county identifiers match spatial weights",
    "Spatial neighbourhoods contain no isolated counties",
    "Spatial neighbourhoods are symmetric",
    "Training observations precede testing observations",
    "Training scaling parameters are valid",
    "Rolling-origin training precedes validation",
    "All geographical folds contain counties",
    "Geographical fold training and testing counts sum to all counties",
    "Selected model excludes elevation",
    "Selected model has complete holdout predictions",
    "Selected model predictions are non-negative",
    "Prediction interval bounds are ordered",
    "Prediction interval lower bounds are non-negative",
    "Prediction interval calibration uses pre-holdout observations",
    "Empirical interval coverage is estimable",
    "One-step-ahead predictions available",
    "Recursive predictions available",
    "Selected model county performance available"
  ),
  Passed = c(
    !anyDuplicated(spatiotemporal_data[c("county_id", "date")]),
    all(county_panel_summary$Missing_Months == 0),
    setequal(unique(spatiotemporal_data$county_id), county_order),
    all(lengths(mrf_neighbours) > 0),
    all(spatial_neighbour_validation$Symmetric),
    max(spatiotemporal_training$date) < min(spatiotemporal_testing$date),
    all(is.finite(spatiotemporal_scaling$Scale) & spatiotemporal_scaling$Scale > 0),
    nrow(rolling_model_status) > 0 && all(rolling_model_status$Training_End < rolling_model_status$Testing_Start),
    nrow(geographical_fold_summary) == geographical_fold_count && all(geographical_fold_summary$Counties > 0),
    nrow(geographical_model_status) > 0 && all(geographical_model_status$Training_Counties + geographical_model_status$Testing_Counties == length(county_order)),
    !str_detect(selected_spatiotemporal_model, "Elevation"),
    nrow(selected_spatiotemporal_predictions) == nrow(spatiotemporal_testing) && all(is.finite(selected_spatiotemporal_predictions$Predicted)),
    all(selected_spatiotemporal_predictions$Predicted >= 0),
    all(spatiotemporal_prediction_intervals$Lower_95 <= spatiotemporal_prediction_intervals$Upper_95),
    all(spatiotemporal_prediction_intervals$Lower_95 >= 0),
    max(calibration_residuals$date) < min(spatiotemporal_testing$date),
    is.finite(prediction_interval_summary$Empirical_Coverage),
    all(is.finite(autoregressive_predicted)),
    nrow(recursive_predictions) == nrow(autoregressive_testing) && all(is.finite(recursive_predictions$Predicted)),
    nrow(selected_county_performance) == length(county_order)
  )
) %>% mutate(Status = if_else(Passed, "Pass", "Review required"))

## 11.3. Methodological Notes ----
spatiotemporal_methodological_notes <- tribble(
  ~Component, ~Method, ~Limitation,
  "Outcome", "Continuous incidence per 1000; log1p transformation", "No verified case counts or population denominators",
  "Spatial structure", "Queen-based Markov random field penalty", "Structured smoothing does not establish transmission between counties",
  "County effects", "Penalised random intercepts", "County-specific effects are estimated from historical observations",
  "Spatial surface", "Thin-plate smooth of projected representative county coordinates", "County polygons are represented by individual locations",
  "Space-time interaction", "Tensor-product interaction between location and time", "Extrapolation outside observed periods requires caution",
  "Environmental lags", "Recomputed one-month and two-month lags within counties", "Lag associations are not necessarily causal",
  "Autoregressive GAM", "AR1 residual correlation estimated from training residuals", "Approximate fixed correlation parameter",
  "Mixed-effects AR1", "County random intercept with AR1 residual structure", "Predictions use the fitted mean and county effect, not conditional residual forecasting",
  "Outcome transformation", "Residual smearing correction and non-negative truncation", "Truncation and heterogeneous residual variance may affect calibration",
  "Temporal holdout", "Training through 2023; evaluation during 2024-2025", "Observed environmental covariates are available retrospectively",
  "Rolling validation", "Expanding training window; validation in 2021-2023", "Three annual folds provide limited assessment of temporal stability",
  "Geographical validation", "Five spatially grouped county folds", "Not external validation; no spatial exclusion buffer",
  "One-step prediction", "Observed preceding malaria incidence used as predictors", "Not directly comparable with fixed-origin predictions",
  "Recursive prediction", "Predicted incidence feeds future outcome lags", "Environmental predictors remain observed rather than independently forecast",
  "Prediction intervals", "Pooled absolute rolling-origin prediction errors", "Dependent errors and model selection prevent guaranteed 95 percent coverage",
  "Interval calibration", "Pre-holdout rolling-origin errors", "Intervals are exploratory empirical prediction intervals",
  "Model selection", "Lowest rolling-origin RMSE among elevation-free candidates", "Candidate selection also requires complete final holdout predictions",
  "Elevation", "Excluded from primary model; retained for sensitivity analysis", "Supplied county elevation values remain questionable",
  "Spatial diagnostics", "Permutation Moran statistic with BH adjustment", "Multiple monthly tests are dependent",
  "Surveillance provenance", "Exploratory modelling only", "Independent source verification remains outstanding",
  "Bayesian modelling", "Deferred", "Posterior uncertainty and hierarchical spatial effects not estimated",
  "Public interpretation", "Retrospective conditional prediction", "Not a validated operational malaria early-warning system"
)
spatiotemporal_readiness_summary <- tibble(
  Component = c("Spatiotemporal GAMs", "Spatially structured effects", "Autoregressive models", "Rolling-origin validation", "Geographical validation", "Prediction intervals", "Elevation sensitivity", "Bayesian modelling", "Surveillance provenance", "Transmission dynamics"),
  Status = c("Models attempted", "MRF and spatial smooths attempted", "AR1 and lagged outcome models attempted", "Three annual validation folds", "Five geographical folds", "Empirical intervals estimated", "Primary selection excludes elevation", "Deferred", "Independent verification outstanding", "Pending Script 09")
)
print(spatiotemporal_validation_checks, n = Inf)
print(spatiotemporal_estimation_summary, n = Inf)


# 12. Export Spatiotemporal Outputs ----
## 12.1. Export Analytical Tables ----
message("Exporting spatiotemporal analytical tables...")
spatiotemporal_tables <- list(
  spatiotemporal_input_inventory = spatiotemporal_input_inventory,
  county_panel_summary = county_panel_summary,
  lag_variable_summary = lag_variable_summary,
  lag_correlation_results = lag_correlation_results,
  spatial_neighbour_validation = spatial_neighbour_validation,
  spatial_neighbour_edges = spatial_neighbour_edges,
  county_coordinate_table = county_coordinate_table,
  spatiotemporal_missingness = spatiotemporal_missingness,
  spatiotemporal_scaling = spatiotemporal_scaling,
  spatiotemporal_partition_summary = spatiotemporal_partition_summary,
  temporal_acf_results = temporal_acf_results,
  temporal_acf_summary = temporal_acf_summary,
  county_lag1_summary = county_lag1_summary,
  monthly_spatial_autocorrelation = monthly_spatial_autocorrelation,
  monthly_spatial_summary = monthly_spatial_summary,
  spatiotemporal_formula_table = spatiotemporal_formula_table,
  spatiotemporal_gam_diagnostics = spatiotemporal_gam_diagnostics,
  spatiotemporal_smooth_results = spatiotemporal_smooth_results,
  spatiotemporal_basis_checks = spatiotemporal_basis_checks,
  autoregressive_gam_summary = autoregressive_gam_summary,
  spatiotemporal_mixed_coefficients = spatiotemporal_mixed_coefficients,
  spatiotemporal_mixed_diagnostics = spatiotemporal_mixed_diagnostics,
  spatiotemporal_smearing = spatiotemporal_smearing,
  spatiotemporal_prediction_coverage = spatiotemporal_prediction_coverage,
  spatiotemporal_model_comparison = spatiotemporal_model_comparison,
  combined_model_comparison = combined_model_comparison,
  spatiotemporal_elevation_sensitivity = spatiotemporal_elevation_sensitivity,
  rolling_model_status = rolling_model_status,
  rolling_annual_performance = rolling_annual_performance,
  rolling_model_comparison = rolling_model_comparison,
  rolling_prediction_coverage = rolling_prediction_coverage,
  spatiotemporal_model_selection = spatiotemporal_model_selection,
  geographical_fold_assignment = geographical_fold_assignment,
  geographical_fold_summary = geographical_fold_summary,
  geographical_model_status = geographical_model_status,
  geographical_fold_performance = geographical_fold_performance,
  geographical_model_comparison = geographical_model_comparison,
  geographical_prediction_coverage = geographical_prediction_coverage,
  autoregressive_model_comparison = autoregressive_model_comparison,
  recursive_model_performance = recursive_model_performance,
  recursive_monthly_performance = recursive_monthly_performance,
  prediction_interval_summary = prediction_interval_summary,
  prediction_interval_annual = prediction_interval_annual,
  prediction_interval_geographical = prediction_interval_geographical,
  spatiotemporal_residual_summary = spatiotemporal_residual_summary,
  spatiotemporal_residual_temporal = spatiotemporal_residual_temporal,
  spatiotemporal_temporal_summary = spatiotemporal_temporal_summary,
  monthly_residual_moran = monthly_residual_moran,
  overall_residual_moran = overall_residual_moran,
  spatiotemporal_annual_performance = spatiotemporal_annual_performance,
  spatiotemporal_county_performance = spatiotemporal_county_performance,
  selected_county_performance = selected_county_performance,
  selected_monthly_predictions = selected_monthly_predictions,
  spatiotemporal_model_status = spatiotemporal_model_status,
  spatiotemporal_estimation_summary = spatiotemporal_estimation_summary,
  spatiotemporal_validation_checks = spatiotemporal_validation_checks,
  spatiotemporal_methodological_notes = spatiotemporal_methodological_notes,
  spatiotemporal_readiness_summary = spatiotemporal_readiness_summary
)
spatiotemporal_tables <- imap(spatiotemporal_tables, ~ prepare_csv_table(.x, .y))
spatiotemporal_csv_validation <- imap_dfr(spatiotemporal_tables, function(data, table_name) {
  invalid <- sum(vapply(data, function(x) is.matrix(x) || is.array(x) || is.list(x), logical(1)))
  tibble(Table = table_name, Observations = nrow(data), Variables = ncol(data), Invalid_Columns = invalid)
})
stopifnot(all(spatiotemporal_csv_validation$Invalid_Columns == 0L))
spatiotemporal_tables[["spatiotemporal_csv_validation"]] <- spatiotemporal_csv_validation
iwalk(spatiotemporal_tables, function(data, table_name) {
  write_csv(data, file.path(spatiotemporal_table_dir, paste0(table_name, ".csv")), na = "")
})

## 12.2. Export Fitted Models ----
message("Saving spatiotemporal models...")
spatiotemporal_model_outputs <- list(
  spatiotemporal_gam_models = keep(spatiotemporal_gam_models, ~ !inherits(.x, "error")),
  spatiotemporal_mixed_models = keep(spatiotemporal_mixed_models, ~ !inherits(.x, "error")),
  spatiotemporal_ar_models = keep(list(ST_MRF_AR1 = spatiotemporal_ar_model, One_Step_AR_GAM = autoregressive_outcome_model), ~ !inherits(.x, "error"))
)
iwalk(spatiotemporal_model_outputs, function(models, model_name) {
  saveRDS(models, file.path(spatiotemporal_model_dir, paste0(model_name, ".rds")), compress = TRUE)
})
spatiotemporal_model_bundle <- list(
  selected_model = selected_spatiotemporal_model,
  training_end_year = training_end_year,
  rolling_validation_years = rolling_validation_years,
  scaling_parameters = spatiotemporal_scaling,
  model_formulas = spatiotemporal_formulas,
  autoregressive_formula = autoregressive_formula,
  county_order = county_order,
  mrf_neighbours = mrf_neighbours,
  county_coordinates = county_coordinate_table,
  estimated_rho = estimated_rho,
  smearing_factors = spatiotemporal_smearing,
  historical_overall_mean = historical_overall_mean,
  historical_county_means = historical_county_means,
  historical_seasonal_means = historical_seasonal_means,
  prediction_interval_level = prediction_interval_level,
  prediction_interval_half_width = interval_half_width,
  model_selection = spatiotemporal_model_selection
)
saveRDS(spatiotemporal_model_bundle, file.path(spatiotemporal_model_dir, "spatiotemporal_model_bundle.rds"), compress = TRUE)

## 12.3. Export Modelling Datasets ----
message("Saving spatiotemporal modelling datasets...")
spatiotemporal_data_outputs <- list(
  spatiotemporal_model_data = spatiotemporal_model_data,
  spatiotemporal_training = spatiotemporal_training,
  spatiotemporal_testing = spatiotemporal_testing,
  spatiotemporal_all_predictions = spatiotemporal_all_predictions,
  combined_model_predictions = combined_model_predictions,
  rolling_predictions = rolling_predictions,
  geographical_predictions = geographical_predictions,
  autoregressive_predictions = autoregressive_predictions,
  recursive_predictions = recursive_predictions,
  spatiotemporal_prediction_intervals = spatiotemporal_prediction_intervals,
  selected_spatiotemporal_predictions = selected_spatiotemporal_predictions,
  selected_county_spatial = selected_county_spatial,
  geographical_fold_spatial = geographical_fold_spatial,
  spatiotemporal_holdout_residuals = spatiotemporal_holdout_residuals
)
iwalk(spatiotemporal_data_outputs, function(data, dataset_name) {
  saveRDS(data, file.path(spatiotemporal_data_dir, paste0(dataset_name, ".rds")), compress = TRUE)
})
spatiotemporal_data_inventory <- tibble(
  Dataset = names(spatiotemporal_data_outputs),
  Observations = map_int(spatiotemporal_data_outputs, nrow),
  Variables = map_int(spatiotemporal_data_outputs, ncol),
  Size_MB = map_dbl(spatiotemporal_data_outputs, ~ round(as.numeric(object.size(.x)) / 1024^2, 2))
)
spatiotemporal_model_files <- file.path(spatiotemporal_model_dir, c(paste0(names(spatiotemporal_model_outputs), ".rds"), "spatiotemporal_model_bundle.rds"))
spatiotemporal_data_files <- file.path(spatiotemporal_data_dir, paste0(names(spatiotemporal_data_outputs), ".rds"))
spatiotemporal_model_inventory <- tibble(File = basename(spatiotemporal_model_files), Size_MB = round(file.info(spatiotemporal_model_files)$size / 1024^2, 2), Available = file.exists(spatiotemporal_model_files))
spatiotemporal_table_inventory <- tibble(Table = names(spatiotemporal_tables), Observations = map_int(spatiotemporal_tables, nrow), Variables = map_int(spatiotemporal_tables, ncol))
spatiotemporal_figure_files <- unique(saved_figures[file.exists(saved_figures)])
spatiotemporal_figure_inventory <- tibble(Figure = basename(spatiotemporal_figure_files), Size_MB = round(file.info(spatiotemporal_figure_files)$size / 1024^2, 2))
write_csv(spatiotemporal_data_inventory, file.path(spatiotemporal_table_dir, "spatiotemporal_data_inventory.csv"))
write_csv(spatiotemporal_model_inventory, file.path(spatiotemporal_table_dir, "spatiotemporal_model_inventory.csv"))
write_csv(spatiotemporal_table_inventory, file.path(spatiotemporal_table_dir, "spatiotemporal_table_inventory.csv"))
write_csv(spatiotemporal_figure_inventory, file.path(spatiotemporal_table_dir, "spatiotemporal_figure_inventory.csv"))

## 12.4. Execution Summary ----
capture.output(sessionInfo(), file = file.path(spatiotemporal_table_dir, "session_info.txt"))
spatiotemporal_runtime <- as.numeric(difftime(Sys.time(), spatiotemporal_start, units = "secs"))
spatiotemporal_execution_summary <- tibble(
  Script_Version = "1.0",
  Original_Observations = nrow(spatiotemporal_data),
  Modelling_Observations = nrow(spatiotemporal_model_data),
  Training_Observations = nrow(spatiotemporal_training),
  Testing_Observations = nrow(spatiotemporal_testing),
  Counties = length(county_order),
  Primary_Models_Attempted = nrow(spatiotemporal_model_status),
  Primary_Models_Fitted = sum(spatiotemporal_model_status$Fitted),
  Primary_Models_Failed = sum(!spatiotemporal_model_status$Fitted),
  Rolling_Models_Attempted = nrow(rolling_model_status),
  Rolling_Models_Fitted = sum(rolling_model_status$Fitted),
  Geographical_Models_Attempted = nrow(geographical_model_status),
  Geographical_Models_Fitted = sum(geographical_model_status$Fitted),
  Selected_Model = selected_spatiotemporal_model,
  Selected_Rolling_RMSE = eligible_rolling_models$RMSE[1],
  Selected_Holdout_RMSE = selected_holdout_metrics$RMSE[1],
  Selected_Holdout_R_Squared = selected_holdout_metrics$R_Squared[1],
  Estimated_AR1_Rho = estimated_rho,
  Prediction_Interval_Coverage = prediction_interval_summary$Empirical_Coverage,
  Significant_Monthly_Residual_Moran_Tests = sum(monthly_residual_moran$Significant),
  Analytical_Tables = length(spatiotemporal_tables),
  Figures = length(spatiotemporal_figure_files),
  Model_Files = length(spatiotemporal_model_files),
  Modelling_Datasets = length(spatiotemporal_data_files),
  Validation_Checks = nrow(spatiotemporal_validation_checks),
  Failed_Validation_Checks = sum(!spatiotemporal_validation_checks$Passed),
  Invalid_CSV_Columns = sum(spatiotemporal_csv_validation$Invalid_Columns),
  Runtime_Seconds = round(spatiotemporal_runtime, 2)
)
write_csv(spatiotemporal_execution_summary, file.path(spatiotemporal_table_dir, "spatiotemporal_execution_summary.csv"))
spatiotemporal_table_files <- file.path(spatiotemporal_table_dir, c(paste0(names(spatiotemporal_tables), ".csv"), "spatiotemporal_data_inventory.csv", "spatiotemporal_model_inventory.csv", "spatiotemporal_table_inventory.csv", "spatiotemporal_figure_inventory.csv", "spatiotemporal_execution_summary.csv", "session_info.txt"))
stopifnot(all(file.exists(spatiotemporal_table_files)), all(file.exists(spatiotemporal_model_files)), all(file.exists(spatiotemporal_data_files)), all(file.exists(spatiotemporal_figure_files)))
print(spatiotemporal_execution_summary, width = Inf)
print(spatiotemporal_validation_checks, n = Inf)
print(spatiotemporal_estimation_summary, n = Inf)
invisible(gc())
cat("\n============================================================\n")
cat("SPATIOTEMPORAL MODELLING COMPLETED - VERSION 1.0\n")
cat("============================================================\n")
cat("Original observations:", nrow(spatiotemporal_data), "\n")
cat("Modelling observations:", nrow(spatiotemporal_model_data), "\n")
cat("Training observations:", nrow(spatiotemporal_training), "\n")
cat("Testing observations:", nrow(spatiotemporal_testing), "\n")
cat("Counties:", length(county_order), "\n")
cat("Primary models fitted:", sum(spatiotemporal_model_status$Fitted), "/", nrow(spatiotemporal_model_status), "\n")
cat("Rolling validation models fitted:", sum(rolling_model_status$Fitted), "/", nrow(rolling_model_status), "\n")
cat("Geographical models fitted:", sum(geographical_model_status$Fitted), "/", nrow(geographical_model_status), "\n")
cat("Selected model:", selected_spatiotemporal_model, "\n")
cat("Selected rolling RMSE:", round(eligible_rolling_models$RMSE[1], 4), "\n")
cat("Selected holdout RMSE:", round(selected_holdout_metrics$RMSE[1], 4), "\n")
cat("Selected holdout R-squared:", round(selected_holdout_metrics$R_Squared[1], 4), "\n")
cat("Estimated AR1 rho:", round(estimated_rho, 4), "\n")
cat("Empirical interval coverage:", round(prediction_interval_summary$Empirical_Coverage * 100, 2), "%\n")
cat("Analytical tables:", length(spatiotemporal_tables), "\n")
cat("Total CSV files:", length(spatiotemporal_table_files) - 1L, "\n")
cat("Figures:", length(spatiotemporal_figure_files), "\n")
cat("Model files:", length(spatiotemporal_model_files), "\n")
cat("Modelling datasets:", length(spatiotemporal_data_files), "\n")
cat("Failed validation checks:", sum(!spatiotemporal_validation_checks$Passed), "\n")
cat("Invalid CSV columns:", sum(spatiotemporal_csv_validation$Invalid_Columns), "\n")
cat("Execution time:", round(spatiotemporal_runtime, 2), "seconds\n")
cat("Tables directory:", spatiotemporal_table_dir, "\n")
cat("Figures directory:", spatiotemporal_figure_dir, "\n")
cat("Models directory:", spatiotemporal_model_dir, "\n")
cat("Modelling data directory:", spatiotemporal_data_dir, "\n")
cat("Results remain exploratory pending surveillance provenance verification.\n")
cat("Next stage: Script 09 - Malaria Transmission Dynamics.\n")
cat("============================================================\n")
if (any(!spatiotemporal_validation_checks$Passed)) warning("One or more spatiotemporal validation checks require review.")
if (any(!spatiotemporal_model_status$Fitted)) warning("One or more primary spatiotemporal models failed to fit.")
if (any(!rolling_model_status$Fitted)) warning("One or more rolling-origin validation models failed to fit.")
if (any(!geographical_model_status$Fitted)) warning("One or more geographical validation models failed to fit.")
