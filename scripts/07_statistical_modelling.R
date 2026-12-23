
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 07_statistical_modelling.R
# PURPOSE: Statistical Modelling and Risk Factor Analysis
# VERSION: 1.0
# ============================================================


# 1. Initialisation and Data Import ----
## 1.1. Libraries and Configuration ----
library(tidyverse)
library(here)
library(lubridate)
library(survey)
library(mgcv)
library(lme4)
library(broom)
library(broom.mixed)
library(performance)
library(pROC)
library(sf)
library(spdep)
library(scales)
modelling_start <- Sys.time()
set.seed(2026)
options(scipen = 999, survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
analytical_dir <- here("data/processed/analytical")
survey_model_dir <- here("data/processed/survey")
spatial_model_dir <- here("data/processed/spatial_analysis")
statistical_model_dir <- here("models/statistical")
statistical_data_dir <- here("data/processed/statistical")
statistical_table_dir <- here("outputs/tables/statistical")
statistical_figure_dir <- here("outputs/figures/statistical")
output_directories <- c(statistical_model_dir, statistical_data_dir, statistical_table_dir, statistical_figure_dir)
walk(output_directories, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))
training_end_year <- 2023L
minimum_sample_size <- 30L
significance_level <- 0.05
primary_colour <- "#176B87"
secondary_colour <- "#C96A35"
surveillance_caption <- "Exploratory modelling of supplied county-month data; provenance remains unverified."
survey_caption <- "KMIS 2020; observational associations, not causal effects."
saved_figures <- character()

## 1.2. Import Analytical Datasets ----
input_paths <- c(
  malaria_county_month = file.path(analytical_dir, "malaria_county_month.rds"),
  survey_risk_model_data = file.path(survey_model_dir, "survey_risk_model_data.rds"),
  spatial_weights_bundle = file.path(spatial_model_dir, "spatial_weights_bundle.rds"),
  county_spatial_model_data = file.path(spatial_model_dir, "county_spatial_model_data.rds")
)
if (any(!file.exists(input_paths))) stop("Missing input files: ", paste(input_paths[!file.exists(input_paths)], collapse = ", "))
malaria_county_month <- readRDS(input_paths[["malaria_county_month"]])
survey_risk_model_data <- readRDS(input_paths[["survey_risk_model_data"]])
spatial_weights_bundle <- readRDS(input_paths[["spatial_weights_bundle"]])
county_spatial_model_data <- readRDS(input_paths[["county_spatial_model_data"]])
statistical_input_inventory <- tibble(Dataset = names(input_paths), Size_MB = round(file.info(input_paths)$size / 1024^2, 2), Available = file.exists(input_paths))
print(statistical_input_inventory)

## 1.3. Analytical and Export Functions ----
numeric_scalar <- function(x) {
  if (is.null(x) || length(x) != 1L) return(NA_real_)
  result <- suppressWarnings(as.numeric(x))
  if (!is.finite(result)) return(NA_real_)
  result
}
safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L || n_distinct(x[valid]) < 2L || n_distinct(y[valid]) < 2L) return(NA_real_)
  suppressWarnings(cor(x[valid], y[valid], method = method))
}
safe_fit <- function(expression) {
  tryCatch(expression, error = function(e) e)
}
safe_predict <- function(model, newdata, ...) {
  if (inherits(model, "error")) return(rep(NA_real_, nrow(newdata)))
  result <- tryCatch(as.numeric(predict(model, newdata = newdata, ...)), error = function(e) rep(NA_real_, nrow(newdata)))
  if (length(result) != nrow(newdata)) return(rep(NA_real_, nrow(newdata)))
  result
}
safe_aic <- function(model) {
  if (inherits(model, "error")) return(NA_real_)
  tryCatch(numeric_scalar(AIC(model)), error = function(e) NA_real_)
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
theme_statistical <- function(base_size = 12) {
  theme_minimal(base_size = base_size) + theme(plot.title = element_text(face = "bold", colour = "#17324D", size = base_size + 3), plot.subtitle = element_text(colour = "#52616B"), plot.caption = element_text(hjust = 0, size = base_size - 2), plot.title.position = "plot", panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"), plot.margin = margin(15, 15, 15, 15))
}
save_statistical_plot <- function(plot, filename, width = 11, height = 8) {
  output_file <- file.path(statistical_figure_dir, paste0(filename, ".png"))
  ggsave(output_file, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  saved_figures <<- unique(c(saved_figures, output_file))
  invisible(output_file)
}
regression_metrics <- function(observed, predicted) {
  valid <- is.finite(observed) & is.finite(predicted)
  observed <- observed[valid]
  predicted <- predicted[valid]
  if (length(observed) < 2L) return(tibble(N = length(observed), RMSE = NA_real_, MAE = NA_real_, R_Squared = NA_real_, Bias = NA_real_, Correlation = NA_real_))
  denominator <- sum((observed - mean(observed))^2)
  tibble(N = length(observed), RMSE = sqrt(mean((observed - predicted)^2)), MAE = mean(abs(observed - predicted)), R_Squared = if (denominator > 0) 1 - sum((observed - predicted)^2) / denominator else NA_real_, Bias = mean(predicted - observed), Correlation = safe_cor(observed, predicted))
}
classification_metrics <- function(observed, predicted, weights = rep(1, length(observed))) {
  valid <- observed %in% c(0, 1) & is.finite(predicted) & is.finite(weights) & weights > 0
  observed <- observed[valid]
  predicted <- pmin(pmax(predicted[valid], 0.000001), 0.999999)
  weights <- weights[valid]
  if (length(observed) < 2L || n_distinct(observed) < 2L) return(tibble(N = length(observed), AUC_Unweighted = NA_real_, Brier_Score = NA_real_, Log_Loss = NA_real_, Observed_Prevalence = NA_real_, Mean_Prediction = NA_real_))
  auc_value <- tryCatch(as.numeric(pROC::auc(pROC::roc(observed, predicted, levels = c(0, 1), direction = "<", quiet = TRUE))), error = function(e) NA_real_)
  tibble(N = length(observed), AUC_Unweighted = auc_value, Brier_Score = weighted.mean((observed - predicted)^2, weights), Log_Loss = -weighted.mean(observed * log(predicted) + (1 - observed) * log(1 - predicted), weights), Observed_Prevalence = weighted.mean(observed, weights), Mean_Prediction = weighted.mean(predicted, weights))
}
extract_coefficients <- function(model, model_name, exponentiate = FALSE) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  result <- tryCatch({
    if (inherits(model, "merMod")) {
      broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE, conf.method = "Wald", exponentiate = exponentiate)
    } else if (inherits(model, "gam")) {
      broom::tidy(model, parametric = TRUE, conf.int = TRUE)
    } else {
      broom::tidy(model, conf.int = TRUE, exponentiate = exponentiate)
    }
  }, error = function(e) tibble(Status = conditionMessage(e)))
  result %>% mutate(Model = model_name, .before = 1)
}


# 2. County-Level Statistical Data Preparation ----
## 2.1. Prepare Incidence Modelling Dataset ----
message("Preparing county-month modelling data...")
required_county_variables <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density")
missing_county_variables <- setdiff(required_county_variables, names(malaria_county_month))
if (length(missing_county_variables)) stop("Missing county variables: ", paste(missing_county_variables, collapse = ", "))
county_model_data <- malaria_county_month %>% select(all_of(required_county_variables)) %>% mutate(county_id = as.character(county_id), date = as.Date(date), year = as.integer(year), month = as.integer(month)) %>% arrange(county_id, date)
stopifnot(!anyDuplicated(county_model_data[c("county_id", "date")]))
stopifnot(all(county_model_data$incidence_per_1000 >= 0, na.rm = TRUE))
county_model_data <- county_model_data %>% mutate(
  time_index = 12L * (year - min(year)) + month,
  seasonal_sin = sin(2 * pi * month / 12),
  seasonal_cos = cos(2 * pi * month / 12),
  log_incidence = log1p(incidence_per_1000),
  county_factor = factor(county_id),
  Data_Partition = if_else(year <= training_end_year, "Training", "Testing")
)
county_model_variables <- c("incidence_per_1000", "log_incidence", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "time_index", "seasonal_sin", "seasonal_cos")
county_missingness <- map_dfr(county_model_variables, function(variable) {
  x <- county_model_data[[variable]]
  tibble(Variable = variable, Observations = length(x), Missing = sum(!is.finite(x)), Missing_Percentage = mean(!is.finite(x)) * 100)
})
county_model_data <- county_model_data %>% filter(if_all(all_of(county_model_variables), ~ is.finite(.x)), !is.na(county_factor), !is.na(date))
county_training <- county_model_data %>% filter(Data_Partition == "Training")
county_testing <- county_model_data %>% filter(Data_Partition == "Testing")
stopifnot(nrow(county_training) > 0, nrow(county_testing) > 0, max(county_training$date) < min(county_testing$date))
stopifnot(all(unique(county_testing$county_id) %in% unique(county_training$county_id)))
county_partition_summary <- county_model_data %>% group_by(Data_Partition) %>% summarise(Observations = n(), Counties = n_distinct(county_id), First_Date = min(date), Last_Date = max(date), Mean_Incidence = mean(incidence_per_1000), SD_Incidence = sd(incidence_per_1000), .groups = "drop")
print(county_partition_summary)

## 2.2. Standardisation and Multicollinearity ----
county_predictors <- c("temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "time_index")
county_scaling_parameters <- map_dfr(county_predictors, function(variable) {
  tibble(Variable = variable, Centre = mean(county_training[[variable]]), Scale = sd(county_training[[variable]]))
})
if (any(!is.finite(county_scaling_parameters$Scale) | county_scaling_parameters$Scale <= 0)) stop("One or more county predictors have insufficient training variation.")
standardise_county_data <- function(data, parameters) {
  for (i in seq_len(nrow(parameters))) {
    variable <- parameters$Variable[i]
    data[[paste0(variable, "_z")]] <- (data[[variable]] - parameters$Centre[i]) / parameters$Scale[i]
  }
  data
}
county_training <- standardise_county_data(county_training, county_scaling_parameters)
county_testing <- standardise_county_data(county_testing, county_scaling_parameters)
county_model_data <- bind_rows(county_training, county_testing) %>% arrange(county_id, date)
county_correlation_matrix <- cor(county_training %>% select(all_of(county_predictors)), method = "spearman")
county_correlation_table <- as.data.frame(as.table(county_correlation_matrix)) %>% as_tibble() %>% rename(Variable_1 = Var1, Variable_2 = Var2, Correlation = Freq) %>% mutate(across(c(Variable_1, Variable_2), as.character))
county_high_correlations <- county_correlation_table %>% filter(Variable_1 < Variable_2, abs(Correlation) >= 0.80) %>% arrange(desc(abs(Correlation)))
county_vif <- map_dfr(county_predictors, function(variable) {
  other_variables <- setdiff(county_predictors, variable)
  fit <- lm(reformulate(other_variables, response = variable), data = county_training)
  r_squared <- summary(fit)$r.squared
  tibble(Variable = variable, VIF = if (r_squared < 1) 1 / (1 - r_squared) else Inf)
}) %>% mutate(Status = case_when(VIF >= 10 ~ "Severe multicollinearity", VIF >= 5 ~ "Moderate multicollinearity", TRUE ~ "Acceptable"))
plot_county_correlations <- ggplot(county_correlation_table, aes(Variable_1, Variable_2, fill = Correlation)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", Correlation)), size = 3.5) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) + labs(title = "County-level predictor correlations", subtitle = "Training observations only", x = NULL, y = NULL, caption = surveillance_caption) + theme_statistical() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_statistical_plot(plot_county_correlations, "01_county_predictor_correlations", 12, 10)
plot_county_vif <- ggplot(county_vif %>% filter(is.finite(VIF)), aes(reorder(Variable, VIF), VIF)) + geom_col(fill = primary_colour) + geom_hline(yintercept = c(5, 10), linetype = "dashed", colour = secondary_colour) + coord_flip() + labs(title = "Variance inflation factors", subtitle = "Training dataset", x = NULL, y = "VIF", caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_county_vif, "02_county_variance_inflation", 10, 7)
print(county_vif)


# 3. County-Level Regression Models ----
## 3.1. Baseline Models ----
message("Fitting county-level baseline models...")
county_baseline_mean <- mean(county_training$incidence_per_1000)
county_historical_means <- county_training %>% group_by(county_id) %>% summarise(Historical_Mean = mean(incidence_per_1000), .groups = "drop")
county_seasonal_means <- county_training %>% group_by(county_id, month) %>% summarise(Seasonal_Mean = mean(incidence_per_1000), .groups = "drop")
county_training <- county_training %>% left_join(county_historical_means, by = "county_id") %>% left_join(county_seasonal_means, by = c("county_id", "month"))
county_testing <- county_testing %>% left_join(county_historical_means, by = "county_id") %>% left_join(county_seasonal_means, by = c("county_id", "month"))
county_baseline_predictions <- bind_rows(
  county_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = county_baseline_mean, Model = "Historical overall mean"),
  county_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = Historical_Mean, Model = "Historical county mean"),
  county_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = Seasonal_Mean, Model = "Historical county-month mean")
)

## 3.2. Multiple Linear Regression ----
message("Fitting multiple linear regression models...")
county_lm_formulas <- list(
  LM_Climate = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + seasonal_sin + seasonal_cos + time_index_z,
  LM_Environment_No_Elevation = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z,
  LM_Environment = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + elevation_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z,
  LM_County_Fixed_Effects = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + seasonal_sin + seasonal_cos + time_index_z + county_factor,
  LM_Log_Environment = log_incidence ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + elevation_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z,
  LM_Log_No_Elevation = log_incidence ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z
)
county_lm_models <- map(county_lm_formulas, ~ safe_fit(lm(.x, data = county_training, na.action = na.fail)))
county_lm_coefficients <- imap_dfr(county_lm_models, ~ extract_coefficients(.x, .y))
county_lm_diagnostics <- imap_dfr(county_lm_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  tibble(Model = model_name, Observations = nobs(model), R_Squared = summary(model)$r.squared, Adjusted_R_Squared = summary(model)$adj.r.squared, Residual_SD = sigma(model), AIC = safe_aic(model), Response_Scale = if_else(str_detect(model_name, "Log"), "Log1p incidence", "Original incidence"), Rank_Deficient = model$rank < length(coef(model)), Status = "Fitted")
})

## 3.3. Generalised Additive Models ----
message("Fitting generalised additive models...")
county_gam_formulas <- list(
  GAM_Climate = incidence_per_1000 ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6),
  GAM_No_Elevation = incidence_per_1000 ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 6) + s(population_density_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6),
  GAM_Environment = incidence_per_1000 ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 6) + s(elevation_z, k = 6) + s(population_density_z, k = 5) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6),
  GAM_County = incidence_per_1000 ~ s(temperature_z, k = 6) + s(precipitation_z, k = 6) + s(ndvi_z, k = 6) + s(itn_coverage_z, k = 6) + seasonal_sin + seasonal_cos + s(time_index_z, k = 6) + s(county_factor, bs = "re")
)
county_gam_models <- map(county_gam_formulas, ~ safe_fit(mgcv::bam(.x, data = county_training, family = gaussian(), method = "fREML", discrete = TRUE, nthreads = 2, na.action = na.fail)))
county_gam_coefficients <- imap_dfr(county_gam_models, ~ extract_coefficients(.x, .y))
county_gam_smooths <- imap_dfr(county_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  smooth_table <- summary(model)$s.table
  if (is.null(smooth_table)) return(tibble(Model = model_name, Status = "No smooth terms"))
  as.data.frame(smooth_table) %>% rownames_to_column("Term") %>% as_tibble() %>% mutate(Model = model_name, .before = 1)
})
county_gam_diagnostics <- imap_dfr(county_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  tibble(Model = model_name, Observations = nobs(model), R_Squared = numeric_scalar(summary(model)$r.sq), Deviance_Explained = numeric_scalar(summary(model)$dev.expl), Effective_DF = sum(model$edf), AIC = safe_aic(model), Converged = isTRUE(model$converged), Status = "Fitted")
})
county_gam_basis_checks <- imap_dfr(county_gam_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  result <- tryCatch(mgcv::k.check(model, subsample = 3000, n.rep = 100), error = function(e) NULL)
  if (is.null(result)) return(tibble(Model = model_name, Status = "Basis diagnostic unavailable"))
  as.data.frame(result) %>% rownames_to_column("Term") %>% as_tibble() %>% mutate(Model = model_name, .before = 1)
})

## 3.4. Linear Mixed-Effects Models ----
message("Fitting county random-intercept models...")
county_mixed_formulas <- list(
  Mixed_Climate = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + seasonal_sin + seasonal_cos + time_index_z + (1 | county_factor),
  Mixed_No_Elevation = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z + (1 | county_factor),
  Mixed_Environment = incidence_per_1000 ~ temperature_z + precipitation_z + ndvi_z + itn_coverage_z + elevation_z + population_density_z + seasonal_sin + seasonal_cos + time_index_z + (1 | county_factor)
)
county_mixed_models <- map(county_mixed_formulas, ~ safe_fit(lmer(.x, data = county_training, REML = FALSE, control = lmerControl(optimizer = "bobyqa"), na.action = na.fail)))
county_mixed_coefficients <- imap_dfr(county_mixed_models, ~ extract_coefficients(.x, .y))
county_mixed_diagnostics <- imap_dfr(county_mixed_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  variance_components <- as.data.frame(VarCorr(model))
  county_variance <- sum(variance_components$vcov[variance_components$grp == "county_factor"])
  residual_variance <- sigma(model)^2
  convergence_messages <- model@optinfo$conv$lme4$messages
  tibble(Model = model_name, Observations = nobs(model), County_Variance = county_variance, Residual_Variance = residual_variance, ICC = county_variance / (county_variance + residual_variance), AIC = safe_aic(model), Singular = isSingular(model), Convergence_Warnings = if (is.null(convergence_messages)) "" else paste(convergence_messages, collapse = "; "), Status = "Fitted")
})

## 3.5. Temporal Holdout Predictions ----
message("Evaluating county models on held-out years...")
county_models <- c(county_lm_models, county_gam_models, county_mixed_models)
predict_county_model <- function(model, model_name, newdata) {
  predicted <- safe_predict(model, newdata)
  if (str_detect(model_name, "^LM_Log")) {
    smearing_factor <- if (inherits(model, "error")) NA_real_ else mean(exp(residuals(model)))
    predicted <- exp(predicted) * smearing_factor - 1
  }
  predicted
}
county_model_predictions <- imap_dfr(county_models, function(model, model_name) {
  predicted <- predict_county_model(model, model_name, county_testing)
  county_testing %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, Predicted = predicted, Model = model_name)
})
county_all_predictions <- bind_rows(county_baseline_predictions, county_model_predictions)
county_prediction_validity <- county_all_predictions %>% group_by(Model) %>% summarise(Observations = n(), Available_Predictions = sum(is.finite(Predicted)), Negative_Predictions = sum(Predicted < 0, na.rm = TRUE), .groups = "drop")
county_model_comparison <- county_all_predictions %>% group_by(Model) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup() %>% left_join(county_prediction_validity, by = "Model") %>% mutate(Complete_Predictions = Available_Predictions == Observations, Eligible = Complete_Predictions & Negative_Predictions == 0 & is.finite(RMSE)) %>% arrange(desc(Eligible), RMSE)
baseline_rmse <- county_model_comparison %>% filter(Model == "Historical county-month mean") %>% pull(RMSE)
county_model_comparison <- county_model_comparison %>% mutate(RMSE_Improvement_Percentage = if (length(baseline_rmse) == 1L && is.finite(baseline_rmse) && baseline_rmse > 0) (baseline_rmse - RMSE) / baseline_rmse * 100 else NA_real_)
county_annual_model_performance <- county_all_predictions %>% group_by(Model, year) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
county_geographical_model_performance <- county_all_predictions %>% group_by(Model, county_id, county) %>% group_modify(~ regression_metrics(.x$Observed, .x$Predicted)) %>% ungroup()
eligible_county_models <- county_model_comparison %>% filter(Eligible)
if (!nrow(eligible_county_models)) stop("No county model has complete and non-negative predictions.")
best_county_model_name <- eligible_county_models$Model[1]
county_model_selection <- tibble(Selected_Model = best_county_model_name, Criterion = "Lowest holdout RMSE among complete non-negative predictions", Validation_Period = paste(min(county_testing$year), max(county_testing$year), sep = "-"), Interpretation = "Retrospective model comparison; not independent final validation")
county_elevation_sensitivity <- tribble(
  ~Model_With_Elevation, ~Model_Without_Elevation,
  "LM_Environment", "LM_Environment_No_Elevation",
  "LM_Log_Environment", "LM_Log_No_Elevation",
  "GAM_Environment", "GAM_No_Elevation",
  "Mixed_Environment", "Mixed_No_Elevation"
) %>% left_join(county_model_comparison %>% select(Model_With_Elevation = Model, RMSE_With = RMSE, R2_With = R_Squared), by = "Model_With_Elevation") %>% left_join(county_model_comparison %>% select(Model_Without_Elevation = Model, RMSE_Without = RMSE, R2_Without = R_Squared), by = "Model_Without_Elevation") %>% mutate(RMSE_Difference = RMSE_Without - RMSE_With)
print(county_model_comparison, n = Inf, width = Inf)
print(county_elevation_sensitivity, width = Inf)


# 4. County Model Diagnostics and Visualisation ----
## 4.1. Residual Diagnostics ----
message("Assessing county model residuals...")
county_training_residuals <- imap_dfr(county_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble())
  fitted_values <- predict_county_model(model, model_name, county_training)
  county_training %>% transmute(county_id, county, date, year, month, Model = model_name, Observed = incidence_per_1000, Fitted = fitted_values, Residual = Observed - Fitted)
})
county_residual_summary <- county_training_residuals %>% group_by(Model) %>% summarise(Observations = n(), Mean_Residual = mean(Residual, na.rm = TRUE), Residual_SD = sd(Residual, na.rm = TRUE), Residual_Fitted_Correlation = safe_cor(Residual, Fitted), Absolute_Residual_Fitted_Correlation = safe_cor(abs(Residual), Fitted), .groups = "drop")
county_residual_temporal <- county_training_residuals %>% arrange(Model, county_id, date) %>% group_by(Model, county_id) %>% mutate(Lagged_Residual = lag(Residual), Month_Gap = 12 * (year - lag(year)) + month - lag(month)) %>% summarise(Lag1_Correlation = safe_cor(Residual[Month_Gap %in% 1], Lagged_Residual[Month_Gap %in% 1]), .groups = "drop")
county_temporal_diagnostics <- county_residual_temporal %>% group_by(Model) %>% summarise(Mean_Lag1_Correlation = mean(Lag1_Correlation, na.rm = TRUE), Median_Lag1_Correlation = median(Lag1_Correlation, na.rm = TRUE), Counties = sum(is.finite(Lag1_Correlation)), .groups = "drop")
county_order <- as.character(spatial_weights_bundle$county_order)
primary_weights <- spatial_weights_bundle$primary_weights
county_residual_spatial <- county_training_residuals %>% group_by(Model, county_id) %>% summarise(Mean_Residual = mean(Residual, na.rm = TRUE), .groups = "drop") %>% group_by(Model) %>% group_modify(function(data, key) {
  aligned <- data$Mean_Residual[match(county_order, data$county_id)]
  if (length(aligned) != length(county_order) || any(!is.finite(aligned)) || sd(aligned) < 0.00000001) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = "Insufficient residual variation"))
  test <- tryCatch(moran.mc(aligned, primary_weights, nsim = 999, alternative = "two.sided", zero.policy = TRUE), error = function(e) e)
  if (inherits(test, "error")) return(tibble(Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(test)))
  tibble(Morans_I = numeric_scalar(test$statistic), P_Value = numeric_scalar(test$p.value), Status = "Estimated")
}) %>% ungroup() %>% mutate(Adjusted_P = p.adjust(P_Value, method = "BH"))
print(county_temporal_diagnostics, n = Inf)
print(county_residual_spatial, n = Inf)

## 4.2. Model Performance Figures ----
plot_county_rmse <- ggplot(county_model_comparison %>% filter(is.finite(RMSE)), aes(reorder(Model, -RMSE), RMSE, fill = Eligible)) + geom_col() + coord_flip() + scale_fill_manual(values = c("TRUE" = primary_colour, "FALSE" = "grey70")) + labs(title = "County incidence model comparison", subtitle = "Temporal holdout performance", x = NULL, y = "RMSE per 1,000", fill = "Eligible", caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_county_rmse, "03_county_model_rmse", 12, 10)
plot_county_r2 <- ggplot(county_model_comparison %>% filter(is.finite(R_Squared)), aes(reorder(Model, R_Squared), R_Squared)) + geom_col(fill = primary_colour) + geom_hline(yintercept = 0, colour = "grey50") + coord_flip() + labs(title = "Out-of-sample coefficient of determination", subtitle = "Negative values indicate performance below the holdout mean benchmark", x = NULL, y = "Predictive R-squared", caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_county_r2, "04_county_model_r_squared", 12, 10)
best_county_predictions <- county_all_predictions %>% filter(Model == best_county_model_name)
plot_observed_predicted <- ggplot(best_county_predictions, aes(Observed, Predicted)) + geom_point(alpha = 0.35, colour = primary_colour) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = secondary_colour) + coord_equal() + labs(title = "Observed versus predicted malaria incidence", subtitle = best_county_model_name, x = "Observed incidence per 1,000", y = "Predicted incidence per 1,000", caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_observed_predicted, "05_county_observed_predicted", 9, 9)
county_monthly_predictions <- best_county_predictions %>% group_by(date) %>% summarise(Observed = mean(Observed), Predicted = mean(Predicted), .groups = "drop") %>% pivot_longer(c(Observed, Predicted), names_to = "Series", values_to = "Incidence")
plot_county_time_predictions <- ggplot(county_monthly_predictions, aes(date, Incidence, colour = Series)) + geom_line(linewidth = 1) + geom_point(size = 1.5) + scale_colour_manual(values = c("Observed" = primary_colour, "Predicted" = secondary_colour)) + labs(title = "Monthly observed and predicted incidence", subtitle = paste(best_county_model_name, "| Equal-weight county averages"), x = NULL, y = "Mean incidence per 1,000", colour = NULL, caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_county_time_predictions, "06_county_temporal_predictions", 12, 7)
selected_residual_model <- county_model_comparison %>% filter(Eligible, Model %in% names(county_models)) %>% slice_head(n = 1) %>% pull(Model)
if (length(selected_residual_model)) {
  residual_plot_data <- county_training_residuals %>% filter(Model == selected_residual_model, is.finite(Residual), is.finite(Fitted))
  if (nrow(residual_plot_data) > 0) {
    plot_residual_fitted <- ggplot(residual_plot_data, aes(Fitted, Residual)) + geom_point(alpha = 0.2, colour = primary_colour) + geom_hline(yintercept = 0, linetype = "dashed", colour = secondary_colour) + geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black") + labs(title = "Residuals versus fitted values", subtitle = selected_residual_model, x = "Fitted incidence", y = "Residual", caption = surveillance_caption) + theme_statistical()
    save_statistical_plot(plot_residual_fitted, "07_county_residuals_fitted", 10, 7)
    plot_residual_qq <- ggplot(residual_plot_data, aes(sample = Residual)) + stat_qq(colour = primary_colour, alpha = 0.35) + stat_qq_line(colour = secondary_colour) + labs(title = "Normal Q-Q plot of incidence residuals", subtitle = selected_residual_model, x = "Theoretical quantiles", y = "Sample quantiles", caption = surveillance_caption) + theme_statistical()
    save_statistical_plot(plot_residual_qq, "08_county_residual_qq", 9, 8)
  }
}
plot_elevation_sensitivity <- county_elevation_sensitivity %>% select(Model = Model_With_Elevation, With_Elevation = RMSE_With, Without_Elevation = RMSE_Without) %>% pivot_longer(-Model, names_to = "Specification", values_to = "RMSE") %>% ggplot(aes(Model, RMSE, fill = Specification)) + geom_col(position = "dodge") + coord_flip() + scale_fill_manual(values = c("With_Elevation" = primary_colour, "Without_Elevation" = secondary_colour)) + labs(title = "Sensitivity to the elevation predictor", subtitle = "Comparison using the same temporal holdout observations", x = NULL, y = "RMSE", fill = NULL, caption = surveillance_caption) + theme_statistical()
save_statistical_plot(plot_elevation_sensitivity, "09_elevation_sensitivity", 11, 8)

## 4.3. Geographical Prediction Errors ----
best_county_errors <- county_geographical_model_performance %>% filter(Model == best_county_model_name)
county_error_spatial <- county_spatial_model_data %>% select(county_id) %>% mutate(county_id = as.character(county_id)) %>% left_join(best_county_errors, by = "county_id", relationship = "one-to-one")
plot_county_error_map <- ggplot(county_error_spatial) + geom_sf(aes(fill = RMSE), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = "magma", name = "RMSE") + labs(title = "Geographical distribution of prediction errors", subtitle = best_county_model_name, caption = surveillance_caption) + theme_statistical() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save_statistical_plot(plot_county_error_map, "10_county_prediction_error_map", 10, 9)
plot_county_bias_map <- ggplot(county_error_spatial) + geom_sf(aes(fill = Bias), colour = "white", linewidth = 0.25) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Bias") + labs(title = "Geographical distribution of prediction bias", subtitle = "Positive values indicate overprediction", caption = surveillance_caption) + theme_statistical() + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save_statistical_plot(plot_county_bias_map, "11_county_prediction_bias_map", 10, 9)


# 5. Individual-Level Malaria Risk Data Preparation ----
## 5.1. Identify Survey Variables ----
message("Preparing individual-level malaria risk models...")
required_survey_variables <- c("cluster_id", "survey_weight", "survey_psu", "survey_stratum", "candidate_eligible", "malaria_microscopy", "malaria_rdt")
missing_survey_variables <- setdiff(required_survey_variables, names(survey_risk_model_data))
if (length(missing_survey_variables)) stop("Missing survey variables: ", paste(missing_survey_variables, collapse = ", "))
find_variable <- function(candidates, data) {
  available <- candidates[candidates %in% names(data)]
  if (!length(available)) return(NA_character_)
  available[1]
}
survey_variable_candidates <- list(
  age_group = c("age_group", "age_group_candidate", "age_category"),
  sex = c("sex", "child_sex", "gender"),
  residence = c("residence", "residence_type"),
  wealth = c("wealth", "wealth_quintile", "wealth_index"),
  endemicity = c("endemicity_zone", "endemicity"),
  region = c("survey_region", "region"),
  itn_use = c("slept_under_itn"),
  environmental_elevation = c("Elevation", "elevation"),
  environmental_temperature = c("Mean_Temperature_2020", "mean_temperature_2020"),
  environmental_rainfall = c("Rainfall_2020", "rainfall_2020"),
  environmental_evi = c("Enhanced_Vegetation_Index_2020", "enhanced_vegetation_index_2020"),
  environmental_population = c("UN_Population_Density_2020", "un_population_density_2020")
)
survey_variable_mapping <- imap_dfr(survey_variable_candidates, function(candidates, variable) {
  source_variable <- find_variable(candidates, survey_risk_model_data)
  tibble(Model_Variable = variable, Source_Variable = source_variable, Available = !is.na(source_variable))
})
print(survey_variable_mapping, n = Inf)

## 5.2. Recode and Validate Survey Predictors ----
survey_statistical_data <- survey_risk_model_data %>% mutate(cluster_id = as.character(cluster_id))
stopifnot(all(is.finite(survey_statistical_data$survey_weight)), all(survey_statistical_data$survey_weight > 0), !anyNA(survey_statistical_data$survey_psu), !anyNA(survey_statistical_data$survey_stratum))
categorical_predictors <- c("age_group", "sex", "residence", "wealth", "endemicity", "region", "itn_use")
environmental_predictors <- c("environmental_elevation", "environmental_temperature", "environmental_rainfall", "environmental_evi", "environmental_population")
for (i in seq_len(nrow(survey_variable_mapping))) {
  model_variable <- survey_variable_mapping$Model_Variable[i]
  source_variable <- survey_variable_mapping$Source_Variable[i]
  if (!is.na(source_variable)) {
    source_values <- survey_risk_model_data[[source_variable]]
    if (model_variable %in% categorical_predictors) {
      if (inherits(source_values, "haven_labelled")) source_values <- haven::as_factor(source_values)
      survey_statistical_data[[model_variable]] <- factor(as.character(source_values))
    } else {
      survey_statistical_data[[model_variable]] <- suppressWarnings(as.numeric(as.character(source_values)))
    }
  }
}
survey_candidate_data <- survey_statistical_data %>% filter(candidate_eligible %in% TRUE)
available_categorical_predictors <- intersect(categorical_predictors, names(survey_candidate_data))
available_environmental_predictors <- intersect(environmental_predictors, names(survey_candidate_data))
survey_reference_categories <- c(age_group = "6-59 months", sex = "female", residence = "rural", wealth = "poorest", itn_use = "0")
for (variable in intersect(names(survey_reference_categories), available_categorical_predictors)) {
  existing_levels <- levels(survey_statistical_data[[variable]])
  matched_level <- existing_levels[str_to_lower(str_squish(existing_levels)) == str_to_lower(survey_reference_categories[[variable]])]
  if (length(matched_level) == 1L) survey_statistical_data[[variable]] <- relevel(survey_statistical_data[[variable]], ref = matched_level)
}
survey_candidate_data <- survey_statistical_data %>% filter(candidate_eligible %in% TRUE)
survey_predictor_missingness <- map_dfr(c(available_categorical_predictors, available_environmental_predictors), function(variable) {
  x <- survey_candidate_data[[variable]]
  missing <- if (is.numeric(x)) !is.finite(x) else is.na(x)
  tibble(Variable = variable, Observations = length(x), Missing = sum(missing), Missing_Percentage = mean(missing) * 100, Unique_Values = n_distinct(x[!missing]))
})
survey_predictor_distribution <- map_dfr(available_categorical_predictors, function(variable) {
  survey_candidate_data %>% count(Category = as.character(.data[[variable]]), name = "Observations") %>% mutate(Variable = variable, .before = 1)
})
survey_predictor_references <- map_dfr(available_categorical_predictors, function(variable) {
  available_levels <- levels(survey_statistical_data[[variable]])
  tibble(Variable = variable, Reference = if (length(available_levels)) available_levels[1] else NA_character_, Levels = length(available_levels))
})
usable_survey_predictors <- survey_predictor_missingness %>% filter(Missing_Percentage <= 20, Unique_Values >= 2) %>% pull(Variable)
survey_scaling_parameters <- map_dfr(intersect(available_environmental_predictors, usable_survey_predictors), function(variable) {
  x <- survey_candidate_data[[variable]]
  tibble(Variable = variable, Centre = mean(x, na.rm = TRUE), Scale = sd(x, na.rm = TRUE))
})
if (nrow(survey_scaling_parameters)) {
  for (i in seq_len(nrow(survey_scaling_parameters))) {
    variable <- survey_scaling_parameters$Variable[i]
    scale_value <- survey_scaling_parameters$Scale[i]
    if (is.finite(scale_value) && scale_value > 0) survey_statistical_data[[paste0(variable, "_z")]] <- (survey_statistical_data[[variable]] - survey_scaling_parameters$Centre[i]) / scale_value
  }
}
survey_candidate_data <- survey_statistical_data %>% filter(candidate_eligible %in% TRUE)
survey_outcome_summary <- map_dfr(c("malaria_microscopy", "malaria_rdt"), function(outcome) {
  x <- survey_candidate_data[[outcome]]
  tibble(Outcome = outcome, Eligible_Children = length(x), Valid_Results = sum(x %in% c(0, 1)), Positive = sum(x == 1, na.rm = TRUE), Negative = sum(x == 0, na.rm = TRUE), Unweighted_Prevalence = mean(x[x %in% c(0, 1)]))
})
print(survey_predictor_missingness, n = Inf)
print(survey_predictor_references, n = Inf)
print(survey_outcome_summary)


# 6. Survey-Weighted Logistic Regression ----
## 6.1. Survey Design and Model Specifications ----
message("Constructing survey-weighted regression models...")
survey_full_design <- svydesign(ids = ~survey_psu, strata = ~survey_stratum, weights = ~survey_weight, data = survey_statistical_data, nest = TRUE)
survey_candidate_design <- subset(survey_full_design, candidate_eligible %in% TRUE)
survey_core_predictors <- intersect(c("age_group", "sex", "residence", "wealth"), usable_survey_predictors)
survey_geographical_predictors <- intersect("endemicity", usable_survey_predictors)
survey_intervention_predictors <- intersect("itn_use", usable_survey_predictors)
survey_environmental_terms <- intersect(paste0(intersect(available_environmental_predictors, usable_survey_predictors), "_z"), names(survey_statistical_data))
survey_environmental_terms <- setdiff(survey_environmental_terms, "environmental_elevation_z")
if (!length(survey_core_predictors)) stop("No usable core survey predictors were identified.")
survey_specifications <- list(
  Core = survey_core_predictors,
  Geography = unique(c(survey_core_predictors, survey_geographical_predictors)),
  Intervention = unique(c(survey_core_predictors, survey_geographical_predictors, survey_intervention_predictors)),
  Environment = unique(c(survey_core_predictors, survey_geographical_predictors, survey_intervention_predictors, survey_environmental_terms))
)
survey_specification_table <- imap_dfr(survey_specifications, function(predictors, specification) {
  tibble(Specification = specification, Predictors = paste(predictors, collapse = " + "), Number_Of_Predictors = length(predictors))
})
survey_outcomes <- c("malaria_microscopy", "malaria_rdt")
survey_model_grid <- expand_grid(Outcome = survey_outcomes, Specification = names(survey_specifications)) %>% mutate(Model = paste(Outcome, Specification, sep = "_"))

## 6.2. Fit Survey-Weighted Models ----
survey_weighted_models <- list()
survey_model_sample_records <- list()
for (i in seq_len(nrow(survey_model_grid))) {
  outcome <- survey_model_grid$Outcome[i]
  specification <- survey_model_grid$Specification[i]
  model_name <- survey_model_grid$Model[i]
  predictors <- survey_specifications[[specification]]
  model_variables <- c(outcome, predictors)
  valid <- complete.cases(survey_candidate_design$variables[, model_variables, drop = FALSE]) & survey_candidate_design$variables[[outcome]] %in% c(0, 1)
  domain <- survey_candidate_design[valid, ]
  n <- nrow(domain$variables)
  events <- sum(domain$variables[[outcome]] == 1)
  non_events <- sum(domain$variables[[outcome]] == 0)
  survey_model_sample_records[[model_name]] <- tibble(Model = model_name, Outcome = outcome, Specification = specification, Observations = n, Positive = events, Negative = non_events, Clusters = n_distinct(domain$variables$cluster_id), Design_DF = degf(domain))
  if (n < minimum_sample_size || events < 20L || non_events < 20L) {
    survey_weighted_models[[model_name]] <- simpleError("Insufficient observations or outcome events")
    next
  }
  varying_predictors <- predictors[vapply(domain$variables[predictors], function(x) n_distinct(x) > 1L, logical(1))]
  if (!length(varying_predictors)) {
    survey_weighted_models[[model_name]] <- simpleError("No varying predictors")
    next
  }
  formula <- reformulate(varying_predictors, response = outcome)
  survey_weighted_models[[model_name]] <- safe_fit(svyglm(formula, design = domain, family = quasibinomial()))
}
survey_model_samples <- bind_rows(survey_model_sample_records)
survey_weighted_coefficients <- imap_dfr(survey_weighted_models, ~ extract_coefficients(.x, .y, exponentiate = TRUE))
survey_weighted_coefficients <- survey_weighted_coefficients %>% left_join(survey_model_grid, by = "Model", relationship = "many-to-one")
survey_weighted_diagnostics <- imap_dfr(survey_weighted_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  tibble(Model = model_name, Observations = nobs(model), Parameters = length(coef(model)), Converged = isTRUE(model$converged), Rank_Deficient = model$rank < length(coef(model)), Maximum_Absolute_Coefficient = max(abs(coef(model)), na.rm = TRUE), Residual_DF = model$df.residual, Status = "Fitted")
})
survey_weighted_model_fit <- imap_dfr(survey_weighted_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Status = conditionMessage(model)))
  observed <- model$y
  predicted <- as.numeric(fitted(model))
  model_weights <- as.numeric(weights(model, type = "prior"))
  classification_metrics(observed, predicted, model_weights) %>% mutate(Model = model_name, Evaluation = "Apparent in-sample performance", .before = 1)
})
print(survey_model_samples, n = Inf, width = Inf)
print(survey_weighted_diagnostics, n = Inf, width = Inf)

## 6.3. Adjusted Odds Ratio Figures ----
if (all(c("term", "estimate", "conf.low", "conf.high") %in% names(survey_weighted_coefficients))) {
  for (outcome in survey_outcomes) {
    forest_data <- survey_weighted_coefficients %>% filter(Outcome == outcome, Specification == "Intervention", term != "(Intercept)", is.finite(estimate), is.finite(conf.low), is.finite(conf.high), estimate > 0, conf.low > 0, conf.high > 0)
    if (nrow(forest_data) > 0) {
      plot_survey_forest <- ggplot(forest_data, aes(reorder(term, estimate), estimate)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") + geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.15, colour = primary_colour) + geom_point(size = 3, colour = primary_colour) + coord_flip() + scale_y_log10() + labs(title = paste("Adjusted odds ratios:", str_remove(outcome, "malaria_")), subtitle = "Survey-weighted logistic regression; 95% confidence intervals", x = NULL, y = "Adjusted odds ratio (log scale)", caption = survey_caption) + theme_statistical()
      save_statistical_plot(plot_survey_forest, paste0("12_survey_forest_", outcome), 12, 10)
    }
  }
}


# 7. Multilevel Logistic Regression ----
## 7.1. Cluster-Level Training and Testing Partitions ----
message("Constructing cluster-disjoint survey validation partitions...")
survey_cluster_frame <- survey_candidate_data %>% distinct(cluster_id)
set.seed(2026)
survey_training_clusters <- sample(survey_cluster_frame$cluster_id, size = floor(0.75 * nrow(survey_cluster_frame)), replace = FALSE)
survey_testing_clusters <- setdiff(survey_cluster_frame$cluster_id, survey_training_clusters)
stopifnot(length(intersect(survey_training_clusters, survey_testing_clusters)) == 0L)
survey_candidate_data <- survey_candidate_data %>% mutate(Validation_Partition = if_else(cluster_id %in% survey_training_clusters, "Training", "Testing"), cluster_factor = factor(cluster_id))
survey_cluster_partition_summary <- survey_candidate_data %>% group_by(Validation_Partition) %>% summarise(Observations = n(), Clusters = n_distinct(cluster_id), Valid_Microscopy = sum(malaria_microscopy %in% c(0, 1)), Valid_RDT = sum(malaria_rdt %in% c(0, 1)), Microscopy_Positive = sum(malaria_microscopy == 1, na.rm = TRUE), RDT_Positive = sum(malaria_rdt == 1, na.rm = TRUE), .groups = "drop")
survey_validation_predictors <- unique(c(survey_core_predictors, survey_geographical_predictors, survey_intervention_predictors))
survey_validation_predictors <- survey_validation_predictors[vapply(survey_candidate_data[survey_validation_predictors], function(x) n_distinct(x[!is.na(x)]) > 1L, logical(1))]
print(survey_cluster_partition_summary)

## 7.2. Fit Multilevel and Ordinary Logistic Models ----
message("Fitting individual-level logistic models...")
survey_multilevel_models <- list()
survey_validation_models <- list()
survey_validation_predictions_list <- list()
survey_multilevel_sample_records <- list()
for (outcome in survey_outcomes) {
  predictors <- survey_validation_predictors
  complete_data <- survey_candidate_data %>% filter(.data[[outcome]] %in% c(0, 1), if_all(all_of(predictors), ~ !is.na(.x)))
  training_data <- complete_data %>% filter(Validation_Partition == "Training") %>% droplevels()
  testing_data <- complete_data %>% filter(Validation_Partition == "Testing")
  if (nrow(training_data) < minimum_sample_size || n_distinct(training_data[[outcome]]) < 2L || n_distinct(training_data$cluster_factor) < 2L) next
  predictors <- predictors[vapply(training_data[predictors], function(x) n_distinct(x) > 1L, logical(1))]
  if (!length(predictors)) next
  fixed_formula <- reformulate(predictors, response = outcome)
  mixed_formula <- as.formula(paste(outcome, "~", paste(predictors, collapse = " + "), "+ (1 | cluster_factor)"))
  ordinary_model <- safe_fit(glm(fixed_formula, data = training_data, family = binomial()))
  multilevel_model <- safe_fit(glmer(mixed_formula, data = training_data, family = binomial(), nAGQ = 1, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))))
  ordinary_name <- paste0(outcome, "_Ordinary")
  mixed_name <- paste0(outcome, "_Multilevel")
  survey_validation_models[[ordinary_name]] <- ordinary_model
  survey_validation_models[[mixed_name]] <- multilevel_model
  full_model_data <- complete_data %>% droplevels()
  full_predictors <- predictors[vapply(full_model_data[predictors], function(x) n_distinct(x) > 1L, logical(1))]
  full_mixed_formula <- as.formula(paste(outcome, "~", paste(full_predictors, collapse = " + "), "+ (1 | cluster_factor)"))
  survey_multilevel_models[[outcome]] <- safe_fit(glmer(full_mixed_formula, data = full_model_data, family = binomial(), nAGQ = 1, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))))
  ordinary_predictions <- safe_predict(ordinary_model, testing_data, type = "response")
  multilevel_predictions <- safe_predict(multilevel_model, testing_data, type = "response", re.form = NA, allow.new.levels = TRUE)
  survey_validation_predictions_list[[ordinary_name]] <- tibble(Outcome = outcome, Model = ordinary_name, Observed = testing_data[[outcome]], Predicted = ordinary_predictions, Weight = testing_data$survey_weight)
  survey_validation_predictions_list[[mixed_name]] <- tibble(Outcome = outcome, Model = mixed_name, Observed = testing_data[[outcome]], Predicted = multilevel_predictions, Weight = testing_data$survey_weight)
  survey_multilevel_sample_records[[outcome]] <- tibble(Outcome = outcome, Full_Sample = nrow(full_model_data), Training_Sample = nrow(training_data), Testing_Sample = nrow(testing_data), Training_Clusters = n_distinct(training_data$cluster_id), Testing_Clusters = n_distinct(testing_data$cluster_id), Training_Events = sum(training_data[[outcome]] == 1), Testing_Events = sum(testing_data[[outcome]] == 1))
}
survey_multilevel_samples <- bind_rows(survey_multilevel_sample_records)
survey_multilevel_coefficients <- imap_dfr(survey_multilevel_models, ~ extract_coefficients(.x, .y, exponentiate = TRUE))
survey_multilevel_diagnostics <- imap_dfr(survey_multilevel_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Outcome = model_name, Status = conditionMessage(model)))
  variance_components <- as.data.frame(VarCorr(model))
  cluster_variance <- sum(variance_components$vcov[variance_components$grp == "cluster_factor"])
  convergence_messages <- model@optinfo$conv$lme4$messages
  tibble(Outcome = model_name, Observations = nobs(model), Cluster_Variance = cluster_variance, Latent_Scale_ICC = cluster_variance / (cluster_variance + pi^2 / 3), Median_Odds_Ratio = exp(qnorm(0.75) * sqrt(2 * cluster_variance)), AIC = safe_aic(model), Singular = isSingular(model), Convergence_Warnings = if (is.null(convergence_messages)) "" else paste(convergence_messages, collapse = "; "), Status = "Fitted")
})
survey_validation_predictions <- bind_rows(survey_validation_predictions_list)
if (nrow(survey_validation_predictions) > 0) {
  survey_validation_performance <- survey_validation_predictions %>% group_by(Outcome, Model) %>% group_modify(~ classification_metrics(.x$Observed, .x$Predicted, .x$Weight)) %>% ungroup()
  survey_prediction_coverage <- survey_validation_predictions %>% group_by(Outcome, Model) %>% summarise(Observations = n(), Available = sum(is.finite(Predicted)), Missing = sum(!is.finite(Predicted)), .groups = "drop")
  survey_validation_performance <- survey_validation_performance %>% left_join(survey_prediction_coverage, by = c("Outcome", "Model"))
} else {
  survey_validation_performance <- tibble(Status = "No validation predictions available")
  survey_prediction_coverage <- tibble(Status = "No validation predictions available")
}
print(survey_multilevel_diagnostics, n = Inf, width = Inf)
print(survey_validation_performance, n = Inf, width = Inf)

## 7.3. Survey Discrimination and Calibration ----
survey_calibration <- tibble()
survey_roc_curves <- tibble()
if (nrow(survey_validation_predictions) > 0) {
  survey_calibration <- survey_validation_predictions %>% filter(is.finite(Predicted), Weight > 0) %>% group_by(Outcome, Model) %>% mutate(Prediction_Group = ntile(Predicted, 10)) %>% group_by(Outcome, Model, Prediction_Group) %>% summarise(Observations = n(), Mean_Prediction = weighted.mean(Predicted, Weight), Observed_Prevalence = weighted.mean(Observed, Weight), .groups = "drop")
  survey_roc_curves <- survey_validation_predictions %>% filter(is.finite(Predicted)) %>% group_by(Outcome, Model) %>% group_modify(function(data, key) {
    if (n_distinct(data$Observed) < 2L) return(tibble(False_Positive_Rate = numeric(), True_Positive_Rate = numeric()))
    roc_object <- pROC::roc(data$Observed, data$Predicted, levels = c(0, 1), direction = "<", quiet = TRUE)
    tibble(False_Positive_Rate = 1 - roc_object$specificities, True_Positive_Rate = roc_object$sensitivities)
  }) %>% ungroup()
}
if (nrow(survey_calibration) > 0) {
  plot_survey_calibration <- ggplot(survey_calibration, aes(Mean_Prediction, Observed_Prevalence, colour = Model)) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") + geom_line() + geom_point(size = 2.5) + facet_wrap(~Outcome) + scale_x_continuous(labels = label_percent()) + scale_y_continuous(labels = label_percent()) + labs(title = "Malaria risk model calibration", subtitle = "Held-out survey clusters; weighted descriptive calibration", x = "Mean predicted probability", y = "Observed weighted positivity", colour = NULL, caption = survey_caption) + theme_statistical()
  save_statistical_plot(plot_survey_calibration, "13_survey_calibration", 12, 8)
}
if (nrow(survey_roc_curves) > 0) {
  plot_survey_roc <- ggplot(survey_roc_curves, aes(False_Positive_Rate, True_Positive_Rate, colour = Model)) + geom_path(linewidth = 0.9) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") + facet_wrap(~Outcome) + coord_equal() + labs(title = "Malaria risk model discrimination", subtitle = "Unweighted ROC curves from held-out survey clusters", x = "False positive rate", y = "True positive rate", colour = NULL, caption = survey_caption) + theme_statistical()
  save_statistical_plot(plot_survey_roc, "14_survey_roc_curves", 12, 8)
}
if (all(c("term", "estimate", "conf.low", "conf.high") %in% names(survey_multilevel_coefficients))) {
  multilevel_forest_data <- survey_multilevel_coefficients %>% filter(term != "(Intercept)", is.finite(estimate), is.finite(conf.low), is.finite(conf.high), estimate > 0, conf.low > 0, conf.high > 0)
  if (nrow(multilevel_forest_data) > 0) {
    plot_multilevel_forest <- ggplot(multilevel_forest_data, aes(reorder(term, estimate), estimate)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") + geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.15, colour = primary_colour) + geom_point(size = 2.5, colour = primary_colour) + coord_flip() + scale_y_log10() + facet_wrap(~Model, scales = "free_y") + labs(title = "Multilevel malaria risk factor associations", subtitle = "Unweighted cluster random-intercept logistic models", x = NULL, y = "Conditional odds ratio", caption = survey_caption) + theme_statistical()
    save_statistical_plot(plot_multilevel_forest, "15_multilevel_odds_ratios", 14, 11)
  }
}


# 8. Model Validation and Methodological Review ----
## 8.1. Model Estimation Status ----
model_status_table <- function(models, family) {
  imap_dfr(models, function(model, model_name) {
    tibble(Model = model_name, Family = family, Fitted = !inherits(model, "error"), Status = if (inherits(model, "error")) conditionMessage(model) else "Fitted")
  })
}
statistical_model_status <- bind_rows(
  model_status_table(county_lm_models, "Linear regression"),
  model_status_table(county_gam_models, "Generalised additive model"),
  model_status_table(county_mixed_models, "Linear mixed-effects"),
  model_status_table(survey_weighted_models, "Survey-weighted logistic regression"),
  model_status_table(survey_multilevel_models, "Multilevel logistic regression"),
  model_status_table(survey_validation_models, "Cluster holdout logistic regression")
)
statistical_estimation_summary <- statistical_model_status %>% group_by(Family) %>% summarise(Attempted = n(), Fitted = sum(Fitted), Failed = sum(!Fitted), .groups = "drop")
statistical_validation_checks <- tibble(
  Check = c(
    "County-month identifiers are unique",
    "Training precedes testing",
    "All testing counties occur in training",
    "County scaling estimated from training data",
    "County holdout predictions available",
    "Selected county predictions complete",
    "Selected county predictions non-negative",
    "Survey weights are positive and finite",
    "Survey cluster partitions do not overlap",
    "Both survey outcomes have positive and negative observations",
    "Survey-weighted models available for both outcomes",
    "Multilevel models available for both outcomes",
    "Cluster holdout predictions available",
    "Survey validation probabilities within zero and one"
  ),
  Passed = c(
    !anyDuplicated(county_model_data[c("county_id", "date")]),
    max(county_training$date) < min(county_testing$date),
    all(unique(county_testing$county_id) %in% unique(county_training$county_id)),
    all(is.finite(county_scaling_parameters$Scale) & county_scaling_parameters$Scale > 0),
    nrow(county_all_predictions) > 0,
    nrow(best_county_predictions) == nrow(county_testing) && all(is.finite(best_county_predictions$Predicted)),
    all(best_county_predictions$Predicted >= 0),
    all(is.finite(survey_statistical_data$survey_weight) & survey_statistical_data$survey_weight > 0),
    length(intersect(survey_training_clusters, survey_testing_clusters)) == 0L,
    all(survey_outcome_summary$Positive > 0 & survey_outcome_summary$Negative > 0),
    all(map_lgl(survey_outcomes, function(outcome) any(str_starts(names(survey_weighted_models), outcome) & !map_lgl(survey_weighted_models, ~ inherits(.x, "error"))))),
    all(survey_outcomes %in% names(survey_multilevel_models)) && all(!map_lgl(survey_multilevel_models, ~ inherits(.x, "error"))),
    nrow(survey_validation_predictions) > 0 && any(is.finite(survey_validation_predictions$Predicted)),
    nrow(survey_validation_predictions) > 0 && any(is.finite(survey_validation_predictions$Predicted)) && all(survey_validation_predictions$Predicted >= 0 & survey_validation_predictions$Predicted <= 1, na.rm = TRUE)
  )
) %>% mutate(Status = if_else(Passed, "Pass", "Review required"))

## 8.2. Methodological Notes ----
statistical_methodological_notes <- tribble(
  ~Component, ~Method, ~Limitation,
  "County outcome", "Continuous monthly incidence per 1000", "Case counts and population denominators unavailable",
  "Temporal validation", "Training through 2023; testing from 2024 onwards", "Holdout used for model comparison, not independent final validation",
  "Predictor availability", "Observed contemporaneous environmental covariates", "Retrospective conditional prediction, not genuine future forecasting",
  "Standardisation", "County predictor means and standard deviations estimated from training data", "Coefficients describe one training standard deviation changes",
  "Baseline models", "Historical overall, county and county-calendar-month means", "Training historical averages only",
  "Linear regression", "Ordinary least squares", "Repeated observations and temporal dependence limit conventional inference",
  "Log transformation", "Log1p outcome and residual smearing correction", "Smearing assumes a broadly comparable residual distribution",
  "GAM", "Penalised regression splines estimated using bam", "Smooth extrapolation beyond training years requires caution",
  "Mixed-effects regression", "County random intercept", "Does not explicitly model serial correlation",
  "Elevation sensitivity", "Compare specifications with and without elevation", "Supplied elevation values and surveillance provenance remain questionable",
  "Model selection", "Lowest holdout RMSE with complete non-negative predictions", "Selection is provisional and may be optimistic",
  "Survey outcomes", "Separate microscopy and RDT positivity", "No pooling of diagnostic outcomes",
  "Survey-weighted regression", "Quasibinomial survey GLM", "Survey design reconstructed from prepared candidate and tested records",
  "Survey complete cases", "Model-specific complete observations", "Differences between specifications may reflect sample composition",
  "Survey covariates", "Demographic, socioeconomic, endemicity and intervention variables", "Observational associations do not establish causal effects",
  "Survey environment", "Selected 2020 cluster environmental covariates", "Displaced GPS and temporal measurement uncertainty",
  "Survey predictor screening", "Exclude variables with more than 20 percent missing or no variation", "Exploratory threshold; missing-data mechanisms not established",
  "Multilevel logistic regression", "Unweighted cluster random-intercept models", "Not equivalent to complex-survey population inference",
  "Survey validation", "Random 75/25 cluster-disjoint partition", "Not a geographically blocked external validation",
  "Unseen cluster prediction", "Random effects set to zero", "Conditional prediction for a typical cluster, not marginal integration",
  "Survey discrimination", "Unweighted ROC AUC", "Not a design-adjusted population AUC",
  "Survey calibration", "Weighted descriptive Brier score and calibration groups", "No design-based uncertainty intervals",
  "Spatial residuals", "Permutation Moran statistic on mean training residuals", "Does not test all monthly spatiotemporal dependencies",
  "Public disclosure", "Aggregate analytical tables and county-level predictions", "Survey microdata and fitted survey objects must remain private"
)
statistical_readiness_summary <- tibble(
  Component = c("County regression", "Generalised additive models", "County mixed-effects models", "Survey-weighted risk models", "Multilevel risk models", "Temporal holdout validation", "Survey cluster holdout", "Elevation sensitivity", "Surveillance provenance", "Spatiotemporal modelling"),
  Status = c(
    "Exploratory models attempted",
    "Exploratory models attempted",
    "Exploratory models attempted",
    "Provisional survey-weighted associations",
    "Unweighted complementary analysis",
    "Retrospective comparison completed",
    "Cluster-disjoint comparison attempted",
    "Compared with and without elevation",
    "Independent verification outstanding",
    "Pending Script 08"
  )
)
print(statistical_estimation_summary, n = Inf)
print(statistical_validation_checks, n = Inf)


# 9. Export Statistical Outputs ----
## 9.1. Export Analytical Tables ----
message("Exporting statistical analytical tables...")
statistical_tables <- list(
  statistical_input_inventory = statistical_input_inventory,
  county_missingness = county_missingness,
  county_partition_summary = county_partition_summary,
  county_scaling_parameters = county_scaling_parameters,
  county_correlation_table = county_correlation_table,
  county_high_correlations = county_high_correlations,
  county_vif = county_vif,
  county_historical_means = county_historical_means,
  county_seasonal_means = county_seasonal_means,
  county_lm_coefficients = county_lm_coefficients,
  county_lm_diagnostics = county_lm_diagnostics,
  county_gam_coefficients = county_gam_coefficients,
  county_gam_smooths = county_gam_smooths,
  county_gam_diagnostics = county_gam_diagnostics,
  county_gam_basis_checks = county_gam_basis_checks,
  county_mixed_coefficients = county_mixed_coefficients,
  county_mixed_diagnostics = county_mixed_diagnostics,
  county_prediction_validity = county_prediction_validity,
  county_model_comparison = county_model_comparison,
  county_annual_model_performance = county_annual_model_performance,
  county_geographical_model_performance = county_geographical_model_performance,
  county_model_selection = county_model_selection,
  county_elevation_sensitivity = county_elevation_sensitivity,
  county_residual_summary = county_residual_summary,
  county_residual_temporal = county_residual_temporal,
  county_temporal_diagnostics = county_temporal_diagnostics,
  county_residual_spatial = county_residual_spatial,
  county_monthly_predictions = county_monthly_predictions,
  best_county_errors = best_county_errors,
  survey_variable_mapping = survey_variable_mapping,
  survey_predictor_missingness = survey_predictor_missingness,
  survey_predictor_distribution = survey_predictor_distribution,
  survey_predictor_references = survey_predictor_references,
  survey_scaling_parameters = survey_scaling_parameters,
  survey_outcome_summary = survey_outcome_summary,
  survey_specification_table = survey_specification_table,
  survey_model_samples = survey_model_samples,
  survey_weighted_coefficients = survey_weighted_coefficients,
  survey_weighted_diagnostics = survey_weighted_diagnostics,
  survey_weighted_model_fit = survey_weighted_model_fit,
  survey_cluster_partition_summary = survey_cluster_partition_summary,
  survey_multilevel_samples = survey_multilevel_samples,
  survey_multilevel_coefficients = survey_multilevel_coefficients,
  survey_multilevel_diagnostics = survey_multilevel_diagnostics,
  survey_validation_performance = survey_validation_performance,
  survey_prediction_coverage = survey_prediction_coverage,
  survey_calibration = survey_calibration,
  statistical_model_status = statistical_model_status,
  statistical_estimation_summary = statistical_estimation_summary,
  statistical_validation_checks = statistical_validation_checks,
  statistical_methodological_notes = statistical_methodological_notes,
  statistical_readiness_summary = statistical_readiness_summary
)
statistical_tables <- imap(statistical_tables, ~ prepare_csv_table(.x, .y))
statistical_csv_validation <- imap_dfr(statistical_tables, function(data, table_name) {
  invalid <- sum(vapply(data, function(x) is.matrix(x) || is.array(x) || is.list(x), logical(1)))
  tibble(Table = table_name, Observations = nrow(data), Variables = ncol(data), Invalid_Columns = invalid)
})
stopifnot(all(statistical_csv_validation$Invalid_Columns == 0L))
statistical_tables[["statistical_csv_validation"]] <- statistical_csv_validation
iwalk(statistical_tables, function(data, table_name) {
  write_csv(data, file.path(statistical_table_dir, paste0(table_name, ".csv")), na = "")
})

## 9.2. Export Fitted Models ----
message("Saving fitted statistical models...")
statistical_model_outputs <- list(
  county_lm_models = county_lm_models,
  county_gam_models = county_gam_models,
  county_mixed_models = county_mixed_models,
  survey_weighted_models = survey_weighted_models,
  survey_multilevel_models = survey_multilevel_models,
  survey_validation_models = survey_validation_models
)
iwalk(statistical_model_outputs, function(models, model_name) {
  successful_models <- keep(models, ~ !inherits(.x, "error"))
  saveRDS(successful_models, file.path(statistical_model_dir, paste0(model_name, ".rds")), compress = TRUE)
})
statistical_model_bundle <- list(
  selected_county_model = best_county_model_name,
  training_end_year = training_end_year,
  county_scaling_parameters = county_scaling_parameters,
  county_historical_means = county_historical_means,
  county_seasonal_means = county_seasonal_means,
  county_baseline_mean = county_baseline_mean,
  survey_variable_mapping = survey_variable_mapping,
  survey_specifications = survey_specifications,
  survey_scaling_parameters = survey_scaling_parameters,
  survey_reference_categories = survey_predictor_references,
  county_model_selection = county_model_selection
)
saveRDS(statistical_model_bundle, file.path(statistical_model_dir, "statistical_model_bundle.rds"), compress = TRUE)

## 9.3. Export Modelling Datasets ----
message("Saving statistical modelling datasets...")
statistical_data_outputs <- list(
  county_model_data = county_model_data,
  county_training = county_training,
  county_testing = county_testing,
  county_all_predictions = county_all_predictions,
  county_training_residuals = county_training_residuals,
  best_county_predictions = best_county_predictions,
  county_error_spatial = county_error_spatial,
  survey_statistical_data = survey_statistical_data,
  survey_candidate_data = survey_candidate_data,
  survey_validation_predictions = survey_validation_predictions,
  survey_roc_curves = survey_roc_curves
)
iwalk(statistical_data_outputs, function(data, dataset_name) {
  saveRDS(data, file.path(statistical_data_dir, paste0(dataset_name, ".rds")), compress = TRUE)
})
statistical_data_inventory <- tibble(
  Dataset = names(statistical_data_outputs),
  Observations = map_int(statistical_data_outputs, nrow),
  Variables = map_int(statistical_data_outputs, ncol),
  Size_MB = map_dbl(statistical_data_outputs, ~ round(as.numeric(object.size(.x)) / 1024^2, 2))
)
statistical_model_files <- file.path(statistical_model_dir, c(paste0(names(statistical_model_outputs), ".rds"), "statistical_model_bundle.rds"))
statistical_data_files <- file.path(statistical_data_dir, paste0(names(statistical_data_outputs), ".rds"))
statistical_model_inventory <- tibble(File = basename(statistical_model_files), Size_MB = round(file.info(statistical_model_files)$size / 1024^2, 2), Available = file.exists(statistical_model_files))
statistical_table_inventory <- tibble(Table = names(statistical_tables), Observations = map_int(statistical_tables, nrow), Variables = map_int(statistical_tables, ncol))
statistical_figure_files <- unique(saved_figures[file.exists(saved_figures)])
statistical_figure_inventory <- tibble(Figure = basename(statistical_figure_files), Size_MB = round(file.info(statistical_figure_files)$size / 1024^2, 2))
write_csv(statistical_data_inventory, file.path(statistical_table_dir, "statistical_data_inventory.csv"))
write_csv(statistical_model_inventory, file.path(statistical_table_dir, "statistical_model_inventory.csv"))
write_csv(statistical_table_inventory, file.path(statistical_table_dir, "statistical_table_inventory.csv"))
write_csv(statistical_figure_inventory, file.path(statistical_table_dir, "statistical_figure_inventory.csv"))

## 9.4. Execution Summary ----
capture.output(sessionInfo(), file = file.path(statistical_table_dir, "session_info.txt"))
statistical_runtime <- as.numeric(difftime(Sys.time(), modelling_start, units = "secs"))
statistical_execution_summary <- tibble(
  Script_Version = "1.0",
  County_Observations = nrow(county_model_data),
  County_Training_Observations = nrow(county_training),
  County_Testing_Observations = nrow(county_testing),
  Survey_Eligible_Observations = nrow(survey_candidate_data),
  Survey_Training_Clusters = length(survey_training_clusters),
  Survey_Testing_Clusters = length(survey_testing_clusters),
  Models_Attempted = nrow(statistical_model_status),
  Models_Fitted = sum(statistical_model_status$Fitted),
  Models_Failed = sum(!statistical_model_status$Fitted),
  Selected_County_Model = best_county_model_name,
  Selected_Model_RMSE = eligible_county_models$RMSE[1],
  Selected_Model_R_Squared = eligible_county_models$R_Squared[1],
  Analytical_Tables = length(statistical_tables),
  Figures = length(statistical_figure_files),
  Model_Files = length(statistical_model_files),
  Modelling_Datasets = length(statistical_data_files),
  Validation_Checks = nrow(statistical_validation_checks),
  Failed_Validation_Checks = sum(!statistical_validation_checks$Passed),
  Invalid_CSV_Columns = sum(statistical_csv_validation$Invalid_Columns),
  Runtime_Seconds = round(statistical_runtime, 2)
)
write_csv(statistical_execution_summary, file.path(statistical_table_dir, "statistical_execution_summary.csv"))
statistical_table_files <- file.path(statistical_table_dir, c(paste0(names(statistical_tables), ".csv"), "statistical_data_inventory.csv", "statistical_model_inventory.csv", "statistical_table_inventory.csv", "statistical_figure_inventory.csv", "statistical_execution_summary.csv", "session_info.txt"))
stopifnot(all(file.exists(statistical_table_files)), all(file.exists(statistical_model_files)), all(file.exists(statistical_data_files)), all(file.exists(statistical_figure_files)))
print(statistical_execution_summary, width = Inf)
print(statistical_validation_checks, n = Inf)
print(statistical_estimation_summary, n = Inf)
invisible(gc())
cat("\n============================================================\n")
cat("STATISTICAL MODELLING COMPLETED - VERSION 1.0\n")
cat("============================================================\n")
cat("County observations:", nrow(county_model_data), "\n")
cat("County training observations:", nrow(county_training), "\n")
cat("County testing observations:", nrow(county_testing), "\n")
cat("Survey eligible observations:", nrow(survey_candidate_data), "\n")
cat("Models attempted:", nrow(statistical_model_status), "\n")
cat("Models fitted:", sum(statistical_model_status$Fitted), "\n")
cat("Models failed:", sum(!statistical_model_status$Fitted), "\n")
cat("Selected county model:", best_county_model_name, "\n")
cat("Selected model RMSE:", round(eligible_county_models$RMSE[1], 4), "\n")
cat("Selected model R-squared:", round(eligible_county_models$R_Squared[1], 4), "\n")
cat("Analytical tables:", length(statistical_tables), "\n")
cat("Total CSV files:", length(statistical_table_files) - 1L, "\n")
cat("Figures:", length(statistical_figure_files), "\n")
cat("Model files:", length(statistical_model_files), "\n")
cat("Modelling datasets:", length(statistical_data_files), "\n")
cat("Failed validation checks:", sum(!statistical_validation_checks$Passed), "\n")
cat("Invalid CSV columns:", sum(statistical_csv_validation$Invalid_Columns), "\n")
cat("Execution time:", round(statistical_runtime, 2), "seconds\n")
cat("Tables directory:", statistical_table_dir, "\n")
cat("Figures directory:", statistical_figure_dir, "\n")
cat("Models directory:", statistical_model_dir, "\n")
cat("Statistical data directory:", statistical_data_dir, "\n")
cat("Survey datasets and fitted survey models must remain private.\n")
cat("Review estimation and validation results before deployment.\n")
cat("Next stage: Script 08 - Spatiotemporal Modelling.\n")
cat("============================================================\n")
if (any(!statistical_validation_checks$Passed)) warning("One or more statistical validation checks require review.")
if (any(!statistical_model_status$Fitted)) warning("One or more statistical models failed to fit.")
