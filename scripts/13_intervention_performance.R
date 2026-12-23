# ==============================================================================
# KENYA MALARIA EPIDEMIOLOGY AND TRANSMISSION MODELLING
# Script 13: Intervention Performance and Environmental Incidence Gaps
# Author: Craig Thompson Omondi Otieno
# Version: 1.3 | Corrected monthly gap aggregation and additional validation
# Revision: Count positive monthly gaps before replacing Gap with its annual mean.
# ==============================================================================
# 1. Environment Setup ----
## 1.1. Packages and Project Paths ----
required_packages <- c("here", "tidyverse", "sf", "sandwich", "scales", "shiny", "leaflet", "plotly", "DT", "htmltools")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({library(tidyverse); library(here); library(sf); library(scales)})
script_version <- "1.3"
start_time <- Sys.time()
root <- here::here()
input_path <- file.path(root, "data/processed/analytical/malaria_county_month.rds")
geometry_path <- file.path(root, "data/processed/spatial/kenya_counties_clean.rds")
performance_data_dir <- file.path(root, "data/processed/intervention_performance")
performance_table_dir <- file.path(root, "outputs/tables/intervention_performance")
performance_figure_dir <- file.path(root, "outputs/figures/intervention_performance")
performance_model_dir <- file.path(root, "models/intervention_performance")
invisible(lapply(c(performance_data_dir, performance_table_dir, performance_figure_dir, performance_model_dir), dir.create, recursive = TRUE, showWarnings = FALSE))
stopifnot(file.exists(input_path), file.exists(geometry_path))
cat("Script 13 v1.3 | Environmental incidence gaps, ITN coverage scenarios and intervention simulation\n")

## 1.2. Prespecified Analysis Settings ----
calibration_years <- 2021:2023
holdout_years <- 2024:2025
high_itn_threshold <- 0.80
low_itn_threshold <- 0.50
risk_quantile <- 0.75
gap_quantile <- 0.75
interval_level <- 0.95
primary_model <- "Environmental"
check <- function(label, passed) tibble(Check = label, Passed = isTRUE(passed))
qvalue <- function(x, p) as.numeric(stats::quantile(x, probs = p, na.rm = FALSE, names = FALSE, type = 8))


# 2. Data Preparation and Audit ----
## 2.1. County-Month Panel ----
required_columns <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "population_density")
raw_panel <- readRDS(input_path)
if (!all(required_columns %in% names(raw_panel))) stop("Missing columns: ", paste(setdiff(required_columns, names(raw_panel)), collapse = ", "))
panel <- raw_panel %>% select(all_of(required_columns)) %>% mutate(county_id = as.character(county_id), county = as.character(county), date = as.Date(date), year = as.integer(year), month = as.integer(month)) %>% arrange(county_id, date)
rm(raw_panel)
numeric_columns <- setdiff(required_columns, c("county_id", "county", "date"))
stopifnot(nrow(panel) == 6110L, n_distinct(panel$county_id) == 47L, !anyNA(panel), !anyDuplicated(panel[c("county_id", "date")]), all(vapply(panel[numeric_columns], function(x) is.numeric(x) && all(is.finite(x)), logical(1))), all(panel$incidence_per_1000 >= 0), all(panel$precipitation >= 0), all(panel$population_density > 0), all(between(panel$itn_coverage, 0, 1)), all(panel$year == as.integer(format(panel$date, "%Y"))), all(panel$month == as.integer(format(panel$date, "%m"))))
county_keys <- distinct(panel, county_id, county)
stopifnot(nrow(county_keys) == 47L, !anyDuplicated(county_keys$county))
panel_audit <- panel %>% group_by(county_id, county) %>% summarise(Records = n(), First_Date = min(date), Last_Date = max(date), Missing_Months = length(seq(min(date), max(date), by = "month")) - n_distinct(format(date, "%Y-%m")), .groups = "drop")
stopifnot(all(panel_audit$Missing_Months == 0), all(panel_audit$Records == 130L), all(format(panel$date, "%d") == "01"))
geometry <- readRDS(geometry_path)
stopifnot(inherits(geometry, "sf"), "county_id" %in% names(geometry))
geometry <- geometry %>% select(county_id) %>% mutate(county_id = as.character(county_id)) %>% st_transform(4326) %>% st_make_valid() %>% left_join(county_keys, by = "county_id")
stopifnot(nrow(geometry) == 47L, !anyDuplicated(geometry$county_id), setequal(geometry$county_id, panel$county_id), all(st_is_valid(geometry)), !any(st_is_empty(geometry)))

## 2.2. Lagged Predictors ----
# Only preceding months enter lagged environmental means; contemporaneous climate is also included.
panel <- panel %>% group_by(county_id) %>% arrange(date, .by_group = TRUE) %>% mutate(temperature_lag3 = (lag(temperature, 1) + lag(temperature, 2) + lag(temperature, 3))/3, precipitation_lag3 = (lag(precipitation, 1) + lag(precipitation, 2) + lag(precipitation, 3))/3, ndvi_lag3 = (lag(ndvi, 1) + lag(ndvi, 2) + lag(ndvi, 3))/3, itn_lag0 = itn_coverage, itn_lag3 = lag(itn_coverage, 3), itn_lag6 = lag(itn_coverage, 6), itn_lag12 = lag(itn_coverage, 12)) %>% ungroup() %>% mutate(log_population = log(population_density), log_rain = log1p(precipitation), log_rain_lag3 = log1p(precipitation_lag3), month_factor = factor(month, levels = 1:12), month_year = factor(format(date, "%Y-%m")), time_index = (year - 2015) * 12 + month, county_factor = factor(county_id))
features <- c("temperature", "log_rain", "ndvi", "temperature_lag3", "log_rain_lag3", "ndvi_lag3", "log_population")
model_data <- panel %>% filter(if_all(all_of(features), ~ is.finite(.x)))
stopifnot(nrow(model_data) == 5969L)


# 3. Environmental Benchmark Models ----
## 3.1. Prespecified Model Specifications ----
# Natural splines allow modest nonlinearity; log1p response with training-only smearing.
# ITN, elevation, prior incidence and future information are excluded from all benchmark formulas.
env_terms <- paste(sprintf("splines::ns(%s, df = 3)", features), collapse = " + ")
climate_terms <- paste(sprintf("splines::ns(%s, df = 3)", setdiff(features, "log_population")), collapse = " + ")
formulas <- list(Seasonal = log1p(incidence_per_1000) ~ month_factor, Environmental = as.formula(paste("log1p(incidence_per_1000) ~ month_factor +", env_terms)), Environmental_Trend = as.formula(paste("log1p(incidence_per_1000) ~ month_factor + time_index +", env_terms)), Environmental_County_Trend = as.formula(paste("log1p(incidence_per_1000) ~ month_factor + county_factor + time_index +", climate_terms)))
model_specifications <- tibble(Model = names(formulas), Formula = vapply(formulas, function(x) paste(deparse(x), collapse = " "), character(1)), Role = c("Seasonal benchmark", "Prespecified primary environmental benchmark", "Sensitivity to secular trend", "Sensitivity to county and secular effects (population density omitted)"))
fit_benchmark <- function(train, test, formula, name, split) {
  stopifnot(max(train$date) < min(test$date), nrow(train) > 0, nrow(test) > 0)
  fit <- lm(formula, data = train, na.action = na.fail)
  if (fit$rank != length(coef(fit))) stop("Rank-deficient benchmark: ", name, " / ", split)
  smear <- mean(exp(residuals(fit)))
  linear <- as.numeric(predict(fit, newdata = test))
  untruncated <- exp(linear) * smear - 1
  if (!all(is.finite(untruncated))) stop("Non-finite prediction: ", name, " / ", split)
  prediction <- pmax(0, untruncated)
  outside <- Reduce(`|`, lapply(features, function(v) test[[v]] < min(train[[v]]) | test[[v]] > max(train[[v]])))
  result <- test %>% transmute(county_id, county, date, year, month, Observed = incidence_per_1000, ITN_Coverage = itn_coverage, Expected = prediction, Model = name, Split = split, Training_End = max(train$date), Outside_Training_Range = outside, Prediction_Clipped = untruncated < 0)
  list(fit = fit, smearing = smear, predictions = result, audit = tibble(Model = name, Split = split, Training_N = nrow(train), Testing_N = nrow(test), Training_End = max(train$date), Testing_Start = min(test$date), Testing_End = max(test$date), Smearing_Factor = smear, Rank = fit$rank, Clipped_Predictions = sum(untruncated < 0), Outside_Range = sum(outside)))
}

## 3.2. Rolling-Origin Calibration and Fixed Holdout ----
# Calibration predictions: train only on dates before each validation year.
# Both 2024 and 2025 use the same frozen training cutoff of December 2023.
fits <- list()
for (y in calibration_years) {
  train <- filter(model_data, year < y)
  test <- filter(model_data, year == y)
  for (nm in names(formulas)) fits[[paste(nm, y, sep = "_")]] <- fit_benchmark(train, test, formulas[[nm]], nm, paste0("Rolling_", y))
}
for (nm in names(formulas)) fits[[paste0(nm, "_holdout")]] <- fit_benchmark(filter(model_data, year <= 2023), filter(model_data, year %in% holdout_years), formulas[[nm]], nm, "Holdout_2024_2025")
fit_audit <- bind_rows(lapply(fits, `[[`, "audit"))
all_predictions <- bind_rows(lapply(fits, `[[`, "predictions")) %>% mutate(Evaluation = if_else(year %in% calibration_years, "Rolling calibration", "Fixed holdout"), Gap = Expected - Observed)
metrics <- function(x) x %>% summarise(N = n(), RMSE = sqrt(mean((Observed - Expected)^2)), MAE = mean(abs(Observed - Expected)), Bias = mean(Expected - Observed), R_Squared = if (sum((Observed - mean(Observed))^2) > 0) 1 - sum((Observed - Expected)^2)/sum((Observed - mean(Observed))^2) else NA_real_, Outside_Range_Fraction = mean(Outside_Training_Range), .groups = "drop")
model_performance <- all_predictions %>% group_by(Model, Evaluation) %>% metrics()
annual_model_performance <- all_predictions %>% group_by(Model, year) %>% metrics()
cat("Completed ", length(fits), " benchmark fits.\n", sep = "")


# 4. Prediction Error Calibration and County-Year Gaps ----
## 4.1. Empirical Monthly Error Bands ----
# Descriptive absolute-error quantiles, not independent conformal guarantees.
interval_calibration <- all_predictions %>% filter(Evaluation == "Rolling calibration") %>% group_by(Model) %>% summarise(Calibration_N = n(), Nominal_Level = interval_level, Half_Width = qvalue(abs(Gap), interval_level), .groups = "drop")
all_predictions <- all_predictions %>% left_join(interval_calibration, by = "Model") %>% mutate(Lower = pmax(0, Expected - Half_Width), Upper = Expected + Half_Width, Within_Band = Observed >= Lower & Observed <= Upper)
interval_evaluation <- all_predictions %>% filter(Evaluation == "Fixed holdout") %>% group_by(Model, year) %>% summarise(N = n(), Empirical_Coverage = mean(Within_Band), Mean_Width = mean(Upper - Lower), .groups = "drop")
primary_predictions <- filter(all_predictions, Model == primary_model)

## 4.2. Annual County Means and Frozen Screening Rules ----
annual_all <- all_predictions %>% group_by(Model, Evaluation, county_id, county, year) %>% summarise(Months = n_distinct(date), Expected = mean(Expected), Observed = mean(Observed), ITN_Coverage = mean(ITN_Coverage), Months_Below_Expected = sum(Gap > 0), Gap = mean(Gap), Months_Outside_Range = sum(Outside_Training_Range), .groups = "drop") %>% relocate(Gap, .before = Months_Below_Expected) %>% mutate(Relative_Gap = if_else(Expected > 1e-8, Gap/Expected, NA_real_))
stopifnot(all(annual_all$Months == 12L))
calibration_annual <- filter(annual_all, Model == primary_model, Evaluation == "Rolling calibration")
thresholds <- tibble(High_Expected = qvalue(calibration_annual$Expected, risk_quantile), Material_Gap = qvalue(abs(calibration_annual$Gap), gap_quantile), High_ITN = high_itn_threshold, Low_ITN = low_itn_threshold, Expected_Quantile = risk_quantile, Absolute_Gap_Quantile = gap_quantile, Calibration_County_Years = nrow(calibration_annual))
classify <- function(expected, gap, itn, risk_cut, gap_cut, high_itn, low_itn) case_when(expected >= risk_cut & gap > 0 & gap >= gap_cut & itn >= high_itn ~ "High expected / lower observed / high ITN", expected >= risk_cut & gap < 0 & -gap >= gap_cut & itn < low_itn ~ "High expected / higher observed / low ITN", expected >= risk_cut & gap < 0 & -gap >= gap_cut & itn >= high_itn ~ "High expected / higher observed / high ITN", gap > 0 & gap >= gap_cut ~ "Other lower-than-expected", gap < 0 & -gap >= gap_cut ~ "Other higher-than-expected", TRUE ~ "No large gap")
annual_primary <- annual_all %>% filter(Model == primary_model) %>% mutate(High_Expected = Expected >= thresholds$High_Expected, High_ITN = ITN_Coverage >= high_itn_threshold, Material_Lower = Gap > 0 & Gap >= thresholds$Material_Gap, Classification = classify(Expected, Gap, ITN_Coverage, thresholds$High_Expected, thresholds$Material_Gap, high_itn_threshold, low_itn_threshold), Candidate = High_Expected & High_ITN & Material_Lower)
# Rankings and persistence use only held-out years, not calibration years.
holdout_annual <- annual_primary %>% filter(Evaluation == "Fixed holdout") %>% group_by(year) %>% arrange(desc(Gap), .by_group = TRUE) %>% mutate(Gap_Rank = row_number()) %>% ungroup()
priority_counties <- holdout_annual %>% filter(Candidate) %>% arrange(year, desc(Gap))
classification_summary <- holdout_annual %>% count(year, Classification, name = "Counties")
persistence <- holdout_annual %>% group_by(county_id, county) %>% summarise(Years = n(), Candidate_Years = sum(Candidate), Mean_Expected = mean(Expected), Mean_Observed = mean(Observed), Mean_Gap = mean(Gap), Mean_ITN = mean(ITN_Coverage), Months_Outside_Range = sum(Months_Outside_Range), Persistent_Candidate = Years == 2L & Candidate_Years == 2L, .groups = "drop") %>% arrange(desc(Candidate_Years), desc(Mean_Gap))

## 4.3. Classification Robustness ----
threshold_grid <- tidyr::crossing(Risk_Quantile = c(0.50, 0.75, 0.90), Gap_Quantile = c(0.50, 0.75, 0.90), ITN_Threshold = c(0.70, 0.80, 0.90))
threshold_sensitivity <- purrr::pmap_dfr(threshold_grid, function(Risk_Quantile, Gap_Quantile, ITN_Threshold) {
  risk_cut <- qvalue(calibration_annual$Expected, Risk_Quantile)
  gap_cut <- qvalue(abs(calibration_annual$Gap), Gap_Quantile)
  holdout_annual %>% group_by(year) %>% summarise(Candidates = sum(Expected >= risk_cut & Gap > 0 & Gap >= gap_cut & ITN_Coverage >= ITN_Threshold), .groups = "drop") %>% mutate(Risk_Quantile = Risk_Quantile, Gap_Quantile = Gap_Quantile, ITN_Threshold = ITN_Threshold, Risk_Cut = risk_cut, Gap_Cut = gap_cut)
})
# Alternative benchmarks receive their own calibration thresholds, not the primary model's thresholds.
model_sensitivity <- annual_all %>% group_by(Model) %>% group_modify(~ {
  cal <- filter(.x, Evaluation == "Rolling calibration")
  out <- filter(.x, Evaluation == "Fixed holdout")
  rc <- qvalue(cal$Expected, risk_quantile); gc <- qvalue(abs(cal$Gap), gap_quantile)
  out %>% mutate(Candidate = Expected >= rc & Gap > 0 & Gap >= gc & ITN_Coverage >= high_itn_threshold, Risk_Cut = rc, Gap_Cut = gc)
}) %>% ungroup()
county_agreement <- model_sensitivity %>% filter(Model != "Seasonal") %>% group_by(county_id, county, year) %>% summarise(Benchmarks = n(), Candidate_Benchmarks = sum(Candidate), Gap_Min = min(Gap), Gap_Max = max(Gap), .groups = "drop") %>% left_join(select(holdout_annual, county_id, year, Primary_Candidate = Candidate), by = c("county_id", "year"))


# 5. Adjusted ITN Coverage Associations ----
## 5.1. Common-Sample County and Month-Year Fixed Effects ----
# This separate regression models observed incidence, not generated gaps. It remains observational.
# A ten-percentage-point coverage contrast is the coefficient unit; each lag is fitted separately.
lag_names <- c("itn_lag0", "itn_lag3", "itn_lag6", "itn_lag12")
association_data <- model_data %>% filter(year >= 2017, if_all(all_of(lag_names), ~ is.finite(.x))) %>% mutate(county_factor = droplevels(county_factor), month_year = droplevels(month_year))
stopifnot(nrow(association_data) == 47L * 108L)
association_fits <- list()
association_rows <- list()
for (lag_months in c(0L, 3L, 6L, 12L)) {
  x <- association_data %>% mutate(ITN_10pp = .data[[paste0("itn_lag", lag_months)]]/0.10)
  for (spec in c("County_Time_FE", "County_Time_FE_Climate")) {
    nuisance <- "county_factor + month_year"
    if (spec == "County_Time_FE_Climate") nuisance <- paste(nuisance, "+", climate_terms)
    f <- as.formula(paste("log1p(incidence_per_1000) ~ ITN_10pp +", nuisance))
    fit <- lm(f, data = x, na.action = na.fail)
    if (fit$rank != length(coef(fit)) || !is.finite(coef(fit)[["ITN_10pp"]])) stop("ITN model is not fully identified: ", spec, " / lag ", lag_months)
    vc <- sandwich::vcovCL(fit, cluster = x$county_id, type = "HC1", cadjust = TRUE)
    beta <- unname(coef(fit)[["ITN_10pp"]]); se <- sqrt(unname(vc["ITN_10pp", "ITN_10pp"]))
    clusters <- n_distinct(x$county_id); critical <- qt(0.975, df = clusters - 1)
    # Residualised exposure diagnoses overlap after removing adjustment terms.
    exposure_fit <- lm(as.formula(paste("ITN_10pp ~", nuisance)), data = x, na.action = na.fail)
    residual_sd <- sd(residuals(exposure_fit)) * 10
    key <- paste(spec, lag_months, sep = "_")
    association_fits[[key]] <- fit
    association_rows[[key]] <- tibble(Specification = spec, Lag_Months = lag_months, N = nrow(x), Counties = clusters, Log1p_Coefficient = beta, Cluster_SE = se, Lower_Log1p = beta - critical*se, Upper_Log1p = beta + critical*se, Ratio_Change_Percent = 100*expm1(beta), Lower_Percent = 100*expm1(beta - critical*se), Upper_Percent = 100*expm1(beta + critical*se), P_Value = 2*pt(-abs(beta/se), df = clusters - 1), Residualised_ITN_SD_pp = residual_sd)
  }
}
itn_associations <- bind_rows(association_rows) %>% mutate(P_BH = p.adjust(P_Value, method = "BH")) %>% arrange(Specification, Lag_Months)
# exp(beta)-1 refers to the conditional geometric scale of 1 + incidence, not raw incidence or cases averted.
stopifnot(all(is.finite(itn_associations$Cluster_SE) & itn_associations$Cluster_SE > 0))

## 5.2. Descriptive Gap-Coverage Association ----
gap_correlations <- holdout_annual %>% group_by(year) %>% summarise(Counties = n(), Spearman_Gap_ITN = cor(Gap, ITN_Coverage, method = "spearman"), Spearman_Expected_ITN = cor(Expected, ITN_Coverage, method = "spearman"), .groups = "drop")
# No naive p-values for generated gaps; common trends and model uncertainty are not accounted for here.

## 5.3. Retrospective County-Specific ITN Coverage Scenarios ----
# Reuse the prespecified contemporaneous climate-adjusted fixed-effects fit (2017–2025).
# These are in-sample scenario predictions for known county and month-year effects, NOT holdout predictions.
# A uniform additive shift preserves each county-year's observed monthly coverage profile.
# All shifted months must remain inside that county's observed 2017–2025 coverage range.
# Marginal historical support is necessary but does not establish conditional overlap or causality.
cf_fit <- association_fits[["County_Time_FE_Climate_0"]]
cf_x <- association_data %>% mutate(ITN_10pp = itn_lag0/0.10)
cf_design <- stats::model.matrix(cf_fit)
cf_coef <- stats::coef(cf_fit)
cf_eta <- as.numeric(stats::fitted(cf_fit))
cf_smear <- mean(exp(stats::residuals(cf_fit)))
cf_vcov <- sandwich::vcovCL(cf_fit, cluster = cf_x$county_id, type = "HC1", cadjust = TRUE, fix = TRUE)
cf_vcov <- cf_vcov[names(cf_coef), names(cf_coef), drop = FALSE]
cf_critical <- stats::qt(0.975, df = n_distinct(cf_x$county_id) - 1L)
cf_exposure_col <- match("ITN_10pp", colnames(cf_design))
stopifnot(nrow(cf_design) == nrow(cf_x), identical(colnames(cf_design), names(cf_coef)), !is.na(cf_exposure_col), max(abs(cf_design[, cf_exposure_col] - cf_x$ITN_10pp)) < 1e-10, max(abs(as.numeric(stats::model.response(stats::model.frame(cf_fit))) - log1p(cf_x$incidence_per_1000))) < 1e-10, max(abs(as.numeric(cf_design %*% cf_coef) - cf_eta)) < 1e-8, all(is.finite(cf_vcov)), is.finite(cf_smear), cf_smear > 0)
cf_support <- cf_x %>% group_by(county_id) %>% summarise(Support_Min = min(itn_coverage), Support_Max = max(itn_coverage), .groups = "drop")
cf_rows <- list()
cf_keys <- holdout_annual %>% arrange(county_id, year)
for (j in seq_len(nrow(cf_keys))) {
  key <- cf_keys[j, ]
  ix <- which(cf_x$county_id == key$county_id & cf_x$year == key$year)
  stopifnot(length(ix) == 12L)
  X <- cf_design[ix, , drop = FALSE]; eta <- cf_eta[ix]; coverage <- cf_x$itn_coverage[ix]
  bounds <- cf_support[match(key$county_id, cf_support$county_id), ]
  lo <- min(0, bounds$Support_Min - min(coverage)); hi <- max(0, bounds$Support_Max - max(coverage))
  shift_grid <- seq(-100L, 100L, by = 1L)/100
  shifts <- sort(unique(c(lo, shift_grid[shift_grid >= lo & shift_grid <= hi], 0, hi)))
  shifts <- shifts[!duplicated(round(shifts, 10)) | shifts == 0]
  shifts <- sort(unique(c(shifts[abs(shifts) > 1e-10], 0)))
  baseline <- cf_smear*exp(eta) - 1
  baseline_mean <- mean(pmax(0, baseline))
  baseline_gradient <- colMeans(X * ifelse(baseline > 0, baseline + 1, 0))
  # Paired delta-method intervals use the full clustered coefficient covariance, conditional on smearing and covariates.
  # Zero truncation is included in the derivative away from the kink; this remains an approximation.
  cf_rows[[j]] <- purrr::map_dfr(shifts, function(shift) {
    X_alt <- X; X_alt[, cf_exposure_col] <- X_alt[, cf_exposure_col] + shift/0.10
    alt_eta <- eta + cf_coef[["ITN_10pp"]]*shift/0.10
    alt <- cf_smear*exp(alt_eta) - 1
    alt_mean <- mean(pmax(0, alt))
    gradient <- colMeans(X_alt * ifelse(alt > 0, alt + 1, 0)) - baseline_gradient
    variance <- as.numeric(crossprod(gradient, cf_vcov %*% gradient))
    if (!is.finite(variance) || variance < -1e-8) stop("Invalid scenario contrast variance: ", key$county, " / ", key$year)
    se <- sqrt(max(0, variance)); delta <- alt_mean - baseline_mean
    tibble(county_id = key$county_id, county = key$county, year = key$year, Months = length(ix), Observed = key$Observed, Environmental_Expected = key$Expected, Observed_ITN = mean(coverage), Alternative_ITN = mean(coverage) + shift, Shift_pp = 100*shift, Fitted_Actual = baseline_mean, Predicted_Alternative = alt_mean, Difference = delta, Difference_SE = se, Lower = delta - cf_critical*se, Upper = delta + cf_critical*se, Support_Min = bounds$Support_Min, Support_Max = bounds$Support_Max, Alternative_Monthly_Min = min(coverage + shift), Alternative_Monthly_Max = max(coverage + shift), Clipped_Actual_Months = sum(baseline < 0), Clipped_Alternative_Months = sum(alt < 0), Is_Observed_Profile = shift == 0)
  })
}
cf_scenarios <- bind_rows(cf_rows) %>% group_by(county_id, year) %>% arrange(Alternative_ITN, .by_group = TRUE) %>% mutate(Scenario_ID = paste(county_id, year, row_number(), sep = "_")) %>% ungroup()
# Default: a lower profile nearest −10 percentage points if supported, otherwise higher nearest +10, otherwise unchanged.
cf_default <- cf_scenarios %>% group_by(county_id, year) %>% group_modify(~ {
  x <- .x; lower <- filter(x, Shift_pp < -1e-8); higher <- filter(x, Shift_pp > 1e-8)
  if (nrow(lower)) lower[which.min(abs(lower$Shift_pp + 10)), ] else if (nrow(higher)) higher[which.min(abs(higher$Shift_pp - 10)), ] else filter(x, Is_Observed_Profile)
}) %>% ungroup()
cf_baseline <- filter(cf_scenarios, Is_Observed_Profile)
cf_metadata <- tibble(Model = "County_Time_FE_Climate_0", Training_Period = "2017–2025, includes displayed years", Validation_Design = "Retrospective in-sample scenarios; not independently validated", N = nrow(cf_x), Counties = n_distinct(cf_x$county_id), Smearing_Factor = cf_smear, Coverage_Coefficient_10pp = cf_coef[["ITN_10pp"]], Residualised_ITN_SD_pp = itn_associations$Residualised_ITN_SD_pp[itn_associations$Specification == "County_Time_FE_Climate" & itn_associations$Lag_Months == 0], Interval_Level = 0.95, Interval_Method = "Paired delta method, county-clustered HC1 covariance with non-negative eigenvalue adjustment, t(46); fixed smearing and covariates", Support_Rule = "Every shifted monthly coverage within its county's observed 2017–2025 marginal range", Difference_Definition = "Alternative fitted mean monthly rate minus fitted rate at actual monthly coverage; not cases averted")
cf_validation <- bind_rows(check("ITN scenario baselines complete", nrow(cf_baseline) == 94L && !anyDuplicated(cf_baseline[c("county_id", "year")]) && all(cf_baseline$Months == 12L)), check("ITN scenario observed coverage and incidence match holdout", max(abs(cf_baseline$Observed_ITN - cf_keys$ITN_Coverage[match(paste(cf_baseline$county_id, cf_baseline$year), paste(cf_keys$county_id, cf_keys$year))])) < 1e-8 && max(abs(cf_baseline$Observed - cf_keys$Observed[match(paste(cf_baseline$county_id, cf_baseline$year), paste(cf_keys$county_id, cf_keys$year))])) < 1e-8), check("Every alternative profile stays inside county historical coverage range", all(cf_scenarios$Alternative_Monthly_Min >= cf_scenarios$Support_Min - 1e-9 & cf_scenarios$Alternative_Monthly_Max <= cf_scenarios$Support_Max + 1e-9 & cf_scenarios$Alternative_Monthly_Min >= -1e-9 & cf_scenarios$Alternative_Monthly_Max <= 1 + 1e-9)), check("All ITN scenario rates and contrast intervals finite and ordered", all(is.finite(cf_scenarios$Predicted_Alternative) & cf_scenarios$Predicted_Alternative >= 0 & is.finite(cf_scenarios$Fitted_Actual) & is.finite(cf_scenarios$Lower) & is.finite(cf_scenarios$Upper) & cf_scenarios$Lower <= cf_scenarios$Difference & cf_scenarios$Difference <= cf_scenarios$Upper)), check("Unchanged coverage gives zero contrast and zero uncertainty", all(abs(cf_baseline$Difference) < 1e-10 & abs(cf_baseline$Difference_SE) < 1e-10)), check("All scenario contrasts match alternative minus fitted actual", max(abs(cf_scenarios$Difference - cf_scenarios$Predicted_Alternative + cf_scenarios$Fitted_Actual)) < 1e-8 && !anyDuplicated(cf_scenarios$Scenario_ID)), check("Every county-year has a supported default", nrow(cf_default) == 94L && all(cf_default$Scenario_ID %in% cf_scenarios$Scenario_ID)))
cat("Prepared ", nrow(cf_scenarios), " supported county-year ITN coverage scenarios.\n", sep = "")


# 6. Interpretation and Validation ----
## 6.1. Methodological Notes ----
methodological_notes <- tribble(~Topic, ~Interpretation,
  "Environmental benchmark", "Primary prediction uses contemporaneous and preceding climate, seasonality and population density; excludes ITNs, elevation, county effects, year trend and lagged incidence. It learns from historical incidence under existing interventions.",
  "Not a counterfactual", "Expected incidence does not represent incidence without ITNs. Positive gaps are not infections averted or estimates of ITN effectiveness.",
  "Temporal design", "2021–2023 rolling-origin predictions calibrate rules and monthly error bands; 2024–2025 use one model trained only through December 2023. Covariates are observed retrospectively, not forecasts.",
  "Selection rule", "High expected incidence is at least the 75th percentile of calibration county-year predictions; a large gap reaches the 75th percentile of absolute calibration county-year gaps (with sign). High ITN is at least 80%; low ITN is below 50%. These are analyst screening choices, not policy targets.",
  "County summaries", "All county-year rates are means of twelve monthly incidence rates per 1,000. They are not annual cumulative incidence, counts or population-weighted national estimates.",
  "Uncertainty", "Monthly empirical error bands are based on historical absolute residuals; no guaranteed coverage or annual confidence interval is implied. Calibration and test observations are spatially and temporally dependent.",
  "Range support", "Outside-range flags compare each climate/population feature against its training range. In-range marginal values do not prove joint covariate support.",
  "ITN exposure", "Supplied county ITN coverage is treated as a proportion; its source definition and original reporting records have not been independently verified. Survey ITN use is not substituted for county coverage.",
  "Fixed effects", "County and month-year effects account for time-invariant county differences and shared monthly shocks. Climate-adjusted and unadjusted lag models use the same sample. Population density is omitted from county fixed-effects specifications to avoid collinearity with potentially time-invariant county density. County-clustered HC1 standard errors and t(46) intervals do not address every spatial dependence or confounding mechanism.",
  "Association scale", "100[exp(beta)-1] describes change in the conditional geometric scale of 1 + incidence per 10 percentage-point higher ITN coverage. It is not a causal percentage reduction in raw incidence.",
  "Confounding", "Targeted net allocation, treatment, IRS, resistance, reporting, access to healthcare and unmeasured local trends can explain associations. Lagging ITNs does not establish causality. BH adjustment spans eight specifications; lags are not independent replications.",
  "Robustness", "Alternative environmental benchmarks add secular trends and county effects; they may absorb intervention patterns. Threshold sensitivity and persistence are descriptive. Zero candidate counties is a valid outcome.",
  "Publication", "Candidate county aggregates only. No survey microdata or GPS coordinates; original surveillance and boundary redistribution permissions remain pending.")

methodological_notes <- bind_rows(methodological_notes, tibble(Topic = c("County ITN coverage scenarios", "Scenario support", "Scenario uncertainty", "Scenario interpretation"), Interpretation = c("The contemporaneous county and month-year fixed-effects climate model is reused from Section 5.1. It includes 2024–2025 outcomes, unlike the environmental holdout benchmark. Its fitted actual and alternative rates are retrospective conditional model estimates; not independent forecasts.", "A uniform percentage-point shift preserves observed monthly coverage variation. Each shifted month must remain within its own county's observed 2017–2025 coverage range; that is marginal support, not proof of joint overlap, positivity or feasibility.", "Paired approximate 95% confidence intervals for alternative-minus-fitted-actual mean monthly incidence use the full county-clustered covariance, PSD correction and t(46) critical value, treating smearing and covariates as fixed. They exclude outcome prediction error, structural and confounding uncertainty; no causal interpretation.", "The environmental expected rate and observed rate are displayed for context. The ITN-associated model contrast compares two fitted scenarios from the same model, not expected minus observed. An interval crossing zero or an opposite-sign association is shown without claiming prevention. Incidence per 1,000 is not prevalence or cases averted.")))

## 6.2. Integrated Checks ----
performance_validation_checks <- bind_rows(check("Original panel complete and unique", nrow(panel) == 6110L && !anyDuplicated(panel[c("county_id", "date")])), check("47 county boundaries match panel", nrow(geometry) == 47L && setequal(geometry$county_id, panel$county_id)), check("Three preceding months removed per county", nrow(model_data) == 5969L), check("All 16 model fits completed", length(fits) == 16L), check("Every training cutoff precedes prediction dates", all(fit_audit$Training_End < fit_audit$Testing_Start)), check("Fixed holdout training ends in 2023", all(filter(fit_audit, Split == "Holdout_2024_2025")$Training_End == as.Date("2023-12-01"))), check("All benchmark predictors exclude ITN, elevation and lagged incidence", !any(grepl("itn|elevation|incidence_lag", model_specifications$Formula, ignore.case = TRUE))), check("Prediction keys unique by model and month", !anyDuplicated(all_predictions[c("Model", "county_id", "date")])), check("Expected prediction count", nrow(all_predictions) == 4L*47L*60L), check("All predictions finite and non-negative", all(is.finite(all_predictions$Expected) & all_predictions$Expected >= 0)), check("Calibration count per model", all(interval_calibration$Calibration_N == 1692L)), check("Primary holdout prediction count", sum(primary_predictions$Evaluation == "Fixed holdout") == 1128L), check("Monthly bands ordered and non-negative", all(all_predictions$Lower >= 0 & all_predictions$Lower <= all_predictions$Expected & all_predictions$Expected <= all_predictions$Upper)), check("County-year holdout complete", nrow(holdout_annual) == 94L && all(holdout_annual$Months == 12L)), check("County-year gap algebra", max(abs(annual_all$Gap - (annual_all$Expected - annual_all$Observed))) < 1e-8), check("Threshold calibration uses only 2021–2023", nrow(calibration_annual) == 141L && all(calibration_annual$year %in% calibration_years)), check("Candidates satisfy all screening rules", all(priority_counties$Expected >= thresholds$High_Expected & priority_counties$Gap > 0 & priority_counties$Gap >= thresholds$Material_Gap & priority_counties$ITN_Coverage >= high_itn_threshold)), check("Threshold sensitivity complete", nrow(threshold_sensitivity) == 54L && all(between(threshold_sensitivity$Candidates, 0L, 47L))), check("Eight ITN associations use common sample", nrow(itn_associations) == 8L && all(itn_associations$N == 5076L & itn_associations$Counties == 47L)), check("Association intervals and p-values valid", all(is.finite(itn_associations$Lower_Percent) & is.finite(itn_associations$Upper_Percent) & itn_associations$Lower_Percent <= itn_associations$Ratio_Change_Percent & itn_associations$Ratio_Change_Percent <= itn_associations$Upper_Percent & between(itn_associations$P_BH, 0, 1))), check("No individual survey data included", all(names(primary_predictions) %in% c("county_id", "county", "date", "year", "month", "Observed", "ITN_Coverage", "Expected", "Model", "Split", "Training_End", "Outside_Training_Range", "Prediction_Clipped", "Evaluation", "Gap", "Calibration_N", "Nominal_Level", "Half_Width", "Lower", "Upper", "Within_Band"))))
# Independently reconcile the month counts against the original monthly predictions.
month_count_reference <- all_predictions %>% group_by(Model, Evaluation, county_id, county, year) %>% summarise(Reference_Below = sum(Observed < Expected), Reference_Months = n_distinct(date), .groups = "drop")
month_count_audit <- annual_all %>% left_join(month_count_reference, by = c("Model", "Evaluation", "county_id", "county", "year"))
performance_validation_checks <- bind_rows(performance_validation_checks, cf_validation, check("Month counts match independent monthly comparisons", nrow(month_count_audit) == nrow(annual_all) && !anyNA(month_count_audit$Reference_Below) && all(month_count_audit$Months_Below_Expected == month_count_audit$Reference_Below) && all(month_count_audit$Months == month_count_audit$Reference_Months)), check("Month counts are integer and bounded by months observed", all(is.finite(annual_all$Months_Below_Expected) & annual_all$Months_Below_Expected == floor(annual_all$Months_Below_Expected) & annual_all$Months_Below_Expected >= 0 & annual_all$Months_Below_Expected <= annual_all$Months)))
write_csv(performance_validation_checks, file.path(performance_table_dir, "performance_validation_checks.csv"))
print(performance_validation_checks, n = Inf)
if (!all(performance_validation_checks$Passed)) stop("Validation failed. Review performance_validation_checks.csv before proceeding.")


# 7. Publication-Quality Figures ----
## 7.1. Styling and Helpers ----
colour_gap <- c("#B45328", "#F7F8F7", "#087F80")
category_colours <- c("High expected / lower observed / high ITN" = "#087F80", "High expected / higher observed / low ITN" = "#B45328", "High expected / higher observed / high ITN" = "#9C3454", "Other lower-than-expected" = "#76B5AE", "Other higher-than-expected" = "#DFAD8A", "No large gap" = "#A7B3BC")
base_theme <- theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", colour = "#123C4C"), plot.subtitle = element_text(colour = "#526878"), panel.grid.minor = element_blank(), legend.position = "bottom", plot.caption = element_text(hjust = 0, colour = "#526878"))
latest <- filter(holdout_annual, year == max(holdout_years))
map_data <- geometry %>% left_join(latest, by = c("county_id", "county"))
map_caption <- "County means of monthly rates. Environmental benchmark, not incidence without ITNs."
map_limits <- max(1e-8, abs(holdout_annual$Gap))
figures <- list()
figures[["01_environmental_benchmark_performance"]] <- ggplot(model_performance, aes(RMSE, reorder(Model, RMSE), fill = Evaluation)) + geom_col(position = "dodge") + labs(title = "Environmental benchmark performance", x = "RMSE (incidence per 1,000)", y = NULL, fill = NULL) + base_theme
figures[["02_expected_observed_itn"]] <- ggplot(holdout_annual, aes(Expected, Observed, colour = ITN_Coverage)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45") + geom_vline(xintercept = thresholds$High_Expected, linetype = 3) + geom_point(size = 3) + facet_wrap(~year) + scale_colour_viridis_c(labels = label_percent(), limits = c(0, 1)) + coord_equal() + labs(title = "Expected versus observed malaria incidence", subtitle = "Below the diagonal: observed incidence is lower than expected", x = "Environmental expected rate", y = "Observed rate", colour = "ITN coverage", caption = map_caption) + base_theme
figures[["03_expected_risk_map"]] <- ggplot(map_data) + geom_sf(aes(fill = Expected), colour = "white", linewidth = 0.18) + scale_fill_viridis_c(limits = range(c(holdout_annual$Observed, holdout_annual$Expected))) + labs(title = "Environmental expected incidence, 2025", fill = "Per 1,000", caption = map_caption) + base_theme
figures[["04_observed_incidence_map"]] <- ggplot(map_data) + geom_sf(aes(fill = Observed), colour = "white", linewidth = 0.18) + scale_fill_viridis_c(limits = range(c(holdout_annual$Observed, holdout_annual$Expected))) + labs(title = "Observed incidence, 2025", fill = "Per 1,000", caption = map_caption) + base_theme
figures[["05_itn_coverage_map"]] <- ggplot(map_data) + geom_sf(aes(fill = ITN_Coverage), colour = "white", linewidth = 0.18) + scale_fill_viridis_c(limits = c(0, 1), labels = label_percent()) + labs(title = "Supplied ITN coverage, 2025", fill = "Coverage") + base_theme
figures[["06_incidence_gap_map"]] <- ggplot(map_data) + geom_sf(aes(fill = Gap), colour = "white", linewidth = 0.18) + scale_fill_gradient2(low = colour_gap[1], mid = colour_gap[2], high = colour_gap[3], midpoint = 0, limits = c(-map_limits, map_limits)) + labs(title = "Environmental incidence gap, 2025", subtitle = "Positive = lower observed incidence; negative = higher observed incidence", fill = "Gap / 1,000", caption = map_caption) + base_theme
figures[["07_screening_classification"]] <- ggplot(map_data) + geom_sf(aes(fill = Classification), colour = "white", linewidth = 0.18) + scale_fill_manual(values = category_colours) + labs(title = "County screening classification, 2025", fill = NULL, caption = "Exploratory screening rules, not confirmed prevention success.") + base_theme + theme(legend.position = "right", legend.text = element_text(size = 8))
figures[["08_county_gap_ranking"]] <- ggplot(latest, aes(Gap, reorder(county, Gap), fill = Candidate)) + geom_col() + geom_vline(xintercept = 0, colour = "grey40") + scale_fill_manual(values = c("FALSE" = "#A7B3BC", "TRUE" = "#087F80")) + labs(title = "County incidence gaps, 2025", x = "Expected minus observed / 1,000", y = NULL, fill = "Screening flag") + base_theme
figures[["09_adjusted_itn_associations"]] <- ggplot(itn_associations, aes(factor(Lag_Months), Ratio_Change_Percent, colour = Specification)) + geom_hline(yintercept = 0, linetype = 2) + geom_pointrange(aes(ymin = Lower_Percent, ymax = Upper_Percent), position = position_dodge(width = 0.4)) + labs(title = "Adjusted ITN coverage associations", subtitle = "County-clustered 95% intervals; common sample; not causal", x = "ITN lag (months)", y = "Change in geometric scale of 1 + incidence (%)", colour = NULL) + base_theme
figures[["10_threshold_sensitivity"]] <- ggplot(threshold_sensitivity, aes(factor(ITN_Threshold), factor(Gap_Quantile), fill = Candidates)) + geom_tile(colour = "white") + geom_text(aes(label = Candidates)) + facet_grid(year ~ Risk_Quantile, labeller = label_both) + scale_fill_gradient(low = "#F0F5F5", high = "#087F80") + labs(title = "Screening threshold sensitivity", x = "High ITN threshold", y = "Absolute gap quantile", fill = "Counties") + base_theme
figures[["11_benchmark_sensitivity"]] <- ggplot(model_sensitivity %>% filter(Model != "Seasonal"), aes(Model, Gap, fill = Model)) + geom_boxplot(outlier.alpha = .4) + geom_hline(yintercept = 0, linetype = 2) + facet_wrap(~year) + labs(title = "Sensitivity of gaps to benchmark specification", x = NULL, y = "Expected minus observed / 1,000") + base_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")
figures[["12_default_itn_scenario_contrasts"]] <- ggplot(filter(cf_default, !Is_Observed_Profile), aes(Difference, reorder(county, Difference), colour = Shift_pp < 0)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey45") + geom_pointrange(aes(xmin = Lower, xmax = Upper)) + facet_wrap(~year, scales = "free_y") + scale_colour_manual(values = c("TRUE" = "#087F80", "FALSE" = "#B45328"), labels = c("FALSE" = "Higher coverage", "TRUE" = "Lower coverage")) + labs(title = "Default supported ITN coverage scenarios", subtitle = "Alternative minus fitted actual; county-clustered approximate 95% intervals", x = "Difference in mean monthly incidence / 1,000", y = NULL, colour = "Alternative", caption = "Retrospective model associations; default shifts vary by county. Not causal effects.") + base_theme
# If no county has an alternative, keep an explicit empty-result figure rather than failing a facet.
if (!any(!cf_default$Is_Observed_Profile)) figures[["12_default_itn_scenario_contrasts"]] <- ggplot() + annotate("text", x = 0, y = 0, label = "No alternative profiles within historical county support") + theme_void()
performance_figure_files <- file.path(performance_figure_dir, paste0(names(figures), ".png"))
for (i in seq_along(figures)) ggsave(performance_figure_files[i], figures[[i]], width = if (i %in% c(3, 4, 5, 6)) 8 else 11, height = if (i %in% c(8, 12)) 12 else 6.5, dpi = 180, bg = "white")


# 8. Export Results and Candidate Application Data ----
## 8.1. Analytical Exports ----
# Reuse Script 10's existing scenario results without refitting or resimulating.
scenario_csv <- file.path(root, "outputs/tables/intervention/intervention_comparison.csv")
if (!file.exists(scenario_csv)) stop("Script 10 comparison table missing: ", scenario_csv)
scenario_ids <- c("No_Intervention", "ITN_High", "IRS_High", "Treatment_High", "LSM_High", "Combined_High")
scenario_labels <- c("No additional intervention", "ITNs", "Indoor residual spraying", "Improved treatment", "Larval source management", "Combined interventions")
scenario_raw <- readr::read_csv(scenario_csv, show_col_types = FALSE)
scenario_columns <- c("Scenario", "Successful", "Simulation_Days", "Final_Control_R0", "Final_Prevalence", "Infection_Reduction_Percent", "Person_Day_Reduction_Percent")
stopifnot(all(scenario_columns %in% names(scenario_raw)))
scenario_comparison <- scenario_raw %>% filter(Scenario %in% scenario_ids) %>% select(all_of(scenario_columns)) %>% arrange(match(Scenario, scenario_ids)) %>% mutate(Intervention = scenario_labels[match(Scenario, scenario_ids)], Assumed_Coverage_Percent = if_else(Scenario == "No_Intervention", 0, 80), Scope = "Generic uncalibrated 1095-day model; not a county-specific prediction")
stopifnot(identical(scenario_comparison$Scenario, scenario_ids), all(scenario_comparison$Successful), all(scenario_comparison$Simulation_Days == 1095), all(vapply(scenario_comparison[c("Final_Control_R0", "Final_Prevalence", "Infection_Reduction_Percent", "Person_Day_Reduction_Percent")], function(x) all(is.finite(x)), logical(1))), all(between(scenario_comparison$Final_Prevalence, 0, 1)), all(scenario_comparison$Final_Control_R0 >= 0), all(abs(scenario_comparison$Person_Day_Reduction_Percent[scenario_comparison$Scenario == "No_Intervention"]) < 1e-8))
methodological_notes <- bind_rows(methodological_notes, tibble(Topic = c("Scenario comparison", "County-to-simulator handoff"), Interpretation = c("Script 10 generic 1095-day scenario results are reused at 80% assumed coverage for each enabled intervention. They are not estimates of local effectiveness, forecasts, or evidence explaining a county's incidence gap.", "The selected county's supplied mean ITN coverage may initialise a hypothetical ITN setting, rounded to the nearest percentage point. IRS, treatment and LSM coverage settings are hypothetical. No county climate, population, incidence or biological parameters calibrate this simulator. Its reference is no additional modelled intervention, not actual county conditions.")))
performance_tables <- list(panel_audit = panel_audit, model_specifications = model_specifications, fit_audit = fit_audit, model_performance = model_performance, annual_model_performance = annual_model_performance, interval_calibration = interval_calibration, interval_evaluation = interval_evaluation, screening_thresholds = thresholds, county_month_predictions = primary_predictions, county_year_gaps = holdout_annual, priority_counties = priority_counties, classification_summary = classification_summary, persistence = persistence, threshold_sensitivity = threshold_sensitivity, model_sensitivity = model_sensitivity, county_agreement = county_agreement, itn_associations = itn_associations, gap_correlations = gap_correlations, methodological_notes = methodological_notes, performance_validation_checks = performance_validation_checks, linked_scenario_comparison = scenario_comparison, itn_coverage_scenarios = cf_scenarios, itn_default_scenarios = cf_default, itn_scenario_metadata = cf_metadata)
performance_table_files <- file.path(performance_table_dir, paste0(names(performance_tables), ".csv"))
for (nm in names(performance_tables)) write_csv(performance_tables[[nm]], file.path(performance_table_dir, paste0(nm, ".csv")), na = "")
saveRDS(list(fits = lapply(fits, function(x) list(fit = x$fit, smearing = x$smearing)), association_fits = association_fits, specifications = model_specifications), file.path(performance_model_dir, "intervention_performance_models.rds"))
saveRDS(all_predictions, file.path(performance_data_dir, "all_benchmark_predictions.rds"))
saveRDS(annual_all, file.path(performance_data_dir, "all_annual_benchmarks.rds"))
# The candidate bundle contains only county aggregates and model summaries, not fitted models.
public_bundle <- list(Version = script_version, Publication_Approved = FALSE, Annual = holdout_annual, Monthly = filter(primary_predictions, Evaluation == "Fixed holdout"), Geometry = geometry, Thresholds = thresholds, Associations = itn_associations, Performance = model_performance, Intervals = interval_evaluation, Persistence = persistence, Sensitivity = threshold_sensitivity, Agreement = county_agreement, Notes = methodological_notes, Validation = performance_validation_checks, Scenario_Comparison = scenario_comparison, ITN_Scenarios = cf_scenarios, ITN_Default = cf_default, ITN_Metadata = cf_metadata)
bundle_path <- file.path(performance_data_dir, "risk_gap_bundle.rds")
saveRDS(public_bundle, bundle_path)

## 8.2. Reusable Shiny Module ----
module_source <- r"---(
rg_colours <- c("High expected / lower observed / high ITN" = "#087F80", "High expected / higher observed / low ITN" = "#B45328", "High expected / higher observed / high ITN" = "#9C3454", "Other lower-than-expected" = "#76B5AE", "Other higher-than-expected" = "#DFAD8A", "No large gap" = "#A7B3BC")
rg_css <- ".rg-page{max-width:1550px;margin:0 auto;padding:24px 16px 36px;color:#203447;font-family:Arial,sans-serif}.rg-page h1{font-size:32px;font-weight:700;color:#123c4c;margin:5px 0 12px}.rg-page .rg-kicker{font-size:12px;letter-spacing:1.2px;font-weight:700;color:#087f80}.rg-page .rg-note{border-left:4px solid #087f80;background:#e8f2f0;padding:12px 15px;margin:14px 0 18px;line-height:1.5}.rg-page .rg-card{background:white;border:1px solid #dce5eb;border-radius:9px;padding:16px;margin-bottom:17px;min-width:0}.rg-page .rg-card h3{margin:0 0 5px;font-size:17px;font-weight:700;color:#123c4c}.rg-page .rg-caption{font-size:13px;color:#526878;line-height:1.5;margin:0 0 12px}.rg-page .rg-filters{display:grid;grid-template-columns:1fr 1.6fr 1.6fr;gap:18px}.rg-page .rg-metrics{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin-bottom:17px}.rg-page .rg-tile{background:white;border:1px solid #dce5eb;border-top:3px solid #087f80;border-radius:8px;padding:15px;min-height:116px;overflow-wrap:anywhere}.rg-page .rg-tile-label{font-size:13px;color:#526878;font-weight:600}.rg-page .rg-value{font-size:26px;font-weight:700;color:#123c4c;margin:9px 0}.rg-page .rg-grid{display:grid;grid-template-columns:minmax(0,1.1fr) minmax(0,1fr);gap:17px;align-items:start}.rg-page .rg-table{overflow-x:auto}.rg-page .rg-card .shiny-input-container{width:100%;max-width:100%}.rg-page .leaflet{border-radius:5px}.rg-page details summary{cursor:pointer;font-weight:600;color:#123c4c;margin-bottom:12px}@media(max-width:950px){.rg-page .rg-grid{grid-template-columns:1fr}.rg-page .rg-metrics{grid-template-columns:repeat(2,minmax(0,1fr))}}@media(max-width:560px){.rg-page .rg-filters,.rg-page .rg-metrics{grid-template-columns:1fr}.rg-page{padding:12px 8px}.rg-page h1{font-size:26px}}"
rg_ui <- function(id, b, linked = FALSE) {
  ns <- shiny::NS(id)
  card <- function(title, subtitle, ...) shiny::tags$section(class = "rg-card", shiny::tags$h3(title), shiny::tags$p(class = "rg-caption", subtitle), ...)
  tile <- function(name, title, subtitle) shiny::tags$div(class = "rg-tile", shiny::tags$div(class = "rg-tile-label", title), shiny::tags$div(class = "rg-value", shiny::textOutput(ns(name), inline = TRUE)), shiny::tags$div(class = "rg-caption", subtitle))
  cf_panel <- card("County ITN coverage scenarios", "Retrospective conditional estimates for the selected county and year. Change the historical coverage profile while keeping measured climate, county and month-year effects fixed.", shiny::tags$div(class = "rg-note", "This model uses 2017–2025 outcomes, including the displayed years. It is not the environmental holdout model or a causal estimate. Other interventions and unmeasured factors may explain the association."), shiny::uiOutput(ns("cf_choice")), shiny::uiOutput(ns("cf_cards")), shiny::textOutput(ns("cf_interpretation")), plotly::plotlyOutput(ns("cf_curve"), height = "340px"), shiny::downloadButton(ns("cf_download"), "Download selected county coverage scenarios"), shiny::tags$details(shiny::tags$summary("Model and uncertainty details"), DT::DTOutput(ns("cf_metadata")), shiny::tags$p(class = "rg-caption", "Intervals cover the fitted contrast only, conditional on model and covariates. They do not measure the uncertainty of observed incidence, environmental predictions or future outcomes. County historical coverage ranges do not establish joint covariate support.")))
  scenario_panel <- card("Explore hypothetical intervention strategies", "Script 10 results: same generic model, 1,095 days, 80% assumed coverage for each enabled intervention. These outcomes do not change when you select a county.", shiny::tags$div(class = "rg-note", "Observed ITN coverage is available; county-month IRS, improved-treatment and LSM coverage are not. This comparison is not an explanation of the observed incidence gap or a county forecast."), plotly::plotlyOutput(ns("scenario_compare"), height = "340px"), shiny::tags$details(shiny::tags$summary("Scenario results and reproduction numbers"), DT::DTOutput(ns("scenario_table"))), if (isTRUE(linked)) shiny::tagList(shiny::tags$h4("Explore a scenario for the selected county context"), shiny::textOutput(ns("scenario_context")), shiny::selectInput(ns("scenario_preset"), "Illustrative strategy", c("ITN only at supplied coverage" = "itn", "ITN + IRS" = "irs", "ITN + improved treatment" = "treat", "ITN + larval source management" = "lsm", "ITN + all three additional strategies" = "combined"), selected = "combined"), shiny::sliderInput(ns("additional_coverage"), "Assumed coverage of enabled additional strategies (%)", min = 0, max = 100, value = 80, step = 1), shiny::tags$p(class = "rg-caption", "The county's supplied annual ITN coverage is rounded to the nearest percentage point as an assumption only. Additional coverage is hypothetical. The model uses the same generic population and biological parameters for every county; compare against its no-additional-intervention reference."), shiny::actionButton(ns("open_simulator"), "Open intervention simulator with these settings", class = "btn-primary")) else shiny::tags$p(class = "rg-caption", "Standalone preview: use the Interventions tab in the original dashboard to explore these assumptions interactively."))
  shiny::tags$main(class = "rg-page", shiny::tags$style(shiny::HTML(rg_css)), shiny::tags$div(class = "rg-kicker", "09 / INTERVENTION PERFORMANCE"), shiny::tags$h1("Environmental risk and malaria incidence gaps"), shiny::tags$p(class = "rg-caption", "Where is recorded malaria incidence lower than expected from environmental conditions, and how does this relate to supplied ITN coverage?"), shiny::tags$div(class = "rg-note", "Exploratory screening, not causal attribution. Expected incidence reflects historical conditions including existing interventions. Positive gaps do not represent infections averted by nets."), card("Explore the holdout years", sprintf("All summaries are means of monthly rates. Screening requires expected incidence ≥ %.2f, positive gap ≥ %.2f per 1,000, and ITN coverage ≥ %.0f%%. Click a county to explore.", b$Thresholds$High_Expected, b$Thresholds$Material_Gap, 100*b$Thresholds$High_ITN), shiny::tags$div(class = "rg-filters", shiny::selectInput(ns("year"), "Holdout year", sort(unique(b$Annual$year), decreasing = TRUE), selectize = FALSE), shiny::selectInput(ns("county"), "County for detailed trends", sort(unique(b$Annual$county)), selected = sort(unique(b$Annual$county))[1]), shiny::selectInput(ns("indicator"), "Map indicator", c("Incidence gap (expected − observed)" = "Gap", "Environmental expected incidence" = "Expected", "Observed malaria incidence" = "Observed", "ITN coverage" = "ITN_Coverage", "Screening classification" = "Classification")))), shiny::tags$div(class = "rg-metrics", tile("candidates", "Screening candidates", "All three screening criteria met"), tile("risk", "High-expected counties", "Count above the frozen calibration threshold"), tile("gap", "Mean county incidence gap", "Expected minus observed / 1,000"), tile("itn", "Mean supplied ITN coverage", "Equal-weight county mean")), shiny::tags$div(class = "rg-grid", card("County map", "Fixed scale across holdout years; expected and observed maps share the same scale.", leaflet::leafletOutput(ns("map"), height = "610px"), shiny::actionButton(ns("fit"), "Fit Kenya")), shiny::tags$div(card("Expected versus observed", "Below the diagonal: observed incidence is lower than expected. Colour shows supplied ITN coverage.", plotly::plotlyOutput(ns("scatter"), height = "370px")), card("Largest incidence gaps", "Top and bottom eight counties; positive gaps mean lower recorded incidence.", plotly::plotlyOutput(ns("ranking"), height = "420px")))), card("County-specific monthly trends", "Observed and expected monthly incidence, with a separate ITN coverage chart. Error bands are empirical monthly bands, not annual confidence intervals.", shiny::textOutput(ns("county_summary")), plotly::plotlyOutput(ns("trend"), height = "360px"), plotly::plotlyOutput(ns("coverage"), height = "240px")), cf_panel, scenario_panel, card("Adjusted coverage associations", "County and month-year fixed effects; 95% county-clustered intervals. Estimates describe change in the geometric scale of 1 + incidence, per ten percentage-point coverage difference.", plotly::plotlyOutput(ns("association"), height = "360px"), DT::DTOutput(ns("association_table"))), card("County screening results", "Positive gap alone is not evidence of prevention success. Outside-range counts flag potential extrapolation.", shiny::checkboxInput(ns("only_candidates"), "Show screening candidates only", FALSE), shiny::downloadButton(ns("download"), "Download displayed county results"), shiny::tags$div(class = "rg-table", DT::DTOutput(ns("table")))), shiny::tags$details(class = "rg-card", shiny::tags$summary("Benchmark validation, threshold sensitivity and limitations"), DT::DTOutput(ns("metrics")), DT::DTOutput(ns("intervals")), DT::DTOutput(ns("sensitivity")), DT::DTOutput(ns("persistence")), DT::DTOutput(ns("notes"))))
}
rg_server <- function(id, b, on_scenario = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    annual <- shiny::reactive({shiny::req(input$year); dplyr::filter(b$Annual, year == as.integer(input$year))})
    selected_county <- shiny::reactive({shiny::req(input$county); dplyr::filter(b$Monthly, county == input$county) |> dplyr::arrange(date)})
    table_data <- shiny::reactive({x <- annual(); if (isTRUE(input$only_candidates)) x <- dplyr::filter(x, Candidate); x |> dplyr::select(county, year, Expected, Observed, Gap, ITN_Coverage, Classification, Months_Outside_Range, Gap_Rank) |> dplyr::arrange(Gap_Rank)})
    dt <- function(x) {x <- as.data.frame(x); for (nm in names(x)) if (is.numeric(x[[nm]])) x[[nm]] <- signif(x[[nm]], 5); names(x) <- gsub("_", " ", names(x), fixed = TRUE); DT::datatable(x, rownames = FALSE, escape = TRUE, options = list(pageLength = 8, scrollX = TRUE, autoWidth = FALSE))}
    finish <- function(p, xlab, ylab, extra = list()) {opts <- list(xaxis = list(title = xlab, automargin = TRUE, gridcolor = "#edf1f5"), yaxis = list(title = ylab, automargin = TRUE, gridcolor = "#edf1f5"), margin = list(l = 70, r = 30, t = 18, b = 65), font = list(family = "Arial", size = 12, color = "#334155"), legend = list(orientation = "h"), paper_bgcolor = "white", plot_bgcolor = "white"); p <- do.call(plotly::layout, c(list(p), utils::modifyList(opts, extra))); plotly::config(p, displaylogo = FALSE, responsive = TRUE)}

    cf_data <- shiny::reactive({shiny::req(input$county, input$year); x <- dplyr::filter(b$ITN_Scenarios, county == input$county, year == as.integer(input$year)); shiny::req(nrow(x) > 0); dplyr::arrange(x, Alternative_ITN)})
    output$cf_choice <- shiny::renderUI({x <- cf_data(); d <- dplyr::filter(b$ITN_Default, county == input$county, year == as.integer(input$year)); shiny::req(nrow(d) == 1L); labels <- ifelse(x$Is_Observed_Profile, sprintf("%.2f%% (actual monthly profile)", 100*x$Alternative_ITN), sprintf("%.2f%% (%+.2f pp each month)", 100*x$Alternative_ITN, x$Shift_pp)); shiny::tagList(shiny::selectInput(ns("cf_selected"), "Alternative mean ITN coverage (supported profiles only)", choices = stats::setNames(x$Scenario_ID, labels), selected = d$Scenario_ID, selectize = FALSE), shiny::tags$p(class = "rg-caption", sprintf("County historical monthly coverage range: %.1f–%.1f%%. Available alternative annual means: %.2f–%.2f%%. The same percentage-point change is applied to every month.", 100*x$Support_Min[1], 100*x$Support_Max[1], 100*min(x$Alternative_ITN), 100*max(x$Alternative_ITN))))})
    cf_selected <- shiny::reactive({x <- cf_data(); shiny::req(input$cf_selected); r <- dplyr::filter(x, Scenario_ID == input$cf_selected); shiny::req(nrow(r) == 1L); r})
    output$cf_cards <- shiny::renderUI({r <- cf_selected(); tile <- function(title, value, caption) shiny::tags$div(class = "rg-tile", shiny::tags$div(class = "rg-tile-label", title), shiny::tags$div(class = "rg-value", value), shiny::tags$div(class = "rg-caption", caption)); shiny::tagList(shiny::tags$div(class = "rg-metrics", tile("Environmental expected", sprintf("%.2f", r$Environmental_Expected), "Separate out-of-sample benchmark / 1,000"), tile("Observed incidence", sprintf("%.2f", r$Observed), "Recorded mean monthly rate / 1,000"), tile("Fitted at actual coverage", sprintf("%.2f", r$Fitted_Actual), sprintf("Observed ITN mean %.2f%%", 100*r$Observed_ITN)), tile("Fitted at alternative coverage", sprintf("%.2f", r$Predicted_Alternative), sprintf("Alternative ITN mean %.2f%%", 100*r$Alternative_ITN))), shiny::tags$div(class = "rg-note", shiny::tags$strong(sprintf("Alternative minus fitted actual: %+.2f per 1,000", r$Difference)), shiny::tags$p(sprintf("Approximate 95%% confidence interval: %+.2f to %+.2f. These are model-associated differences in mean monthly incidence, not infections averted.", r$Lower, r$Upper))))})
    output$cf_interpretation <- shiny::renderText({r <- cf_selected(); x <- cf_data(); if (all(x$Is_Observed_Profile)) return("No distinct alternative profile meets the county historical coverage range. No effect is inferred."); if (r$Is_Observed_Profile) return("The actual monthly coverage profile is selected. The fitted contrast is zero by construction, not evidence of no ITN effect."); direction <- if (r$Difference > 0) "higher" else if (r$Difference < 0) "lower" else "unchanged"; evidence <- if (r$Lower <= 0 && r$Upper >= 0) "The interval includes zero; the direction is inconclusive." else "The interval excludes zero under this model, but confounding may remain."; paste(sprintf("%s, %d: at the selected %+.2f percentage-point shift, the fitted incidence is %s than at actual coverage.", r$county, r$year, r$Shift_pp, direction), evidence, if (r$Clipped_Actual_Months + r$Clipped_Alternative_Months > 0) "Some fitted monthly rates were truncated at zero; interpret the interval cautiously." else "")})
    output$cf_curve <- plotly::renderPlotly({x <- cf_data(); r <- cf_selected(); actual <- dplyr::filter(x, Is_Observed_Profile); p <- plotly::plot_ly() |> plotly::add_trace(x = 100*x$Alternative_ITN, y = x$Predicted_Alternative, type = "scatter", mode = "lines+markers", name = "Fitted alternative profiles", line = list(color = "#087f80", width = 2), marker = list(size = 4), hovertemplate = "Coverage %{x:.2f}%<br>Fitted rate %{y:.2f}<extra></extra>") |> plotly::add_trace(x = 100*actual$Observed_ITN, y = actual$Fitted_Actual, type = "scatter", mode = "markers", name = "Fitted actual profile", marker = list(color = "#224762", size = 12, symbol = "diamond")) |> plotly::add_trace(x = 100*r$Alternative_ITN, y = r$Predicted_Alternative, type = "scatter", mode = "markers", name = "Selected alternative", marker = list(color = "#b45328", size = 12, symbol = "circle-open", line = list(width = 2))); finish(p, "Mean ITN coverage (%)", "Fitted monthly incidence / 1,000", list(yaxis = list(rangemode = "tozero"), legend = list(orientation = "h", y = -0.25)))})
    output$cf_metadata <- DT::renderDT(dt(b$ITN_Metadata))
    output$cf_download <- shiny::downloadHandler(filename = function() paste0("itn_coverage_scenarios_", cf_data()$county_id[1], "_", input$year, ".csv"), content = function(file) utils::write.csv(cf_data(), file, row.names = FALSE))
    output$scenario_compare <- plotly::renderPlotly({x <- b$Scenario_Comparison |> dplyr::filter(Scenario != "No_Intervention") |> dplyr::arrange(Person_Day_Reduction_Percent); p <- plotly::plot_ly(x = x$Person_Day_Reduction_Percent, y = x$Intervention, type = "bar", orientation = "h", marker = list(color = ifelse(x$Scenario == "Combined_High", "#123c4c", "#087f80")), text = sprintf("%.1f%%", x$Person_Day_Reduction_Percent), textposition = "auto", hovertemplate = "%{y}<br>Infectious person-day reduction: %{x:.2f}%<extra></extra>"); finish(p, "Reduction in infectious person-days (%)", "", list(yaxis = list(categoryorder = "array", categoryarray = x$Intervention), margin = list(l = 160), showlegend = FALSE))})
    output$scenario_table <- DT::renderDT(dt(dplyr::select(b$Scenario_Comparison, Intervention, Assumed_Coverage_Percent, Simulation_Days, Final_Control_R0, Final_Prevalence, Infection_Reduction_Percent, Person_Day_Reduction_Percent)))
    county_context <- shiny::reactive({shiny::req(input$county, input$year); x <- dplyr::filter(annual(), county == input$county); shiny::req(nrow(x) == 1L); x})
    if (is.function(on_scenario)) {
      output$scenario_context <- shiny::renderText({x <- county_context(); sprintf("%s, %d | Supplied ITN coverage %.1f%% | Expected %.2f, observed %.2f, gap %+.2f per 1,000. This context does not calibrate the model.", x$county, x$year, 100*x$ITN_Coverage, x$Expected, x$Observed, x$Gap)})
      shiny::observeEvent(input$open_simulator, {x <- county_context(); shiny::req(input$scenario_preset, input$additional_coverage); shiny::req(input$scenario_preset %in% c("itn", "irs", "treat", "lsm", "combined"), is.finite(input$additional_coverage), input$additional_coverage >= 0, input$additional_coverage <= 100); v <- input$additional_coverage; preset <- input$scenario_preset; on_scenario(context = sprintf("%s (%d): supplied annual ITN coverage %.1f%%; illustrative input %d%%. Expected incidence %.2f, observed %.2f per 1,000. This is context only, not county calibration.", x$county, x$year, 100*x$ITN_Coverage, as.integer(round(100*x$ITN_Coverage)), x$Expected, x$Observed), values = c(itn = round(100*x$ITN_Coverage), itne = 50, itnm = 30, irs = if (preset %in% c("irs", "combined")) v else 0, irse = 50, treat = if (preset %in% c("treat", "combined")) v else 0, treatdur = 14, lsm = if (preset %in% c("lsm", "combined")) v else 0, lsme = 50, start = 0, scaleup = 0, decay = 0, idays = 1095))}, ignoreInit = TRUE)
    }
    output$candidates <- shiny::renderText(sum(annual()$Candidate))
    output$risk <- shiny::renderText(sum(annual()$High_Expected))
    output$gap <- shiny::renderText(sprintf("%+.2f", mean(annual()$Gap)))
    output$itn <- shiny::renderText(sprintf("%.1f%%", 100*mean(annual()$ITN_Coverage)))
    output$map <- leaflet::renderLeaflet({
      shiny::req(input$indicator)
      x <- dplyr::left_join(b$Geometry, annual(), by = c("county_id", "county")); indicator <- input$indicator
      if (identical(indicator, "Classification")) {pal <- leaflet::colorFactor(unname(rg_colours), domain = names(rg_colours), levels = names(rg_colours), ordered = TRUE); title <- "Screening classification"; values <- names(rg_colours)} else {
        if (identical(indicator, "Gap")) {lim <- max(1e-8, abs(b$Annual$Gap)); domain <- c(-lim, lim); palette <- c("#B45328", "#F7F8F7", "#087F80"); title <- "Gap / 1,000"} else if (identical(indicator, "ITN_Coverage")) {domain <- c(0, 1); palette <- "YlGnBu"; title <- "ITN coverage (proportion)"} else {domain <- range(c(b$Annual$Expected, b$Annual$Observed)); if (diff(domain) == 0) domain <- domain + c(-.5, .5); palette <- "YlGnBu"; title <- "Mean rate / 1,000"}
        pal <- leaflet::colorNumeric(palette, domain = domain); values <- domain
      }
      text <- sprintf("%s | expected %.2f | observed %.2f | gap %+.2f | ITN %.1f%%", x$county, x$Expected, x$Observed, x$Gap, 100*x$ITN_Coverage)
      bb <- sf::st_bbox(x)
      leaflet::leaflet(x, options = leaflet::leafletOptions(preferCanvas = TRUE, minZoom = 4, maxZoom = 12)) |> leaflet::addPolygons(fillColor = pal(x[[indicator]]), fillOpacity = .9, color = "#ffffff", weight = 1, layerId = x$county_id, label = text, highlightOptions = leaflet::highlightOptions(weight = 3, color = "#123c4c", bringToFront = TRUE)) |> leaflet::addLegend(position = "bottomright", pal = pal, values = values, title = title, opacity = 1) |> leaflet::fitBounds(bb[["xmin"]], bb[["ymin"]], bb[["xmax"]], bb[["ymax"]])
    })
    shiny::observeEvent(input$map_shape_click, {key <- input$map_shape_click$id; county_name <- b$Annual$county[match(key, b$Annual$county_id)]; if (length(county_name) == 1L && !is.na(county_name)) shiny::updateSelectInput(session, "county", selected = county_name)})
    shiny::observeEvent(input$fit, {bb <- sf::st_bbox(b$Geometry); leaflet::leafletProxy("map", session = session) |> leaflet::fitBounds(bb[["xmin"]], bb[["ymin"]], bb[["xmax"]], bb[["ymax"]])})
    output$scatter <- plotly::renderPlotly({x <- annual(); lim <- range(c(0, x$Observed, x$Expected)); p <- plotly::plot_ly() |> plotly::add_trace(x = lim, y = lim, type = "scatter", mode = "lines", name = "Equal incidence", line = list(color = "#94a3b8", dash = "dash"), hoverinfo = "skip") |> plotly::add_trace(x = x$Expected, y = x$Observed, type = "scatter", mode = "markers", name = "Counties", text = sprintf("%s<br>Gap: %+.2f<br>ITN: %.1f%%", x$county, x$Gap, x$ITN_Coverage*100), hovertemplate = "%{text}<br>Expected: %{x:.2f}<br>Observed: %{y:.2f}<extra></extra>", marker = list(color = x$ITN_Coverage, cmin = 0, cmax = 1, colorscale = "Viridis", showscale = TRUE, size = ifelse(x$Candidate, 13, 9), line = list(color = "#ffffff", width = 1), colorbar = list(title = "ITN", tickformat = ".0%"))); finish(p, "Expected / 1,000", "Observed / 1,000", list(xaxis = list(range = lim), yaxis = list(range = lim), shapes = list(list(type = "line", x0 = b$Thresholds$High_Expected, x1 = b$Thresholds$High_Expected, y0 = 0, y1 = 1, yref = "paper", line = list(color = "#64748b", dash = "dot")))))})
    output$ranking <- plotly::renderPlotly({x <- annual() |> dplyr::arrange(Gap); x <- dplyr::bind_rows(head(x, 8), tail(x, 8)); p <- plotly::plot_ly(x = x$Gap, y = factor(x$county, levels = x$county), type = "bar", orientation = "h", marker = list(color = ifelse(x$Candidate, "#087f80", ifelse(x$Gap < 0, "#b45328", "#94b8b6"))), hovertemplate = "%{y}: %{x:.2f}<extra></extra>"); finish(p, "Expected minus observed / 1,000", "", list(showlegend = FALSE, margin = list(l = 110), yaxis = list(categoryorder = "array", categoryarray = x$county)))})
    output$county_summary <- shiny::renderText({shiny::req(input$county); x <- dplyr::filter(annual(), county == input$county); shiny::req(nrow(x) == 1L); sprintf("%s, %d: expected %.2f; observed %.2f; gap %+.2f per 1,000; ITN %.1f%%; %s. Months outside training feature ranges: %d.", x$county, x$year, x$Expected, x$Observed, x$Gap, 100*x$ITN_Coverage, x$Classification, x$Months_Outside_Range)})
    output$trend <- plotly::renderPlotly({x <- selected_county(); p <- plotly::plot_ly() |> plotly::add_trace(x = x$date, y = x$Lower, type = "scatter", mode = "lines", line = list(width = 0), showlegend = FALSE, hoverinfo = "skip") |> plotly::add_trace(x = x$date, y = x$Upper, type = "scatter", mode = "lines", fill = "tonexty", fillcolor = "rgba(8,127,128,0.12)", line = list(width = 0), name = "Empirical monthly band") |> plotly::add_trace(x = x$date, y = x$Expected, type = "scatter", mode = "lines", name = "Expected", line = list(color = "#087f80", width = 2.5)) |> plotly::add_trace(x = x$date, y = x$Observed, type = "scatter", mode = "lines+markers", name = "Observed", line = list(color = "#224762", width = 2.5), marker = list(size = 4)); finish(p, "Month", "Incidence / 1,000")})
    output$coverage <- plotly::renderPlotly({x <- selected_county(); p <- plotly::plot_ly(x = x$date, y = x$ITN_Coverage, type = "scatter", mode = "lines+markers", name = "ITN coverage", line = list(color = "#087f80", width = 2.5)); finish(p, "Month", "ITN coverage", list(yaxis = list(tickformat = ".0%", range = c(0, 1)), showlegend = FALSE))})
    output$association <- plotly::renderPlotly({p <- plotly::plot_ly(); for (spec in unique(b$Associations$Specification)) {x <- dplyr::filter(b$Associations, Specification == spec); p <- plotly::add_trace(p, x = x$Lag_Months + if (spec == "County_Time_FE") -.18 else .18, y = x$Ratio_Change_Percent, type = "scatter", mode = "markers", name = if (spec == "County_Time_FE") "County + time FE" else "County + time FE + climate", error_y = list(type = "data", symmetric = FALSE, array = x$Upper_Percent - x$Ratio_Change_Percent, arrayminus = x$Ratio_Change_Percent - x$Lower_Percent), marker = list(size = 9), text = sprintf("Lag %d months; BH p %.3g", x$Lag_Months, x$P_BH), hovertemplate = "%{text}<br>Change %{y:.2f}%<extra></extra>")}; finish(p, "ITN lag (months)", "Change in geometric scale of 1 + incidence (%)", list(xaxis = list(tickvals = c(0, 3, 6, 12)), shapes = list(list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = 0, y1 = 0, line = list(color = "#94a3b8", dash = "dash")))))})
    output$table <- DT::renderDT(dt(table_data()))
    output$association_table <- DT::renderDT(dt(b$Associations))
    output$metrics <- DT::renderDT(dt(b$Performance))
    output$intervals <- DT::renderDT(dt(b$Intervals))
    output$sensitivity <- DT::renderDT(dt(b$Sensitivity))
    output$persistence <- DT::renderDT(dt(b$Persistence))
    output$notes <- DT::renderDT(dt(b$Notes))
    output$download <- shiny::downloadHandler(filename = function() paste0("county_incidence_gaps_", input$year, ".csv"), content = function(file) utils::write.csv(table_data(), file, row.names = FALSE))
  })
}
)---"
invisible(parse(text = module_source))
module_path <- file.path(performance_data_dir, "risk_gap_module.R")
writeLines(enc2utf8(module_source), module_path, useBytes = TRUE)


# 9. Local Shiny Integration ----
## 9.1. Build Separate Candidate Application ----
# Never overwrite app/ or alter Script 11's fixed 36-file manifest.
# If v3.0 is installed, add a ninth tab to a separate copy. Otherwise build a standalone preview.
original_app <- file.path(root, "app")
original_app_path <- file.path(original_app, "app.R")
original_manifest_path <- file.path(original_app, "asset_manifest.csv")
candidate_dir <- tempfile("risk_gap_candidate_", tmpdir = root)
dir.create(candidate_dir)
base_files <- character()
mode <- "Standalone risk-gap preview"
base_source <- if (file.exists(original_app_path)) readLines(original_app_path, warn = FALSE, encoding = "UTF-8") else character()
is_v3 <- length(base_source) > 0 && any(grepl('app_version <- "3.0"', base_source, fixed = TRUE))
if (is_v3 && file.exists(original_manifest_path)) {
  bm <- read.csv(original_manifest_path, stringsAsFactors = FALSE)
  if (all(c("File", "MD5") %in% names(bm)) && nrow(bm) == 36L && !anyDuplicated(bm$File) && all(grepl("^(data/[A-Za-z0-9_]+\\.rds|models/[A-Za-z0-9_]+\\.(rds|R))$", bm$File)) && all(file.exists(file.path(original_app, bm$File))) && identical(tolower(unname(tools::md5sum(file.path(original_app, bm$File)))), tolower(bm$MD5))) {
    ui_pos <- which(grepl("^ui <- navbarPage", base_source))
    # Match the exact tab prefix without regex escaping.
    tab_pos <- which(startsWith(base_source, '  tabPanel("Methodology",'))
    server_pos <- which(startsWith(base_source, "server <- function(input, output, session) {"))
    status_pos <- which(startsWith(base_source, '  output$int_status <- renderText(i_status())'))
    intervention_tab <- which(startsWith(base_source, '  tabPanel("Interventions",'))
    if (length(ui_pos) == 1L && length(tab_pos) == 1L && length(server_pos) == 1L && length(status_pos) == 1L && length(intervention_tab) == 1L) {
      base_files <- c("asset_manifest.csv", bm$File)
      for (rel in base_files) {dest <- file.path(candidate_dir, rel); dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE); if (!file.copy(file.path(original_app, rel), dest)) stop("Unable to copy candidate asset: ", rel)}
      base_source <- sub('app_version <- "3.0"', 'app_version <- "3.4"', base_source, fixed = TRUE)
      # Add a visible county-context note; existing results stay labelled until a new run.
      old_anchor <- 'Initial results show the precomputed combined 80% scenario."),'
      new_anchor <- 'Initial results show the precomputed combined 80% scenario."), uiOutput("rg_context_panel"),'
      if (!grepl(old_anchor, base_source[intervention_tab], fixed = TRUE)) stop("Intervention UI integration anchor not found.")
      base_source[intervention_tab] <- sub(old_anchor, new_anchor, base_source[intervention_tab], fixed = TRUE)
      handoff_source <- c('  rg_context <- reactiveVal(NULL)', '  output$rg_context_panel <- renderUI({x <- rg_context(); if (is.null(x)) return(NULL); tags$div(class = "notice", tags$strong("Selected county context (not a county-specific forecast)"), tags$p(x), actionButton("rg_back", "Return to risk gaps"))})', '  observeEvent(input$rg_back, updateTabsetPanel(session, "module", selected = "Risk gaps"), ignoreInit = TRUE)', '  rg_server("riskgap", risk_gap_bundle, on_scenario = function(context, values) {rg_context(context); for (id in names(values)) updateSliderInput(session, id, value = values[[id]]); i_status("Settings loaded from Risk gaps. Charts and metrics still show the previous scenario. Click Run intervention to calculate the new illustrative scenario."); updateTabsetPanel(session, "module", selected = "Interventions")})', '  observeEvent(input$resetint, {rg_context(NULL)}, ignoreInit = TRUE)')
      base_source <- append(base_source, handoff_source, after = status_pos)
      base_source <- append(base_source, '  tabPanel("Risk gaps", rg_ui("riskgap", risk_gap_bundle, linked = TRUE)),', after = tab_pos - 1L)
      base_source <- append(base_source, c('sys.source("risk_gap_module.R", envir = environment())', 'risk_gap_bundle <- readRDS("risk_gap_bundle.rds")', 'risk_manifest <- read.csv("risk_gap_manifest.csv", stringsAsFactors = FALSE)', 'stopifnot(identical(risk_manifest$File, c("risk_gap_bundle.rds", "risk_gap_module.R")), identical(tolower(unname(tools::md5sum(risk_manifest$File))), tolower(risk_manifest$MD5)), identical(risk_gap_bundle$Publication_Approved, FALSE))'), after = ui_pos - 1L)
      app_text <- base_source
      mode <- "Integrated nine-tab Version 3.4 with ITN coverage scenarios and scenario handoff"
    }
  }
}
if (!length(base_files)) app_text <- c('library(shiny)', 'risk_manifest <- read.csv("risk_gap_manifest.csv", stringsAsFactors = FALSE)', 'stopifnot(identical(risk_manifest$File, c("risk_gap_bundle.rds", "risk_gap_module.R")), identical(tolower(unname(tools::md5sum(risk_manifest$File))), tolower(risk_manifest$MD5)))', 'sys.source("risk_gap_module.R", envir = environment())', 'risk_gap_bundle <- readRDS("risk_gap_bundle.rds")', 'stopifnot(identical(risk_gap_bundle$Publication_Approved, FALSE))', 'ui <- fluidPage(title = "Kenya Malaria Intelligence | Risk gaps", tags$head(tags$style(HTML("body{background:#f3f6f8}"))), rg_ui("riskgap", risk_gap_bundle))', 'server <- function(input, output, session) rg_server("riskgap", risk_gap_bundle)', 'shinyApp(ui, server)')
stopifnot(file.copy(bundle_path, file.path(candidate_dir, "risk_gap_bundle.rds")), file.copy(module_path, file.path(candidate_dir, "risk_gap_module.R")))
risk_files <- c("risk_gap_bundle.rds", "risk_gap_module.R")
risk_manifest <- tibble(File = risk_files, MD5 = unname(tools::md5sum(file.path(candidate_dir, risk_files))), Publication_Status = "Candidate only; permissions pending")
write_csv(risk_manifest, file.path(candidate_dir, "risk_gap_manifest.csv"))
writeLines(enc2utf8(app_text), file.path(candidate_dir, "app.R"), useBytes = TRUE)
invisible(parse(file = file.path(candidate_dir, "app.R"), encoding = "UTF-8"))
preflight <- function(path) {
  wd <- getwd(); on.exit(setwd(wd), add = TRUE); setwd(path)
  e <- new.env(parent = globalenv()); source("app.R", local = e, encoding = "UTF-8")
  h <- as.character(htmltools::renderTags(e$ui)$html)
  stopifnot(grepl("Environmental risk and malaria incidence gaps", h, fixed = TRUE), grepl("riskgap-map", h, fixed = TRUE), grepl("riskgap-scenario_compare", h, fixed = TRUE), grepl("riskgap-cf_choice", h, fixed = TRUE), grepl("riskgap-cf_curve", h, fixed = TRUE))
  if (length(base_files)) stopifnot(grepl("riskgap-open_simulator", h, fixed = TRUE), grepl("rg_context_panel", h, fixed = TRUE), grepl("v3.4", h, fixed = TRUE))
  invisible(TRUE)
}
ui_check <- tryCatch({preflight(candidate_dir); TRUE}, error = function(e) {message("Candidate UI preflight failed: ", conditionMessage(e)); FALSE})
if (!ui_check) stop("Analytical outputs were saved. Existing app is unchanged. Candidate left at: ", candidate_dir)
# Keep the validated candidate in its own named directory; never delete existing apps.
performance_app_dir <- file.path(root, "app_risk_gaps_v3_4")
if (dir.exists(performance_app_dir) || file.exists(performance_app_dir)) performance_app_dir <- tempfile("app_risk_gaps_v3_4_", tmpdir = root)
stopifnot(file.rename(candidate_dir, performance_app_dir))
writeLines(c("LOCAL RESEARCH PREVIEW ONLY", "Publication approval: FALSE", "Do not deploy before confirming surveillance, survey (if integrated), and boundary redistribution permissions.", "The original app/ remains unchanged.", paste("Mode:", mode)), file.path(performance_app_dir, "DEPLOYMENT_REVIEW.txt"))
writeLines(c("app.R", base_files, "risk_gap_manifest.csv", risk_files), file.path(performance_app_dir, "candidate_asset_list.txt"))


# 10. Execution Summary ----
## 10.1. Final Inventories ----
execution_summary <- tibble(Script_Version = script_version, County_Month_Records = nrow(panel), Counties = n_distinct(panel$county_id), Benchmark_Fits = length(fits), Association_Fits = length(association_fits), Holdout_Predictions = sum(primary_predictions$Evaluation == "Fixed holdout"), Holdout_County_Years = nrow(holdout_annual), Candidate_County_Years = nrow(priority_counties), Persistent_Candidates = sum(persistence$Persistent_Candidate), Validation_Passed = sum(performance_validation_checks$Passed), Validation_Total = nrow(performance_validation_checks), Linked_Scenarios = nrow(scenario_comparison), ITN_Coverage_Scenarios = nrow(cf_scenarios), County_Years_With_Alternatives = sum(!cf_default$Is_Observed_Profile), Application_Mode = mode, UI_Preflight = ui_check, Publication_Approved = FALSE, Execution_Seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")))
write_csv(execution_summary, file.path(performance_table_dir, "performance_execution_summary.csv"))
writeLines(capture.output(sessionInfo()), file.path(performance_table_dir, "session_info.txt"))
performance_table_files <- c(performance_table_files, file.path(performance_table_dir, c("performance_execution_summary.csv", "session_info.txt")))
print(execution_summary, width = Inf)
cat("\nPrimary candidate counties (zero is a valid finding):\n")
print(select(priority_counties, county, year, Expected, Observed, Gap, ITN_Coverage, Months_Outside_Range), n = Inf)
cat("\nApplication:", normalizePath(performance_app_dir, winslash = "/"), "\nMode:", mode, "\nPublication approval: PENDING.\n")
cat("Run shiny::runApp(performance_app_dir, launch.browser = TRUE) to preview.\n")
if (isTRUE(getOption("kenya.launch.risk.gaps", FALSE))) shiny::runApp(performance_app_dir, host = "127.0.0.1", launch.browser = TRUE)
