
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 05_complex_survey_analysis.R
# PURPOSE: Complex Survey Analysis and Malaria Indicators
# VERSION: 2.2
# ============================================================


# 1. Initialisation and Data Import ----
## 1.1. Libraries and Configuration ----
library(tidyverse)
library(haven)
library(labelled)
library(lubridate)
library(survey)
library(srvyr)
library(here)
library(scales)
survey_start <- Sys.time()
set.seed(2026)
options(scipen = 999, survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
processed_dir <- here("data/processed/analytical")
survey_table_dir <- here("outputs/tables/survey")
survey_figure_dir <- here("outputs/figures/survey")
survey_model_dir <- here("data/processed/survey")
dir.create(survey_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(survey_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(survey_model_dir, recursive = TRUE, showWarnings = FALSE)
minimum_sample_size <- 30L
confidence_level <- 0.95
primary_colour <- "#176B87"
secondary_colour <- "#C96A35"
survey_colours <- c("KMIS 2020" = primary_colour, "DHS 2022" = secondary_colour)
diagnostic_colours <- c("Microscopy" = primary_colour, "RDT" = secondary_colour)
provisional_caption <- "Provisional survey-weighted estimates; indicator definitions and sampling assumptions require verification."
saved_figures <- character()

## 1.2. Data Import and Validation ----
prepared_path <- file.path(processed_dir, "malaria_risk_analysis.rds")
stopifnot(file.exists(prepared_path))
malaria_risk_analysis <- readRDS(prepared_path)
raw_survey_paths <- c(
  KMIS_PR = here("data/raw/kmis_2020/KEPR81DT/KEPR81FL.DTA"),
  DHS_PR = here("data/raw/dhs_2022/KEPR8CDT/KEPR8CFL.DTA"),
  KMIS_HR = here("data/raw/kmis_2020/KEHR81DT/KEHR81FL.DTA"),
  DHS_HR = here("data/raw/dhs_2022/KEHR8CDT/KEHR8CFL.DTA"),
  KMIS_IR = here("data/raw/kmis_2020/KEIR81DT/KEIR81FL.DTA"),
  DHS_IR = here("data/raw/dhs_2022/KEIR8CDT/KEIR8CFL.DTA")
)
if (any(!file.exists(raw_survey_paths))) stop("Missing raw survey files: ", paste(raw_survey_paths[!file.exists(raw_survey_paths)], collapse = ", "))
survey_inventory <- tibble(Dataset = names(raw_survey_paths), File_Size_MB = round(file.info(raw_survey_paths)$size / 1024^2, 2))
print(survey_inventory, n = Inf)

## 1.3. Analytical Functions ----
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
normalise_cluster <- function(x) {
  x <- str_trim(as.character(x))
  x[x == ""] <- NA_character_
  str_replace(x, "^0+(?=[0-9])", "")
}
require_variables <- function(data, variables, dataset_name) {
  missing_variables <- setdiff(variables, names(data))
  if (length(missing_variables)) stop(dataset_name, " is missing: ", paste(missing_variables, collapse = ", "))
}
selective_import <- function(path, variables) {
  available <- names(read_dta(path, n_max = 0))
  read_dta(path, col_select = tidyselect::all_of(intersect(variables, available)))
}
extract_value_labels <- function(data, variables, dataset_name) {
  map_dfr(intersect(variables, names(data)), function(variable) {
    labels <- attr(data[[variable]], "labels")
    if (is.null(labels)) return(tibble(Dataset = dataset_name, Variable = variable, Variable_Label = get_label(data[[variable]]), Code = NA_real_, Value_Label = NA_character_))
    tibble(Dataset = dataset_name, Variable = variable, Variable_Label = get_label(data[[variable]]), Code = as.numeric(labels), Value_Label = names(labels))
  })
}
verify_codes <- function(x, expected_codes, variable_name) {
  labels <- attr(x, "labels")
  if (is.null(labels)) stop("Missing value labels for ", variable_name)
  if (!all(expected_codes %in% as.numeric(labels))) stop("Unexpected coding for ", variable_name)
  invisible(TRUE)
}
binary_yes_no <- function(x) {
  labels <- attr(x, "labels")
  if (is.null(labels)) return(rep(NA_real_, length(x)))
  label_names <- str_to_lower(str_squish(names(labels)))
  yes_codes <- as.numeric(labels[label_names == "yes"])
  no_codes <- as.numeric(labels[label_names == "no"])
  case_when(to_numeric(x) %in% yes_codes ~ 1, to_numeric(x) %in% no_codes ~ 0, TRUE ~ NA_real_)
}
valid_category <- function(x) {
  result <- to_label(x)
  invalid <- str_detect(str_to_lower(result), "don't know|do not know|missing|not applicable|not stated|^na$|^dk$")
  result[invalid %in% TRUE] <- NA_character_
  result
}
prepare_design_variables <- function(data, weight, psu, strata) {
  require_variables(data, c(weight, psu, strata), "Survey dataset")
  data %>% mutate(survey_weight = to_numeric(.data[[weight]]) / 1000000, survey_psu = to_numeric(.data[[psu]]), survey_stratum = to_numeric(.data[[strata]]))
}
create_survey_design <- function(data) {
  require_variables(data, c("survey_weight", "survey_psu", "survey_stratum"), "Survey design")
  valid <- is.finite(data$survey_weight) & data$survey_weight > 0 & !is.na(data$survey_psu) & !is.na(data$survey_stratum)
  if (!all(valid)) stop("Invalid or missing survey design variables.")
  svydesign(ids = ~survey_psu, strata = ~survey_stratum, weights = ~survey_weight, data = data, nest = TRUE)
}
estimate_indicator <- function(design, outcome, indicator, group = "Overall") {
  x <- design$variables[[outcome]]
  valid <- !is.na(x) & is.finite(x) & x >= 0 & x <= 1
  n <- sum(valid)
  if (n == 0L) return(tibble(Indicator = indicator, Group = group, Unweighted_N = 0L, Missing_N = length(x), Weighted_Denominator = NA_real_, Estimate = NA_real_, SE = NA_real_, Lower_CI = NA_real_, Upper_CI = NA_real_, Design_Effect = NA_real_, Relative_SE = NA_real_, Design_DF = NA_real_, Reliability = "No valid observations"))
  domain <- design[valid, ]
  outcome_formula <- reformulate(outcome)
  estimate <- svymean(outcome_formula, domain, na.rm = TRUE, deff = "replace")
  p <- as.numeric(coef(estimate))[1]
  se <- as.numeric(SE(estimate))[1]
  design_df <- degf(domain)
  ci <- c(NA_real_, NA_real_)
  if (is.finite(p) && p > 0 && p < 1 && design_df > 0) {
    if (all(x[valid] %in% c(0, 1))) {
      ci <- tryCatch(as.numeric(confint(svyciprop(outcome_formula, domain, method = "logit", level = confidence_level, df = design_df))), error = function(e) c(NA_real_, NA_real_))
    } else {
      critical_value <- qt((1 + confidence_level) / 2, df = design_df)
      ci <- c(max(0, p - critical_value * se), min(1, p + critical_value * se))
    }
  }
  if (length(ci) != 2L || any(!is.finite(ci))) ci <- c(NA_real_, NA_real_)
  design_effect <- tryCatch(as.numeric(deff(estimate))[1], error = function(e) NA_real_)
  relative_se <- if (p > 0) se / p * 100 else NA_real_
  reliability <- case_when(n < minimum_sample_size ~ "Small sample", design_df <= 0 ~ "Insufficient design degrees of freedom", p %in% c(0, 1) ~ "Boundary estimate", !all(is.finite(ci)) ~ "Confidence interval unavailable", !is.na(relative_se) & relative_se > 30 ~ "High relative standard error", TRUE ~ "Review acceptable")
  tibble(Indicator = indicator, Group = group, Unweighted_N = n, Missing_N = sum(!valid), Weighted_Denominator = sum(weights(domain)), Estimate = p, SE = se, Lower_CI = ci[1], Upper_CI = ci[2], Design_Effect = design_effect, Relative_SE = relative_se, Design_DF = design_df, Reliability = reliability)
}
estimate_by_group <- function(design, outcome, group_variable, indicator) {
  if (!group_variable %in% names(design$variables)) return(tibble())
  groups <- sort(unique(na.omit(as.character(design$variables[[group_variable]]))))
  map_dfr(groups, function(group) {
    keep <- !is.na(design$variables[[group_variable]]) & as.character(design$variables[[group_variable]]) == group
    estimate_indicator(design[keep, ], outcome, indicator, group) %>% mutate(Group_Variable = group_variable, .before = 1)
  })
}
format_estimates <- function(data) {
  data %>% mutate(Estimate_Percentage = Estimate * 100, SE_Percentage_Points = SE * 100, Lower_CI_Percentage = Lower_CI * 100, Upper_CI_Percentage = Upper_CI * 100)
}
theme_malaria <- function(base_size = 12) {
  theme_minimal(base_size = base_size) + theme(plot.title = element_text(face = "bold", size = base_size + 3, colour = "#17324D"), plot.subtitle = element_text(colour = "#52616B"), plot.caption = element_text(colour = "#52616B", hjust = 0, size = base_size - 2), axis.title = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title.position = "plot", plot.caption.position = "plot", plot.margin = margin(15, 15, 15, 15))
}
save_survey_plot <- function(plot, filename, width = 10, height = 6) {
  output_file <- file.path(survey_figure_dir, paste0(filename, ".png"))
  ggsave(output_file, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  saved_figures <<- unique(c(saved_figures, output_file))
  invisible(plot)
}
plot_estimates <- function(data, title, subtitle, filename, grouping = "Indicator", horizontal = TRUE, width = 11, height = 7) {
  data <- data %>% filter(is.finite(Estimate), Unweighted_N >= minimum_sample_size)
  if (!nrow(data)) return(invisible(NULL))
  colours <- if (grouping == "Survey") survey_colours else diagnostic_colours
  plot <- ggplot(data, aes(x = Group, y = Estimate, colour = .data[[grouping]])) + geom_point(position = position_dodge(width = 0.4), size = 3) + geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), position = position_dodge(width = 0.4), width = 0.15, linewidth = 0.8, na.rm = TRUE) + scale_colour_manual(values = colours) + scale_y_continuous(labels = label_percent(), limits = c(0, NA)) + labs(title = title, subtitle = subtitle, x = NULL, y = "Survey-weighted proportion", colour = NULL, caption = provisional_caption) + theme_malaria()
  if (horizontal) plot <- plot + coord_flip()
  save_survey_plot(plot, filename, width, height)
}


# 2. Survey Design and Diagnostic Eligibility ----
## 2.1. Sampling Design and Weight Verification ----
message("Verifying survey design and sampling weights...")
member_variables <- c("hv001", "hv002", "hvidx", "hv005", "hv021", "hv022", "hv023", "hv024", "hv025", "hv102", "hv103", "hv104", "hv105", "hv270", "hml12", "hml16", "hml16a", "hml18", "hml30", "hml31", "hml32", "hml33", "hml35", "shzone", "shendem")
kmis_pr <- selective_import(raw_survey_paths[["KMIS_PR"]], member_variables)
dhs_pr <- selective_import(raw_survey_paths[["DHS_PR"]], member_variables)
kmis_pr <- prepare_design_variables(kmis_pr, "hv005", "hv021", "hv022")
dhs_pr <- prepare_design_variables(dhs_pr, "hv005", "hv021", "hv022")
member_design_datasets <- list("KMIS 2020" = kmis_pr, "DHS 2022" = dhs_pr)
survey_design_summary <- imap_dfr(member_design_datasets, function(data, survey_name) {
  tibble(Survey = survey_name, Records = nrow(data), PSUs = n_distinct(data$survey_psu), Strata = n_distinct(data$survey_stratum), Minimum_Weight = min(data$survey_weight), Mean_Weight = mean(data$survey_weight), Maximum_Weight = max(data$survey_weight), Invalid_Weights = sum(!is.finite(data$survey_weight) | data$survey_weight <= 0), Missing_PSU = sum(is.na(data$survey_psu)), Missing_Stratum = sum(is.na(data$survey_stratum)))
})
survey_stratum_summary <- imap_dfr(member_design_datasets, function(data, survey_name) {
  data %>% group_by(survey_stratum) %>% summarise(Records = n(), PSUs = n_distinct(survey_psu), .groups = "drop") %>% mutate(Survey = .env$survey_name, Singleton_Stratum = PSUs == 1, .before = 1)
})
weight_documentation <- imap_dfr(raw_survey_paths, function(path, dataset_name) {
  metadata <- read_dta(path, n_max = 0)
  tibble(Dataset = dataset_name, Variable = names(metadata), Label = map_chr(metadata, get_label)) %>% filter(str_detect(str_to_lower(coalesce(Label, "")), "sample weight|sampling weight|biomarker weight|malaria weight"))
})
survey_weight_assumptions <- tibble(Survey = c("KMIS 2020", "DHS 2022"), Weight = "hv005 / 1000000", PSU = "hv021", Stratum = "hv022", Status = c("Biomarker weighting requires documentation confirmation", "Household and member analysis"))
stopifnot(all(survey_design_summary$Invalid_Weights == 0), all(survey_design_summary$Missing_PSU == 0), all(survey_design_summary$Missing_Stratum == 0))
print(survey_design_summary, n = Inf, width = Inf)
print(weight_documentation, n = Inf)

## 2.2. Diagnostic Recoding and Eligibility ----
require_variables(kmis_pr, c("hv001", "hv002", "hvidx", "hv103", "hv105", "hml16a", "hml32", "hml35"), "KMIS PR")
diagnostic_value_dictionary <- extract_value_labels(kmis_pr, c("hv103", "hv105", "hml16", "hml16a", "hml30", "hml31", "hml32", "hml33", "hml35"), "KMIS PR")
recode_diagnostic <- function(x) {
  labels <- attr(x, "labels")
  label_names <- str_to_lower(str_squish(names(labels)))
  positive_codes <- as.numeric(labels[label_names %in% c("positive", "malaria positive")])
  negative_codes <- as.numeric(labels[label_names %in% c("negative", "malaria negative")])
  if (length(positive_codes) != 1L || length(negative_codes) != 1L) stop("Diagnostic coding requires manual verification.")
  case_when(to_numeric(x) %in% positive_codes ~ 1, to_numeric(x) %in% negative_codes ~ 0, TRUE ~ NA_real_)
}
kmis_pr <- kmis_pr %>% mutate(
  cluster_id = normalise_cluster(hv001),
  household_id = to_numeric(hv002),
  member_id = to_numeric(hvidx),
  age_years = to_numeric(hv105),
  age_months = to_numeric(hml16a),
  de_facto = binary_yes_no(hv103),
  malaria_microscopy = recode_diagnostic(hml32),
  malaria_rdt = recode_diagnostic(hml35),
  valid_either_test = !is.na(malaria_microscopy) | !is.na(malaria_rdt),
  age_eligible = case_when(age_years %in% 5:14 ~ TRUE, age_years %in% 0:4 & age_months %in% 6:59 ~ TRUE, age_years %in% 0:4 & is.na(age_months) ~ NA, is.na(age_years) ~ NA, TRUE ~ FALSE),
  candidate_eligible = de_facto == 1 & age_eligible,
  age_group = case_when(age_years %in% 0:4 & age_months %in% 6:59 ~ "6-59 months", age_years %in% 5:9 ~ "5-9 years", age_years %in% 10:14 ~ "10-14 years", TRUE ~ NA_character_),
  age_group = factor(age_group, levels = c("6-59 months", "5-9 years", "10-14 years")),
  sex = valid_category(hv104),
  residence = valid_category(hv025),
  wealth_quintile = valid_category(hv270),
  survey_region = valid_category(hv024)
)
if ("shzone" %in% names(kmis_pr)) kmis_pr$endemicity_zone <- valid_category(kmis_pr$shzone)
stopifnot(!anyDuplicated(kmis_pr[c("cluster_id", "household_id", "member_id")]))
diagnostic_eligibility_summary <- kmis_pr %>% mutate(Eligibility = case_when(candidate_eligible %in% TRUE ~ "Candidate eligible", candidate_eligible %in% FALSE ~ "Outside candidate eligibility", TRUE ~ "Unknown eligibility")) %>% group_by(Eligibility) %>% summarise(Records = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), Valid_Either_Test = sum(valid_either_test), .groups = "drop")
eligibility_discrepancy_summary <- kmis_pr %>% filter(valid_either_test, !candidate_eligible %in% TRUE) %>% mutate(Age_Category = case_when(age_years %in% 0:4 ~ "0-4 years", age_years %in% 5:9 ~ "5-9 years", age_years %in% 10:14 ~ "10-14 years", TRUE ~ "Other or unknown"), De_Facto_Status = case_when(de_facto == 1 ~ "Yes", de_facto == 0 ~ "No", TRUE ~ "Unknown")) %>% group_by(Age_Category, De_Facto_Status) %>% summarise(Records = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), .groups = "drop")
diagnostic_response_summary <- kmis_pr %>% filter(candidate_eligible %in% TRUE) %>% group_by(age_group) %>% summarise(Candidate_Eligible = n(), Valid_Microscopy = sum(!is.na(malaria_microscopy)), Valid_RDT = sum(!is.na(malaria_rdt)), Microscopy_Response_Rate = Valid_Microscopy / Candidate_Eligible, RDT_Response_Rate = Valid_RDT / Candidate_Eligible, .groups = "drop")
print(diagnostic_eligibility_summary)
print(eligibility_discrepancy_summary)
print(diagnostic_response_summary)

## 2.3. Survey Design Construction ----
kmis_full_design <- create_survey_design(kmis_pr)
kmis_candidate_design <- subset(kmis_full_design, candidate_eligible %in% TRUE)
kmis_tested_design <- subset(kmis_full_design, valid_either_test)
dhs_full_design <- create_survey_design(dhs_pr)
design_degrees_of_freedom <- tibble(
  Design = c("KMIS full", "KMIS candidate eligible", "KMIS tested", "DHS full"),
  Observations = c(nrow(kmis_full_design$variables), nrow(kmis_candidate_design$variables), nrow(kmis_tested_design$variables), nrow(dhs_full_design$variables)),
  Degrees_Of_Freedom = c(degf(kmis_full_design), degf(kmis_candidate_design), degf(kmis_tested_design), degf(dhs_full_design))
)
print(design_degrees_of_freedom)


# 3. Survey-Weighted Malaria Diagnostic Analysis ----
## 3.1. Overall and Age-Specific Estimates ----
message("Estimating survey-weighted malaria positivity...")
diagnostic_outcomes <- c(Microscopy = "malaria_microscopy", RDT = "malaria_rdt")
weighted_malaria_overall <- imap_dfr(diagnostic_outcomes, function(outcome, diagnostic) {
  estimate_indicator(kmis_candidate_design, outcome, diagnostic)
}) %>% format_estimates() %>% mutate(Population = "Candidate eligible children", Status = "Provisional weighted positivity")
weighted_malaria_age <- imap_dfr(diagnostic_outcomes, function(outcome, diagnostic) {
  estimate_by_group(kmis_candidate_design, outcome, "age_group", diagnostic)
}) %>% format_estimates() %>% mutate(Group = factor(Group, levels = c("6-59 months", "5-9 years", "10-14 years")))
print(weighted_malaria_overall, width = Inf)
print(weighted_malaria_age, width = Inf)
plot_estimates(weighted_malaria_age, "Survey-weighted malaria positivity by age", "Kenya MIS 2020: candidate eligible children", "01_weighted_malaria_by_age", horizontal = FALSE)

## 3.2. Demographic and Geographical Estimates ----
malaria_group_variables <- intersect(c("sex", "residence", "wealth_quintile", "survey_region", "endemicity_zone"), names(kmis_candidate_design$variables))
weighted_malaria_subgroups <- map_dfr(malaria_group_variables, function(group_variable) {
  imap_dfr(diagnostic_outcomes, function(outcome, diagnostic) {
    estimate_by_group(kmis_candidate_design, outcome, group_variable, diagnostic)
  })
}) %>% format_estimates()
group_labels <- c(sex = "Sex", residence = "Residence", wealth_quintile = "Wealth quintile", survey_region = "Survey region", endemicity_zone = "Malaria endemicity zone")
weighted_malaria_subgroups <- weighted_malaria_subgroups %>% mutate(Group_Label = unname(group_labels[Group_Variable]))
for (group_variable in malaria_group_variables) {
  plot_data <- weighted_malaria_subgroups %>% filter(Group_Variable == group_variable)
  plot_estimates(plot_data, paste("Malaria positivity by", str_to_lower(group_labels[[group_variable]])), "Kenya MIS 2020", paste0("02_malaria_by_", group_variable))
}
print(weighted_malaria_subgroups, n = Inf, width = Inf)

## 3.3. Eligibility Sensitivity and Diagnostic Agreement ----
eligibility_sensitivity <- imap_dfr(diagnostic_outcomes, function(outcome, diagnostic) {
  bind_rows(
    estimate_indicator(kmis_candidate_design, outcome, diagnostic) %>% mutate(Population = "Candidate eligible"),
    estimate_indicator(kmis_tested_design, outcome, diagnostic) %>% mutate(Population = "All valid tested records")
  )
}) %>% format_estimates()
eligibility_sensitivity_comparison <- eligibility_sensitivity %>% select(Indicator, Population, Estimate_Percentage, Unweighted_N) %>% pivot_wider(names_from = Population, values_from = c(Estimate_Percentage, Unweighted_N)) %>% mutate(Difference_Percentage_Points = `Estimate_Percentage_All valid tested records` - `Estimate_Percentage_Candidate eligible`)
paired_design <- subset(kmis_candidate_design, !is.na(malaria_microscopy) & !is.na(malaria_rdt))
paired_design <- update(
  paired_design,
  diagnostic_agreement = as.numeric(malaria_microscopy == malaria_rdt),
  both_positive = as.numeric(malaria_microscopy == 1 & malaria_rdt == 1),
  both_negative = as.numeric(malaria_microscopy == 0 & malaria_rdt == 0),
  microscopy_only = as.numeric(malaria_microscopy == 1 & malaria_rdt == 0),
  rdt_only = as.numeric(malaria_microscopy == 0 & malaria_rdt == 1)
)
weighted_agreement <- estimate_indicator(paired_design, "diagnostic_agreement", "Diagnostic agreement") %>% format_estimates()
weighted_diagnostic_cells <- map_dfr(c("both_positive", "both_negative", "microscopy_only", "rdt_only"), function(variable) {
  estimate_indicator(paired_design, variable, variable)
}) %>% format_estimates()
paired_means <- svymean(~malaria_microscopy + malaria_rdt + diagnostic_agreement, paired_design, na.rm = TRUE)
paired_coefficients <- coef(paired_means)
expected_agreement <- paired_coefficients[["malaria_microscopy"]] * paired_coefficients[["malaria_rdt"]] + (1 - paired_coefficients[["malaria_microscopy"]]) * (1 - paired_coefficients[["malaria_rdt"]])
weighted_kappa <- if (expected_agreement < 1) (paired_coefficients[["diagnostic_agreement"]] - expected_agreement) / (1 - expected_agreement) else NA_real_
weighted_kappa_summary <- tibble(Paired_Records = nrow(paired_design$variables), Weighted_Observed_Agreement = paired_coefficients[["diagnostic_agreement"]], Weighted_Expected_Agreement = expected_agreement, Weighted_Cohen_Kappa = weighted_kappa, Interpretation = "Weighted point estimate; no design-adjusted kappa confidence interval")
plot_estimates(eligibility_sensitivity %>% mutate(Group = Population), "Sensitivity of weighted malaria positivity", "Candidate eligibility versus all valid tested records", "03_eligibility_sensitivity", horizontal = FALSE)
print(eligibility_sensitivity_comparison, width = Inf)
print(weighted_agreement, width = Inf)
print(weighted_kappa_summary, width = Inf)


# 4. Malaria Prevention and Intervention Coverage ----
## 4.1. Household ITN Ownership and Availability ----
message("Constructing corrected household ITN indicators...")
recode_itn_classification <- function(x) {
  verify_codes(x, c(0, 1), "hml10")
  labels <- attr(x, "labels")
  yes_label <- str_to_lower(names(labels)[as.numeric(labels) == 1])
  no_label <- str_to_lower(names(labels)[as.numeric(labels) == 0])
  stopifnot(length(yes_label) == 1L, yes_label == "yes", length(no_label) == 1L, str_detect(no_label, "^no"))
  case_when(to_numeric(x) == 1 ~ 1, to_numeric(x) == 0 ~ 0, TRUE ~ NA_real_)
}
prepare_itn_households <- function(path, survey_name) {
  metadata <- read_dta(path, n_max = 0)
  available <- names(metadata)
  net_variables <- available[str_detect(available, "^hml10_[0-9]+$")]
  core_variables <- c("hv001", "hv002", "hv005", "hv021", "hv022", "hv023", "hv024", "hv025", "hv013", "hv270", "hml1", "hml1a")
  data <- selective_import(path, c(core_variables, net_variables))
  require_variables(data, core_variables, survey_name)
  if (!length(net_variables)) stop("No ITN roster variables found in ", survey_name)
  data <- prepare_design_variables(data, "hv005", "hv021", "hv022")
  data <- data %>% mutate(cluster_id = normalise_cluster(hv001), household_id = to_numeric(hv002), household_members_present = to_numeric(hv013), reported_nets = to_numeric(hml1), documented_nets = to_numeric(hml1a), residence = valid_category(hv025), wealth_quintile = valid_category(hv270), survey_region = valid_category(hv024))
  data$reported_nets[!data$reported_nets %in% 0:97] <- NA_real_
  data$documented_nets[!data$documented_nets %in% 0:length(net_variables)] <- NA_real_
  net_matrix <- do.call(cbind, map(data[net_variables], recode_itn_classification))
  data$observed_itns <- rowSums(net_matrix == 1, na.rm = TRUE)
  data$number_classified_nets <- rowSums(!is.na(net_matrix))
  data$complete_net_roster <- !is.na(data$reported_nets) & !is.na(data$documented_nets) & data$reported_nets == data$documented_nets & data$number_classified_nets == data$documented_nets
  data$number_itns <- if_else(data$complete_net_roster, data$observed_itns, NA_real_)
  no_nets <- data$reported_nets %in% 0
  data$number_itns[no_nets] <- 0
  data <- data %>% mutate(
    any_net = case_when(reported_nets == 0 ~ 0, reported_nets > 0 ~ 1, TRUE ~ NA_real_),
    any_itn = case_when(observed_itns > 0 ~ 1, number_itns == 0 ~ 0, TRUE ~ NA_real_),
    sufficient_itns = case_when(household_members_present > 0 & observed_itns >= ceiling(household_members_present / 2) ~ 1, household_members_present > 0 & !is.na(number_itns) ~ as.numeric(number_itns >= ceiling(household_members_present / 2)), TRUE ~ NA_real_),
    potential_itn_users = case_when(household_members_present > 0 & !is.na(number_itns) ~ pmin(2 * number_itns, household_members_present), TRUE ~ NA_real_),
    household_itn_access_fraction = potential_itn_users / if_else(household_members_present > 0, household_members_present, NA_real_),
    survey_name = .env$survey_name
  )
  stopifnot(!anyDuplicated(data[c("cluster_id", "household_id")]))
  list(Data = data, Dictionary = extract_value_labels(data, c("hml1", "hml1a", net_variables), survey_name))
}
kmis_itn_household_result <- prepare_itn_households(raw_survey_paths[["KMIS_HR"]], "KMIS 2020")
dhs_itn_household_result <- prepare_itn_households(raw_survey_paths[["DHS_HR"]], "DHS 2022")
itn_household_datasets <- list("KMIS 2020" = kmis_itn_household_result$Data, "DHS 2022" = dhs_itn_household_result$Data)
itn_household_dictionary <- bind_rows(kmis_itn_household_result$Dictionary, dhs_itn_household_result$Dictionary)
itn_roster_validation <- imap_dfr(itn_household_datasets, function(data, survey_name) {
  tibble(Survey = survey_name, Households = nrow(data), Valid_Net_Ownership = sum(!is.na(data$any_net)), Valid_ITN_Ownership = sum(!is.na(data$any_itn)), Valid_ITN_Count = sum(!is.na(data$number_itns)), Valid_Sufficient_ITNs = sum(!is.na(data$sufficient_itns)), Missing_ITN_Count = sum(is.na(data$number_itns)), Missing_ITN_Count_Percentage = mean(is.na(data$number_itns)) * 100, Incomplete_Rosters = sum(!data$complete_net_roster & data$reported_nets > 0, na.rm = TRUE), Contradictory_Net_Counts = sum(data$reported_nets == 0 & data$observed_itns > 0, na.rm = TRUE))
})
itn_household_designs <- map(itn_household_datasets, create_survey_design)
household_indicators <- c("Ownership of any mosquito net" = "any_net", "Ownership of at least one ITN" = "any_itn", "At least one ITN per two household members" = "sufficient_itns")
weighted_household_itn <- imap_dfr(itn_household_designs, function(design, survey_name) {
  imap_dfr(household_indicators, function(outcome, indicator) {
    estimate_indicator(design, outcome, indicator)
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
weighted_household_itn_subgroups <- imap_dfr(itn_household_designs, function(design, survey_name) {
  map_dfr(c("residence", "wealth_quintile"), function(group_variable) {
    imap_dfr(household_indicators, function(outcome, indicator) {
      estimate_by_group(design, outcome, group_variable, indicator)
    })
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
print(itn_roster_validation, width = Inf)
print(weighted_household_itn, width = Inf)

## 4.2. Population ITN Access and Utilisation ----
message("Applying verified hml12 ITN utilisation codes...")
recode_net_use <- function(x) {
  verify_codes(x, 0:3, "hml12")
  labels <- attr(x, "labels")
  label_1 <- str_to_lower(names(labels)[as.numeric(labels) == 1])
  label_2 <- str_to_lower(names(labels)[as.numeric(labels) == 2])
  label_3 <- str_to_lower(names(labels)[as.numeric(labels) == 3])
  stopifnot(length(label_1) == 1L, str_detect(label_1, "only treated"), length(label_2) == 1L, str_detect(label_2, "both treated"), length(label_3) == 1L, str_detect(label_3, "only untreated"))
  case_when(to_numeric(x) %in% c(1, 2) ~ 1, to_numeric(x) %in% c(0, 3) ~ 0, TRUE ~ NA_real_)
}
prepare_itn_members <- function(data, household_data, survey_name) {
  require_variables(data, c("hv001", "hv002", "hvidx", "hv103", "hml12", "hml18"), survey_name)
  data <- data %>% mutate(
    cluster_id = normalise_cluster(hv001),
    household_id = to_numeric(hv002),
    member_id = to_numeric(hvidx),
    de_facto = binary_yes_no(hv103),
    age_years = to_numeric(hv105),
    residence = valid_category(hv025),
    wealth_quintile = valid_category(hv270),
    sex = valid_category(hv104),
    slept_under_itn = recode_net_use(hml12),
    pregnant = case_when(to_numeric(hml18) == 1 ~ TRUE, to_numeric(hml18) == 0 ~ FALSE, TRUE ~ NA),
    survey_name = .env$survey_name
  )
  lookup <- household_data %>% select(cluster_id, household_id, any_net, any_itn, sufficient_itns, number_itns, household_members_present, household_itn_access_fraction)
  result <- data %>% left_join(lookup, by = c("cluster_id", "household_id"), relationship = "many-to-one")
  result <- result %>% mutate(
    itn_use_imputed_no_net = de_facto %in% 1 & any_net %in% 0 & is.na(slept_under_itn),
    slept_under_itn = case_when(itn_use_imputed_no_net ~ 0, TRUE ~ slept_under_itn),
    under_five = age_years %in% 0:4,
    itn_age_group = case_when(age_years %in% 0:4 ~ "0-4 years", age_years %in% 5:14 ~ "5-14 years", age_years %in% 15:95 ~ "15 years or older", TRUE ~ NA_character_)
  )
  stopifnot(nrow(result) == nrow(data))
  stopifnot(!anyDuplicated(result[c("cluster_id", "household_id", "member_id")]))
  result
}
itn_member_datasets <- list(
  "KMIS 2020" = prepare_itn_members(kmis_pr, itn_household_datasets[["KMIS 2020"]], "KMIS 2020"),
  "DHS 2022" = prepare_itn_members(dhs_pr, itn_household_datasets[["DHS 2022"]], "DHS 2022")
)
itn_member_dictionary <- imap_dfr(itn_member_datasets, ~ extract_value_labels(.x, c("hv103", "hml12", "hml18"), .y))
itn_use_code_distribution <- imap_dfr(itn_member_datasets, function(data, survey_name) {
  data %>% filter(de_facto %in% 1) %>% mutate(Original_Code = to_numeric(hml12)) %>% count(Original_Code, slept_under_itn, name = "Records") %>% mutate(Survey = .env$survey_name, .before = 1)
})
itn_member_validation <- imap_dfr(itn_member_datasets, function(data, survey_name) {
  data %>% filter(de_facto %in% 1) %>% summarise(Survey = .env$survey_name, De_Facto_Members = n(), Valid_ITN_Use = sum(!is.na(slept_under_itn)), Positive_ITN_Use = sum(slept_under_itn == 1, na.rm = TRUE), Negative_ITN_Use = sum(slept_under_itn == 0, na.rm = TRUE), Missing_ITN_Use = sum(is.na(slept_under_itn)), Structural_No_Net_Recodes = sum(itn_use_imputed_no_net), Valid_ITN_Access = sum(!is.na(household_itn_access_fraction)), Contradictory_ITN_Use = sum(slept_under_itn == 1 & any_itn == 0, na.rm = TRUE))
})
itn_access_denominator_validation <- imap_dfr(itn_member_datasets, function(data, survey_name) {
  data %>% group_by(cluster_id, household_id) %>% summarise(Observed_De_Facto = sum(de_facto %in% 1), Reported_De_Facto = first(household_members_present), .groups = "drop") %>% summarise(Survey = .env$survey_name, Households = n(), Missing_Reported_Count = sum(is.na(Reported_De_Facto)), Count_Discrepancies = sum(Observed_De_Facto != Reported_De_Facto, na.rm = TRUE))
})
if (any(itn_member_validation$Positive_ITN_Use == 0 | itn_member_validation$Negative_ITN_Use == 0)) stop("ITN utilisation recoding failed: insufficient outcome variation.")
itn_member_designs <- map(itn_member_datasets, function(data) {
  design <- create_survey_design(data)
  subset(design, de_facto %in% 1)
})
weighted_population_itn <- imap_dfr(itn_member_designs, function(design, survey_name) {
  bind_rows(
    estimate_indicator(design, "household_itn_access_fraction", "Population with potential access to an ITN"),
    estimate_indicator(design, "slept_under_itn", "Population sleeping under an ITN"),
    estimate_indicator(subset(design, under_five), "slept_under_itn", "Children under five sleeping under an ITN"),
    estimate_indicator(subset(design, pregnant %in% TRUE & age_years %in% 15:49), "slept_under_itn", "Pregnant women sleeping under an ITN"),
    estimate_indicator(subset(design, any_itn %in% 1), "slept_under_itn", "ITN use among members of ITN-owning households")
  ) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
weighted_population_itn_subgroups <- imap_dfr(itn_member_designs, function(design, survey_name) {
  map_dfr(c("itn_age_group", "residence", "wealth_quintile", "sex"), function(group_variable) {
    bind_rows(
      estimate_by_group(design, "slept_under_itn", group_variable, "ITN utilisation"),
      estimate_by_group(design, "household_itn_access_fraction", group_variable, "Potential ITN access")
    )
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
itn_access_use_gap <- imap_dfr(itn_member_designs, function(design, survey_name) {
  domain <- subset(design, !is.na(household_itn_access_fraction) & !is.na(slept_under_itn))
  if (!nrow(domain$variables)) return(tibble(Survey = survey_name, Common_Denominator = 0L, Access_Percentage = NA_real_, Use_Percentage = NA_real_, Gap_Percentage_Points = NA_real_, Lower_CI = NA_real_, Upper_CI = NA_real_))
  domain <- update(domain, access_use_difference = household_itn_access_fraction - slept_under_itn)
  estimates <- svymean(~household_itn_access_fraction + slept_under_itn + access_use_difference, domain)
  intervals <- confint(estimates)
  tibble(Survey = survey_name, Common_Denominator = nrow(domain$variables), Access_Percentage = coef(estimates)[["household_itn_access_fraction"]] * 100, Use_Percentage = coef(estimates)[["slept_under_itn"]] * 100, Gap_Percentage_Points = coef(estimates)[["access_use_difference"]] * 100, Lower_CI = intervals["access_use_difference", 1] * 100, Upper_CI = intervals["access_use_difference", 2] * 100)
})
print(itn_use_code_distribution, n = Inf)
print(itn_member_validation, width = Inf)
print(itn_access_denominator_validation)
print(weighted_population_itn, width = Inf)
print(itn_access_use_gap, width = Inf)

## 4.3. Maternal Malaria Prevention ----
message("Constructing corrected maternal SP dose indicators...")
find_first_variable <- function(data, candidates, description) {
  available <- intersect(candidates, names(data))
  if (!length(available)) stop("Missing ", description, ": ", paste(candidates, collapse = ", "))
  available[1]
}
prepare_maternal_iptp <- function(path, survey_name) {
  metadata <- read_dta(path, n_max = 0)
  available <- names(metadata)
  core_variables <- c("v001", "v002", "v003", "v005", "v008", "v021", "v022", "v023", "v024", "v025", "v012", "v106", "v190", "v208", "b3_01", "b3_1", "b19_01", "b19_1")
  maternal_variables <- available[str_detect(available, "^m49a_[0-9]+$|^ml1_[0-9]+$|^ml2_[0-9]+$")]
  data <- selective_import(path, c(core_variables, maternal_variables))
  data <- prepare_design_variables(data, "v005", "v021", "v022")
  birth_date_variable <- find_first_variable(data, c("b3_01", "b3_1"), "most recent live birth date")
  receipt_variable <- find_first_variable(data, c("m49a_1", "m49a_01"), "SP/Fansidar receipt")
  dose_variable <- find_first_variable(data, c("ml1_1", "ml1_01"), "SP/Fansidar dose count")
  receipt_label <- str_to_lower(coalesce(get_label(data[[receipt_variable]]), ""))
  dose_label <- str_to_lower(coalesce(get_label(data[[dose_variable]]), ""))
  if (!str_detect(receipt_label, "sp/fansidar|fansidar|sulfadoxine")) stop("Unexpected SP receipt variable label in ", survey_name)
  if (!str_detect(dose_label, "times") || !str_detect(dose_label, "fansidar|sulfadoxine")) stop("Unexpected SP dose variable label in ", survey_name)
  verify_codes(data[[receipt_variable]], c(0, 1), receipt_variable)
  data <- data %>% mutate(
    cluster_id = normalise_cluster(v001),
    household_id = to_numeric(v002),
    respondent_id = to_numeric(v003),
    residence = valid_category(v025),
    wealth_quintile = valid_category(v190),
    education = valid_category(v106),
    survey_region = valid_category(v024),
    months_since_birth = to_numeric(v008) - to_numeric(.data[[birth_date_variable]]),
    iptp_received = binary_yes_no(.data[[receipt_variable]]),
    reported_iptp_doses = to_numeric(.data[[dose_variable]])
  )
  data <- data %>% mutate(
    recent_live_birth = months_since_birth %in% 0:23,
    iptp_doses = case_when(reported_iptp_doses %in% 0:97 ~ reported_iptp_doses, TRUE ~ NA_real_),
    contradictory_iptp = (iptp_received %in% 0 & !is.na(iptp_doses) & iptp_doses > 0) | (iptp_received %in% 1 & iptp_doses %in% 0),
    iptp_doses = case_when(contradictory_iptp ~ NA_real_, iptp_received == 0 & is.na(iptp_doses) ~ 0, TRUE ~ iptp_doses),
    iptp1 = case_when(contradictory_iptp ~ NA_real_, iptp_received == 1 ~ 1, iptp_received == 0 ~ 0, !is.na(iptp_doses) ~ as.numeric(iptp_doses >= 1), TRUE ~ NA_real_),
    iptp2 = case_when(!is.na(iptp_doses) ~ as.numeric(iptp_doses >= 2), TRUE ~ NA_real_),
    iptp3 = case_when(!is.na(iptp_doses) ~ as.numeric(iptp_doses >= 3), TRUE ~ NA_real_),
    survey_name = .env$survey_name
  )
  dictionary <- extract_value_labels(data, c(receipt_variable, dose_variable, intersect(c("ml2_1", "ml2_01"), names(data))), survey_name)
  audit <- tibble(Survey = survey_name, Respondents = nrow(data), Birth_Date_Variable = birth_date_variable, Receipt_Variable = receipt_variable, Dose_Variable = dose_variable, Recent_Live_Births = sum(data$recent_live_birth), Valid_IPTp1 = sum(data$recent_live_birth & !is.na(data$iptp1)), Valid_IPTp2 = sum(data$recent_live_birth & !is.na(data$iptp2)), Valid_IPTp3 = sum(data$recent_live_birth & !is.na(data$iptp3)), Contradictory_Records = sum(data$recent_live_birth & data$contradictory_iptp), Status = "Candidate indicators for most recent live birth within 24 months")
  list(Data = data, Dictionary = dictionary, Audit = audit)
}
kmis_maternal_result <- prepare_maternal_iptp(raw_survey_paths[["KMIS_IR"]], "KMIS 2020")
dhs_maternal_result <- prepare_maternal_iptp(raw_survey_paths[["DHS_IR"]], "DHS 2022")
maternal_datasets <- list("KMIS 2020" = kmis_maternal_result$Data, "DHS 2022" = dhs_maternal_result$Data)
maternal_variable_dictionary <- bind_rows(kmis_maternal_result$Dictionary, dhs_maternal_result$Dictionary)
maternal_indicator_validation <- bind_rows(kmis_maternal_result$Audit, dhs_maternal_result$Audit)
maternal_dose_distribution <- imap_dfr(maternal_datasets, function(data, survey_name) {
  data %>% filter(recent_live_birth) %>% count(iptp_received, reported_iptp_doses, iptp_doses, name = "Records") %>% mutate(Survey = .env$survey_name, .before = 1)
})
maternal_designs <- map(maternal_datasets, create_survey_design)
maternal_indicators <- c("IPTp1+" = "iptp1", "IPTp2+" = "iptp2", "IPTp3+" = "iptp3")
weighted_maternal_iptp <- imap_dfr(maternal_designs, function(design, survey_name) {
  domain <- subset(design, recent_live_birth)
  imap_dfr(maternal_indicators, function(outcome, indicator) {
    estimate_indicator(domain, outcome, indicator)
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates() %>% mutate(Status = "Provisional live-birth-based SP dose indicator")
weighted_maternal_iptp_subgroups <- imap_dfr(maternal_designs, function(design, survey_name) {
  domain <- subset(design, recent_live_birth)
  map_dfr(c("residence", "wealth_quintile", "education"), function(group_variable) {
    imap_dfr(maternal_indicators, function(outcome, indicator) {
      estimate_by_group(domain, outcome, group_variable, indicator)
    })
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
maternal_common_denominator <- imap_dfr(maternal_designs, function(design, survey_name) {
  domain <- subset(design, recent_live_birth & !is.na(iptp1) & !is.na(iptp2) & !is.na(iptp3))
  imap_dfr(maternal_indicators, function(outcome, indicator) {
    estimate_indicator(domain, outcome, indicator)
  }) %>% mutate(Survey = .env$survey_name, .before = 1)
}) %>% format_estimates()
if (any(maternal_indicator_validation$Valid_IPTp3 == 0)) warning("One or more maternal indicators remain unavailable; inspect the maternal audit.")
print(maternal_indicator_validation, width = Inf)
print(weighted_maternal_iptp, width = Inf)

## 4.4. Intervention Comparison and Visualisation ----
intervention_comparison <- bind_rows(
  weighted_household_itn %>% mutate(Component = "Household ITN indicators"),
  weighted_population_itn %>% mutate(Component = "Population ITN indicators"),
  weighted_maternal_iptp %>% mutate(Component = "Maternal prevention")
) %>% mutate(Status = "Provisional; confirm survey-specific definitions and comparability")
intervention_comparison_wide <- intervention_comparison %>% select(Component, Indicator, Survey, Estimate_Percentage) %>% pivot_wider(names_from = Survey, values_from = Estimate_Percentage) %>% mutate(Difference_Percentage_Points = `DHS 2022` - `KMIS 2020`, Interpretation = "Descriptive comparison; not a formal trend test")
for (component in unique(intervention_comparison$Component)) {
  plot_data <- intervention_comparison %>% filter(Component == component) %>% mutate(Group = Indicator)
  plot_estimates(plot_data, component, "Kenya MIS 2020 and Kenya DHS 2022", paste0("04_", str_replace_all(str_to_lower(component), " ", "_")), grouping = "Survey", width = 12, height = 8)
}
itn_gap_plot_data <- itn_access_use_gap %>% select(Survey, Access_Percentage, Use_Percentage) %>% pivot_longer(-Survey, names_to = "Indicator", values_to = "Percentage") %>% mutate(Indicator = recode(Indicator, Access_Percentage = "Potential ITN access", Use_Percentage = "ITN utilisation"))
plot_itn_gap <- ggplot(itn_gap_plot_data, aes(x = Survey, y = Percentage / 100, fill = Indicator)) + geom_col(position = position_dodge(width = 0.8), width = 0.7, na.rm = TRUE) + scale_fill_manual(values = c("Potential ITN access" = primary_colour, "ITN utilisation" = secondary_colour)) + scale_y_continuous(labels = label_percent()) + labs(title = "Potential ITN access and utilisation", subtitle = "Estimates using a common valid-response denominator", x = NULL, y = "Survey-weighted proportion", fill = NULL, caption = provisional_caption) + theme_malaria()
save_survey_plot(plot_itn_gap, "05_itn_access_utilisation_gap")
maternal_plot_data <- maternal_common_denominator %>% mutate(Group = factor(Indicator, levels = c("IPTp1+", "IPTp2+", "IPTp3+")))
plot_estimates(maternal_plot_data, "Maternal SP dose coverage", "Common valid-response denominator for all three indicators", "06_maternal_iptp_dose_coverage", grouping = "Survey", horizontal = FALSE)
print(intervention_comparison_wide, n = Inf, width = Inf)


# 5. Survey-Adjusted Associations and Modelling Readiness ----
## 5.1. Rao-Scott Tests of Association ----
message("Conducting survey-adjusted tests of association...")
survey_association_test <- function(design, outcome, predictor) {
  valid <- !is.na(design$variables[[outcome]]) & !is.na(design$variables[[predictor]])
  domain <- design[valid, ]
  n <- nrow(domain$variables)
  predictor_levels <- n_distinct(domain$variables[[predictor]])
  outcome_levels <- n_distinct(domain$variables[[outcome]])
  if (n < minimum_sample_size || predictor_levels < 2 || outcome_levels < 2) return(tibble(Outcome = outcome, Predictor = predictor, Observations = n, F_Statistic = NA_real_, Numerator_DF = NA_real_, Denominator_DF = NA_real_, P_Value = NA_real_, Status = "Insufficient variation or observations"))
  test <- tryCatch(svychisq(reformulate(c(outcome, predictor)), domain, statistic = "F"), error = function(e) e)
  if (inherits(test, "error")) return(tibble(Outcome = outcome, Predictor = predictor, Observations = n, F_Statistic = NA_real_, Numerator_DF = NA_real_, Denominator_DF = NA_real_, P_Value = NA_real_, Status = conditionMessage(test)))
  tibble(Outcome = outcome, Predictor = predictor, Observations = n, F_Statistic = as.numeric(test$statistic)[1], Numerator_DF = as.numeric(test$parameter)[1], Denominator_DF = as.numeric(test$parameter)[2], P_Value = test$p.value, Status = "Estimated")
}
association_predictors <- intersect(c("age_group", "sex", "residence", "wealth_quintile", "survey_region", "endemicity_zone"), names(kmis_candidate_design$variables))
survey_association_results <- map_dfr(unname(diagnostic_outcomes), function(outcome) {
  map_dfr(association_predictors, ~ survey_association_test(kmis_candidate_design, outcome, .x))
}) %>% group_by(Outcome) %>% mutate(Adjusted_P_Value = p.adjust(P_Value, method = "BH")) %>% ungroup() %>% mutate(Significant_At_5_Percent = Adjusted_P_Value < 0.05)
print(survey_association_results, n = Inf, width = Inf)

## 5.2. Unadjusted Survey-Weighted Logistic Regression ----
reference_categories <- c(age_group = "6-59 months", sex = "female", residence = "rural", wealth_quintile = "poorest", slept_under_itn = "0", any_itn = "0")
fit_unadjusted_logistic <- function(design, outcome, predictor) {
  valid <- !is.na(design$variables[[outcome]]) & !is.na(design$variables[[predictor]])
  domain <- design[valid, ]
  n <- nrow(domain$variables)
  if (n < minimum_sample_size || n_distinct(domain$variables[[outcome]]) < 2 || n_distinct(domain$variables[[predictor]]) < 2) return(tibble(Outcome = outcome, Predictor = predictor, Term = NA_character_, Reference_Category = NA_character_, Odds_Ratio = NA_real_, Lower_CI = NA_real_, Upper_CI = NA_real_, P_Value = NA_real_, Observations = n, Status = "Insufficient variation"))
  domain$variables[[predictor]] <- droplevels(factor(domain$variables[[predictor]]))
  requested_reference <- unname(reference_categories[predictor])
  available_levels <- levels(domain$variables[[predictor]])
  if (length(requested_reference) && !is.na(requested_reference)) {
    matched_reference <- available_levels[str_to_lower(available_levels) == str_to_lower(requested_reference)]
    if (length(matched_reference)) domain$variables[[predictor]] <- relevel(domain$variables[[predictor]], ref = matched_reference[1])
  }
  model <- tryCatch(svyglm(reformulate(predictor, response = outcome), design = domain, family = quasibinomial()), error = function(e) e)
  if (inherits(model, "error")) return(tibble(Outcome = outcome, Predictor = predictor, Term = NA_character_, Reference_Category = NA_character_, Odds_Ratio = NA_real_, Lower_CI = NA_real_, Upper_CI = NA_real_, P_Value = NA_real_, Observations = n, Status = conditionMessage(model)))
  coefficients <- as.data.frame(summary(model)$coefficients)
  intervals <- tryCatch(confint(model), error = function(e) matrix(NA_real_, nrow = nrow(coefficients), ncol = 2, dimnames = list(rownames(coefficients), NULL)))
  tibble(Outcome = outcome, Predictor = predictor, Term = rownames(coefficients), Reference_Category = levels(domain$variables[[predictor]])[1], Odds_Ratio = exp(coefficients[[1]]), Lower_CI = exp(intervals[rownames(coefficients), 1]), Upper_CI = exp(intervals[rownames(coefficients), 2]), P_Value = coefficients[[4]], Observations = n, Status = if (isTRUE(model$converged)) "Estimated; review sparse cells" else "Convergence warning") %>% filter(Term != "(Intercept)")
}
unadjusted_predictors <- intersect(c("age_group", "sex", "residence", "wealth_quintile"), names(kmis_candidate_design$variables))
unadjusted_logistic_results <- map_dfr(unname(diagnostic_outcomes), function(outcome) {
  map_dfr(unadjusted_predictors, ~ fit_unadjusted_logistic(kmis_candidate_design, outcome, .x))
})
forest_plot_data <- unadjusted_logistic_results %>% filter(is.finite(Odds_Ratio), is.finite(Lower_CI), is.finite(Upper_CI), Lower_CI > 0, Odds_Ratio > 0) %>% mutate(Diagnostic = recode(Outcome, malaria_microscopy = "Microscopy", malaria_rdt = "RDT"), Comparison = paste0(Term, " vs ", Reference_Category))
if (nrow(forest_plot_data) > 0) {
  plot_unadjusted_odds_ratios <- ggplot(forest_plot_data, aes(x = Comparison, y = Odds_Ratio, colour = Diagnostic)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") + geom_point(position = position_dodge(width = 0.5), size = 2.8) + geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), position = position_dodge(width = 0.5), width = 0.15) + coord_flip() + scale_y_log10() + scale_colour_manual(values = diagnostic_colours) + facet_wrap(~ Predictor, scales = "free_y", ncol = 1) + labs(title = "Unadjusted survey-weighted malaria odds ratios", subtitle = "Separate models for each predictor and diagnostic method", x = NULL, y = "Odds ratio on logarithmic scale", colour = NULL, caption = "Exploratory associations; estimates are not adjusted for confounding.") + theme_malaria()
  save_survey_plot(plot_unadjusted_odds_ratios, "07_unadjusted_odds_ratios", 12, 12)
}
print(unadjusted_logistic_results, n = Inf, width = Inf)

## 5.3. Integrated Risk Modelling Dataset ----
message("Rebuilding the integrated malaria risk modelling dataset...")
risk_linkage_keys <- c("cluster_id", "household_id", "member_id")
require_variables(malaria_risk_analysis, risk_linkage_keys, "Prepared malaria risk dataset")
malaria_risk_analysis <- malaria_risk_analysis %>% mutate(cluster_id = normalise_cluster(cluster_id), household_id = to_numeric(household_id), member_id = to_numeric(member_id))
stopifnot(!anyDuplicated(malaria_risk_analysis[risk_linkage_keys]))
verified_member_variables <- c(risk_linkage_keys, "survey_weight", "survey_psu", "survey_stratum", "candidate_eligible", "valid_either_test", "age_years", "age_months", "age_group", "sex", "residence", "wealth_quintile", "survey_region", "endemicity_zone", "malaria_microscopy", "malaria_rdt", "de_facto", "slept_under_itn", "any_net", "any_itn", "number_itns", "sufficient_itns", "household_itn_access_fraction")
verified_member_lookup <- itn_member_datasets[["KMIS 2020"]] %>% filter(candidate_eligible %in% TRUE | valid_either_test) %>% select(any_of(verified_member_variables))
risk_additional_variables <- setdiff(names(malaria_risk_analysis), names(verified_member_lookup))
risk_additional_variables <- setdiff(risk_additional_variables, c("candidate_eligible", "age_group_candidate", "age_months_candidate", "eligible_under_five_candidate", "eligible_older_child_candidate", "slept_previous_night_candidate"))
risk_covariate_lookup <- malaria_risk_analysis %>% select(all_of(c(risk_linkage_keys, risk_additional_variables)))
survey_risk_model_data <- verified_member_lookup %>% left_join(risk_covariate_lookup, by = risk_linkage_keys, relationship = "one-to-one")
stopifnot(nrow(survey_risk_model_data) == nrow(verified_member_lookup))
stopifnot(!anyDuplicated(survey_risk_model_data[risk_linkage_keys]))
risk_linkage_summary <- tibble(
  Verified_Member_Records = nrow(verified_member_lookup),
  Prepared_Risk_Records = nrow(malaria_risk_analysis),
  Integrated_Records = nrow(survey_risk_model_data),
  Records_Without_Prepared_Covariates = nrow(anti_join(verified_member_lookup, malaria_risk_analysis, by = risk_linkage_keys)),
  Candidate_Eligible = sum(survey_risk_model_data$candidate_eligible %in% TRUE),
  Valid_Microscopy = sum(!is.na(survey_risk_model_data$malaria_microscopy)),
  Valid_RDT = sum(!is.na(survey_risk_model_data$malaria_rdt))
)
risk_model_candidate_variables <- intersect(c("age_years", "age_group", "sex", "residence", "wealth_quintile", "survey_region", "endemicity_zone", "slept_under_itn", "any_itn", "household_itn_access_fraction", "Elevation", "Rainfall_2020", "Mean_Temperature_2020", "Enhanced_Vegetation_Index_2020", "UN_Population_Density_2020"), names(survey_risk_model_data))
risk_model_candidate_population <- survey_risk_model_data %>% filter(candidate_eligible %in% TRUE)
risk_predictor_missingness <- map_dfr(risk_model_candidate_variables, function(variable) {
  x <- risk_model_candidate_population[[variable]]
  tibble(Variable = variable, Records = length(x), Missing = sum(is.na(x)), Missing_Percentage = mean(is.na(x)) * 100, Unique_Valid_Values = n_distinct(x, na.rm = TRUE))
}) %>% mutate(Modelling_Status = case_when(Unique_Valid_Values < 2 ~ "Insufficient variation", Missing_Percentage >= 30 ~ "High missingness", TRUE ~ "Candidate predictor"))
model_outcome_readiness <- map_dfr(unname(diagnostic_outcomes), function(outcome) {
  x <- risk_model_candidate_population[[outcome]]
  tibble(Outcome = outcome, Candidate_Records = length(x), Valid_Results = sum(!is.na(x)), Positive_Results = sum(x == 1, na.rm = TRUE), Negative_Results = sum(x == 0, na.rm = TRUE), Missing_Results = sum(is.na(x)), Represented_Clusters = n_distinct(risk_model_candidate_population$cluster_id[!is.na(x)]))
})
risk_full_design <- create_survey_design(survey_risk_model_data)
risk_candidate_design <- subset(risk_full_design, candidate_eligible %in% TRUE)
itn_risk_associations <- map_dfr(unname(diagnostic_outcomes), function(outcome) {
  map_dfr(c("slept_under_itn", "any_itn"), ~ survey_association_test(risk_candidate_design, outcome, .x))
}) %>% group_by(Outcome) %>% mutate(Adjusted_P_Value = p.adjust(P_Value, method = "BH")) %>% ungroup()
itn_unadjusted_logistic <- map_dfr(unname(diagnostic_outcomes), function(outcome) {
  map_dfr(c("slept_under_itn", "any_itn"), ~ fit_unadjusted_logistic(risk_candidate_design, outcome, .x))
})
print(risk_linkage_summary, width = Inf)
print(risk_predictor_missingness, n = Inf)
print(model_outcome_readiness)
print(itn_risk_associations, width = Inf)
print(itn_unadjusted_logistic, width = Inf)


# 6. Indicator Validation and Methodological Review ----
## 6.1. Estimate Reliability and Missingness ----
all_weighted_estimates <- bind_rows(
  weighted_malaria_overall %>% mutate(Component = "Malaria overall", Survey = "KMIS 2020"),
  weighted_malaria_age %>% mutate(Component = "Malaria by age", Survey = "KMIS 2020"),
  weighted_malaria_subgroups %>% mutate(Component = "Malaria subgroups", Survey = "KMIS 2020"),
  weighted_household_itn %>% mutate(Component = "Household ITN"),
  weighted_household_itn_subgroups %>% mutate(Component = "Household ITN subgroups"),
  weighted_population_itn %>% mutate(Component = "Population ITN"),
  weighted_population_itn_subgroups %>% mutate(Component = "Population ITN subgroups"),
  weighted_maternal_iptp %>% mutate(Component = "Maternal prevention"),
  weighted_maternal_iptp_subgroups %>% mutate(Component = "Maternal prevention subgroups")
)
estimate_reliability_summary <- all_weighted_estimates %>% count(Component, Reliability, name = "Estimates")
flagged_estimates <- all_weighted_estimates %>% filter(Reliability != "Review acceptable")
indicator_missingness_summary <- bind_rows(
  itn_roster_validation %>% transmute(Survey, Indicator = "Household ITN count", Records = Households, Missing = Missing_ITN_Count),
  itn_member_validation %>% transmute(Survey, Indicator = "Individual ITN use", Records = De_Facto_Members, Missing = Missing_ITN_Use),
  maternal_indicator_validation %>% transmute(Survey, Indicator = "IPTp3+", Records = Recent_Live_Births, Missing = Recent_Live_Births - Valid_IPTp3)
) %>% mutate(Missing_Percentage = if_else(Records > 0, Missing / Records * 100, NA_real_))
plot_indicator_missingness <- ggplot(indicator_missingness_summary, aes(x = Indicator, y = Missing_Percentage, fill = Survey)) + geom_col(position = position_dodge(width = 0.8), width = 0.7, na.rm = TRUE) + coord_flip() + scale_fill_manual(values = survey_colours) + scale_y_continuous(limits = c(0, 100)) + labs(title = "Missingness in malaria intervention indicators", subtitle = "Indicator-specific analytical populations", x = NULL, y = "Missing observations (%)", fill = NULL, caption = "Structural skips and incomplete responses are reviewed separately.") + theme_malaria()
save_survey_plot(plot_indicator_missingness, "08_indicator_missingness")
plot_risk_missingness <- ggplot(risk_predictor_missingness, aes(x = reorder(Variable, Missing_Percentage), y = Missing_Percentage)) + geom_col(fill = primary_colour, width = 0.7) + coord_flip() + labs(title = "Missingness among candidate malaria risk predictors", subtitle = "Integrated KMIS 2020 modelling dataset", x = NULL, y = "Missing observations (%)") + theme_malaria()
save_survey_plot(plot_risk_missingness, "09_risk_predictor_missingness", 11, 8)
print(estimate_reliability_summary, n = Inf)
print(indicator_missingness_summary, n = Inf)

## 6.2. Indicator Consistency and Benchmark Validation ----
household_consistency <- imap_dfr(itn_household_datasets, function(data, survey_name) {
  tibble(
    Survey = survey_name,
    Check = c("ITN ownership without any mosquito net", "Sufficient ITNs without ITN ownership", "Negative ITN counts", "ITN counts exceeding reported nets", "Access fraction outside zero to one"),
    Violations = c(
      sum(data$any_itn == 1 & data$any_net == 0, na.rm = TRUE),
      sum(data$sufficient_itns == 1 & data$any_itn == 0, na.rm = TRUE),
      sum(data$number_itns < 0, na.rm = TRUE),
      sum(data$number_itns > data$reported_nets, na.rm = TRUE),
      sum(data$household_itn_access_fraction < 0 | data$household_itn_access_fraction > 1, na.rm = TRUE)
    )
  )
})
maternal_consistency <- imap_dfr(maternal_datasets, function(data, survey_name) {
  data <- data %>% filter(recent_live_birth)
  tibble(Survey = survey_name, Check = c("IPTp2 exceeds IPTp1", "IPTp3 exceeds IPTp2"), Violations = c(sum(data$iptp2 > data$iptp1, na.rm = TRUE), sum(data$iptp3 > data$iptp2, na.rm = TRUE)))
})
indicator_consistency_checks <- bind_rows(household_consistency, maternal_consistency) %>% mutate(Status = if_else(Violations == 0, "Pass", "Review required"))
overall_indicator_checks <- intervention_comparison %>% mutate(Validation_Status = case_when(Unweighted_N == 0 ~ "No valid observations", !is.finite(Estimate) ~ "Estimate unavailable", Estimate < 0 | Estimate > 1 ~ "Invalid proportion", Estimate %in% c(0, 1) ~ "Boundary estimate; investigate", TRUE ~ "Numerical check passed")) %>% select(Survey, Component, Indicator, Unweighted_N, Estimate_Percentage, Validation_Status)
published_indicator_benchmarks <- tribble(
  ~Survey, ~Indicator, ~Published_Percentage, ~Source,
  "KMIS 2020", "Malaria microscopy positivity", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "Malaria RDT positivity", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "Ownership of at least one ITN", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "Population with potential access to an ITN", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "Population sleeping under an ITN", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "Children under five sleeping under an ITN", NA_real_, "Kenya MIS 2020 Final Report",
  "KMIS 2020", "IPTp3+", NA_real_, "Kenya MIS 2020 Final Report",
  "DHS 2022", "Ownership of at least one ITN", NA_real_, "Kenya DHS 2022 Final Report",
  "DHS 2022", "Population with potential access to an ITN", NA_real_, "Kenya DHS 2022 Final Report",
  "DHS 2022", "Population sleeping under an ITN", NA_real_, "Kenya DHS 2022 Final Report",
  "DHS 2022", "Children under five sleeping under an ITN", NA_real_, "Kenya DHS 2022 Final Report",
  "DHS 2022", "IPTp3+", NA_real_, "Kenya DHS 2022 Final Report"
)
estimated_benchmarks <- bind_rows(
  weighted_malaria_overall %>% transmute(Survey = "KMIS 2020", Indicator = recode(Indicator, Microscopy = "Malaria microscopy positivity", RDT = "Malaria RDT positivity"), Estimated_Percentage = Estimate_Percentage),
  intervention_comparison %>% select(Survey, Indicator, Estimated_Percentage = Estimate_Percentage)
)
benchmark_comparison <- published_indicator_benchmarks %>% left_join(estimated_benchmarks, by = c("Survey", "Indicator"), relationship = "one-to-one") %>% mutate(Difference_Percentage_Points = Estimated_Percentage - Published_Percentage, Benchmark_Status = case_when(is.na(Published_Percentage) ~ "Published benchmark and denominator pending verification", is.na(Estimated_Percentage) ~ "Estimate unavailable", abs(Difference_Percentage_Points) <= 1 ~ "Close numerical agreement; verify denominator", TRUE ~ "Investigate discrepancy"))
print(indicator_consistency_checks, n = Inf)
print(overall_indicator_checks, n = Inf, width = Inf)
print(benchmark_comparison, n = Inf, width = Inf)

## 6.3. Methodological Limitations and Readiness ----
survey_methodological_notes <- tribble(
  ~Component, ~Method, ~Limitation,
  "Sampling weights", "Normalised household or individual weights", "Biomarker-specific weighting remains subject to documentation review",
  "Sampling design", "PSU clustering and stratification", "Confirm hv022 and v022 against survey sampling documentation",
  "Variance estimation", "Taylor series linearisation", "Lonely PSUs handled using adjustment",
  "Binary confidence intervals", "Design-adjusted logit intervals", "Boundary estimates may have unavailable intervals",
  "Fractional confidence intervals", "Design-adjusted t-based Wald intervals", "Intervals bounded to the zero-to-one scale",
  "Design effects", "With-replacement design effects", "May differ from published DHS definitions",
  "Diagnostic eligibility", "Candidate de facto children aged 6 months to 14 years", "Exact testing eligibility remains provisional",
  "Malaria positivity", "Separate microscopy and RDT outcomes", "Not verified official population prevalence",
  "Diagnostic agreement", "Weighted observed agreement and Cohen kappa", "No design-adjusted kappa interval",
  "Household ITN classification", "hml10 codes zero and one", "Code zero includes no and unknown as defined by the recode",
  "Household ITN ownership", "At least one observed ITN", "Incomplete rosters may leave ownership unresolved",
  "Household ITN counts", "Complete classified net rosters", "Incomplete counts are not automatically set to zero",
  "ITN utilisation", "hml12 codes one and two indicate ITN use", "Missing responses retained except identified no-net structural skips",
  "ITN access", "Potential users assuming two persons per ITN", "Household roster completeness and population denominators require review",
  "Pregnancy ITN utilisation", "Pregnancy status from hml18", "Confirm pregnancy coding and analytical population",
  "Access-utilisation gap", "Paired estimates on common valid-response population", "Descriptive difference rather than a causal estimate",
  "Maternal prevention", "m49a receipt and ml1 SP dose count", "Most recent live birth within 24 months; verify official denominator",
  "Maternal dose indicators", "One, two or three or more reported SP doses", "Unknown dose counts retained as missing",
  "Survey comparisons", "Separate survey-weighted estimates", "No pooled survey design or formal trend inference",
  "Association testing", "Rao-Scott F tests and BH adjustment", "Exploratory associations",
  "Logistic regression", "Separate unadjusted survey-weighted models", "Odds ratios are not causal effects",
  "Environmental covariates", "Prepared cluster-level covariates", "Reference periods and displaced GPS locations require consideration",
  "Surveillance provenance", "Separate county-month surveillance analysis", "Source credibility concerns identified in Script 04 remain unresolved",
  "Disclosure", "Aggregate analytical outputs", "Review small cells and survey data-sharing restrictions before sharing"
)
survey_readiness_summary <- tibble(
  Component = c("Survey design", "Diagnostic eligibility", "Weighted malaria positivity", "Diagnostic agreement", "Household ITN indicators", "Population ITN indicators", "Maternal prevention", "Indicator consistency", "Published benchmarking", "Survey-adjusted associations", "Integrated risk dataset", "Spatial epidemiology"),
  Status = c(
    "Constructed; documentation review pending",
    "Provisional sensitivity analysis completed",
    "Estimated provisionally",
    "Estimated",
    "Recalculated using corrected codes",
    "Recalculated using corrected codes",
    if (all(maternal_indicator_validation$Valid_IPTp3 > 0)) "Candidate estimates available" else "Further recoding review required",
    if (all(indicator_consistency_checks$Violations == 0)) "Numerical checks passed" else "Review required",
    "Pending verification",
    "Exploratory analysis completed",
    "Rebuilt",
    "Pending Script 06"
  )
)
print(survey_readiness_summary, n = Inf, width = Inf)


# 7. Export Results and Execution Summary ----
## 7.1. Export Analytical Tables and Figures ----
message("Exporting revised complex survey results...")
survey_tables <- list(
  survey_inventory = survey_inventory,
  survey_design_summary = survey_design_summary,
  survey_stratum_summary = survey_stratum_summary,
  weight_documentation = weight_documentation,
  survey_weight_assumptions = survey_weight_assumptions,
  diagnostic_value_dictionary = diagnostic_value_dictionary,
  diagnostic_eligibility_summary = diagnostic_eligibility_summary,
  eligibility_discrepancy_summary = eligibility_discrepancy_summary,
  diagnostic_response_summary = diagnostic_response_summary,
  design_degrees_of_freedom = design_degrees_of_freedom,
  weighted_malaria_overall = weighted_malaria_overall,
  weighted_malaria_age = weighted_malaria_age,
  weighted_malaria_subgroups = weighted_malaria_subgroups,
  eligibility_sensitivity = eligibility_sensitivity,
  eligibility_sensitivity_comparison = eligibility_sensitivity_comparison,
  weighted_agreement = weighted_agreement,
  weighted_diagnostic_cells = weighted_diagnostic_cells,
  weighted_kappa_summary = weighted_kappa_summary,
  itn_household_dictionary = itn_household_dictionary,
  itn_roster_validation = itn_roster_validation,
  weighted_household_itn = weighted_household_itn,
  weighted_household_itn_subgroups = weighted_household_itn_subgroups,
  itn_member_dictionary = itn_member_dictionary,
  itn_use_code_distribution = itn_use_code_distribution,
  itn_member_validation = itn_member_validation,
  itn_access_denominator_validation = itn_access_denominator_validation,
  weighted_population_itn = weighted_population_itn,
  weighted_population_itn_subgroups = weighted_population_itn_subgroups,
  itn_access_use_gap = itn_access_use_gap,
  maternal_variable_dictionary = maternal_variable_dictionary,
  maternal_indicator_validation = maternal_indicator_validation,
  maternal_dose_distribution = maternal_dose_distribution,
  weighted_maternal_iptp = weighted_maternal_iptp,
  weighted_maternal_iptp_subgroups = weighted_maternal_iptp_subgroups,
  maternal_common_denominator = maternal_common_denominator,
  intervention_comparison = intervention_comparison,
  intervention_comparison_wide = intervention_comparison_wide,
  survey_association_results = survey_association_results,
  unadjusted_logistic_results = unadjusted_logistic_results,
  itn_risk_associations = itn_risk_associations,
  itn_unadjusted_logistic = itn_unadjusted_logistic,
  risk_linkage_summary = risk_linkage_summary,
  risk_predictor_missingness = risk_predictor_missingness,
  model_outcome_readiness = model_outcome_readiness,
  all_weighted_estimates = all_weighted_estimates,
  estimate_reliability_summary = estimate_reliability_summary,
  flagged_estimates = flagged_estimates,
  indicator_missingness_summary = indicator_missingness_summary,
  indicator_consistency_checks = indicator_consistency_checks,
  overall_indicator_checks = overall_indicator_checks,
  published_indicator_benchmarks = published_indicator_benchmarks,
  benchmark_comparison = benchmark_comparison,
  survey_methodological_notes = survey_methodological_notes,
  survey_readiness_summary = survey_readiness_summary
)
iwalk(survey_tables, function(data, table_name) {
  if (ncol(data) == 0L) data <- tibble(Status = "No available estimates")
  write_csv(data, file.path(survey_table_dir, paste0(table_name, ".csv")))
})
survey_table_inventory <- tibble(
  Table = names(survey_tables),
  Observations = map_int(survey_tables, nrow),
  Variables = map_int(survey_tables, ncol)
)
survey_figure_files <- unique(saved_figures[file.exists(saved_figures)])
survey_figure_inventory <- tibble(
  Figure = basename(survey_figure_files),
  Size_MB = round(file.info(survey_figure_files)$size / 1024^2, 2)
)
write_csv(survey_table_inventory, file.path(survey_table_dir, "survey_table_inventory.csv"))
write_csv(survey_figure_inventory, file.path(survey_table_dir, "survey_figure_inventory.csv"))

## 7.2. Export Survey Modelling Datasets ----
survey_model_outputs <- list(
  survey_risk_model_data = survey_risk_model_data,
  kmis_itn_households = itn_household_datasets[["KMIS 2020"]],
  dhs_itn_households = itn_household_datasets[["DHS 2022"]],
  kmis_itn_members = itn_member_datasets[["KMIS 2020"]],
  dhs_itn_members = itn_member_datasets[["DHS 2022"]],
  kmis_maternal_iptp = maternal_datasets[["KMIS 2020"]],
  dhs_maternal_iptp = maternal_datasets[["DHS 2022"]]
)
iwalk(survey_model_outputs, function(data, dataset_name) {
  saveRDS(data, file.path(survey_model_dir, paste0(dataset_name, ".rds")), compress = TRUE)
})
survey_model_inventory <- tibble(
  Dataset = names(survey_model_outputs),
  Observations = map_int(survey_model_outputs, nrow),
  Variables = map_int(survey_model_outputs, ncol),
  Size_MB = map_dbl(survey_model_outputs, ~ round(as.numeric(object.size(.x)) / 1024^2, 2))
)
write_csv(survey_model_inventory, file.path(survey_table_dir, "survey_model_inventory.csv"))
survey_model_files <- file.path(survey_model_dir, paste0(names(survey_model_outputs), ".rds"))
stopifnot(all(file.exists(survey_model_files)))
print(survey_model_inventory, n = Inf, width = Inf)

## 7.3. Execution Summary ----
capture.output(sessionInfo(), file = file.path(survey_table_dir, "session_info.txt"))
survey_runtime <- as.numeric(difftime(Sys.time(), survey_start, units = "secs"))
survey_execution_summary <- tibble(
  Script_Version = "2.2",
  KMIS_Household_Members = nrow(kmis_pr),
  DHS_Household_Members = nrow(dhs_pr),
  Candidate_Eligible_Children = nrow(kmis_candidate_design$variables),
  Valid_Tested_Records = nrow(kmis_tested_design$variables),
  Analytical_Tables = length(survey_tables),
  Figures = length(survey_figure_files),
  Modelling_Datasets = length(survey_model_outputs),
  Indicator_Consistency_Violations = sum(indicator_consistency_checks$Violations),
  Runtime_Seconds = round(survey_runtime, 2)
)
write_csv(survey_execution_summary, file.path(survey_table_dir, "survey_execution_summary.csv"))
survey_table_files <- file.path(
  survey_table_dir,
  c(
    paste0(names(survey_tables), ".csv"),
    "survey_table_inventory.csv",
    "survey_figure_inventory.csv",
    "survey_model_inventory.csv",
    "survey_execution_summary.csv",
    "session_info.txt"
  )
)
stopifnot(all(file.exists(survey_table_files)))
stopifnot(all(file.exists(survey_figure_files)))
stopifnot(all(file.exists(survey_model_files)))
print(survey_execution_summary, width = Inf)
invisible(gc())
cat("\n============================================================\n")
cat("COMPLEX SURVEY ANALYSIS COMPLETED - VERSION 2.2\n")
cat("============================================================\n")
cat("KMIS household members:", nrow(kmis_pr), "\n")
cat("DHS household members:", nrow(dhs_pr), "\n")
cat("Candidate eligible children:", nrow(kmis_candidate_design$variables), "\n")
cat("Analytical tables:", length(survey_tables), "\n")
cat("Total CSV files:", length(survey_table_files) - 1L, "\n")
cat("Figures:", length(survey_figure_files), "\n")
cat("Modelling datasets:", length(survey_model_outputs), "\n")
cat("Indicator consistency violations:", sum(indicator_consistency_checks$Violations), "\n")
cat("Execution time:", round(survey_runtime, 2), "seconds\n")
cat("Tables directory:", survey_table_dir, "\n")
cat("Figures directory:", survey_figure_dir, "\n")
cat("Modelling directory:", survey_model_dir, "\n")
cat("Review indicator validation tables before proceeding.\n")
cat("Survey indicators remain provisional pending documentation checks.\n")
cat("Next stage: Script 06 - Spatial Epidemiology.\n")
cat("============================================================\n")
