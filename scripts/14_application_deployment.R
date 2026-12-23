# ==============================================================================
# KENYA MALARIA INTELLIGENCE AND TRANSMISSION MODELLING PLATFORM
# Script 14: Final Application Preparation, Documentation and Deployment
# Author: Craig Thompson Omondi Otieno
# Version: 1.0 | Application: 3.4 | December 2026
# No statistical refitting. No automatic publication. No deletion of research data.
# Run from the RStudio project root after Script 13 v1.3 has completed.
# ==============================================================================
# 1. Environment and Release Configuration ----
## 1.1. Packages and Paths ----
required_packages <- c("here", "shiny", "htmltools", "htmlwidgets", "tidyverse", "sf", "leaflet", "plotly", "DT", "deSolve", "scales", "lubridate")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
root <- normalizePath(here::here(), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(file.path(root, "scripts")), dir.exists(file.path(root, "outputs", "tables", "evaluation")))
start_time <- Sys.time()
release_version <- "1.0"
app_version <- "3.4"
author_name <- "Craig Thompson Omondi Otieno"
project_title <- "Kenya Malaria Intelligence and Transmission Modelling Platform"
app_name <- "kenya-malaria-intelligence"
canonical_app <- file.path(root, "app")
private_dir <- file.path(root, "_private_archive")
release_dir <- file.path(root, "release")
docs_dir <- file.path(root, "docs")
audit_dir <- file.path(root, "outputs", "tables", "deployment")
for (p in c(private_dir, release_dir, docs_dir, audit_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
archive_dir <- tempfile(paste0("release_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = private_dir)
stopifnot(dir.create(archive_dir))
cat("\nScript 14 v1.0 | Final consolidation and publication preparation\nProject: ", root, "\n", sep = "")
## 1.2. Safe File Operations ----
read_csv14 <- function(path) {if (!file.exists(path)) stop("Missing required file: ", path); read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")}
md5 <- function(paths) unname(tolower(tools::md5sum(paths)))
check <- function(label, passed) data.frame(Check = label, Passed = isTRUE(passed), stringsAsFactors = FALSE)
require_true <- function(value, message) if (!isTRUE(value)) stop(message, call. = FALSE)
write_utf8 <- function(lines, path) {dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); writeLines(enc2utf8(lines), path, useBytes = TRUE)}
write_csv14 <- function(x, path) {dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); utils::write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")}
copy_files <- function(from, to, files) {for (rel in files) {dest <- file.path(to, rel); dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE); require_true(file.copy(file.path(from, rel), dest, overwrite = FALSE), paste("Copy failed:", rel)); require_true(identical(md5(file.path(from, rel)), md5(dest)), paste("Copy checksum mismatch:", rel))}}
assert_files <- function(folder, files) {require_true(length(files) > 0L && !anyNA(files) && !anyDuplicated(files) && all(grepl("^[A-Za-z0-9_./-]+$", files)) && !any(grepl("(^|/)\\.\\.(/|$)|^/", files)), "Unsafe or duplicate relative filenames."); paths <- file.path(folder, files); require_true(all(file.exists(paths)) && !any(dir.exists(paths)), "One or more allowed files are missing or are directories."); norm_folder <- paste0(normalizePath(folder, winslash = "/", mustWork = TRUE), "/"); require_true(all(startsWith(normalizePath(paths, winslash = "/", mustWork = TRUE), norm_folder)), "A file resolves outside the allowed directory."); links <- Sys.readlink(paths); require_true(!any(!is.na(links) & nzchar(links)), "Symbolic links are not allowed in release assets."); invisible(TRUE)}
archive_move <- function(path, name = basename(path)) {destination <- file.path(archive_dir, name); require_true(!file.exists(destination), paste("Archive destination already exists:", destination)); require_true(file.rename(path, destination), paste("Could not archive:", path, "Close running applications and retry.")); destination}
write_preserving <- function(lines, path) {if (file.exists(path)) {old <- readLines(path, warn = FALSE, encoding = "UTF-8"); if (identical(old, lines)) return(invisible(path)); backup <- file.path(archive_dir, "previous_documentation", substring(path, nchar(root) + 2L)); dir.create(dirname(backup), recursive = TRUE, showWarnings = FALSE); require_true(file.copy(path, backup, overwrite = FALSE), paste("Could not back up", path))}; write_utf8(lines, path)}


# 2. Verify Upstream Results and Select the Application ----
## 2.1. Prior Analytical Validation ----
evaluation_dir <- file.path(root, "outputs", "tables", "evaluation")
performance_dir <- file.path(root, "outputs", "tables", "intervention_performance")
evaluation_checks <- read_csv14(file.path(evaluation_dir, "evaluation_validation_checks.csv"))
performance_checks <- read_csv14(file.path(performance_dir, "performance_validation_checks.csv"))
performance_summary <- read_csv14(file.path(performance_dir, "performance_execution_summary.csv"))
previous_validation <- read_csv14(file.path(evaluation_dir, "validation_summary.csv"))
require_true(nrow(evaluation_checks) == 21L && all(evaluation_checks$Passed), "Script 11 validation has not passed.")
require_true(nrow(performance_checks) == 30L && all(performance_checks$Passed), "Run Script 13 v1.3; 30 successful checks are required.")
require_true(nrow(performance_summary) == 1L && as.character(performance_summary$Script_Version) == "1.3" && isTRUE(performance_summary$UI_Preflight) && grepl("Integrated nine-tab Version 3.4", performance_summary$Application_Mode, fixed = TRUE), "Expected integrated Script 13 v1.3 output is missing.")
require_true(sum(previous_validation$Passed_Checks) == 119L && sum(previous_validation$Failed_Checks) == 0L, "Previous modelling checks are incomplete.")
annual_csv <- read_csv14(file.path(performance_dir, "county_year_gaps.csv"))
monthly_csv <- read_csv14(file.path(performance_dir, "county_month_predictions.csv"))
monthly_csv <- monthly_csv[monthly_csv$Evaluation == "Fixed holdout", , drop = FALSE]
count_audit <- aggregate(as.integer(monthly_csv$Gap > 0), list(county = monthly_csv$county, year = monthly_csv$year), sum)
names(count_audit)[3] <- "Recomputed"
count_audit <- merge(annual_csv[c("county", "year", "Months_Below_Expected")], count_audit, by = c("county", "year"), all = TRUE)
require_true(nrow(monthly_csv) == 1128L && nrow(count_audit) == 94L && !anyNA(count_audit) && all(count_audit$Months_Below_Expected == count_audit$Recomputed), "Independent month-count check failed.")
## 2.2. Exact Allowlist and Manifest Validation ----
# This list is pinned to the verified Script 11 export, not inferred from arbitrary files.
base_assets <- c(
  "data/county_panel.rds",
  "data/county_geometry.rds",
  "data/annual_overview.rds",
  "data/monthly_overview.rds",
  "data/county_overview.rds",
  "data/survey_indicators.rds",
  "data/survey_associations.rds",
  "data/survey_performance.rds",
  "data/model_performance.rds",
  "data/selected_performance.rds",
  "data/model_decisions.rds",
  "data/monthly_predictions.rds",
  "data/interval_evaluation.rds",
  "data/spatial_global.rds",
  "data/spatial_annual.rds",
  "data/spatial_interpretation.rds",
  "data/transmission_baseline.rds",
  "data/transmission_trajectory.rds",
  "data/transmission_scenarios.rds",
  "data/transmission_scenario_comparison.rds",
  "data/transmission_sensitivity.rds",
  "data/transmission_uncertainty.rds",
  "data/intervention_trajectory.rds",
  "data/intervention_comparison.rds",
  "data/intervention_coverage_thresholds.rds",
  "data/intervention_threshold_uncertainty.rds",
  "data/intervention_uncertainty_summary.rds",
  "data/intervention_seasonal_comparison.rds",
  "data/intervention_implementation_comparison.rds",
  "data/data_quality_register.rds",
  "data/application_disclaimers.rds",
  "data/validation_summary.rds",
  "models/transmission_model_bundle.rds",
  "models/intervention_model_bundle.rds",
  "models/transmission_model_functions.R",
  "models/intervention_model_functions.R"
)
risk_assets <- c("risk_gap_bundle.rds", "risk_gap_module.R")
core_files <- c("app.R", "asset_manifest.csv", base_assets, "risk_gap_manifest.csv", risk_assets)
require_true(length(core_files) == 41L, "Unexpected core asset count.")
verify_manifest <- function(folder, manifest_name, expected) {m <- read_csv14(file.path(folder, manifest_name)); require_true(all(c("File", "MD5") %in% names(m)) && nrow(m) == length(expected) && !anyDuplicated(m$File) && setequal(m$File, expected), paste("Unexpected manifest contents:", manifest_name)); assert_files(folder, m$File); require_true(identical(md5(file.path(folder, m$File)), tolower(m$MD5)), paste("Asset checksum mismatch:", manifest_name)); if ("Size_Bytes" %in% names(m)) require_true(all(file.info(file.path(folder, m$File))$size == m$Size_Bytes), paste("Asset size mismatch:", manifest_name)); m}
upstream_manifest <- read_csv14(file.path(evaluation_dir, "asset_manifest.csv"))
require_true(nrow(upstream_manifest) == 36L && setequal(upstream_manifest$File, base_assets), "Script 11 manifest differs from the known asset inventory.")
validate_candidate <- function(path) {assert_files(path, core_files); m <- verify_manifest(path, "asset_manifest.csv", base_assets); require_true(identical(tolower(m$MD5[match(upstream_manifest$File, m$File)]), tolower(upstream_manifest$MD5)), "Candidate differs from the Script 11 source manifest."); verify_manifest(path, "risk_gap_manifest.csv", risk_assets); s <- readLines(file.path(path, "app.R"), warn = FALSE, encoding = "UTF-8"); require_true(any(grepl('app_version <- "3.4"', s, fixed = TRUE)) && any(grepl('tabPanel("Risk gaps",', s, fixed = TRUE)) && any(grepl('tabPanel("Methodology",', s, fixed = TRUE)), "Not an integrated v3.4 application."); b <- readRDS(file.path(path, "risk_gap_bundle.rds")); require_true(identical(as.character(b$Version), "1.3") && nrow(b$Validation) == 30L && all(b$Validation$Passed) && nrow(b$Annual) == 94L && nrow(b$Monthly) == 1128L && nrow(b$ITN_Scenarios) == 4257L, "Risk-gap bundle does not match validated results."); a <- merge(b$Annual[c("county", "year", "Months_Below_Expected")], count_audit[c("county", "year", "Recomputed")], by = c("county", "year"), all = TRUE); require_true(nrow(a) == 94L && !anyNA(a) && all(a$Months_Below_Expected == a$Recomputed), "Risk-gap bundle contains outdated month counts."); invisible(TRUE)}
## 2.3. Locate Latest Validated Candidate ----
# If rerun after successful consolidation, the canonical app itself can be used.
choices <- list.dirs(root, recursive = FALSE, full.names = TRUE)
choices <- choices[grepl("^app_risk_gaps_v3_4($|_)", basename(choices))]
if (dir.exists(canonical_app)) choices <- c(choices, canonical_app)
requested <- getOption("kenya.release.source", NULL)
if (!is.null(requested)) {requested <- normalizePath(requested, winslash = "/", mustWork = TRUE); require_true(requested %in% normalizePath(choices, winslash = "/", mustWork = TRUE), "Requested candidate must be a project v3.4 directory or app/."); choices <- requested}
require_true(length(choices) > 0L, "No v3.4 candidate application found. Run Script 13 v1.3 first.")
choices <- choices[order(file.info(file.path(choices, "app.R"))$mtime, decreasing = TRUE, na.last = TRUE)]
candidate_status <- data.frame(Directory = basename(choices), Passed = FALSE, Detail = "", stringsAsFactors = FALSE)
for (i in seq_along(choices)) {result <- tryCatch({validate_candidate(choices[i]); TRUE}, error = function(e) conditionMessage(e)); candidate_status$Passed[i] <- isTRUE(result); candidate_status$Detail[i] <- if (isTRUE(result)) "Manifest and bundle verified" else as.character(result)}
write_csv14(candidate_status, file.path(audit_dir, "candidate_review.csv"))
require_true(any(candidate_status$Passed), "No valid integrated v3.4 candidate. See outputs/tables/deployment/candidate_review.csv.")
source_app <- choices[which(candidate_status$Passed)[1]]
cat("Selected validated application: ", source_app, "\n", sep = "")
stage <- tempfile("app_release_stage_", tmpdir = private_dir)
stopifnot(dir.create(stage))
copy_files(source_app, stage, core_files)


# 3. Data Source Citations and Release Documentation ----
## 3.1. Complete Source Register ----
# Exact access dates and archive release identifiers were not supplied; do not invent them.
source_register <- data.frame(
  Source = c("Kenya monthly malaria surveillance", "Kenya Malaria Indicator Survey 2020", "Kenya Demographic and Health Survey 2022", "KMIS 2020 geographic data (GE)", "KDHS 2022 geographic data (GE)", "KMIS 2020 geospatial covariates (GC)", "KDHS 2022 geospatial covariates (GC)", "Kenya administrative boundaries (COD-AB)"),
  Citation = c("Wanyonyi, M. (2026). Monthly malaria surveillance data for 47 counties in Kenya, 2015–2025 [Data set]. Zenodo. DOI: 10.5281/zenodo.20051237.", "Division of National Malaria Programme (DNMP) and ICF. (2021). Kenya Malaria Indicator Survey 2020. Nairobi, Kenya, and Rockville, Maryland, USA: DNMP and ICF.", "Kenya National Bureau of Statistics (KNBS) and ICF. (2023). Kenya Demographic and Health Survey 2022: Volume 1. Nairobi, Kenya, and Rockville, Maryland, USA: KNBS and ICF.", "The DHS Program. Kenya 2020 MIS geographic data [Data set].", "The DHS Program. Kenya 2022 DHS geographic data [Data set].", "The DHS Program. Kenya 2020 MIS geospatial covariates [Data set].", "The DHS Program. Kenya 2022 DHS geospatial covariates [Data set].", "Independent Electoral and Boundaries Commission (IEBC); OCHA. Kenya – Subnational Administrative Boundaries (COD-AB) [Data set]. Humanitarian Data Exchange."),
  Access_URL = c("https://doi.org/10.5281/zenodo.20051237", rep("https://dhsprogram.com/data/available-datasets.cfm", 4), rep("https://spatialdata.dhsprogram.com/", 2), "https://data.humdata.org/dataset/cod-ab-ken"),
  Documentation_URL = c("https://zenodo.org/records/20051237", "https://dhsprogram.com/pubs/pdf/MIS36/MIS36.pdf", "https://dhsprogram.com/pubs/pdf/FR380/FR380.pdf", rep("https://dhsprogram.com/data/terms-of-use.cfm", 2), rep("https://spatialdata.dhsprogram.com/", 2), "https://data.humdata.org/dataset/cod-ab-ken"),
  Application_Use = c("County-month analysis and model inputs; transformed and aggregated", "Provisional weighted aggregate indicators and adjusted associations", "Provisional weighted aggregate ITN indicators", "Research linkage only; no cluster coordinates exported", "Research linkage only; no cluster coordinates exported", "Research environmental linkage; no cluster-level covariate file exported", "Research environmental linkage; no cluster-level covariate file exported", "Cleaned and transformed county geometry; boundary-only features removed"),
  Terms = c("Confirm record licence and redistribution rights; retain attribution and describe changes", rep("DHS access terms apply; no redistribution of microdata or cluster-level source files", 6), "Confirm exact HDX licence and attribution for the downloaded release"),
  stringsAsFactors = FALSE)
write_csv14(source_register, file.path(stage, "data_sources.csv"))
## 3.2. Methodology and Interpretation ----
methods <- c("# Methodology", "", paste0("Independent research by ", author_name, "."), "", "## Data and preparation", "The surveillance file contains 6,110 county-month records across 47 counties, March 2015–December 2025. The repository describes 6,204 records starting January 2015; the discrepancy remains documented. No case counts or population denominators were available. Annual summaries are equal-weight means of monthly county rates. 2015 is incomplete. Elevation was excluded from the primary predictive models because of provenance concerns.", "", "## Survey analysis", "KMIS 2020 and KDHS 2022 were obtained directly from The DHS Program, with their geographic and geospatial covariate files. Complex survey weights, strata and clusters were used for eligible aggregate indicators. Estimates remain provisional pending reconciliation with published benchmarks. Maternal IPTp indicators were excluded from the public dashboard pending recode verification. GPS displacement limits spatial precision. No individual records or cluster coordinates are included in the application.", "", "## Statistical and spatial modelling", "Spatial autocorrelation and local spatial analyses are exploratory. Statistical and spatiotemporal models were compared on the 2024–2025 holdout; ST_MRF was selected using rolling-origin validation. Predictions use observed covariates, not forecast covariates. The geographical spatial-surface extrapolation was unstable and is not used for prediction. Aggregated county prediction bounds are not national prediction intervals.", "", "## Transmission and intervention simulation", "The Ross–Macdonald SIS–SEI system and extended intervention model are exploratory, uncalibrated mechanistic simulations. ITNs affect biting and mosquito mortality; IRS affects mosquito mortality; improved treatment increases recovery; larval source management reduces mosquito recruitment. The reference scenario means no additional modelled intervention, not actual absence of control. Hypothetical effectiveness is not empirical effectiveness. Parameter-sample fractions below R0 = 1 are not probabilities of elimination.", "", "## Environmental incidence gaps and ITN scenarios", "Environmental benchmark predictions exclude ITN coverage and elevation. Rolling-origin calibration uses 2021–2023; the fixed holdout is 2024–2025. The primary benchmark has weak holdout performance and positive bias; alternative models with temporal and county terms perform better. No county met all strict screening criteria. Gap classifications are exploratory rather than evidence of successful prevention.", "The retrospective coverage scenarios use a climate-adjusted county and month-year fixed-effects model with log(incidence + 1), county-clustered uncertainty and supported county historical coverage ranges. The same coverage shift is applied to each month. The contemporaneous association is negative; lagged associations are inconclusive. The contrasts are fitted comparisons, not causal effects, infections averted or forecasts. County-level observed coverage is supplied surveillance information, not a direct measure of all intervention exposure.", "", "## Validation", "Scripts 06–10: 119 numerical and structural checks; Script 11: 21 checks; Script 13 v1.3: 30 checks. Passing these checks is not empirical model calibration, causal validation, ethical approval or proof of browser functionality.", "", "## Methodological references", "Ross, R. (1911). The Prevention of Malaria (2nd ed.). John Murray.", "Macdonald, G. (1957). The Epidemiology and Control of Malaria. Oxford University Press.", "For survey and data-specific methods, consult the official survey reports and source register. Biological values and intervention effectiveness assumptions are documented in Scripts 09–10; they are illustrative.")
limitations <- c("# Limitations and responsible use", "", "This is an independent research prototype, not an official Ministry of Health, CEMA, DHS or WHO product.", "", "- Original surveillance reporting records are not independently verified; the file differs from the repository's stated coverage.", "- Incidence and prevalence are distinct outcomes. Do not interpret simulated infections as observed clinical cases.", "- Environmental incidence gaps are benchmark-dependent. ITN coverage scenarios are conditional associations, not causal counterfactuals.", "- The 2025 supplied coverage values concentrate near 90%; measurement quality and omitted confounding matter.", "- Survey results are provisional. Small-sample screening is not a guarantee of disclosure safety.", "- Mechanistic models are uncalibrated. No operational forecasts or policy recommendations should be inferred.", "- Publication of third-party data is subject to licence, approved research purpose, disclosure and applicable research/ethics requirements. Citations alone do not grant redistribution rights.")
source_md <- c("# Data sources and acknowledgements", "", paste0("Researcher: ", author_name), "", "Data obtained directly from The DHS Program, Zenodo and the Humanitarian Data Exchange. Thank you to the original survey participants, implementing organisations and data providers. Exact archive release identifiers and download dates should be recorded from the researcher's original downloads; they have not been invented here.", "", unlist(lapply(seq_len(nrow(source_register)), function(i) c(paste0("## ", source_register$Source[i]), source_register$Citation[i], paste0("- Access: ", source_register$Access_URL[i]), paste0("- Documentation: ", source_register$Documentation_URL[i]), paste0("- Use: ", source_register$Application_Use[i]), paste0("- Terms: ", source_register$Terms[i]), ""))), "## Upstream sources reported by Wanyonyi (2026)", "KHIS/NMCP (malaria surveillance); NMCP (ITN estimates); ERA5 (temperature); CHIRPS (precipitation); MODIS (NDVI); SRTM (elevation); WorldPop and KNBS (population density). These are reported provenance, not independently acquired data sources in this project.", "", "The county panel was cleaned, subsetted and aggregated; the HDX geometry was cleaned and transformed. Survey and geographic source files remain private. The DHS geospatial covariate documentation accompanying the download is DHS Covariates Extract Data Description_3.pdf; confirm its edition and bibliographic details from the supplied manual. See https://dhsprogram.com/data/terms-of-use.cfm and the original licence pages.")
write_utf8(methods, file.path(stage, "methodology.md"))
write_utf8(limitations, file.path(stage, "limitations.md"))
write_utf8(source_md, file.path(stage, "data_sources.md"))
## 3.3. Add Visible Research Credit and References ----
app_lines <- readLines(file.path(stage, "app.R"), warn = FALSE, encoding = "UTF-8")
marker <- '# SCRIPT14_RELEASE_REFERENCES'
if (!any(app_lines == marker)) {
  method_pos <- which(startsWith(app_lines, '  tabPanel("Methodology",'))
  ui_pos <- which(startsWith(app_lines, "ui <- navbarPage"))
  require_true(length(method_pos) == 1L && length(ui_pos) == 1L, "Could not locate exact v3.4 UI anchors.")
  anchor <- 'table_panel("quality", "Data quality register")'
  require_true(grepl(anchor, app_lines[method_pos], fixed = TRUE), "Methodology reference insertion point not found.")
  app_lines[method_pos] <- sub(anchor, paste0('release_reference_panel(), ', anchor), app_lines[method_pos], fixed = TRUE)
  app_lines[ui_pos] <- sub("Research prototype • Publication permissions pending", "Independent research • Exploratory analysis", app_lines[ui_pos], fixed = TRUE)
  app_lines[method_pos] <- sub('Local research prototype. Surveillance redistribution, survey aggregate publication and other applicable permissions must be confirmed before any public deployment.', 'Independent research prototype. Review data sources, licensing conditions and methodological limitations before reuse.', app_lines[method_pos], fixed = TRUE)
  app_lines[method_pos] <- sub('metric_static("Pending", "Publication approval", "No automatic deployment")', 'metric_static("Exploratory", "Research status", "Not an operational forecasting system")', app_lines[method_pos], fixed = TRUE)
  extra_ui <- c(marker, 'release_sources <- read.csv("data_sources.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8")', 'release_reference_panel <- function() box_panel("Research attribution and references", "Independent research | December 2026", tags$h4("Craig Thompson Omondi Otieno"), tags$p("Kenya Malaria Intelligence and Transmission Modelling Platform. Independent secondary-data research; no institutional endorsement is implied."), tags$ol(lapply(seq_len(nrow(release_sources)), function(i) tags$li(tags$p(release_sources$Citation[i]), tags$p(tags$a("Data source", href = release_sources$Access_URL[i], target = "_blank", rel = "noopener noreferrer"), " | ", tags$a("Documentation and terms", href = release_sources$Documentation_URL[i], target = "_blank", rel = "noopener noreferrer")), tags$p(class = "small-note", release_sources$Application_Use[i])))), tags$p("The surveillance dataset reports KHIS/NMCP, ERA5, CHIRPS, MODIS, SRTM, WorldPop and KNBS as upstream sources. These were not independently retrieved. The supplied panel and county boundaries were cleaned and transformed."), tags$p("Acknowledgements: The DHS Program, survey participants, implementing organisations, Maurice Wanyonyi, IEBC and OCHA. No raw survey records, GPS coordinates or cluster-level covariate files are distributed through this application."), tags$h4("Interpretation"), tags$p("Incidence gaps and coverage contrasts are exploratory associations. Mechanistic intervention scenarios are uncalibrated and not policy forecasts. Numerical validation does not establish empirical validity."))')
  app_lines <- append(app_lines, extra_ui, after = ui_pos - 1L)
}
write_utf8(app_lines, file.path(stage, "app.R"))
# The historical source manifests are preserved. New release files have their own manifest.
release_files <- c(core_files, "data_sources.csv", "methodology.md", "limitations.md", "data_sources.md")
assert_files(stage, release_files)


# 4. Disclosure Audit and Application Preflight ----
## 4.1. Screen All Serialised Application Assets ----
# A name/class screen is a safeguard, not an anonymisation guarantee. The only inputs are the exact manifest files.
restricted_pattern <- "^(hv[0-9]|hml[0-9]|v[0-9]|mv[0-9]|caseid$|hhid$|cluster_id$|clusterid$|dhsid$|dhs_id$|latitude$|longitude$|gps_|household_id$|respondent_id$|individual_id$|person_id$)"
scan_object <- function(x, location, depth = 0L) {
  if (depth > 30L) stop("Unexpected nested object: ", location)
  if (is.environment(x) || is.function(x) || is.language(x) || isS4(x) || inherits(x, c("lm", "glm", "gam", "merMod", "svyglm", "survey.design", "svyrep.design"))) stop("Unexpected fitted model or executable object: ", location)
  bad <- grep(restricted_pattern, names(x), value = TRUE, ignore.case = TRUE)
  if (length(bad)) stop("Potential restricted fields in ", location, ": ", paste(bad, collapse = ", "))
  if (inherits(x, "sf")) {require_true(nrow(x) == 47L && "county_id" %in% names(x) && !anyDuplicated(x$county_id) && all(sf::st_is_valid(x)) && all(as.character(sf::st_geometry_type(x)) %in% c("POLYGON", "MULTIPOLYGON")), paste("Unexpected geometry:", location)); x <- sf::st_drop_geometry(x)}
  if (is.list(x)) for (i in seq_along(x)) scan_object(x[[i]], paste0(location, "/", if (is.null(names(x))) i else names(x)[i]), depth + 1L)
  invisible(TRUE)
}
rds_files <- release_files[endsWith(release_files, ".rds")]
disclosure <- do.call(rbind, lapply(rds_files, function(rel) {x <- readRDS(file.path(stage, rel)); result <- tryCatch({scan_object(x, rel); TRUE}, error = function(e) conditionMessage(e)); data.frame(File = rel, Object_Class = paste(class(x), collapse = "; "), Passed = isTRUE(result), Detail = if (isTRUE(result)) "Allowed object; identifier/class screen passed" else as.character(result), stringsAsFactors = FALSE)}))
write_csv14(disclosure, file.path(audit_dir, "release_disclosure_audit.csv"))
require_true(all(disclosure$Passed), "Potential restricted content detected. Review release_disclosure_audit.csv; no deployment permitted.")
survey_indicators <- readRDS(file.path(stage, "data/survey_indicators.rds"))
require_true(nrow(survey_indicators) > 0L && all(survey_indicators$Unweighted_N >= 100) && all(is.finite(survey_indicators$Estimate)) && all(survey_indicators$Estimate >= 0 & survey_indicators$Estimate <= 1), "Survey aggregate sample-size or estimate check failed.")
## 4.2. Parse Application and Render All Nine Tabs ----
source_files <- release_files[endsWith(release_files, ".R")]
for (rel in source_files) invisible(parse(file = file.path(stage, rel), encoding = "UTF-8"))
preflight <- function(folder) {
  wd <- getwd(); on.exit(setwd(wd), add = TRUE); setwd(folder)
  e <- new.env(parent = globalenv()); source("app.R", local = e, encoding = "UTF-8")
  html <- as.character(htmltools::renderTags(e$ui)$html)
  tabs <- c("Overview", "Spatial", "Risk factors", "Statistical", "Spatiotemporal", "Transmission", "Interventions", "Risk gaps", "Methodology")
  require_true(all(vapply(tabs, function(tab) grepl(paste0('data-value="', tab, '"'), html, fixed = TRUE), logical(1))), "Not all nine navigation tabs were rendered.")
  require_true(all(vapply(c("v3.4", "riskgap-cf_curve", "riskgap-open_simulator", "Research attribution and references", author_name), function(x) grepl(x, html, fixed = TRUE), logical(1))), "UI content or integration check failed.")
  # Short numerical smoke tests only; no expensive model fitting or uncertainty simulations.
  tr <- e$te$simulate_transmission(e$tb$baseline_parameters, days = 30)
  ir <- e$ie$simulate_intervention(e$ib$baseline_parameters, e$ib$default_intervention, days = 30)
  require_true(nrow(tr) == 31L && nrow(ir) == 31L && all(is.finite(tr$Human_Prevalence)) && all(is.finite(ir$Human_Prevalence)) && all(tr$Human_Prevalence >= 0 & tr$Human_Prevalence <= 1) && all(ir$Human_Prevalence >= 0 & ir$Human_Prevalence <= 1), "Mechanistic simulator smoke test failed.")
  # Common starting state is needed for equivalence; the default intervention starts at endemic equilibrium.
  same_start <- e$te$create_initial_state(e$tb$baseline_parameters)
  same_start <- c(same_start, Infectious_Person_Days = 0)
  ir_common <- e$ie$simulate_intervention(e$ib$baseline_parameters, e$ib$default_intervention, days = 30, initial_state = same_start)
  require_true(max(abs(tr$Human_Prevalence - ir_common$Human_Prevalence)) < 1e-6, "Zero-intervention equivalence smoke test failed.")
  invisible(TRUE)
}
preflight(stage)
cat("Candidate preflight passed: nine tabs, references, data contracts and mechanistic smoke tests.\n")
## 4.3. Freeze Release Candidate ----
release_manifest <- data.frame(File = release_files, Size_Bytes = file.info(file.path(stage, release_files))$size, MD5 = md5(file.path(stage, release_files)), stringsAsFactors = FALSE)
write_csv14(release_manifest, file.path(stage, "release_manifest.csv"))
deployment_files <- c(release_files, "release_manifest.csv")
write_utf8(deployment_files, file.path(stage, "deployment_allowlist.txt"))
write_utf8(c("Local candidate; no automatic upload.", "Publication decisions are recorded privately outside app/.", "The original Script 11 and 13 manifests are historical candidate records.", "Use the Script 14 deployment helper after the documented review and manual browser tests."), file.path(stage, "DEPLOYMENT_REVIEW.txt"))
verify_release <- function(folder) {m <- read_csv14(file.path(folder, "release_manifest.csv")); require_true(identical(m$File, release_files) && !anyDuplicated(m$File), "Release manifest no longer matches the fixed allowlist."); assert_files(folder, deployment_files); require_true(identical(md5(file.path(folder, m$File)), tolower(m$MD5)) && all(file.info(file.path(folder, m$File))$size == m$Size_Bytes), "Release changed after review; regenerate and repeat approval."); require_true(identical(readLines(file.path(folder, "deployment_allowlist.txt"), warn = FALSE), deployment_files), "Deployment allowlist changed."); invisible(TRUE)}
verify_release(stage)
fingerprint <- md5(file.path(stage, "release_manifest.csv"))


# 5. Consolidate the Final Application ----
## 5.1. Install Canonical app/ with Rollback ----
# All parsing, asset checks and smoke tests completed before moving the original app.
old_app <- NULL
if (dir.exists(canonical_app)) old_app <- archive_move(canonical_app, "app_previous")
if (!file.rename(stage, canonical_app)) {if (!is.null(old_app)) require_true(file.rename(old_app, canonical_app), paste("Automatic rollback failed. Restore manually from", old_app)); stop("Could not install canonical application. Original preserved.")}
installed_ok <- tryCatch({verify_release(canonical_app); preflight(canonical_app); TRUE}, error = function(e) {message(conditionMessage(e)); FALSE})
if (!installed_ok) {failed <- file.path(archive_dir, "failed_release"); require_true(file.rename(canonical_app, failed), "Could not move failed release; original remains in private archive."); if (!is.null(old_app)) require_true(file.rename(old_app, canonical_app), paste("Restore original app manually from", old_app)); stop("Installed app failed preflight. Previous app restored where available.")}
## 5.2. Archive Historical Development Folders ----
# Only project-generated application directories are moved. Unknown folders and raw data are untouched.
old_dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
old_dirs <- old_dirs[grepl("^app_risk_gaps_v3_[1-4]($|_)|^risk_gap_candidate_", basename(old_dirs)) & file.exists(file.path(old_dirs, "app.R")) & file.exists(file.path(old_dirs, "risk_gap_manifest.csv"))]
archive_log <- data.frame(Original = character(), Archived = character(), stringsAsFactors = FALSE)
if (!is.null(old_app)) archive_log <- rbind(archive_log, data.frame(Original = "app/", Archived = substring(old_app, nchar(root) + 2L)))
for (p in old_dirs) {dest <- file.path(archive_dir, basename(p)); if (!file.exists(dest) && file.rename(p, dest)) archive_log <- rbind(archive_log, data.frame(Original = basename(p), Archived = substring(dest, nchar(root) + 2L))) else warning("Could not archive ", basename(p), "; it is excluded from publication.")}
write_csv14(archive_log, file.path(audit_dir, "archived_applications.csv"))
# Rebuilding Script 13 requires the original v3.0 app. Retain it privately, including its original manifests.
write_utf8(c("Development backups — do not publish.", "The current canonical app/ is the integrated v3.4 release.", "To rerun Script 13, restore a copy of the original v3.0 app from the archive into app/ after backing up the final release.", "Do not run Script 11 or 12 into the final app/ unless deliberately rebuilding.", "Archives are not a substitute for a backup; store them in a location permitted by the source data agreements."), file.path(private_dir, "README_PRIVATE.txt"))
cat("Canonical application installed: ", canonical_app, "\n", sep = "")


# 6. Project Documentation and Source-Only Repository ----
## 6.1. Record Package Versions and Reproduction Order ----
# No packages are installed automatically and no account credentials are collected.
package_inventory <- data.frame(Package = required_packages, Version = vapply(required_packages, function(x) as.character(utils::packageVersion(x)), character(1)), stringsAsFactors = FALSE)
if (requireNamespace("rsconnect", quietly = TRUE)) package_inventory <- rbind(package_inventory, data.frame(Package = "rsconnect", Version = as.character(utils::packageVersion("rsconnect"))))
write_csv14(package_inventory, file.path(audit_dir, "package_versions.csv"))
write_utf8(capture.output(sessionInfo()), file.path(audit_dir, "session_info.txt"))
readme <- c(paste0("# ", project_title), "", paste0("**", author_name, " | Independent research | December 2026**"), "", "An R Shiny research application for exploring malaria incidence, environmental risk, survey-weighted malaria indicators, spatial and spatiotemporal models, mechanistic transmission and intervention scenarios across Kenya's 47 counties.", "", "## Application", "The final application is v3.4. It contains nine modules: Overview, Spatial, Risk factors, Statistical, Spatiotemporal, Transmission, Interventions, Risk gaps and Methodology. A public URL should be added only after successful deployment and verification.", "", "## Data availability", "Third-party data are not included in the source-only repository. Obtain the original datasets under their applicable access conditions. See [data sources](docs/data_sources.md). Do not request or redistribute restricted DHS microdata, GPS files or cluster-level covariates through this repository. A separately approved application bundle is required for the dashboard to run.", "", "## Reproduce locally", "Use the RStudio project root, obtain the original data through the documented providers, and place them in the input directories expected by the scripts. Install the packages required by each script. Run Scripts 01–11 in numerical order, then Script 12 (v3.0) to build the base app, Script 13 (v1.3) to generate the integrated v3.4 candidate, and Script 14 to consolidate it. Review the package inventory as a record of the preparation environment, not a complete dependency lockfile. For an approved complete application bundle, run `shiny::runApp(\"app\", host = \"127.0.0.1\", launch.browser = TRUE)`.", "", "## Research safeguards", "This project is exploratory. The surveillance provenance is not independently verified; the primary environmental benchmark has weak predictive performance; ITN scenario contrasts are not causal estimates; mechanistic models are not calibrated. See [methodology](docs/methodology.md) and [limitations](docs/limitations.md).", "", "## Citation", paste0("Otieno, C. T. O. (2026). *", project_title, "* (application v3.4) [Computer software and independent research project]."), "", "## Rights and attribution", "Original research code and documentation are attributed to the researcher. Third-party data and software retain their own rights and terms. No blanket data licence or code licence is asserted here. See the individual dataset terms and acknowledgements before reuse.")
citation <- c('cff-version: 1.2.0', 'message: "Please cite this independent research project if you use it."', 'type: software', paste0('title: "', project_title, '"'), 'authors:', '  - family-names: Otieno', '    given-names: Craig Thompson Omondi', 'version: "3.4"')
write_preserving(readme, file.path(root, "README.md"))
write_preserving(citation, file.path(root, "CITATION.cff"))
write_preserving(source_md, file.path(docs_dir, "data_sources.md"))
write_preserving(methods, file.path(docs_dir, "methodology.md"))
write_preserving(limitations, file.path(docs_dir, "limitations.md"))
write_csv14(source_register, file.path(docs_dir, "data_sources.csv"))
write_csv14(package_inventory, file.path(docs_dir, "package_versions.csv"))
## 6.2. Protect the Private Research Tree ----
# Use the separately staged source-only repository; do not git-add the research project root.
ignore_rules <- c("# Script 14: private inputs and local release candidates", "/data/", "/models/", "/app/", "/app_risk_gaps*/", "/risk_gap_candidate*/", "/_private_archive/", "/release/", "/outputs/", "/R/", "/www/", "/rsconnect/", "/.Rproj.user/", ".Rhistory", ".RData", ".Renviron", ".env", ".env.*", "*.zip", "*.rds", "*.RDS", "*.dta", "*.sav", "*.sas7bdat", "*.shp", "*.shx", "*.dbf", "*.gpkg", "*.xlsx", "*.xls", "*.csv", "!docs/data_sources.csv", "!docs/package_versions.csv", "*.pem", "*.key", "*.log", "*.bak", "*.pdf")
ignore_path <- file.path(root, ".gitignore")
existing_ignore <- if (file.exists(ignore_path)) readLines(ignore_path, warn = FALSE) else character()
write_preserving(unique(c(existing_ignore, "", ignore_rules)), ignore_path)
if (dir.exists(file.path(root, ".git"))) warning("A Git repository already exists in the private research tree. Ignore rules do not remove files already tracked or uploaded. Inspect Git history before publication; use the separate source-only candidate instead.")
## 6.3. Create a Clean Source-Only Repository Candidate ----
script_dir <- file.path(root, "scripts")
all_scripts <- list.files(script_dir, pattern = "^[0-9]{2}.*\\.[Rr]$", full.names = TRUE)
selected_scripts <- data.frame(Stage = 1:14, Source = NA_character_, Export_Name = NA_character_, Status = "Missing or ambiguous", stringsAsFactors = FALSE)
for (i in seq_len(14L)) {
  matches <- all_scripts[startsWith(basename(all_scripts), sprintf("%02d", i))]
  if (i == 12L) matches <- matches[vapply(matches, function(p) any(grepl('app_version <- "3.0"', readLines(p, warn = FALSE, encoding = "UTF-8"), fixed = TRUE)), logical(1))]
  if (i == 13L) matches <- matches[vapply(matches, function(p) any(grepl('script_version <- "1.3"', readLines(p, warn = FALSE, encoding = "UTF-8"), fixed = TRUE)), logical(1))]
  if (i == 14L) matches <- matches[basename(matches) == "14_application_deployment.R"]
  if (length(matches) > 1L && length(unique(md5(matches))) == 1L) matches <- matches[1L]
  if (length(matches) > 1L && i %in% c(12L, 13L)) {preferred <- if (i == 12L) "12_shiny_application_FINAL.R" else "13_intervention_performance_v1.3.R"; if (preferred %in% basename(matches)) matches <- matches[basename(matches) == preferred]}
  if (length(matches) != 1L) next
  selected_scripts$Source[i] <- basename(matches)
  selected_scripts$Export_Name[i] <- if (i == 12L) "12_shiny_application.R" else if (i == 13L) "13_intervention_performance.R" else basename(matches)
  selected_scripts$Status[i] <- "Candidate; manual source review required"
}
write_csv14(selected_scripts, file.path(audit_dir, "repository_script_inventory.csv"))
repo_stage <- tempfile("github_candidate_", tmpdir = release_dir)
stopifnot(dir.create(repo_stage))
repo_docs <- c("README.md", "CITATION.cff", "docs/data_sources.md", "docs/methodology.md", "docs/limitations.md", "docs/data_sources.csv", "docs/package_versions.csv")
copy_files(root, repo_stage, repo_docs)
for (i in which(!is.na(selected_scripts$Source))) {dest <- file.path(repo_stage, "scripts", selected_scripts$Export_Name[i]); dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE); require_true(file.copy(file.path(script_dir, selected_scripts$Source[i]), dest), paste("Script copy failed:", dest))}
# Source code for the application is useful even without redistributable data.
repo_app_sources <- c("app.R", "risk_gap_module.R", "models/transmission_model_functions.R", "models/intervention_model_functions.R", "data_sources.csv")
copy_files(canonical_app, file.path(repo_stage, "app"), repo_app_sources)
write_utf8(c(".Rproj.user/", ".Rhistory", ".RData", ".Renviron", ".env*", "data/", "*.rds", "*.RDS", "*.zip", "*.pem", "*.key", "rsconnect/", "_private_archive/", "release/", "outputs/"), file.path(repo_stage, ".gitignore"))
write_utf8(c("PRIVATE REVIEW CANDIDATE — not yet cleared for GitHub.", "Review every script for embedded confidential paths, identifiers, credentials, pasted records and third-party code restrictions. Confirm all 14 scripts are present.", "No analytical RDS assets, raw microdata, GPS, external reports or model objects were copied.", "The app will not run from this source-only repository until the approved analytical assets have been supplied.", "After completing review, use prepare_github_release() and publish only the returned directory."), file.path(repo_stage, "REVIEW_REQUIRED.txt"))
repo_files <- list.files(repo_stage, recursive = TRUE, all.files = TRUE, no.. = TRUE)
require_true(!any(grepl("\\.(rds|zip|dta|sav|xlsx|shp|dbf|pdf|gpkg)$", repo_files, ignore.case = TRUE)), "Unexpected data file in source-only repository.")
repo_manifest <- data.frame(File = repo_files, MD5 = md5(file.path(repo_stage, repo_files)), stringsAsFactors = FALSE)
write_csv14(repo_manifest, file.path(audit_dir, "repository_candidate_manifest.csv"))
repo_fingerprint <- md5(file.path(audit_dir, "repository_candidate_manifest.csv"))
cat("Source-only GitHub candidate: ", repo_stage, "\n", sep = "")


# 7. Manual Release Review and Deployment Gates ----
## 7.1. Browser Acceptance Checklist ----
# UI preflight does not verify browser execution, output rendering or map interactions.
review_file <- file.path(release_dir, "release_review.csv")
review_items <- data.frame(Item = c("surveillance_rights", "survey_terms", "boundary_rights", "research_ethics", "disclosure_review", "browser_overview", "browser_spatial", "browser_risk_factors", "browser_statistical", "browser_spatiotemporal", "browser_transmission", "browser_interventions", "browser_risk_gaps", "browser_methodology", "browser_mobile", "github_source_review"), Requirement = c("Confirm the Zenodo record licence, underlying rights and attribution for the exact downloaded surveillance file.", "Confirm approved DHS research purpose, permission for public aggregate outputs and any required reporting/submission obligations; no microdata redistribution.", "Confirm the exact HDX boundary release licence and attribution.", "Determine and meet applicable research licence/ethics requirements; document any exemption or non-applicability.", "Manually review all allowed assets, survey aggregate disclosure risk, downloads and app output contents.", "Map size and legend, fit Kenya, county click, year and indicator filters, KPI cards and all charts.", "Spatial charts and tables display; filters work.", "Both survey selectors, confidence intervals and odds ratios render; no individual data.", "Model comparison charts/tables render and labels are correct.", "Observed/predicted trends and interval displays render; limitations are clear.", "Run a changed biological scenario and reset; verify numerical outputs update.", "Run a changed intervention scenario and reset; inspect reference comparisons and labels.", "Select counties/years and coverage profiles; verify scenario contrast and interval, download and simulator handoff.", "All source links, research credit and limitations display.", "Check narrow browser width; no clipping or unusable controls.", "Review every candidate source/document for credentials, confidential content, rights and completeness; verify Git history is not copied."), Status = "Pending", Evidence = "", Release_MD5 = fingerprint, Repository_MD5 = repo_fingerprint, stringsAsFactors = FALSE)
if (file.exists(review_file)) {
  previous_review <- tryCatch(read_csv14(review_file), error = function(e) NULL)
  if (!is.null(previous_review) && all(c("Item", "Status", "Evidence", "Release_MD5", "Repository_MD5") %in% names(previous_review)) && !anyDuplicated(previous_review$Item)) {
    for (i in seq_len(nrow(review_items))) {j <- match(review_items$Item[i], previous_review$Item); if (!is.na(j) && identical(previous_review$Release_MD5[j], fingerprint) && (review_items$Item[i] != "github_source_review" || identical(previous_review$Repository_MD5[j], repo_fingerprint))) {review_items$Status[i] <- previous_review$Status[j]; review_items$Evidence[i] <- previous_review$Evidence[j]}}
  }
  require_true(file.copy(review_file, file.path(archive_dir, "previous_release_review.csv"), overwrite = FALSE), "Could not preserve previous release review.")
}
write_csv14(review_items, review_file)
record_release_review <- function(item, evidence) {r <- read_csv14(review_file); require_true(length(item) == 1L && item %in% r$Item, "Unknown review item. Inspect release_review.csv."); require_true(length(evidence) == 1L && !is.na(evidence) && nchar(trimws(evidence)) >= 10L, "Record meaningful evidence of the actual completed review, not a blanket approval."); verify_release(canonical_app); require_true(identical(md5(file.path(canonical_app, "release_manifest.csv")), fingerprint), "Release fingerprint changed; repeat review."); j <- match(item, r$Item); r$Status[j] <- "Confirmed"; r$Evidence[j] <- evidence; write_csv14(r, review_file); invisible(r[j, ])}
review_ready <- function(items, repository = FALSE) {r <- read_csv14(review_file); require_true(!anyDuplicated(r$Item) && all(items %in% r$Item), "Release review is incomplete."); r <- r[match(items, r$Item), , drop = FALSE]; ok <- !is.na(r$Status) & r$Status == "Confirmed" & !is.na(r$Evidence) & nchar(trimws(r$Evidence)) >= 10L & !is.na(r$Release_MD5) & r$Release_MD5 == fingerprint; if (repository) ok <- ok & !is.na(r$Repository_MD5) & r$Repository_MD5 == repo_fingerprint; if (!all(ok)) stop("Publication blocked. Unconfirmed items: ", paste(r$Item[!ok], collapse = ", "), ". Review ", review_file, call. = FALSE); invisible(TRUE)}
publication_items <- setdiff(review_items$Item, "github_source_review")
## 7.2. Final Local Application and Deployment Functions ----
launch_kenya_app <- function() {verify_release(canonical_app); shiny::runApp(canonical_app, host = "127.0.0.1", launch.browser = TRUE)}
# Only call explicitly after the actual reviews and browser tests; never use the RStudio Publish button as a shortcut around these checks.
deploy_kenya_app <- function(account = NULL) {
  verify_release(canonical_app)
  require_true(identical(md5(file.path(canonical_app, "release_manifest.csv")), fingerprint), "Release has changed since review.")
  review_ready(publication_items)
  require_true(requireNamespace("rsconnect", quietly = TRUE), "Install rsconnect and configure your hosting account first.")
  accounts <- rsconnect::accounts(server = "shinyapps.io")
  require_true(nrow(accounts) > 0L, "Configure your shinyapps.io account in RStudio; do not put tokens in scripts.")
  if (is.null(account)) {require_true(nrow(accounts) == 1L, "Specify your shinyapps.io account name explicitly."); account <- accounts$name[1]}
  require_true(length(account) == 1L && account %in% accounts$name, "Unknown shinyapps.io account.")
  # Exact 46-file allowlist; excludes local approvals, archives, backups, private data, and credentials.
  rsconnect::deployApp(appDir = canonical_app, appFiles = deployment_files, appName = app_name, appTitle = project_title, account = account, server = "shinyapps.io", launch.browser = TRUE)
  message("Check the URL and deployment status reported by rsconnect. Test the live application in a fresh browser before sharing it.")
  invisible(TRUE)
}
## 7.3. Prepare Reviewed GitHub Export ----
prepare_github_release <- function(include_app_assets = FALSE) {
  verify_release(canonical_app)
  require_true(identical(md5(file.path(canonical_app, "release_manifest.csv")), fingerprint), "Release has changed since review.")
  require_true(all(!is.na(selected_scripts$Source)), "Some research scripts are missing or ambiguous. Resolve repository_script_inventory.csv and rerun Script 14.")
  review_ready("github_source_review", repository = TRUE)
  require_true(identical(md5(file.path(audit_dir, "repository_candidate_manifest.csv")), repo_fingerprint), "Repository manifest changed.")
  require_true(setequal(list.files(repo_stage, recursive = TRUE, all.files = TRUE, no.. = TRUE), repo_manifest$File) && identical(md5(file.path(repo_stage, repo_manifest$File)), repo_manifest$MD5), "Repository candidate changed after review; regenerate and review again.")
  if (isTRUE(include_app_assets)) review_ready(publication_items)
  dest <- tempfile("github_export_", tmpdir = release_dir)
  stopifnot(dir.create(dest))
  copy_files(repo_stage, dest, setdiff(repo_manifest$File, "REVIEW_REQUIRED.txt"))
  if (isTRUE(include_app_assets)) {copy_files(canonical_app, file.path(dest, "app"), setdiff(deployment_files, repo_app_sources)); write_utf8(c(".Rproj.user/", ".Rhistory", ".RData", ".Renviron", ".env*", "/data/", "/models/", "*.rds", "!app/data/*.rds", "!app/models/*.rds", "!app/risk_gap_bundle.rds", "*.zip", "*.pem", "*.key", "rsconnect/", "_private_archive/", "release/", "outputs/"), file.path(dest, ".gitignore")); rd <- readLines(file.path(dest, "README.md"), warn = FALSE, encoding = "UTF-8"); rd <- c(rd, "", "This reviewed export includes the specifically approved analytical application assets. Raw and restricted source data remain excluded. Use the application folder for local preview; redistribution remains subject to the individual source terms."); write_utf8(rd, file.path(dest, "README.md"))}
  cat("GitHub export prepared (not uploaded): ", dest, "\n", sep = "")
  invisible(dest)
}


# 8. Final Validation and Execution Summary ----
## 8.1. Export Release Checks ----
release_validation <- do.call(rbind, list(check("Script 11: 21 checks passed", nrow(evaluation_checks) == 21L && all(evaluation_checks$Passed)), check("Scripts 06–10: 119 checks passed", sum(previous_validation$Passed_Checks) == 119L), check("Script 13 v1.3: 30 checks passed", nrow(performance_checks) == 30L && all(performance_checks$Passed)), check("Monthly counts independently verified", all(count_audit$Months_Below_Expected == count_audit$Recomputed)), check("Integrated v3.4 candidate selected", any(candidate_status$Passed)), check("All 36 base assets and two risk assets checksum verified", tryCatch({validate_candidate(canonical_app); TRUE}, error = function(e) FALSE)), check("Eight data source citations", nrow(source_register) == 8L), check("All serialised assets passed automated disclosure screen", all(disclosure$Passed)), check("Survey sample-size screen", all(survey_indicators$Unweighted_N >= 100)), check("Nine-tab UI and short mechanistic preflight passed", installed_ok), check("Canonical app and exact release manifest verified", tryCatch({verify_release(canonical_app); TRUE}, error = function(e) FALSE)), check("Repository candidate contains no analytical data files", !any(grepl("\\.(rds|zip|dta|sav|xlsx|shp|dbf|pdf|gpkg)$", repo_files, ignore.case = TRUE))), check("No publication credentials in release allowlist", !any(grepl("token|secret|credential|\\.Renviron|review\\.csv", deployment_files, ignore.case = TRUE))), check("Manual review gate generated", file.exists(review_file))))
write_csv14(release_validation, file.path(audit_dir, "release_validation_checks.csv"))
require_true(all(release_validation$Passed), "Release validation failed; see release_validation_checks.csv.")
write_csv14(release_manifest, file.path(audit_dir, "release_manifest.csv"))
write_csv14(source_register, file.path(audit_dir, "data_sources.csv"))
write_csv14(count_audit, file.path(audit_dir, "monthly_count_audit.csv"))
release_summary <- data.frame(Script_Version = release_version, Application_Version = app_version, Modules = 9L, Prior_Modelling_Checks = 119L, Evaluation_Checks = 21L, Performance_Checks = 30L, Release_Checks_Passed = sum(release_validation$Passed), Release_Checks_Total = nrow(release_validation), Deployment_Files = length(deployment_files), Deployment_MiB = sum(file.info(file.path(canonical_app, deployment_files))$size)/1024^2, Source_Scripts_Found = sum(!is.na(selected_scripts$Source)), Source_Citations = nrow(source_register), Manual_Review_Pending = sum(review_items$Status != "Confirmed", na.rm = TRUE), Publication_Automatic = FALSE, Execution_Seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")), stringsAsFactors = FALSE)
write_csv14(release_summary, file.path(audit_dir, "release_execution_summary.csv"))
deployment_table_files <- list.files(audit_dir, full.names = TRUE)
print(release_validation, row.names = FALSE)
print(release_summary, row.names = FALSE)
cat("\nFinal local application: ", canonical_app, "\nPrivate backup: ", archive_dir, "\nReview record: ", review_file, "\nSource-only candidate: ", repo_stage, "\n", sep = "")
cat("\nNEXT ACTIONS\n1. Run launch_kenya_app() and test all nine tabs.\n2. Complete the actual data-use, disclosure and browser review; record evidence with record_release_review(item, evidence) or edit release/release_review.csv. Do not mark pending items confirmed without evidence.\n3. Configure your hosting account privately. Run deploy_kenya_app() only after clearance.\n4. Review the source-only GitHub candidate, then run prepare_github_release() to generate a clean export. Do not publish the private project root.\n5. After deployment, test the real URL and add it to your portfolio and README.\n")
if (isTRUE(getOption("kenya.launch.final", FALSE))) launch_kenya_app()
