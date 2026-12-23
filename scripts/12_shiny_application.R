# ==============================================================================
# KENYA MALARIA EPIDEMIOLOGY AND TRANSMISSION MODELLING
# Script 12: Interactive R Shiny Application and Deployment
# Author: Craig Thompson Omondi Otieno
# Version: 3.0 (final dashboard revision)
# Revision: Versioned launch, spacious overview, comparable map scale and consistent filters.
# ==============================================================================
# 1. Environment Setup ----
## 1.1. Packages and Paths ----
required_packages <- c("here", "shiny", "htmltools", "htmlwidgets", "tidyverse", "sf", "leaflet", "plotly", "DT", "deSolve", "scales", "lubridate")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
app_dir <- normalizePath(here::here("app"), winslash = "/", mustWork = TRUE)
cat("Building Kenya Malaria Intelligence | Version 3.0\nApplication directory: ", app_dir, "\n", sep = "")
manifest_path <- file.path(app_dir, "asset_manifest.csv")
if (!file.exists(manifest_path)) stop("Script 11 application asset manifest is missing: ", manifest_path)
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
stopifnot(nrow(manifest) == 36L, !anyDuplicated(manifest$File), all(grepl("^(data/[A-Za-z0-9_]+\\.rds|models/[A-Za-z0-9_]+\\.(rds|R))$", manifest$File)))
stopifnot(all(file.exists(file.path(app_dir, manifest$File))), identical(tolower(unname(tools::md5sum(file.path(app_dir, manifest$File)))), tolower(manifest$MD5)))


# 2. Generate Redesigned Application ----
## 2.1. Standalone Application Source ----
app_source <- r"---(
suppressPackageStartupMessages({library(shiny); library(dplyr); library(tidyr); library(sf); library(leaflet); library(plotly); library(DT); library(deSolve); library(scales); library(lubridate)})
manifest <- read.csv("asset_manifest.csv", stringsAsFactors = FALSE)
stopifnot(nrow(manifest) == 36L, !anyDuplicated(manifest$File), all(grepl("^(data/[A-Za-z0-9_]+\\.rds|models/[A-Za-z0-9_]+\\.(rds|R))$", manifest$File)), all(file.exists(manifest$File)), identical(tolower(unname(tools::md5sum(manifest$File))), tolower(manifest$MD5)))
paths <- manifest$File[startsWith(manifest$File, "data/")]
d <- setNames(lapply(paths, readRDS), tools::file_path_sans_ext(basename(paths)))
tb <- readRDS("models/transmission_model_bundle.rds")
ib <- readRDS("models/intervention_model_bundle.rds")
te <- new.env(parent = globalenv())
sys.source("models/transmission_model_functions.R", envir = te)
ie <- new.env(parent = globalenv())
ie$transmission_environment <- te
sys.source("models/intervention_model_functions.R", envir = ie)
app_version <- "3.0"
panel <- d$county_panel %>% mutate(date = as.Date(date), county_id = as.character(county_id), year = as.integer(year))
geo <- sf::st_transform(d$county_geometry, 4326)
geo$county_id <- as.character(geo$county_id)
base <- tb$baseline_parameters
counties <- sort(unique(panel$county))
stopifnot(nrow(panel) == 6110L, length(counties) == 47L, nrow(geo) == 47L)
# Verify the specific data contracts used by the redesigned dashboard.
contracts <- list(county_panel = c("county_id", "county", "date", "year", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage"), county_geometry = c("county_id", "county"), survey_indicators = c("Survey", "Source", "Indicator", "Group", "Estimate", "Lower_CI", "Upper_CI", "Unweighted_N"), survey_associations = c("Outcome", "term", "Odds_Ratio", "Lower_CI", "Upper_CI"), monthly_predictions = c("date", "Observed", "Predicted", "Mean_Lower_Bound", "Mean_Upper_Bound"), spatial_annual = c("Year", "Weights", "Morans_I", "Moran_Permutation_P", "Expected_I"), model_performance = c("Evaluation", "Model", "Family", "RMSE", "R_Squared"), interval_evaluation = c("Nominal_Coverage", "Empirical_Coverage", "Holdout_Observations"), transmission_trajectory = c("Day", "Human_Prevalence", "Mosquito_Prevalence", "Instantaneous_Re", "Daily_Incidence_per_1000"), intervention_trajectory = c("Scenario", "Day", "Human_Prevalence", "Control_R0", "Daily_Incidence_per_1000", "Infectious_Person_Days", "Cumulative_Infections"), intervention_comparison = c("Scenario", "Person_Day_Reduction_Percent"), intervention_threshold_uncertainty = c("Scenario", "Fraction_Below_Threshold"), transmission_sensitivity = c("Outcome", "Parameter", "PRCC"), validation_summary = c("Stage", "Checks", "Passed_Checks", "Failed_Checks"))
for (key in names(contracts)) {missing <- setdiff(contracts[[key]], names(d[[key]])); if (length(missing)) stop("Application data contract failed: ", key, " missing ", paste(missing, collapse = ", "))}
# Keep the survey source metadata intact; derive the actual survey identity separately.
survey_data <- d$survey_indicators %>% mutate(Survey_Display = if_else(is.na(Survey) | Survey == "", Source, Survey), Survey_Display = recode(Survey_Display, "DHS 2022" = "KDHS 2022"), Category = if_else(Indicator %in% c("Microscopy", "RDT"), "Malaria positivity", "Mosquito net indicators"))
indicators <- c("Malaria incidence per 1,000" = "incidence_per_1000", "Temperature (°C)" = "temperature", "Precipitation (mm)" = "precipitation", "Vegetation index (NDVI)" = "ndvi", "ITN coverage (%)" = "itn_coverage")
indicator_label <- function(x) names(indicators)[match(x, unname(indicators))]
indicator_values <- function(x, indicator) if (identical(indicator, "itn_coverage")) 100 * x else x
stopifnot(inherits(geo, "sf"), setequal(geo$county_id, panel$county_id), !anyDuplicated(geo$county_id), all(sf::st_is_valid(geo)), all(is.finite(sf::st_bbox(geo))), all(vapply(panel[unname(indicators)], function(x) all(is.finite(x)), logical(1))))
annual_counties <- panel %>% group_by(county_id, county, year) %>% summarise(across(all_of(unname(indicators)), mean), Months = n_distinct(date), .groups = "drop")
stopifnot(nrow(annual_counties) == length(counties) * length(unique(panel$year)))
map_bounds <- sf::st_bbox(geo)
map_colours <- c("#E4F2EE", "#B3DAD1", "#72B3AD", "#328A99", "#174B69")
map_bins <- function(indicator) {
  values <- indicator_values(annual_counties[[indicator]], indicator)
  limits <- range(values, finite = TRUE)
  if (diff(limits) == 0) limits <- limits + c(-.5, .5)
  seq(limits[1], limits[2], length.out = 6)
}

teal <- "#087F80"; navy <- "#224762"; orange <- "#BE6828"; muted <- "#64748B"; palette <- c(teal, navy, orange, "#7862A5")
fmt <- function(x, digits = 2) ifelse(is.finite(x), formatC(x, format = "f", digits = digits, big.mark = ","), "Not available")
pct <- function(x, digits = 1) ifelse(is.finite(x), paste0(fmt(100*x, digits), "%"), "Not available")
pretty_name <- function(x) gsub("_", " ", x, fixed = TRUE)
scenario_name <- function(x) {labels <- c(No_Intervention = "Reference", ITN_High = "ITNs (80%)", IRS_High = "IRS (80%)", Treatment_High = "Treatment (80%)", LSM_High = "Larval source management (80%)", Combined_High = "Combined (80%)"); out <- unname(labels[as.character(x)]); ifelse(is.na(out), pretty_name(x), out)}
term_name <- function(x) {x <- sub("^age_group", "Age: ", x); x <- sub("^sex", "Sex: ", x); x <- sub("^residence", "Residence: ", x); x <- sub("^wealth", "Wealth: ", x); x <- sub("^endemicity", "Zone: ", x); sub("^itn_use1$", "ITN use", x)}
# Use native plotly traces rather than converting every ggplot to a widget.
plot_finish <- function(p, xlab = "", ylab = "", percent_y = FALSE, margin_left = 72, margin_bottom = 70, extra = list()) {
  settings <- list(xaxis = list(title = xlab, automargin = TRUE, gridcolor = "#EDF1F5", zeroline = FALSE), yaxis = list(title = ylab, automargin = TRUE, gridcolor = "#EDF1F5", zeroline = FALSE, tickformat = if (percent_y) ".0%" else NULL), margin = list(l = margin_left, r = 24, t = 20, b = margin_bottom), font = list(family = "Arial, sans-serif", color = "#334155", size = 12), paper_bgcolor = "#FFFFFF", plot_bgcolor = "#FFFFFF", legend = list(orientation = "h", x = 0, y = -0.22), hovermode = "closest")
  settings <- utils::modifyList(settings, extra, keep.null = TRUE)
  p <- do.call(plotly::layout, c(list(p), settings))
  plotly::config(p, displaylogo = FALSE, responsive = TRUE, modeBarButtonsToRemove = c("select2d", "lasso2d", "toggleSpikelines"))
}
line_chart <- function(x, columns, labels, xcol = "Day", ylab = "", percent_y = FALSE, xlab = "Day", threshold = NULL) {
  validate(need(nrow(x) > 0, "No observations available for this selection."))
  p <- plot_ly()
  for (i in seq_along(columns)) p <- add_trace(p, x = x[[xcol]], y = x[[columns[i]]], name = labels[i], type = "scatter", mode = "lines", line = list(color = palette[(i-1) %% length(palette)+1], width = 2.6), hovertemplate = if (percent_y) "%{x}<br>%{y:.2%}<extra>%{fullData.name}</extra>" else "%{x}<br>%{y:.4g}<extra>%{fullData.name}</extra>")
  if (!is.null(threshold)) p <- add_trace(p, x = range(x[[xcol]]), y = rep(threshold, 2), name = "Threshold = 1", type = "scatter", mode = "lines", line = list(color = muted, dash = "dash", width = 1.5), hoverinfo = "skip")
  plot_finish(p, xlab, ylab, percent_y, margin_bottom = if (length(columns) == 1 && is.null(threshold)) 52 else 75, extra = list(hovermode = "x unified", showlegend = length(columns) > 1 || !is.null(threshold)))
}
bar_chart <- function(label, value, xlab, colors = teal, percentage = FALSE, logarithmic = FALSE) {
  ok <- is.finite(value) & !is.na(label); label <- as.character(label[ok]); value <- value[ok]
  validate(need(length(value) > 0, "No finite results available."))
  if (length(colors) > 1L) colors <- colors[ok]
  o <- order(value); label <- label[o]; value <- value[o]; if (length(colors) > 1L) colors <- colors[o]
  p <- plot_ly(x = value, y = label, type = "bar", orientation = "h", marker = list(color = colors), hovertemplate = if (percentage) "%{y}<br>%{x:.1%}<extra></extra>" else "%{y}<br>%{x:.4g}<extra></extra>")
  plot_finish(p, xlab, "", margin_left = 160, margin_bottom = 60, extra = list(showlegend = FALSE, xaxis = list(type = if (logarithmic) "log" else "linear", tickformat = if (percentage) ".0%" else NULL), yaxis = list(categoryorder = "array", categoryarray = label), bargap = .24))
}
ci_chart <- function(x, y, lower, upper, label, is_percent = FALSE, is_log = FALSE, xlab = "") {
  ok <- is.finite(x) & is.finite(lower) & is.finite(upper) & lower <= x & upper >= x & !is.na(y)
  if (is_log) ok <- ok & lower > 0
  validate(need(any(ok), "No valid confidence intervals available."))
  x <- x[ok]; y <- vapply(as.character(y[ok]), function(z) paste(strwrap(z, width = 29), collapse = "<br>"), character(1)); lower <- lower[ok]; upper <- upper[ok]; label <- label[ok]
  p <- plot_ly(x = x, y = y, type = "scatter", mode = "markers", marker = list(color = teal, size = 9), error_x = list(type = "data", symmetric = FALSE, array = upper-x, arrayminus = x-lower, color = teal, thickness = 1.8, width = 4), text = label, hovertemplate = "%{y}<br>%{text}<extra></extra>")
  ex <- list(showlegend = FALSE, xaxis = list(type = if (is_log) "log" else "linear", tickformat = if (is_percent) ".0%" else NULL), yaxis = list(autorange = "reversed"))
  if (is_log) ex$shapes <- list(list(type = "line", x0 = 1, x1 = 1, xref = "x", y0 = 0, y1 = 1, yref = "paper", line = list(color = muted, dash = "dash", width = 1)))
  plot_finish(p, xlab, "", margin_left = 200, margin_bottom = 60, extra = ex)
}
# Avoid fillable layouts, nested scrollbars, remote fonts and remote basemap tiles.
css <- "
:root{--ink:#203447;--muted:#627589;--teal:#087f80;--nav:#123c4c;--border:#dce5eb;--bg:#f3f6f8}
body{background:var(--bg);font-family:Arial,'Segoe UI',sans-serif;color:var(--ink);font-size:14px;line-height:1.5;margin:0}
.navbar{background:var(--nav)!important;border:0;border-radius:0;margin-bottom:22px;min-height:66px;box-shadow:0 2px 8px #123c4c19}.navbar .navbar-brand{font-weight:700;font-size:18px;color:#fff!important;height:auto;padding:20px 16px}.navbar .navbar-nav>li>a{color:#dce9ed!important;font-size:13px;padding:23px 12px}.navbar .navbar-nav>.active>a,.navbar .navbar-nav>.active>a:hover{background:#205565!important;color:#fff!important;box-shadow:inset 0 -3px #5cddd1}.navbar .navbar-nav>li>a:hover{background:#205565!important}.navbar-toggle{border-color:#fff!important}.navbar-toggle .icon-bar{background:#fff!important}
.container-fluid{max-width:1650px}.app-page{padding:0 10px 26px}.page-head{margin:4px 0 18px}.eyebrow{font-size:11px;letter-spacing:1.5px;text-transform:uppercase;color:#087f80;font-weight:700;margin-bottom:5px}.page-head h1{font-size:32px;font-weight:700;line-height:1.16;letter-spacing:-.6px;margin:0 0 8px;color:#193d50}.page-sub{font-size:14px;color:var(--muted);max-width:1050px}.method-note{border-left:4px solid #087f80;background:#e9f2f1;border-radius:4px;padding:12px 15px;margin:0 0 19px;font-size:13px;color:#284653}.small-note{font-size:12px;color:var(--muted);margin:8px 0 0}.section-title{font-size:19px;font-weight:700;margin:26px 0 12px;color:#193d50}.panel-box{background:#fff;border:1px solid var(--border);border-radius:10px;box-shadow:0 2px 5px #153c4c08;margin-bottom:18px;min-width:0;overflow:visible}.panel-top{padding:16px 18px 12px;border-bottom:1px solid #edf1f4}.panel-title{font-size:16px;font-weight:700;margin:0;color:#203f50}.panel-sub{font-size:12px;color:var(--muted);margin:4px 0 0}.panel-body{padding:14px 18px;min-width:0;overflow:visible}.map-box .panel-body{padding:10px}.metric-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:14px;margin-bottom:18px}.metric-grid.two{grid-template-columns:repeat(2,minmax(0,1fr))}.metric-grid.four{grid-template-columns:repeat(4,minmax(0,1fr))}.metric-tile{background:#fff;border:1px solid var(--border);border-left:4px solid #087f80;border-radius:9px;min-height:116px;padding:16px 18px;overflow:visible}.metric-label{font-size:12px;font-weight:700;color:#516677;margin-bottom:7px}.metric-value{font-size:30px;font-weight:700;line-height:1.18;color:#163e51;overflow-wrap:anywhere}.metric-foot{font-size:11px;color:var(--muted);margin-top:6px}.filter-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:18px;align-items:start}.filter-grid .form-group,.controls .form-group{width:100%!important;margin-bottom:15px}.filter-grid .form-group{margin-bottom:0}.filter-grid .shiny-input-container{width:100%!important}.control-grid{display:grid;grid-template-columns:minmax(270px,1fr) minmax(0,2.2fr);gap:18px;align-items:start}.overview-grid{display:grid;grid-template-columns:minmax(0,1.2fr) minmax(0,1fr);gap:18px;align-items:start}.equal-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px;align-items:start}.controls .panel-body{padding:17px}.controls h4{font-size:13px;font-weight:700;color:#087f80;margin:16px 0 10px}.control-label{color:#354e60;font-size:13px}.form-control,.selectize-input{border:1px solid #cbd8e1!important;border-radius:6px!important}.btn-primary{background:#087f80!important;border-color:#087f80!important;color:white!important;font-weight:700}.btn-default{border:1px solid #cbd8e1;color:#24485a;background:#fff}.btn{border-radius:6px}.btn-block{margin:10px 0}.irs-bar,.irs-from,.irs-to,.irs-single{background:#087f80!important}.irs-grid-text{font-size:9px}.leaflet-container{background:#edf2f3!important;border:1px solid #e0e8ec;border-radius:7px}.leaflet-control-layers,.leaflet-control{font-family:Arial,sans-serif}.map-legend{font-size:11px}.dataTables_wrapper{font-size:12px}.dataTables_wrapper .dataTables_filter input{max-width:160px}.dataTable thead th{background:#edf3f5!important;color:#203f50!important;white-space:normal!important}.dataTable tbody td{vertical-align:top}.dataTables_wrapper .dataTables_paginate{margin-top:10px}.app-footer{color:#64748b;border-top:1px solid #dce5eb;padding:15px 10px;margin:0 10px;font-size:12px}.shiny-output-error{white-space:pre-wrap;color:#9b3527!important;font-size:13px}.shiny-output-error:before{content:''}.status-note{font-size:12px;color:#516677;margin:8px 0}.shiny-output-error-validation{color:#516677!important}.tab-pane{overflow:visible!important}.html-widget{max-width:100%}.nav-status{font-size:11px;text-transform:uppercase;letter-spacing:.5px;color:#516677}
@media(max-width:1050px){.overview-grid,.equal-grid{grid-template-columns:1fr}.control-grid{grid-template-columns:minmax(240px,1fr) minmax(0,1.6fr)}.metric-grid.four{grid-template-columns:repeat(2,minmax(0,1fr))}.navbar .navbar-nav>li>a{padding:20px 8px}}
@media(max-width:767px){.app-page{padding:0 2px 15px}.page-head h1{font-size:25px}.filter-grid,.control-grid,.metric-grid,.metric-grid.two,.metric-grid.four{grid-template-columns:1fr}.metric-tile{min-height:92px}.panel-body{padding:12px}.navbar .navbar-nav>li>a{padding:12px 16px}.navbar .navbar-brand{font-size:16px}.leaflet-container{height:480px!important}.metric-value{font-size:26px}}
/* Version 3 overview: no viewport-filling rows or internal panel scrollbars. */
body{background:#f3f6f8;color:#203447}.navbar{margin-bottom:24px}.navbar .navbar-brand{white-space:nowrap}.version-label{display:inline-block;margin-left:9px;padding:2px 7px;font-size:10px;font-weight:700;letter-spacing:.5px;vertical-align:middle;color:#d5f5f1;border:1px solid #62928f;border-radius:4px}.app-page{max-width:1560px;margin:0 auto;padding:0 12px 28px}.page-head{margin-bottom:20px}.overview-page .page-head h1{font-size:clamp(27px,2.5vw,38px);letter-spacing:-.8px}.overview-page .page-sub{font-size:14px}.overview-page .method-note{margin-bottom:16px;background:#eaf1f2;border-left-color:#4b8082}.overview-filters .panel-body{padding:14px 18px 17px}.overview-filters .panel-top{padding:12px 18px 9px}.overview-filters .filter-grid{grid-template-columns:minmax(0,1.1fr) minmax(0,.65fr) minmax(0,1.2fr) auto;align-items:end;gap:16px}.overview-filters .btn{margin:0 0 4px;white-space:nowrap;min-height:35px}.overview-filters label{font-size:12px;color:#3e5968}.overview-filters .selectize-input{min-height:36px;padding:9px 11px}.overview-metrics{margin-top:0;margin-bottom:18px;grid-template-columns:repeat(4,minmax(0,1fr))}.overview-metrics .metric-tile{min-height:126px;padding:17px 17px 15px;border-left:1px solid var(--border);border-top:3px solid #087f80;border-radius:9px;display:flex;flex-direction:column;justify-content:space-between;gap:5px}.overview-metrics .metric-label{margin:0;font-size:12px;line-height:1.4}.overview-metrics .metric-value{font-size:clamp(25px,2.3vw,35px);letter-spacing:-.6px;line-height:1.12}.overview-metrics .metric-foot{font-size:11px;margin:0;line-height:1.4}.overview-scope{font-size:12px;color:#4b6475;margin:0 0 14px;line-height:1.5}.overview-page .overview-grid{grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);gap:18px;align-items:start}.overview-page .panel-title{font-size:16px;line-height:1.35}.overview-page .panel-sub{font-size:12px;line-height:1.5}.overview-page .map-box .panel-body{padding:14px}.map-box .leaflet{height:640px!important;min-height:420px;background:#edf2f4!important;border:1px solid #dce6ea;border-radius:6px}.map-tools{display:flex;align-items:center;justify-content:space-between;gap:12px;margin:10px 0 0;flex-wrap:wrap}.map-tools .btn{font-size:12px}.map-caption{font-size:12px;color:#526b7a;line-height:1.55;flex:1 1 220px}.leaflet .legend{max-width:190px;white-space:normal;padding:8px 11px;line-height:19px;color:#284653;background:rgba(255,255,255,.97);box-shadow:0 1px 5px #173c4c28;border-radius:5px}.leaflet .legend i{border:1px solid #8195a035}.overview-page .trend-stack .panel-box:last-child{margin-bottom:18px}.overview-page .equal-grid{align-items:start}.overview-details{background:white;border:1px solid var(--border);border-radius:9px;padding:14px 18px;margin-bottom:18px}.overview-details summary{cursor:pointer;font-weight:700;color:#24485a;padding:5px 0}.overview-details .dataTables_wrapper{margin-top:12px}.overview-details .small-note{margin-bottom:12px}.footer-version{font-weight:700;color:#24485a}.shiny-bound-output.recalculating{opacity:.65;transition:opacity .12s}.panel-box .plotly{width:100%!important}.shiny-input-container{max-width:100%}.navbar .navbar-nav>li>a:focus-visible,.btn:focus-visible,summary:focus-visible{outline:3px solid #68c5be;outline-offset:-2px}
@media(max-width:1150px){.overview-page .overview-grid{grid-template-columns:minmax(0,1fr)}.overview-page .trend-stack{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px}.overview-metrics{grid-template-columns:repeat(2,minmax(0,1fr))}.overview-filters .filter-grid{grid-template-columns:repeat(2,minmax(0,1fr))}}
@media(max-width:767px){.overview-page .trend-stack,.overview-metrics,.overview-filters .filter-grid{grid-template-columns:1fr}.overview-page .map-box .leaflet{height:480px!important}.overview-metrics .metric-tile{min-height:104px}.overview-filters .btn{width:100%}.app-page{padding:0 2px 18px}.navbar .navbar-brand{font-size:15px}.version-label{margin-left:5px}.overview-page .page-head h1{font-size:27px}}
"
page_head <- function(section, title, subtitle) tags$div(class = "page-head", tags$div(class = "eyebrow", section), tags$h1(title), tags$div(class = "page-sub", subtitle))
notice <- function(x) tags$div(class = "method-note", x)
small_note <- function(x) tags$p(class = "small-note", x)
box_panel <- function(title, subtitle = NULL, ..., class = "") tags$section(class = paste("panel-box", class), tags$div(class = "panel-top", tags$h3(class = "panel-title", title), if (!is.null(subtitle)) tags$p(class = "panel-sub", subtitle)), tags$div(class = "panel-body", ...))
chart <- function(id, title, subtitle = NULL, height = 350) box_panel(title, subtitle, plotlyOutput(id, height = paste0(height, "px")))
table_panel <- function(id, title, subtitle = NULL) box_panel(title, subtitle, DTOutput(id))
metric <- function(id, label, foot = NULL) tags$div(class = "metric-tile", tags$div(class = "metric-label", label), tags$div(class = "metric-value", textOutput(id, inline = TRUE)), if (!is.null(foot)) tags$div(class = "metric-foot", foot))
metric_static <- function(value, label, foot = NULL) tags$div(class = "metric-tile", tags$div(class = "metric-label", label), tags$div(class = "metric-value", value), if (!is.null(foot)) tags$div(class = "metric-foot", foot))
page <- function(...) tags$main(class = "app-page", ...)
section_title <- function(x) tags$h2(class = "section-title", x)
# Precomputed trajectories populate the simulator tabs without any startup integration.
initial_t <- d$transmission_trajectory %>% filter(Day <= 365) %>% arrange(Day)
initial_i <- d$intervention_trajectory %>% filter(Scenario %in% c("Combined_High", "No_Intervention")) %>% arrange(Day)
stopifnot(nrow(initial_t) > 1L, max(initial_t$Day) == 365, all(c("Combined_High", "No_Intervention") %in% initial_i$Scenario), all(vapply(split(initial_i$Day, initial_i$Scenario), max, numeric(1)) == 1095))
initial_i_a <- filter(initial_i, Scenario == "Combined_High")
initial_i_b <- filter(initial_i, Scenario == "No_Intervention")
selected_st <- filter(d$selected_performance, Family == "Spatiotemporal")
selected_lm <- filter(d$selected_performance, Family == "Statistical")
interval <- d$interval_evaluation[1, , drop = FALSE]
ui <- navbarPage(title = tags$span("Kenya Malaria Intelligence", tags$span(class = "version-label", paste0("v", app_version))), id = "module", selected = "Overview", collapsible = TRUE, theme = NULL, windowTitle = paste("Kenya Malaria Intelligence | v", app_version, sep = ""), header = tags$head(tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"), tags$style(HTML(css))), footer = tags$footer(class = "app-footer", tags$span(class = "footer-version", paste0("Version ", app_version)), " | Kenya Malaria Intelligence and Transmission Modelling Platform | Craig Thompson Omondi Otieno | Research prototype • Publication permissions pending"),
  tabPanel("Overview", tags$main(class = "app-page overview-page",
    page_head("01 / Surveillance overview", "Malaria epidemiology in Kenya", "Explore the geographical distribution, seasonality and annual trends in supplied county-level malaria surveillance data, March 2015–December 2025."),
    notice("Research prototype. Incidence summaries are equal-weight county means, not population-weighted national estimates. The underlying reporting records have not been independently verified."),
    box_panel("Explore the data", "County and year determine the summary cards; the map always displays all 47 counties. Time-series charts show the entire available period for the selected county scope.", tags$div(class = "filter-grid", selectInput("county", "County scope", c("All counties", counties), width = "100%"), selectInput("year", "Map and summary year", choices = sort(unique(panel$year), decreasing = TRUE), selected = max(panel$year), width = "100%", selectize = FALSE), selectInput("mapvar", "Map indicator", indicators, selected = "incidence_per_1000", width = "100%"), actionButton("resetoverview", "Reset filters", class = "btn-default")), class = "overview-filters"),
    tags$div(class = "overview-scope", textOutput("overview_scope")),
    tags$div(class = "metric-grid overview-metrics", metric("ncounties", "Counties in scope", "Selected county scope"), metric("nrecords", "County-month records", "Selected year only"), metric("meaninc", "Mean monthly incidence / 1,000", "Selected year; equal-weight mean"), metric("yoy", "Change from previous year", "Incidence; complete years only")),
    tags$div(class = "overview-grid",
      box_panel("Geographical distribution", "Annual county means. Select a county to explore its time series; darker shades represent higher indicator values.", leafletOutput("map", height = "640px"), tags$div(class = "map-tools", tags$div(class = "map-caption", textOutput("map_caption")), actionButton("fitmap", "Fit Kenya", class = "btn-default")), class = "map-box"),
      tags$div(class = "trend-stack", chart("trend", "Monthly malaria incidence", "Full period · selected year highlighted", 305), chart("annualtrend", "Annual incidence trend", "Complete calendar years only · 2016–2025", 260))),
    section_title("Environmental context and county comparisons"),
    tags$div(class = "equal-grid", box_panel("Environmental indicator over time", "Full available period for the selected county scope; independent of the map indicator.", selectInput("envvar", "Contextual indicator", indicators[-1], selected = "temperature", width = "100%"), plotlyOutput("environment", height = "345px")), chart("ranking", "Highest county values", "Top 10 annual county means for the selected map indicator and year", 410)),
    tags$details(class = "overview-details", tags$summary("View the complete county annual summary (47 counties)"), small_note("The table covers all counties for the selected year and map indicator. The source data remain unchanged."), DTOutput("overviewtable")))),
  tabPanel("Spatial", page(page_head("02 / Spatial epidemiology", "Spatial patterns and autocorrelation", "Compare the overall and annual spatial dependence estimates using alternative neighbour definitions."), notice("Exploratory spatial associations. Local hotspot classifications require further verification and are not permanent risk zones."), tags$div(class = "metric-grid", metric("moran", "Overall Moran's I", "2016–2025; selected weights"), metric("moranp", "Permutation p-value", "Unadjusted overall permutation test"), metric("moranadj", "Adjusted p-value", "Multiple-testing adjusted")), box_panel("Spatial weights", "Queen and rook contiguity, or four nearest neighbours", selectInput("weights", "Neighbour definition", c("Queen", "Rook", "KNN4"), width = "100%")), tags$div(class = "equal-grid", chart("moranchart", "Annual Moran's I", "Observed statistic versus expected value under the null", 370), chart("spatialp", "Annual permutation p-values", "Dashed reference at 0.05; see adjusted values in table", 370)), table_panel("spglobal", "Global spatial autocorrelation"), table_panel("spannual", "Annual spatial autocorrelation"), table_panel("spnotes", "Interpretation and limitations"))),
  tabPanel("Risk factors", page(page_head("03 / Survey analysis", "Survey-weighted malaria risk", "Compare weighted diagnostic positivity, mosquito net indicators and adjusted associations from the survey analyses."), notice("Provisional survey estimates; published benchmark agreement is not fully established. Adjusted associations are not causal effects or individual risk predictions. Diagnostic outcomes and adjusted models are from KMIS 2020."), box_panel("Survey indicator selection", "Malaria positivity is available from KMIS 2020; net indicators are available from both surveys.", tags$div(class = "filter-grid", selectInput("survey_source", "Survey", c("KMIS 2020", "KDHS 2022"), width = "100%"), selectInput("survey_kind", "Indicator group", c("All indicators", "Malaria positivity", "Mosquito net indicators"), width = "100%"))), box_panel("Weighted estimates and 95% confidence intervals", "Hover over a point for the estimate, confidence interval and unweighted sample size.", plotlyOutput("surveyplot", height = "650px")), table_panel("surveytable", "Survey indicators", "Estimates and confidence limits are proportions; denominator and reliability metadata are retained."), section_title("Adjusted risk associations · KMIS 2020"), box_panel("Adjusted odds ratios", "Reference line at odds ratio 1; logarithmic scale. See coefficient table for the original model terms.", selectInput("outcome", "Diagnostic outcome", c("Microscopy" = "malaria_microscopy", "Rapid diagnostic test" = "malaria_rdt"), width = "100%"), plotlyOutput("orplot", height = "510px")), table_panel("ortable", "Adjusted associations"), table_panel("surveyperf", "Cluster holdout evaluation", "AUC is unweighted; Brier score and log loss use survey weights."))),
  tabPanel("Statistical", page(page_head("04 / Predictive modelling", "Statistical model evaluation", "Compare retrospective holdout, rolling-origin and geographical validation performance."), notice("Model comparison is descriptive: training samples and selection procedures differ. Elevation provenance is unresolved. Retrospective predictions are not independent prospective forecasts."), tags$div(class = "metric-grid", metric_static(fmt(selected_lm$RMSE, 3), "Statistical benchmark RMSE", "LM_Log_Environment"), metric_static(fmt(selected_st$RMSE, 3), "Spatiotemporal RMSE", "ST_MRF"), metric_static(paste0(fmt(100*(1-selected_st$RMSE/selected_lm$RMSE), 2), "%"), "Descriptive RMSE reduction", "Different model selection procedures")), tags$div(class = "equal-grid", chart("modelplot", "Selected model error", "2024–2025 holdout RMSE", 300), chart("modelr2", "Selected model R²", "2024–2025 holdout explained variation", 300)), box_panel("Compare validation designs", "Geographical RMSE uses a logarithmic axis to retain the unstable spatial surface result.", selectInput("evaluation", "Evaluation design", unique(d$model_performance$Evaluation), width = "100%"), plotlyOutput("performanceplot", height = "760px")), table_panel("performance", "Model comparison"), table_panel("selected", "Selected models"), table_panel("decisions", "Model selection decisions"))),
  tabPanel("Spatiotemporal", page(page_head("05 / Retrospective prediction", "Spatiotemporal predictions", "Evaluate the selected elevation-free ST_MRF model against the 2024–2025 holdout observations."), notice("Predictions condition on observed covariates and are not operational forecasts. The displayed bounds are averages of county-level bounds, not national prediction intervals. County-specific prediction trajectories are not included in the current approved candidate assets."), tags$div(class = "metric-grid", metric_static(pct(interval$Nominal_Coverage, 0), "Nominal interval coverage", "Empirical error calibration"), metric_static(pct(interval$Empirical_Coverage, 2), "Observed holdout coverage", "Retrospective; not guaranteed future coverage"), metric_static(fmt(interval$Holdout_Observations, 0), "County-month holdout observations", "2024–2025")), chart("predplot", "Observed versus predicted monthly incidence", "Equal-weight county means, with optional mean county bounds", 470), checkboxInput("showbounds", "Display average county-level bounds", value = TRUE), tags$div(class = "equal-grid", chart("residplot", "Monthly mean prediction error", "Predicted minus observed; equal-weight county means", 330), chart("predscatter", "Observed versus predicted means", "Each point represents one holdout month", 330)), table_panel("predtable", "Monthly retrospective predictions"), table_panel("intervals", "Interval evaluation"))),
  tabPanel("Transmission", page(page_head("06 / Mechanistic modelling", "Transmission dynamics", "Explore how biological parameters influence SIS–SEI malaria transmission."), notice("Uncalibrated exploratory model. Simulated infection episodes include reinfections and are not reported clinical cases. Initial results show the precomputed reference; use Run simulation to apply changes."), tags$div(class = "control-grid", box_panel("Biological parameters", "Adjust inputs, then run a new simulation.", sliderInput("a", "Bites per mosquito per day", .1, .5, base[["a"]], step = .01), sliderInput("b", "Mosquito-to-human transmission probability", .1, .6, base[["b"]], step = .01), sliderInput("c", "Human-to-mosquito transmission probability", .05, .5, base[["c"]], step = .01), sliderInput("duration", "Human infectious duration (days)", 20, 180, 1/base[["gamma"]]), sliderInput("life", "Mosquito lifespan (days)", 7, 21, 1/base[["mu_m"]]), sliderInput("incubation", "Mosquito incubation (days)", 8, 25, 1/base[["sigma_m"]]), sliderInput("ratio", "Mosquito-to-human ratio", .25, 5, base[["m"]], step = .05), sliderInput("tdays", "Simulation days", 90, 1095, 365), actionButton("runtrans", "Run simulation", class = "btn-primary btn-block"), actionButton("resettrans", "Reset to reference", class = "btn-default btn-block"), tags$div(class = "status-note", textOutput("trans_status")), class = "controls"), tags$div(tags$div(class = "metric-grid two", metric("tr0", "Basic reproduction number R₀", "Parameters from the displayed simulation"), metric("tprev", "Final human prevalence", "Simulated fraction infectious")), chart("tplot", "Human and mosquito prevalence", "Simulated fraction infectious over time", 390), tags$div(class = "equal-grid", chart("tre", "Effective reproduction number", "Threshold at one", 300), chart("tinc", "Daily infection incidence", "Infection episodes per 1,000 people per day", 300)))), section_title("Parameter sensitivity"), box_panel("Global sensitivity analysis", "Partial rank correlation coefficients from the precomputed parameter sample experiment.", selectInput("sensout", "Model outcome", unique(d$transmission_sensitivity$Outcome), selected = "R0", width = "100%"), plotlyOutput("sensplot", height = "350px")), table_panel("tsens", "Sensitivity results"))),
  tabPanel("Interventions", page(page_head("07 / Scenario analysis", "Intervention simulator", "Explore the modelled effects of combined malaria control strategies and their timing."), notice("Illustrative assumptions, not estimated causal effectiveness or recommended coverage targets. Reference means no additional modelled intervention. Initial results show the precomputed combined 80% scenario."), tags$div(class = "control-grid", box_panel("Intervention settings", "Change the coverage, effectiveness and implementation schedule, then run.", tags$h4("Insecticide-treated nets (ITNs)"), sliderInput("itn", "ITN coverage (%)", 0, 100, 80), sliderInput("itne", "Biting reduction at full coverage (%)", 0, 100, 50), sliderInput("itnm", "Additional mortality at full coverage (%)", 0, 100, 30), tags$h4("Indoor residual spraying (IRS)"), sliderInput("irs", "IRS coverage (%)", 0, 100, 80), sliderInput("irse", "Additional mortality at full coverage (%)", 0, 100, 50), tags$h4("Treatment and larval source management"), sliderInput("treat", "Improved treatment coverage (%)", 0, 100, 80), sliderInput("treatdur", "Treated infectious duration (days)", 7, 60, 14), sliderInput("lsm", "Larval source management coverage (%)", 0, 100, 80), sliderInput("lsme", "Recruitment reduction at full coverage (%)", 0, 100, 50), tags$h4("Implementation schedule"), sliderInput("start", "Start day", 0, 365, 0), sliderInput("scaleup", "Scale-up days", 0, 365, 0), sliderInput("decay", "Protection half-life (days; 0 = no decay)", 0, 730, 0), sliderInput("idays", "Simulation days", 365, 1095, 1095), actionButton("runint", "Run intervention", class = "btn-primary btn-block"), actionButton("resetint", "Reset to combined 80%", class = "btn-default btn-block"), tags$div(class = "status-note", textOutput("int_status")), class = "controls"), tags$div(tags$div(class = "metric-grid two", metric("ir0", "Final control R₀", "Frozen-time equilibrium vector ratio"), metric("iprev", "Final human prevalence", "Modelled fraction infectious"), metric("ireduction", "Infectious person-day reduction", "Relative to paired reference"), metric("iavert", "Infection episodes averted", "Includes reinfections; simulated counts")), chart("iplot", "Human prevalence versus reference", "Same initial conditions in both scenarios", 395), chart("irplot", "Control reproduction number", "Threshold at one", 310), chart("iinc", "Daily infection incidence", "Infection episodes per 1,000 people per day", 310))), section_title("Precomputed evidence from scenario experiments"), tags$div(class = "equal-grid", chart("icomplot", "Three-year infectious person-day reductions", "Individual and combined 80% coverage scenarios", 330), chart("iuncplot", "Parameter samples with control R₀ below one", "200 paired samples per scenario; not elimination probabilities", 330)), table_panel("icomparison", "Precomputed three-year scenarios"), table_panel("ithreshold", "Theoretical coverage thresholds"), table_panel("iuncertainty", "Parameter sample threshold fractions"), table_panel("iseasonal", "Seasonal climate sensitivity"), table_panel("itiming", "Implementation timing and deterioration"))),
  tabPanel("Methodology", page(page_head("08 / Methods and transparency", "Methods, validation and limitations", "Review the analytical decisions, quality checks and conditions for responsible interpretation."), notice("Local research prototype. Surveillance redistribution, survey aggregate publication and other applicable permissions must be confirmed before any public deployment."), tags$div(class = "metric-grid", metric_static(fmt(sum(d$validation_summary$Passed_Checks), 0), "Prior modelling checks passed", "Scripts 06–10"), metric_static(fmt(sum(d$validation_summary$Failed_Checks), 0), "Failed prior modelling checks", "Numerical and structural checks only"), metric_static("Pending", "Publication approval", "No automatic deployment")), chart("validationplot", "Numerical validation by stage", "Checks from the five modelling stages in the exported summary", 340), box_panel("Data sources", "Source attribution and analytical scope", tags$ul(tags$li(tags$a("Supplied surveillance dataset (Zenodo record 20051237)", href = "https://zenodo.org/records/20051237", target = "_blank", rel = "noopener noreferrer")), tags$li("Kenya Malaria Indicator Survey 2020 (KMIS)"), tags$li("Kenya Demographic and Health Survey 2022 (KDHS)"), tags$li(tags$a("HDX Kenya administrative boundaries", href = "https://data.humdata.org/dataset/cod-ab-ken", target = "_blank", rel = "noopener noreferrer"))), small_note("Only the candidate analytical assets from Script 11 are read. No individual survey records, fitted survey model objects or displaced GPS coordinates are loaded. Numerical checks do not establish empirical calibration or policy validity.")), table_panel("quality", "Data quality register"), table_panel("validation", "Prior modelling validation"), table_panel("disclaimers", "Interpretation and limitations"))))
server <- function(input, output, session) {
  dt <- function(x) {
    validate(need(is.data.frame(x), "No table available."), need(nrow(x) > 0, "No records for this selection."))
    # Display rounding only; original data and inferential precision are preserved.
    original <- as.data.frame(x)
    for (nm in names(original)) if (is.numeric(original[[nm]])) original[[nm]] <- signif(original[[nm]], 5)
    names(original) <- make.unique(pretty_name(names(original)))
    DT::datatable(original, rownames = FALSE, escape = TRUE, options = list(pageLength = 8, lengthMenu = c(8, 15, 25, 50), scrollX = TRUE, autoWidth = FALSE, deferRender = TRUE))
  }
  selected_panel <- reactive({req(input$county); if (identical(input$county, "All counties")) panel else filter(panel, county == input$county)})
  selected_year <- reactive({req(input$year); filter(selected_panel(), year == as.integer(input$year))})
  annual_map <- reactive({req(input$year, input$mapvar); validate(need(input$mapvar %in% unname(indicators), "Invalid map indicator.")); annual_counties %>% filter(year == as.integer(input$year)) %>% transmute(county_id, county, Months, Value = indicator_values(.data[[input$mapvar]], input$mapvar))})
  output$overview_scope <- renderText({req(input$county, input$year); x <- selected_year(); paste0(input$county, " | ", input$year, " | ", n_distinct(x$date), " observed months", if (as.integer(input$year) == 2015) " (partial year: March–December)" else " (complete calendar year)")})
  output$ncounties <- renderText(fmt(n_distinct(selected_year()$county), 0))
  output$nrecords <- renderText(fmt(nrow(selected_year()), 0))
  output$meaninc <- renderText(fmt(mean(selected_year()$incidence_per_1000)))
  output$yoy <- renderText({req(input$year); yr <- as.integer(input$year); a <- selected_year(); b <- filter(selected_panel(), year == yr - 1L); if (n_distinct(a$date) != 12 || n_distinct(b$date) != 12 || mean(b$incidence_per_1000) <= 0) return("N/A"); delta <- 100 * (mean(a$incidence_per_1000)/mean(b$incidence_per_1000)-1); paste0(if (delta > 0) "+" else "", fmt(delta, 1), "%")})
  output$map <- renderLeaflet({
    req(input$county, input$mapvar, input$year)
    x <- annual_map()
    g <- left_join(geo, select(x, county_id, Value, Months), by = "county_id")
    selected <- g$county == input$county
    bins <- map_bins(input$mapvar)
    pal <- leaflet::colorBin(map_colours, domain = range(bins), bins = bins, na.color = "#D9E1E5", right = FALSE)
    lab <- paste0(g$county, " | ", indicator_label(input$mapvar), ": ", fmt(g$Value), " | ", g$Months, " months")
    pop <- paste0("<strong>", htmltools::htmlEscape(g$county), "</strong><br>", htmltools::htmlEscape(indicator_label(input$mapvar)), ": <strong>", fmt(g$Value), "</strong><br>", input$year, " · ", g$Months, " observed months")
    m <- leaflet(g, options = leafletOptions(zoomSnap = .25, zoomDelta = .5, minZoom = 3, maxZoom = 13, scrollWheelZoom = FALSE, attributionControl = TRUE)) %>% addPolygons(layerId = g$county, fillColor = pal(g$Value), fillOpacity = .94, color = ifelse(selected, "#102F45", "#FFFFFF"), weight = ifelse(selected, 3.5, 1), opacity = 1, label = lab, popup = pop, highlightOptions = highlightOptions(weight = 3, color = "#102F45", bringToFront = TRUE)) %>% addLegend(position = "bottomright", pal = pal, values = bins, title = indicator_label(input$mapvar), opacity = 1, labFormat = labelFormat(digits = if (input$mapvar == "ndvi") 2 else 1)) %>% addScaleBar(position = "bottomleft", options = scaleBarOptions(imperial = FALSE)) %>% fitBounds(lng1 = unname(map_bounds["xmin"]), lat1 = unname(map_bounds["ymin"]), lng2 = unname(map_bounds["xmax"]), lat2 = unname(map_bounds["ymax"]))
    # Fit again after the actual browser element has been laid out. No external tiles are required.
    htmlwidgets::onRender(m, "function(el,x,b){var map=this; if(map && typeof map.getMap === 'function') map=map.getMap(); if(!map || typeof map.fitBounds !== 'function' || !b || b.length!==4) return; window.requestAnimationFrame(function(){map.invalidateSize({pan:false}); map.fitBounds([[b[1],b[0]],[b[3],b[2]]],{padding:[18,18],animate:false});});}", data = as.numeric(map_bounds))
  })
  observeEvent(input$map_shape_click, {county <- input$map_shape_click$id; if (length(county) == 1 && county %in% counties) updateSelectInput(session, "county", selected = county)}, ignoreInit = TRUE)
  observeEvent(input$fitmap, {leafletProxy("map", session = session) %>% fitBounds(lng1 = unname(map_bounds["xmin"]), lat1 = unname(map_bounds["ymin"]), lng2 = unname(map_bounds["xmax"]), lat2 = unname(map_bounds["ymax"]))}, ignoreInit = TRUE)
  observeEvent(input$resetoverview, {updateSelectInput(session, "county", selected = "All counties"); updateSelectInput(session, "year", selected = as.character(max(panel$year))); updateSelectInput(session, "mapvar", selected = "incidence_per_1000"); updateSelectInput(session, "envvar", selected = "temperature")}, ignoreInit = TRUE)
  output$map_caption <- renderText({req(input$year, input$mapvar); paste0(input$year, if (as.integer(input$year) == 2015) " · Partial year (March–December)" else " · Full year", ". Fixed colour breaks across all available years for this indicator. Click a county; use +/− to zoom.")})
  output$trend <- renderPlotly({
    req(input$year)
    x <- selected_panel() %>% group_by(date) %>% summarise(Value = mean(incidence_per_1000), .groups = "drop") %>% arrange(date)
    yr <- as.integer(input$year)
    p <- plot_ly(x = x$date, y = x$Value, type = "scatter", mode = "lines", line = list(color = teal, width = 2.5), fill = "tozeroy", fillcolor = "rgba(8,127,128,0.055)", hovertemplate = "%{x|%b %Y}<br>%{y:.2f} per 1,000<extra></extra>")
    plot_finish(p, "", "Incidence / 1,000", margin_left = 74, margin_bottom = 45, extra = list(showlegend = FALSE, yaxis = list(rangemode = "tozero"), xaxis = list(tickformat = "%Y", dtick = "M24"), shapes = list(list(type = "rect", xref = "x", yref = "paper", x0 = paste0(yr,"-01-01"), x1 = paste0(yr,"-12-31"), y0 = 0, y1 = 1, fillcolor = "rgba(34,71,98,0.09)", line = list(width = 0), layer = "below"))))
  })
  output$annualtrend <- renderPlotly({
    req(input$year)
    x <- selected_panel() %>% group_by(year) %>% summarise(Value = mean(incidence_per_1000), Months = n_distinct(date), .groups = "drop") %>% filter(Months == 12) %>% arrange(year)
    p <- plot_ly(x = x$year, y = x$Value, type = "scatter", mode = "lines+markers", line = list(color = navy, width = 2.5), marker = list(size = ifelse(x$year == as.integer(input$year), 11, 6), color = ifelse(x$year == as.integer(input$year), orange, navy)), hovertemplate = "%{x:.0f}<br>%{y:.2f} per 1,000<extra></extra>")
    plot_finish(p, "", "Mean incidence / 1,000", margin_left = 76, margin_bottom = 43, extra = list(showlegend = FALSE, yaxis = list(rangemode = "tozero"), xaxis = list(tickformat = "d", dtick = 2)))
  })
  output$environment <- renderPlotly({req(input$envvar); validate(need(input$envvar %in% unname(indicators[-1]), "Select a contextual indicator.")); x <- selected_panel() %>% group_by(date) %>% summarise(Value = mean(.data[[input$envvar]]), .groups = "drop") %>% mutate(Value = indicator_values(Value, input$envvar)) %>% arrange(date); line_chart(x, "Value", indicator_label(input$envvar), "date", indicator_label(input$envvar), xlab = "")})
  output$ranking <- renderPlotly({x <- annual_map() %>% slice_max(Value, n = 10, with_ties = FALSE); bar_chart(x$county, x$Value, indicator_label(input$mapvar), colors = ifelse(x$county == input$county, orange, teal))})
  output$overviewtable <- renderDT({x <- annual_map() %>% arrange(desc(Value)) %>% transmute(County = county, Months, Value = round(Value, if (input$mapvar == "ndvi") 3 else 2)); names(x)[3] <- indicator_label(input$mapvar); dt(x)})
  spatial_selected <- reactive({req(input$weights); filter(d$spatial_global, Weights == input$weights)})
  spatial_annual <- reactive({req(input$weights); filter(d$spatial_annual, Weights == input$weights) %>% arrange(Year)})
  output$moran <- renderText(fmt(spatial_selected()$Morans_I[1], 3))
  output$moranp <- renderText(fmt(spatial_selected()$Moran_Permutation_P[1], 3))
  output$moranadj <- renderText(fmt(spatial_selected()$Moran_Adjusted_P[1], 3))
  output$moranchart <- renderPlotly(line_chart(spatial_annual(), c("Morans_I", "Expected_I"), c("Observed", "Expected"), "Year", "Moran's I", xlab = "Year"))
  output$spatialp <- renderPlotly({x <- spatial_annual(); p <- line_chart(x, "Moran_Permutation_P", "Permutation p-value", "Year", "p-value", xlab = "Year"); add_trace(p, x = range(x$Year), y = c(.05,.05), type = "scatter", mode = "lines", name = "0.05", line = list(color = orange, dash = "dash"), inherit = FALSE)})
  output$spannual <- renderDT(dt(spatial_annual()))
  survey <- reactive({req(input$survey_source, input$survey_kind); x <- filter(survey_data, Survey_Display == input$survey_source); if (input$survey_kind != "All indicators") x <- filter(x, Category == input$survey_kind); x})
  output$surveytable <- renderDT(dt(survey()))
  output$surveyplot <- renderPlotly({x <- survey(); validate(need(nrow(x)>0,"No diagnostic positivity estimates for this survey. Select KMIS 2020 or mosquito net indicators.")); label <- ifelse(is.na(x$Group) | x$Group == "Overall", x$Indicator, paste(x$Indicator, x$Group, sep = " · ")); ci_chart(x$Estimate, label, x$Lower_CI, x$Upper_CI, paste0(pct(x$Estimate,2), " (", pct(x$Lower_CI,2), "–", pct(x$Upper_CI,2), ")<br>Unweighted n = ", x$Unweighted_N), is_percent = TRUE, xlab = "Weighted estimate")})
  ors <- reactive({req(input$outcome); filter(d$survey_associations, Outcome == input$outcome)})
  output$orplot <- renderPlotly({x <- ors(); ci_chart(x$Odds_Ratio, term_name(x$term), x$Lower_CI, x$Upper_CI, paste0(fmt(x$Odds_Ratio,3), " (", fmt(x$Lower_CI,3), "–", fmt(x$Upper_CI,3), ")"), is_log = TRUE, xlab = "Adjusted odds ratio (log scale)")})
  output$ortable <- renderDT(dt(ors()))
  output$modelplot <- renderPlotly(bar_chart(d$selected_performance$Model, d$selected_performance$RMSE, "RMSE (incidence / 1,000)", c(navy, teal)))
  output$modelr2 <- renderPlotly(bar_chart(d$selected_performance$Model, d$selected_performance$R_Squared, "Holdout R²", c(navy, teal)))
  perf <- reactive({req(input$evaluation); filter(d$model_performance, Evaluation == input$evaluation)})
  output$performanceplot <- renderPlotly({x <- perf(); is_geo <- identical(input$evaluation, "Historical spatial folds"); bar_chart(paste0(x$Model," · ",x$Family), x$RMSE, if (is_geo) "RMSE (log scale)" else "RMSE (incidence / 1,000)", ifelse(x$Model == "Geo_Spatial_Surface" | !(x$Eligible %in% TRUE), "#A4ADB7", teal), logarithmic = is_geo)})
  output$performance <- renderDT(dt(perf()))
  pred <- d$monthly_predictions %>% mutate(date = as.Date(date)) %>% arrange(date)
  output$predplot <- renderPlotly({p <- plot_ly(); if (isTRUE(input$showbounds)) {p <- add_trace(p, x = pred$date, y = pred$Mean_Lower_Bound, type = "scatter", mode = "lines", line = list(width = 0), showlegend = FALSE, hoverinfo = "skip"); p <- add_trace(p, x = pred$date, y = pred$Mean_Upper_Bound, type = "scatter", mode = "lines", fill = "tonexty", fillcolor = "rgba(8,127,128,0.13)", line = list(width = 0), name = "Average county bounds", hoverinfo = "skip")}; p <- add_trace(p, x = pred$date, y = pred$Observed, type = "scatter", mode = "lines+markers", line = list(color = navy, width = 2.5), marker = list(size = 5), name = "Observed"); p <- add_trace(p, x = pred$date, y = pred$Predicted, type = "scatter", mode = "lines+markers", line = list(color = teal, width = 2.5), marker = list(size = 5), name = "Predicted"); plot_finish(p, "", "Mean incidence / 1,000", extra = list(hovermode = "x unified"))})
  output$residplot <- renderPlotly({err <- pred$Predicted-pred$Observed; p <- plot_ly(x = pred$date, y = err, type = "bar", marker = list(color = ifelse(err >= 0, teal, orange)), hovertemplate = "%{x}<br>Error: %{y:.3f}<extra></extra>"); plot_finish(p, "", "Prediction error", extra = list(showlegend = FALSE, yaxis = list(zeroline = TRUE)))})
  output$predscatter <- renderPlotly({r <- range(c(pred$Observed,pred$Predicted), finite = TRUE); p <- plot_ly(x = pred$Observed, y = pred$Predicted, text = format(pred$date,"%b %Y"), type = "scatter", mode = "markers", marker = list(color = teal, size = 9), hovertemplate = "%{text}<br>Observed: %{x:.3f}<br>Predicted: %{y:.3f}<extra></extra>"); p <- add_trace(p, x = r, y = r, type = "scatter", mode = "lines", name = "Perfect agreement", line = list(color = muted, dash = "dash"), inherit = FALSE); plot_finish(p, "Observed mean", "Predicted mean")})
  t_result <- reactiveVal(list(solution = initial_t, R0 = tb$baseline_R0))
  t_status <- reactiveVal("Showing precomputed reference: 365 days. Run simulation to apply changes.")
  output$trans_status <- renderText(t_status())
  observeEvent(input$runtrans, {req(input$a,input$b,input$c,input$duration,input$life,input$incubation,input$ratio,input$tdays); p <- base; p[c("a","b","c","gamma","mu_m","sigma_m","m")] <- c(input$a,input$b,input$c,1/input$duration,1/input$life,1/input$incubation,input$ratio); tryCatch({z <- withProgress(message = "Simulating transmission", value = .25, {s <- te$simulate_transmission(p, days = input$tdays); incProgress(.65); list(solution = s, R0 = te$calculate_reproduction_number(p))}); t_result(z); t_status(paste0("Simulation completed: ", input$tdays, " days. Results remain fixed until the next run."))}, error = function(e) {t_status(paste("Simulation failed; previous results retained.", conditionMessage(e))); showNotification(conditionMessage(e), type = "error", duration = 12)})}, ignoreInit = TRUE)
  observeEvent(input$resettrans, {values <- c(a = base[["a"]], b = base[["b"]], c = base[["c"]], duration = 1/base[["gamma"]], life = 1/base[["mu_m"]], incubation = 1/base[["sigma_m"]], ratio = base[["m"]], tdays = 365); for (id in names(values)) updateSliderInput(session, id, value = values[[id]]); t_result(list(solution = initial_t, R0 = tb$baseline_R0)); t_status("Showing precomputed reference: 365 days.")}, ignoreInit = TRUE)
  output$tr0 <- renderText(fmt(t_result()$R0, 3))
  output$tprev <- renderText(pct(tail(t_result()$solution$Human_Prevalence,1),2))
  output$tplot <- renderPlotly(line_chart(t_result()$solution, c("Human_Prevalence","Mosquito_Prevalence"), c("Human prevalence","Infectious mosquito fraction"), ylab = "Prevalence", percent_y = TRUE))
  output$tre <- renderPlotly(line_chart(t_result()$solution, "Instantaneous_Re", "Effective reproduction number", ylab = "Rₑ", threshold = 1))
  output$tinc <- renderPlotly(line_chart(t_result()$solution, "Daily_Incidence_per_1000", "Daily incidence", ylab = "Episodes / 1,000 / day"))
  output$sensplot <- renderPlotly({req(input$sensout); x <- filter(d$transmission_sensitivity, Outcome == input$sensout); bar_chart(x$Parameter,x$PRCC,"Partial rank correlation coefficient",ifelse(x$PRCC>=0,teal,orange))})
  i_result <- reactiveVal(list(a = initial_i_a, b = initial_i_b))
  i_status <- reactiveVal("Showing precomputed combined 80% coverage: 1,095 days. Run intervention to apply changes.")
  output$int_status <- renderText(i_status())
  observeEvent(input$runint, {req(input$itn,input$itne,input$itnm,input$irs,input$irse,input$treat,input$treatdur,input$lsm,input$lsme,input$start,input$scaleup,input$decay,input$idays); p <- ib$baseline_parameters; tryCatch({z <- withProgress(message = "Simulating paired scenarios", value = .15, {v <- ie$modify_intervention(ib$default_intervention, c(itn_coverage=input$itn/100,itn_biting_effectiveness=input$itne/100,itn_mortality_effectiveness=input$itnm/100,irs_coverage=input$irs/100,irs_mortality_effectiveness=input$irse/100,treatment_coverage=input$treat/100,treatment_duration=input$treatdur,lsm_coverage=input$lsm/100,lsm_effectiveness=input$lsme/100,start_day=input$start,scaleup_days=input$scaleup,half_life_days=input$decay)); a <- ie$simulate_intervention(p,v,days=input$idays,initial_state=ib$baseline_initial_state); incProgress(.45); b <- ie$simulate_intervention(p,ib$default_intervention,days=input$idays,initial_state=ib$baseline_initial_state); incProgress(.35); list(a=a,b=b)}); i_result(z); i_status(paste0("Paired simulation completed: ", input$idays, " days. Results remain fixed until the next run."))}, error = function(e) {i_status(paste("Simulation failed; previous results retained.",conditionMessage(e))); showNotification(conditionMessage(e),type="error",duration=12)})}, ignoreInit = TRUE)
  observeEvent(input$resetint, {values <- c(itn=80,itne=50,itnm=30,irs=80,irse=50,treat=80,treatdur=14,lsm=80,lsme=50,start=0,scaleup=0,decay=0,idays=1095); for(id in names(values)) updateSliderInput(session,id,value=values[[id]]); i_result(list(a=initial_i_a,b=initial_i_b)); i_status("Showing precomputed combined 80% coverage: 1,095 days.")}, ignoreInit = TRUE)
  output$ir0 <- renderText(fmt(tail(i_result()$a$Control_R0,1),3))
  output$iprev <- renderText({x <- tail(i_result()$a$Human_Prevalence,1); if (is.finite(x) && x>0 && x<.0001) "<0.01%" else pct(x,2)})
  output$ireduction <- renderText({z <- i_result(); x <- ie$safe_percentage_reduction(tail(z$b$Infectious_Person_Days,1),tail(z$a$Infectious_Person_Days,1)); if(is.finite(x)) paste0(fmt(x,2),"%") else "Not available"})
  output$iavert <- renderText({z <- i_result(); fmt(tail(z$b$Cumulative_Infections,1)-tail(z$a$Cumulative_Infections,1),0)})
  paired <- function(column, label, percent_y=FALSE, threshold=NULL) {z <- i_result(); a <- z$a; b <- z$b; x <- data.frame(Day=a$Day, Intervention=a[[column]], Reference=stats::approx(b$Day,b[[column]],xout=a$Day,rule=1)$y); line_chart(x,c("Intervention","Reference"),c("Intervention","Reference"),ylab=label,percent_y=percent_y,threshold=threshold)}
  output$iplot <- renderPlotly(paired("Human_Prevalence","Human prevalence",TRUE))
  output$irplot <- renderPlotly(paired("Control_R0","Control R₀",threshold=1))
  output$iinc <- renderPlotly(paired("Daily_Incidence_per_1000","Episodes / 1,000 / day"))
  output$icomplot <- renderPlotly({x <- filter(d$intervention_comparison,Scenario %in% c("Combined_High","ITN_High","IRS_High","Treatment_High","LSM_High")); bar_chart(scenario_name(x$Scenario),x$Person_Day_Reduction_Percent/100,"Infectious person-day reduction",percentage=TRUE)})
  output$iuncplot <- renderPlotly({x <- d$intervention_threshold_uncertainty; bar_chart(scenario_name(x$Scenario),x$Fraction_Below_Threshold,"Fraction of parameter samples",ifelse(x$Scenario=="No_Intervention",muted,teal),percentage=TRUE)})
  output$validationplot <- renderPlotly(bar_chart(pretty_name(d$validation_summary$Stage),d$validation_summary$Passed_Checks,"Passed numerical checks"))
  tables <- c(spglobal="spatial_global",spnotes="spatial_interpretation",surveyperf="survey_performance",selected="selected_performance",decisions="model_decisions",predtable="monthly_predictions",intervals="interval_evaluation",tsens="transmission_sensitivity",icomparison="intervention_comparison",ithreshold="intervention_coverage_thresholds",iuncertainty="intervention_threshold_uncertainty",iseasonal="intervention_seasonal_comparison",itiming="intervention_implementation_comparison",quality="data_quality_register",validation="validation_summary",disclaimers="application_disclaimers")
  for(id in names(tables)) local({key <- id; dataset <- tables[[id]]; output[[key]] <- renderDT(dt(d[[dataset]]))})
}
shinyApp(ui, server)

)---"

## 2.2. Parse and Preflight UI ----
# Check the candidate before replacing the existing application.
invisible(parse(text = app_source))
app_path <- file.path(app_dir, "app.R")
candidate_path <- tempfile(pattern = "app_v3_candidate_", tmpdir = app_dir, fileext = ".R")
writeLines(enc2utf8(app_source), candidate_path, useBytes = TRUE)
preflight_application <- function(path, app_dir) {
  previous_wd <- getwd()
  on.exit(setwd(previous_wd), add = TRUE)
  setwd(app_dir)
  candidate_env <- new.env(parent = globalenv())
  source(path, local = candidate_env, encoding = "UTF-8")
  rendered <- htmltools::renderTags(candidate_env$ui)
  html <- as.character(rendered$html)
  if (!nzchar(html) || !grepl("v3.0", html, fixed = TRUE) || !grepl("overview-page", html, fixed = TRUE)) stop("Version 3.0 UI preflight did not render the expected interface.")
  invisible(TRUE)
}
preflight_result <- tryCatch(preflight_application(candidate_path, app_dir), error = function(e) e)
if (inherits(preflight_result, "error")) {unlink(candidate_path); stop("Version 3.0 preflight failed; existing app.R has not been replaced. ", conditionMessage(preflight_result), call. = FALSE)}
cat("Startup checks passed: asset checksums, application parsing, data contracts and UI rendering.\n")

## 2.3. Preserve Previous Version ----
if (file.exists(app_path)) {
  backup_dir <- here::here("outputs", "app_backups")
  dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
  backup_path <- tempfile(pattern = paste0("app_before_v3_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = backup_dir, fileext = ".R.bak")
  if (!file.copy(app_path, backup_path, overwrite = FALSE)) {unlink(candidate_path); stop("Could not back up existing app.R. No changes made.")}
  cat("Previous application backed up:", backup_path, "\n")
}
if (!file.copy(candidate_path, app_path, overwrite = TRUE) || !identical(unname(tools::md5sum(candidate_path)), unname(tools::md5sum(app_path)))) {
  if (exists("backup_path", inherits = FALSE) && file.exists(backup_path)) file.copy(backup_path, app_path, overwrite = TRUE)
  unlink(candidate_path)
  stop("Unable to install Version 3.0 app.R. Check file permissions.")
}
unlink(candidate_path)
stopifnot(any(grepl('app_version <- "3.0"', readLines(app_path, warn = FALSE, encoding = "UTF-8"), fixed = TRUE)))


# 3. Deployment Preparation ----
## 3.1. Explicit Allowlist ----
app_files <- c("app.R", "asset_manifest.csv", manifest$File)
stopifnot(length(app_files) == 38L, all(file.exists(file.path(app_dir, app_files))))
writeLines(app_files, file.path(app_dir, "deployment_allowlist.txt"))
cat("Version 3.0 application installed:", normalizePath(app_path, winslash = "/"), "\n")
cat("Application MD5:", unname(tools::md5sum(app_path)), "\n")
cat("Look for v3.0 beside Kenya Malaria Intelligence in the navigation bar.\n")
cat("Allowlisted files:", length(app_files), "\n")
cat("Publication approval: PENDING. Do not deploy until permissions are confirmed.\n")

## 3.2. Local Launch ----
options(shiny.fullstacktrace = TRUE)
if (isTRUE(getOption("kenya.launch.app", TRUE))) {
  cat("Launching verified Version 3.0 from: ", app_dir, "\n", sep = "")
  shiny::runApp(appDir = app_dir, host = "127.0.0.1", launch.browser = TRUE)
}
