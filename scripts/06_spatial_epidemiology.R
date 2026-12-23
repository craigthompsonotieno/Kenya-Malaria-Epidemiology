
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 06_spatial_epidemiology.R
# PURPOSE: Spatial Epidemiology and Geographical Analysis
# VERSION: 1.1
# ============================================================


# 1. Initialisation and Data Import ----
## 1.1. Libraries and Configuration ----
library(tidyverse)
library(sf)
library(spdep)
library(spatialreg)
library(survey)
library(here)
library(lubridate)
library(scales)
library(viridis)
library(patchwork)
spatial_start <- Sys.time()
set.seed(2026)
options(scipen = 999, survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
analytical_dir <- here("data/processed/analytical")
processed_spatial_dir <- here("data/processed/spatial")
survey_model_dir <- here("data/processed/survey")
spatial_table_dir <- here("outputs/tables/spatial")
spatial_figure_dir <- here("outputs/figures/spatial")
spatial_model_dir <- here("data/processed/spatial_analysis")
dir.create(spatial_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(spatial_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(spatial_model_dir, recursive = TRUE, showWarnings = FALSE)
permutations <- 999L
significance_level <- 0.05
minimum_sample_size <- 30L
analysis_crs <- 6933
display_crs <- 4326
reference_year <- 2025L
first_complete_year <- 2016L
primary_colour <- "#176B87"
secondary_colour <- "#C96A35"
cluster_colours <- c("High-High" = "#B2182B", "Low-Low" = "#2166AC", "High-Low" = "#EF8A62", "Low-High" = "#67A9CF", "Not significant" = "#E5E7EB", "Unavailable" = "#FFFFFF")
hotspot_colours <- c("Hotspot" = "#B2182B", "Coldspot" = "#2166AC", "Not significant" = "#E5E7EB", "Unavailable" = "#FFFFFF")
surveillance_caption <- "Source: supplied county-month malaria dataset. Exploratory results; surveillance provenance remains unverified."
survey_caption <- "Source: Kenya MIS 2020. Provisional survey-weighted estimates; not county-representative estimates."
saved_figures <- character()

## 1.2. Data Import and Validation ----
input_paths <- c(
  malaria_county_month = file.path(analytical_dir, "malaria_county_month.rds"),
  kenya_counties_clean = file.path(processed_spatial_dir, "kenya_counties_clean.rds"),
  kenya_national_clean = file.path(processed_spatial_dir, "kenya_national_clean.rds"),
  survey_risk_model_data = file.path(survey_model_dir, "survey_risk_model_data.rds"),
  kmis_cluster_environment = file.path(analytical_dir, "kmis_cluster_environment.rds"),
  kmis_cluster_spatial = file.path(processed_spatial_dir, "kmis_cluster_spatial.rds"),
  dhs_cluster_spatial = file.path(processed_spatial_dir, "dhs_cluster_spatial.rds")
)
if (any(!file.exists(input_paths))) stop("Missing input files: ", paste(input_paths[!file.exists(input_paths)], collapse = ", "))
malaria_county_month <- readRDS(input_paths[["malaria_county_month"]])
kenya_counties <- readRDS(input_paths[["kenya_counties_clean"]])
kenya_national <- readRDS(input_paths[["kenya_national_clean"]])
survey_risk_model_data <- readRDS(input_paths[["survey_risk_model_data"]])
kmis_cluster_environment <- readRDS(input_paths[["kmis_cluster_environment"]])
kmis_cluster_spatial <- readRDS(input_paths[["kmis_cluster_spatial"]])
dhs_cluster_spatial <- readRDS(input_paths[["dhs_cluster_spatial"]])
spatial_input_inventory <- tibble(Dataset = names(input_paths), Size_MB = round(file.info(input_paths)$size / 1024^2, 2), Available = file.exists(input_paths))
required_surveillance_variables <- c("county_id", "county", "date", "year", "month", "incidence_per_1000", "temperature", "precipitation", "ndvi", "itn_coverage", "elevation", "population_density", "transmission_state")
missing_surveillance_variables <- setdiff(required_surveillance_variables, names(malaria_county_month))
if (length(missing_surveillance_variables)) stop("Missing surveillance variables: ", paste(missing_surveillance_variables, collapse = ", "))
stopifnot(inherits(kenya_counties, "sf"), inherits(kenya_national, "sf"), "county_id" %in% names(kenya_counties))
malaria_county_month <- malaria_county_month %>% mutate(county_id = as.character(county_id), date = as.Date(date), year = as.integer(year), month = as.integer(month))
kenya_counties <- kenya_counties %>% mutate(county_id = as.character(county_id)) %>% arrange(county_id)
stopifnot(!anyNA(kenya_counties$county_id), !anyNA(malaria_county_month$county_id), !anyNA(malaria_county_month$date))
stopifnot(!anyDuplicated(kenya_counties$county_id), !anyDuplicated(malaria_county_month[c("county_id", "date")]))
stopifnot(nrow(kenya_counties) == 47L)
stopifnot(all(is.finite(malaria_county_month$incidence_per_1000)), all(malaria_county_month$incidence_per_1000 >= 0))
stopifnot(setequal(kenya_counties$county_id, malaria_county_month$county_id))
if (is.na(st_crs(kenya_counties))) stop("County coordinate reference system is missing.")
kenya_counties <- kenya_counties %>% st_make_valid() %>% st_transform(display_crs)
kenya_national <- kenya_national %>% st_make_valid() %>% st_transform(display_crs)
stopifnot(all(st_is_valid(kenya_counties)), !any(st_is_empty(kenya_counties)))
county_lookup <- malaria_county_month %>% distinct(county_id, county)
stopifnot(!anyDuplicated(county_lookup$county_id))
kenya_counties <- kenya_counties %>% select(county_id) %>% left_join(county_lookup, by = "county_id", relationship = "one-to-one") %>% arrange(county_id)
kenya_counties_projected <- st_transform(kenya_counties, analysis_crs)
county_points <- st_point_on_surface(st_geometry(kenya_counties_projected))
county_coordinates <- st_coordinates(county_points)
rownames(county_coordinates) <- kenya_counties$county_id
county_order <- kenya_counties$county_id
print(spatial_input_inventory, n = Inf)

## 1.3. Analytical, Visualisation and Export Functions ----
numeric_scalar <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_real_)
  result <- suppressWarnings(as.numeric(x))
  if (length(result) != 1L) stop("Expected a single numeric value.")
  if (!is.finite(result)) return(NA_real_)
  result
}
safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}
safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}
safe_cor <- function(x, y, method = "spearman") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L || n_distinct(x[valid]) < 2L || n_distinct(y[valid]) < 2L) return(NA_real_)
  suppressWarnings(cor(x[valid], y[valid], method = method))
}
normalise_cluster <- function(x) {
  x <- str_trim(as.character(x))
  x[x == ""] <- NA_character_
  str_replace(x, "^0+(?=[0-9])", "")
}
align_counties <- function(data) {
  stopifnot("county_id" %in% names(data), !anyDuplicated(data$county_id), setequal(data$county_id, county_order))
  result <- data[match(county_order, data$county_id), , drop = FALSE]
  stopifnot(identical(as.character(result$county_id), county_order))
  result
}
prepare_csv_table <- function(data, table_name = "Unknown table") {
  if (inherits(data, "sf")) data <- st_drop_geometry(data)
  data <- as_tibble(data)
  if (ncol(data) == 0L) return(tibble(Status = "No available estimates"))
  for (column_name in names(data)) {
    column <- data[[column_name]]
    if (is.matrix(column) || is.array(column)) {
      if (length(dim(column)) == 2L && ncol(column) == 1L) {
        data[[column_name]] <- as.vector(column)
      } else {
        stop("Unexpected multidimensional column in ", table_name, ": ", column_name)
      }
    } else if (is.list(column) && !inherits(column, "POSIXlt")) {
      if (all(lengths(column) <= 1L) && all(vapply(column, function(x) is.null(x) || is.atomic(x), logical(1)))) {
        data[[column_name]] <- vctrs::list_unchop(column)
      } else {
        stop("Unexpected list column in ", table_name, ": ", column_name)
      }
    }
  }
  invalid_columns <- names(data)[vapply(data, function(x) is.matrix(x) || is.array(x) || is.list(x), logical(1))]
  if (length(invalid_columns)) stop("Unsupported CSV columns in ", table_name, ": ", paste(invalid_columns, collapse = ", "))
  data
}
safe_write_csv <- function(data, output_file, table_name = basename(output_file)) {
  data <- prepare_csv_table(data, table_name)
  write_csv(data, output_file, na = "")
  invisible(output_file)
}
theme_spatial <- function(base_size = 12) {
  theme_minimal(base_size = base_size) + theme(plot.title = element_text(face = "bold", colour = "#17324D", size = base_size + 3), plot.subtitle = element_text(colour = "#52616B"), plot.caption = element_text(hjust = 0, size = base_size - 2, colour = "#52616B"), plot.title.position = "plot", plot.caption.position = "plot", panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"), axis.title = element_text(face = "bold"), plot.margin = margin(15, 15, 15, 15))
}
theme_map <- function(base_size = 12) {
  theme_spatial(base_size) + theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(), legend.position = "right")
}
save_spatial_plot <- function(plot, filename, width = 10, height = 7) {
  output_file <- file.path(spatial_figure_dir, paste0(filename, ".png"))
  ggsave(output_file, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  saved_figures <<- unique(c(saved_figures, output_file))
  invisible(plot)
}
continuous_map <- function(data, variable, title, subtitle, legend_title, filename, option = "magma", direction = 1) {
  plot <- ggplot(data) + geom_sf(aes(fill = .data[[variable]]), colour = "white", linewidth = 0.25) + scale_fill_viridis_c(option = option, direction = direction, na.value = "grey90", name = legend_title) + labs(title = title, subtitle = subtitle, caption = surveillance_caption) + theme_map()
  save_spatial_plot(plot, filename, 10, 9)
}
categorical_map <- function(data, variable, colours, title, subtitle, filename) {
  plot <- ggplot(data) + geom_sf(aes(fill = .data[[variable]]), colour = "grey65", linewidth = 0.2) + scale_fill_manual(values = colours, drop = FALSE, na.value = "white", name = NULL) + labs(title = title, subtitle = subtitle, caption = surveillance_caption) + theme_map()
  save_spatial_plot(plot, filename, 11, 9)
}


# 2. Spatial Data Preparation and Neighbourhood Structure ----
## 2.1. County Geographical Characteristics ----
message("Preparing county geographical characteristics...")
county_centres_wgs84 <- st_coordinates(st_transform(county_points, display_crs))
county_geographical_summary <- kenya_counties %>% st_drop_geometry() %>% mutate(Area_Km2 = as.numeric(st_area(kenya_counties_projected)) / 1000000, Representative_Longitude = county_centres_wgs84[, 1], Representative_Latitude = county_centres_wgs84[, 2])
spatial_geometry_validation <- tibble(
  Dataset = c("Kenya national boundary", "Kenya county boundaries", "KMIS cluster locations", "DHS cluster locations"),
  Features = c(nrow(kenya_national), nrow(kenya_counties), nrow(kmis_cluster_spatial), nrow(dhs_cluster_spatial)),
  Valid_Geometries = c(sum(st_is_valid(kenya_national), na.rm = TRUE), sum(st_is_valid(kenya_counties), na.rm = TRUE), sum(st_is_valid(kmis_cluster_spatial), na.rm = TRUE), sum(st_is_valid(dhs_cluster_spatial), na.rm = TRUE)),
  Empty_Geometries = c(sum(st_is_empty(kenya_national)), sum(st_is_empty(kenya_counties)), sum(st_is_empty(kmis_cluster_spatial)), sum(st_is_empty(dhs_cluster_spatial))),
  CRS = c(st_crs(kenya_national)$input, st_crs(kenya_counties)$input, st_crs(kmis_cluster_spatial)$input, st_crs(dhs_cluster_spatial)$input)
)
county_data_coverage <- malaria_county_month %>% group_by(county_id, county) %>% summarise(Observations = n(), First_Date = min(date), Last_Date = max(date), Complete_Years = sum(table(year) == 12), Missing_Incidence = sum(is.na(incidence_per_1000)), .groups = "drop")
print(spatial_geometry_validation, width = Inf)

## 2.2. Spatial Neighbours and Weights ----
message("Constructing county neighbourhood structures...")
queen_neighbours <- poly2nb(kenya_counties_projected, queen = TRUE, row.names = county_order, snap = 10)
rook_neighbours <- poly2nb(kenya_counties_projected, queen = FALSE, row.names = county_order, snap = 10)
county_distance_matrix <- units::drop_units(st_distance(st_transform(county_points, display_crs)))
diag(county_distance_matrix) <- Inf
knn4_matrix <- matrix(0, nrow = length(county_order), ncol = length(county_order), dimnames = list(county_order, county_order))
for (i in seq_along(county_order)) {
  nearest_indices <- order(county_distance_matrix[i, ])[1:4]
  knn4_matrix[i, nearest_indices] <- 1
}
knn4_matrix <- pmax(knn4_matrix, t(knn4_matrix))
knn4_neighbours <- mat2listw(knn4_matrix, style = "B", zero.policy = TRUE)$neighbours
attr(knn4_neighbours, "region.id") <- county_order
neighbourhoods <- list(Queen = queen_neighbours, Rook = rook_neighbours, KNN4 = knn4_neighbours)
spatial_weights <- map(neighbourhoods, ~ nb2listw(.x, style = "W", zero.policy = TRUE))
queen_weights <- spatial_weights[["Queen"]]
rook_weights <- spatial_weights[["Rook"]]
knn4_weights <- spatial_weights[["KNN4"]]
neighbourhood_summary <- imap_dfr(neighbourhoods, function(neighbours, method) {
  counts <- card(neighbours)
  components <- n.comp.nb(neighbours)
  tibble(Method = method, Counties = length(neighbours), Total_Directed_Links = sum(counts), Mean_Neighbours = mean(counts), Minimum_Neighbours = min(counts), Maximum_Neighbours = max(counts), Isolated_Counties = sum(counts == 0), Connected_Components = components$nc, Symmetric = is.symmetric.nb(neighbours, force = TRUE))
})
county_neighbour_summary <- tibble(county_id = county_order, county = kenya_counties$county, Queen_Neighbours = card(queen_neighbours), Rook_Neighbours = card(rook_neighbours), KNN4_Neighbours = card(knn4_neighbours), Queen_Component = n.comp.nb(queen_neighbours)$comp.id)
neighbourhood_links <- imap_dfr(neighbourhoods, function(neighbours, method) {
  map_dfr(seq_along(neighbours), function(i) {
    indices <- neighbours[[i]]
    indices <- indices[indices > 0]
    tibble(Method = rep(method, length(indices)), County_ID = rep(county_order[i], length(indices)), County = rep(kenya_counties$county[i], length(indices)), Neighbour_ID = county_order[indices], Neighbour = kenya_counties$county[indices])
  })
})
spatial_weight_summary <- imap_dfr(spatial_weights, function(weights_object, method) {
  weight_matrix <- listw2mat(weights_object)
  tibble(Method = method, Weight_Style = weights_object$style, Nonzero_Weights = sum(weight_matrix > 0), Minimum_Row_Sum = min(rowSums(weight_matrix)), Maximum_Row_Sum = max(rowSums(weight_matrix)), Total_Weight = sum(weight_matrix))
})
primary_weight_method <- if (all(card(queen_neighbours) > 0) && n.comp.nb(queen_neighbours)$nc == 1L) "Queen" else "KNN4"
primary_neighbours <- neighbourhoods[[primary_weight_method]]
primary_weights <- spatial_weights[[primary_weight_method]]
if (primary_weight_method != "Queen") warning("Queen contiguity is disconnected or contains isolates. Symmetric KNN4 weights will be used.")
if (any(card(primary_neighbours) == 0) || n.comp.nb(primary_neighbours)$nc != 1L) stop("Primary neighbourhood is disconnected. Review the boundary and neighbourhood structures.")
print(neighbourhood_summary, width = Inf)
print(spatial_weight_summary, width = Inf)
message("Primary spatial weights: ", primary_weight_method)

## 2.3. Neighbourhood Visualisation ----
county_neighbour_spatial <- kenya_counties %>% left_join(county_neighbour_summary %>% select(-county), by = "county_id")
continuous_map(county_neighbour_spatial, "Queen_Neighbours", "County spatial connectivity", "Number of neighbouring counties under queen contiguity", "Neighbours", "01_county_neighbour_counts", "viridis")
make_neighbour_lines <- function(neighbours) {
  edges <- map_dfr(seq_along(neighbours), function(i) {
    indices <- neighbours[[i]]
    indices <- indices[indices > i]
    tibble(From = rep(i, length(indices)), To = indices)
  })
  geometries <- map(seq_len(nrow(edges)), function(i) st_linestring(county_coordinates[c(edges$From[i], edges$To[i]), , drop = FALSE]))
  st_sf(edges, geometry = st_sfc(geometries, crs = analysis_crs))
}
primary_neighbour_lines <- make_neighbour_lines(primary_neighbours)
plot_neighbour_network <- ggplot() + geom_sf(data = kenya_counties_projected, fill = "grey96", colour = "grey65", linewidth = 0.3) + geom_sf(data = primary_neighbour_lines, colour = primary_colour, linewidth = 0.45, alpha = 0.65) + geom_sf(data = county_points, colour = secondary_colour, size = 1.6) + labs(title = "County spatial neighbourhood network", subtitle = paste("Primary neighbourhood structure:", primary_weight_method), caption = "Lines represent analytical neighbourhood relationships, not roads or transport connections.") + theme_map()
save_spatial_plot(plot_neighbour_network, "02_spatial_neighbourhood_network", 10, 9)


# 3. Geographical Distribution of Malaria ----
## 3.1. County and Annual Incidence Summaries ----
message("Summarising county-level malaria incidence...")
complete_years <- malaria_county_month %>% group_by(county_id, year) %>% summarise(Months = n_distinct(month), Records = n(), .groups = "drop") %>% group_by(year) %>% summarise(Counties = n(), Complete_Counties = sum(Months == 12L & Records == 12L), .groups = "drop") %>% filter(Counties == 47L, Complete_Counties == 47L, year >= first_complete_year) %>% pull(year)
if (!length(complete_years)) stop("No complete calendar years are available.")
if (!reference_year %in% complete_years) reference_year <- max(complete_years)
surveillance_complete <- malaria_county_month %>% filter(year %in% complete_years)
state_numeric <- suppressWarnings(as.numeric(as.character(surveillance_complete$transmission_state)))
if (!all(state_numeric %in% 0:3)) {
  state_labels <- str_to_lower(str_squish(as.character(surveillance_complete$transmission_state)))
  state_numeric <- case_when(str_detect(state_labels, "^no|^low") ~ 0, str_detect(state_labels, "^moderate") ~ 1, str_detect(state_labels, "^high") ~ 2, str_detect(state_labels, "^epidemic") ~ 3, TRUE ~ NA_real_)
}
if (anyNA(state_numeric)) stop("Transmission state coding could not be verified.")
surveillance_complete$state_code <- state_numeric
county_spatial_summary <- surveillance_complete %>% group_by(county_id, county) %>% summarise(
  Observations = n(),
  Mean_Monthly_Incidence = safe_mean(incidence_per_1000),
  Median_Monthly_Incidence = median(incidence_per_1000, na.rm = TRUE),
  SD_Monthly_Incidence = safe_sd(incidence_per_1000),
  Minimum_Incidence = min(incidence_per_1000, na.rm = TRUE),
  Maximum_Incidence = max(incidence_per_1000, na.rm = TRUE),
  High_Transmission_Percentage = mean(state_code >= 2) * 100,
  Epidemic_Percentage = mean(state_code == 3) * 100,
  Mean_Temperature = safe_mean(temperature),
  Mean_Precipitation = safe_mean(precipitation),
  Mean_NDVI = safe_mean(ndvi),
  Mean_ITN_Coverage = safe_mean(itn_coverage),
  Mean_Elevation = safe_mean(elevation),
  Mean_Population_Density = safe_mean(population_density),
  .groups = "drop"
) %>% mutate(Incidence_CV = if_else(Mean_Monthly_Incidence > 0, SD_Monthly_Incidence / Mean_Monthly_Incidence * 100, NA_real_), Incidence_Rank = min_rank(desc(Mean_Monthly_Incidence)))
county_spatial_summary <- align_counties(county_spatial_summary)
county_annual_summary <- surveillance_complete %>% group_by(county_id, county, year) %>% summarise(
  Months = n(),
  Mean_Monthly_Incidence = safe_mean(incidence_per_1000),
  SD_Monthly_Incidence = safe_sd(incidence_per_1000),
  High_Transmission_Percentage = mean(state_code >= 2) * 100,
  Epidemic_Percentage = mean(state_code == 3) * 100,
  Mean_Temperature = safe_mean(temperature),
  Mean_Precipitation = safe_mean(precipitation),
  Mean_NDVI = safe_mean(ndvi),
  Mean_ITN_Coverage = safe_mean(itn_coverage),
  .groups = "drop"
) %>% group_by(year) %>% mutate(Incidence_Rank = min_rank(desc(Mean_Monthly_Incidence))) %>% ungroup()
county_incidence_change <- county_annual_summary %>% filter(year %in% c(min(complete_years), reference_year)) %>% select(county_id, county, year, Mean_Monthly_Incidence) %>% pivot_wider(names_from = year, values_from = Mean_Monthly_Incidence, names_prefix = "Year_")
baseline_column <- paste0("Year_", min(complete_years))
reference_column <- paste0("Year_", reference_year)
county_incidence_change <- county_incidence_change %>% mutate(Absolute_Change = .data[[reference_column]] - .data[[baseline_column]], Relative_Change_Percentage = if_else(.data[[baseline_column]] > 0, Absolute_Change / .data[[baseline_column]] * 100, NA_real_))
county_incidence_spatial <- kenya_counties %>% left_join(county_spatial_summary %>% select(-county), by = "county_id", relationship = "one-to-one")
county_annual_spatial <- kenya_counties %>% left_join(county_annual_summary %>% select(-county), by = "county_id", relationship = "one-to-many")
county_change_spatial <- kenya_counties %>% left_join(county_incidence_change %>% select(-county), by = "county_id", relationship = "one-to-one")
print(county_spatial_summary %>% arrange(Incidence_Rank) %>% select(county, Mean_Monthly_Incidence, High_Transmission_Percentage, Incidence_Rank), n = Inf)

## 3.2. Choropleth Maps and Temporal Comparisons ----
period_label <- paste0(min(complete_years), "-", max(complete_years))
continuous_map(county_incidence_spatial, "Mean_Monthly_Incidence", "Geographical distribution of malaria incidence", paste("Mean monthly incidence,", period_label), "Per 1,000", "03_mean_malaria_incidence")
continuous_map(county_incidence_spatial, "High_Transmission_Percentage", "Frequency of high malaria transmission", paste("Percentage of months classified as high or epidemic,", period_label), "Months (%)", "04_high_transmission_frequency")
continuous_map(county_incidence_spatial, "Epidemic_Percentage", "Frequency of epidemic transmission states", period_label, "Months (%)", "05_epidemic_frequency")
continuous_map(county_incidence_spatial, "Incidence_CV", "Temporal variability in county malaria incidence", period_label, "CV (%)", "06_incidence_variability", "viridis")
reference_spatial <- county_annual_spatial %>% filter(year == reference_year)
continuous_map(reference_spatial, "Mean_Monthly_Incidence", paste("County malaria incidence in", reference_year), "Mean monthly incidence", "Per 1,000", "07_reference_year_incidence")
plot_incidence_change <- ggplot(county_change_spatial) + geom_sf(aes(fill = Relative_Change_Percentage), colour = "white", linewidth = 0.25) + scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "Change (%)", na.value = "grey90") + labs(title = "Relative change in county malaria incidence", subtitle = paste(min(complete_years), "to", reference_year), caption = surveillance_caption) + theme_map()
save_spatial_plot(plot_incidence_change, "08_county_incidence_change", 10, 9)
selected_map_years <- sort(unique(c(min(complete_years), complete_years[ceiling(length(complete_years) / 3)], complete_years[ceiling(2 * length(complete_years) / 3)], reference_year)))
plot_annual_maps <- ggplot(county_annual_spatial %>% filter(year %in% selected_map_years)) + geom_sf(aes(fill = Mean_Monthly_Incidence), colour = "white", linewidth = 0.2) + scale_fill_viridis_c(option = "magma", name = "Per 1,000", limits = range(county_annual_summary$Mean_Monthly_Incidence, na.rm = TRUE)) + facet_wrap(~year, ncol = 2) + labs(title = "Changes in the geographical distribution of malaria", subtitle = "Selected complete calendar years; common colour scale", caption = surveillance_caption) + theme_map() + theme(legend.position = "bottom")
save_spatial_plot(plot_annual_maps, "09_annual_incidence_maps", 13, 12)
county_rank_plot_data <- county_spatial_summary %>% arrange(Mean_Monthly_Incidence) %>% mutate(county = factor(county, levels = county))
plot_county_ranking <- ggplot(county_rank_plot_data, aes(x = county, y = Mean_Monthly_Incidence, fill = Mean_Monthly_Incidence)) + geom_col(width = 0.75) + coord_flip() + scale_fill_viridis_c(option = "magma", guide = "none") + labs(title = "County ranking by mean malaria incidence", subtitle = period_label, x = NULL, y = "Mean monthly incidence per 1,000", caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_county_ranking, "10_county_incidence_ranking", 11, 14)


# 4. Global Spatial Autocorrelation ----
## 4.1. Global Moran's I and Geary's C ----
message("Estimating global spatial autocorrelation...")
global_spatial_test <- function(x, weights_object, method_name, variable_name, period_name) {
  x <- as.numeric(x)
  valid <- all(is.finite(x)) && n_distinct(x) > 1L && length(x) == length(weights_object$neighbours)
  empty_result <- tibble(Period = period_name, Variable = variable_name, Weights = method_name, Counties = length(x), Morans_I = NA_real_, Expected_I = NA_real_, Moran_Analytical_P = NA_real_, Moran_Permutation_P = NA_real_, Gearys_C = NA_real_, Geary_Permutation_P = NA_real_, Status = "Insufficient variation or invalid observations")
  if (!valid) return(empty_result)
  result <- tryCatch({
    moran_analytical <- moran.test(x, weights_object, alternative = "two.sided", randomisation = TRUE, zero.policy = TRUE)
    moran_permutation <- moran.mc(x, weights_object, nsim = permutations, alternative = "two.sided", zero.policy = TRUE)
    geary_permutation <- geary.mc(x, weights_object, nsim = permutations, alternative = "two.sided", zero.policy = TRUE)
    tibble(Period = period_name, Variable = variable_name, Weights = method_name, Counties = length(x), Morans_I = numeric_scalar(moran_analytical$estimate[1]), Expected_I = numeric_scalar(moran_analytical$estimate[2]), Moran_Analytical_P = numeric_scalar(moran_analytical$p.value), Moran_Permutation_P = numeric_scalar(moran_permutation$p.value), Gearys_C = numeric_scalar(geary_permutation$statistic), Geary_Permutation_P = numeric_scalar(geary_permutation$p.value), Status = "Estimated")
  }, error = function(e) {
    empty_result$Status <- conditionMessage(e)
    empty_result
  })
  result
}
global_analysis_variables <- c("Mean_Monthly_Incidence", "High_Transmission_Percentage", "Epidemic_Percentage", "Mean_Temperature", "Mean_Precipitation", "Mean_NDVI", "Mean_ITN_Coverage", "Mean_Elevation", "Mean_Population_Density")
global_spatial_results <- imap_dfr(spatial_weights, function(weights_object, method_name) {
  map_dfr(global_analysis_variables, function(variable_name) global_spatial_test(county_spatial_summary[[variable_name]], weights_object, method_name, variable_name, period_label))
}) %>% group_by(Weights) %>% mutate(Moran_Adjusted_P = p.adjust(Moran_Permutation_P, method = "BH"), Geary_Adjusted_P = p.adjust(Geary_Permutation_P, method = "BH")) %>% ungroup() %>% mutate(Spatial_Pattern = case_when(is.na(Moran_Adjusted_P) ~ "Unavailable", Moran_Adjusted_P >= significance_level ~ "Not significant", Morans_I > Expected_I ~ "Positive spatial autocorrelation", Morans_I < Expected_I ~ "Negative spatial autocorrelation", TRUE ~ "Not significant"))
global_incidence_sensitivity <- global_spatial_results %>% filter(Variable == "Mean_Monthly_Incidence")
print(global_incidence_sensitivity, width = Inf)

## 4.2. Annual Spatial Autocorrelation ----
annual_spatial_autocorrelation <- map_dfr(complete_years, function(current_year) {
  annual_data <- county_annual_summary %>% filter(year == current_year) %>% align_counties()
  imap_dfr(spatial_weights, function(weights_object, method_name) global_spatial_test(annual_data$Mean_Monthly_Incidence, weights_object, method_name, "Mean_Monthly_Incidence", as.character(current_year)))
}) %>% mutate(Year = as.integer(Period)) %>% group_by(Weights) %>% mutate(Moran_Adjusted_P = p.adjust(Moran_Permutation_P, method = "BH"), Geary_Adjusted_P = p.adjust(Geary_Permutation_P, method = "BH")) %>% ungroup()
annual_spatial_pattern <- annual_spatial_autocorrelation %>% filter(Weights == primary_weight_method) %>% mutate(Pattern = case_when(is.na(Moran_Adjusted_P) ~ "Unavailable", Moran_Adjusted_P >= significance_level ~ "Not significant", Morans_I > Expected_I ~ "Positive spatial autocorrelation", TRUE ~ "Negative spatial autocorrelation"))
plot_annual_moran <- ggplot(annual_spatial_autocorrelation, aes(x = Year, y = Morans_I, colour = Weights)) + geom_hline(yintercept = -1 / (nrow(kenya_counties) - 1), linetype = "dashed", colour = "grey50") + geom_line(linewidth = 0.9, na.rm = TRUE) + geom_point(size = 2.5, na.rm = TRUE) + scale_x_continuous(breaks = complete_years) + labs(title = "Annual spatial autocorrelation of malaria incidence", subtitle = "Sensitivity to alternative neighbourhood definitions", x = "Year", y = "Global Moran's I", colour = "Weights", caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_annual_moran, "11_annual_global_morans_i", 12, 7)
plot_annual_geary <- ggplot(annual_spatial_autocorrelation, aes(x = Year, y = Gearys_C, colour = Weights)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") + geom_line(linewidth = 0.9, na.rm = TRUE) + geom_point(size = 2.5, na.rm = TRUE) + scale_x_continuous(breaks = complete_years) + labs(title = "Annual Geary's C spatial autocorrelation", subtitle = "Comparison across spatial neighbourhood definitions", x = "Year", y = "Geary's C", colour = "Weights", caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_annual_geary, "12_annual_gearys_c", 12, 7)
print(annual_spatial_pattern, n = Inf, width = Inf)

## 4.3. Moran Scatterplot ----
standardised_incidence <- as.numeric(scale(county_spatial_summary$Mean_Monthly_Incidence))
lagged_incidence <- as.numeric(lag.listw(primary_weights, standardised_incidence, zero.policy = TRUE))
moran_scatter_data <- tibble(county_id = county_order, county = kenya_counties$county, Standardised_Incidence = standardised_incidence, Spatial_Lag = lagged_incidence) %>% mutate(Quadrant = case_when(Standardised_Incidence > 0 & Spatial_Lag > 0 ~ "High-High", Standardised_Incidence < 0 & Spatial_Lag < 0 ~ "Low-Low", Standardised_Incidence > 0 & Spatial_Lag < 0 ~ "High-Low", Standardised_Incidence < 0 & Spatial_Lag > 0 ~ "Low-High", TRUE ~ "Unavailable"))
plot_moran_scatter <- ggplot(moran_scatter_data, aes(x = Standardised_Incidence, y = Spatial_Lag)) + geom_hline(yintercept = 0, colour = "grey55", linetype = "dashed") + geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed") + geom_point(aes(colour = Quadrant), size = 3) + geom_smooth(method = "lm", formula = y ~ x + 0, se = FALSE, colour = "grey30", linewidth = 0.8) + scale_colour_manual(values = cluster_colours) + labs(title = "Moran scatterplot of county malaria incidence", subtitle = paste(period_label, "|", primary_weight_method, "weights"), x = "Standardised county incidence", y = "Spatially lagged standardised incidence", colour = "Quadrant", caption = "Quadrants indicate relative spatial patterns; statistical significance is assessed separately.") + theme_spatial()
save_spatial_plot(plot_moran_scatter, "13_moran_scatterplot", 10, 8)


# 5. Local Spatial Clustering and Hotspot Analysis ----
## 5.1. Local Moran's I Cluster Analysis ----
message("Estimating local spatial clusters...")
local_moran_analysis <- function(data, variable_name, period_name, weights_object, method_name) {
  data <- align_counties(data)
  x <- as.numeric(data[[variable_name]])
  empty_result <- tibble(county_id = county_order, county = kenya_counties$county, Period = period_name, Variable = variable_name, Weights = method_name, Observed_Value = x, Local_I = NA_real_, Expected_I = NA_real_, Z_Score = NA_real_, P_Value = NA_real_, Adjusted_P = NA_real_, Standardised_Value = NA_real_, Spatial_Lag = NA_real_, Quadrant = "Unavailable", LISA_Cluster = "Unavailable", Status = "Invalid observations or insufficient variation")
  if (!all(is.finite(x)) || n_distinct(x) < 2L) return(empty_result)
  local_result <- tryCatch(localmoran_perm(x, weights_object, nsim = permutations, alternative = "two.sided", zero.policy = TRUE, iseed = 2026), error = function(e) e)
  if (inherits(local_result, "error")) {
    empty_result$Status <- conditionMessage(local_result)
    return(empty_result)
  }
  p_column <- grep("^Pr.*Sim$", colnames(local_result), value = TRUE)
  if (!length(p_column)) {
    empty_result$Status <- "Permutation p-value column unavailable"
    return(empty_result)
  }
  p_values <- as.numeric(local_result[, p_column[1]])
  adjusted_p <- p.adjust(p_values, method = "BH")
  z <- as.numeric(scale(x))
  spatial_lag <- as.numeric(lag.listw(weights_object, z, zero.policy = TRUE))
  quadrants <- case_when(z > 0 & spatial_lag > 0 ~ "High-High", z < 0 & spatial_lag < 0 ~ "Low-Low", z > 0 & spatial_lag < 0 ~ "High-Low", z < 0 & spatial_lag > 0 ~ "Low-High", TRUE ~ "Unavailable")
  cluster <- case_when(card(weights_object$neighbours) == 0 ~ "Unavailable", !is.finite(adjusted_p) ~ "Unavailable", adjusted_p >= significance_level ~ "Not significant", TRUE ~ quadrants)
  tibble(county_id = county_order, county = kenya_counties$county, Period = period_name, Variable = variable_name, Weights = method_name, Observed_Value = x, Local_I = as.numeric(local_result[, "Ii"]), Expected_I = as.numeric(local_result[, "E.Ii"]), Z_Score = as.numeric(local_result[, "Z.Ii"]), P_Value = p_values, Adjusted_P = adjusted_p, Standardised_Value = z, Spatial_Lag = spatial_lag, Quadrant = quadrants, LISA_Cluster = cluster, Status = if_else(is.finite(adjusted_p), "Estimated", "Unavailable"))
}
lisa_overall_results <- local_moran_analysis(county_spatial_summary, "Mean_Monthly_Incidence", period_label, primary_weights, primary_weight_method)
lisa_high_transmission <- local_moran_analysis(county_spatial_summary, "High_Transmission_Percentage", period_label, primary_weights, primary_weight_method)
lisa_annual_results <- map_dfr(complete_years, function(current_year) {
  annual_data <- county_annual_summary %>% filter(year == current_year)
  local_moran_analysis(annual_data, "Mean_Monthly_Incidence", as.character(current_year), primary_weights, primary_weight_method)
}) %>% mutate(Year = as.integer(Period))
lisa_cluster_summary <- bind_rows(lisa_overall_results, lisa_high_transmission) %>% count(Variable, LISA_Cluster, name = "Counties") %>% group_by(Variable) %>% mutate(Percentage = Counties / sum(Counties) * 100) %>% ungroup()
lisa_annual_summary <- lisa_annual_results %>% count(Year, LISA_Cluster, name = "Counties") %>% group_by(Year) %>% mutate(Percentage = Counties / sum(Counties) * 100) %>% ungroup()
lisa_overall_spatial <- kenya_counties %>% left_join(lisa_overall_results %>% select(-county), by = "county_id", relationship = "one-to-one")
lisa_high_spatial <- kenya_counties %>% left_join(lisa_high_transmission %>% select(-county), by = "county_id", relationship = "one-to-one")
lisa_annual_spatial <- kenya_counties %>% left_join(lisa_annual_results %>% select(-county), by = "county_id", relationship = "one-to-many")
categorical_map(lisa_overall_spatial, "LISA_Cluster", cluster_colours, "Local spatial clusters of malaria incidence", paste(period_label, "| permutation tests with FDR correction"), "14_lisa_incidence_clusters")
categorical_map(lisa_high_spatial, "LISA_Cluster", cluster_colours, "Local clusters of high malaria transmission", "Benjamini-Hochberg adjusted significance at 5%", "15_lisa_high_transmission_clusters")
categorical_map(lisa_annual_spatial %>% filter(Year == reference_year), "LISA_Cluster", cluster_colours, paste("Local malaria incidence clusters in", reference_year), paste(primary_weight_method, "spatial weights"), "16_reference_year_lisa")
print(lisa_cluster_summary, n = Inf)

## 5.2. Getis-Ord Gi* Hotspot and Coldspot Analysis ----
message("Estimating Getis-Ord Gi-star hotspots...")
gi_neighbours <- include.self(primary_neighbours)
gi_weights <- nb2listw(gi_neighbours, style = "B", zero.policy = TRUE)
getis_ord_analysis <- function(data, variable_name, period_name) {
  data <- align_counties(data)
  x <- as.numeric(data[[variable_name]])
  empty_result <- tibble(county_id = county_order, county = kenya_counties$county, Period = period_name, Variable = variable_name, Observed_Value = x, Gi_Star_Z = NA_real_, P_Value = NA_real_, Adjusted_P = NA_real_, Hotspot_Class = "Unavailable", Status = "Invalid observations or insufficient variation")
  if (!all(is.finite(x)) || n_distinct(x) < 2L) return(empty_result)
  result <- tryCatch(localG_perm(x, gi_weights, nsim = permutations, zero.policy = TRUE, alternative = "two.sided", iseed = 2026, fix_i_in_Gstar_permutations = TRUE), error = function(e) e)
  if (inherits(result, "error")) {
    empty_result$Status <- conditionMessage(result)
    return(empty_result)
  }
  internals <- attr(result, "internals")
  if (is.null(internals)) {
    empty_result$Status <- "Permutation results unavailable"
    return(empty_result)
  }
  p_column <- grep("^Pr.*Sim$", colnames(internals), value = TRUE)
  if (!length(p_column)) {
    empty_result$Status <- "Permutation p-value column unavailable"
    return(empty_result)
  }
  z_scores <- as.numeric(result)
  p_values <- as.numeric(internals[, p_column[1]])
  adjusted_p <- p.adjust(p_values, method = "BH")
  hotspot_class <- case_when(!is.finite(adjusted_p) | !is.finite(z_scores) ~ "Unavailable", adjusted_p >= significance_level ~ "Not significant", z_scores > 0 ~ "Hotspot", z_scores < 0 ~ "Coldspot", TRUE ~ "Not significant")
  tibble(county_id = county_order, county = kenya_counties$county, Period = period_name, Variable = variable_name, Observed_Value = x, Gi_Star_Z = z_scores, P_Value = p_values, Adjusted_P = adjusted_p, Hotspot_Class = hotspot_class, Status = if_else(hotspot_class == "Unavailable", "Unavailable", "Estimated"))
}
gi_overall_results <- getis_ord_analysis(county_spatial_summary, "Mean_Monthly_Incidence", period_label)
gi_annual_results <- map_dfr(complete_years, function(current_year) {
  annual_data <- county_annual_summary %>% filter(year == current_year)
  getis_ord_analysis(annual_data, "Mean_Monthly_Incidence", as.character(current_year))
}) %>% mutate(Year = as.integer(Period))
gi_hotspot_summary <- gi_overall_results %>% count(Hotspot_Class, name = "Counties") %>% mutate(Percentage = Counties / sum(Counties) * 100)
gi_annual_summary <- gi_annual_results %>% count(Year, Hotspot_Class, name = "Counties") %>% group_by(Year) %>% mutate(Percentage = Counties / sum(Counties) * 100) %>% ungroup()
gi_overall_spatial <- kenya_counties %>% left_join(gi_overall_results %>% select(-county), by = "county_id", relationship = "one-to-one")
gi_annual_spatial <- kenya_counties %>% left_join(gi_annual_results %>% select(-county), by = "county_id", relationship = "one-to-many")
categorical_map(gi_overall_spatial, "Hotspot_Class", hotspot_colours, "Malaria incidence hotspots and coldspots", paste("Getis-Ord Gi-star,", period_label, "| FDR-adjusted significance"), "17_getis_ord_hotspots")
categorical_map(gi_annual_spatial %>% filter(Year == reference_year), "Hotspot_Class", hotspot_colours, paste("Malaria hotspots in", reference_year), "Permutation-based Getis-Ord Gi-star analysis", "18_reference_year_hotspots")
plot_gi_scores <- ggplot(gi_overall_spatial) + geom_sf(aes(fill = Gi_Star_Z), colour = "white", linewidth = 0.25) + scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "Gi* Z-score", na.value = "grey90") + labs(title = "Local concentration of malaria incidence", subtitle = "Getis-Ord Gi-star standardised statistics", caption = surveillance_caption) + theme_map()
save_spatial_plot(plot_gi_scores, "19_getis_ord_z_scores", 10, 9)
print(gi_hotspot_summary, n = Inf)

## 5.3. Hotspot Persistence and Spatial Transitions ----
message("Assessing the persistence of spatial clusters...")
hotspot_persistence <- gi_annual_results %>% group_by(county_id, county) %>% summarise(Total_Years = n(), Valid_Years = sum(Hotspot_Class != "Unavailable"), Hotspot_Years = sum(Hotspot_Class == "Hotspot"), Coldspot_Years = sum(Hotspot_Class == "Coldspot"), Not_Significant_Years = sum(Hotspot_Class == "Not significant"), .groups = "drop") %>% mutate(Hotspot_Persistence = if_else(Valid_Years > 0, Hotspot_Years / Valid_Years * 100, NA_real_), Coldspot_Persistence = if_else(Valid_Years > 0, Coldspot_Years / Valid_Years * 100, NA_real_), Persistence_Class = case_when(Valid_Years == 0 ~ "Unavailable", Hotspot_Persistence >= 70 ~ "Persistent hotspot", Coldspot_Persistence >= 70 ~ "Persistent coldspot", Hotspot_Years > 0 & Coldspot_Years > 0 ~ "Variable hotspot and coldspot", Hotspot_Years > 0 ~ "Intermittent hotspot", Coldspot_Years > 0 ~ "Intermittent coldspot", TRUE ~ "No significant clustering"))
lisa_persistence <- lisa_annual_results %>% group_by(county_id, county) %>% summarise(Valid_Years = sum(LISA_Cluster != "Unavailable"), High_High_Years = sum(LISA_Cluster == "High-High"), Low_Low_Years = sum(LISA_Cluster == "Low-Low"), High_Low_Years = sum(LISA_Cluster == "High-Low"), Low_High_Years = sum(LISA_Cluster == "Low-High"), .groups = "drop") %>% mutate(High_High_Persistence = if_else(Valid_Years > 0, High_High_Years / Valid_Years * 100, NA_real_), Low_Low_Persistence = if_else(Valid_Years > 0, Low_Low_Years / Valid_Years * 100, NA_real_))
hotspot_transition_records <- gi_annual_results %>% arrange(county_id, Year) %>% group_by(county_id) %>% mutate(Previous_Year = lag(Year), Previous_Class = lag(Hotspot_Class)) %>% ungroup() %>% filter(Year - Previous_Year == 1, Hotspot_Class != "Unavailable", Previous_Class != "Unavailable")
hotspot_transition_summary <- hotspot_transition_records %>% count(Previous_Class, Current_Class = Hotspot_Class, name = "Transitions") %>% group_by(Previous_Class) %>% mutate(Transition_Percentage = Transitions / sum(Transitions) * 100) %>% ungroup()
spatial_cluster_agreement <- lisa_annual_results %>% select(county_id, county, Year, LISA_Cluster) %>% left_join(gi_annual_results %>% select(county_id, Year, Hotspot_Class), by = c("county_id", "Year"), relationship = "one-to-one") %>% mutate(Agreement_Class = case_when(LISA_Cluster == "Unavailable" | Hotspot_Class == "Unavailable" ~ "Unavailable", LISA_Cluster == "High-High" & Hotspot_Class == "Hotspot" ~ "Concordant high cluster", LISA_Cluster == "Low-Low" & Hotspot_Class == "Coldspot" ~ "Concordant low cluster", LISA_Cluster == "Not significant" & Hotspot_Class == "Not significant" ~ "Neither significant", TRUE ~ "Different classifications"))
spatial_agreement_summary <- spatial_cluster_agreement %>% count(Year, Agreement_Class, name = "Counties") %>% group_by(Year) %>% mutate(Percentage = Counties / sum(Counties) * 100) %>% ungroup()
hotspot_persistence_spatial <- kenya_counties %>% left_join(hotspot_persistence %>% select(-county), by = "county_id", relationship = "one-to-one")
continuous_map(hotspot_persistence_spatial, "Hotspot_Persistence", "Persistence of malaria hotspots", "Percentage of valid annual analyses identifying a significant hotspot", "Years (%)", "20_hotspot_persistence", "magma")
continuous_map(hotspot_persistence_spatial, "Coldspot_Persistence", "Persistence of malaria coldspots", "Percentage of valid annual analyses identifying a significant coldspot", "Years (%)", "21_coldspot_persistence", "viridis")
persistence_colours <- c("Persistent hotspot" = "#B2182B", "Persistent coldspot" = "#2166AC", "Intermittent hotspot" = "#EF8A62", "Intermittent coldspot" = "#67A9CF", "Variable hotspot and coldspot" = "#8073AC", "No significant clustering" = "#E5E7EB", "Unavailable" = "#FFFFFF")
categorical_map(hotspot_persistence_spatial, "Persistence_Class", persistence_colours, "Long-term spatial malaria classifications", "Persistent clusters identified in at least 70% of valid annual analyses", "22_persistent_cluster_classification")
plot_hotspot_timeline <- ggplot(gi_annual_results, aes(x = Year, y = reorder(county, Observed_Value, FUN = mean), fill = Hotspot_Class)) + geom_tile(colour = "white", linewidth = 0.15) + scale_fill_manual(values = hotspot_colours) + scale_x_continuous(breaks = complete_years) + labs(title = "Annual malaria hotspot classifications", subtitle = "County-level spatial clustering over time", x = "Year", y = NULL, fill = NULL, caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_hotspot_timeline, "23_hotspot_timeline", 13, 14)
plot_annual_lisa <- ggplot(lisa_annual_summary, aes(x = Year, y = Counties, fill = LISA_Cluster)) + geom_col(width = 0.8) + scale_fill_manual(values = cluster_colours) + scale_x_continuous(breaks = complete_years) + labs(title = "Annual distribution of local spatial clusters", subtitle = "FDR-adjusted Local Moran classifications", x = "Year", y = "Number of counties", fill = NULL, caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_annual_lisa, "24_annual_lisa_distribution", 12, 7)
if (nrow(hotspot_transition_summary) > 0) {
  plot_hotspot_transitions <- ggplot(hotspot_transition_summary, aes(x = Current_Class, y = Previous_Class, fill = Transition_Percentage)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.1f%%", Transition_Percentage)), size = 4) + scale_fill_viridis_c(option = "viridis", direction = -1, name = "Transition (%)") + labs(title = "Transitions between spatial hotspot classifications", subtitle = "Consecutive complete calendar years", x = "Current classification", y = "Previous classification", caption = "Descriptive transitions; not estimated malaria transmission probabilities.") + theme_spatial()
  save_spatial_plot(plot_hotspot_transitions, "25_hotspot_transition_matrix", 10, 8)
}
print(hotspot_persistence %>% arrange(desc(Hotspot_Persistence)), n = Inf)


# 6. Survey Geography and Environmental Associations ----
## 6.1. Survey Geographical Coverage and Weighted Estimates ----
message("Reviewing survey geographical coverage...")
survey_geography_inventory <- tibble(
  Survey = c("KMIS 2020", "DHS 2022"),
  GPS_Features = c(nrow(kmis_cluster_spatial), nrow(dhs_cluster_spatial)),
  Valid_Geometries = c(sum(st_is_valid(kmis_cluster_spatial), na.rm = TRUE), sum(st_is_valid(dhs_cluster_spatial), na.rm = TRUE)),
  Empty_Geometries = c(sum(st_is_empty(kmis_cluster_spatial)), sum(st_is_empty(dhs_cluster_spatial))),
  Public_Point_Maps = FALSE
)
required_survey_variables <- c("cluster_id", "survey_weight", "survey_psu", "survey_stratum", "candidate_eligible", "malaria_microscopy", "malaria_rdt", "survey_region", "endemicity_zone")
missing_survey_variables <- setdiff(required_survey_variables, names(survey_risk_model_data))
if (length(missing_survey_variables)) stop("Missing survey modelling variables: ", paste(missing_survey_variables, collapse = ", "))
survey_risk_model_data <- survey_risk_model_data %>% mutate(cluster_id = normalise_cluster(cluster_id))
stopifnot(all(is.finite(survey_risk_model_data$survey_weight)), all(survey_risk_model_data$survey_weight > 0), !anyNA(survey_risk_model_data$survey_psu), !anyNA(survey_risk_model_data$survey_stratum))
kmis_spatial_design <- svydesign(ids = ~survey_psu, strata = ~survey_stratum, weights = ~survey_weight, data = survey_risk_model_data, nest = TRUE)
kmis_spatial_design <- subset(kmis_spatial_design, candidate_eligible %in% TRUE)
survey_geographical_estimate <- function(design, outcome, group_variable, group_value) {
  keep <- !is.na(design$variables[[group_variable]]) & as.character(design$variables[[group_variable]]) == group_value & design$variables[[outcome]] %in% c(0, 1)
  domain <- design[keep, ]
  n <- nrow(domain$variables)
  clusters <- n_distinct(domain$variables$cluster_id)
  empty_result <- tibble(Group_Variable = group_variable, Group = group_value, Outcome = outcome, Unweighted_N = n, Clusters = clusters, Estimate = NA_real_, SE = NA_real_, Lower_CI = NA_real_, Upper_CI = NA_real_, Design_DF = NA_real_, Status = "Insufficient observations")
  if (n < minimum_sample_size || clusters < 2L) return(empty_result)
  estimate <- tryCatch(svymean(reformulate(outcome), domain, na.rm = TRUE), error = function(e) e)
  if (inherits(estimate, "error")) {
    empty_result$Status <- conditionMessage(estimate)
    return(empty_result)
  }
  p <- numeric_scalar(coef(estimate))
  se <- numeric_scalar(SE(estimate))
  df <- numeric_scalar(degf(domain))
  ci <- c(NA_real_, NA_real_)
  if (is.finite(p) && p > 0 && p < 1 && is.finite(df) && df > 0) ci <- tryCatch(as.numeric(confint(svyciprop(reformulate(outcome), domain, method = "logit", df = df))), error = function(e) c(NA_real_, NA_real_))
  status <- case_when(!is.finite(p) ~ "Estimate unavailable", !is.finite(df) | df <= 0 ~ "Insufficient design degrees of freedom", p %in% c(0, 1) ~ "Boundary estimate", !all(is.finite(ci)) ~ "Confidence interval unavailable", !is.finite(se) ~ "Standard error unavailable", se / p > 0.30 ~ "High relative standard error", TRUE ~ "Review acceptable")
  tibble(Group_Variable = group_variable, Group = group_value, Outcome = outcome, Unweighted_N = n, Clusters = clusters, Estimate = p, SE = se, Lower_CI = ci[1], Upper_CI = ci[2], Design_DF = df, Status = status)
}
survey_geographical_groups <- c("survey_region", "endemicity_zone")
survey_diagnostic_outcomes <- c("malaria_microscopy", "malaria_rdt")
survey_geographical_estimates <- map_dfr(survey_geographical_groups, function(group_variable) {
  groups <- sort(unique(na.omit(as.character(kmis_spatial_design$variables[[group_variable]]))))
  map_dfr(survey_diagnostic_outcomes, function(outcome) map_dfr(groups, ~ survey_geographical_estimate(kmis_spatial_design, outcome, group_variable, .x)))
}) %>% mutate(Estimate_Percentage = Estimate * 100, Lower_CI_Percentage = Lower_CI * 100, Upper_CI_Percentage = Upper_CI * 100, Diagnostic = recode(Outcome, malaria_microscopy = "Microscopy", malaria_rdt = "RDT"))
survey_geographical_coverage <- map_dfr(survey_geographical_groups, function(group_variable) {
  kmis_spatial_design$variables %>% group_by(Group = as.character(.data[[group_variable]])) %>% summarise(Eligible_Children = n(), Clusters = n_distinct(cluster_id), Valid_Microscopy = sum(malaria_microscopy %in% c(0, 1)), Valid_RDT = sum(malaria_rdt %in% c(0, 1)), .groups = "drop") %>% mutate(Group_Variable = group_variable, .before = 1)
})
for (group_variable in survey_geographical_groups) {
  plot_data <- survey_geographical_estimates %>% filter(Group_Variable == group_variable, is.finite(Estimate))
  if (nrow(plot_data) > 0) {
    plot_survey_geography <- ggplot(plot_data, aes(x = Group, y = Estimate, colour = Diagnostic)) + geom_point(position = position_dodge(width = 0.45), size = 3) + geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), position = position_dodge(width = 0.45), width = 0.15, na.rm = TRUE) + coord_flip() + scale_y_continuous(labels = label_percent(), limits = c(0, NA)) + scale_colour_manual(values = c("Microscopy" = primary_colour, "RDT" = secondary_colour)) + labs(title = paste("Malaria positivity by", str_replace_all(group_variable, "_", " ")), subtitle = "Survey-weighted estimates with 95% confidence intervals where available", x = NULL, y = "Weighted malaria positivity", colour = NULL, caption = survey_caption) + theme_spatial()
    save_spatial_plot(plot_survey_geography, paste0("26_survey_", group_variable), 11, 8)
  }
}
print(survey_geographical_estimates, n = Inf, width = Inf)

## 6.2. Environmental Spatial Associations ----
message("Assessing environmental and geographical associations...")
environmental_variables <- c("Mean_Temperature", "Mean_Precipitation", "Mean_NDVI", "Mean_ITN_Coverage", "Mean_Elevation", "Mean_Population_Density")
county_environmental_associations <- map_dfr(environmental_variables, function(variable) {
  x <- county_spatial_summary[[variable]]
  y <- county_spatial_summary$Mean_Monthly_Incidence
  valid <- is.finite(x) & is.finite(y)
  tibble(Variable = variable, Counties = sum(valid), Pearson_Correlation = safe_cor(x, y, "pearson"), Spearman_Correlation = safe_cor(x, y, "spearman"), Interpretation = "Descriptive county-level association; spatial dependence not adjusted")
}) %>% arrange(desc(abs(Spearman_Correlation)))
environmental_correlation_matrix <- cor(county_spatial_summary %>% select(all_of(c("Mean_Monthly_Incidence", environmental_variables))), use = "pairwise.complete.obs", method = "spearman")
environmental_correlation_table <- as.data.frame(as.table(environmental_correlation_matrix)) %>% as_tibble() %>% rename(Variable_1 = Var1, Variable_2 = Var2, Spearman_Correlation = Freq) %>% mutate(across(c(Variable_1, Variable_2), as.character))
environmental_spatial_results <- global_spatial_results %>% filter(Variable %in% environmental_variables)
spatial_lag_associations <- map_dfr(environmental_variables, function(variable) {
  x <- county_spatial_summary[[variable]]
  y <- county_spatial_summary$Mean_Monthly_Incidence
  lag_x <- if (all(is.finite(x))) as.numeric(lag.listw(primary_weights, x, zero.policy = TRUE)) else rep(NA_real_, length(x))
  tibble(Variable = variable, Local_Spearman_Correlation = safe_cor(y, x), Spatial_Lag_Spearman_Correlation = safe_cor(y, lag_x), Counties = sum(is.finite(y) & is.finite(lag_x)), Weights = primary_weight_method, Interpretation = "Exploratory association with neighbouring county characteristics")
})
environmental_map_labels <- c(Mean_Temperature = "Mean temperature", Mean_Precipitation = "Mean monthly precipitation", Mean_NDVI = "Mean NDVI", Mean_ITN_Coverage = "Mean ITN coverage", Mean_Elevation = "Mean elevation", Mean_Population_Density = "Mean population density")
environmental_map_units <- c(Mean_Temperature = "Degrees C", Mean_Precipitation = "mm", Mean_NDVI = "NDVI", Mean_ITN_Coverage = "Proportion", Mean_Elevation = "Metres", Mean_Population_Density = "Persons/km2")
for (variable in environmental_variables) {
  continuous_map(county_incidence_spatial, variable, paste("Geographical distribution of", str_to_lower(environmental_map_labels[[variable]])), period_label, environmental_map_units[[variable]], paste0("27_", str_to_lower(variable)), "viridis")
}
plot_environmental_correlations <- ggplot(environmental_correlation_table, aes(x = Variable_1, y = Variable_2, fill = Spearman_Correlation)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", Spearman_Correlation)), size = 3.3) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Spearman rho") + labs(title = "County-level environmental correlation matrix", subtitle = "Complete-year county averages", x = NULL, y = NULL, caption = "Descriptive correlations; spatial confounding and data provenance require further investigation.") + theme_spatial() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_spatial_plot(plot_environmental_correlations, "28_environmental_correlation_matrix", 13, 10)
environmental_scatter_data <- county_spatial_summary %>% select(county, Mean_Monthly_Incidence, all_of(environmental_variables)) %>% pivot_longer(all_of(environmental_variables), names_to = "Variable", values_to = "Environmental_Value")
plot_environmental_scatter <- ggplot(environmental_scatter_data, aes(x = Environmental_Value, y = Mean_Monthly_Incidence)) + geom_point(colour = primary_colour, size = 2, alpha = 0.75) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = secondary_colour, linewidth = 0.7) + facet_wrap(~Variable, scales = "free_x", ncol = 2) + labs(title = "County malaria incidence and environmental characteristics", subtitle = "Exploratory associations between county averages", x = "Environmental characteristic", y = "Mean monthly incidence per 1,000", caption = surveillance_caption) + theme_spatial()
save_spatial_plot(plot_environmental_scatter, "29_environmental_scatterplots", 13, 12)
print(county_environmental_associations, n = Inf)
print(spatial_lag_associations, n = Inf)

## 6.3. Spatial Residual Diagnostics and Modelling Readiness ----
message("Assessing residual spatial dependence...")
diagnostic_model_formulas <- list(
  Intercept_Only = Mean_Monthly_Incidence ~ 1,
  Climate = Mean_Monthly_Incidence ~ Mean_Temperature + Mean_Precipitation + Mean_NDVI,
  Environment = Mean_Monthly_Incidence ~ Mean_Temperature + Mean_Precipitation + Mean_NDVI + Mean_Elevation + Mean_Population_Density,
  Environment_ITN = Mean_Monthly_Incidence ~ Mean_Temperature + Mean_Precipitation + Mean_NDVI + Mean_Elevation + Mean_Population_Density + Mean_ITN_Coverage
)
diagnostic_models <- imap(diagnostic_model_formulas, function(formula, model_name) {
  tryCatch(lm(formula, data = county_spatial_summary, na.action = na.fail), error = function(e) e)
})
diagnostic_model_summary <- imap_dfr(diagnostic_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Observations = NA_integer_, R_Squared = NA_real_, Adjusted_R_Squared = NA_real_, AIC = NA_real_, Rank = NA_integer_, Coefficients = NA_integer_, Status = conditionMessage(model)))
  tibble(Model = model_name, Observations = nobs(model), R_Squared = numeric_scalar(summary(model)$r.squared), Adjusted_R_Squared = numeric_scalar(summary(model)$adj.r.squared), AIC = numeric_scalar(AIC(model)), Rank = model$rank, Coefficients = length(coef(model)), Status = if_else(model$rank < length(coef(model)), "Rank deficient", "Exploratory diagnostic model"))
})
residual_spatial_results <- imap_dfr(diagnostic_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble(Model = model_name, Weights = primary_weight_method, Residual_Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(model)))
  test <- tryCatch(lm.morantest(model, primary_weights, alternative = "two.sided", zero.policy = TRUE), error = function(e) e)
  if (inherits(test, "error")) return(tibble(Model = model_name, Weights = primary_weight_method, Residual_Morans_I = NA_real_, P_Value = NA_real_, Status = conditionMessage(test)))
  moran_statistic <- numeric_scalar(test$estimate[1])
  p_value <- numeric_scalar(test$p.value)
  tibble(Model = model_name, Weights = primary_weight_method, Residual_Morans_I = moran_statistic, P_Value = p_value, Status = if_else(is.finite(moran_statistic) & is.finite(p_value), "Estimated", "Unavailable"))
}) %>% mutate(Residual_Morans_I = as.numeric(Residual_Morans_I), P_Value = as.numeric(P_Value), Adjusted_P = p.adjust(P_Value, method = "BH"), Residual_Spatial_Dependence = case_when(is.na(Adjusted_P) ~ "Unavailable", Adjusted_P < significance_level ~ "Evidence of residual spatial dependence", TRUE ~ "No significant residual spatial dependence"))
stopifnot(is.numeric(residual_spatial_results$P_Value), is.null(dim(residual_spatial_results$P_Value)), !is.list(residual_spatial_results$P_Value))
diagnostic_residual_data <- imap_dfr(diagnostic_models, function(model, model_name) {
  if (inherits(model, "error")) return(tibble())
  tibble(county_id = county_order, county = kenya_counties$county, Model = model_name, Observed = county_spatial_summary$Mean_Monthly_Incidence, Fitted = as.numeric(fitted(model)), Residual = as.numeric(residuals(model)))
})
if (nrow(diagnostic_residual_data) > 0) {
  residual_spatial <- kenya_counties %>% left_join(diagnostic_residual_data %>% select(-county), by = "county_id", relationship = "one-to-many")
  residual_plot_data <- residual_spatial %>% filter(Model != "Intercept_Only")
  if (nrow(residual_plot_data) > 0) {
    plot_residual_maps <- ggplot(residual_plot_data) + geom_sf(aes(fill = Residual), colour = "white", linewidth = 0.2) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Residual") + facet_wrap(~Model, ncol = 2) + labs(title = "Spatial distribution of exploratory model residuals", subtitle = "Observed minus fitted county-average incidence", caption = "Diagnostic models only; not validated predictive or causal models.") + theme_map() + theme(legend.position = "bottom")
    save_spatial_plot(plot_residual_maps, "30_spatial_model_residuals", 13, 11)
  }
}
print(diagnostic_model_summary, width = Inf)
print(residual_spatial_results, width = Inf)


# 7. Validation, Export and Execution Summary ----
## 7.1. Spatial Validation and Methodological Review ----
message("Validating spatial analytical outputs...")
valid_probability_vector <- function(x) {
  is.numeric(x) && is.null(dim(x)) && any(is.finite(x)) && all(x[is.finite(x)] >= 0 & x[is.finite(x)] <= 1)
}
spatial_validation_checks <- tibble(
  Check = c(
    "County boundaries contain 47 unique counties",
    "All county geometries are valid",
    "No empty county geometries",
    "County identifiers match surveillance data",
    "County ordering matches spatial weights",
    "No isolated counties in primary neighbourhood",
    "Primary neighbourhood is connected",
    "All complete years contain 47 counties",
    "Annual LISA results contain expected records",
    "Annual Gi-star results contain expected records",
    "LISA adjusted p-values within zero to one",
    "Gi-star adjusted p-values within zero to one",
    "Hotspot persistence within zero to 100",
    "Survey geographical estimates within zero to one",
    "Residual Moran p-values are numeric vectors",
    "Residual Moran p-values within zero to one"
  ),
  Passed = c(
    nrow(kenya_counties) == 47L && !anyDuplicated(kenya_counties$county_id),
    all(st_is_valid(kenya_counties)),
    !any(st_is_empty(kenya_counties)),
    setequal(kenya_counties$county_id, malaria_county_month$county_id),
    identical(county_order, county_spatial_summary$county_id) && identical(as.character(attr(primary_neighbours, "region.id")), county_order),
    all(card(primary_neighbours) > 0),
    n.comp.nb(primary_neighbours)$nc == 1L,
    all(table(county_annual_summary$year) == 47L),
    nrow(lisa_annual_results) == 47L * length(complete_years),
    nrow(gi_annual_results) == 47L * length(complete_years),
    valid_probability_vector(lisa_annual_results$Adjusted_P),
    valid_probability_vector(gi_annual_results$Adjusted_P),
    any(is.finite(hotspot_persistence$Hotspot_Persistence)) && all(hotspot_persistence$Hotspot_Persistence >= 0 & hotspot_persistence$Hotspot_Persistence <= 100, na.rm = TRUE),
    valid_probability_vector(survey_geographical_estimates$Estimate),
    is.numeric(residual_spatial_results$P_Value) && is.null(dim(residual_spatial_results$P_Value)),
    valid_probability_vector(residual_spatial_results$P_Value)
  )
) %>% mutate(Status = if_else(Passed, "Pass", "Review required"))
spatial_estimation_status <- tibble(
  Component = c("Global spatial autocorrelation", "Annual spatial autocorrelation", "Overall LISA", "Annual LISA", "Overall Gi-star", "Annual Gi-star", "Survey geographical estimates", "Residual spatial diagnostics"),
  Total_Results = c(nrow(global_spatial_results), nrow(annual_spatial_autocorrelation), nrow(lisa_overall_results), nrow(lisa_annual_results), nrow(gi_overall_results), nrow(gi_annual_results), nrow(survey_geographical_estimates), nrow(residual_spatial_results)),
  Available_Results = c(sum(is.finite(global_spatial_results$Morans_I) & is.finite(global_spatial_results$Gearys_C)), sum(is.finite(annual_spatial_autocorrelation$Morans_I) & is.finite(annual_spatial_autocorrelation$Gearys_C)), sum(is.finite(lisa_overall_results$Adjusted_P)), sum(is.finite(lisa_annual_results$Adjusted_P)), sum(is.finite(gi_overall_results$Adjusted_P)), sum(is.finite(gi_annual_results$Adjusted_P)), sum(is.finite(survey_geographical_estimates$Estimate)), sum(is.finite(residual_spatial_results$P_Value)))
) %>% mutate(Unavailable_Results = Total_Results - Available_Results, Status = case_when(Available_Results == 0 ~ "Estimation failed or unavailable", Unavailable_Results > 0 ~ "Partial results; review required", TRUE ~ "Results available"))
spatial_methodological_notes <- tribble(
  ~Component, ~Method, ~Limitation,
  "County boundaries", "Validated administrative level one geometries", "Boundary accuracy depends on the supplied geographical source",
  "Coordinate reference system", "EPSG 6933 for area and topology calculations", "Equal-area projection does not preserve all distances",
  "Nearest neighbours", "Geodesic distances between representative county points", "Representative points do not describe population distribution",
  "Queen contiguity", "Shared boundary or vertex with ten-metre projected tolerance", "Neighbour relationships depend on boundary quality",
  "Rook contiguity", "Shared boundary segment", "Used for neighbourhood sensitivity analysis",
  "K-nearest neighbours", "Symmetric union of four nearest neighbours", "May create links between non-contiguous counties",
  "Primary spatial weights", primary_weight_method, "Queen preferred when connected; symmetric KNN4 used otherwise",
  "Spatial weight standardisation", "Row-standardised weights for Moran and Geary statistics", "Results depend on the neighbourhood definition",
  "Incidence aggregation", "Mean monthly incidence per 1000 within complete years", "Not population-weighted national incidence or annual cumulative incidence",
  "Global Moran statistic", "Analytical and permutation-based spatial autocorrelation", "Permutation inference assumes exchangeability under the null",
  "Geary statistic", "Permutation-based spatial autocorrelation", "Sensitive to local differences between neighbours",
  "Local Moran statistic", "Conditional permutation tests", "High and low clusters are relative to the analysed county distribution",
  "Getis-Ord Gi-star", "Binary neighbourhood weights including the focal county", "Hotspots are statistical clusters rather than confirmed outbreaks",
  "Multiple testing", "Benjamini-Hochberg correction within each local map", "Does not control multiplicity across every year and analysis combined",
  "Hotspot persistence", "Percentage of valid annual hotspot classifications", "Seventy-percent persistence threshold is an exploratory choice",
  "Environmental associations", "Pearson and Spearman correlations", "Ecological associations do not establish individual risk or causation",
  "Spatial lag associations", "Correlation with neighbouring county characteristics", "No causal interpretation or formal spatial regression inference",
  "Residual diagnostics", "Exploratory county-level linear models and residual Moran tests", "Not final statistical models; no predictive validation",
  "Survey geography", "Separate survey-weighted region and endemicity estimates", "Not assumed representative at county level",
  "Survey variance estimation", "Survey design linearisation and logit intervals", "Reconstructed from the candidate and tested subset; verify against the full survey design",
  "Survey GPS locations", "Coverage validation only", "Displaced locations must not be treated as exact household locations",
  "Data disclosure", "Aggregate survey outputs and county-level spatial data", "Review disclosure restrictions before sharing",
  "Surveillance provenance", "Exploratory analysis of supplied county-month dataset", "Source validity concerns remain unresolved",
  "Maternal malaria prevention", "Excluded from spatial modelling", "IPTp coding and denominator review remains outstanding",
  "CSV export", "Scalar conversion and validation of table columns", "Unexpected multidimensional columns stop export rather than silently losing information"
)
spatial_readiness_summary <- tibble(
  Component = c("Spatial geometry", "County neighbourhood structure", "Global spatial autocorrelation", "Local spatial clustering", "Hotspot persistence", "Survey geography", "Environmental associations", "Residual spatial diagnostics", "Surveillance provenance", "Statistical modelling"),
  Status = c(
    if (all(spatial_validation_checks$Passed[1:4])) "Validated" else "Review required",
    paste("Constructed using", primary_weight_method),
    if (all(is.finite(global_incidence_sensitivity$Morans_I))) "Estimated" else "Review required",
    if (all(is.finite(lisa_annual_results$Adjusted_P)) && all(is.finite(gi_annual_results$Adjusted_P))) "Estimated" else "Review required",
    if (all(hotspot_persistence$Valid_Years > 0)) "Estimated" else "Review required",
    "Provisional survey-weighted estimates",
    "Exploratory analysis completed",
    if (all(is.finite(residual_spatial_results$P_Value))) "Estimated" else "Review required",
    "Independent verification outstanding",
    "Pending Script 07"
  )
)

## 7.2. Export Analytical Tables and Spatial Datasets ----
message("Preparing analytical tables for export...")
spatial_tables <- list(
  spatial_input_inventory = spatial_input_inventory,
  spatial_geometry_validation = spatial_geometry_validation,
  county_geographical_summary = county_geographical_summary,
  county_data_coverage = county_data_coverage,
  neighbourhood_summary = neighbourhood_summary,
  county_neighbour_summary = county_neighbour_summary,
  neighbourhood_links = neighbourhood_links,
  spatial_weight_summary = spatial_weight_summary,
  county_spatial_summary = county_spatial_summary,
  county_annual_summary = county_annual_summary,
  county_incidence_change = county_incidence_change,
  global_spatial_results = global_spatial_results,
  global_incidence_sensitivity = global_incidence_sensitivity,
  annual_spatial_autocorrelation = annual_spatial_autocorrelation,
  annual_spatial_pattern = annual_spatial_pattern,
  moran_scatter_data = moran_scatter_data,
  lisa_overall_results = lisa_overall_results,
  lisa_high_transmission = lisa_high_transmission,
  lisa_annual_results = lisa_annual_results,
  lisa_cluster_summary = lisa_cluster_summary,
  lisa_annual_summary = lisa_annual_summary,
  gi_overall_results = gi_overall_results,
  gi_annual_results = gi_annual_results,
  gi_hotspot_summary = gi_hotspot_summary,
  gi_annual_summary = gi_annual_summary,
  hotspot_persistence = hotspot_persistence,
  lisa_persistence = lisa_persistence,
  hotspot_transition_records = hotspot_transition_records,
  hotspot_transition_summary = hotspot_transition_summary,
  spatial_cluster_agreement = spatial_cluster_agreement,
  spatial_agreement_summary = spatial_agreement_summary,
  survey_geography_inventory = survey_geography_inventory,
  survey_geographical_estimates = survey_geographical_estimates,
  survey_geographical_coverage = survey_geographical_coverage,
  county_environmental_associations = county_environmental_associations,
  environmental_correlation_table = environmental_correlation_table,
  environmental_spatial_results = environmental_spatial_results,
  spatial_lag_associations = spatial_lag_associations,
  diagnostic_model_summary = diagnostic_model_summary,
  residual_spatial_results = residual_spatial_results,
  diagnostic_residual_data = diagnostic_residual_data,
  spatial_validation_checks = spatial_validation_checks,
  spatial_estimation_status = spatial_estimation_status,
  spatial_methodological_notes = spatial_methodological_notes,
  spatial_readiness_summary = spatial_readiness_summary
)
csv_column_audit <- imap_dfr(spatial_tables, function(data, table_name) {
  tibble(Table = rep(table_name, ncol(data)), Column = names(data), Column_Class = map_chr(data, ~ paste(class(.x), collapse = "; ")), Matrix_Column = map_lgl(data, is.matrix), Array_Column = map_lgl(data, is.array), List_Column = map_lgl(data, is.list))
})
spatial_tables <- imap(spatial_tables, ~ prepare_csv_table(.x, .y))
csv_export_validation <- imap_dfr(spatial_tables, function(data, table_name) {
  invalid_columns <- names(data)[vapply(data, function(x) is.matrix(x) || is.array(x) || is.list(x), logical(1))]
  tibble(Table = table_name, Observations = nrow(data), Variables = ncol(data), Invalid_Columns = length(invalid_columns), Status = if_else(length(invalid_columns) == 0L, "Ready for CSV export", "Review required"))
})
if (any(csv_export_validation$Invalid_Columns > 0L)) stop("One or more tables contain unsupported CSV columns.")
spatial_tables[["csv_column_audit"]] <- csv_column_audit
spatial_tables[["csv_export_validation"]] <- csv_export_validation
message("Exporting analytical tables...")
iwalk(spatial_tables, function(data, table_name) {
  safe_write_csv(data, file.path(spatial_table_dir, paste0(table_name, ".csv")), table_name)
  message("Exported: ", table_name)
})
county_spatial_model_data <- county_incidence_spatial %>% left_join(county_neighbour_summary %>% select(-county), by = "county_id", relationship = "one-to-one") %>% left_join(lisa_overall_results %>% select(county_id, Local_I, LISA_Cluster, LISA_Adjusted_P = Adjusted_P), by = "county_id", relationship = "one-to-one") %>% left_join(gi_overall_results %>% select(county_id, Gi_Star_Z, Hotspot_Class, Gi_Adjusted_P = Adjusted_P), by = "county_id", relationship = "one-to-one") %>% left_join(hotspot_persistence %>% select(county_id, Hotspot_Persistence, Coldspot_Persistence, Persistence_Class), by = "county_id", relationship = "one-to-one")
county_annual_model_data <- county_annual_spatial %>% left_join(lisa_annual_results %>% select(county_id, year = Year, Local_I, LISA_Cluster, LISA_Adjusted_P = Adjusted_P), by = c("county_id", "year"), relationship = "one-to-one") %>% left_join(gi_annual_results %>% select(county_id, year = Year, Gi_Star_Z, Hotspot_Class, Gi_Adjusted_P = Adjusted_P), by = c("county_id", "year"), relationship = "one-to-one")
spatial_model_outputs <- list(
  county_incidence_spatial = county_incidence_spatial,
  county_annual_spatial = county_annual_spatial,
  county_change_spatial = county_change_spatial,
  lisa_overall_spatial = lisa_overall_spatial,
  lisa_annual_spatial = lisa_annual_spatial,
  gi_overall_spatial = gi_overall_spatial,
  gi_annual_spatial = gi_annual_spatial,
  hotspot_persistence_spatial = hotspot_persistence_spatial,
  county_spatial_model_data = county_spatial_model_data,
  county_annual_model_data = county_annual_model_data
)
message("Exporting spatial modelling datasets...")
iwalk(spatial_model_outputs, function(data, dataset_name) {
  saveRDS(data, file.path(spatial_model_dir, paste0(dataset_name, ".rds")), compress = TRUE)
})
spatial_weights_bundle <- list(
  county_order = county_order,
  primary_method = primary_weight_method,
  primary_neighbours = primary_neighbours,
  primary_weights = primary_weights,
  queen_neighbours = queen_neighbours,
  queen_weights = queen_weights,
  rook_neighbours = rook_neighbours,
  rook_weights = rook_weights,
  knn4_neighbours = knn4_neighbours,
  knn4_weights = knn4_weights,
  gi_weights = gi_weights,
  analysis_crs = analysis_crs
)
saveRDS(spatial_weights_bundle, file.path(spatial_model_dir, "spatial_weights_bundle.rds"), compress = TRUE)
spatial_model_inventory <- tibble(
  Dataset = names(spatial_model_outputs),
  Observations = map_int(spatial_model_outputs, nrow),
  Variables = map_int(spatial_model_outputs, ncol),
  Size_MB = map_dbl(spatial_model_outputs, ~ round(as.numeric(object.size(.x)) / 1024^2, 2))
)
spatial_model_inventory <- bind_rows(spatial_model_inventory, tibble(Dataset = "spatial_weights_bundle", Observations = length(county_order), Variables = NA_integer_, Size_MB = round(as.numeric(object.size(spatial_weights_bundle)) / 1024^2, 2)))
spatial_model_files <- file.path(spatial_model_dir, paste0(spatial_model_inventory$Dataset, ".rds"))
stopifnot(all(file.exists(spatial_model_files)))
spatial_table_inventory <- tibble(Table = names(spatial_tables), Observations = map_int(spatial_tables, nrow), Variables = map_int(spatial_tables, ncol))
spatial_figure_files <- unique(saved_figures[file.exists(saved_figures)])
spatial_figure_inventory <- tibble(Figure = basename(spatial_figure_files), Size_MB = round(file.info(spatial_figure_files)$size / 1024^2, 2))
safe_write_csv(spatial_model_inventory, file.path(spatial_table_dir, "spatial_model_inventory.csv"))
safe_write_csv(spatial_table_inventory, file.path(spatial_table_dir, "spatial_table_inventory.csv"))
safe_write_csv(spatial_figure_inventory, file.path(spatial_table_dir, "spatial_figure_inventory.csv"))

## 7.3. Execution Summary ----
capture.output(sessionInfo(), file = file.path(spatial_table_dir, "session_info.txt"))
spatial_runtime <- as.numeric(difftime(Sys.time(), spatial_start, units = "secs"))
spatial_execution_summary <- tibble(
  Script_Version = "1.1",
  Counties = nrow(kenya_counties),
  Surveillance_Records = nrow(malaria_county_month),
  Complete_Year_Records = nrow(surveillance_complete),
  First_Complete_Year = min(complete_years),
  Last_Complete_Year = max(complete_years),
  Complete_Years = length(complete_years),
  Reference_Year = reference_year,
  Primary_Weights = primary_weight_method,
  Permutations = permutations,
  Analytical_Tables = length(spatial_tables),
  Figures = length(spatial_figure_files),
  Spatial_Datasets = length(spatial_model_files),
  Validation_Checks = nrow(spatial_validation_checks),
  Failed_Validation_Checks = sum(!spatial_validation_checks$Passed),
  Components_Requiring_Estimation_Review = sum(spatial_estimation_status$Unavailable_Results > 0),
  CSV_Tables_Validated = nrow(csv_export_validation),
  Invalid_CSV_Columns = sum(csv_export_validation$Invalid_Columns),
  Overall_Hotspots = sum(gi_overall_results$Hotspot_Class == "Hotspot"),
  Overall_Coldspots = sum(gi_overall_results$Hotspot_Class == "Coldspot"),
  Persistent_Hotspots = sum(hotspot_persistence$Persistence_Class == "Persistent hotspot"),
  Persistent_Coldspots = sum(hotspot_persistence$Persistence_Class == "Persistent coldspot"),
  Runtime_Seconds = round(spatial_runtime, 2)
)
safe_write_csv(spatial_execution_summary, file.path(spatial_table_dir, "spatial_execution_summary.csv"))
spatial_table_files <- file.path(spatial_table_dir, c(paste0(names(spatial_tables), ".csv"), "spatial_model_inventory.csv", "spatial_table_inventory.csv", "spatial_figure_inventory.csv", "spatial_execution_summary.csv", "session_info.txt"))
stopifnot(all(file.exists(spatial_table_files)), all(file.exists(spatial_figure_files)), all(file.exists(spatial_model_files)))
stopifnot(all(file.info(spatial_table_files)$size > 0), all(file.info(spatial_model_files)$size > 0))
print(spatial_validation_checks, n = Inf)
print(spatial_estimation_status, n = Inf)
print(spatial_readiness_summary, n = Inf)
print(spatial_model_inventory, n = Inf, width = Inf)
print(spatial_execution_summary, width = Inf)
invisible(gc())
cat("\n============================================================\n")
cat("SPATIAL EPIDEMIOLOGY ANALYSIS COMPLETED - VERSION 1.1\n")
cat("============================================================\n")
cat("Counties:", nrow(kenya_counties), "\n")
cat("Surveillance observations:", nrow(malaria_county_month), "\n")
cat("Complete-year observations:", nrow(surveillance_complete), "\n")
cat("Analysis period:", period_label, "\n")
cat("Primary spatial weights:", primary_weight_method, "\n")
cat("Permutations:", permutations, "\n")
cat("Overall hotspots:", sum(gi_overall_results$Hotspot_Class == "Hotspot"), "\n")
cat("Overall coldspots:", sum(gi_overall_results$Hotspot_Class == "Coldspot"), "\n")
cat("Persistent hotspots:", sum(hotspot_persistence$Persistence_Class == "Persistent hotspot"), "\n")
cat("Persistent coldspots:", sum(hotspot_persistence$Persistence_Class == "Persistent coldspot"), "\n")
cat("Analytical tables:", length(spatial_tables), "\n")
cat("Total CSV files:", length(spatial_table_files) - 1L, "\n")
cat("Figures:", length(spatial_figure_files), "\n")
cat("Spatial datasets:", length(spatial_model_files), "\n")
cat("Failed validation checks:", sum(!spatial_validation_checks$Passed), "\n")
cat("Invalid CSV columns:", sum(csv_export_validation$Invalid_Columns), "\n")
cat("Components requiring estimation review:", sum(spatial_estimation_status$Unavailable_Results > 0), "\n")
cat("Execution time:", round(spatial_runtime, 2), "seconds\n")
cat("Tables directory:", spatial_table_dir, "\n")
cat("Figures directory:", spatial_figure_dir, "\n")
cat("Spatial modelling directory:", spatial_model_dir, "\n")
cat("Review spatial validation and estimation status before proceeding.\n")
cat("Surveillance provenance and survey documentation checks remain outstanding.\n")
cat("Next stage: Script 07 - Statistical Modelling.\n")
cat("============================================================\n")
if (any(!spatial_validation_checks$Passed)) warning("One or more spatial validation checks require review.")
if (any(spatial_estimation_status$Unavailable_Results > 0)) warning("One or more spatial analytical components contain unavailable estimates.")
