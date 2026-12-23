
# ============================================================
# PROJECT: Kenya Malaria Epidemiology
# AUTHOR: Craig Thompson Omondi Otieno
# SCRIPT: 01_data_acquisition.R
# PURPOSE: Optimised data acquisition and metadata extraction
# ============================================================
# 1. Load Required Libraries ---------------------------------
library(haven)
library(readxl)
library(tidyverse)
library(janitor)
library(labelled)
library(lubridate)
library(sf)
library(terra)
library(survey)
library(srvyr)
library(here)


# 2. Initialise Project -------------------------------------
## 2.1. Verify Project Directory ----
print(here::here())

## 2.2. Create Required Directories ----
dir.create(here("data/processed/cache"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("outputs/tables"), recursive = TRUE, showWarnings = FALSE)

## 2.3. Configure Data Import ----
refresh_cache <- FALSE
selection_version <- "1.0"
script_start <- Sys.time()


# 3. Register Survey Data Sources ---------------------------
## 3.1. Kenya DHS 2022 ----
dhs_files <- c(
  DHS_HR = here("data/raw/dhs_2022/KEHR8CDT/KEHR8CFL.DTA"),
  DHS_PR = here("data/raw/dhs_2022/KEPR8CDT/KEPR8CFL.DTA"),
  DHS_IR = here("data/raw/dhs_2022/KEIR8CDT/KEIR8CFL.DTA"),
  DHS_KR = here("data/raw/dhs_2022/KEKR8CDT/KEKR8CFL.DTA"),
  DHS_MR = here("data/raw/dhs_2022/KEMR8CDT/KEMR8CFL.DTA")
)

## 3.2. Kenya MIS 2020 ----
kmis_files <- c(
  KMIS_HR = here("data/raw/kmis_2020/KEHR81DT/KEHR81FL.DTA"),
  KMIS_PR = here("data/raw/kmis_2020/KEPR81DT/KEPR81FL.DTA"),
  KMIS_IR = here("data/raw/kmis_2020/KEIR81DT/KEIR81FL.DTA"),
  KMIS_KR = here("data/raw/kmis_2020/KEKR81DT/KEKR81FL.DTA")
)

## 3.3. Combine Survey File Paths ----
survey_files <- c(dhs_files, kmis_files)

## 3.4. Verify File Availability ----
file_validation <- tibble(Dataset = names(survey_files), File = unname(survey_files), Available = file.exists(survey_files))
print(file_validation, n = Inf)
if (!all(file_validation$Available)) stop("One or more survey files are missing.")


# 4. Extract Survey Metadata --------------------------------
## 4.1. Define Variable Label Function ----
get_variable_label <- function(x) {
  label <- attr(x, "label")
  if (is.null(label)) return(NA_character_)
  as.character(label)
}

## 4.2. Define Metadata Extraction Function ----
extract_dictionary <- function(path, dataset_name) {
  message("Extracting metadata: ", dataset_name)
  metadata <- haven::read_dta(path, n_max = 0)
  tibble(Dataset = dataset_name, Variable = names(metadata), Label = map_chr(metadata, get_variable_label), Data_Type = map_chr(metadata, ~ paste(class(.x), collapse = ", ")))
}

## 4.3. Generate Complete Survey Dictionary ----
survey_dictionary <- imap_dfr(survey_files, extract_dictionary)

## 4.4. Export Complete Survey Dictionary ----
write_csv(survey_dictionary, here("outputs/tables/survey_dictionary.csv"))

## 4.5. Summarise Original Survey Variables ----
original_variable_inventory <- survey_dictionary %>% count(Dataset, name = "Original_Variables")
print(original_variable_inventory, n = Inf)


# 5. Identify Relevant Survey Variables ---------------------
## 5.1. Define Malaria Keywords ----
malaria_keywords <- c("malaria", "mosquito", "bed.?net", "insecticide", "parasite", "fever", "antimalarial", "anti.malarial", "rapid diagnostic", "microscopy", "sulfadoxine", "pyrimethamine", "artemisinin", "intermittent preventive", "spraying", "blood smear", "chemoprevention", "plasmodium", "rdt")

## 5.2. Define Demographic Keywords ----
demographic_keywords <- c("age", "sex", "gender", "birth", "pregnan", "marital status", "household member", "relationship to head", "residence", "education", "literacy", "occupation")

## 5.3. Define Socioeconomic Keywords ----
socioeconomic_keywords <- c("wealth", "income", "employment", "electricity", "asset", "insurance", "poverty", "school attendance")

## 5.4. Define Environmental Keywords ----
environmental_keywords <- c("drinking water", "water source", "sanitation", "toilet", "floor material", "roof material", "wall material", "housing", "cooking fuel", "cooking location", "handwashing", "urban", "rural")

## 5.5. Define Health and Intervention Keywords ----
health_keywords <- c("health facility", "health care", "healthcare", "treatment", "medicine", "anaemia", "anemia", "haemoglobin", "hemoglobin", "vaccin", "immuni", "antenatal", "nutrition", "height", "weight", "blood sample", "biomarker", "test result", "consent")

## 5.6. Define Survey Design Keywords ----
design_keywords <- c("sampling weight", "sample weight", "sample strata", "sampling strata", "stratification", "primary sampling unit", "cluster number", "household number", "line number", "interview date", "interview month", "interview year", "region", "county", "province", "district", "sample selection")

## 5.7. Combine Selection Keywords ----
selection_keywords <- paste(c(malaria_keywords, demographic_keywords, socioeconomic_keywords, environmental_keywords, health_keywords, design_keywords), collapse = "|")

## 5.8. Define Mandatory Survey Variables ----
mandatory_variables <- c(
  "hhid", "caseid", "mcaseid",
  "hv000", "hv001", "hv002", "hv003", "hv004", "hv005", "hv006", "hv007", "hv008", "hv009", "hv012", "hv013", "hv015", "hv021", "hv022", "hv023", "hv024", "hv025", "hv026", "hv027", "hv028", "hv101", "hv102", "hv103", "hv104", "hv105", "hv106", "hv109", "hv201", "hv205", "hv206", "hv213", "hv214", "hv215", "hv226", "hv270", "hv271", "hvidx",
  "v000", "v001", "v002", "v003", "v004", "v005", "v006", "v007", "v008", "v011", "v012", "v013", "v021", "v022", "v023", "v024", "v025", "v106", "v130", "v131", "v190", "v191", "v201", "v213", "v501", "v714",
  "mv000", "mv001", "mv002", "mv003", "mv004", "mv005", "mv006", "mv007", "mv008", "mv012", "mv013", "mv021", "mv022", "mv023", "mv024", "mv025", "mv106", "mv190", "mv191",
  "bidx", "bord", "b0", "b1", "b2", "b3", "b4", "b5", "b6", "b7", "b8", "b9", "b16", "b19"
)

## 5.9. Define Relevant Recode Variable Families ----
recode_pattern <- "^(hml|hmlc|ml|sml|shml|hw|hc|ha|hb)[0-9_]|^hml|^sml|^shml"

## 5.10. Generate Variable Selection Inventory ----
variable_selection <- survey_dictionary %>% mutate(Mandatory = Variable %in% mandatory_variables, Keyword_Match = str_detect(coalesce(Label, ""), regex(selection_keywords, ignore_case = TRUE)), Recode_Match = str_detect(Variable, regex(recode_pattern, ignore_case = TRUE)), Selected = Mandatory | Keyword_Match | Recode_Match)

## 5.11. Extract Selected Variables ----
selected_variables <- variable_selection %>% filter(Selected)

## 5.12. Generate Selection Summary ----
selection_summary <- variable_selection %>% group_by(Dataset) %>% summarise(Original_Variables = n(), Selected_Variables = sum(Selected), Excluded_Variables = sum(!Selected), Reduction_Percentage = round(mean(!Selected) * 100, 2), .groups = "drop")
print(selection_summary, n = Inf)

## 5.13. Export Variable Selection Documentation ----
write_csv(variable_selection, here("outputs/tables/variable_selection.csv"))
write_csv(selected_variables, here("outputs/tables/selected_variables.csv"))
write_csv(selection_summary, here("outputs/tables/selection_summary.csv"))


# 6. Import Optimised Survey Datasets -----------------------

## 6.1. Define Cached Import Function ----
import_survey <- function(path, dataset_name) {
  variables <- selected_variables %>% filter(Dataset == dataset_name) %>% pull(Variable)
  if (length(variables) == 0) stop("No variables selected for ", dataset_name)
  cache_path <- here("data/processed/cache", paste0(dataset_name, ".rds"))
  source_info <- file.info(path)
  cache_signature <- list(Source = normalizePath(path), Size = source_info$size, Modified = as.numeric(source_info$mtime), Variables = variables, Version = selection_version)
  if (file.exists(cache_path) && !refresh_cache) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (!is.null(cached) && identical(cached$Signature, cache_signature)) {
      message("Loading cached dataset: ", dataset_name)
      return(cached$Data)
    }
    rm(cached)
  }
  message("Importing ", dataset_name, ": ", length(variables), " selected variables")
  data <- haven::read_dta(path, col_select = tidyselect::all_of(variables))
  saveRDS(list(Signature = cache_signature, Data = data), cache_path, compress = FALSE)
  message("Completed ", dataset_name, ": ", nrow(data), " observations")
  invisible(gc())
  data
}

## 6.2. Import All Survey Datasets ----
survey_datasets <- imap(survey_files, import_survey)

## 6.3. Assign Kenya DHS 2022 Datasets ----
dhs_hr <- survey_datasets$DHS_HR
dhs_pr <- survey_datasets$DHS_PR
dhs_ir <- survey_datasets$DHS_IR
dhs_kr <- survey_datasets$DHS_KR
dhs_mr <- survey_datasets$DHS_MR

## 6.4. Assign Kenya MIS 2020 Datasets ----
kmis_hr <- survey_datasets$KMIS_HR
kmis_pr <- survey_datasets$KMIS_PR
kmis_ir <- survey_datasets$KMIS_IR
kmis_kr <- survey_datasets$KMIS_KR

## 6.5. Generate Survey Inventory ----
survey_inventory <- tibble(Dataset = names(survey_datasets), Observations = map_int(survey_datasets, nrow), Variables = map_int(survey_datasets, ncol), Size_MB = map_dbl(survey_datasets, ~ round(as.numeric(object.size(.x)) / 1024^2, 2)))
print(survey_inventory, n = Inf)

## 6.6. Release Unused Memory ----
invisible(gc())


# 7. Import Geospatial Covariates ---------------------------

## 7.1. Kenya DHS 2022 ----
message("Importing DHS GEOCOV")
dhs_geocov <- read_csv(here("data/spatial/geocov/dhs_2022/KEGC8AFL/KEGC8AFL.csv"), show_col_types = FALSE)

## 7.2. Kenya MIS 2020 ----
message("Importing KMIS GEOCOV")
kmis_geocov <- read_csv(here("data/spatial/geocov/kmis_2020/KEGC81FL/KEGC81FL/KEGC81FL.csv"), show_col_types = FALSE)

## 7.3. Validate GEOCOV Dimensions ----
print(dim(dhs_geocov))
print(dim(kmis_geocov))


# 8. Import Survey GPS Data ---------------------------------

## 8.1. Kenya DHS 2022 ----
message("Importing DHS GPS")
dhs_gps <- st_read(here("data/spatial/dhs_2022/KEGE8AFL/KEGE8AFL.shp"), quiet = TRUE)

## 8.2. Kenya MIS 2020 ----
message("Importing KMIS GPS")
kmis_gps <- st_read(here("data/spatial/kmis_2020/KEGE81FL/KEGE81FL.shp"), quiet = TRUE)

## 8.3. Validate GPS Dimensions ----
print(dim(dhs_gps))
print(dim(kmis_gps))


# 9. Import Administrative Boundaries -----------------------

## 9.1. National Boundary ----
message("Importing national boundary")
kenya_adm0 <- st_read(here("data/spatial/boundaries/ken_admin_boundaries.shp/ken_admin0.shp"), quiet = TRUE)

## 9.2. County Boundaries ----
message("Importing county boundaries")
kenya_adm1 <- st_read(here("data/spatial/boundaries/ken_admin_boundaries.shp/ken_admin1.shp"), quiet = TRUE)

## 9.3. Sub-County Boundaries ----
message("Importing sub-county boundaries")
kenya_adm2 <- st_read(here("data/spatial/boundaries/ken_admin_boundaries.shp/ken_admin2.shp"), quiet = TRUE)

## 9.4. Generate Boundary Inventory ----
boundary_inventory <- tibble(Level = c("ADM0", "ADM1", "ADM2"), Administrative_Unit = c("Country", "County", "Sub-County"), Observations = c(nrow(kenya_adm0), nrow(kenya_adm1), nrow(kenya_adm2)))
print(boundary_inventory)


# 10. Import Malaria Surveillance Data ----------------------
## 10.1. Identify Excel Worksheets ----
surveillance_path <- here("data/raw/surveillance/malaria_kenya.xlsx")
surveillance_sheets <- excel_sheets(surveillance_path)
print(surveillance_sheets)

## 10.2. Import Surveillance Dataset ----
message("Importing malaria surveillance data")
malaria_surveillance <- read_excel(surveillance_path, sheet = 1)

## 10.3. Inspect Surveillance Dataset ----
print(dim(malaria_surveillance))
print(names(malaria_surveillance))


# 11. Generate Complete Dataset Inventory -------------------
## 11.1. Combine Dataset References ----
all_datasets <- c(
  survey_datasets,
  list(
    DHS_GEOCOV = dhs_geocov,
    KMIS_GEOCOV = kmis_geocov,
    DHS_GPS = dhs_gps,
    KMIS_GPS = kmis_gps,
    Kenya_ADM0 = kenya_adm0,
    Kenya_ADM1 = kenya_adm1,
    Kenya_ADM2 = kenya_adm2,
    Malaria_Surveillance = malaria_surveillance
  )
)

## 11.2. Generate Complete Inventory ----
data_inventory <- tibble(Dataset = names(all_datasets), Observations = map_int(all_datasets, nrow), Variables = map_int(all_datasets, ncol), Size_MB = map_dbl(all_datasets, ~ round(as.numeric(object.size(.x)) / 1024^2, 2)))
print(data_inventory, n = Inf, width = Inf)

## 11.3. Validate Imported Datasets ----
stopifnot(length(all_datasets) == 17L)
stopifnot(all(map_int(all_datasets, nrow) > 0))
stopifnot(all(map_int(all_datasets, ncol) > 0))

## 11.4. Estimate Dataset Memory Usage ----
total_size_mb <- sum(data_inventory$Size_MB)
total_size_gb <- total_size_mb / 1024
cat("Estimated dataset size:", round(total_size_gb, 2), "GiB\n")


# 12. Export Acquisition Results ----------------------------
## 12.1. Export Dataset Inventories ----
write_csv(survey_inventory, here("outputs/tables/survey_inventory.csv"))
write_csv(boundary_inventory, here("outputs/tables/boundary_inventory.csv"))
write_csv(data_inventory, here("outputs/tables/data_inventory.csv"))

## 12.2. Record Execution Time ----
acquisition_runtime <- as.numeric(difftime(Sys.time(), script_start, units = "secs"))
cat("Execution time:", round(acquisition_runtime, 2), "seconds\n")

## 12.3. Record Session Information ----
capture.output(sessionInfo(), file = here("outputs/tables/acquisition_session_info.txt"))

## 12.4. Release Unused Memory ----
invisible(gc())

## 12.5. Confirm Completion ----
cat("Data acquisition completed successfully.\n")
cat("Datasets imported:", length(all_datasets), "\n")
cat("Estimated dataset size:", round(total_size_gb, 2), "GiB\n")
