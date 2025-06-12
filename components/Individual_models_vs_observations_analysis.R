#################################################################################
# ANALYSIS AND VISUALIZATION OF NETCDF MODEL OUTPUTS & TEXTFILE OBSERVATIONS DATA
# DATA USED: INVIDIVUAL MODEL DATA
# AUTHOR: JAN GAČNIK, MAY 2025
# R version: 4.4.2
#################################################################################

# Install required packages, if they are missing
required_packages <- c("rstudioapi", "readxl", "data.table", "RANN", "tidyverse", "rlang", "rnaturalearth", "rnaturalearthdata", "devtools", "sf", "ncdf4", "magick", "lwgeom", "knitr")
install.packages(setdiff(required_packages, rownames(installed.packages())), dependencies = TRUE, repos = "https://cloud.r-project.org")
lapply(c("devtools"),require, character.only = TRUE)
if (!requireNamespace("rnaturalearthhires", quietly = TRUE)) {
  remotes::install_github("ropensci/rnaturalearthhires")
}

# Load required packages and functions for the current session
lapply(c("rstudioapi", "readxl", "data.table", "RColorBrewer", "RANN", "tidyverse", "rlang","rnaturalearth", "rnaturalearthdata", "rnaturalearthhires", "devtools", "sf","ncdf4", "magick", "knitr"), require, character.only = TRUE)
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("Functions.R")

# Read parameters from parameters.txt
params <- read.table("parameters.txt", 
                     sep = "", 
                     quote = "\"", 
                     header = FALSE, 
                     stringsAsFactors = FALSE, 
                     strip.white = TRUE, 
                     fill = TRUE, 
                     col.names = c("PARAMETER", "VALUE"),
                     comment.char = "", 
                     check.names = FALSE) %>%
  pivot_wider(names_from = PARAMETER, values_from = VALUE)

# Convert parameters to their correct types
model_keys <- grep("^model_filename_\\d+$", names(params), value = TRUE)
model_ids <- as.integer(sub("model_filename_", "", model_keys)) %>%
  sort()
path <-  params$path_scripts
path_data <- params$path_data
path_figures <- params$path_figures
path_polygons_shapefile <- params$path_polygons_shapefile
path_rivers_shapefile <- params$path_rivers_shapefile
measurements_filename_1 <- params$measurements_filename_1
measurements_filename_2 <- params$measurements_filename_2
measurements_filename_3 <- params$measurements_filename_3
years_filename <- params$years_filename
matched_filename <- params$matched_filename
figure_type <- params$figure_type
dpi_set <- as.numeric(params$dpi_set)
map_set <- parse_vector(params$map_set)
unit_equation <- as.numeric(params$unit_equation)
palette_map <- parse_vector(params$palette_map)
palette_biases_yearly <- parse_vector(params$palette_biases_yearly)
palette_biases_period <- parse_vector(params$palette_biases_period)
palette_timetrend_RM <- parse_vector(params$palette_timetrend_RM)
palette_timetrend_all <- parse_vector(params$palette_timetrend_all)
palette_timetrend_RM_individual <- parse_vector(params$palette_timetrend_RM_individual)
custom_breaks_GEM <- parse_vector(params$custom_breaks_GEM, type = "numeric")
custom_breaks_RM <- parse_vector(params$custom_breaks_RM, type = "numeric")
custom_breaks_wetdep <- parse_vector(params$custom_breaks_wetdep, type = "numeric")
custom_breaks_totdep <- parse_vector(params$custom_breaks_totdep, type = "numeric")

for (key in model_keys) {
  id <- sub("model_filename_", "", key)
  assign(paste0("path_model_", id), file.path(path_data, params[[key]]))
}
path_measurements_rm <- file.path(path_data, measurements_filename_1)
path_measurements_hg0 <- file.path(path_data, measurements_filename_2)
path_measurements_wethg <- file.path(path_data, measurements_filename_3)
path_years <- file.path(path_data, years_filename)
path_matched <- file.path(path_data, matched_filename)

####################################################################
# INDIVIDUAL MODEL FILES #
####################################################################
# Define model table with IDs and corresponding output variable names
model_table_individual <- data.frame(
  model_id = c(6,7,30,31,32,33,34, 8,9,40,41,42,43,44, 10,11,50,51,52,53,54),
  model = c(rep("GEM_MACH",7), rep("GEOS_Chem",7), rep("WACCM",7)),
  var_name = c("GOM_raw", "PBM_raw", "GEM_raw", "wethg_raw", "dryhg0_raw", "dryhg2_raw", "dryhgp_raw",
               "GOM_raw", "PBM_raw", "GEM_raw", "wethg_raw", "dryhg0_raw", "dryhg2_raw", "dryhgp_raw",
               "GOM_raw", "PBM_raw", "GEM_raw", "wethg_raw", "dryhg0_raw", "dryhg2_raw", "dryhgp_raw"),
  var_index = c(rep(1,7), rep(2,7), rep(3,3), rep(2,4)),
  stringsAsFactors = FALSE
)

# Get lon and lat for individual models. Get also time, which is the same for all models.
# The coordinates will be harmonized later, however the grid resolution is assumed the same.
nc_tmp_1 <- nc_open(path_model_6)
time <- ncvar_get(nc_tmp_1, "time")
lon_GEM_MACH <- ncvar_get(nc_tmp_1, "lon")
lat_GEM_MACH <- ncvar_get(nc_tmp_1, "lat")

nc_close(nc_tmp_1)

nc_tmp_2 <- nc_open(path_model_8)
lon_GEOS_Chem <- ncvar_get(nc_tmp_2, "lon")
lat_GEOS_Chem  <- ncvar_get(nc_tmp_2, "lat")
nc_close(nc_tmp_2)

nc_tmp_3 <- nc_open(path_model_10)
lon_WACCM <- ncvar_get(nc_tmp_3, "lon")
lat_WACCM  <- ncvar_get(nc_tmp_3, "lat")
nc_close(nc_tmp_3)

# For WACCM model_level with different model heights (IDs 10, 11, 50, "lev" dimension), select only surface level (level 70)
get_start_coords <- function(id) {
  if (id %in% c(10, 11, 50)) return(c(1, 1, 70, 1)) else return(c(1, 1, 1))
}

# Temporary storage
var_store <- list()

# Read all variables
for (i in seq_len(nrow(model_table_individual))) {
  row <- model_table_individual[i, ]
  model <- row$model
  id <- row$model_id
  varname <- row$var_name
  path <- get(paste0("path_model_", id))
  start_coords <- get_start_coords(id)
  
  nc <- nc_open(path)
  full_varname <- paste0(varname, "_", model)
  var_store[[full_varname]] <- ncvar_get(nc, names(nc$var[row$var_index]),
                                         start = start_coords, count = rep(-1, length(start_coords)))
  nc_close(nc)
}

# Export variables to environment
list2env(var_store, envir = .GlobalEnv)

# GEM-MACH
dryhg_raw_GEM_MACH <- dryhg0_raw_GEM_MACH + dryhg2_raw_GEM_MACH + dryhgp_raw_GEM_MACH
TotDep_mean_GEM_MACH <- wethg_raw_GEM_MACH + dryhg_raw_GEM_MACH

# GEOS-Chem
dryhg_raw_GEOS_Chem <- dryhg0_raw_GEOS_Chem + dryhg2_raw_GEOS_Chem + dryhgp_raw_GEOS_Chem
TotDep_mean_GEOS_Chem <- wethg_raw_GEOS_Chem + dryhg_raw_GEOS_Chem

# WACCM
dryhg_raw_WACCM <- dryhg0_raw_WACCM + dryhg2_raw_WACCM + dryhgp_raw_WACCM
TotDep_mean_WACCM <- wethg_raw_WACCM + dryhg_raw_WACCM

####################################################################
# OBSERVATIONS FILES #
####################################################################
observations <- read.csv(file = path_measurements_rm) %>%
  filter(!(SiteName %in% c("Beltsville", "Grand Bay NERR Second Instrument", "Mauna Loa"))) %>% # MAUNA LOA TAKEN OUT DUE TO ABNORMALLY HIGH VALUES - ELEVATED SITE
  rename(lon = Longitude, lat = Latitude, time = month)

observations_GEM <- read.csv(file = path_measurements_hg0) %>%
  rename(lon = Longitude,
         lat = Latitude,
         Year = YEAR,
         SiteID = Station_code) %>%
  mutate(SiteID = case_when(
    Site == "Kejimkujik" ~ "NS01",
    Site == "Beltsville" ~ "MD98",
    Site == "GrandBay" ~ "MS12",
    Site == "CapeHedo" ~ "Hedo",
    Site == "Oga" ~ "Oga",
    TRUE ~ SiteID
  )) %>%
  filter(Site != "RochesterB") # Filter out the "B" instrument at the Rochester site

observations_WetDep <- read_excel(path = path_measurements_wethg) %>%
  rename(SiteID = Site,
         lon = Lon,
         lat = Lat) %>%
  mutate(SiteID = case_when(
    nchar(SiteID) == 6 ~ paste0(SiteID, "R"),
    TRUE ~ SiteID
  )) %>%
  mutate(SiteID = case_when(
    siteName == "Beltsville" ~ "MD98",
    TRUE ~ SiteID
  ))

####################################################################
# START OF MAKING A MATCHED OBSERVATION-SIMULATION PAIRS DATAFRAME #
####################################################################
origin_date <- ymd_hms("2001-01-01 00:00:00") # Time units of MCHgMAP netCDFs are in "days since 2001-01-01 00:00:00", for conversion to YMD format 
time_converted <- as.Date(origin_date + days(time))

###################################################################
#########   INDIVIDUAL MODELS   ###################################
#########    GOM & PBM & RM     ###################################
###################################################################
simulated_GOM_mean_GEM_MACH_Hg <- as.vector(GOM_raw_GEM_MACH) * unit_equation
simulated_GOM_mean_GEOS_Chem <- as.vector(GOM_raw_GEOS_Chem) * unit_equation
simulated_GOM_mean_WACCM <- as.vector(GOM_raw_WACCM) * unit_equation

simulated_PBM_mean_GEM_MACH_Hg <- as.vector(PBM_raw_GEM_MACH) * unit_equation
simulated_PBM_mean_GEOS_Chem <- as.vector(PBM_raw_GEOS_Chem) * unit_equation
simulated_PBM_mean_WACCM <- as.vector(PBM_raw_WACCM) * unit_equation

simulated_RM_mean_GEM_MACH_Hg <- (as.vector(GOM_raw_GEM_MACH) + as.vector(PBM_raw_GEM_MACH)) * unit_equation
simulated_RM_mean_GEOS_Chem <- (as.vector(GOM_raw_GEOS_Chem) + as.vector(PBM_raw_GEOS_Chem)) * unit_equation
simulated_RM_mean_WACCM <- (as.vector(GOM_raw_WACCM) + as.vector(PBM_raw_WACCM)) * unit_equation

# Expand simulation 
simulation_df_GOM_GEM_MACH <- expand_simulation(simulated_GOM_mean_GEM_MACH_Hg, lon_GEM_MACH, lat_GEM_MACH, time, shift_lon = TRUE)
simulation_df_PBM_GEM_MACH <- expand_simulation(simulated_PBM_mean_GEM_MACH_Hg, lon_GEM_MACH, lat_GEM_MACH, time, shift_lon = TRUE)
simulation_df_RM_GEM_MACH <- expand_simulation(simulated_RM_mean_GEM_MACH_Hg, lon_GEM_MACH, lat_GEM_MACH, time, shift_lon = TRUE)

simulation_df_GOM_GEOS_Chem <- expand_simulation(simulated_GOM_mean_GEOS_Chem, lon_GEOS_Chem, lat_GEOS_Chem, time)
simulation_df_PBM_GEOS_Chem <- expand_simulation(simulated_PBM_mean_GEOS_Chem,lon_GEOS_Chem, lat_GEOS_Chem, time)
simulation_df_RM_GEOS_Chem <- expand_simulation(simulated_RM_mean_GEOS_Chem, lon_GEOS_Chem, lat_GEOS_Chem, time)

simulation_df_GOM_WACCM <- expand_simulation(simulated_GOM_mean_WACCM, lon_WACCM, lat_WACCM, time, shift_lon = TRUE)
simulation_df_PBM_WACCM <- expand_simulation(simulated_PBM_mean_WACCM, lon_WACCM, lat_WACCM, time, shift_lon = TRUE)
simulation_df_RM_WACCM <- expand_simulation(simulated_RM_mean_WACCM, lon_WACCM, lat_WACCM, time, shift_lon = TRUE)

# Match the model to observations with the custom function "match_model_to_obs()" in Functions.R script
# The function uses Euclidean distance to calculate nearest neighbors and obtain simulation-observation pairs
# !!! THE NEXT 9 LINES CAN TAKE A FEW MIN TO COMPLETE!!!
# GEM-MACH-Hg
GOM_observations_matched_GM <- match_model_to_obs(simulation_df_GOM_GEM_MACH, observations, "GOM")
PBM_observations_matched_GM <- match_model_to_obs(simulation_df_PBM_GEM_MACH, observations, "PBM")
RM_observations_matched_GM <- match_model_to_obs(simulation_df_RM_GEM_MACH, observations, "RM")

# GEOS-Chem
GOM_observations_matched_GC <- match_model_to_obs(simulation_df_GOM_GEOS_Chem, observations, "GOM")
PBM_observations_matched_GC <- match_model_to_obs(simulation_df_PBM_GEOS_Chem, observations, "PBM")
RM_observations_matched_GC <- match_model_to_obs(simulation_df_RM_GEOS_Chem, observations, "RM")

# WACCM
GOM_observations_matched_WA <- match_model_to_obs(simulation_df_GOM_WACCM, observations, "GOM")
PBM_observations_matched_WA <- match_model_to_obs(simulation_df_PBM_WACCM, observations, "PBM")
RM_observations_matched_WA <- match_model_to_obs(simulation_df_RM_WACCM, observations, "RM")

# Final result formatter (custom function "prepare_result_df()" in Functions.R script)
results_GEM_MACH <- prepare_result_df(GOM_observations_matched_GM, PBM_observations_matched_GM, RM_observations_matched_GM, "GEM-MACH-Hg")
results_GEOS_Chem <- prepare_result_df(GOM_observations_matched_GC, PBM_observations_matched_GC, RM_observations_matched_GC, "GEOS-Chem")
results_WACCM <- prepare_result_df(GOM_observations_matched_WA, PBM_observations_matched_WA, RM_observations_matched_WA, "WACCM")

###################################################################
#########     FINAL JOIN  INDIVIDUAL MODELS   #####################
###################################################################
full_individual <- rbind(results_GEM_MACH, results_GEOS_Chem, results_WACCM)

full_individual_yearly_summary <- full_individual %>%
  #filter(SiteName != "Birmingham" & SiteName != "Salt Lake City") %>%
  mutate(Site_class = case_when(
    Site_class == "U" ~ "Urban",
    Site_class == "I" ~ "Rural/isolated",
    Site_class == "S" ~ "Suburban",
    Site_class == "R" ~ "Rural/isolated",
    TRUE ~ Site_class),
    year = year(time)) %>%
  filter(Site_class != "Urban") %>% # TAKE CARE OF THIS FILTER. 
  group_by(SiteID, SiteName, Site_class, lon, lat, year, pollutant, model_type) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  group_by(pollutant, model_type) %>%
  mutate(mean_bias = ((mean(simulated_mean, na.rm = TRUE) - mean(observed_mean, na.rm = TRUE))/mean(observed_mean, na.rm = TRUE))*100,
         pearson_corr = cor(observed_mean, simulated_mean, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(observed_mean ~ simulated_mean))$r.squared
  ) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant)) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  filter(species != "PBM")

full_individual_summary <- full_individual %>%
  mutate(Site_class = case_when(
    Site_class == "U" ~ "Urban",
    Site_class == "I" ~ "Rural/isolated",
    Site_class == "S" ~ "Suburban",
    Site_class == "R" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  filter(Site_class != "Urban") %>% # TAKE CARE OF THIS FILTER
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, model_type) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  ungroup() %>%
  group_by(pollutant, model_type) %>%
  mutate(mean_bias = ((mean(simulated_mean, na.rm = TRUE) - mean(observed_mean, na.rm = TRUE))/mean(observed_mean, na.rm = TRUE))*100,
         pearson_corr = cor(observed_mean, simulated_mean, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(observed_mean ~ simulated_mean))$r.squared,
  ) %>%
  ungroup() %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant)) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  filter(species != "PBM")

yearly_for_filter <- read.csv(file = path_years)

valid_site_years <- full_individual %>%
  mutate(year = year(time), month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(n_months = n_distinct(month), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>%
  dplyr::select(-n_months)

yearly_filtered_individual <- full_individual %>%
  semi_join(yearly_for_filter, by = "SiteID") %>% # Here is the year span >= 5 filter
  mutate(year = year(time),
         month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year, model_type) %>%
  summarise(n_months = n_distinct(month), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  ungroup() %>%
  dplyr::select(-n_months)%>%
  inner_join(
    full_individual %>% mutate(year = year(time)),
    by = c("pollutant", "year", "SiteID", "SiteName", "Site_class", "lon", "lat", "model_type")
  ) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year, model_type) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std), names_to = c("type", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = "measure", values_from = "value") %>%
  mutate(year = as.numeric(as.character(year))) %>%
  filter(pollutant != "PBM") %>% 
  mutate(species = "") %>%
  mutate(species = case_when(
    grepl("GOM", pollutant) ~ "GOM",
    grepl("RM", pollutant) ~ "RM",
    TRUE ~ species
  )) %>%
  mutate(pollutant = paste(pollutant, type)) %>%
  filter(!grepl("corrected simulated", pollutant)) %>%
  mutate(pollutant = case_when(
    grepl("GOM original simulated", pollutant) ~ "GOM simulated",
    grepl("RM original simulated", pollutant) ~ "RM simulated",
    TRUE ~ pollutant
  )) %>%
  mutate(SiteName = case_when(
    SiteName == "Beltsville Second Instrument" ~ "Beltsville",
    TRUE ~ SiteName
  )) %>%
  mutate(SiteName = case_when(
    SiteName == "Japan - Cape Hedo" ~ "Hedo (E. Asia)",
    SiteName == "Japan - Oga" ~ "Oga (E. Asia)",
    SiteName == "Waldhof" ~ "Waldhof (Europe)",
    SiteName == "Auchencorth Moss" ~ "Auchencorth Moss (Europe)",
    TRUE ~ paste0(SiteName, " (N. America)")
  )) %>%
  mutate(SiteName = factor(SiteName, levels = c(
    "Birmingham (N. America)",
    "Grand Bay NERR (N. America)",
    "Penascola (N. America)",
    "Piney Reservoir (N. America)",
    "Beltsville (N. America)",
    "Kejimkujik National Park (N. America)",
    "Bronx (N. America)",
    "Huntington Wildlife (N. America)",
    "Rochester (N. America)",
    "Athens Super Site (N. America)",
    "South Bass Island (N. America)",
    "Stilwell (N. America)",
    "Salt Lake City (N. America)",
    "Underhill (N. America)",
    "Horicon Marsh (N. America)",
    "Yorkville (N. America)",
    "Auchencorth Moss (Europe)",
    "Waldhof (Europe)",
    "Hedo (E. Asia)",
    "Oga (E. Asia)"))) %>%
  mutate(pollutant = factor(pollutant, levels = c(
    "GOM original observed",
    "GOM corrected observed",
    "GOM simulated",
    "RM original observed",
    "RM corrected observed",
    "RM simulated"
  ))) %>%
  mutate(pollutant_combined = case_when(
    grepl("simulated", pollutant) ~ paste0(model_type),
    grepl("original observed", pollutant) ~ paste0("Original observed"),
    grepl("corrected observed", pollutant) ~ paste0("Corrected observed"),
    TRUE ~ pollutant
  )) %>%
  mutate(pollutant_combined = factor(pollutant_combined, levels = c("Original observed", "Corrected observed", "GEM-MACH-Hg", "GEOS-Chem", "WACCM")))

#write.csv(yearly_filtered_individual, "yearly_means_individual_models.csv", row.names = FALSE)
#write.csv(full_individual_summary, "whole_period_means_individual_models.csv", row.names = FALSE)

period_filtered_individual <- full_individual %>%
  mutate(year = year(time),
         month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year, model_type) %>%
  summarise(n_months = n_distinct(month), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  ungroup() %>%
  dplyr::select(-n_months) %>%
  inner_join(
    full_individual %>% mutate(year = year(time)),
    by = c("pollutant", "year", "SiteID", "SiteName", "Site_class", "lon", "lat", "model_type")
  ) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, model_type) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std), names_to = c("type", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = "measure", values_from = "value") %>%
  filter(pollutant != "PBM") %>% 
  mutate(species = "") %>%
  mutate(species = case_when(
    grepl("GOM", pollutant) ~ "GOM",
    grepl("RM", pollutant) ~ "RM",
    TRUE ~ species
  )) %>%
  mutate(pollutant = paste(pollutant, type)) %>%
  filter(!grepl("corrected simulated", pollutant)) %>%
  mutate(pollutant = case_when(
    grepl("GOM original simulated", pollutant) ~ "GOM simulated",
    grepl("RM original simulated", pollutant) ~ "RM simulated",
    TRUE ~ pollutant
  )) %>%
  mutate(SiteName = case_when(
    SiteName == "Beltsville Second Instrument" ~ "Beltsville",
    SiteName == "Japan - Oga" ~ "Oga",
    SiteName == "Japan - Cape Hedo" ~ "Hedo",
    TRUE ~ SiteName
  )) %>%
  mutate(continent = "") %>%
  mutate(continent = case_when(
    SiteName == "Hedo" ~ "E. Asia",
    SiteName == "Oga" ~ "E. Asia",
    SiteName == "Waldhof" ~ "Europe",
    SiteName == "Auchencorth Moss" ~ "Europe",
    TRUE ~ "N. America")) %>%
  mutate(SiteName = factor(SiteName, levels = c(
    "Antelope Island",
    "Brigantine",
    "Bronx",
    "Canaan Valley Institute",
    "Elkhorn Slough",
    "Birmingham",
    "Grand Bay NERR",
    "Penascola",
    "Piney Reservoir",
    "Presque Isle",
    "Beltsville",
    "Kejimkujik National Park",
    "Huntington Wildlife",
    "Rochester",
    "Athens Super Site",
    "South Bass Island",
    "Stilwell",
    "Thompson Farm",
    "Salt Lake City",
    "Underhill",
    "Horicon Marsh",
    "Yorkville",
    "Auchencorth Moss",
    "Waldhof",
    "Hedo",
    "Oga"))) %>%
  mutate(pollutant = factor(pollutant, levels = c(
    "GOM original observed",
    "GOM corrected observed",
    "GOM simulated",
    "RM original observed",
    "RM corrected observed",
    "RM simulated"
  ))) %>%
  mutate(is.corrected = "") %>%
  mutate(is.corrected = case_when(
    grepl("corrected", pollutant) ~ "corrected value",
    grepl("original", pollutant) ~ "original value",
    TRUE ~ "simulated value"
  )) %>%
  mutate(is.corrected = factor(is.corrected, levels = c("original value", "corrected value", "simulated value"))) %>%
  mutate(Site_class = case_when(
    Site_class == "U" ~ "Urban",
    Site_class == "I" ~ "Rural/isolated",
    Site_class == "S" ~ "Suburban",
    Site_class == "R" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  mutate(x_position = NA) %>%
  mutate(x_position = case_when(
    continent == "N. America" ~ 11,
    continent == "Europe" ~ 21,
    continent == "E. Asia" ~ 23,
    TRUE ~ x_position
  ))

annotation_individual <- period_filtered_individual %>%
  group_by(species) %>%
  summarise(y_position = ((min(mean) + max(mean))/1.8)) %>%
  ungroup()

###################################################################
#########   INDIVIDUAL MODELS PLOTS      ##########################
###################################################################
###############################################
########   BIAS PLOTS   #######################
###############################################
# Plot yearly means and biases
p1 <- ggplot(data = full_individual_yearly_summary) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 5, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.2, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean, shape = Site_class, color = as.factor(year))) +
  annotate(geom = "text", x = 26, y = 30, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 40, y = 10, label = "1:5", size = 3.2) +
  annotate(geom = "text", x = 13, y = 50, label = "5:1", size = 3.2) +
  geom_text(aes(x = 35, y = 57, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 35, y = 51.5, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 35, y = 46, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  scale_color_manual(values = palette_biases_yearly) +
  facet_wrap(model_type ~ pollutant) +
  labs(x = expression("Observed value [pg m"^"\u22123"*"]"),
       y = expression("Simulated value [pg m"^"\u22123"*"]"),
       color = "Year") +
  theme(strip.text = element_text(size = 8),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text = element_text(size = 8),
        axis.title = element_text(size = 9),
        legend.key = element_blank(),
        legend.key.size = unit(0.3, units = "cm"), 
        legend.key.spacing.x = unit(0.7, "cm"),
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = "black", margin = margin(l = 0, unit = "cm")),
        legend.margin = margin(b = -0.25, unit = "cm"),
        legend.position = "top",
        legend.direction = "horizontal")

p1

png(paste0(path_figures, "/yearly_individual_biases.png"), width = 260, height = 170, units = "mm", res = dpi_set)
print(p1)
dev.off()

# Plot whole period means and biases
p2 <- ggplot(data = full_individual_summary) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 5, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.2, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean, shape = Site_class, color = Site_class)) +
  annotate(geom = "text", x = 26, y = 30, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 40, y = 10, label = "1:5", size = 3.2) +
  annotate(geom = "text", x = 13, y = 50, label = "5:1", size = 3.2) +
  geom_text(aes(x = 35, y = 57, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 35, y = 51.5, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 35, y = 46, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  facet_wrap(model_type ~ pollutant) +
  scale_color_manual(values = palette_biases_period) +
  labs(x = expression("Observed value [pg m"^"\u22123"*"]"),
       y = expression("Simulated value [pg m"^"\u22123"*"]"),
       shape = "Site type",
       color = "Site type") +
  theme(strip.text = element_text(size = 8),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text = element_text(size = 8),
        axis.title = element_text(size = 9),
        legend.key = element_blank(),
        legend.key.size = unit(0.3, units = "cm"), 
        legend.key.spacing.x = unit(0.7, "cm"),
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = "black", margin = margin(l = 0, unit = "cm")),
        legend.margin = margin(b = -0.25, unit = "cm"),
        legend.position = "top")

p2

png(paste0(path_figures, "/whole_period_individual_biases.png"), width = 260, height = 170, units = "mm", res = dpi_set)
print(p2)
dev.off()

# Time trend
# GOM
p3 <- ggplot(data = filter(yearly_filtered_individual, species == "GOM")) +
  geom_line(aes(x = year, y = mean, group = interaction(SiteName, type, pollutant_combined), colour = pollutant_combined, linetype = pollutant_combined)) +
  scale_color_manual(values = palette_timetrend_RM_individual) +
  scale_linetype_manual(values = c(2, 2, 1, 1, 1)) +
  scale_x_continuous(breaks = 2010:2020) +
  facet_wrap(~ SiteName, scales = "free_y", nrow = 5) +
  labs(y = expression("Concentration [pg m"^"\u22123"*"]"),
       title = "GOM trends") +
  ylim(0, NA) +
  theme(strip.text = element_text(size = 8),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.text.x = element_text(angle = 60, size = 7, hjust = 1),
        axis.text.y = element_text(size = 7),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 9),
        legend.key = element_blank(),
        legend.key.size = unit(0.5, units = "cm"), 
        legend.key.spacing.x = unit(0.7, "cm"),
        legend.spacing = unit(2, "cm"),
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = "black", margin = margin(l = 0, unit = "cm")),
        legend.margin = margin(b = -0.25, unit = "cm"),
        legend.position = "top")

p3

png(paste0(path_figures, "/GOM_timetrend_individual.png"), width = 260, height = 160, units = "mm", res = dpi_set)
print(p3)
dev.off()

p4 <- ggplot(data = filter(yearly_filtered_individual, species == "RM")) +
  geom_line(aes(x = year, y = mean, group = interaction(SiteName, type, pollutant_combined), colour = pollutant_combined, linetype = pollutant_combined)) +
  scale_color_manual(values = palette_timetrend_RM_individual) +
  scale_linetype_manual(values = c(2, 2, 1, 1, 1)) +
  scale_x_continuous(breaks = 2010:2020) +
  facet_wrap(~ SiteName, scales = "free_y", nrow = 5) +
  labs(y = expression("Concentration [pg m"^"\u22123"*"]"),
       title = "RM trends") +
  ylim(0, NA) +
  theme(strip.text = element_text(size = 8),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.text.x = element_text(angle = 60, size = 7, hjust = 1),
        axis.text.y = element_text(size = 7),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 9),
        legend.key = element_blank(),
        legend.key.size = unit(0.5, units = "cm"), 
        legend.key.spacing.x = unit(0.7, "cm"),
        legend.spacing = unit(2, "cm"),
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = "black", margin = margin(l = 0, unit = "cm")),
        legend.margin = margin(b = -0.25, unit = "cm"),
        legend.position = "top")

p4

png(paste0(path_figures, "/RM_timetrend_individual.png"), width = 260, height = 160, units = "mm", res = dpi_set)
print(p4)
dev.off()

###############################################
########   MAP PLOTS   ########################
###############################################
# Get lat × lon × time grids for each model
e_GEM_MACH <- expand.grid(lon_GEM_MACH, lat_GEM_MACH, time) %>%
  rename(lon = Var1, lat = Var2, time = Var3)
e_GEOS_Chem <- expand.grid(lon_GEOS_Chem, lat_GEOS_Chem, time) %>%
  rename(lon = Var1, lat = Var2, time = Var3)
e_WACCM <- expand.grid(lon_WACCM, lat_WACCM, time) %>%
  rename(lon = Var1, lat = Var2, time = Var3)

# Make dataframes for each variable and each model, together with observations,
GEM_observations_map <- observations_GEM %>%
  dplyr::select(Site,lon, lat, GEM) %>%
  group_by(Site, lon, lat) %>%
  summarise(pollutant = (mean(GEM, na.rm = TRUE))) %>%
  ungroup() %>%
  mutate(type = "measurements") %>%
  dplyr::select(-Site) %>%
  filter(!is.na(pollutant))
GEM_simulations_map_GEMMACH <- mutate(e_GEM_MACH, pollutant = as.vector(GEM_raw_GEM_MACH)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation/1000))
GEM_simulations_map_GEOSCHEM <- mutate(e_GEOS_Chem, pollutant = as.vector(GEM_raw_GEOS_Chem)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation/1000))
GEM_simulations_map_WACCM <- mutate(e_WACCM, pollutant = as.vector(GEM_raw_WACCM)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation/1000))  


RM_raw_GEM_MACH <- GOM_raw_GEM_MACH + PBM_raw_GEM_MACH
RM_raw_GEOS_Chem <- GOM_raw_GEOS_Chem + PBM_raw_GEOS_Chem
RM_raw_WACCM <- GOM_raw_WACCM + PBM_raw_WACCM

RM_observations_map <- observations %>%
  dplyr::select(SiteName,lon, lat, mean_RM_corrected) %>%
  group_by(SiteName, lon, lat) %>%
  summarise(pollutant = (mean(mean_RM_corrected, na.rm = TRUE))) %>%  # + mean(mean_PBM, na.rm = TRUE)
  ungroup() %>%
  mutate(type = "measurements") %>%
  dplyr::select(-SiteName)
RM_simulations_map_GEMMACH <- mutate(e_GEM_MACH, pollutant = as.vector(RM_raw_GEM_MACH)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation)) 
RM_simulations_map_GEOSCHEM <-  mutate(e_GEOS_Chem, pollutant = as.vector(RM_raw_GEOS_Chem)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation)) 
RM_simulations_map_WACCM <- mutate(e_WACCM, pollutant = as.vector(RM_raw_WACCM)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation)) 

WetDep_observations_map <- observations_WetDep %>%
  dplyr::select(SiteID,lon, lat, Obs) %>%
  group_by(SiteID, lon, lat) %>%
  summarise(pollutant = (mean(Obs, na.rm = TRUE))) %>%  # + mean(mean_PBM, na.rm = TRUE)
  ungroup() %>%
  mutate(type = "measurements") %>%
  dplyr::select(-SiteID)
WetDep_simulations_map_GEMMACH <- mutate(e_GEM_MACH, pollutant = as.vector(wethg_raw_GEM_MACH)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)
WetDep_simulations_map_GEOSCHEM <- mutate(e_GEOS_Chem, pollutant = as.vector(wethg_raw_GEOS_Chem)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)
WetDep_simulations_map_WACCM<- mutate(e_WACCM, pollutant = as.vector(wethg_raw_WACCM)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)

TotDep_simulations_map_GEMMACH <- mutate(e_GEM_MACH, pollutant = as.vector(TotDep_mean_GEM_MACH)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)
TotDep_simulations_map_GEOSCHEM <- mutate(e_GEOS_Chem, pollutant = as.vector(TotDep_mean_GEOS_Chem)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)
TotDep_simulations_map_WACCM <- mutate(e_WACCM, pollutant = as.vector(TotDep_mean_WACCM)) %>%
  group_by(lon, lat) %>%
  summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * 3.1536e16)

# Define a list of variables (GEM, RM, WetDep and TotDep) and corresponding models (GEM-MACH, GEOS-Chem, and WACCM) for looping
# Also define which observations correspond to which variable and define some parameters for plotting that are specific for each variable
variables <- list(
  WetDep = list(
    GEM_MACH = WetDep_simulations_map_GEMMACH,
    GEOS_Chem = WetDep_simulations_map_GEOSCHEM,
    WACCM = WetDep_simulations_map_WACCM,
    observations = WetDep_observations_map,
    breaks = custom_breaks_wetdep,
    label = bquote("Hg wet deposition [g km"^{-2}~" y"^{-1}*"]"),
    format = scales::number_format(accuracy = 1)
  ),
  TotDep = list(
    GEMMACH = TotDep_simulations_map_GEMMACH,
    GEOS_Chem = TotDep_simulations_map_GEOSCHEM,
    WACCM = TotDep_simulations_map_WACCM,
    observations = NULL,  # No observations for TotDep
    breaks = custom_breaks_totdep,
    label = bquote("Hg total deposition [g km"^{-2}~" y"^{-1}*"]"),
    format = scales::number_format(accuracy = 1)
  ),
  GEM = list(
    GEM_MACH = GEM_simulations_map_GEMMACH,
    GEOS_Chem = GEM_simulations_map_GEOSCHEM,
    WACCM = GEM_simulations_map_WACCM,
    observations = GEM_observations_map,
    breaks = custom_breaks_GEM,
    label = bquote("GEM concentration [ng m"^{-3}*"]"),
    format = scales::number_format(accuracy = 0.1)
  ),
  RM = list(
    GEM_MACH = RM_simulations_map_GEMMACH,
    GEOS_Chem = RM_simulations_map_GEOSCHEM,
    WACCM = RM_simulations_map_WACCM,
    observations = RM_observations_map,
    breaks = custom_breaks_RM,
    label = bquote("RM concentration [pg m"^{-3}*"]"),
    format = scales::number_format(accuracy = 1)
  )
)

# Coordination reference system for the plot (Robinson projection)
crsROBINSON <- "+proj=robin +datum=WGS84 +no_defs"

# World and rivers shapefiles
if(map_set[1] == "coastline"){
  world <- ne_coastline(scale = "large", returnclass = "sf")
} else {
  world <- ne_countries(scale = "large", returnclass = "sf")
}
world_sf <- world %>%
  st_transform(crs = crsROBINSON)
rivers_sf <- read_sf(path_rivers_shapefile) %>%
  st_transform(crs = crsROBINSON)

# Shapefile for model grid to obtain exact simulation polygons
model_grid_sf <- read_sf(path_polygons_shapefile) %>%
  st_set_crs(4326) %>%
  st_transform(crs = crsROBINSON)

# 12 maps are generated within the loop (each variable for each model); therefore, this step can take up to 5 minutes
for (var_name in names(variables)) {
  for (model_name in names(variables[[var_name]])) {
    if (model_name %in% c("breaks", "label", "format", "observations")) next
    
    plot_data <- rbind(variables[[var_name]]$observations, variables[[var_name]][[model_name]])
    
    # Handle binned data with custom breaks
    breaks_var <- variables[[var_name]]$breaks
    binned_data <- if (exists(deparse(substitute(breaks_var)))) {
      mutate(plot_data, bins = cut(pollutant, breaks = breaks_var, right = TRUE))
    } else {
      mutate(plot_data, bins = cut(pollutant, breaks = 8, right = TRUE))
    }
    
    binned_data_model <- subset(binned_data, type == "model")
    binned_data_measurements <- subset(binned_data, type == "measurements")
    
    # Convert data to sf for plotting
    model_sf <- st_as_sf(binned_data_model, coords = c("lon", "lat"), crs = 4326) %>%
      st_transform(crs = crsROBINSON)
    measurements_sf <- st_as_sf(binned_data_measurements, coords = c("lon", "lat"), crs = 4326) %>%
      st_transform(crs = crsROBINSON)
    
    polygons_sf <- st_join(model_grid_sf, model_sf, join = st_intersects)
    
    # Generate plot
    p <- ggplot() +
      geom_sf(data = polygons_sf, aes(fill = bins, color = bins)) +
      geom_sf(data = rivers_sf, color = "grey30", linewidth = 0.3) +
      geom_sf(data = world_sf, fill = NA, color = "black", linewidth = 0.4)
    
    # Add observations data only if it is available
    if (!is.null(variables[[var_name]]$observations)) {
      p <- p + geom_sf(data = measurements_sf, aes(fill = bins), size = 3, shape = 21, stroke = 0.7)
    }
    
    p <- p + 
      scale_fill_manual(labels = variables[[var_name]]$format, na.value = "white", values = palette_map) +
      scale_color_manual(na.value = "white", values = palette_map) +
      theme(legend.direction = "horizontal", legend.position = "bottom",
            legend.key.width = unit(1.7,"cm"), legend.key.height = unit(0.45,"cm"),
            legend.title = element_text(size = 12, hjust = 0.5),
            legend.text = element_text(size = 11),
            legend.margin = margin(0, 0, 0, 0),
            legend.box.spacing = unit(0, "pt"),
            axis.title = element_blank(),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            panel.background = element_blank()) +
      guides(fill = guide_colorsteps(title.position = "top"), color = guide_none()) +
      labs(fill = variables[[var_name]]$label)
    
    # Save the plot
    png(paste0(path_figures, "/", var_name, "_", model_name, "_map.png"), width = 220, height = 160, units = "mm", res = dpi_set)
    print(p)
    dev.off()
    knitr::plot_crop(paste0(path_figures, "/", var_name, "_", model_name, "_map.png"))
    
    print(paste0("Saved plot ", var_name, "_", model_name, "_map.png to destination: ", path_figures))
  }
}
