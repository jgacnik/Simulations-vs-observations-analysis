#################################################################################
# ANALYSIS AND VISUALIZATION OF NETCDF MODEL OUTPUTS & TEXTFILE OBSERVATIONS DATA
# DATA USED: MODEL ENSEMBLE DATA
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
dpi_set <- as.numeric(params$dpi_set)
map_set <- parse_vector(params$map_set)
unit_equation <- as.numeric(params$unit_equation)
palette_map <- parse_vector(params$palette_map)
palette_biases_yearly <- parse_vector(params$palette_biases_yearly)
palette_biases_period <- parse_vector(params$palette_biases_period)
palette_timetrend_RM <- parse_vector(params$palette_timetrend_RM)
palette_timetrend_all <- parse_vector(params$palette_timetrend_all)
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
path_figure <- file.path(path_figures, paste(figure_filename,".",figure_type, sep = ""))

####################################################################
# MODEL ENSEMBLE FILES #
####################################################################
# Define model IDs and corresponding output variable names
model_ids_ensemble <- c(1, 2, 3, 4, 5, 12:18)
var_names_ensemble <- c("GOM_raw", "PBM_raw", "GOM_std", "PBM_std", "RM_std",
               "WetDep_mean", "WetDep_std", "GEM_mean", "GEM_std",
               "dryhg0_mean", "dryhg2_mean", "dryhgp_mean")

# Open NetCDF files and extract the second variable in each
model_data_list_ensemble <- list()
for (i in seq_along(model_ids_ensemble)) {
  id <- model_ids_ensemble[i]
  varname <- var_names_ensemble[i]
  path <- get(paste0("path_model_", id))
  nc <- nc_open(filename = path)
  
  if (id == 1) {
    lon <- ncvar_get(nc, "lon")
    lat <- ncvar_get(nc, "lat")
    time <- ncvar_get(nc, "time")
  }
  
  model_data_list_ensemble[[varname]] <- ncvar_get(nc, names(nc$var[2]),
                                          start = c(1, 1, 1), count = c(-1, -1, -1))
  nc_close(nc)
}

# Extract individual variables from the list
list2env(model_data_list_ensemble, envir = .GlobalEnv)

# Derived calculations
dryhg_mean <- dryhg0_mean + dryhg2_mean + dryhgp_mean
TotDep_mean <- WetDep_mean + dryhg_mean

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

# Note that the observations for WetDep have a yearly resolution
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
  )) %>%
  mutate(time = as.Date(paste(Year, "01", "01", sep = "-"))) 

####################################################################
# START OF MAKING A MATCHED OBSERVATION-SIMULATION PAIRS DATAFRAME #
####################################################################
origin_date <- ymd_hms("2001-01-01 00:00:00") # Time units of MCHgMAP netCDFs are in "days since 2001-01-01 00:00:00", for conversion to YMD format 
time_converted <- as.Date(origin_date + days(time))

###################################################################
#########     ENSEMBLE      #######################################
#########       GOM         #######################################
###################################################################
simulated_GOM_mean <- (GOM_raw) * unit_equation
simulated_GOM_std <- (GOM_std) * unit_equation
simulated_PBM_mean <- (PBM_raw) * unit_equation
simulated_PBM_std <- (PBM_std) * unit_equation
simulated_RM_mean <- (GOM_raw + PBM_raw) * unit_equation
simulated_RM_std <- (RM_std) * unit_equation
simulated_WetDep_mean <- WetDep_mean  # UNIT TRANSFORMATION LATER
simulated_WetDep_std <- WetDep_std  # UNIT TRANSFORMATION LATER
simulated_GEM_mean <- GEM_mean * unit_equation / 1000
simulated_GEM_std <- GEM_std * unit_equation / 1000

# Make a dataframe from lon, lat, and pollutant array
simulated_GOM_mean_df <- expand_simulation(as.vector(simulated_GOM_mean), lon, lat, time)
simulated_GOM_std_df <- expand_simulation(as.vector(simulated_GOM_std), lon, lat, time)
simulated_PBM_mean_df <- expand_simulation(as.vector(simulated_PBM_mean), lon, lat, time)
simulated_PBM_std_df <- expand_simulation(as.vector(simulated_PBM_std), lon, lat, time)
simulated_RM_mean_df <- expand_simulation(as.vector(simulated_RM_mean), lon, lat, time)
simulated_RM_std_df <- expand_simulation(as.vector(simulated_RM_std), lon, lat, time)
simulated_WetDep_mean_df <- expand_simulation(as.vector(simulated_WetDep_mean), lon, lat, time)
simulated_WetDep_std_df <- expand_simulation(as.vector(simulated_WetDep_std), lon, lat, time)
simulated_GEM_mean_df <- expand_simulation(as.vector(simulated_GEM_mean), lon, lat, time)
simulated_GEM_std_df <- expand_simulation(as.vector(simulated_GEM_std), lon, lat, time)

# Merge simulated mean with simulated std.
# Again a bit different for WetDep since the data needs to be in yearly format to match yearly observations
simulations_GOM <- left_join(simulated_GOM_mean_df, simulated_GOM_std_df)
simulations_PBM <- left_join(simulated_PBM_mean_df, simulated_PBM_std_df)
simulations_RM <- left_join(simulated_RM_mean_df, simulated_RM_std_df)
simulations_WetDep <- left_join(simulated_WetDep_mean_df, simulated_WetDep_std_df) %>%  # !!!This step can take a minute or two!!!
  mutate(Year = year(time)) %>%
  group_by(lon, lat, Year) %>%
  summarise(simulated_mean = mean(simulated_mean, na.rm = TRUE) * 3.1536e16,
            simulated_std = mean(simulated_std, na.rm = TRUE) * 3.1536e16, .groups = 'drop') %>%
  mutate(time = as.Date(paste(Year, "01", "01", sep = "-")))
simulations_GEM <- left_join(simulated_GEM_mean_df, simulated_GEM_std_df)

# Match model to observations. !!! CAN TAKE A FEW MINUTES!!!
GOM_observations_matched <- match_model_to_obs(simulations_GOM, observations, "GOM", include_std = TRUE)
PBM_observations_matched <- match_model_to_obs(simulations_PBM, observations, "PBM", include_std = TRUE)
RM_observations_matched <- match_model_to_obs(simulations_RM, observations, "RM", include_std = TRUE)
WetDep_observations_matched <- match_model_to_obs(simulations_WetDep, observations_WetDep, "WetDep", include_std = TRUE)
GEM_observations_matched <- match_model_to_obs(simulations_GEM, observations_GEM, "GEM", include_std = TRUE)

# Combine all time slices
GOM_observations_matched <- bind_rows(GOM_observations_matched) %>%
  mutate(time = as.Date(time))
PBM_observations_matched <- bind_rows(PBM_observations_matched) %>%
  mutate(time = as.Date(time))
RM_observations_matched <- bind_rows(RM_observations_matched) %>%
  mutate(time = as.Date(time))
WetDep_observations_matched <- bind_rows(WetDep_observations_matched) %>%
  rename(mean_WetDep = Obs)
GEM_observations_matched <- bind_rows(GEM_observations_matched) %>%
  mutate(time = as.Date(time)) %>%
  filter(!is.na(GEM)) %>%
  rename(mean_GEM = GEM)

###################################################################
#########     FINAL JOIN  ENSEMBLE RM   ###########################
###################################################################
# Merge the matched data frames
full_results <- GOM_observations_matched %>%
  full_join(PBM_observations_matched, by = c("SiteID", "SiteName", "Site_class", "time", "lon", "lat", "mean_GOM", "mean_PBM", "mean_RM", "std_GOM", "std_PBM", "std_RM", "O3", "pressure_modelled", "ozone_modelled", "specific_humidity", "GOM_underestimation_factor", "mean_GOM_corrected", "mean_RM_corrected")) %>%
  full_join(RM_observations_matched, by = c("SiteID", "SiteName", "Site_class", "time", "lon", "lat", "mean_GOM", "mean_PBM", "mean_RM", "std_GOM", "std_PBM", "std_RM", "O3", "pressure_modelled", "ozone_modelled", "specific_humidity", "GOM_underestimation_factor", "mean_GOM_corrected", "mean_RM_corrected")) %>%
  left_join(GEM_observations_matched %>% dplyr::select(SiteID, time, mean_GEM, mean_GEM_simulated, std_GEM_simulated), by = c("SiteID", "time")) %>%
  mutate(Year = year(time)) %>%
  left_join(WetDep_observations_matched %>% dplyr::select(SiteID, Year, mean_WetDep, mean_WetDep_simulated, std_WetDep_simulated), by = c("SiteID", "Year")) %>%
  rename("mean_GOM_observed" = mean_GOM,
         "mean_PBM_observed" = mean_PBM,
         "mean_RM_observed" = mean_RM,
         "mean_GEM_observed" = mean_GEM,
         "mean_WetDep_observed" = mean_WetDep,
         "mean_GOM corrected_observed" = mean_GOM_corrected,
         "mean_RM corrected_observed" = mean_RM_corrected,
         "std_GOM_observed" = std_GOM,
         "std_PBM_observed" = std_PBM,
         "std_RM_observed" = std_RM) %>%
  mutate("mean_GOM corrected_simulated" = mean_GOM_simulated,
         "mean_RM corrected_simulated" = mean_RM_simulated,
         "std_GOM corrected_simulated" = std_GOM_simulated,
         "std_RM corrected_simulated" = std_RM_simulated,
         "std_GOM corrected_observed" = std_GOM_observed,
         "std_RM corrected_observed" = std_RM_observed) %>%
  mutate(Site_class = case_when(
    SiteID == "Hedo" ~ "R",
    SiteID == "Oga" ~ "R",
    SiteID == "DE0002R" ~ "R",
    SiteID == "GB0048R" ~ "R",
    TRUE ~ Site_class
  )) %>%
  arrange(SiteName) %>%
  pivot_longer(cols = starts_with(c("mean_", "std_")), 
               names_to = c("stat", "pollutant", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = c("stat", "measure"),
              values_from = value,
              names_glue = "{measure} {stat}")

matched_for_filter <- read.csv(file = path_matched) 

matched_unique <- matched_for_filter %>%
  rename(lat = Latitude, lon = Longitude) %>%
  left_join(GOM_observations_matched %>% dplyr::select(SiteID, SiteName, Site_class), by = "SiteID") %>%
  distinct()

time_grid <- bind_rows(
  GEM_observations_matched %>% dplyr::select(SiteID, time),
  GOM_observations_matched %>% dplyr::select(SiteID, time),
  PBM_observations_matched %>% dplyr::select(SiteID, time),
  RM_observations_matched %>% dplyr::select(SiteID, time)) %>% 
  mutate(Year = year(time)) %>%
  mutate(time = as.Date(time)) %>%
  distinct()

WetDep_monthly <- WetDep_observations_matched %>%
  dplyr::select(SiteID, Year) %>%
  distinct() %>%
  mutate(dummy = 1) %>%
  crossing(month = 1:12) %>%  # create all months for each SiteID-Year
  mutate(time = as.Date(paste(Year, month, "01", sep = "-"))) %>%
  dplyr::select(SiteID, Year, time)

date_site_grid <- bind_rows(
  time_grid,          # from all time-based datasets
  WetDep_monthly      # monthly-padded WetDep entries
) %>% distinct() %>%
  left_join(matched_unique %>% dplyr::select(SiteID, SiteName, lat, lon, Site_class), by = "SiteID")

full_results_2 <- date_site_grid %>%
  left_join(GOM_observations_matched %>%
              dplyr::select(-c("SiteName", "Site_class", "lon", "lat")),
            by = c("SiteID", "time")) %>%
  left_join(PBM_observations_matched %>%
              dplyr::select("SiteID", "time", "mean_PBM_simulated", "std_PBM_simulated"), 
            by = c("SiteID", "time")) %>%
  left_join(RM_observations_matched %>%
              dplyr::select("SiteID", "time", "mean_RM_simulated", "std_RM_simulated"), 
            by = c("SiteID", "time")) %>%
  left_join(GEM_observations_matched %>% dplyr::select(SiteID, time, mean_GEM, mean_GEM_simulated, std_GEM_simulated), by = c("SiteID", "time")) %>%
  mutate(Year = year(time)) %>%
  left_join(WetDep_observations_matched %>% dplyr::select(SiteID, Year, mean_WetDep, mean_WetDep_simulated, std_WetDep_simulated), by = c("SiteID", "Year")) %>%
  rename("mean_GOM_observed" = mean_GOM,
         "mean_PBM_observed" = mean_PBM,
         "mean_RM_observed" = mean_RM,
         "mean_GEM_observed" = mean_GEM,
         "mean_WetDep_observed" = mean_WetDep,
         "mean_GOM corrected_observed" = mean_GOM_corrected,
         "mean_RM corrected_observed" = mean_RM_corrected,
         "std_GOM_observed" = std_GOM,
         "std_PBM_observed" = std_PBM,
         "std_RM_observed" = std_RM) %>%
  mutate("mean_GOM corrected_simulated" = mean_GOM_simulated,
         "mean_RM corrected_simulated" = mean_RM_simulated,
         "std_GOM corrected_simulated" = std_GOM_simulated,
         "std_RM corrected_simulated" = std_RM_simulated,
         "std_GOM corrected_observed" = std_GOM_observed,
         "std_RM corrected_observed" = std_RM_observed) %>%
  mutate(Site_class = case_when(
    SiteID == "Hedo" ~ "R",
    SiteID == "Oga" ~ "R",
    SiteID == "DE0002R" ~ "R",
    SiteID == "GB0048R" ~ "R",
    TRUE ~ Site_class
  )) %>%
  arrange(SiteName) %>%
  pivot_longer(cols = starts_with(c("mean_", "std_")), 
               names_to = c("stat", "pollutant", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  semi_join(matched_for_filter, by = "SiteID") %>%
  pivot_wider(names_from = c("stat", "measure"),
              values_from = value,
              names_glue = "{measure} {stat}")

full_results_yearly_summary <- full_results %>%
  #filter(SiteName != "Birmingham" & SiteName != "Salt Lake City") %>%
  mutate(Site_class = case_when(
    Site_class == "U" ~ "Urban",
    Site_class == "I" ~ "Rural/isolated",
    Site_class == "S" ~ "Suburban",
    Site_class == "R" ~ "Rural/isolated",
    TRUE ~ Site_class),
    year = year(time)) %>%
  filter(Site_class != "Urban" & SiteID != "HI00") %>% # TAKE CARE OF THIS FILTER. 
  group_by(SiteID, SiteName, Site_class, lon, lat, year, pollutant) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  group_by(pollutant) %>%
  mutate(mean_bias = mean(((simulated_mean - observed_mean)/observed_mean)*100, na.rm = TRUE),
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

full_results_summary <- full_results %>%
  #filter(SiteName != "Birmingham" & SiteName != "Salt Lake City") %>%
  mutate(Site_class = case_when(
    Site_class == "U" ~ "Urban",
    Site_class == "I" ~ "Rural/isolated",
    Site_class == "S" ~ "Suburban",
    Site_class == "R" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  filter(Site_class != "Urban" & SiteID != "HI00") %>% # TAKE CARE OF THIS FILTER
  group_by(pollutant) %>%
  mutate(mean_bias = ((mean(`simulated mean`, na.rm = TRUE) - mean(`observed mean`, na.rm = TRUE))/mean(`observed mean`, na.rm = TRUE))*100,
         pearson_corr = cor(`observed mean`, `simulated mean`, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(`observed mean` ~ `simulated mean`))$r.squared,
  ) %>%
  ungroup() %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, mean_bias, pearson_corr, r_squared) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant)) %>%
  mutate(species = case_when(
    pollutant == "GEM" ~ "GEM",
    pollutant == "WetDep" ~ "WetDep",
    TRUE ~ species
  )) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  filter(species != "PBM")


yearly_for_filter <- read.csv(file = path_years)

yearly_filtered_results <- full_results %>%
  semi_join(yearly_for_filter, by = "SiteID") %>% # Here is the year span >= 5 filter
  mutate(year = year(time),
         month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(n_months = n_distinct(month), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  ungroup() %>%
  dplyr::select(-n_months) %>%
  inner_join(
    full_results %>% mutate(year = year(time)),
    by = c("pollutant", "year", "SiteID", "SiteName", "Site_class", "lon", "lat")
  ) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std, simulated_std), names_to = c("type", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = "measure", values_from = "value") %>%
  mutate(year = as.numeric(as.character(year))) %>%
  filter(pollutant != "PBM") %>% 
  mutate(species = "") %>%
  mutate(species = case_when(
    grepl("GOM", pollutant) ~ "GOM",
    grepl("RM", pollutant) ~ "RM",
    grepl("GEM", pollutant) ~ "GEM",
    grepl("WetDep", pollutant) ~ "WetDep",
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
    "Mauna Loa (N. America)",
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
    "RM simulated",
    "GEM simulated",
    "GEM observed",
    "WetDep simulated",
    "WetDep observed"
  )))

yearly_filtered_results_variables <- yearly_filtered_results %>%
  semi_join(matched_for_filter, by = "SiteID")

yearly_filtered_results_variables_2 <- full_results_2 %>%
  semi_join(yearly_for_filter, by = "SiteID") %>% # Here is the year span >= 5 filter
  mutate(year = year(time),
         month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(n_months = n_distinct(month[!is.na(`observed mean`)]), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  ungroup() %>%
  dplyr::select(-n_months) %>%
  inner_join(
    full_results_2 %>% mutate(year = year(time)),
    by = c("pollutant", "year", "SiteID", "SiteName", "Site_class", "lon", "lat")
  ) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std, simulated_std), names_to = c("type", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = "measure", values_from = "value") %>%
  mutate(year = as.numeric(as.character(year))) %>%
  filter(pollutant != "PBM") %>% 
  mutate(species = "") %>%
  mutate(species = case_when(
    grepl("GOM", pollutant) ~ "GOM",
    grepl("RM", pollutant) ~ "RM",
    grepl("GEM", pollutant) ~ "GEM",
    grepl("WetDep", pollutant) ~ "WetDep",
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
    "Mauna Loa (N. America)",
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
    "RM simulated",
    "GEM simulated",
    "GEM observed",
    "WetDep simulated",
    "WetDep observed"
  ))) 

period_filtered_results <- filter(full_results, !(pollutant %in% c("GEM", "WetDep")) & SiteID != "HI00") %>%
  mutate(year = year(time),
         month = month(time)) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  summarise(n_months = n_distinct(month), .groups = "drop") %>%
  filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  ungroup() %>%
  dplyr::select(-n_months) %>%
  inner_join(
    full_results %>% mutate(year = year(time)),
    by = c("pollutant", "year", "SiteID", "SiteName", "Site_class", "lon", "lat")
  ) %>%
  mutate(pollutant = case_when(
    pollutant == "GOM" ~ "GOM original",
    pollutant == "RM" ~ "RM original",
    TRUE ~ pollutant
  )) %>%
  group_by(SiteID, SiteName, Site_class, lon, lat, pollutant) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std, simulated_std), names_to = c("type", "measure"), 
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
    "Mauna Loa",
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

annotation_df <- period_filtered_results %>%
  group_by(species) %>%
  summarise(y_position = ((min(mean) + max(mean))/1.8)) %>%
  ungroup()

background_df <- period_filtered_results %>%
  group_by(continent) %>%
  summarise(
    xmin = min(seq_along(unique(SiteName))) - 0.5,
    xmax = max(seq_along(unique(SiteName))) + 0.5,
    .groups = "drop"
  ) %>%
  mutate(ymin = -Inf, ymax = Inf)

period_filtered_results <- period_filtered_results %>%
  left_join(annotation_df, by = "species") %>%
  left_join(background_df, by = "continent")


full_results_excel <- full_results %>%
  #filter(SiteName != "Birmingham" & SiteName != "Salt Lake City") %>%
  group_by(pollutant) %>%
  summarise(mean_bias = mean(((`simulated mean` - `observed mean`)/`simulated mean`)*100),
         pearson_corr = cor(`observed mean`, `simulated mean`, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(`observed mean` ~ `simulated mean`))$r.squared,
         mean_simulated = mean(`simulated mean`),
         mean_observed = mean(`observed mean`),
         median_simulated = median(`simulated mean`),
         median_observed = median(`observed mean`)) %>%
  filter(pollutant != "PBM")

# write.csv(full_results_excel, "results.csv", row.names = FALSE)

###################################################################
#########      ENSEMBLE RM PLOTS         ##########################
###################################################################
# BIAS PLOTS
# Plot yearly means and biases
p1 <- ggplot(data = filter(full_results_yearly_summary, pollutant %in% c("GOM original", "GOM corrected", "RM original", "RM corrected") & SiteID != "HI00")) +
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
  facet_wrap(~ pollutant) +
  scale_x_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) +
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
        aspect.ratio = 1)

p1

png(paste0(path_figures, "/yearly_mean_biases_RM.png"), width = 150, height = 130, units = "mm", res = dpi_set)
print(p1)
dev.off()

# Plot whole period means and biases
p2 <- ggplot(data = filter(full_results_summary, pollutant %in% c("GOM original", "GOM corrected", "RM original", "RM corrected") & SiteID != "HI00")) +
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
  facet_wrap(~ pollutant) +
  scale_x_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) +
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
        aspect.ratio = 1,
        legend.position = "top")

p2

png(paste0(path_figures, "/whole_period_biases_RM.png"), width = 150, height = 130, units = "mm", res = dpi_set)
print(p2)
dev.off()

# Time trend
# GOM
p3 <- ggplot(data = filter(yearly_filtered_results, species == "GOM")) +
  geom_line(aes(x = year, y = mean, group = interaction(SiteName, pollutant, type), colour = pollutant)) +
  geom_ribbon(data = filter(yearly_filtered_results, type == "simulated" & grepl("GOM", pollutant)), aes(x = year, y = mean, ymin = mean - std, ymax = mean + std), alpha = 0.15) +
  scale_color_manual(values = palette_timetrend_RM) +
  scale_x_continuous(breaks = 2010:2020) +
  facet_wrap(~ SiteName, scales = "free_y", nrow = 5) +
  labs(y = expression("Concentration [pg m"^"\u22123"*"]")) +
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

png(paste0(path_figures, "/GOM_timetrend_plot.png"), width = 260, height = 160, units = "mm", res = dpi_set)
print(p3)
dev.off()

# RM
p4 <- ggplot(data = filter(yearly_filtered_results, species == "RM")) +
  geom_line(aes(x = year, y = mean, group = interaction(SiteName, pollutant, type), colour = pollutant)) +
  geom_ribbon(data = filter(yearly_filtered_results, type == "simulated" & grepl("RM", pollutant)), aes(x = year, y = mean, ymin = mean - std, ymax = mean + std), alpha = 0.15) +
  scale_color_manual(values = palette_timetrend_RM) +
  scale_x_continuous(breaks = 2010:2020) +
  facet_wrap(~ SiteName, scales = "free_y", ncol = 4) +
  ylim(0, NA) + 
  labs(y = expression("Concentration [pg m"^"\u22123"*"]")) +
  theme(strip.text = element_text(size = 8, margin = margin(0.06, 0, 0.06, 0, unit = "cm")),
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

png(paste0(path_figures, "/RM_timetrend_plot.png"), width = 220, height = 180, units = "mm", res = dpi_set)
print(p4)
dev.off()

# Whole period BARGRAPH
# ALL
p5 <- ggplot() +
  geom_rect(data = data.frame(x = 1), xmin = 0, xmax = 20.5, ymin = -Inf, ymax = +Inf, fill = "blue", alpha = 0.1, inherit.aes = FALSE) +
  geom_rect(data = data.frame(x = 1), xmin = 20.5, xmax = 22.5, ymin = -Inf, ymax = +Inf, fill = "red", alpha = 0.1, inherit.aes = FALSE) +
  geom_rect(data = data.frame(x = 1), xmin = 22.5, xmax = +Inf, ymin = -Inf, ymax = +Inf, fill = "yellow", alpha = 0.1, inherit.aes = FALSE) +
  geom_col(data = filter(period_filtered_results, type == "simulated"), aes(x = SiteName, y = mean), width = 0.7) +
  geom_errorbar(data = filter(period_filtered_results, type == "simulated"), aes(x = SiteName, ymin = mean - std, ymax = mean + std), width = 0.6) +
  geom_point(data = filter(period_filtered_results, type == "observed"), aes(SiteName, y = mean, color = is.corrected, shape = Site_class), size = 2) +
  geom_vline(xintercept = 20.5) +
  geom_vline(xintercept = 22.5) +
  geom_text(data = filter(period_filtered_results), aes(x = x_position, y = y_position, label = continent), angle = 90, check_overlap = TRUE) + 
  scale_color_manual(values = c("#2c7fb8", "#d95f0e")) +
  facet_wrap(~ species, scales = "free_y", nrow = 2) +
  labs(y = expression("Concentration [pg m"^"\u22123"*"]")) +
  theme(strip.text = element_text(size = 10, face = "bold"),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.text.x = element_text(angle = 60, size = 8, hjust = 1),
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
        plot.margin = margin(0, 0.5, 0.25, 0.5, "cm"),
        legend.position = "top")

p5

png(paste0(path_figures, "/barchart_plot.png"), width = 220, height = 160, units = "mm", res = dpi_set)
p5
dev.off()

# All variables (GOM, RM, GEM, WetDep)
yearly_filtered_results_variables_2 <- yearly_filtered_results_variables_2 %>%
  mutate(data_type = case_when(
    grepl("corrected", pollutant) ~ "Corrected observed",
    grepl("simulated", pollutant) ~ "Simulated",
    grepl("original", pollutant) ~ "Original observed",
    grepl("observed", pollutant) ~ "Original observed",
    TRUE ~ pollutant
  )) %>%
  mutate(data_type = factor(data_type, levels = c("Simulated", "Original observed", "Corrected observed")))
p6 <- ggplot() +
  geom_line(data = filter(yearly_filtered_results_variables_2, species != "GOM" & SiteID != "WI07"),
            aes(x = year, y = mean, colour = species, linetype = data_type)) +
  geom_ribbon(data = filter(yearly_filtered_results_variables_2, type == "simulated" & species != "GOM" & SiteID != "WI07"),
              aes(x = year, y = mean, ymin = mean - std, ymax = mean + std), alpha = 0.15) +
  scale_x_continuous(breaks = 2010:2020) +
  scale_linetype_manual(values = c(1, 2, 4)) + 
  scale_color_manual(values = palette_timetrend_all) +
  facet_wrap(SiteName ~ species, scales = "free_y", ncol = 3) +
  labs(y = expression("Concentrations: GEM [ng m"^"\u22123"*"], RM [pg m"^"\u22123"*"], WetDep [g m"^"\u22122"*" y"^"\u22121"*"]")) +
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

p6

png(paste0(path_figures, "/all_timetrend_new.png"), width = 220, height = 600, units = "mm", res = dpi_set)
p6
dev.off()

###################################################################
#########     ENSEMBLE WetDep BIASES     ##########################
###################################################################
full_results_WetDep <- WetDep_observations_matched %>%
  rename("observed mean" = mean_WetDep) %>%
  pivot_longer(cols = starts_with(c("mean_", "std_")), 
               names_to = c("stat", "pollutant", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = c("stat", "measure"),
              values_from = value,
              names_glue = "{measure} {stat}",
              values_fn = ~mean(.)) # REMOVE THIS LAST LINE WHEN YOU FIX THE Pallas Matolova SITE

full_results_yearly_summary_WetDep <- full_results_WetDep %>%
  group_by(lon, lat, Year, pollutant) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  group_by(pollutant) %>%
  mutate(mean_bias = mean(((simulated_mean - observed_mean)/observed_mean)*100, na.rm = TRUE),
         pearson_corr = cor(observed_mean, simulated_mean, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(observed_mean ~ simulated_mean))$r.squared) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant))

full_results_summary_WetDep <- full_results_WetDep %>%
  filter(!is.na(`observed mean`)) %>%
  group_by(pollutant) %>%
  mutate(mean_bias = ((mean(`simulated mean`, na.rm = TRUE) - mean(`observed mean`, na.rm = TRUE))/mean(`observed mean`, na.rm = TRUE))*100,
         pearson_corr = cor(`observed mean`, `simulated mean`, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(`observed mean` ~ `simulated mean`))$r.squared,
  ) %>%
  ungroup() %>%
  group_by(lon, lat, pollutant, mean_bias, pearson_corr, r_squared) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE)) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant)) %>%
  mutate(species = case_when(
    pollutant == "WetDep" ~ "WetDep",
    TRUE ~ species))

p1_WetDep <- ggplot(data = full_results_yearly_summary_WetDep) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 2, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.5, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean, color = as.factor(Year))) +
  annotate(geom = "text", x = 25, y = 28, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 40, y = 18, label = "1:2", size = 3.2) +
  annotate(geom = "text", x = 20, y = 45, label = "2:1", size = 3.2) +
  geom_text(aes(x = 7.5, y = 40, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 7.5, y = 35, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 7.5, y = 30, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  scale_color_manual(values = palette_biases_yearly) +
  facet_wrap(~pollutant) +
  scale_x_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) +
  labs(x = expression("Observed value [g km"^"\u22122"*" y"^"\u22121"*"]"),
       y = expression("Simulated value [g km"^"\u22122"*" y"^"\u22121"*"]"),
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
        aspect.ratio = 1,
        legend.position = "top",
        legend.direction = "horizontal")

p1_WetDep

png(paste0(path_figures, "/yearly_mean_biases_WetDep.png"), width = 110, height = 120, units = "mm", res = dpi_set)
print(p1_WetDep)
dev.off()

p2_WetDep <- ggplot(data = full_results_summary_WetDep) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 2, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.5, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean)) +
  annotate(geom = "text", x = 25, y = 28, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 40, y = 18, label = "1:2", size = 3.2) +
  annotate(geom = "text", x = 20, y = 45, label = "2:1", size = 3.2) +
  geom_text(aes(x = 7.5, y = 40, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 7.5, y = 35, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 7.5, y = 30, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  scale_color_brewer(palette = "RdBu") +
  facet_wrap(~pollutant) +
  scale_x_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 60), labels = ~sub("-", "\u2212", .x)) +
  labs(x = expression("Observed value [g km"^"\u22122"*" y"^"\u22121"*"]"),
       y = expression("Simulated value [g km"^"\u22122"*" y"^"\u22121"*"]"),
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
        aspect.ratio = 1,
        legend.position = "top",
        legend.direction = "horizontal")

p2_WetDep

png(paste0(path_figures, "/period_mean_biases_WetDep.png"), width = 110, height = 110, units = "mm", res = dpi_set)
print(p2_WetDep)
dev.off()

###################################################################
#########     ENSEMBLE GEM BIASES        ##########################
###################################################################
full_results_GEM <- GEM_observations_matched %>%
  filter(!is.na(mean_GEM)) %>%
  mutate(Year = year(time)) %>%
  rename("mean_GEM_observed" = mean_GEM) %>%
  arrange(Site) %>%
  pivot_longer(cols = starts_with(c("mean_", "std_")), 
               names_to = c("stat", "pollutant", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = c("stat", "measure"),
              values_from = value,
              names_glue = "{measure} {stat}")

full_results_yearly_summary_GEM <- full_results_GEM %>%
  mutate(year = year(time)) %>%
  group_by(SiteID, Site, lon, lat, year, pollutant) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  group_by(pollutant) %>%
  mutate(mean_bias = mean(((simulated_mean - observed_mean)/observed_mean)*100, na.rm = TRUE),
         pearson_corr = cor(observed_mean, simulated_mean, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(observed_mean ~ simulated_mean))$r.squared) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant))

full_results_summary_GEM <- full_results_GEM %>%
  filter(!is.na(`observed mean`)) %>%
  group_by(pollutant) %>%
  mutate(mean_bias = ((mean(`simulated mean`, na.rm = TRUE) - mean(`observed mean`, na.rm = TRUE))/mean(`observed mean`, na.rm = TRUE))*100,
         pearson_corr = cor(`observed mean`, `simulated mean`, method = "pearson", use = "complete.obs"),
         r_squared = summary(lm(`observed mean` ~ `simulated mean`))$r.squared,
  ) %>%
  ungroup() %>%
  group_by(SiteID, Site, lon, lat, pollutant, mean_bias, pearson_corr, r_squared) %>%
  summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  mutate(type = "",
         species = "") %>%
  mutate(type = ifelse(grepl("corrected", pollutant), "corrected", "original"),
         species = gsub(" corrected", "", pollutant)) %>%
  mutate(species = case_when(
    pollutant == "GEM" ~ "GEM",
    TRUE ~ species))

p1_GEM <- ggplot(data = full_results_yearly_summary_GEM) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 2, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.5, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean, color = as.factor(year))) +
  annotate(geom = "text", x = 2.2, y = 2.5, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 2.5, y = 1, label = "1:2", size = 3.2) +
  annotate(geom = "text", x = 1.1, y = 2.5, label = "2:1", size = 3.2) +
  geom_text(aes(x = 3.5, y = 2.75, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 3.5, y = 2.5, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 3.5, y = 2.25, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  scale_color_manual(values = palette_biases_yearly) +
  facet_wrap(~pollutant) +
  scale_x_continuous(limits = c(0, 4.2), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 4.2), labels = ~sub("-", "\u2212", .x)) +
  labs(x = expression("Observed value [ng m"^"\u22123"*"]"),
       y = expression("Simulated value [ng m"^"\u22123"*"]"),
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
        aspect.ratio = 1,
        legend.position = "top",
        legend.direction = "horizontal")

p1_GEM

png(paste0(path_figures, "/yearly_mean_biases_GEM.png"), width = 110, height = 120, units = "mm", res = dpi_set)
print(p1_GEM)
dev.off()

p2_GEM <- ggplot(data = full_results_summary_GEM) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 2, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.5, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean)) +
  annotate(geom = "text", x = 2.2, y = 2.5, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 2.5, y = 1, label = "1:2", size = 3.2) +
  annotate(geom = "text", x = 1.1, y = 2.5, label = "2:1", size = 3.2) +
  geom_text(aes(x = 3.5, y = 2.75, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 3.5, y = 2.5, label = gsub("-", "\u2212", paste0("Pearson r: ", round(pearson_corr, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  geom_text(aes(x = 3.5, y = 2.25, label = gsub("-", "\u2212", paste0("R2: ", round(r_squared, 2)))), size = 8, size.unit = "pt", check_overlap = TRUE) +
  scale_color_brewer(palette = "RdBu") +
  facet_wrap(~pollutant) +
  scale_x_continuous(limits = c(0, 4.2), labels = ~sub("-", "\u2212", .x)) + 
  scale_y_continuous(limits = c(0, 4.2), labels = ~sub("-", "\u2212", .x)) +
  labs(x = expression("Observed value [ng m"^"\u22123"*"]"),
       y = expression("Simulated value [ng m"^"\u22123"*"]"),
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
        aspect.ratio = 1,
        legend.position = "top",
        legend.direction = "horizontal")

p2_GEM

png(paste0(path_figures, "/period_mean_biases_GEM.png"), width = 110, height = 110, units = "mm", res = dpi_set)
print(p2_GEM)
dev.off()
