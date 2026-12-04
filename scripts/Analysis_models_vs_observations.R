#################################################################################
# ANALYSIS AND VISUALIZATION OF NETCDF MODEL OUTPUTS & OBSERVATIONS DATA
# DATA USED: MODEL ENSEMBLE DATA - MCHgMAP ENSEMBLE, RM OBSERVATIONS
# AUTHOR: JAN GAČNIK, MAY 2025
# R version: 4.4.2
#################################################################################

#################################################################################
# Define paths, filenames, and parameters needed for analysis
#################################################################################
path_scripts <- "scripts"
path_data <- "data"
path_figures <- "figures"
path_tables <- "tables"
path_polygons_shapefile <- file.path("shapes", "geia(1x1).shp")
path_rivers_shapefile <- file.path("shapes", "MajorRivers.shp")
path_IPCC_shapefile <- file.path("shapes", "IPCC-WGI-reference-regions-v4.shp")

model_filenames <- c(
  "1" = "BASE_mean_vmrhg2_2010-2020.nc", # This should be mean GOM ensemble filename
  "2" = "BASE_mean_vmrhgp_2010-2020.nc", # This should be mean PBM ensemble filename
  "3" = "BASE_std_vmrhg2_2010-2020.nc", # This should be st. dev. GOM ensemble filename
  "4" = "BASE_std_vmrhgp_2010-2020.nc", # This should be st. dev. PBM ensemble filename
  "5" = "BASE_std_vmrrm_2010-2020.nc" # This should be st. dev. RM ensemble filename
)

measurements_filename <- "Supplementary_datasets.xlsx"
matched_filename <- "Observations_matched_sites.csv"
figure_type <- "png"
dpi_set <- 300
custom_breaks_RM <- c(0, 5, 10, 15, 20, 30, 50, 70, 1e6)
unit_equation <- 8832793013344000
map_set <- "coastline"
palette_map <- c("#bbcafe", "#61b1fe", "#007ff9", "#00ff00", "#ffff00", "#ffbf00", "#ff0000", "#820000")
palette_biases_yearly <- c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061")
palette_biases_period <- c("#f8766d", "#00bfc4")

# Derived paths
model_ids <- as.integer(names(model_filenames)) %>% sort()
for (id in names(model_filenames)) {
  assign(paste0("path_model_", id), file.path(path_data, model_filenames[[id]]))
}
path_measurements_rm <- file.path(path_data, measurements_filename)
path_matched         <- file.path(path_data, matched_filename)

# Install required packages, if they are missing (DO THIS STEP ONLY THE FIRST TIME)
required_packages <- c("readxl", "data.table", "RANN", "tidyverse", "rnaturalearth", "rnaturalearthdata", "devtools", "sf", "ncdf4", "knitr")
install.packages(setdiff(required_packages, rownames(installed.packages())), dependencies = TRUE, repos = "https://cloud.r-project.org")
lapply(c("devtools"),require, character.only = TRUE)
if (!requireNamespace("rnaturalearthhires", quietly = TRUE)) {
  remotes::install_github("ropensci/rnaturalearthhires")
}

# Load required packages and functions for the current session
lapply(c("readxl", "data.table", "RANN", "tidyverse", "rnaturalearth", "rnaturalearthdata", "rnaturalearthhires", "devtools", "sf", "ncdf4", "knitr"), require, character.only = TRUE)

# Read helper functions
source(file.path(path_scripts, "Functions.R"))

####################################################################
# MODEL ENSEMBLE FILE READING 
####################################################################
# Define model IDs and corresponding output variable names
model_ids_ensemble <- c(1, 2, 3, 4, 5)
var_names_ensemble <- c("GOM_raw", "PBM_raw", "GOM_std", "PBM_std", "RM_std")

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

####################################################################
# OBSERVATIONS
####################################################################
observation_renamed <- read_xlsx(path = path_measurements_rm, sheet = "RM denuder") %>% 
  dplyr::rename("Site_class" = SiteClass,
                "SiteID" = SiteCode,
                "mean_GOM" = `GOM [pg/m3]`,
                "mean_GOM_corrected" = `GOM corrected`,
                "mean_PBM" = `PBM [pg/m3]`,
                "mean_RM" = `RM [pg/m3]`,
                "mean_RM_corrected" = `RM corrected`,
                "O3" = `Ozone [ppb]`,
                "GOM_underestimation_factor" = `GOM underestimation factor`,
                "Specific_humidity" = `Specific humidity [g/kg]`,
                "time" = Date) %>% 
  mutate(time = as.Date(time, format = "%m/%d/%Y"),
         std_GOM = NA_real_,
         std_PBM = NA_real_,
         std_RM = NA_real_)

observations <- observation_renamed %>% 
  dplyr::filter(!(SiteName %in% c("Beltsville", "Grand Bay NERR Second Instrument", "Mauna Loa"))) %>%  # MAUNA LOA TAKEN OUT DUE TO ABNORMALLY HIGH VALUES - ELEVATED SITE
  dplyr::rename("lon" = Longitude,
                "lat" = Latitude)
  
anova_result <- aov(GOM_underestimation_factor ~ Site_class, data = observation_renamed)

observations_per_sitetype_stats <- observation_renamed %>% 
  dplyr::filter(!(SiteName %in% c("Beltsville", "Grand Bay NERR Second Instrument"))) %>% # Filter out where 2 instruments
  dplyr::group_by(Site_class) %>% 
  dplyr::summarise(n_observations = length(unique(SiteName)),
            median_bias_factor = median(GOM_underestimation_factor, na.rm = TRUE),
            Q1_bias_factor = quantile(GOM_underestimation_factor, 0.25, na.rm = TRUE),
            Q3_bias_factor = quantile(GOM_underestimation_factor, 0.75, na.rm = TRUE),
            median_GOM = median(mean_GOM, na.rm = TRUE),
            Q1_GOM = quantile(mean_GOM, 0.25, na.rm = TRUE),
            Q3_GOM = quantile(mean_GOM, 0.75, na.rm = TRUE),
            median_GOM_corrected = median(mean_GOM_corrected, na.rm = TRUE),
            Q1_GOM_corrected = quantile(mean_GOM_corrected, 0.25, na.rm = TRUE),
            Q3_GOM_corrected = quantile(mean_GOM_corrected, 0.75, na.rm = TRUE))

observations_per_site_stats <- observation_renamed %>% 
  dplyr::filter(!(SiteName %in% c("Beltsville", "Grand Bay NERR Second Instrument"))) %>% # Filter out where 2 instruments
  mutate(Site_class = case_when(
    Site_class == "R"  ~ "Rural",
    Site_class == "U"  ~ "Urban",
    Site_class == "S" ~ "Suburban",
    Site_class == "H" ~ "High-altitude",
    Site_class == "I" ~ "Isolated",
    TRUE ~ Site_class
  )) %>% 
  mutate(Region = case_when(
    SiteName == "Auchencorth Moss" | SiteName == "Waldhof" ~ "Europe",
    SiteName == "Japan - Cape Hedo" | SiteName == "Japan - Oga" ~ "East Asia",
    TRUE ~ "North America"
  )) %>% 
  group_by(SiteName) %>% 
  dplyr::summarise(Site_class = unique(Site_class),
                   Region = unique(Region),
                   median_bias_factor = median(GOM_underestimation_factor, na.rm = TRUE),
                   Q1_bias_factor = quantile(GOM_underestimation_factor, 0.25, na.rm = TRUE),
                   Q3_bias_factor = quantile(GOM_underestimation_factor, 0.75, na.rm = TRUE),
                   median_GOM = median(mean_GOM, na.rm = TRUE),
                   Q1_GOM = quantile(mean_GOM, 0.25, na.rm = TRUE),
                   Q3_GOM = quantile(mean_GOM, 0.75, na.rm = TRUE),
                   median_GOM_corrected = median(mean_GOM_corrected, na.rm = TRUE),
                   Q1_GOM_corrected = quantile(mean_GOM_corrected, 0.25, na.rm = TRUE),
                   Q3_GOM_corrected = quantile(mean_GOM_corrected, 0.75, na.rm = TRUE))

write.csv(observations_per_sitetype_stats, file = file.path(path_tables,"Supplemental_table_sitetype_stats.csv"), row.names = FALSE)
write.csv(observations_per_site_stats, file = file.path(path_tables,"Supplemental_table_site_stats.csv"), row.names = FALSE)

####################################################################
# START OF MAKING A MATCHED OBSERVATION-SIMULATION PAIRS DATAFRAME #
####################################################################
origin_date <- ymd_hms("2001-01-01 00:00:00") # Time units of MCHgMAP netCDFs are in "days since 2001-01-01 00:00:00", for conversion to YMD format 
time_converted <- as.Date(origin_date + days(time))

###################################################################
#########     ENSEMBLE      #######################################
#########        RM         #######################################
###################################################################
simulated_GOM_mean <- (GOM_raw) * unit_equation
simulated_GOM_std <- (GOM_std) * unit_equation
simulated_PBM_mean <- (PBM_raw) * unit_equation
simulated_PBM_std <- (PBM_std) * unit_equation
simulated_RM_mean <- (GOM_raw + PBM_raw) * unit_equation
simulated_RM_std <- (RM_std) * unit_equation

# Make a dataframe from lon, lat, and pollutant array
simulated_GOM_mean_df <- expand_simulation(as.vector(simulated_GOM_mean), lon, lat, time)
simulated_GOM_std_df <- expand_simulation(as.vector(simulated_GOM_std), lon, lat, time)
simulated_PBM_mean_df <- expand_simulation(as.vector(simulated_PBM_mean), lon, lat, time)
simulated_PBM_std_df <- expand_simulation(as.vector(simulated_PBM_std), lon, lat, time)
simulated_RM_mean_df <- expand_simulation(as.vector(simulated_RM_mean), lon, lat, time)
simulated_RM_std_df <- expand_simulation(as.vector(simulated_RM_std), lon, lat, time)

# Merge simulated mean with simulated std.
simulations_GOM <- left_join(simulated_GOM_mean_df, simulated_GOM_std_df)
simulations_PBM <- left_join(simulated_PBM_mean_df, simulated_PBM_std_df)
simulations_RM <- left_join(simulated_RM_mean_df, simulated_RM_std_df)

# Match model to observations. !!! CAN TAKE A FEW MINUTES!!!
GOM_observations_matched <- match_model_to_obs(simulations_GOM, observations, "GOM", include_std = TRUE)
PBM_observations_matched <- match_model_to_obs(simulations_PBM, observations, "PBM", include_std = TRUE)
RM_observations_matched <- match_model_to_obs(simulations_RM, observations, "RM", include_std = TRUE)

# Combine all time slices
GOM_observations_matched <- bind_rows(GOM_observations_matched) %>%
  mutate(time = as.Date(time))
PBM_observations_matched <- bind_rows(PBM_observations_matched) %>%
  mutate(time = as.Date(time))
RM_observations_matched <- bind_rows(RM_observations_matched) %>%
  mutate(time = as.Date(time))

###################################################################
#########     FINAL JOIN ALL RM         ###########################
###################################################################
# Merge the matched data frames
full_results <- GOM_observations_matched %>%
  full_join(PBM_observations_matched, by = c("SiteID", "SiteName", "Site_class", "time", "lon", "lat", "mean_GOM", "mean_PBM", "mean_RM", "std_GOM", "std_PBM", "std_RM", "O3", "GOM_underestimation_factor", "mean_GOM_corrected", "mean_RM_corrected")) %>%
  full_join(RM_observations_matched, by = c("SiteID", "SiteName", "Site_class", "time", "lon", "lat", "mean_GOM", "mean_PBM", "mean_RM", "std_GOM", "std_PBM", "std_RM", "O3", "GOM_underestimation_factor", "mean_GOM_corrected", "mean_RM_corrected")) %>%
  mutate(Year = year(time)) %>%
  dplyr::rename("mean_GOM_observed" = mean_GOM,
         "mean_PBM_observed" = mean_PBM,
         "mean_RM_observed" = mean_RM,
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
  dplyr::rename(lat = Latitude, lon = Longitude) %>%
  left_join(GOM_observations_matched %>% dplyr::select(SiteID, SiteName, Site_class), by = "SiteID") %>%
  distinct()

time_grid <- bind_rows(
  GOM_observations_matched %>% dplyr::select(SiteID, time),
  PBM_observations_matched %>% dplyr::select(SiteID, time),
  RM_observations_matched %>% dplyr::select(SiteID, time)) %>% 
  mutate(Year = year(time)) %>%
  mutate(time = as.Date(time)) %>%
  distinct()

date_site_grid <- bind_rows(
  time_grid,          # from all time-based datasets
) %>% distinct() %>%
  left_join(matched_unique %>% dplyr::select(SiteID, SiteName, lat, lon, Site_class), by = "SiteID")

full_results_summary <- full_results %>%
  mutate(Site_class = case_when(
    Site_class == "Isolated" ~ "Rural/isolated",
    Site_class == "Rural" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  dplyr::filter(Site_class != "Urban" & SiteID != "HI00") %>%  # Filter applied correctly
  dplyr::filter(!is.na(`observed mean`) & !is.na(`simulated mean`)) %>%  # Paired months only (observed and simulated values both present)
  dplyr::group_by(pollutant) %>%
  dplyr::summarise(
    mean_bias = ((mean(`simulated mean`, na.rm = TRUE) - mean(`observed mean`, na.rm = TRUE)) / mean(`observed mean`, na.rm = TRUE)) * 100,
    pearson_corr = cor(`observed mean`, `simulated mean`, method = "pearson", use = "complete.obs"),
    r_squared = summary(lm(`observed mean` ~ `simulated mean`))$r.squared,
    .groups = "drop"  # Dropping grouping after summarising
  ) %>%
  dplyr::left_join(full_results %>%  # Join back to original dataset for remaining operations
                     dplyr::select(SiteID, SiteName, Site_class, lon, lat, pollutant, `observed mean`, `observed std`, `simulated mean`, `simulated std`), 
                   by = "pollutant") %>%
  mutate(Site_class = case_when(
    Site_class == "Isolated" ~ "Rural/isolated",
    Site_class == "Rural" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  dplyr::group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, mean_bias, pearson_corr, r_squared) %>%
  dplyr::summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE),
    .groups = "drop"
  ) %>%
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
  dplyr::filter(species != "PBM" & Site_class != "Urban" & SiteID != "HI00") 

period_filtered_results <- dplyr::filter(full_results, SiteID != "HI00") %>%
  mutate(year = year(time),
         month = month(time)) %>%
  dplyr::group_by(SiteID, SiteName, Site_class, lon, lat, pollutant, year) %>%
  dplyr::summarise(n_months = n_distinct(month), .groups = "drop") %>%
  dplyr::filter(n_months >= 6 | SiteID == "GB0048R") %>% # TAKE CARE OF THIS FILTER. Here is the number of months with available measurements >=6 filter, EXCEPT FOR EMEP GB SITE
  dplyr::ungroup() %>%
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
  dplyr::group_by(SiteID, SiteName, Site_class, lon, lat, pollutant) %>%
  dplyr::summarise(
    observed_mean = mean(`observed mean`, na.rm = TRUE),
    observed_std = mean(`observed std`, na.rm = TRUE),
    simulated_mean = mean(`simulated mean`, na.rm = TRUE),
    simulated_std = mean(`simulated std`, na.rm = TRUE)) %>%
  pivot_longer(cols = c(observed_mean, simulated_mean, observed_std, simulated_std), names_to = c("type", "measure"), 
               names_sep = "_",
               values_to = "value") %>%
  pivot_wider(names_from = "measure", values_from = "value") %>%
  dplyr::filter(pollutant != "PBM") %>% 
  mutate(species = "") %>%
  mutate(species = case_when(
    grepl("GOM", pollutant) ~ "GOM",
    grepl("RM", pollutant) ~ "RM",
    TRUE ~ species
  )) %>%
  mutate(pollutant = paste(pollutant, type)) %>%
  dplyr::filter(!grepl("corrected simulated", pollutant)) %>%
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
    SiteName == "Amsterdam Island" ~ "Indian Ocean",
    TRUE ~ "N. America")) %>%
  mutate(SiteName = factor(SiteName, levels = c(
    "Alert",
    "Antelope Island",
    "Brigantine",
    "Bronx",
    "Canaan Valley Institute",
    "Elkhorn Slough",
    "Birmingham",
    "Grand Bay NERR",
    "Pensacola",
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
    "Oga",
    "Amsterdam Island"))) %>%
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
    Site_class == "Isolated" ~ "Rural/isolated",
    Site_class == "Rural" ~ "Rural/isolated",
    TRUE ~ Site_class
  )) %>%
  mutate(x_position = NA) %>%
  mutate(x_position = case_when(
    continent == "N. America" ~ 10,
    continent == "Europe" ~ 20,
    continent == "E. Asia" ~ 22,
    continent == "Indian Ocean" ~ 24,
    TRUE ~ x_position
  ))

annotation_df <- period_filtered_results %>%
  dplyr::group_by(species) %>%
  dplyr::summarise(y_position = ((min(mean) + max(mean))/1.5)) %>%
  dplyr::ungroup()

background_df <- period_filtered_results %>%
  dplyr::group_by(continent) %>%
  dplyr::summarise(
    xmin = min(seq_along(unique(SiteName))) - 0.5,
    xmax = max(seq_along(unique(SiteName))) + 0.5,
    .groups = "drop"
  ) %>%
  mutate(ymin = -Inf, ymax = Inf)

period_filtered_results <- period_filtered_results %>%
  left_join(annotation_df, by = "species") %>%
  left_join(background_df, by = "continent")

# Modelling data grouped by IPCC regions and continents, statistics
IPCC <- read_sf(path_IPCC_shapefile) %>% 
  st_transform(crs = 4326)

IPCC_simplified <- read_sf(path_IPCC_shapefile) %>%
  select(Continent, Type, Name, Acronym) %>%
  st_make_valid() %>%
  st_transform(8857) %>% # Equal Earth
  st_simplify(dTolerance = 5000)

# SLOW STEP, CAN TAKE UP TO 5 MIN
GOM_by_IPCC_region <- simulated_GOM_mean_df %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(8857) %>% # Equal Earth
  st_join(IPCC_fast, join = st_within) %>% 
  dplyr::group_by(Continent, Type, Name, Acronym) %>%
  dplyr::summarise(mean_GOM = mean(simulated_mean, na.rm = TRUE),
            sd_GOM = sd(simulated_mean, na.rm = TRUE),
            median_GOM = median(simulated_mean, na.rm = TRUE),
            Q1 = quantile(simulated_mean, 0.25, na.rm = TRUE),
            Q3 = quantile(simulated_mean, 0.75, na.rm = TRUE),
            .groups = "drop") %>% 
  dplyr::filter(!is.na(Acronym)) %>% 
  st_drop_geometry()

# SLOW STEP, CAN TAKE UP TO 5 MIN
RM_by_IPCC_region <- simulated_RM_mean_df %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(8857) %>% # Equal Earth
  st_join(IPCC_fast, join = st_within) %>%
  group_by(Continent, Type, Name, Acronym) %>%
  dplyr::summarise(mean_RM = mean(simulated_mean, na.rm = TRUE),
            sd_RM = sd(simulated_mean, na.rm = TRUE),
            median_RM = median(simulated_mean, na.rm = TRUE),
            Q1_RM = quantile(simulated_mean, 0.25, na.rm = TRUE),
            Q3_RM = quantile(simulated_mean, 0.75, na.rm = TRUE),
            .groups = "drop") %>% 
  dplyr::filter(!is.na(Acronym)) %>% 
  st_drop_geometry()

IPCC_grouped <- GOM_by_IPCC_region %>% 
  left_join(dplyr::select(RM_by_IPCC_region, Acronym, mean_RM, sd_RM, median_RM, Q1_RM, Q3_RM), by = "Acronym")

# Save the IPCC table
write.csv(IPCC_grouped, file = file.path(path_tables,"IPCC_results.csv"), row.names = FALSE)

###################################################################
###############       RM BIAS PLOTS         #######################
###################################################################
# BIAS PLOTS
# Plot whole period means and biases
bias_plot <- ggplot(data = dplyr::filter(full_results_summary, pollutant %in% c("GOM original", "GOM corrected", "RM original", "RM corrected") & SiteID != "HI00")) +
  geom_abline(slope = 1, intercept = 0) +
  geom_abline(slope = 5, intercept = 0, linetype = 3) +
  geom_abline(slope = 0.2, intercept = 0, linetype = 3) +
  geom_point(aes(x = observed_mean, y = simulated_mean, shape = Site_class, color = Site_class)) +
  annotate(geom = "text", x = 26, y = 30, label = "1:1", size = 3.2) +
  annotate(geom = "text", x = 40, y = 10, label = "1:5", size = 3.2) +
  annotate(geom = "text", x = 13, y = 50, label = "5:1", size = 3.2) +
  geom_text(aes(x = 35, y = 57, label = gsub("-", "\u2212", paste0("Bias: ", round(mean_bias, 1), "%"))), size = 8, size.unit = "pt", check_overlap = TRUE) +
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

bias_plot

png(paste0(path_figures, "/whole_period_biases_RM.png"), width = 120, height = 120, units = "mm", res = dpi_set)
print(bias_plot)
dev.off()

# Robustness of corrected-data biases (Section 3.2): constant factor and leave-one-study-out MLR refits
literature_ambient <- read_xlsx(path = path_measurements_rm, sheet = "GOM bias data") %>% dplyr::filter(Type == "Ambient")
mlr <- lm(GOM_underestimation_factor ~ Ozone + Specific_humidity, data = literature_ambient)
evaluation <- GOM_observations_matched %>%
  left_join(dplyr::select(RM_observations_matched, SiteID, time, mean_RM_simulated), by = c("SiteID", "time")) %>%
  dplyr::filter(Site_class != "Urban" & SiteID != "HI00") %>%
  mutate(Ozone = O3)
nmb_paired <- function(obs, sim) { ok <- !is.na(obs) & !is.na(sim); 100 * (mean(sim[ok]) - mean(obs[ok])) / mean(obs[ok]) }
corrected_bias <- function(factor) {
  GOM_corr <- ifelse(is.na(evaluation$mean_GOM_corrected), NA, factor * evaluation$mean_GOM)
  RM_corr <- ifelse(is.na(evaluation$mean_RM_corrected), NA, factor * evaluation$mean_GOM + evaluation$mean_PBM)
  c(GOM = nmb_paired(GOM_corr, evaluation$mean_GOM_simulated), RM = nmb_paired(RM_corr, evaluation$mean_RM_simulated))
}
studies <- unique(na.omit(literature_ambient[, c("Author", "Ozone", "Specific_humidity")])$Author)
robustness <- rbind(
  "MLR, all studies" = corrected_bias(predict(mlr, newdata = evaluation)),
  "Constant factor (mean)" = corrected_bias(mean(literature_ambient$GOM_underestimation_factor)),
  t(sapply(setNames(studies, paste("MLR without", studies)), function(s)
    corrected_bias(predict(update(mlr, data = dplyr::filter(literature_ambient, Author != s)), newdata = evaluation)))))
round(robustness, 1)

# Whole period BARGRAPH
bargraph_plot <- ggplot() +
  geom_rect(data = data.frame(x = 1), xmin = 0, xmax = 19.5, ymin = -Inf, ymax = +Inf, fill = "blue", alpha = 0.1, inherit.aes = FALSE) +
  geom_rect(data = data.frame(x = 1), xmin = 19.5, xmax = 21.5, ymin = -Inf, ymax = +Inf, fill = "red", alpha = 0.1, inherit.aes = FALSE) +
  geom_rect(data = data.frame(x = 1), xmin = 21.5, xmax = 23.5, ymin = -Inf, ymax = +Inf, fill = "yellow", alpha = 0.1, inherit.aes = FALSE) +
  geom_rect(data = data.frame(x = 1), xmin = 23.5, xmax = +Inf, ymin = -Inf, ymax = +Inf, fill = "green", alpha = 0.1, inherit.aes = FALSE) +
  geom_col(data = dplyr::filter(period_filtered_results, type == "simulated"), aes(x = SiteName, y = mean), width = 0.7) +
  geom_errorbar(data = dplyr::filter(period_filtered_results, type == "simulated"), aes(x = SiteName, ymin = mean - std, ymax = mean + std), width = 0.6) +
  geom_point(data = dplyr::filter(period_filtered_results, type == "observed"), aes(SiteName, y = mean, color = is.corrected, shape = Site_class), size = 1.5) +
  geom_vline(xintercept = 19.5) +
  geom_vline(xintercept = 21.5) +
  geom_vline(xintercept = 23.5) +
  geom_text(data = dplyr::filter(period_filtered_results), aes(x = x_position, y = y_position, label = continent),
            angle = 90, size = 2.5, check_overlap = TRUE) + 
  scale_color_manual(values = c("#2c7fb8", "#d95f0e")) +
  facet_wrap(~ species, scales = "free_y", nrow = 2) +
  labs(y = expression("Concentration [pg m"^"\u22123"*"]")) +
  theme(strip.text = element_text(size = 7, face = "bold", margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.text.x = element_text(angle = 60, size = 7, hjust = 1),
        axis.text.y = element_text(size = 7),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 8),
        legend.key = element_blank(),
        legend.key.size = unit(0.5, units = "cm"), 
        legend.key.spacing.x = unit(0.3, "cm"),
        legend.spacing = unit(1.3, "cm"),
        legend.title = element_blank(),
        legend.text = element_text(size = 6.5, colour = "black", margin = margin(l = 0, unit = "cm")),
        legend.margin = margin(b = -0.25, unit = "cm"),
        plot.margin = margin(0, 0.1, 0, 0, "cm"),
        legend.position = "top")

bargraph_plot

png(paste0(path_figures, "/barchart_plot.png"), width = 120, height = 100, units = "mm", res = dpi_set)
bargraph_plot
dev.off()

###################################################################
###############       RM MAP  PLOTS         #######################
###################################################################
e <- expand.grid(lon, lat, time) %>%
  dplyr::rename(lon = Var1, lat = Var2, time = Var3)

GOM_observations_map <- observations %>%  
  dplyr::select(SiteName,lon, lat, mean_GOM_corrected) %>%
  dplyr::group_by(SiteName, lon, lat) %>%
  dplyr::summarise(pollutant = (mean(mean_GOM_corrected, na.rm = TRUE))) %>%  # + mean(mean_PBM, na.rm = TRUE)
  ungroup() %>%
  mutate(type = "measurements") %>%
  dplyr::select(-SiteName)
GOM_simulations_map <- mutate(e, pollutant = as.vector(GOM_raw)) %>%
  dplyr::group_by(lon, lat) %>%
  dplyr::summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation)) 

RM_raw <- GOM_raw + PBM_raw
RM_observations_map <- observations %>%
  dplyr::select(SiteName,lon, lat, mean_RM_corrected) %>%
  dplyr::group_by(SiteName, lon, lat) %>%
  dplyr::summarise(pollutant = (mean(mean_RM_corrected, na.rm = TRUE))) %>%  # + mean(mean_PBM, na.rm = TRUE)
  ungroup() %>%
  mutate(type = "measurements") %>%
  dplyr::select(-SiteName)
RM_simulations_map <- mutate(e, pollutant = as.vector(RM_raw)) %>%
  dplyr::group_by(lon, lat) %>%
  dplyr::summarise(pollutant = (mean(pollutant, na.rm = TRUE))) %>%
  mutate(type = "model",
         pollutant = pollutant * (unit_equation)) 

plot_data_GOM <- rbind(GOM_observations_map, GOM_simulations_map)
plot_data_RM <- rbind(RM_observations_map, RM_simulations_map)

if(exists("custom_breaks_RM")){
  binned_data_GOM <- mutate(plot_data_GOM, bins = cut(pollutant, breaks = custom_breaks_RM, right = TRUE))
} else {
  binned_data_GOM <- mutate(plot_data_GOM, bins = cut(pollutant, breaks = 8, right = TRUE))
}
binned_data_model_GOM <- subset(binned_data_GOM, type == "model")
binned_data_measurements_GOM <- subset(binned_data_GOM, type == "measurements")

if(exists("custom_breaks_RM")){
  binned_data_RM <- mutate(plot_data_RM, bins = cut(pollutant, breaks = custom_breaks_RM, right = TRUE))
} else {
  binned_data_RM <- mutate(plot_data_RM, bins = cut(pollutant, breaks = 8, right = TRUE))
}
binned_data_model_RM <- subset(binned_data_RM, type == "model")
binned_data_measurements_RM <- subset(binned_data_RM, type == "measurements")

# Define projections (coordingate reference systems) for plotting map
crsLONGLAT <- "+proj=longlat +datum=WGS84 +no_defs"
crsROBINSON <- "+proj=robin +datum=WGS84 +no_defs"

# Select grid for the map
if(map_set[1] == "coastline"){
  world <- ne_coastline(scale = "large", returnclass = "sf")
} else {
  world <- ne_countries(scale = "large", returnclass = "sf")
}

# Trim world map to match the bounding box (IN BASE PROJECTION) of the model output data and then change trimmed world map to Lambert projection
world_sf <- world %>%
  st_transform(crs = crsROBINSON)

# Change the dataframe into shapefile object for plotting (needed for geom_sp and ggplot)
model_sf_GOM <- st_as_sf(binned_data_model_GOM, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = crsROBINSON)
measurements_sf_GOM <- st_as_sf(binned_data_measurements_GOM, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = crsROBINSON)

model_sf_RM <- st_as_sf(binned_data_model_RM, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = crsROBINSON)
measurements_sf_RM <- st_as_sf(binned_data_measurements_RM, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = crsROBINSON)

# Rivers shapefile, trim, and projection
rivers_sf <- read_sf(path_rivers_shapefile) %>%
  st_transform(crs = crsROBINSON)

# Extra shapefile for the boundaries of the IPCC regions
IPCC_sf <- read_sf(path_IPCC_shapefile) %>%
  st_transform(crs = crsROBINSON)
IPCC_labels <- IPCC_sf %>%
  st_point_on_surface()  

# Shapefile for polygons and then MATCH (join) the polygons with model data by the closest neighbor (there are more polygons than data)
EMEP_sf <- read_sf(path_polygons_shapefile) %>%
  st_set_crs(4326) %>%
  st_transform(crs = crsROBINSON)

polygons_sf_GOM <- st_join(EMEP_sf, model_sf_GOM, join = st_intersects)
polygons_sf_RM <- st_join(EMEP_sf, model_sf_RM, join = st_intersects)

axis_labels_RM = formatC(custom_breaks_RM[2:(length(custom_breaks_RM)-1)], drop0trailing = TRUE)

# Plot and save the plots
p_map_IPCC <- ggplot() +
  geom_sf(data = rivers_sf, color = "grey30", linewidth = 0.3) +
  geom_sf(data = world_sf, fill = NA, color = "black", linewidth = 0.4) +
  geom_sf(data = IPCC_sf, fill = "grey85", color = "white", alpha = 0.8, linewidth = 0.4) +
  geom_sf_text(data = IPCC_labels, aes(label = Acronym), size = 1.5, fontface = "bold", color = "black") +
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_blank())

p_map_IPCC

png(paste0(path_figures, "/IPCC_map.png"), width = 120, height = 110, units = "mm", res = dpi_set)
p_map_IPCC
dev.off()
if (figure_type == "png") {
  knitr::plot_crop(paste0(path_figures, "/IPCC_map.png"))
}

p_map_GOM <- ggplot() +
  geom_sf(data = polygons_sf_GOM, aes(fill = bins, color = bins)) +
  geom_sf(data = rivers_sf, color = "grey30", linewidth = 0.3) +
  geom_sf(data = world_sf, fill = NA, color = "black", linewidth = 0.4) +
  geom_sf(data = measurements_sf_GOM, aes(fill = bins), color = "black", size = 2, shape = 21, stroke = 0.6) + 
  scale_fill_manual(labels = axis_labels_RM, na.value = "white", values = palette_map) +
  scale_color_manual(na.value = "white", values = palette_map) +
  theme(legend.direction = "horizontal", legend.position = "bottom", legend.key.width = unit(0.8,"cm"), legend.key.height = unit(0.25,"cm"), legend.title = element_text(size = 7.5, hjust = 0.5), legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0, "pt"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.background = element_blank()) +
  guides(fill = guide_colorsteps(title.position = "top"), color = guide_none()) +
  labs(fill = expression("GOM concentration [pg m"^-3*"]"))

p_map_GOM

png(paste0(path_figures, "/GOM_ensemble_map.png"), width = 120, height = 110, units = "mm", res = 1500)
p_map_GOM
dev.off()
if (figure_type == "png") {
  knitr::plot_crop(paste0(path_figures, "/GOM_ensemble_map.png"))
}

p_map_RM <- ggplot() +
  geom_sf(data = polygons_sf_RM, aes(fill = bins, color = bins)) +
  geom_sf(data = rivers_sf, color = "grey30", linewidth = 0.3) +
  geom_sf(data = world_sf, fill = NA, color = "black", linewidth = 0.4) +
  geom_sf(data = measurements_sf_RM, aes(fill = bins), color = "black", size = 2, shape = 21, stroke = 0.6) + 
  scale_fill_manual(labels = axis_labels_RM, na.value = "white", values = palette_map) +
  scale_color_manual(na.value = "white", values = palette_map) +
  theme(legend.direction = "horizontal", legend.position = "bottom", legend.key.width = unit(0.8,"cm"), legend.key.height = unit(0.25,"cm"), legend.title = element_text(size = 7.5, hjust = 0.5), legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0, "pt"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.background = element_blank()) +
  guides(fill = guide_colorsteps(title.position = "top"), color = guide_none()) +
  labs(fill = expression("RM concentration [pg m"^-3*"]"))

p_map_RM

png(paste0(path_figures, "/RM_ensemble_map.png"), width = 120, height = 110, units = "mm", res = 1500)
p_map_RM
dev.off()
if (figure_type == "png") {
  knitr::plot_crop(paste0(path_figures, "/RM_ensemble_map.png"))
}
