#################################################################################
# ANALYSIS AND VISUALIZATION OF Mauna Loa & Beltsville RM data
# DATA USED: RM observations, ozone, and humidity from Mauna Loa & Beltsville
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

data_filename_ozone_MLO <- "Mauna_Loa_ozone_2010_2022.csv"
data_filename_mercury_MLO <- "Mauna_Loa_mercury_2010_2022.csv"
data_filename_humidity_MLO <- "Mauna_Loa_humidity_2010_2022.txt"
data_filename_ozone_BEL <- "Beltsville_ozone_2009_2024.csv"
data_filename_mercury_BEL <- "Beltsville_mercury_2009_2024.csv"
data_filename_humidity_BEL <- "Beltsville_humidity_2009_2024.txt"

# Install required packages (DO THIS STEP ONLY THE FIRST TIME)
required_packages <- c("tidyverse", "lubridate", "zoo", "ggcorrplot", "Rlibeemd", "gsignal", "cowplot")
install.packages(setdiff(required_packages, rownames(installed.packages())), dependencies = TRUE, repos = "https://cloud.r-project.org")

# Load required packages and functions
lapply(c("tidyverse", "lubridate", "zoo", "ggcorrplot", "Rlibeemd", "gsignal", "cowplot"), require, character.only = TRUE)
source(file.path(path_scripts, "Functions_Hilbert_Huang_transform.R"))

# Data Mauna Loa
data_humidity_MLO <- read.delim(file.path(path_data, data_filename_humidity_MLO), sep = "",  na.strings = c("-99", "-999", "-999.9", "-999.90"), header = FALSE) %>%
  dplyr::rename("year" = V2, "month" = V3, "day" = V4, "hour" = V5, "pressure" = V9, "temperature" = V10, "relative_humidity" = V13) %>% 
  mutate(absolute_humidity = (6.112 * 2.1674 * relative_humidity * exp((17.67 * temperature) / (243.5 + temperature))) / (273.15 + temperature)) %>% 
  mutate(specific_humidity = (absolute_humidity * 287.05 * (273.15 + temperature)) / (100 * pressure) ) %>% 
  mutate(datetime =  as.POSIXct(paste(year, month, day, hour, sep = "-"), format = "%Y-%m-%d-%H", tz = "UTC"))

data_ozone_MLO <- read.csv(file.path(path_data, data_filename_ozone_MLO)) %>%
  mutate(datetime =  as.POSIXct(datetime_utc, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")) %>% 
  mutate(ozone_ppb = case_when(
    ozone_ppb == 0 ~ NA,
    TRUE ~ ozone_ppb
  ))

data_ozone_monthly_MLO <- data_ozone_MLO %>% 
  mutate(Month = floor_date(datetime, unit = "month")) %>% 
  group_by(Month) %>% 
  summarise(ozone = mean(ozone_ppb, na.rm = TRUE),
            n_obs = sum(!is.na(ozone_ppb)),
            n_expected = days_in_month(first(Month)) * 24) %>% 
  mutate(ozone = if_else(n_obs / n_expected < 0.5, NA_real_, ozone)) %>% 
  dplyr::select(Month, ozone)

data_mercury_MLO <- read.csv(file.path(path_data, data_filename_mercury_MLO)) %>%
  mutate(
    collStart = mdy_hm(collStart),  # Convert to datetime
    collEnd = mdy_hm(collEnd),      # Convert to datetime
    collStart_UTC = collStart + hours(10),  # Convert to UTC
    collEnd_UTC = collEnd + hours(10),     # Convert to UTC
    datetime = collStart_UTC + (collEnd_UTC - collStart_UTC) / 2  # Calculate midpoint
  ) %>%
  mutate(datetime = round_date(datetime, unit = "hour")) %>%
  mutate(datetime = force_tz(datetime, tz = "UTC")) %>% 
  mutate(GEM = case_when(
    #GEM == 0 ~ NA,
    GEM == -9 ~ NA,
    TRUE ~ GEM
  )) %>% 
  mutate(GOM = case_when(
    #GOM == 0 ~ NA,
    GOM == -9 ~ NA,
    GOM > 1000 ~ NA,
    TRUE ~ GOM
  )) %>% 
  mutate(PBM = case_when(
    PBM == 0 ~ NA,
    PBM == -9 ~ NA,
    PBM > 1000 ~ NA,
    TRUE ~ PBM,
  ))

data_all_MLO <- data_mercury_MLO %>%
  left_join(dplyr::select(data_ozone_MLO, datetime, ozone_ppb), by = "datetime") %>%
  left_join(dplyr::select(data_humidity_MLO, datetime, specific_humidity), by = "datetime") %>%
  dplyr::filter(year(datetime) > 2010) %>% 
  mutate(GOM_underestimation_factor = (1.510 + 0.018 * ozone_ppb + 0.096 * specific_humidity)) %>% 
  mutate(GOM_corrected = GOM * GOM_underestimation_factor) %>% 
  dplyr::rename(Ozone = ozone_ppb, "Specific humidity" = specific_humidity)
data_long_MLO <- data_all_MLO %>% 
  pivot_longer(cols = c("GEM", "GOM", "GOM_corrected", "PBM", "Ozone", "Specific humidity"), values_to = "Value", names_to = "Variable") %>% 
  mutate(Variable = case_when(
    Variable == "GOM_corrected" ~ "GOM corrected",
    Variable == "Specific humidity" ~ "Spec. hum.",
    TRUE ~ Variable
  )) %>% 
  mutate(Variable = factor(Variable, levels = c("GEM", "GOM", "GOM corrected", "PBM", "Ozone", "Spec. hum.")))
data_summary_MLO <- data_all_MLO %>%
  mutate(RM = PBM + GOM,
         RM_corrected = PBM + GOM_corrected) %>% 
  summarise(median_GOM = median(GOM, na.rm = TRUE),
            q1_GOM = quantile(GOM, 0.25, na.rm = TRUE),
            q3_GOM = quantile(GOM, 0.75, na.rm = TRUE),
            median_GOM_corrected = median(GOM_corrected, na.rm = TRUE),
            q1_GOM_corrected = quantile(GOM_corrected, 0.25, na.rm = TRUE),
            q3_GOM_corrected = quantile(GOM_corrected, 0.75, na.rm = TRUE),
            median_PBM = median(PBM, na.rm = TRUE),
            q1_PBM = quantile(PBM, 0.25, na.rm = TRUE),
            q3_PBM = quantile(PBM, 0.75, na.rm = TRUE),
            median_RM = median(RM, na.rm = TRUE),
            q1_RM = quantile(RM, 0.25, na.rm = TRUE),
            q3_RM = quantile(RM, 0.75, na.rm = TRUE),
            median_RM_corrected = median(RM_corrected, na.rm = TRUE),
            q1_RM_corrected = quantile(RM_corrected, 0.25, na.rm = TRUE),
            q3_RM_corrected = quantile(RM_corrected, 0.75, na.rm = TRUE))

# MAUNA LOA high/low GOM months, monthly, quantiles/means
q10 = quantile(data_all_MLO$GOM_corrected, 0.10, na.rm = TRUE)
q90 = quantile(data_all_MLO$GOM_corrected, 0.90, na.rm = TRUE)
data_monthly <- data_all_MLO %>%
  dplyr::mutate(month = floor_date(datetime, unit = "month")) %>% 
  dplyr::group_by(month) %>% 
  dplyr::summarise(GOM_monthly = median(GOM, na.rm = TRUE),
            GOM_q1 = quantile(GOM, 0.25, na.rm = TRUE),
            GOM_q3 = quantile(GOM, 0.75, na.rm = TRUE),
            GOM_corrected_monthly = median(GOM_corrected, na.rm = TRUE),
            GOM_corr__q1 = quantile(GOM_corrected, 0.25, na.rm = TRUE),
            GOM_corr_q3 = quantile(GOM_corrected, 0.75, na.rm = TRUE),
            under_10 = mean(GOM_corrected < q10, na.rm = TRUE),
            over_90 = mean(GOM_corrected > q90, na.rm = TRUE))
q05 = quantile(data_all_MLO$GOM, 0.05, na.rm = TRUE)
aug2019 <- data_all_MLO %>%
  dplyr::filter(year(datetime) == 2019 & month(datetime) == 8)
percent_under_q05 = sum()

# Mauna Loa data, same period as Luippold et al., 2020 (for comparison)
data_MLO_luippold <- data_all_MLO %>%
  dplyr::filter(collStart >= "2018-02-07" & collStart <= "2019-03-06") %>% 
  mutate(RM = PBM + GOM,
         RM_corrected = PBM + GOM_corrected) %>% 
  summarise(GOM_all = mean(GOM, na.rm = TRUE),
            GOM_corrected_all = mean(GOM_corrected, na.rm = TRUE),
            RM_all = mean(RM, na.rm = TRUE),
            RM_corrected_all = mean(RM_corrected, na.rm = TRUE),
            RM_corrected_all_SD = sd(RM_corrected, na.rm = TRUE))

# Mauna Loa data, same period as Gustin et al., 2021 (for comparison)
data_MLO_gustin <- data_all_MLO %>%
  dplyr::filter(collStart >= "2019-08-01" & collStart <= "2020-01-02") %>% 
  mutate(RM = PBM + GOM,
         RM_corrected = PBM + GOM_corrected) %>% 
  summarise(GOM_all = mean(GOM, na.rm = TRUE),
            GOM_corrected_all = mean(GOM_corrected, na.rm = TRUE),
            RM_all = mean(RM, na.rm = TRUE),
            RM_corrected_all = mean(RM_corrected, na.rm = TRUE))

# Data Beltsville
data_humidity_BEL <- read.delim(file.path(path_data, data_filename_humidity_BEL), sep = "|", na.strings = c("-99", "-999", "-999.9", "-999.90")) %>% 
  dplyr::filter(Year > 2007) %>% 
  dplyr::select(Year, Month, Day, Hour, temperature, dew_point_temperature, station_level_pressure) %>% 
  dplyr::rename("year" = Year, "month" = Month, "day" = Day, "hour" = Hour, "pressure" = station_level_pressure) %>% 
  group_by(year, month, day, hour) %>% # Some rows repeat the same date and hour; average them
  summarise(
    temperature = mean(temperature, na.rm = TRUE),
    dew_point_temperature = mean(dew_point_temperature, na.rm = TRUE),
    pressure = mean(pressure, na.rm = TRUE),
    .groups = "drop" # Remove grouping after summarizing
  ) %>%
  mutate(pressure = na.approx(pressure, rule = 2) * 100) %>% # source pressure is in mbar; linearly interpolate the few gaps
  mutate(vapor_pressure = 6.112 * exp((17.67 * dew_point_temperature) / (dew_point_temperature + 243.5)) * 100) %>%
  mutate(absolute_humidity = (vapor_pressure / (461.5 * (temperature + 273.15))) * 1000) %>%
  mutate(specific_humidity = (absolute_humidity * (temperature + 273.15) * 287.05) / pressure) %>%  
  mutate(datetime =  as.POSIXct(paste(year, month, day, hour, sep = "-"), format = "%Y-%m-%d-%H", tz = "UTC"))

data_ozone_BEL <- read.csv(file.path(path_data, data_filename_ozone_BEL)) %>% 
  mutate(ozone_ppb = sample_measurement * 1000) %>% # EPA AQS reports ozone in ppm
  mutate(datetime = as.POSIXct(paste(date_gmt, time_gmt), format = "%Y-%m-%d %H:%M", tz = "UTC")) %>% 
  mutate(ozone_ppb = case_when(
    ozone_ppb == 0 ~ NA,
    TRUE ~ ozone_ppb
  ))

data_mercury_BEL <- read.csv(file.path(path_data, data_filename_mercury_BEL)) %>%
  mutate(
    collStart = ymd_hm(collStart),  # Convert to datetime
    collEnd = ymd_hm(collEnd),      # Convert to datetime
    collStart_UTC = collStart + hours(5),  # Convert to UTC
    collEnd_UTC = collEnd + hours(5),     # Convert to UTC
    datetime = collStart_UTC + (collEnd_UTC - collStart_UTC) / 2  # Calculate midpoint
  ) %>%
  mutate(datetime = round_date(datetime, unit = "hour")) %>% 
  mutate(GEM = case_when(
    #GEM == 0 ~ NA,
    GEM == -9 ~ NA,
    TRUE ~ GEM
  )) %>% 
  mutate(GOM = case_when(
    #GOM == 0 ~ NA,
    GOM == -9 ~ NA,
    GOM > 1000 ~ NA,
    TRUE ~ GOM
  )) %>% 
  mutate(PBM = case_when(
    PBM == 0 ~ NA,
    PBM == -9 ~ NA,
    PBM > 1000 ~ NA,
    TRUE ~ PBM,
  ))

data_all_BEL <- data_mercury_BEL %>%
  left_join(dplyr::select(data_ozone_BEL, datetime, ozone_ppb), by = "datetime") %>% 
  left_join(dplyr::select(data_humidity_BEL, datetime, specific_humidity), by = "datetime") %>% 
  mutate(GOM_underestimation_factor = (1.510 + 0.018 * ozone_ppb + 0.096 * specific_humidity)) %>% 
  mutate(GOM_corrected = GOM * GOM_underestimation_factor) %>% 
  dplyr::rename(Ozone = ozone_ppb, "Specific humidity" = specific_humidity) 

data_long_BEL <- data_all_BEL %>% 
  pivot_longer(cols = c("GEM", "GOM", "GOM_corrected", "PBM", "Ozone", "Specific humidity"), values_to = "Value", names_to = "Variable") %>% 
  mutate(Variable = factor(Variable, levels = c("GEM", "GOM", "GOM_corrected", "PBM", "Ozone", "Specific humidity")))

# HHT & EEMD decomposition Mauna Loa
data_clean_MLO <- data_all_MLO %>% 
  mutate(
    Ozone = na.approx(Ozone),
    `Specific humidity` = na.approx(`Specific humidity`),
    GOM = na.approx(GOM),
    GOM_corrected = na.approx(GOM_corrected),
    GEM = na.approx(GEM)
  )
data_clean_PBM_MLO <- data_all_MLO %>% 
  dplyr::filter(datetime <= as.POSIXct("2019-12-27 03:00", tz = "UTC")) %>% # PBM record ends here (almost no PBM data afterwards)
  mutate(
    PBM = na.approx(PBM)
  )
time_vector_MLO <- data_all_MLO$datetime
time_vector_PBM_MLO <- data_clean_PBM_MLO$datetime

# HHT & EEMD decomposition Beltsville
data_clean_BEL <- data_all_BEL %>% 
  dplyr::filter(datetime >= as.POSIXct("2009-01-24 02:00", tz = "UTC"),
                datetime <= as.POSIXct("2024-12-11 09:00", tz = "UTC")) %>% # trim leading/trailing missing GOM/PBM so na.approx works
  mutate(
    Ozone = na.approx(Ozone),
    `Specific humidity` = na.approx(`Specific humidity`),
    GOM = na.approx(GOM),
    GOM_corrected = na.approx(GOM_corrected),
    GEM = na.approx(GEM),
    PBM = na.approx(PBM)
  )
time_vector_BEL <- data_clean_BEL$datetime

variables_MLO <- c("GOM", "GOM_corrected", "Specific humidity", "Ozone", "GEM") # PBM done separately, a bit shorter time series
variables_BEL <- c("GOM", "GOM_corrected", "Specific humidity", "Ozone", "GEM", "PBM")

results_decomposition_MLO <- lapply(variables_MLO, function(var) {
  message("Analyzing variable: ", var)
  analyze_variable(data_clean_MLO[[var]], var, time_vector_MLO, normalize = TRUE, alpha = 0.01)
})
names(results_decomposition_MLO) <- variables_MLO

results_decomposition_PBM_MLO <- lapply("PBM", function(var) {
  message("Analyzing variable: ", var)
  analyze_variable(data_clean_PBM_MLO[[var]], var, time_vector_PBM_MLO, normalize = TRUE, alpha = 0.01)
})
names(results_decomposition_PBM_MLO) <- "PBM"

results_decomposition_BEL <- lapply(variables_BEL, function(var) {
  message("Analyzing variable: ", var)
  analyze_variable(data_clean_BEL[[var]], var, time_vector_BEL, normalize = TRUE, alpha = 0.01)
})
names(results_decomposition_BEL) <- variables_BEL

# Long-term trend of corrected GOM (pg m-3 per year): residual slope in SD units times the SD of the series
trend_GOM_corrected <- function(res, x, t) coef(lm(res$GOM_corrected$eemd_result[, "Residual"] ~ decimal_date(t)))[[2]] * sd(x)
print(c(Mauna_Loa = trend_GOM_corrected(results_decomposition_MLO, data_clean_MLO$GOM_corrected, time_vector_MLO),
        Beltsville = trend_GOM_corrected(results_decomposition_BEL, data_clean_BEL$GOM_corrected, time_vector_BEL)))

##############################################################################
# Analysis of Mauna Loa EEMD & HHT results
##############################################################################
eemd_df_list_MLO <- Map(function(res, varname) {
  eemd_res <- as.data.frame(res$eemd_result)
  n_imfs <- ncol(eemd_res) - 1
  eemd_res %>%
    mutate(time = time_vector_MLO) %>%
    pivot_longer(cols = -time, names_to = "IMF", values_to = "Value") %>%
    mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:n_imfs), "Residual")),
           Variable = varname)
}, results_decomposition_MLO, variables_MLO)

eemd_df_list_PBM_MLO <- Map(function(res, varname) {
  eemd_res <- as.data.frame(res$eemd_result)
  n_imfs <- ncol(eemd_res) - 1
  eemd_res %>%
    mutate(time = time_vector_PBM_MLO) %>%
    pivot_longer(cols = -time, names_to = "IMF", values_to = "Value") %>%
    mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:n_imfs), "Residual")),
           Variable = varname)
}, results_decomposition_PBM_MLO, "PBM")

p_sig_gom_MLO <- plot_eemd_significance_gg(results_decomposition_MLO[[2]]$significance,
                       main = "GOM, 99% CI")

png(paste0(path_figures, "/Mauna_Loa_significance_GOM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_gom_MLO)
dev.off()

p_sig_hum_MLO <- plot_eemd_significance_gg(results_decomposition_MLO[[3]]$significance,
                                       main = "Specific humidity, 99% CI")

png(paste0(path_figures, "/Mauna_Loa_significance_humidity.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_hum_MLO)
dev.off()

p_sig_ozone_MLO <- plot_eemd_significance_gg(results_decomposition_MLO[[4]]$significance,
                                         main = "Ozone, 99% CI")

png(paste0(path_figures, "/Mauna_Loa_significance_ozone.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_ozone_MLO)
dev.off()

p_sig_gem_MLO <- plot_eemd_significance_gg(results_decomposition_MLO[[5]]$significance,
                                       main = "GEM, 99% CI")

png(paste0(path_figures, "/Mauna_Loa_significance_GEM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_gem_MLO)
dev.off()

p_sig_pbm_MLO <- plot_eemd_significance_gg(results_decomposition_PBM_MLO[["PBM"]]$significance,
                                       main = "PBM, 99% CI")

png(paste0(path_figures, "/Mauna_Loa_significance_PBM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_pbm_MLO)
dev.off()

# Combine all summaries into one table
full_summary_MLO <- results_decomposition_MLO %>%
  lapply(`[[`, "summary") %>%
  bind_rows() %>%
  dplyr::select(Variable, IMF, Dominant_Period,
         any_of(c("p_value", "Peaks", "Tbar", "Ebar", "df", "E_low", "E_high", "Significant")),
         everything(),
         -any_of("Energy")) %>%
  mutate(Dominant_Period = Dominant_Period/12) %>%  # to days
  mutate(across(where(is.numeric), ~ round(.x, 2)))

full_summary_PBM_MLO <- results_decomposition_PBM_MLO %>%
  lapply(`[[`, "summary") %>%
  bind_rows() %>%
  dplyr::select(Variable, IMF, Dominant_Period,
         any_of(c("p_value", "Peaks", "Tbar", "Ebar", "df", "E_low", "E_high", "Significant")),
         everything(),
         -any_of("Energy")) %>%
  mutate(Dominant_Period = Dominant_Period/12) %>%  # to days
  mutate(across(where(is.numeric), ~ round(.x, 2)))

#write.csv(full_summary, file = "Mauna_Loa_IMF_summary.csv", row.names = FALSE)

# Correlation of significant IMFs
sig_list_MLO <- full_summary_MLO %>%
  dplyr::filter(Significant) %>%
  dplyr::group_by(Variable) %>%
  dplyr::summarise(Significant_IMFs = list(as.character(IMF)), .groups = "drop")
sig_list_PBM_MLO <- full_summary_PBM_MLO %>%
  dplyr::filter(Significant) %>%
  dplyr::group_by(Variable) %>%
  dplyr::summarise(Significant_IMFs = list(as.character(IMF)), .groups = "drop")

get_imf_timeseries <- function(results, varname, imfs = NULL) {
  df <- as.data.frame(results[[varname]]$eemd_result)
  colnames(df) <- gsub(" ", "", colnames(df))   # "IMF 1" -> "IMF1"
  
  # keep only IMF columns (drop Residual)
  df <- df[ , grep("^IMF\\d+$", colnames(df)), drop = FALSE]
  
  if (!is.null(imfs)) {
    imfs <- gsub(" ", "", imfs)                 # clean requested names too
    imfs <- intersect(imfs, colnames(df))       # only keep those that exist
    df <- df[ , imfs, drop = FALSE]
  }
  
  df$time <- time_vector
  df
}
get_imf_timeseries <- function(results, varname, time_vector, imfs = NULL) {
  df <- as.data.frame(results[[varname]]$eemd_result)
  colnames(df) <- gsub(" ", "", colnames(df))   # "IMF 1" -> "IMF1"
  
  # keep only IMF columns (drop Residual)
  df <- df[ , grep("^IMF\\d+$", colnames(df)), drop = FALSE]
  
  if (!is.null(imfs)) {
    imfs <- gsub(" ", "", imfs)                 # clean requested names too
    imfs <- intersect(imfs, colnames(df))       # only keep those that exist
    df <- df[ , imfs, drop = FALSE]
  }
  
  df$time <- time_vector
  df
}

gom_original_sig_MLO <- sig_list_MLO$Significant_IMFs[sig_list_MLO$Variable == "GOM"][[1]]
gom_corr_sig_MLO <- sig_list_MLO$Significant_IMFs[sig_list_MLO$Variable == "GOM_corrected"][[1]]
shum_sig_MLO     <- sig_list_MLO$Significant_IMFs[sig_list_MLO$Variable == "Specific humidity"][[1]]
ozone_sig_MLO <- sig_list_MLO$Significant_IMFs[sig_list_MLO$Variable == "Ozone"][[1]]
gem_sig_MLO <- sig_list_MLO$Significant_IMFs[sig_list_MLO$Variable == "GEM"][[1]]
pbm_sig_MLO <- sig_list_PBM_MLO$Significant_IMFs[sig_list_PBM_MLO$Variable == "PBM"][[1]]

gom_original_df_MLO <- get_imf_timeseries(results_decomposition_MLO, "GOM", time_vector = time_vector_MLO, gom_original_sig_MLO)
gom_corr_df_MLO  <- get_imf_timeseries(results_decomposition_MLO, "GOM_corrected", time_vector = time_vector_MLO, gom_corr_sig_MLO)
shum_df_MLO      <- get_imf_timeseries(results_decomposition_MLO, "Specific humidity", time_vector = time_vector_MLO, shum_sig_MLO)
ozone_df_MLO <- get_imf_timeseries(results_decomposition_MLO, "Ozone", time_vector = time_vector_MLO, ozone_sig_MLO)
gem_df_MLO <- get_imf_timeseries(results_decomposition_MLO, "GEM", time_vector = time_vector_MLO, gem_sig_MLO)
pbm_df_MLO <- get_imf_timeseries(results_decomposition_PBM_MLO, "PBM", time_vector = time_vector_PBM_MLO, pbm_sig_MLO)

cor_matrix_gom_orig_hum_MLO <- cor(gom_original_df_MLO[setdiff(names(gom_original_df_MLO), "time")],
                          shum_df_MLO[setdiff(names(shum_df_MLO), "time")],
                          use = "pairwise.complete.obs",
                          method = "pearson")

cor_matrix_gom_hum_MLO <- cor(gom_corr_df_MLO[setdiff(names(gom_corr_df_MLO), "time")],
                  shum_df_MLO[setdiff(names(shum_df_MLO), "time")],
                  use = "pairwise.complete.obs",
                  method = "pearson")

cor_matrix_gom_hum_MLO

cor_matrix_gom_orig_ozone_MLO <- cor(gom_original_df_MLO[ setdiff(names(gom_original_df_MLO), "time") ],
                            ozone_df_MLO[ setdiff(names(ozone_df_MLO),    "time") ],
                            use = "pairwise.complete.obs",
                            method = "pearson")

cor_matrix_gom_ozone_MLO <- cor(gom_corr_df_MLO[ setdiff(names(gom_corr_df_MLO), "time") ],
                    ozone_df_MLO[ setdiff(names(ozone_df_MLO),    "time") ],
                    use = "pairwise.complete.obs",
                    method = "pearson")

cor_matrix_gom_ozone_MLO

cor_matrix_gem_hum_MLO <- cor(gem_df_MLO[setdiff(names(gem_df_MLO), "time")],
                  shum_df_MLO[setdiff(names(shum_df_MLO), "time")],
                  use = "pairwise.complete.obs",
                  method = "pearson")

cor_matrix_gem_hum_MLO

cor_matrix_gem_ozone_MLO <- cor(gem_df_MLO[ setdiff(names(gem_df_MLO), "time") ],
                    ozone_df_MLO[ setdiff(names(ozone_df_MLO),    "time") ],
                    use = "pairwise.complete.obs",
                    method = "pearson")

cor_matrix_gem_ozone_MLO

common_times_MLO <- intersect(pbm_df_MLO$time, shum_df_MLO$time)
pbm_df_sub_MLO <- pbm_df_MLO[pbm_df_MLO$time %in% common_times_MLO, ]
shum_df_sub_MLO <- shum_df_MLO[shum_df_MLO$time %in% common_times_MLO, ]
cor_matrix_pbm_hum_MLO <- cor(pbm_df_sub_MLO[setdiff(names(pbm_df_sub_MLO), "time")],
                          shum_df_sub_MLO[setdiff(names(shum_df_sub_MLO), "time")],
                          use = "pairwise.complete.obs",
                          method = "pearson")

cor_matrix_pbm_hum_MLO

common_times_MLO_2 <- intersect(pbm_df_MLO$time, ozone_df_MLO$time)
pbm_df_sub_MLO_2 <- pbm_df_MLO[pbm_df_MLO$time %in% common_times_MLO_2, ]
ozone_df_sub_MLO <- ozone_df_MLO[ozone_df_MLO$time %in% common_times_MLO_2, ]
cor_matrix_pbm_ozone_MLO <- cor(pbm_df_sub_MLO_2[ setdiff(names(pbm_df_sub_MLO), "time") ],
                            ozone_df_sub_MLO[ setdiff(names(ozone_df_sub_MLO),    "time") ],
                            use = "pairwise.complete.obs",
                            method = "pearson")

cor_matrix_pbm_ozone_MLO


amplitude_df_list_MLO <- Map(function(res, var) {
  create_amplitude_df(res$eemd_result, time_vector_MLO, var)
}, results_decomposition_MLO, variables_MLO)
names(amplitude_df_list_MLO) <- variables_MLO

amplitude_df_list_PBM_MLO <- Map(function(res, var) {
  create_amplitude_df(res$eemd_result, time_vector_PBM_MLO, var)
}, results_decomposition_PBM_MLO, "PBM")
names(amplitude_df_list_PBM_MLO) <- "PBM"


amplitude_df_GOM_MLO <- amplitude_df_list_MLO[["GOM"]]
amplitude_df_GOM_corrected_MLO <- amplitude_df_list_MLO[["GOM_corrected"]]
amplitude_df_SH_MLO <- amplitude_df_list_MLO[["Specific humidity"]]
amplitude_df_O3_MLO <- amplitude_df_list_MLO[["Ozone"]]
amplitude_df_GEM_MLO <- amplitude_df_list_MLO[["GEM"]]
amplitude_df_PBM_MLO <- amplitude_df_list_MLO[["PBM"]]

amplitude_df_selected_MLO <- rbind(amplitude_df_GOM_corrected_MLO, amplitude_df_SH_MLO, amplitude_df_O3_MLO) %>% 
  mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:14), "Residual")))

max(amplitude_df_selected_MLO$Value[amplitude_df_selected_MLO$IMF == "Residual"])
min(amplitude_df_selected_MLO$Value[amplitude_df_selected_MLO$IMF == "Residual"])
# Correlation plot
order_imfs <- function(nms) {
  idx <- suppressWarnings(as.integer(sub("^IMF", "", nms)))
  nms[order(idx)]
}

heatmap_rect <- function(M, xlab, ylab, title = "") {
  # enforce numeric IMF order on matrix dims
  r_ord <- if (all(grepl("^IMF\\d+$", rownames(M)))) order_imfs(rownames(M)) else rownames(M)
  c_ord <- if (all(grepl("^IMF\\d+$", colnames(M)))) order_imfs(colnames(M)) else colnames(M)
  M     <- M[r_ord, c_ord, drop = FALSE]
  
  df <- as.data.frame(M) |>
    tibble::rownames_to_column(var = ylab) |>
    pivot_longer(-dplyr::all_of(ylab), names_to = xlab, values_to = "r")
  
  # enforce factor levels so ggplot uses the intended order
  df[[ylab]] <- factor(df[[ylab]], levels = rev(r_ord))  # IMF1 at top
  df[[xlab]] <- factor(df[[xlab]], levels = c_ord)
  
  ggplot(df, aes(x = .data[[xlab]], y = .data[[ylab]], fill = r)) +
    geom_tile(size = 1.5) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.2) +
    scale_fill_gradient2(limits = c(-1, 1), low = "red2", mid = "white", high = "blue2",) +
    labs(title = title, x = xlab, y = ylab, fill = "") +
    theme_bw(base_size = 7) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          text = element_text(size = 7),
          legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
          legend.box.margin = margin(t = 0, r = 0, b = 0, l = 5),
          legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
          legend.text = element_text(size = 7, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
          legend.key.spacing.x = unit(0.3, units = "cm"), 
          legend.key.width = unit(0.3, units = "cm"),
          legend.key.height = unit(0.5, units = "cm"),
          legend.spacing.x =  unit(1.5, units = "cm"),
          legend.title = element_blank())
}


p_gom_orig_hum_MLO <- heatmap_rect(cor_matrix_gom_orig_hum_MLO,
                               xlab = "Specific humidity",
                               ylab = "GOM original",
                               title = "")

p_gom_orig_hum_MLO

png(paste0(path_figures, "/Mauna_Loa_GOM&hum_original.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_orig_hum_MLO)
dev.off()

p_gom_corr_hum_MLO <- heatmap_rect(cor_matrix_gom_hum_MLO,
             xlab = "Specific humidity",
             ylab = "GOM",
             title = "")

p_gom_corr_hum_MLO

png(paste0(path_figures, "/Mauna_Loa_GOM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_corr_hum_MLO)
dev.off()

p_gom_orig_ozone_MLO <- heatmap_rect(cor_matrix_gom_orig_ozone_MLO,
                                 xlab = "Ozone",
                                 ylab = "GOM original",
                                 title = "")

p_gom_orig_ozone_MLO

png(paste0(path_figures, "/Mauna_Loa_GOM&ozone_original.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_orig_ozone_MLO)
dev.off()

p_gom_corr_ozone_MLO <- heatmap_rect(cor_matrix_gom_ozone_MLO,
             xlab = "Ozone",
             ylab = "GOM",
             title = "")

p_gom_corr_ozone_MLO

png(paste0(path_figures, "/Mauna_Loa_GOM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_corr_ozone_MLO)
dev.off()

p_gem_hum_MLO <- heatmap_rect(cor_matrix_gem_hum_MLO,
                               xlab = "Specific humidity",
                               ylab = "GEM",
                               title = "")

p_gem_hum_MLO

png(paste0(path_figures, "/Mauna_Loa_GEM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gem_hum_MLO)
dev.off()

p_gem_ozone_MLO <- heatmap_rect(cor_matrix_gem_ozone_MLO,
                                 xlab = "Ozone",
                                 ylab = "GEM",
                                 title = "")

p_gem_ozone_MLO

png(paste0(path_figures, "/Mauna_Loa_GEM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gem_ozone_MLO)
dev.off()

p_pbm_hum_MLO <- heatmap_rect(cor_matrix_pbm_hum_MLO,
                          xlab = "Specific humidity",
                          ylab = "PBM",
                          title = "")

p_pbm_hum_MLO

png(paste0(path_figures, "/Mauna_Loa_PBM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_pbm_hum_MLO)
dev.off()

p_pbm_ozone_MLO <- heatmap_rect(cor_matrix_pbm_ozone_MLO,
                            xlab = "Ozone",
                            ylab = "PBM",
                            title = "")

p_pbm_ozone_MLO

png(paste0(path_figures, "/Mauna_Loa_PBM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_pbm_ozone_MLO)
dev.off()

# All corrected-data matrices in one figure (values that round to -0.00 are written as 0.00)
cor_to_long <- function(M, species, driver) {
  as.data.frame(M) %>%
    rownames_to_column("row") %>%
    pivot_longer(-row, names_to = "col", values_to = "r") %>%
    mutate(Species = species, Driver = driver)
}

cor_all_MLO <- bind_rows(
  cor_to_long(cor_matrix_gem_ozone_MLO, "GEM", "Ozone"),
  cor_to_long(cor_matrix_gem_hum_MLO, "GEM", "Specific humidity"),
  cor_to_long(cor_matrix_gom_ozone_MLO, "GOM corrected", "Ozone"),
  cor_to_long(cor_matrix_gom_hum_MLO, "GOM corrected", "Specific humidity"),
  cor_to_long(cor_matrix_pbm_ozone_MLO, "PBM", "Ozone"),
  cor_to_long(cor_matrix_pbm_hum_MLO, "PBM", "Specific humidity")) %>%
  mutate(row = factor(row, levels = paste0("IMF", 14:1)),
         col = factor(col, levels = paste0("IMF", 1:14)),
         label = sub("^-0\\.00$", "0.00", sprintf("%.2f", r)))

p_cor_all_MLO <- ggplot(cor_all_MLO, aes(x = col, y = row, fill = r)) +
  geom_tile(color = "grey92", linewidth = 0.15) +
  geom_text(aes(label = label), size = 8, size.unit = "pt") +
  scale_fill_gradient2(limits = c(-1, 1), low = "red2", mid = "white", high = "blue2") +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  facet_grid(Species ~ Driver, scales = "free", space = "free", switch = "y") +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme_bw(base_size = 8) +
  theme(axis.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 10),
        strip.placement = "outside",
        strip.background = element_rect(fill = "grey80"),
        panel.grid = element_blank(),
        panel.spacing = unit(2, "mm"),
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        legend.key.width = unit(1.2, "cm"),
        legend.key.height = unit(0.3, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(2, 2, 2, 2))

p_cor_all_MLO

png(paste0(path_figures, "/Mauna_Loa_cross_correlation.png"), width = 177.8, height = 190, units = "mm", res = 600)
print(p_cor_all_MLO)
dev.off()

# PLOT
var_labels_MLO <- c(
  "GEM"           = 'atop("GEM", "[ng m"^-3*"]")',
  "GOM"           = 'atop("GOM", "[pg m"^-3*"]")',
  "GOM corrected" = 'atop("GOM corrected", "[pg m"^-3*"]")',
  "PBM"           = 'atop("PBM", "[pg m"^-3*"]")',
  "Ozone"         = 'atop("Ozone", "[ppb]")',
  "Spec. hum."    = 'atop("Spec. hum.", "[g kg"^-1*"]")'
)

p <- ggplot(data = data_long_MLO) +
  geom_line(aes(x = datetime, y = Value), linewidth = 0.2, color = "grey20") +
  facet_wrap(~ Variable, scales = "free_y", strip.position = "left", ncol = 1,
             labeller = labeller(Variable = as_labeller(var_labels_MLO, label_parsed))) +
  labs(y = NULL, x = "") +
  scale_x_datetime(
    limits = as.POSIXct(c("2011-01-01 00:00:00", "2023-01-01 00:00:00")),
    date_breaks = "1 year",
    date_labels = "%Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, size = 8),
        panel.grid.minor.y = element_blank(),
        strip.text = element_text(size = 8, margin = margin(0.5, 0.5, 0.5, 0.5, unit = "mm")))

p

png(paste0(path_figures, "/Mauna_Loa_all.png"), width = 160, height = 130, units = "mm", res = 600)
print(p)
dev.off()

# Decomposition plot ALL IMFs
# y-axis breaks: the widest step that gives at least three labels
breaks_min3 <- function(limits) {
  for (step in c(1, 0.5, 0.25, 0.2, 0.1)) {
    b <- step * seq(ceiling(limits[1] / step - 1e-9), floor(limits[2] / step + 1e-9))
    if (length(b) >= 3) break
  }
  round(b, 2)
}

p2 <- ggplot() +
  geom_line(data = dplyr::filter(amplitude_df_selected_MLO, !(IMF %in% c("IMF1", "IMF2", "IMF3", "IMF4")) & Variable == "GOM_corrected" & Type == "IMF oscillation"),
            aes(x = time, y = Value, group = Variable), linewidth = 0.2, color = "grey20") +
  scale_x_datetime(
    limits = as.POSIXct(c("2011-01-01 00:00:00", "2023-01-01 00:00:00")),
    date_breaks = "1 year",
    date_labels = "%Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  scale_y_continuous(labels = ~sub("-", "\u2212", .x), breaks = breaks_min3) +
  facet_wrap(~ IMF, ncol = 1, scales = "free_y", strip.position = "right", labeller = label_parsed) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 8),
        axis.text.x = element_text(colour = "black", angle = 45, vjust = 1, hjust = 1),
        axis.title.x = element_blank(),
        strip.text = element_text(size = 8, margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.margin = unit(c(5.5, 3, 5.5, 9.5), "pt"),
        legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
        legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.text = element_text(size = 8, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
        legend.key.spacing.x = unit(0.3, units = "cm"), 
        legend.key.width = unit(0.3, units = "cm"),
        legend.spacing.x =  unit(1.5, units = "cm"),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.title = element_blank()) +
  labs(y = expression("GOM oscillation [pg m"^-3*"]"))

p2

# Decomposition plot multi-day oscillation
p_imf <- ggplot() +
  geom_line(data = dplyr::filter(amplitude_df_selected_MLO, IMF %in% c("IMF5", "IMF8"), Type == "IMF oscillation"), aes(x = time, y = Value, group = Variable, color = Variable), linewidth = 0.4) +
  scale_x_datetime(
    limits = as.POSIXct(c("2012-08-01 00:00:00", "2012-09-01 00:00:00"), tz = "UTC"),
    breaks = seq(
      from = as.POSIXct("2012-08-01 00:00:00", tz = "UTC"),
      to   = as.POSIXct("2012-09-01 00:00:00", tz = "UTC"),
      by   = "1 week"
    ),
    minor_breaks = seq(
      from = as.POSIXct("2012-08-01 00:00:00", tz = "UTC"),
      to   = as.POSIXct("2012-09-01 00:00:00", tz = "UTC"),
      by   = "1 day"
    ),
    date_labels = "%b %d %Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  scale_color_manual(values = c("grey30", "dodgerblue3", "firebrick2"), labels = ~sub("_", " ", .x)) +
  guides(color = guide_legend(ncol = 1)) +
  scale_y_continuous(labels = ~sub("-", "\u2212", .x)) +
  facet_wrap(~ IMF, ncol = 1, labeller = label_parsed) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 8),
        axis.text.x = element_text(colour = "black", angle = 45, vjust = 1, hjust = 1),
        axis.title.x = element_blank(),
        strip.text = element_text(size = 8, margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.margin = unit(c(5.5, 5.5, 5.5, 5.5), "pt"),
        legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
        legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.text = element_text(size = 8, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
        legend.key.spacing.x = unit(0.3, units = "cm"), 
        legend.key.width = unit(0.3, units = "cm"),
        legend.key.height = unit(0.35, units = "cm"),
        legend.key.spacing.y = unit(0, units = "cm"),
        legend.spacing.x =  unit(1.5, units = "cm"),
        legend.position = "top",
        legend.justification = "left",
        legend.direction = "horizontal",
        legend.title = element_blank()) +
  labs(y = expression("GOM [pg m"^-3*"], ozone [ppb], spec. hum. [g kg"^-1*"]"))

p_imf

# Both decomposition plots in one figure (a, b)
p_imf_centred <- plot_grid(NULL, p_imf, NULL, ncol = 1, rel_heights = c(0.14, 0.72, 0.14))

png(paste0(path_figures, "/Mauna_Loa_decomposition.png"), width = 160, height = 180, units = "mm", res = 600)
print(ggdraw(plot_grid(p2, p_imf_centred, ncol = 2, rel_widths = c(0.63, 0.37))) +
        draw_label("a", x = 0.015, y = 0.985, size = 14, fontface = "bold") +
        draw_label("b", x = 0.655, y = 0.875, size = 14, fontface = "bold"))
dev.off()

##############################################################################
# Analysis of BELTSVILLE EEMD & HHT results
##############################################################################
eemd_df_list_BEL <- Map(function(res, varname) {
  eemd_res <- as.data.frame(res$eemd_result)
  n_imfs <- ncol(eemd_res) - 1
  eemd_res %>%
    mutate(time = time_vector_BEL) %>%
    pivot_longer(cols = -time, names_to = "IMF", values_to = "Value") %>%
    mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:n_imfs), "Residual")),
           Variable = varname)
}, results_decomposition_BEL, variables_BEL)

p_sig_gom_BEL <- plot_eemd_significance_gg(results_decomposition_BEL[[2]]$significance,
                                           main = "GOM, 99% CI")

png(paste0(path_figures, "/Beltsville_significance_GOM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_gom_BEL)
dev.off()

p_sig_hum_BEL <- plot_eemd_significance_gg(results_decomposition_BEL[[3]]$significance,
                                           main = "Specific humidity, 99% CI")

png(paste0(path_figures, "/Beltsville_significance_humidity.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_hum_BEL)
dev.off()

p_sig_ozone_BEL <- plot_eemd_significance_gg(results_decomposition_BEL[[4]]$significance,
                                             main = "Ozone, 99% CI")

png(paste0(path_figures, "/Beltsville_significance_ozone.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_ozone_BEL)
dev.off()

p_sig_gem_BEL <- plot_eemd_significance_gg(results_decomposition_BEL[[5]]$significance,
                                           main = "GEM, 99% CI")

png(paste0(path_figures, "/Beltsville_significance_GEM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_gem_BEL)
dev.off()

p_sig_pbm_BEL <- plot_eemd_significance_gg(results_decomposition_BEL[["PBM"]]$significance,
                                           main = "PBM, 99% CI")

png(paste0(path_figures, "/Beltsville_significance_PBM.png"), width = 120, height = 90, units = "mm", res = 500)
print(p_sig_pbm_BEL)
dev.off()

# Combine all summaries into one table
full_summary_BEL <- results_decomposition_BEL %>%
  lapply(`[[`, "summary") %>%
  bind_rows() %>%
  dplyr::select(Variable, IMF, Dominant_Period,
                any_of(c("p_value", "Peaks", "Tbar", "Ebar", "df", "E_low", "E_high", "Significant")),
                everything(),
                -any_of("Energy")) %>%
  mutate(Dominant_Period = Dominant_Period/12) %>%  # to days
  mutate(across(where(is.numeric), ~ round(.x, 2)))

#write.csv(full_summary, file = "Beltsville_IMF_summary.csv", row.names = FALSE)

# Correlation of significant IMFs
sig_list_BEL <- full_summary_BEL %>%
  dplyr::filter(Significant) %>%
  dplyr::group_by(Variable) %>%
  dplyr::summarise(Significant_IMFs = list(as.character(IMF)), .groups = "drop")

get_imf_timeseries <- function(results, varname, imfs = NULL) {
  df <- as.data.frame(results[[varname]]$eemd_result)
  colnames(df) <- gsub(" ", "", colnames(df))   # "IMF 1" -> "IMF1"
  
  # keep only IMF columns (drop Residual)
  df <- df[ , grep("^IMF\\d+$", colnames(df)), drop = FALSE]
  
  if (!is.null(imfs)) {
    imfs <- gsub(" ", "", imfs)                 # clean requested names too
    imfs <- intersect(imfs, colnames(df))       # only keep those that exist
    df <- df[ , imfs, drop = FALSE]
  }
  
  df$time <- time_vector
  df
}
get_imf_timeseries <- function(results, varname, time_vector, imfs = NULL) {
  df <- as.data.frame(results[[varname]]$eemd_result)
  colnames(df) <- gsub(" ", "", colnames(df))   # "IMF 1" -> "IMF1"
  
  # keep only IMF columns (drop Residual)
  df <- df[ , grep("^IMF\\d+$", colnames(df)), drop = FALSE]
  
  if (!is.null(imfs)) {
    imfs <- gsub(" ", "", imfs)                 # clean requested names too
    imfs <- intersect(imfs, colnames(df))       # only keep those that exist
    df <- df[ , imfs, drop = FALSE]
  }
  
  df$time <- time_vector
  df
}

gom_original_sig_BEL <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "GOM"][[1]]
gom_corr_sig_BEL <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "GOM_corrected"][[1]]
shum_sig_BEL     <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "Specific humidity"][[1]]
ozone_sig_BEL <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "Ozone"][[1]]
gem_sig_BEL <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "GEM"][[1]]
pbm_sig_BEL <- sig_list_BEL$Significant_IMFs[sig_list_BEL$Variable == "PBM"][[1]]

gom_original_df_BEL <- get_imf_timeseries(results_decomposition_BEL, "GOM", time_vector = time_vector_BEL, gom_original_sig_BEL)
gom_corr_df_BEL  <- get_imf_timeseries(results_decomposition_BEL, "GOM_corrected", time_vector = time_vector_BEL, gom_corr_sig_BEL)
shum_df_BEL      <- get_imf_timeseries(results_decomposition_BEL, "Specific humidity", time_vector = time_vector_BEL, shum_sig_BEL)
ozone_df_BEL <- get_imf_timeseries(results_decomposition_BEL, "Ozone", time_vector = time_vector_BEL, ozone_sig_BEL)
gem_df_BEL <- get_imf_timeseries(results_decomposition_BEL, "GEM", time_vector = time_vector_BEL, gem_sig_BEL)
pbm_df_BEL <- get_imf_timeseries(results_decomposition_BEL, "PBM", time_vector = time_vector_BEL, pbm_sig_BEL)

cor_matrix_gom_orig_hum_BEL <- cor(gom_original_df_BEL[setdiff(names(gom_original_df_BEL), "time")],
                                   shum_df_BEL[setdiff(names(shum_df_BEL), "time")],
                                   use = "pairwise.complete.obs",
                                   method = "pearson")

cor_matrix_gom_hum_BEL <- cor(gom_corr_df_BEL[setdiff(names(gom_corr_df_BEL), "time")],
                              shum_df_BEL[setdiff(names(shum_df_BEL), "time")],
                              use = "pairwise.complete.obs",
                              method = "pearson")

cor_matrix_gom_hum_BEL

cor_matrix_gom_orig_ozone_BEL <- cor(gom_original_df_BEL[ setdiff(names(gom_original_df_BEL), "time") ],
                                     ozone_df_BEL[ setdiff(names(ozone_df_BEL),    "time") ],
                                     use = "pairwise.complete.obs",
                                     method = "pearson")

cor_matrix_gom_ozone_BEL <- cor(gom_corr_df_BEL[ setdiff(names(gom_corr_df_BEL), "time") ],
                                ozone_df_BEL[ setdiff(names(ozone_df_BEL),    "time") ],
                                use = "pairwise.complete.obs",
                                method = "pearson")

cor_matrix_gom_ozone_BEL

cor_matrix_gem_hum_BEL <- cor(gem_df_BEL[setdiff(names(gem_df_BEL), "time")],
                              shum_df_BEL[setdiff(names(shum_df_BEL), "time")],
                              use = "pairwise.complete.obs",
                              method = "pearson")

cor_matrix_gem_hum_BEL

cor_matrix_gem_ozone_BEL <- cor(gem_df_BEL[ setdiff(names(gem_df_BEL), "time") ],
                                ozone_df_BEL[ setdiff(names(ozone_df_BEL),    "time") ],
                                use = "pairwise.complete.obs",
                                method = "pearson")

cor_matrix_gem_ozone_BEL

common_times_BEL <- intersect(pbm_df_BEL$time, shum_df_BEL$time)
pbm_df_sub_BEL <- pbm_df_BEL[pbm_df_BEL$time %in% common_times_BEL, ]
shum_df_sub_BEL <- shum_df_BEL[shum_df_BEL$time %in% common_times_BEL, ]
cor_matrix_pbm_hum_BEL <- cor(pbm_df_sub_BEL[setdiff(names(pbm_df_sub_BEL), "time")],
                              shum_df_sub_BEL[setdiff(names(shum_df_sub_BEL), "time")],
                              use = "pairwise.complete.obs",
                              method = "pearson")

cor_matrix_pbm_hum_BEL

common_times_BEL_2 <- intersect(pbm_df_BEL$time, ozone_df_BEL$time)
pbm_df_sub_BEL_2 <- pbm_df_BEL[pbm_df_BEL$time %in% common_times_BEL_2, ]
ozone_df_sub_BEL <- ozone_df_BEL[ozone_df_BEL$time %in% common_times_BEL_2, ]
cor_matrix_pbm_ozone_BEL <- cor(pbm_df_sub_BEL_2[ setdiff(names(pbm_df_sub_BEL), "time") ],
                                ozone_df_sub_BEL[ setdiff(names(ozone_df_sub_BEL),    "time") ],
                                use = "pairwise.complete.obs",
                                method = "pearson")

cor_matrix_pbm_ozone_BEL


amplitude_df_list_BEL <- Map(function(res, var) {
  create_amplitude_df(res$eemd_result, time_vector_BEL, var)
}, results_decomposition_BEL, variables_BEL)
names(amplitude_df_list_BEL) <- variables_BEL

amplitude_df_GOM_BEL <- amplitude_df_list_BEL[["GOM"]]
amplitude_df_GOM_corrected_BEL <- amplitude_df_list_BEL[["GOM_corrected"]]
amplitude_df_SH_BEL <- amplitude_df_list_BEL[["Specific humidity"]]
amplitude_df_O3_BEL <- amplitude_df_list_BEL[["Ozone"]]
amplitude_df_GEM_BEL <- amplitude_df_list_BEL[["GEM"]]
amplitude_df_PBM_BEL <- amplitude_df_list_BEL[["PBM"]]

amplitude_df_selected_BEL <- rbind(amplitude_df_GOM_corrected_BEL, amplitude_df_SH_BEL, amplitude_df_O3_BEL) %>% 
  mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:14), "Residual")))

max(amplitude_df_selected_BEL$Value[amplitude_df_selected_BEL$IMF == "Residual"])
min(amplitude_df_selected_BEL$Value[amplitude_df_selected_BEL$IMF == "Residual"])
# Correlation plot
order_imfs <- function(nms) {
  idx <- suppressWarnings(as.integer(sub("^IMF", "", nms)))
  nms[order(idx)]
}

heatmap_rect <- function(M, xlab, ylab, title = "") {
  # enforce numeric IMF order on matrix dims
  r_ord <- if (all(grepl("^IMF\\d+$", rownames(M)))) order_imfs(rownames(M)) else rownames(M)
  c_ord <- if (all(grepl("^IMF\\d+$", colnames(M)))) order_imfs(colnames(M)) else colnames(M)
  M     <- M[r_ord, c_ord, drop = FALSE]
  
  df <- as.data.frame(M) |>
    tibble::rownames_to_column(var = ylab) |>
    pivot_longer(-dplyr::all_of(ylab), names_to = xlab, values_to = "r")
  
  # enforce factor levels so ggplot uses the intended order
  df[[ylab]] <- factor(df[[ylab]], levels = rev(r_ord))  # IMF1 at top
  df[[xlab]] <- factor(df[[xlab]], levels = c_ord)
  
  ggplot(df, aes(x = .data[[xlab]], y = .data[[ylab]], fill = r)) +
    geom_tile(size = 1.5) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.2) +
    scale_fill_gradient2(limits = c(-1, 1), low = "red2", mid = "white", high = "blue2",) +
    labs(title = title, x = xlab, y = ylab, fill = "") +
    theme_bw(base_size = 7) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          text = element_text(size = 7),
          legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
          legend.box.margin = margin(t = 0, r = 0, b = 0, l = 5),
          legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
          legend.text = element_text(size = 7, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
          legend.key.spacing.x = unit(0.3, units = "cm"), 
          legend.key.width = unit(0.3, units = "cm"),
          legend.key.height = unit(0.5, units = "cm"),
          legend.spacing.x =  unit(1.5, units = "cm"),
          legend.title = element_blank())
}


p_gom_orig_hum_BEL <- heatmap_rect(cor_matrix_gom_orig_hum_BEL,
                                   xlab = "Specific humidity",
                                   ylab = "GOM original",
                                   title = "")

p_gom_orig_hum_BEL

png(paste0(path_figures, "/Beltsville_GOM&hum_original.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_orig_hum_BEL)
dev.off()

p_gom_corr_hum_BEL <- heatmap_rect(cor_matrix_gom_hum_BEL,
                                   xlab = "Specific humidity",
                                   ylab = "GOM",
                                   title = "")

p_gom_corr_hum_BEL

png(paste0(path_figures, "/Beltsville_GOM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_corr_hum_BEL)
dev.off()

p_gom_orig_ozone_BEL <- heatmap_rect(cor_matrix_gom_orig_ozone_BEL,
                                     xlab = "Ozone",
                                     ylab = "GOM original",
                                     title = "")

p_gom_orig_ozone_BEL

png(paste0(path_figures, "/Beltsville_GOM&ozone_original.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_orig_ozone_BEL)
dev.off()

p_gom_corr_ozone_BEL <- heatmap_rect(cor_matrix_gom_ozone_BEL,
                                     xlab = "Ozone",
                                     ylab = "GOM",
                                     title = "")

p_gom_corr_ozone_BEL

png(paste0(path_figures, "/Beltsville_GOM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gom_corr_ozone_BEL)
dev.off()

p_gem_hum_BEL <- heatmap_rect(cor_matrix_gem_hum_BEL,
                              xlab = "Specific humidity",
                              ylab = "GEM",
                              title = "")

p_gem_hum_BEL

png(paste0(path_figures, "/Beltsville_GEM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gem_hum_BEL)
dev.off()

p_gem_ozone_BEL <- heatmap_rect(cor_matrix_gem_ozone_BEL,
                                xlab = "Ozone",
                                ylab = "GEM",
                                title = "")

p_gem_ozone_BEL

png(paste0(path_figures, "/Beltsville_GEM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_gem_ozone_BEL)
dev.off()

p_pbm_hum_BEL <- heatmap_rect(cor_matrix_pbm_hum_BEL,
                              xlab = "Specific humidity",
                              ylab = "PBM",
                              title = "")

p_pbm_hum_BEL

png(paste0(path_figures, "/Beltsville_PBM&hum_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_pbm_hum_BEL)
dev.off()

p_pbm_ozone_BEL <- heatmap_rect(cor_matrix_pbm_ozone_BEL,
                                xlab = "Ozone",
                                ylab = "PBM",
                                title = "")

p_pbm_ozone_BEL

png(paste0(path_figures, "/Beltsville_PBM&ozone_corr.png"), width = 95, height = 70, units = "mm", res = 500)
print(p_pbm_ozone_BEL)
dev.off()


# PLOT
var_labels_BEL <- c(
  "GEM"               = 'atop("GEM", "[ng m"^-3*"]")',
  "GOM"               = 'atop("GOM", "[pg m"^-3*"]")',
  "GOM_corrected"     = 'atop("GOM corrected", "[pg m"^-3*"]")',
  "PBM"               = 'atop("PBM", "[pg m"^-3*"]")',
  "Ozone"             = 'atop("Ozone", "[ppb]")',
  "Specific humidity" = 'atop("Spec. hum.", "[g kg"^-1*"]")'
)

p <- ggplot(data = dplyr::filter(data_long_BEL, !is.na(Value))) +
  geom_line(aes(x = datetime, y = Value), na.rm = TRUE, linewidth = 0.2, color = "grey20") +
  facet_wrap(~ Variable, scales = "free_y", strip.position = "left", ncol = 1,
             labeller = labeller(Variable = as_labeller(var_labels_BEL, label_parsed))) +
  labs(y = NULL, x = "") +
  scale_x_datetime(
    limits = as.POSIXct(c("2011-01-01 00:00:00", "2023-01-01 00:00:00")),
    date_breaks = "1 year",
    date_labels = "%Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, size = 7),
        panel.grid.minor.y = element_blank(),
        strip.text = element_text(margin = margin(0.5, 0.5, 0.5, 0.5, unit = "mm")))

p

png(paste0(path_figures, "/Beltsville_all.png"), width = 170, height = 120, units = "mm", res = 500)
print(p)
dev.off()

# Decomposition plot ALL IMFs
p2 <- ggplot() +
  geom_line(data = dplyr::filter(amplitude_df_selected_BEL, !(IMF %in% c("IMF1", "IMF2", "IMF3", "IMF4")) & Variable == "GOM_corrected" & Type == "IMF oscillation"),
            aes(x = time, y = Value, group = Variable), linewidth = 0.2, color = "grey20") +
  scale_x_datetime(
    limits = as.POSIXct(c("2011-01-01 00:00:00", "2023-01-01 00:00:00")),
    date_breaks = "1 year",
    date_labels = "%Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  scale_y_continuous(labels = ~sub("-", "\u2212", .x)) +
  facet_wrap(~ IMF, ncol = 1, scales = "free_y", strip.position = "right", labeller = label_parsed) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.text.x = element_text(colour = "black", angle = 45, vjust = 1, hjust = 1),
        axis.title.x = element_blank(),
        strip.text = element_text(margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.margin = unit(c(5.5, 5.5, 5.5, 9.5), "pt"),
        legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
        legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.text = element_text(size = 8, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
        legend.key.spacing.x = unit(0.3, units = "cm"), 
        legend.key.width = unit(0.3, units = "cm"),
        legend.spacing.x =  unit(1.5, units = "cm"),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.title = element_blank()) +
  labs(y = expression("GOM oscillation [pg m"^-3*"]"))

p2

png(paste0(path_figures, "/Beltsville_decomposition_GOM.png"), width = 120, height = 150, units = "mm", res = 1500)
print(p2)
dev.off()

# Decomposition plot multi-day oscillation
p_imf <- ggplot() +
  geom_line(data = dplyr::filter(amplitude_df_selected_BEL, IMF %in% c("IMF5", "IMF8"), Type == "IMF oscillation"), aes(x = time, y = Value, group = Variable, color = Variable), linewidth = 0.4) +
  scale_x_datetime(
    limits = as.POSIXct(c("2012-08-01 00:00:00", "2012-09-01 00:00:00"), tz = "UTC"),
    breaks = seq(
      from = as.POSIXct("2012-08-01 00:00:00", tz = "UTC"),
      to   = as.POSIXct("2012-09-01 00:00:00", tz = "UTC"),
      by   = "1 week"
    ),
    minor_breaks = seq(
      from = as.POSIXct("2012-08-01 00:00:00", tz = "UTC"),
      to   = as.POSIXct("2012-09-01 00:00:00", tz = "UTC"),
      by   = "1 day"
    ),
    date_labels = "%b %d %Y",
    expand = expansion(mult = 0.01, add = 0)
  ) +
  scale_color_manual(values = c("grey30", "dodgerblue3", "firebrick2")) +
  scale_y_continuous(labels = ~sub("-", "\u2212", .x)) +
  facet_wrap(~ IMF, ncol = 1, labeller = label_parsed) +
  theme_bw() +
  theme(text = element_text(size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 8),
        axis.text.x = element_text(colour = "black", angle = 45, vjust = 1, hjust = 1),
        axis.title.x = element_blank(),
        strip.text = element_text(size = 8, margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.margin = unit(c(5.5, 5.5, 5.5, 9.5), "pt"),
        legend.box.spacing = margin(t = 0, r = 0, b = 0, l = 0),
        legend.box.margin = margin(t = 0, r = 40, b = 0, l = 0),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.text = element_text(size = 8, colour = "black", margin = margin(t = 0, r = 0, b = 0, l = 0.5)),
        legend.key.spacing.x = unit(0.3, units = "cm"), 
        legend.key.width = unit(0.3, units = "cm"),
        legend.spacing.x =  unit(1.5, units = "cm"),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.title = element_blank()) +
  labs(y = expression("GOM [pg m"^-3*"], ozone [ppb], spec. hum. [g kg"^-1*"]"))

p_imf

png(paste0(path_figures, "/Beltsville_decomposition_imf5&8.png"), width = 68, height = 120, units = "mm", res = 1500)
print(p_imf)
dev.off()


# Figure S5 panels (Beltsville). The two PNGs were combined into the final figure in Inkscape.
# Panel a: time series of all variables
data_S5a <- dplyr::filter(data_long_BEL, !is.na(Value)) %>%
  dplyr::mutate(Variable = dplyr::recode(Variable, "GOM_corrected" = "Corrected GOM"))

p_S5a <- ggplot(data_S5a) +
  geom_line(aes(x = datetime, y = Value), linewidth = 0.2, color = "grey20", na.rm = TRUE) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 1) +
  scale_x_datetime(date_breaks = "1 year", date_labels = "%Y") +
  labs(x = NULL, y = expression("GEM [ng m"^-3*"], GOM & PBM [pg m"^-3*"], spec. hum. [g kg"^-1*"], ozone [ppb]")) +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        panel.grid.minor.y = element_blank())

png(paste0(path_figures, "/Beltsville_S5_panel_a.png"), width = 139.954, height = 119.9896, units = "mm", res = 600)
print(p_S5a)
dev.off()

# Panel b: residual of corrected GOM
data_S5b <- dplyr::filter(amplitude_df_selected_BEL, Variable == "GOM_corrected", IMF == "Residual", Type == "IMF oscillation") %>%
  dplyr::mutate(lab = "GOM~residual~-~Beltsville")

p_S5b <- ggplot(data_S5b) +
  geom_line(aes(x = time, y = Value), linewidth = 0.2) +
  facet_wrap(~ lab, labeller = label_parsed) +
  scale_x_datetime(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = c(-0.2, 0, 0.2), labels = c(expression(-0.2), "0", "0.2")) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.ticks = element_line(linewidth = 0.6),
        axis.ticks.length = unit(3, "pt"),
        plot.margin = margin(1, 8, 0, 4, "pt"))

png(paste0(path_figures, "/Beltsville_S5_panel_b.png"), width = 132.969, height = 17.78, units = "mm", res = 600)
print(p_S5b)
dev.off()
