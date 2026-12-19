#################################################################################
# ANALYSIS AND VISUALIZATION for HYSPLIT back trajectories at Mauna Loa, Hawaii
# DATA USED: HYSPLIT-generated trajectories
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

HYSPLIT_filename_1 <- "Mauna_Loa_HYSPLIT_df_2012.rds"
HYSPLIT_filename_2 <- "Mauna_Loa_HYSPLIT_df_2019.rds"

# Install required packages (DO THIS STEP ONLY THE FIRST TIME)
required_packages <- c("tidyverse", "cowplot")
install.packages(setdiff(required_packages, rownames(installed.packages())), dependencies = TRUE, repos = "https://cloud.r-project.org")

# Load required packages
lapply(c("tidyverse", "cowplot"), require, character.only = TRUE)

# ---- Hour-into-the-past vs. back-trajectory elevation ----
# Shows that August 2012 trajectories more often touched the upper troposphere (UT)

UT_threshold <- 500  # hPa; pressure level separating UT from middle/lower troposphere

traj_all <- readRDS(file.path(path_data, HYSPLIT_filename_1)) %>% 
  rbind(readRDS(file.path(path_data, HYSPLIT_filename_2)))

traj_elevation <- traj_all |>
  dplyr::mutate(year = paste("August", year(dateTime_UTC_i)),
         hours_back = -hour_along) |>
  dplyr::group_by(year, hours_back) |>
  dplyr::summarise(
    mean_pressure = mean(pressure_hPa, na.rm = TRUE),
    q25_pressure  = quantile(pressure_hPa, 0.1, na.rm = TRUE),
    q75_pressure  = quantile(pressure_hPa, 0.9, na.rm = TRUE),
    frac_UT       = mean(pressure_hPa < UT_threshold, na.rm = TRUE))

p_elev <- ggplot(traj_elevation, aes(x = hours_back, color = year, fill = year)) +
  geom_ribbon(aes(ymin = q25_pressure, ymax = q75_pressure), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_pressure), linewidth = 0.8) +
  geom_hline(yintercept = UT_threshold, linetype = "dashed", color = "grey40") +
  annotate("text", x = max(traj_elevation$hours_back) * 0.98, y = UT_threshold - 18,
           label = "UT/FT threshold (500 hPa)", hjust = 1, size = 2.8, color = "grey40") +
  scale_y_reverse(name = "Pressure (hPa)") +
  scale_x_continuous(name = NULL) +
  scale_color_manual(values = c("August 2012" = "#E07B39", "August 2019" = "#3A7DC9")) +
  scale_fill_manual(values  = c("August 2012" = "#E07B39", "August 2019" = "#3A7DC9")) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "top",
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_elev

p_frac_UT <- ggplot(traj_elevation, aes(x = hours_back, y = frac_UT * 100, color = year)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = c("August 2012" = "#E07B39", "August 2019" = "#3A7DC9")) +
  scale_x_continuous(name = "Hours into the past") +
  scale_y_continuous(name = "Trajectories in
UT/FT [%]") +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none")

p_frac_UT

p_merged <- plot_grid(p_elev, p_frac_UT, ncol = 1, rel_heights = c(2, 1), align = "v", axis = "lr")

p_merged

png(paste0(path_figures, "/HYSPLIT_elevation_vs_hours_back.png"), width = 177, height = 150, units = "mm", res = 500)
print(p_merged)
dev.off()

# Share of unique trajectories that ever went above each pressure threshold (values reported in the manuscript)
traj_ever_UT <- traj_all |>
  dplyr::group_by(year = paste("August", year(dateTime_UTC_i)), ID_unique) |>
  dplyr::summarise(min_pressure = min(pressure_hPa, na.rm = TRUE), .groups = "drop") |>
  dplyr::group_by(year) |>
  dplyr::summarise(n_trajectories = dplyr::n(),
                   pct_450 = 100 * mean(min_pressure < 450),
                   pct_500 = 100 * mean(min_pressure < 500),
                   pct_550 = 100 * mean(min_pressure < 550))
print(traj_ever_UT)
