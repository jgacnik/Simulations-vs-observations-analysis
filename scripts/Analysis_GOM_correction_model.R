#################################################################################
# ANALYSIS AND VISUALIZATION, correction model for GOM biases
# DATA USED: Literature values of GOM biases with ancillary data
# AUTHOR: JAN GAČNIK, MAY 2025
# R version: 4.4.2
#################################################################################

#################################################################################
# Define paths, filenames, and parameters needed for analysis
#################################################################################
path_scripts <- "C:/Users/gacnik/Desktop/Simulations vs observations analysis/scripts"
path_data <- "C:/Users/gacnik/Desktop/Simulations vs observations analysis/data"
path_figures <- "C:/Users/gacnik/Desktop/Simulations vs observations analysis/figures"
path_tables <- "C:/Users/gacnik/Desktop/Simulations vs observations analysis/tables"

data_filename_biases <- "Supplementary_datasets.xlsx"

# Install required packages (DO THIS STEP ONLY THE FIRST TIME)
required_packages <- c("tidyverse", "readxl", "ggpubr")
install.packages(setdiff(required_packages, rownames(installed.packages())), dependencies = TRUE, repos = "https://cloud.r-project.org")

# Load required packages, set the directory where scripts are located and read functions
lapply(c("tidyverse", "readxl", "ggpubr"), require, character.only = TRUE)
setwd(path_scripts)

# Data reading
data_biases <- read_xlsx(path = file.path(path_data, data_filename_biases), sheet = "GOM bias data")
data_biases_long <- data_biases %>% 
  pivot_longer(cols = c(Ozone, Specific_humidity), names_to = "Variable", values_to = "Value") %>% 
  mutate(Variable = case_when(
    Variable == "Specific_humidity" ~ "Specific humidity",
    TRUE ~ Variable
  ))

# Visualization of data, visible lack of correlation for "zero air" data
p <- ggplot(data_biases_long) +
  geom_point(aes(x = Value, y = GOM_underestimation_factor), size = 0.8) +
  geom_smooth(aes(x = Value, y = GOM_underestimation_factor), method = "lm", linewidth = 0.7) +
  stat_cor(aes(x = Value, y = GOM_underestimation_factor, label =  paste(after_stat(rr.label), after_stat(p.label), sep = "~`,`~")),
           size = 3, label.x = 0, label.y = 7, p.accuracy = 0.001, r.accuracy = 0.001) +
  scale_y_continuous(expand = c(0, 0.4)) +
  facet_grid(Type ~ Variable, scales = "free") +
  labs(x = expression("Ozone concentration [ppb], specific humidity [g kg"^-1*"]"),
       y = expression("GOM underestimation factor")) +
  theme_bw() + 
  theme(axis.text.x = element_text(size = 7),
        axis.text.y = element_text(size = 7),
        axis.title.x = element_text(size = 8),
        axis.title.y = element_text(size = 8),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size = 7, margin = margin(1, 1, 1, 1, unit = "mm")),
        legend.position = "")
p

png(paste0(path_figures, "/Linear_regressions_correction_model.png"), width = 120, height = 100, units = "mm", res = 1000)
print(p)
dev.off()

# Two individual OLS regressions (ozone and spec. hum.), then MLR for ozone & spec. hum. together 
data_biases_ambient <- data_biases[data_biases$Type == "Ambient",]

simple.regression.O3 <- lm(GOM_underestimation_factor ~ Ozone, data = data_biases_ambient)
simple.regression.H2O <- lm(GOM_underestimation_factor ~ Specific_humidity, data = data_biases_ambient)
multiple.regression <- lm(GOM_underestimation_factor ~ Ozone + Specific_humidity, data = data_biases_ambient) 

summary(simple.regression.O3)
summary(simple.regression.H2O)
summary(multiple.regression)
