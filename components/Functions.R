# Function to parse vector-like parameters
parse_vector <- function(x, type = "character") {
  if (type == "numeric") {
    as.numeric(strsplit(x, ",")[[1]])
  } else {
    strsplit(x, ",")[[1]]
  }
}

# Create simulation data.frames from time × lon × lat array for further processing.
# Optional argument "shift_lon" to harmonize longitudes to the same format for all individual models (not used for model ensemble)
expand_simulation <- function(sim_vec, lon, lat, time, shift_lon = FALSE) {
  df <- expand.grid(lon = lon, lat = lat, time = as.Date(origin_date + days(time)))
  
  if (shift_lon) {
    df$lon <- ((df$lon + 180) %% 360 - 180)
  }
  
  # Check if the vector name contains '_std' or '_mean' and mutate accordingly
  if (grepl("_std", deparse(substitute(sim_vec)))) {
    df <- df %>%
      mutate(simulated_std = sim_vec)
  } else if (grepl("_mean", deparse(substitute(sim_vec)))) {
    df <- df %>%
      mutate(simulated_mean = sim_vec)
  }
  
  return(df)
}

# Function to match all time × lon × lat points of simulated values to corresponding observations
# The function uses matching through Euclidean distance calculation (nearest neighbor pairs)
match_model_to_obs <- function(simulation_df, observations_df, var_name, include_std = FALSE) {
  matched_list <- list()
  unique_times <- sort(unique(observations_df$time))
  
  for (t in unique_times) {
    obs_t <- observations_df[observations_df$time == t, ]
    sim_t <- simulation_df[simulation_df$time == t, ]
    if (nrow(obs_t) == 0 || nrow(sim_t) == 0) next
    
    # Run nearest neighbor search
    nn_result <- nn2(data = sim_t[, c("lon", "lat")], query = obs_t[, c("lon", "lat")], k = 1)
    
    # Join matched model values
    obs_t[[paste0("mean_", var_name, "_simulated")]] <- sim_t$simulated_mean[nn_result$nn.idx[, 1]]
    
    # If include_std is TRUE, also join the standard deviation
    if (include_std) {
      obs_t[[paste0("std_", var_name, "_simulated")]] <- sim_t$simulated_std[nn_result$nn.idx[, 1]]
    }
    
    matched_list[[length(matched_list) + 1]] <- obs_t
  }
  
  bind_rows(matched_list)
}

# Function to format the data frames of matched model-observation data for each model
prepare_result_df <- function(GOM_df, PBM_df, RM_df, model_name) {
  GOM_df %>%
    full_join(PBM_df, by = colnames(observations)) %>%
    full_join(RM_df, by = colnames(observations)) %>%
    mutate(Site_class = case_when(
      SiteID %in% c("Hedo", "Oga", "DE0002R", "GB0048R") ~ "R",
      TRUE ~ Site_class
    )) %>%
    arrange(SiteName) %>%
    rename("mean_GOM_observed" = mean_GOM,
           "mean_PBM_observed" = mean_PBM,
           "mean_RM_observed" = mean_RM,
           "mean_GOM corrected_observed" = mean_GOM_corrected,
           "mean_RM corrected_observed" = mean_RM_corrected,
           "std_GOM_observed" = std_GOM,
           "std_PBM_observed" = std_PBM,
           "std_RM_observed" = std_RM) %>%
    mutate("mean_GOM corrected_simulated" = mean_GOM_simulated,
           "mean_RM corrected_simulated" = mean_RM_simulated,
           "std_GOM corrected_observed" = std_GOM_observed,
           "std_RM corrected_observed" = std_RM_observed) %>%
    pivot_longer(cols = starts_with(c("mean_", "std_")), 
                 names_to = c("stat", "pollutant", "measure"), 
                 names_sep = "_",
                 values_to = "value") %>%
    pivot_wider(names_from = c("stat", "measure"),
                values_from = value,
                names_glue = "{measure} {stat}") %>%
    mutate(model_type = model_name)
  
}

