###############################################################################
# Hilbert-Huang transform functions for Gačnik et al. (2025)
# CITATION: Gačnik J., Žagar K., Hatvani I. G., Kern Z., and Vreča P. (in preparation): Climate change reflected in 40-year isotopic composition trends of precipitation in Slovenia
# CODE AUTHOR: JAN GAČNIK, MAY 2025
# R version: 4.4.2
###############################################################################
# Libraries used for the functions below are:
invisible(lapply(c("ggplot2", "dplyr", "tidyr", "Rlibeemd", "gsignal"), library, character.only = TRUE))

# --- NEW: peak counter used to estimate mean period Tbar ---
count_peaks <- function(x) {
  dx  <- diff(x)
  sdx <- sign(dx)
  sum(diff(sdx) == -2, na.rm = TRUE)  # + to - transition = local max
}

# --- NEW: Wu & Huang (2004) χ² significance test for EEMD/EMD IMFs ---
eemd_imf_significance <- function(eemd_res, alpha = 0.01) {
  eemd_df <- as.data.frame(eemd_res)
  # keep only IMF columns (drop Residual)
  imf_cols <- grep("^IMF\\s*\\d+$|^IMF\\d+$", colnames(eemd_df), value = TRUE)
  stopifnot(length(imf_cols) > 0)
  # clean names "IMF 1" -> "IMF1"
  imf_clean <- gsub(" ", "", imf_cols)
  names(eemd_df)[match(imf_cols, names(eemd_df))] <- imf_clean
  
  N <- nrow(eemd_df)
  
  stats <- lapply(imf_clean, function(nm) {
    x <- eemd_df[[nm]]
    En <- var(x, na.rm = TRUE)                 # energy
    peaks <- count_peaks(x)
    Tbar <- if (peaks > 0) N / peaks else NA   # mean period
    data.frame(IMF = nm, Energy = En, Peaks = peaks, Tbar = Tbar, stringsAsFactors = FALSE)
  })
  stats <- dplyr::bind_rows(stats)
  
  stats$Ebar <- 1 / stats$Tbar                 # expected mean energy under white noise
  stats$df   <- nrow(eemd_df) * stats$Ebar     # χ² degrees of freedom: ν = N/Tbar
  
  # χ² bounds (two-sided)
  q_low  <- mapply(function(df) if (is.finite(df) && df > 0) qchisq(alpha/2, df) else NA_real_, stats$df)
  q_high <- mapply(function(df) if (is.finite(df) && df > 0) qchisq(1 - alpha/2, df) else NA_real_, stats$df)
  stats$E_low  <- q_low  / nrow(eemd_df)
  stats$E_high <- q_high / nrow(eemd_df)
  
  stats$Significant <- with(stats, !is.na(Energy) & Energy > E_high)
  
  stats
}

analyze_variable <- function(time_series_clean, varname, time_vector,
                             n_sims = 50,              # kept for compatibility; unused now
                             normalize = TRUE,         # >>> CHANGED: optional normalization
                             alpha = 0.01) {           # >>> CHANGED: significance level for χ² bands
  # Optional normalization to unit variance (Wu & Huang’s line E*T≈1 assumes this)
  # >>> CHANGED
  x <- as.numeric(time_series_clean)
  if (normalize) x <- as.numeric(scale(x, center = TRUE, scale = TRUE))
  
  # EEMD (unchanged params; adjust if you like)
  eemd_res <- eemd(x, noise_strength = 0.2, ensemble_size = 100, S_number = 4)
  
  # Clean names like "IMF 1" -> "IMF1"
  colnames(eemd_res) <- gsub(" ", "", colnames(eemd_res))
  
  n_imfs <- ncol(as.data.frame(eemd_res)) - 1
  imf_names <- paste0("IMF", 1:n_imfs)
  
  # Dominant periods (unchanged)
  get_dominant_period <- function(imf) {
    spec <- spectrum(imf, plot = FALSE)
    dominant_freq <- spec$freq[which.max(spec$spec)]
    return(1 / dominant_freq)
  }
  dominant_periods <- sapply(imf_names, function(name) get_dominant_period(eemd_res[, name]))
  period_df <- data.frame(IMF = imf_names, Dominant_Period = dominant_periods)
  
  # Hilbert amplitudes (unchanged)
  amplitude_list <- lapply(imf_names, function(name) Mod(hilbert(as.numeric(eemd_res[, name]))))
  mean_amps   <- sapply(amplitude_list, mean)
  max_amps    <- sapply(amplitude_list, max)
  median_amps <- sapply(amplitude_list, median)
  amplitude_df <- data.frame(IMF = imf_names,
                             Mean_Amplitude = mean_amps,
                             Max_Amplitude = max_amps,
                             Median_Amplitude = median_amps)
  
  # >>> REMOVED: your Monte Carlo surrogate loop and p-values
  # (No longer needed when using Wu & Huang χ² significance bands)
  
  # >>> CHANGED: Wu & Huang (2004) χ² significance for each IMF
  sig_df_full <- eemd_imf_significance(eemd_res, alpha = alpha)
  # Keep only IMF rows and selected columns
  sig_df <- sig_df_full |>
    dplyr::select(IMF, Peaks, Tbar, Ebar, df, Energy, E_low, E_high, Significant)
  
  # Combine all summaries (>>> CHANGED: join with χ² significance results)
  summary_df <- period_df %>%
    dplyr::left_join(amplitude_df, by = "IMF") %>%
    dplyr::left_join(sig_df, by = "IMF") %>%
    dplyr::mutate(Variable = varname)
  
  return(list(summary = summary_df, eemd_result = eemd_res, significance = sig_df_full))
}

create_amplitude_df <- function(eemd_res, time_vector, varname) {
  eemd_df <- as.data.frame(eemd_res)
  colnames(eemd_df) <- gsub(" ", "", colnames(eemd_df))
  n_imfs <- ncol(eemd_df) - 1
  
  # --- amplitudes ---
  amplitude_list <- lapply(1:n_imfs, function(i) Mod(hilbert(as.numeric(eemd_df[, i]))))
  amp_df <- as.data.frame(do.call(cbind, amplitude_list))
  colnames(amp_df) <- paste0("IMF", 1:n_imfs)   # >>> CHANGED: include all IMFs
  amplitude_df <- amp_df %>%
    dplyr::mutate(time = time_vector) %>%
    tidyr::pivot_longer(cols = -time, names_to = "IMF", values_to = "Value") %>%
    dplyr::mutate(Variable = varname, Type = "Hilbert amplitude")
  
  # --- oscillations ---
  osc_df <- eemd_df %>%
    dplyr::mutate(time = time_vector) %>%
    tidyr::pivot_longer(cols = -time, names_to = "IMF", values_to = "Value") %>%
    dplyr::mutate(IMF = factor(IMF, levels = c(paste0("IMF", 1:n_imfs), "Residual")),
                  Variable = varname,
                  Type = "IMF oscillation")
  
  dplyr::bind_rows(amplitude_df, osc_df)
}

plot_eemd_significance_gg <- function(sig_df,
                                      main = "IMF significance (Wu & Huang 2004)") {
  ok <- with(sig_df, is.finite(Tbar) & is.finite(Energy) & is.finite(E_low) & is.finite(E_high))
  sd <- sig_df[ok, ]
  if (nrow(sd) == 0) stop("No valid IMF statistics to plot.")
  
  ggplot(sd, aes(x = log(Tbar), y = log(Energy))) +
    geom_ribbon(aes(ymin = log(E_low), ymax = log(E_high)),
                fill = "grey70", alpha = 0.4) +
    geom_point(aes(color = Significant), size = 2.3) +
    geom_text(aes(label = IMF), vjust = -1, size = 2.5) +
    geom_abline(intercept = 0, slope = -1, linetype = "dashed", color = "blue") +
    scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red")) +
    labs(title = main, x = "ln(T̄)", y = "ln(Energy)") +
    theme_bw(base_size = 7) + 
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 7),
          axis.title = element_text(size = 7))
}
