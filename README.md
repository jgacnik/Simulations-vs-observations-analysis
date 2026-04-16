# Simulations vs observations analysis for atmospheric reactive mercury (RM)
Data analysis and visualization of atmospheric reactive mercury (RM) data, obtained from observation stations and from MCHgMAP modelling ensemble. The results obtained using this analysis are presented in Gačnik et al. (_under review_), "Atmospheric reactive mercury: Bias-corrected observations and modelling". Different types of data analysis and visualizations used here include: 
- bias correction model for RM observations
- comparison of modeled and observed atmospheric RM values
- case study for a high-elevation RM observation site at Mauna Loa, Hawaii
- HYSPLIT back-trajectory analysis for Mauna Loa

## Instructions for use:
1) Download relevant datasets from the open access repository connected to the main article. Save the downloaded datasets into the "data" directory.
2) Open one of the data analysis R scripts containted in the directory "scripts". The relevant scripts are named with suffix "Analysis", e.g., "Analysis_models_vs_observations.R". The R scripts named with suffix "Functions" contain relevant custom functions used in the analysis scripts - these scripts do not need to be opened for running.
3) Set parameters in the header of the R script file for analysis. Only changing different "path" parameters is obligatory, while changing other parameters is optional. These parameters are read and used by R scripts.
4) Run the code line by line (CTRL + ENTER). R Studio is the recommended text editor for as it is optimized for working with R scripts and was also used and tested for this utility/repository.

- Contact jan.gacnik@ijs.si for any questions or problems that ocurr with the use of this utility.
- If you used parts of this code in your work, use the following citation: Gačnik et al. (_under review_), "Atmospheric reactive mercury: Bias-corrected observations and modelling"
