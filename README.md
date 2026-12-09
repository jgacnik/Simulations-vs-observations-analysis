# Simulations vs observations analysis for atmospheric reactive mercury (RM)
<!-- Once the Zenodo data record is published, paste its DOI badge (from the record page) on the line below. -->

Data analysis and visualization of atmospheric reactive mercury (RM) data, obtained from observation stations and from MCHgMAP modelling ensemble. The results obtained using this analysis are presented in Gačnik et al. (_under review_), "Atmospheric reactive mercury: Bias-corrected observations and modelling". Different types of data analysis and visualizations used here include: 
- bias correction model for RM observations
- comparison of modeled and observed atmospheric RM values
- case study for a high-elevation RM observation site at Mauna Loa, Hawaii
- HYSPLIT back-trajectory analysis for Mauna Loa

## Instructions for use:
1) Clone or download the repository and download the relevant datasets from the open-access repository connected to the main article. Save the datasets in the "data" directory. <!-- Replace "the open-access repository connected to the main article" with the Zenodo DOI link once reserved. -->
2) Open "Simulations-vs-observations-analysis.Rproj" in RStudio. This sets the repository root as the working directory.
3) Open the required analysis script from the "scripts" directory:
   - "Analysis_models_vs_observations.R" compares model output with observations.
   - "Analysis_GOM_correction_model.R" analyzes the GOM correction model.
   - "Analysis_Mauna_Loa_case_study.R" analyzes the Mauna Loa and Beltsville case studies.
   - "Analysis_HYSPLIT_trajectories.R" analyzes the Mauna Loa HYSPLIT trajectories.
4) The paths in these scripts are relative to the project root and do not need to be changed. Keep the "data", "figures", "scripts", "shapes", and "tables" directories in their existing locations.
5) Run each script's package-installation command only the first time, then comment it out.
6) Run the analysis code line by line with CTRL + ENTER.

## Data note:
- Several large input datasets are intentionally not tracked by Git; the complete list is in ".gitignore". Store these files locally in the "data" directory.
- "Analysis_HYSPLIT_trajectories.R" expects "Mauna_Loa_HYSPLIT_df_2012.rds" and "Mauna_Loa_HYSPLIT_df_2019.rds" in the "data" directory.
- The analysis scripts and related function scripts are designed for the repository's specific atmospheric Hg model outputs and observational datasets. Different input structures may require changes to the marked data-reading sections.

- Contact jan.gacnik@ijs.si for any questions or problems that occur with the use of this utility.

## How to cite:
If you used parts of this code in your work, please cite the article, Gačnik et al. (_under review_), "Atmospheric reactive mercury: Bias-corrected observations and modelling", and the dataset on Zenodo. GitHub's "Cite this repository" button gives a citation for the code.

## License:
The code is under the MIT License (see "LICENSE"). The datasets on Zenodo are under CC BY 4.0, except the third-party files listed in the Zenodo description, which keep their providers' terms.
