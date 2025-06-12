# Simulations vs observations analysis
Data analysis and visualization of atmospheric Hg computational simulations using different chemical transport models, and comparison with observational atmospheric Hg data. The results obtained using this analysis are presented in Gačnik et al. (_in preparation_), "Trend and uncertainty analysis of reactive mercury in the atmosphere"

## Instructions for use:
1) Open the "parameters.txt" file containted in the folder "components"; the folder also contains a "README_parameters.txt" file with descriptions of individual parameters used in the "parameters.txt" file.
2) Set parameters in the "parameters.txt" file. Only changing "path" is obligatory, while changing other parameters is optional.
3) Open the R script "Simulations_vs_observations_analysis.R" in R Studio and run the code line by line (CTRL + ENTER), as running the whole script will override plots (code for multiple plots is contained in the script). Other text editors that allow line-by-line script running will also work, however R Studio is still recommended as it is optimized for working with R scripts and was also used and tested for this utility/repository.

- IMPORTANT NOTE: The R script "Simulations_vs_observations_analysis.R" and the related R function scripts are designed to work with the netCDF outputs of specific atmospheric Hg models and specific textfile observational data. Use of the scripts with different shapes of netCDF model outputs and different shapes of observational data will require a certain degree of R script modification by the user. Nonetheless, the data reading steps are marked with comments and should be modifiable with some prior knowledge of the R language.
- Contact jan.gacnik@ijs.si for any questions or problems that ocurr with the use of this utility.
- If you used parts of this code in your work, use the following citation: Gačnik et al. (_in preparation_), "Trend and uncertainty analysis of reactive mercury in the atmosphere"