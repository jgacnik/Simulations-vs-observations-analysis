The parameters.txt contains values for changeable parameters for the plot. Some have to be changed, some are optional. File uses tab as the separator, adding spaces or removing tabs will result in improper reading of the .txt file by the R scripts.
Description of parameters:

- path_scripts:
Path to the directory where R scripts are located
- path_data:
Path to the directory where needed data files are located (e.g., model simulation netCDF files for map plots or textfiles with observational measurement data).
- path_figures
Path to the directory where figures will be generated.
- path_polygons_shapefile:
Path to the directory where shapefile containing polygons is located.
- model_filename:
Different names of the netCDF files from which the simulation data is obtained for further data analysis and plotting
IMPORTANT; has to be a netCDF file (.nc) 
- measurements_filename:
Different names of the files containing observational surface-level Hg measurements.
- dpi_set:
The DPI value of the figure that will be generated.
Values above 900 DPI are discouraged, could result in failure or very long processing time.
- custom_breaks:
The break values for each variable, which will be used for the color legend of the map. Very high maximal value is recommended, to not cut off extremes in data.
IMPORTANT: If break values are chosen badly (i.e. all values fall within one color bin), the script might be unable to generate an approptiate figure.
Make sure each bin defined by break values will contain at least some values and not be empty.
- unit_equation:
The equation used for converting the raw data in netCDF files. If = 1, the data will remain as in the original file.
The raw data is multiplied by the value of the unit equation.
- map_set:
The choice of "coastline" or "countries" for map with coastlines or with country borders, respectively.
- palette:
Different palettes used for different plots. Has to contain exactly the same number of colors as currently defined, otherwise the plots Will not be generated correctly.
Colors can be defined as hex codes, RGB values, R-defined color names ("black", "blue", "lightblue", etc.), and more.



