# AntTerrClim

## High-resolution data for projecting climate change impacts on Antarctic terrestrial environments and biodiversity

Charlotte R. Patterson, Kate J. Helmstedt, Michael Sumner, Jasmine R. Lee, Aleks Terauds, Ella Gilbert, Justine D. Shaw (2026). _Submitted_.

Cite this code as "Patterson, C. R. (2026). Code in support of “High-resolution data for projecting climate change impacts on Antarctic terrestrial environments and biodiversity” (Version 1.0.0). Zenodo. [https://doi.org/10.5281/zenodo.24840420]."

## Project overview

Climate impacts on the Antarctic environment are growing. Future climate projections are urgently required to safeguard Antarctica’s unique terrestrial ecosystems and to safely plan human activities, yet predictions must currently rely on global climate outputs not tailored to the unique Antarctic environment. A new dynamically downscaled climate dataset captures fine-scale Antarctic processes across plausible, yet contrasting, future climate storylines for the continent. This dataset is currently stored in hundreds of GB of daily files. Here, we operationalise the data - producing AntTerrClim, a harmonised 10 km resolution dataset of climatologies for terrestrial Antarctica. AntTerrClim data are historical (1995-2014), mid-century (2041-2060), and end-of-century (2081-2100) variables describing the temperature, water availability, exposure, nearby sea-ice coverage, and bioclimate of Antarctica over two spatial domains (continent-wide and masked to ice-free areas). Through a series of evaluations targeted at the ice-free areas, we show that AntTerrClim captures historical conditions in terrestrial Antarctica well, while offering new fine resolution detail of future climatic conditions. AntTerrClim will enable a new generation of biodiversity and human activity projections on the continent that are more grounded in current understanding of climatic processes, ensuring uncertainty is more effectively incorporated into Antarctic management and decision-making.

## Overview of how we created AntTerrClim

We created a dataset of historical and future climatologies for Antarctica’s terrestrial environment (Figure 1). Our input data are from the PolarRES initiative, which has downscaled global climate models from ~100 km to ~11 km using regional climate models tailored to the Antarctic (Gilbert et al., 2026; Mottram et al., In Review). To create our AntTerrClim dataset, we downloaded daily outputs from PolarRES and used these to generate monthly climatologies, as well as annual, and seasonal means for 39 variables over three time periods. We also derived additional variables such as the bioclimatic layers. Next, we harmonised all variables to a common grid and masked them to two spatial domains: the entire Antarctic continent and just the ice-free areas (Figure 1, Figure 2). Finally, we performed a series of evaluations and comparisons to examine the performance of the climate data across the ice-free areas. 

![Figure 1. A workflow figure.](https://github.com/patch105/AntTerrClim/blob/main/Figures/Workflow_figure.png)

![Figure 2. The two spatial domains of AntTerrClim: the Antarctic continent (using the coastline from Gerrish et al., 2026a) and the Antarctic ice-free areas (from Tóth and Terauds 2023). Insets show details of the ice-free area domain for two example regions, with the original ice-free area dataset from which the 10 km grid was created overlaid in brown.](https://github.com/patch105/AntTerrClim/blob/main/Figures/Figure_2_Spatial_Domains.jpeg)


## What's in this repository 

Here you'll find the source code we used to generate the AntTerrClim variables.The source of all datasets used in the analyses is cited in the R scripts, but also in the accompanying manuscript (see the 'Data availability' section). Where we can, we've tried to add the download script directly from the urls. 

We also provide some guidance and ideas for manipulating the AntTerrClim datasets to get you started.

## Folder setup

The expected project structure to re-run the analysis is (replace 'AntTerrClim' with your project folder : 
AntTerrClim/Data
AntTerrClim/Scripts
AntTerrClim/Plots

## Scripts to create the AntTerrClim variables

[0_Make_Domains.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/0_Make_Domains/0_Make_Domains.R) : Create the ice-free area and continent domains to harmonise the extent of AntTerrClim outputs.

[1a_Download_Climate_Vars](https://github.com/patch105/AntTerrClim/tree/main/Scripts/1a_Download_Climate_Vars) : Folder with separate scripts to download each set of raw climate variables from the PolarRES public repositories. * NOTE, some variables were not publicly available and were provided to the authors from the PolarRES modellers.

[1b_Summarise_Climate_Vars_Climatologies](https://github.com/patch105/AntTerrClim/tree/main/Scripts/1b_Summarise_Climate_Vars_Climatologies) : Folder with the main script to summarise the variables into monthly climatologies. There are three '_Additional.R' scripts that summarise a small subset of HCLIM variables that were downloaded from a different source and had a different data structure. 

[1c_Summarise_Climate_Vars_Bioclim](https://github.com/patch105/AntTerrClim/tree/main/Scripts/1c_Summarise_Climate_Vars_Bioclim) : Folder with the main script to summarise the variables into the derived bioclimatic variables. Takes the monthly climatology outputs from script 1b.

[1d_Grid_Adjust_Climate_Vars](https://github.com/patch105/AntTerrClim/tree/main/Scripts/1d_Grid_Adjust_Climate_Vars) : Folder with the main script to harmonise the grids of all the variables and mask them to the ice-free and continent domains. There are two scripts in this folder, one for the variables created with the scripts 1b above, one for the variables created with the script 1c above.

## Evaluation and comparison of AntTerrClim variables

[2a_Download_Climate_Vars_Evaluation/2a_CHELSA_Downloading.R](https://github.com/patch105/AntTerrClim/tree/main/Scripts/2a_Download_Climate_Vars_Evaluation/2a_CHELSA_Downloading.R) : The script to download the CHELSA monthly climatologies for comparison with AntTerrClim data.

We manually downloaded the AntAir ICE data for comparison from https://doi.org/10.1594/PANGAEA.954750 (Nielsen et al., 2023). These data are large (several hundred GBs).

[2b_Summarise_Climate_Vars_Evaluation/2b_AntAirICE_Summarising.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2b_Summarise_Climate_Vars_Evaluation/2b_AntAirICE_Summarising.R) : The script to summarise the daily Ant Air ICE temperature outputs into monthly climatologies for the evaluation of AntTerrClim.

[2b_Summarise_Climate_Vars_Evaluation/2b_CHELSA_Summarising.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2b_Summarise_Climate_Vars_Evaluation/2b_CHELSA_Summarising.R) : The script to summarise the monthly CHELSA temperature outputs (downloaded with script 2a) into mean annual and seasonal variables for comparison with AntTerrClim.

[2b_Summarise_Climate_Vars_Evaluation/2b_Summarising_Climate_Vars_AntAirICE_Comparison.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2b_Summarise_Climate_Vars_Evaluation/2b_Summarising_Climate_Vars_AntAirICE_Comparison.R) : The script to summarise the AntTerrClim temperature data into monthly climatologies. A re-run of script 1b to generate climatologies covering the time period of the Ant Air ICE data.

[2b_Summarise_Climate_Vars_Evaluation/2b_Summarising_Climate_Vars_CHELSA_Comparison.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2b_Summarise_Climate_Vars_Evaluation/2b_Summarising_Climate_Vars_CHELSA_Comparison.R) : The script to summarise the AntTerrClim temperature data into monthly climatologies. A re-run of script 1b to generate climatologies covering the time period of the CHELSA data.

[2c_Grid_Adjust_Climate_Vars_Evaluation/2c_AntAirICE_Grid_Adjust.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2c_Grid_Adjust_Climate_Vars_Evaluation/2c_AntAirICE_Grid_Adjust.R) : The script to standardise the Ant Air ICE climatologies to a common 1km grid with the AntTerrClim data.

[2c_Grid_Adjust_Climate_Vars_Evaluation/2c_CHELSA_Grid_Adjust.R](https://github.com/patch105/AntTerrClim/blob/main/Scripts/2c_Grid_Adjust_Climate_Vars_Evaluation/2c_CHELSA_Grid_Adjust.R) : The script to standardise the CHELSA climatologies to a common 1km grid with the AntTerrClim data.

[2d_Compare_Climate_Vars_Evaluation_Vars](https://github.com/patch105/AntTerrClim/tree/main/Scripts/2d_Compare_Climate_Vars_Evaluation_Vars) : Folder with scripts to make the figures comparing AntTerrClim variables with CHELSA and Ant Air ICE (Figures 5-11 in the main manuscript).


## Manipulating the AntTerrClim data
Below are a few simple lines of code you might use to work with the AntTerrClim dataset. 





## References

Gilbert, E., Torres-Alavez, J.A., Hofsteenge, M.G., van de Berg, W.J., Boberg, F., Christensen, O.B., van Dalum, C.T., Fettweis, X., Gumber, S., Hansen, N., Kittel, C., Lambin, C., Maure, D., Mottram, R., Olesen, M., Orr, A., Phillips, T., van Tiggelen, M., Verro, K., Mooney, P.A., 2026. The PolarRES dataset: a state-of-the-art regional climate model ensemble for understanding Antarctic climate. The Cryosphere 20, 2629–2658. https://doi.org/10.5194/tc-20-2629-2026

Mottram, R., Mooney, P. A., Äijälä, C., van de Berg, W. J., Bezhenar, R., Bhatt, B. C., Boberg, F., Cherblanc, C., Christensen, O. B., Chyhareva, A., van Dalum, C. T., De Falco, C., Fettweis, X., Gadde, S. N., Gilbert, E., Gumber, S., Haakenstad, H., Hansen, N., Johnston, N. M., Kittel, C., Krakovska, S., Lambin, C., Landwehrs, J., Landgren, O., Lee, H., Levine, X., Matthes, H., Maure, D., Naakka, T., Negrel, J., Nieradzik, L. P., Olesen, M., Orr, A., Phillips, T., Pishniak, D., Rinke, A., Torres Alavez, J. A., Uotila, P., Verro, K., Vihma, T., and Williams, R. S.: Experimental Protocol (v1) for High Resolution Regional Climate Model Simulations in the Arctic and Antarctica (Polar CORDEX-CMIP6), Geosci. Model Dev., submitted, 2026.

Nielsen, E. S. B., Katurji, M., Zawar-Reza, P. & Meyer, H. (2023). Antarctic daily mesoscale air temperature dataset derived from remotely sensed land and ice surface temperature – AntAir ICE. PANGAEA, https://doi.org/10.1594/PANGAEA.954750

## Funding acknowledgement

This work was funded by the Australian Research Council (ARC) SRIEAS Grant SR200100005 Securing Antarctica's Environmental Future, an Australian Research Council Research Training Stipend, the Queensland University of Technology Centre for Data Science, the Trans-Antarctic Association, and an Australian Research Council Discovery Early Career Researcher Award (DE250101182) funded by the Australian Government.


## Session details
AntTerrClim was processed on the Queensland University of Technology High Performance Computing infrastructure. 

The main R packages used were :

‘terra’ (v. 1.9-34)

‘here’ (v. 1.0.2) 

‘arrow’ (v. 25.0.0) 

‘dplyr’ (v. 1.2.1) 

‘glue’ (v. 1.8.1) 

‘gdalraster’ (v. 2.6.1)

‘vapour’ (v. 0.16.0)

‘lubridate’ (v. 1.9.5)

‘purrr’ (v. 1.2.2)

‘ncdf4’ (v. 1.24)

‘predicts’ (v. 0.2-2)

‘ggplot2’ (v. 4.0.3)

‘patchwork’ (v. 1.3.2)

‘bowerbird’ (v. 0.19.3) 

‘Metrics’ (v. 0.1.4) 




