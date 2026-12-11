
# Spectral Variation Hypothesis and bird beta diversity in Czechia

This repository contains the R and Google Earth Engine code used to study the relationship between Landsat-derived multispectral composition, land-cover composition, and bird beta diversity across space and time in Czechia.

The analyses use the Czech breeding bird atlas data available from [Zenodo](https://zenodo.org/records/22958308).

The repository includes:

- R scripts for data preparation, statistical analyses, spatial diagnostics, model validation.
- Google Earth Engine scripts for Landsat image processing, multispectral classification, and extraction of grid-cell composition.
- Tables and figures produced by the analyses.
- Instructions for reproducing the workflow.

**Original bird atlas data, CORINE rasters, and Landsat imagery are not included in the repository.**

## Author

**Elisa Padulosi**

Faculty of Environmental Sciences  
Czech University of Life Sciences Prague, Czech Republic

Email: padulosi@fzp.czu.cz

Data processing, statistical analyses, and figure preparation were carried out by Elisa Padulosi.

If you use or adapt the code, please cite the associated manuscript (once available), this repository, and the original data sources listed below.

## Study overview

The study examines whether Landsat-derived multispectral composition helps explain bird beta diversity beyond conventional land-cover information.

We analysed three aspects of bird community turnover:

1. **Neighbour-cell spatial turnover:** differences in bird community composition between neighbouring atlas grid cells.
2. **Pairwise spatial turnover:** differences in bird community composition among all unique pairs of grid cells.
3. **Temporal turnover:** changes in bird community composition within the same grid cells between two atlas periods.

The study uses two breeding bird atlas periods:

- **P1:** 1985–1989
- **P2:** 2014–2017

Bird community dissimilarity was calculated using Jaccard dissimilarity based on species presence–absence data.

Environmental composition was represented by:

- CORINE land-cover class proportions.
- Landsat-derived multispectral class proportions.

Bray–Curtis dissimilarity was used to compare environmental class composition between grid cells or between periods.

The analyses combined linear models, variance partitioning, generalised dissimilarity modelling (GDM), spatially blocked validation, and spatial error models (SEMs).

### Analytical grid

The Zenodo atlas provides 678 grid cells in the `grid2` layer of `grids.gpkg`.

We retained cells with at least 80% of their area within Czechia, resulting in **557 grid cells** used in the main analyses.

The grid has a nominal spatial grain of approximately 10 km. The actual geographic dimensions of the atlas cells are determined by the original atlas grid.

The spatial pairwise analysis includes all **154,846 unique pairs** of the 557 cells.

The temporal analysis compares the same 557 grid cells between P1 and P2.

## Data sources

### 1. Czech breeding bird atlas

We used the Czech breeding bird atlas dataset available at:

https://zenodo.org/records/22958308

You will need these files:

- `records_1985_1989.csv`
- `records_2014_2017.csv`
- `events_1985_1989.csv`
- `events_2014_2017.csv`

Place these files in:

```text
raw_data/bird_atlas/
```

The bird records are filtered using:

- Atlas grid identifier `gridID == 2`.
- Species-level taxonomic records.
- Records with `recordFilter == 1`.
- Breeding categories A, B, and C.
- Grid cells retained after applying the geographic coverage filter.

Species records are converted into presence–absence matrices using a common species list for both atlas periods.

The processed matrices contain 557 grid cells and 228 species columns.

### 2. Atlas grid

The atlas grid is provided with the Zenodo dataset:

https://zenodo.org/records/22958308

Download:

- `grids.gpkg`

Place it in:

```text
raw_data/grid/grids.gpkg
```

The analyses use the GeoPackage layer:

```text
grid2
```

The original grid contains 678 cells. The analytical grid contains 557 cells after keeping  those with `croppedAreaProportion >= 0.80`.

Grid-cell identifiers are derived from `verbatimSiteID`.

The processed grid is transformed to EPSG:3035 for spatial analyses.

### 3. CORINE Land Cover

We used two CORINE Land Cover datasets:

- **CLC1990**, representing land-cover composition for P1.
- **CLC2018**, representing land-cover composition for P2.

The CORINE raster products have a spatial resolution of 100 m and are provided by the Copernicus Land Monitoring Service / European Environment Agency.

The expected file paths are:

```text
raw_data/CORINE/CLC1990/U2000_CLC1990_V2020_20u1.tif

raw_data/CORINE/CLC2018/U2018_CLC2018_V2020_20u1.tif
```

For each atlas grid cell, CORINE class proportions were calculated using fractional raster-cell coverage.

The class proportions were aligned between periods before calculating dissimilarity.

### 4. Landsat surface reflectance

Multispectral composition was derived from Landsat Collection 2 Level-2 surface-reflectance imagery:

- **P1 (1985–1989):** Landsat 5 TM.
- **P2 (2014–2017):** Landsat 8 OLI.

Satellite processing was carried out in Google Earth Engine.

The workflow included:

1. Selecting Landsat surface-reflectance scenes for each period.
2. Masking clouds, cloud shadows, snow, and other low-quality observations.
3. Preparing summer composites (June–August).
4. Calculating spectral indices.
5. Training a shared unsupervised K-means classification.
6. Assigning valid pixels to 30 multispectral classes.
7. Calculating multispectral class proportions for each atlas grid cell.

The classification used six comparable reflectance bands and three spectral indices: NDVI, NDMI, and NBR.

Training samples from both periods were combined to define the same 30 spectral classes in P1 and P2.

The two periods use different Landsat sensors. No explicit cross-sensor harmonisation was applied.

### 5. Landsat multispectral composition CSV

The R analyses use the grid-cell composition CSV generated by the Google Earth Engine workflow.

The expected file name is:

```text
RS04C_multispectral_composition_grid_zenodo.csv
```

Place this file in:

```text
raw_data/LANDSAT/RS04C_multispectral_composition_grid_zenodo.csv
```

The CSV contains:

- `siteID`
- `period`
- `spec_class_01` to `spec_class_30`
- `valid_pixels`
- `potential_pixels`
- `valid_fraction`
- `class_sum`

The 30 spectral class proportions represent the relative composition among valid classified pixels within each grid cell.

The `valid_fraction` variable measures valid Landsat pixel coverage and is used in the coverage sensitivity analysis.

The main analyses retain all 557 grid cells with valid multispectral composition.

The temporal coverage sensitivity analysis retains **549 grid cells** with at least 80% valid Landsat coverage in both periods.


## Repository structure


```text
SVH_beta_diversity/
|
|-- scripts/
|   |-- 00_setup.R
|   |-- 01_check_inputs.R
|   |-- 02_prepare_processed_data.R
|   |-- 02_prepare_spectral_data.R
|   |-- 03_spatial_neighbour_analysis.R
|   |-- 04_spatial_pairwise_analysis.R
|   |-- 04B_gdm_robustness.R
|   |-- 04C_gdm_spatial_validation.R
|   |-- 04D_gdm_final_robustness.R
|   |-- 04E_gdm_final_model.R
|   |-- 05_temporal_turnover_analysis.R
|   |-- 06_temporal_spatial_residual_diagnostics.R
|   |-- 06B_temporal_spatial_filtering.R
|   |-- 06C_temporal_spatial_error_model.R
|   |-- 07A_make_analysis_figures_zenodo.R
|   |-- 07B_make_analysis_maps_zenodo.R
|   |-- 07C_make_final_multipanel_zenodo.R
|   |-- 07D_make_gdm_sem_figures_zenodo.R
|   |-- 07E_make_supplementary_figures_zenodo.R
|   `-- run_all_zenodo.R
|
|-- gee/
|   |-- 00_prepare_grid_for_GEE.R
|   |-- 04A_Landsat_composites.js
|   |-- 04B_Spectral_clustering.js
|   `-- 04C_Grid_spectral_composition.js
|
|-- raw_data/                  # Downloaded inputs; not tracked
|-- processed_data_zenodo/    # Generated processed datasets
|-- output_zenodo/            # Generated model objects
|-- tables_zenodo/            # Analysis tables
|-- figures_zenodo/           # Analysis and publication figures
|
|-- SVH_beta_diversity.Rproj
|-- .gitignore
`-- README.md
```

## Requirements

The analyses were developed in R and RStudio.

The main R packages include:

- `sf`
- `terra`
- `exactextractr`
- `dplyr`
- `tidyr`
- `readr`
- `tibble`
- `ggplot2`
- `patchwork`
- `vegan`
- `gdm`
- `purrr`
- `units`
- `spdep`

Additional packages may be required.

The project setup checks the packages declared in `scripts/00_setup.R`.

Google Earth Engine access is required only to recreate the Landsat composites, classification, and multispectral composition CSV.


## Running the analyses

Open the RStudio project `SVH_beta_diversity.Rproj`.

To reproduce the analyses:

1. Download the required bird atlas and CORINE datasets (see **Input data** above).
2. Place the input files in the directories specified in `scripts/00_setup.R`.
3. Copy `data/gee_exports/RS04C_multispectral_composition_grid_zenodo.csv` to `raw_data/LANDSAT/`.
4. Install the required R packages.
5. In `scripts/run_all_zenodo.R`, set:

   ```r
   RUN_MODE <- "full"
   ```

6. Run from the project root:

   ```r
   source("scripts/run_all_zenodo.R")
   ```

This workflow prepares the data, runs the statistical analyses, and generates the results and figures.

The multispectral composition CSV is provided in the repository, so running Google Earth Engine is not required to reproduce the R analyses. The scripts in `gee/` document the original Landsat processing workflow.

## Reproducibility and limitations

The repository documents the analytical workflow from raw bird atlas data and environmental composition to statistical models and figures.

The original bird atlas and CORINE datasets must be obtained from their providers.

The Landsat composition CSV can be recreated using the Google Earth Engine workflow. If an exact copy of the CSV is distributed separately, it can be used to reproduce the R analyses without reprocessing satellite imagery.

Reproduction of the satellite workflow may require updating Earth Engine asset identifiers and export settings.

The temporal comparison uses different Landsat sensors (TM and OLI). Although the same spectral class definitions were applied to both periods, differences in sensor response may contribute to measured spectral change.

The statistical models also differ across the three analytical designs. Adjusted R² from linear models and deviance explained by GDM should not be interpreted as directly equivalent measures of predictive performance.

## Data sources and citation

### Czech breeding bird atlas

Updated dataset:

https://zenodo.org/records/22958308

Users should acknowledge the contribution of the many volunteers involved in the Czech breeding bird atlases.

Suggested acknowledgement:

> We acknowledge the thousands of volunteers without which the atlas(es) could not have happened.

Relevant atlas editions:

- Šťastný, K., Bejček, V. & Hudec, K. (1997). *Atlas hnízdního rozšíření ptáků v České republice 1985–1989*. H & H, Jinočany.

- Šťastný, K., Bejček, V., Mikuláš, I. & Telenský, T. (2021). *Atlas hnízdního rozšíření ptáků v České republice 2014–2017*. Aventinum, Praha.

The associated bird-atlas data publication should also be cited where appropriate:

Ortega-Solís, G. R., Šťastný, K., Bejček, V., Telenský, T., Mellado-Mansilla, D., Zárybnicky, J., Grattarola, F., Zárybnická, M., Vermouzek, Z., Voříšek, P., Leroy, F., Tietje, M., Soria, C. D., Padulosi, E., Trávníčková, E., Wölke, F. J. R., Keil, P., and collaborators.

bioRxiv 2026.05.29.728651.

https://doi.org/10.64898/2026.05.29.728651

Consult the original data record for the complete and current recommended citation and licence conditions.

### CORINE Land Cover

The CORINE products were obtained from the Copernicus Land Monitoring Service / European Environment Agency.

- European Environment Agency. (2019). *CORINE Land Cover 1990 (raster 100 m), Europe, Version 2020_20u1*.  
  https://doi.org/10.2909/C89324EF-7729-4477-9F1B-623F5F88EAA1

- European Environment Agency. (2019). *CORINE Land Cover 2018 (raster 100 m), Europe, Version 2020_20u1*.  
  https://doi.org/10.2909/960998C1-1870-4E82-8051-6485205EBBAC

### Landsat

Landsat Collection 2 Level-2 surface-reflectance imagery was provided by the U.S. Geological Survey.

- Earth Resources Observation and Science (EROS) Center. (2020a). *Landsat 4–5 Thematic Mapper Level-2, Collection 2*. U.S. Geological Survey.  
  https://doi.org/10.5066/P9IAXOVV

- Earth Resources Observation and Science (EROS) Center. (2020b). *Landsat 8–9 Operational Land Imager / Thermal Infrared Sensor Level-2, Collection 2*. U.S. Geological Survey.  
  https://doi.org/10.5066/P9OGBGM6

## Licence

Original materials created specifically for this repository by Elisa Padulosi are intended to be shared under the **Creative Commons Attribution 4.0 International licence (CC BY 4.0)**, unless otherwise stated.

The repository licence does not replace the licences or reuse conditions of the original data providers.

Users must follow the applicable conditions for the Czech bird atlas, CORINE Land Cover, and Landsat data.

Before public release, the repository licence should be confirmed and documented in a `LICENSE` file.
