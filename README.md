
# Spectral Variation Hypothesis and bird beta diversity in Czechia

This repository contains the R and Google Earth Engine scripts used to investigate the relationship between remotely sensed multispectral composition and bird beta diversity across space and time in Czechia.

Our study examines whether Landsat-derived multispectral dissimilarity can help explain differences in bird community composition, and how it compares with CORINE land-cover dissimilarity. In doing so, we test the Spectral Variation Hypothesis (SVH) in the context of bird beta diversity.

The repository includes the code used to prepare the data, run the statistical analyses, and create the figures. We also provide the final Landsat-derived multispectral composition dataset, so users can reproduce the statistical analyses without having to process the satellite imagery again.

## Author

**Elisa Padulosi**

Faculty of Environmental Sciences  
Czech University of Life Sciences Prague, Czech Republic

Email: padulosi@fzp.czu.cz

Data processing, statistical analyses, and figure preparation were carried out by Elisa Padulosi.

If you use or adapt the code, please cite the associated manuscript (once available), this repository, and the original data sources listed below.

## Study overview

We examined three aspects of bird beta diversity using 10 × 10 km atlas grid cells:

1. **Neighbour-cell spatial turnover:** differences in bird community composition between neighbouring grid cells.
2. **Pairwise spatial turnover:** differences in bird community composition among all unique pairs of grid cells, including geographically distant cells.
3. **Temporal turnover:** changes in bird community composition within the same grid cells between the 1985–1989 and 2014–2017 atlas periods.

We measured bird community dissimilarity using Jaccard dissimilarity, based on species presence–absence data.

For CORINE land cover and Landsat multispectral data, we first calculated the proportion of each class within every grid cell. We then used Bray–Curtis dissimilarity to compare class composition between cells or between periods.

We examined the relationships between bird and environmental dissimilarity using linear models, variance partitioning, and generalised dissimilarity modelling (GDM).

The main analyses included 557 atlas grid cells:

- The neighbour-cell analysis compared each cell with its available neighbouring cells.
- The pairwise spatial analysis included all 154,846 unique pairs of cells.
- The temporal analysis compared bird community composition within the same 557 cells between P1 and P2.

## Data sources

The study combines breeding bird atlas data, CORINE Land Cover, and Landsat satellite imagery.

The original bird atlas, CORINE, and atlas grid datasets are not included in this repository. Users must obtain them from their original providers.

However, **the final Landsat-derived multispectral composition dataset is included**, allowing users to reproduce the statistical analyses without rerunning Google Earth Engine.

### 1. Czech breeding bird atlas

We used breeding bird atlas data from Czechia for two periods:

- **P1:** 1985–1989
- **P2:** 2014–2017

Bird community composition was represented using species presence–absence data for 10 × 10 km atlas grid cells.

Data source:

https://doi.org/10.5281/zenodo.18503904

Download the dataset and place it in:

`raw_data/bird_atlas/`

The expected file name is:

`Czech_bird_atlas_data.csv`

### 2. CORINE Land Cover

We used two CORINE Land Cover products:

- **CLC1990** to represent land-cover composition in the earlier period (P1).
- **CLC2018** to represent land-cover composition in the later period (P2).

Both products have a spatial resolution of 100 m.

The datasets are provided by the Copernicus Land Monitoring Service / European Environment Agency.

Download the raster products and place them in:

`raw_data/CORINE/`

The expected files are:

- `raw_data/CORINE/CLC1990/U2000_CLC1990_V2020_20u1.tif`
- `raw_data/CORINE/CLC2018/U2018_CLC2018_V2020_20u1.tif`

### 3. Landsat surface reflectance

We used Landsat Collection 2 Level-2 surface reflectance imagery for the same periods as the bird atlas:

- **P1 (1985–1989):** Landsat 5 TM.
- **P2 (2014–2017):** Landsat 8 OLI.

We processed the images in Google Earth Engine.

The processing included masking low-quality observations, preparing summer composites, calculating spectral indices, and classifying the images into 30 multispectral classes using a common k-means classifier.

For each atlas grid cell, we calculated the proportion of valid classified pixels belonging to each spectral class.

Detailed information about the satellite processing is available in the [Google Earth Engine README](gee/README.md).

#### Preprocessed Landsat data

To make the analyses easier to reproduce, we provide the final multispectral composition table used in the study:

`data/gee_exports/RS04C_multispectral_composition_grid.csv`

This file contains:

- Atlas grid-cell identifiers.
- The two study periods (P1 and P2).
- The proportions of the 30 multispectral classes.
- The number of valid classified pixels.
- Information on valid pixel coverage.

Users who only want to reproduce the statistical analyses and figures **do not need to run the Google Earth Engine scripts**.

Instead, copy the provided CSV to:

`raw_data/LANDSAT/RS04C_multispectral_composition_grid.csv`

The normalization parameters used to standardize the nine spectral variables before clustering are also provided in:

`data/gee_exports/RS04B_normalization_parameters.csv`

The Google Earth Engine scripts remain available in the `gee/` folder for users who want to reproduce the full satellite-processing workflow.

### 4. Atlas grid

We used the Czech breeding bird atlas grid at a spatial grain of 10 × 10 km.

The original dataset contains 671 cells at the selected atlas scale (`scalingID == 1`).

To make the spatial units more comparable, we retained only cells with at least 80% of their area within Czechia. This left 557 grid cells for the main analyses.

The original 671-cell grid was used in Google Earth Engine to extract multispectral composition. The 80% geographic-area filter was then applied during data preparation in R.

Data source:

https://doi.org/10.5281/zenodo.18503904

Download the grid dataset and place it in:

`raw_data/grid/`

The expected file name is:

`all_scales_atlas.gpkg`

## Repository structure

The repository is organized as follows:

- `scripts/` — R scripts for preparing the data, running the statistical analyses, carrying out sensitivity analyses, and producing the figures.
- `gee/` — Google Earth Engine scripts and instructions for processing the Landsat imagery.
- `data/gee_exports/` — Final multispectral composition data and associated processing parameters provided for reproducibility.
- `raw_data/` — Original input datasets downloaded separately by the user. These files are not included in the repository.
- `processed_data/` — Intermediate datasets generated by the R workflow. These files are not included in the repository.
- `tables/` — Statistical summaries and analysis results.
- `figures/` — Figures generated by the analysis scripts.
- `output/` — Additional analysis outputs, including saved model objects.

The original input data and intermediate files can be recreated or obtained by following the instructions below.

## Requirements

The statistical analyses were developed in R.

The main R packages include:

- dplyr
- tidyr
- readr
- sf
- terra
- exactextractr
- vegan
- gdm
- ggplot2
- patchwork

Additional dependencies are listed in the individual scripts and checked during project setup.

Access to Google Earth Engine is only needed to reproduce the Landsat processing workflow. It is not required to run the statistical analyses using the preprocessed multispectral composition CSV provided in this repository.

## Running the analyses

There are two ways to reproduce the study:

1. Use the preprocessed Landsat data provided in the repository and run the analyses in R.
2. Reproduce the complete Landsat processing workflow in Google Earth Engine before running the R analyses.

### Option 1. Reproduce the statistical analyses using the provided Landsat data

This is the simplest way to reproduce the results and figures.

First, download or clone the repository.

Next, download the original Czech bird atlas, atlas grid, and CORINE datasets from their providers and place them in the required folders.

Then, copy the provided Landsat composition CSV:

`data/gee_exports/RS04C_multispectral_composition_grid.csv`

to:

`raw_data/LANDSAT/RS04C_multispectral_composition_grid.csv`

The complete list of required input files is shown below.

| Dataset | Required file path |
|---|---|
| Czech breeding bird atlas | `raw_data/bird_atlas/Czech_bird_atlas_data.csv` |
| Atlas grid | `raw_data/grid/all_scales_atlas.gpkg` |
| CORINE 1990 | `raw_data/CORINE/CLC1990/U2000_CLC1990_V2020_20u1.tif` |
| CORINE 2018 | `raw_data/CORINE/CLC2018/U2018_CLC2018_V2020_20u1.tif` |
| Landsat multispectral composition | `raw_data/LANDSAT/RS04C_multispectral_composition_grid.csv` |

The file names and folder structure should match those defined in `scripts/00_setup.R`.

Once the input files are in place:

1. Open `SVH_beta_diversity.Rproj` in RStudio.
2. Install the required R packages.
3. Run the complete workflow from the project root:

```r
source("scripts/run_all.R")
```

This runs the data preparation, spatial and temporal analyses, sensitivity analyses, and figure-generation scripts.

Individual scripts can also be run separately in their intended order.

### Option 2. Reproduce the full Landsat processing workflow

Users who want to reproduce the satellite image processing can run the Google Earth Engine scripts included in the `gee/` folder.

The workflow consists of four main steps:

1. Prepare the original atlas grid for upload to Google Earth Engine.
2. Generate Landsat summer composites for P1 and P2.
3. Train and apply a common 30-class multispectral classification.
4. Calculate the proportions of the spectral classes within each atlas grid cell.

The resulting CSV can then be used as input for the R analyses.

The complete instructions are provided in:

[Google Earth Engine workflow](gee/README.md)

## Sensitivity analyses

We carried out sensitivity analyses to check whether incomplete Landsat coverage or differences in the number of neighbouring cells influenced the results.

First, we repeated the analyses after excluding eight grid cells with less than 80% valid multispectral pixel coverage in P2. All cells exceeded this threshold in P1.

This reduced the dataset from 557 to 549 grid cells, leaving 150,426 unique pairs for the pairwise analysis.

Second, we repeated the neighbour-cell analysis using only the 423 focal cells with all eight neighbouring cells available.

These analyses allowed us to check whether the main findings were sensitive to incomplete spectral coverage or neighbourhood completeness.

The sensitivity analyses are implemented in:

`scripts/08_sensitivity_analyses.R`

## Reproducibility

The code is provided to document the full analytical workflow and allow other researchers to reproduce the results.

The final Landsat-derived multispectral composition dataset is included to make reproduction of the statistical analyses easier and to avoid the need for computationally intensive satellite processing.

The original bird atlas, CORINE, and atlas grid datasets must still be obtained separately from their providers.

Users interested in the complete satellite-processing workflow can reproduce the Landsat composites, classification, and grid-cell composition using the Google Earth Engine scripts.

The original datasets remain subject to the licences and conditions of their respective providers.

## Data sources and citation

### Czech breeding-bird atlas data

Bird-community composition was represented using breeding-bird atlas presence–absence data for:

- **P1:** 1985–1989
- **P2:** 2014–2017

The Czech bird-atlas data are provided under the **Creative Commons Attribution 4.0 International licence (CC BY 4.0)**.

Users are encouraged to include the following acknowledgement, or a similar statement:

> We acknowledge the thousands of volunteers without which the atlas(es) could not have happened.

Users should cite the relevant Czech breeding-bird atlas editions:

- Šťastný, K., Bejček, V. & Hudec, K. (1997). *Atlas hnízdního rozšíření ptáků v České republice 1985–1989*. H & H, Jinočany.

- Šťastný, K., Bejček, V., Mikuláš, I. & Telenský, T. (2021). *Atlas hnízdního rozšíření ptáků v České republice 2014–2017*. Aventinum, Praha.

The bird-atlas data and associated workflow should also be cited as:

Gabriel R. Ortega-Solís, Karel Šťastný, Vladimír Bejček, Tomáš Telenský, Daniela Mellado-Mansilla, Jan Zárybnicky, Florencia Grattarola, Markéta Zárybnická, Zdeněk Vermouzek, Petr Voříšek, François Leroy, Melanie Tietje, Carmen Diana Soria, Elisa Padulosi, Eva Trávníčková, Friederike Johanna Rosa Wölke, Petr Keil.

bioRxiv 2026.05.29.728651.

https://doi.org/10.64898/2026.05.29.728651

### CORINE Land Cover

We used:

- **CLC1990** as the closest available land-cover representation of the earlier period.
- **CLC2018** as the land-cover representation of the later period.

The original CORINE products were obtained from the Copernicus Land Monitoring Service / European Environment Agency.

The datasets should be cited as:

- European Environment Agency. (2019). *CORINE Land Cover 1990 (raster 100 m), Europe, 6-yearly—Version 2020_20u1, May 2020 (Version 20.01)* [GeoTIFF]. European Environment Agency.  
  https://doi.org/10.2909/C89324EF-7729-4477-9F1B-623F5F88EAA1

- European Environment Agency. (2019). *CORINE Land Cover 2018 (raster 100 m), Europe, 6-yearly—Version 2020_20u1, May 2020 (Version 20.01)* [GeoTIFF]. European Environment Agency.  
  https://doi.org/10.2909/960998C1-1870-4E82-8051-6485205EBBAC

Users should cite the original CORINE products when reusing these data or products derived from them.

### Landsat surface-reflectance data and multispectral classes

We derived multispectral composition from **Landsat Collection 2 Level-2 surface-reflectance imagery** provided by the U.S. Geological Survey.

The Landsat source datasets should be cited as:

- Earth Resources Observation and Science (EROS) Center. (2020a). *Landsat 4–5 Thematic Mapper Level-2, Collection 2* [dataset]. U.S. Geological Survey.  
  https://doi.org/10.5066/P9IAXOVV

- Earth Resources Observation and Science (EROS) Center. (2020b). *Landsat 8–9 Operational Land Imager / Thermal Infrared Sensor Level-2, Collection 2* [dataset]. U.S. Geological Survey.  
  https://doi.org/10.5066/P9OGBGM6

## Licence

Original materials created specifically for this repository by Elisa Padulosi are licensed under the **Creative Commons Attribution 4.0 International licence (CC BY 4.0)**, unless otherwise stated.

This licence applies to the original materials provided in the repository. It does not replace the licences or terms of use of the source datasets.

The original data remain subject to their respective conditions:

- **Czech bird-atlas data:** CC BY 4.0, including the attribution and citation recommendations described above.
- **CORINE Land Cover:** applicable Copernicus / European Environment Agency reuse conditions.
- **Landsat:** applicable U.S. Geological Survey data-use conditions.

Users are responsible for following the terms associated with each original data source.
