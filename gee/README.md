

## Overview

This directory contains the Google Earth Engine scripts used to generate the Landsat multispectral composition data for the study.

The final multispectral composition CSV is already available in the repository:

[RS04C_multispectral_composition_grid_zenodo.csv](../data/gee_exports/RS04C_multispectral_composition_grid_zenodo.csv)

**If you want to reproduce the statistical analyses, you do not need to rerun Google Earth Engine.** 

The instructions for running the R analyses and obtaining the other input datasets are in the [main README](../README.md).

The scripts below document the full satellite processing workflow, from Landsat imagery to grid-level spectral class proportions.

The two study periods were processed using Landsat 5 TM and Landsat 8 OLI, respectively. A common 30-class spectral classification was applied to both periods, but no explicit cross-sensor harmonisation was done. 

## 1. Required input data

### Czech breeding bird atlas grid

Download the updated atlas grid from:

https://zenodo.org/records/22958308

The required file is:

`grids.gpkg`

Place it in:

`raw_data/grid/grids.gpkg`

The analysis uses the **`grid2` layer**, which contains **678 original atlas cells**.

Of these, **557 cells** are retained for the statistical analyses after applying the geographic coverage filter:

`croppedAreaProportion >= 0.80`

The full 678-cell grid is used for the Earth Engine extraction, while the 557-cell selection is applied during R data preparation.

## 2. Prepare the atlas grid for Earth Engine

From the root of the RStudio project, run:

```r
source("gee/00_prepare_grid_for_GEE.R")
```

This script prepares the grid for upload to Earth Engine.

The output is a shapefile in:

`gee/grid_upload/`

The shapefile and associated files are generated locally and are not included in the repository.

### Upload the grid to Google Earth Engine

1. Open the [Google Earth Engine Code Editor](https://code.earthengine.google.com/).
2. Open the **Assets** tab.
3. Select **NEW → Table Upload → Shape files**.
4. Upload the generated shapefile with its associated files.
5. Set the asset name expected by the JavaScript scripts, for example `grid_clean`.
6. Confirm that the uploaded grid contains **678 cells**.

The Earth Engine asset ID must match the path configured in the JavaScript scripts.

## 3. Create Landsat summer composites (04A)

Run:

`04A_Landsat_composites.js`

This script:

- Loads Landsat 5 TM imagery for P1 and Landsat 8 OLI imagery for P2.
- Selects acquisitions from **June to August**.
- Uses Landsat Collection 2 Level-2 surface reflectance.
- Applies the surface-reflectance scaling factor of `0.0000275` and offset of `-0.2`.
- Masks clouds, cloud shadows, snow, and other low-quality observations using the Landsat quality bands.
- Excludes saturated observations.
- Uses six corresponding reflectance bands: blue, green, red, NIR, SWIR1 and SWIR2.
- Calculates a median summer composite for each year.
- Calculates a second median across the annual composites within each atlas period.
- Retains pixels with valid observations in at least **three years** within the corresponding period.

The scene counts checked for the updated workflow were:

| Period | Landsat sensor | Years | Scenes |
|---|---|---|---:|
| P1 | Landsat 5 TM | 1985–1989 | 253 |
| P2 | Landsat 8 OLI | 2014–2017 | 304 |

The composites are exported to Earth Engine assets corresponding to:

- `RS04A_composite_P1`
- `RS04A_composite_P2`

The exported composites use EPSG:3035.

Both composite exports must be completed before proceeding to spectral classification.

## 4. Classify multispectral composition (04B)

Run:

`04B_Spectral_clustering.js`

This script loads the two Landsat composites and calculates three spectral indices:

- **NDVI:** Normalized Difference Vegetation Index.
- **NDMI:** Normalized Difference Moisture Index.
- **NBR:** Normalized Burn Ratio.

Together with the six reflectance bands, these form **nine spectral variables**.

### Training and classification

The script:

1. Samples up to 20,000 valid pixels from each period using fixed random seeds.
2. Combines the samples from P1 and P2.
3. Calculates shared means and standard deviations for the nine spectral variables.
4. Standardizes the variables using these shared parameters.
5. Trains **one K-means classifier with 30 classes**.
6. Applies the same classifier to both periods.

The classification outputs correspond to:

- `RS04B_classes_P1`
- `RS04B_classes_P2`

The workflow also exports the standardization parameters.

**Using a shared classifier means that the same class definitions are applied in both periods.** However, it does not eliminate differences between the spectral responses of Landsat 5 TM and Landsat 8 OLI.

Wait until the classified images have been exported before proceeding.

## 5. Calculate grid-cell spectral composition (04C)

Run:

`04C_Grid_spectral_composition.js`

This script uses the classified images from 04B and the uploaded Zenodo atlas grid.

For each grid cell and period, it:

- Counts pixels assigned to the 30 spectral classes.
- Calculates the proportion of valid classified pixels in each class.
- Records the number of valid classified pixels.
- Records the number of potential pixels and the valid pixel fraction.
- Produces a composition table for the two atlas periods.

The class proportions describe **composition among valid classified pixels**. They are distinct from `valid_fraction`, which measures how much of a grid cell has valid Landsat data.

The required output for the updated R workflow is:

`RS04C_multispectral_composition_grid_zenodo.csv`

Download the CSV from the configured Earth Engine export destination and place it in:

```text
raw_data/LANDSAT/RS04C_multispectral_composition_grid_zenodo.csv
```

The R script `scripts/02_prepare_spectral_data.R` expects the following columns:

- `siteID`
- `period`
- `valid_pixels`
- `potential_pixels`
- `valid_fraction`
- `class_sum`
- `spec_class_01` to `spec_class_30`

The CSV must contain matching atlas grid identifiers for both periods.

### Coverage sensitivity analysis

The main statistical analyses use the **557 retained study cells**, including cells with less than 80% Landsat coverage, provided they have valid spectral composition.

As a sensitivity analysis, we also retained only cells with at least **80% valid Landsat coverage in both periods**.

This produced a subset of **549 grid cells**.

The coverage threshold is applied in the R.

## 6. Google Earth Engine project configuration

Before running the JavaScript scripts, check all Earth Engine asset identifiers and export destinations.

For example, an asset root may be configured as:

```javascript
var geeProject = 'YOUR_GEE_PROJECT_ID';
var assetRoot = 'projects/' + geeProject + '/assets/';
```

Users reproducing the workflow in another Earth Engine account must ensure that:

- The uploaded Zenodo atlas grid is accessible.
- The P1 and P2 composite assets are saved to the expected locations.
- The classified images are saved to the locations used by 04C.
- The composition CSV is exported successfully.

Generated Earth Engine assets are not included in the GitHub repository.


