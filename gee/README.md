
# Google Earth Engine workflow

This folder contains the Google Earth Engine (GEE) scripts used to prepare Landsat-derived multispectral composition data for the study of bird beta diversity in Czechia.

The workflow generates multispectral compositions for two periods:

- **P1:** 1985–1989 (Landsat 5 TM)
- **P2:** 2014–2017 (Landsat 8 OLI)

The scripts use Landsat Collection 2 Level-2 surface reflectance data and produce a common classification of 30 multispectral classes for both periods.

## 1. Prepare the atlas grid

Before running the Google Earth Engine scripts, prepare the Czech breeding bird atlas grid in R.

From the project root, run:

```r
source("gee/00_prepare_grid_for_GEE.R")
```

This script:

- Loads the atlas grid from `raw_data/grid/all_scales_atlas.gpkg`.
- Selects the 10 × 10 km atlas grid (`scalingID == 1`).
- Retains the original 671 grid cells.
- Converts the grid to EPSG:4326.
- Exports a shapefile to `gee/grid_upload/`.

The generated shapefile is not included in the GitHub repository because it can be recreated from the original atlas grid.

### Upload the grid to Google Earth Engine

1. Open the Google Earth Engine Code Editor.
2. Go to **Assets**.
3. Select **NEW → Table Upload → Shape files**.
4. Upload the generated shapefile and its associated files.
5. Name the uploaded asset `grid_clean`.

The uploaded grid should contain 671 atlas cells.

The subsequent R analyses retain only the 557 cells with at least 80% of their area within Czechia.

## 2. Create Landsat composites (04A)

Run:

`04A_Landsat_composites.js`

This script:

- Loads Landsat 5 TM imagery for P1 and Landsat 8 OLI imagery for P2.
- Selects June–August acquisitions.
- Masks clouds, cloud shadows, snow, and saturated pixels.
- Converts Landsat Collection 2 Level-2 measurements to surface reflectance.
- Uses six corresponding spectral bands: blue, green, red, NIR, SWIR1, and SWIR2.
- Calculates a median summer composite for each year.
- Calculates a second median across the annual composites within each period.
- Requires at least three years with valid observations per pixel.

The two resulting composites are exported as Earth Engine assets:

- `RS04A_composite_P1`
- `RS04A_composite_P2`

Wait until both exports have completed before proceeding.

## 3. Classify multispectral composition (04B)

Run:

`04B_Spectral_clustering.js`

This script:

- Loads the two Landsat composites.
- Calculates NDVI, NDMI, and NBR.
- Combines the six reflectance bands and three spectral indices.
- Randomly samples up to 20,000 valid pixels from each period using fixed random seeds.
- Standardizes the nine spectral variables using the combined training sample.
- Trains a single k-means classifier with 30 classes.
- Applies the same classification to P1 and P2.

The outputs are:

- `RS04B_classes_P1`
- `RS04B_classes_P2`
- `RS04B_normalization_parameters.csv`

Using one classifier for both periods ensures that spectral class identifiers have the same meaning in P1 and P2.

Wait until both classified images have been exported before proceeding.

## 4. Calculate grid-cell spectral composition (04C)

Run:

`04C_Grid_spectral_composition.js`

This script:

- Loads the classified images from 04B.
- Uses the uploaded `grid_clean` atlas grid.
- Counts the pixels assigned to each spectral class within each grid cell.
- Calculates the proportion of valid classified pixels belonging to each of the 30 classes.
- Records valid pixel counts and valid pixel coverage.
- Produces one record per grid cell and period.

The output is exported to Google Drive as:

`RS04C_multispectral_composition_grid.csv`

Download this CSV and place it in:

`raw_data/LANDSAT/RS04C_multispectral_composition_grid.csv`

The R workflow uses this file to calculate multispectral composition dissimilarity.

## 5. Google Earth Engine project configuration

Before running the JavaScript scripts, replace the placeholder project ID with your own Google Earth Engine project ID.

For example:

```javascript
var geeProject = 'YOUR_GEE_PROJECT_ID';
var assetRoot = 'projects/' + geeProject + '/assets/';
```

Ensure that the output asset names are consistent between scripts.

The assets required by subsequent scripts must be available in the specified Earth Engine project.

## 6. Run the R analyses

Once the spectral composition CSV has been downloaded, open the `SVH_beta_diversity.Rproj` project in RStudio.

From the project root, run:

```r
source("scripts/run_all.R")
```

The R workflow prepares the bird, CORINE, and multispectral datasets and performs the neighbour-cell, pairwise spatial, and temporal analyses.

## Notes on reproducibility

- The Google Earth Engine scripts are provided to reproduce the multispectral processing workflow.
- Landsat imagery is accessed directly through the Google Earth Engine Data Catalog.
- The atlas grid must be obtained separately and uploaded to Earth Engine.
- Generated Earth Engine assets and exported datasets are not included in this repository.
- Processing results may depend on the availability and version of the underlying satellite collections.
