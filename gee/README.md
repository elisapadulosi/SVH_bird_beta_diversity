
# Google Earth Engine workflow

This folder contains the Google Earth Engine (GEE) scripts used to prepare Landsat-derived multispectral composition data.

It covers two periods:

- **P1:** 1985–1989 (Landsat 5 TM)
- **P2:** 2014–2017 (Landsat 8 OLI)

We used Landsat Collection 2 Level-2 surface reflectance imagery to derive a common classification of 30 multispectral classes for both periods.

## Preprocessed Landsat data

The final multispectral composition dataset used in the statistical analyses is available in this repository:

`data/gee_exports/RS04C_multispectral_composition_grid.csv`

This CSV contains the proportions of 30 multispectral classes for each atlas grid cell and period, together with information on valid classified pixels and pixel coverage.

**Users who only wish to reproduce the statistical analyses and figures do not need to run the Google Earth Engine workflow.**

Instead:

1. Download or clone this repository.
2. Copy `data/gee_exports/RS04C_multispectral_composition_grid.csv` to `raw_data/LANDSAT/`.
3. Download the bird atlas, atlas grid, and CORINE datasets separately, following the instructions in the main README.
4. Open `SVH_beta_diversity.Rproj` in RStudio.
5. Run:

```r
source("scripts/run_all.R")
```

The scripts below document the complete Landsat processing workflow.

## 1. Prepare the atlas grid

Before running the Google Earth Engine scripts, prepare the Czech breeding bird atlas grid in R.

From the project root, run:

```r
source("gee/00_prepare_grid_for_GEE.R")
```

This script:

- Loads `raw_data/grid/all_scales_atlas.gpkg`.
- Selects the 10 × 10 km atlas grid (`scalingID == 1`).
- Retains the original 671 grid cells.
- Converts the grid to EPSG:4326.
- Exports a shapefile to `gee/grid_upload/`.

The generated shapefile is not included in the repository because it can be recreated from the original atlas grid.

### Upload the grid to Google Earth Engine

1. Open the Google Earth Engine Code Editor.
2. Go to **Assets**.
3. Select **NEW → Table Upload → Shape files**.
4. Upload the shapefile and its associated files.
5. Name the uploaded asset `grid_clean`.

The uploaded grid should contain 671 atlas cells.

The subsequent R analyses keep only the 557 cells (the ones with at least 80% of their area within Czechia).

## 2. Create Landsat composites (04A)

Run:

`04A_Landsat_composites.js`

This script:

- Loads Landsat 5 TM imagery for P1 and Landsat 8 OLI imagery for P2.
- Selects June–August acquisitions.
- Masks clouds, cloud shadows, snow, and saturated pixels.
- Applies the Landsat Collection 2 Level-2 surface reflectance scaling factors.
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

The normalization parameters used to standardize the nine spectral variables before clustering are provided here:

`data/gee_exports/RS04B_normalization_parameters.csv`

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

This is the same dataset provided in:

`data/gee_exports/RS04C_multispectral_composition_grid.csv`

To use a newly generated version in the R workflow, place the exported CSV in:

`raw_data/LANDSAT/RS04C_multispectral_composition_grid.csv`

## 5. Google Earth Engine project configuration

Before running the JavaScript scripts, replace the placeholder project ID with your own Google Earth Engine project ID.

For example:

```javascript
var geeProject = 'YOUR_GEE_PROJECT_ID';
var assetRoot = 'projects/' + geeProject + '/assets/';
```

## 6. Run the R analyses

Once all required input files have been prepared, open `SVH_beta_diversity.Rproj` in RStudio.

From the project root, run:

```r
source("scripts/run_all.R")
```

## Notes on reproducibility

- The final multispectral composition CSV used in the analyses is included in the repository.
- Users can reproduce the statistical analyses without rerunning Google Earth Engine, provided they obtain the required bird atlas, atlas grid, and CORINE datasets.
- Landsat imagery is accessed directly through the Google Earth Engine Data Catalog.
- The atlas grid must be obtained separately and uploaded to Earth Engine when reproducing the full satellite-processing workflow.
- Generated Earth Engine image assets and original Landsat imagery are not included in the repository.
- Processing results may depend on the availability and version of the underlying satellite collections.
