# =============================================================================
# 00_prepare_grid_for_GEE.R
#
# Purpose:
# Prepare the Czech breeding bird atlas grid for upload to
# Google Earth Engine.
#
# The exported grid contains all 671 atlas cells with scalingID = 1.
#
# IMPORTANT:
# The 80% geographic coverage filter is applied later in R.
# It is not applied when preparing the GEE grid.
# =============================================================================


# =============================================================================
# 1. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

library(sf)
library(dplyr)


# =============================================================================
# 2. LOAD ORIGINAL ATLAS GRID
# =============================================================================

grid_raw <- sf::st_read(
  atlas_grid_path,
  layer = "all_scales_atlas_5",
  quiet = TRUE
)


# =============================================================================
# 3. SELECT THE ATLAS GRID USED FOR THE STUDY
# =============================================================================

grid_gee <- grid_raw %>%
  filter(scalingID == 1) %>%
  mutate(
    siteID = as.character(siteID)
  ) %>%
  select(siteID)

# Check unique identifiers.

if (anyDuplicated(grid_gee$siteID) > 0) {
  stop("Duplicate siteID values in atlas grid.")
}

if (anyNA(grid_gee$siteID)) {
  stop("Missing siteID values in atlas grid.")
}

# Expected number of cells.

stopifnot(nrow(grid_gee) == 671)


# =============================================================================
# 4. PREPARE GEOMETRIES
# =============================================================================

# Repair invalid geometries.

grid_gee <- sf::st_make_valid(grid_gee)

# Transform to WGS84 for Google Earth Engine upload.

grid_gee <- sf::st_transform(
  grid_gee,
  4326
)

# Check geometries.

if (any(sf::st_is_empty(grid_gee))) {
  stop("Empty geometries found.")
}

if (!all(sf::st_is_valid(grid_gee))) {
  stop("Invalid geometries remain.")
}


# =============================================================================
# 5. EXPORT SHAPEFILE
# =============================================================================

output_dir <- "gee/grid_upload"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_path <- file.path(
  output_dir,
  "grid_clean.shp"
)

sf::st_write(
  grid_gee,
  output_path,
  driver = "ESRI Shapefile",
  delete_layer = TRUE,
  quiet = TRUE
)


# =============================================================================
# 6. FINAL CHECKS
# =============================================================================

message("Grid prepared for Google Earth Engine.")
message("Number of cells: ", nrow(grid_gee))
message("CRS: EPSG:4326")
message("Output directory: ", output_dir)