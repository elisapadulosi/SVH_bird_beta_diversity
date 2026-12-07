
# =============================================================================
# 00_prepare_grid_for_GEE.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
#
# Purpose:
# Prepare the Zenodo Czech breeding bird atlas grid for upload
# to Google Earth Engine.
#
# Source:
# https://zenodo.org/records/22958308
#
# Grid:
# grid2 = breeding bird atlas grid used from 1985 onwards.
#
# IMPORTANT:
# All 678 grid cells are exported.
# The 80% geographic coverage filter is applied later in R.
# =============================================================================


# =============================================================================
# 1. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")


# =============================================================================
# 2. LOAD ZENODO ATLAS GRID
# =============================================================================

message("Loading Zenodo atlas grid...")

grid_raw <- sf::st_read(
  zenodo_grid_path,
  layer = "grid2",
  quiet = TRUE
)


# =============================================================================
# 3. PREPARE GRID FOR GEE
# =============================================================================

grid_gee <- grid_raw %>%
  dplyr::mutate(
    siteID = as.character(verbatimSiteID)
  ) %>%
  dplyr::select(siteID)

# Check identifiers

if (anyDuplicated(grid_gee$siteID) > 0) {
  stop("Duplicate siteID values in Zenodo grid.")
}

if (anyNA(grid_gee$siteID)) {
  stop("Missing siteID values in Zenodo grid.")
}

# Verify expected number of cells

stopifnot(nrow(grid_gee) == 678)


# =============================================================================
# 4. PREPARE GEOMETRIES
# =============================================================================

grid_gee <- grid_gee %>%
  sf::st_make_valid() %>%
  sf::st_transform(4326)

# Check geometries

if (any(sf::st_is_empty(grid_gee))) {
  stop("Empty geometries found.")
}

if (!all(sf::st_is_valid(grid_gee))) {
  stop("Invalid geometries remain.")
}


# =============================================================================
# 5. EXPORT SHAPEFILE
# =============================================================================

# Use a dedicated output folder for the Zenodo version.
# Do not overwrite the original GEE grid.

output_dir <- "gee/grid_upload_zenodo"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_path <- file.path(
  output_dir,
  "grid_zenodo.shp"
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

message("Zenodo grid prepared for Google Earth Engine.")
message("Number of cells: ", nrow(grid_gee))
message("CRS: EPSG:4326")
message("Output directory: ", output_dir)
