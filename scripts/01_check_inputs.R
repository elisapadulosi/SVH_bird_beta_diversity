
# =============================================================================
# 01_check_inputs.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
# Dataset: Czech breeding bird atlas, Zenodo record 22958308
#
# Purpose:
# Check that the input datasets required by the updated
# Zenodo workflow are available before data processing.
#
# Original datasets are not included in the GitHub repository.
# Users must download them and follow the instructions in README.md.
#
# This script:
# - Checks required directories and files
# - Checks the Zenodo GeoPackage and grid2 layer
# - Checks optional metadata availability
# - Does not modify input datasets
# - Does not execute statistical analyses
# =============================================================================


# =============================================================================
# 1. LOAD PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("==============================================")
message("CHECKING ZENODO INPUT DATA")
message("==============================================")


# =============================================================================
# 2. CHECK INPUT DIRECTORIES
# =============================================================================

input_dirs <- c(
  "Bird atlas" = dir_bird_raw,
  "Atlas grid" = dir_grid_raw,
  "CORINE Land Cover" = dir_corine_raw,
  "Landsat composition" = dir_spectral_raw
)

directory_check <- tibble::tibble(
  dataset = names(input_dirs),
  directory = unname(input_dirs),
  exists = dir.exists(
    unname(input_dirs)
  )
)

message("Checking input directories...")

print(
  directory_check,
  width = Inf
)


# =============================================================================
# 3. CHECK REQUIRED INPUT FILES
# =============================================================================

# Bird atlas:
# https://zenodo.org/records/22958308
#
# P1: 1985-1989
# P2: 2014-2017
#
# CORINE:
# 1990 corresponds to P1
# 2018 corresponds to P2
#
# Landsat composition:
# Exported from Google Earth Engine using the shared
# 30-class multispectral classification.

required_files <- c(
  
  "Bird records P1 (1985-1989)" =
    bird_records_p1_path,
  
  "Bird records P2 (2014-2017)" =
    bird_records_p2_path,
  
  "Bird events P1 (1985-1989)" =
    bird_events_p1_path,
  
  "Bird events P2 (2014-2017)" =
    bird_events_p2_path,
  
  "Zenodo atlas grid" =
    zenodo_grid_path,
  
  "CORINE 1990" =
    corine_p1_path,
  
  "CORINE 2018" =
    corine_p2_path,
  
  "Landsat composition" =
    spectral_composition_path
)

file_check <- tibble::tibble(
  dataset = names(required_files),
  file_path = unname(required_files),
  exists = file.exists(
    unname(required_files)
  )
)

message("Checking required input files...")

print(
  file_check,
  width = Inf
)


# =============================================================================
# 4. CHECK OPTIONAL GRID METADATA
# =============================================================================

# The grid metadata CSV may be useful for additional
# checks, but the main analytical geometry is supplied
# by grids.gpkg, layer grid2.

optional_files <- c(
  "Zenodo grid metadata" =
    zenodo_grid_metadata_path
)

optional_file_check <- tibble::tibble(
  dataset = names(optional_files),
  file_path = unname(optional_files),
  exists = file.exists(
    unname(optional_files)
  )
)

message("Checking optional input files...")

print(
  optional_file_check,
  width = Inf
)


# =============================================================================
# 5. REPORT MISSING REQUIRED FILES
# =============================================================================

missing_files <- file_check[
  !file_check$exists,
  ,
  drop = FALSE
]

if (nrow(missing_files) > 0L) {
  
  message("Missing required input files:")
  
  print(
    missing_files[
      ,
      c("dataset", "file_path")
    ],
    width = Inf
  )
  
  stop(
    "Required input files are missing.\n",
    "Download the datasets and place them in the ",
    "directories specified in README.md.\n",
    "For Landsat, complete the Google Earth Engine ",
    "workflow and export the grid-cell composition CSV."
  )
}

message(
  "All ",
  nrow(file_check),
  " required input files are present."
)


# =============================================================================
# 6. VALIDATE THE ZENODO GRID
# =============================================================================

# Check that the GeoPackage contains the grid layer
# used throughout the updated analyses.

message("Checking Zenodo GeoPackage...")

available_layers <- sf::st_layers(
  zenodo_grid_path
)$name

if (
  !(atlas_grid_layer %in% available_layers)
) {
  
  stop(
    "Required GeoPackage layer not found: ",
    atlas_grid_layer,
    "\nAvailable layers: ",
    paste(
      available_layers,
      collapse = ", "
    )
  )
}

message(
  "Required layer found: ",
  atlas_grid_layer
)

# Load the grid layer to validate the input geometry
# and expected number of cells.

atlas_grid <- sf::st_read(
  dsn = zenodo_grid_path,
  layer = atlas_grid_layer,
  quiet = TRUE
)

expected_grid_cells <- 678L

if (
  nrow(atlas_grid) != expected_grid_cells
) {
  
  stop(
    "Unexpected number of Zenodo grid cells.\n",
    "Expected: ",
    expected_grid_cells,
    "\nFound: ",
    nrow(atlas_grid)
  )
}

if (is.na(sf::st_crs(atlas_grid))) {
  
  stop(
    "The Zenodo grid has no defined coordinate ",
    "reference system."
  )
}

if (
  any(
    sf::st_is_empty(atlas_grid)
  )
) {
  
  stop(
    "The Zenodo grid contains empty geometries."
  )
}

message(
  "Zenodo grid verified: ",
  nrow(atlas_grid),
  " cells."
)


# =============================================================================
# 7. CHECK GRID IDENTIFIERS
# =============================================================================

# The original Zenodo grid is expected to contain
# a source site identifier.
#
# The exact matching to processed siteID values
# is performed during data preparation.

possible_id_columns <- c(
  "verbatimSiteID",
  "siteID"
)

available_id_columns <- intersect(
  possible_id_columns,
  names(atlas_grid)
)

if (
  length(available_id_columns) == 0L
) {
  
  stop(
    "The Zenodo grid does not contain ",
    "'verbatimSiteID' or 'siteID'."
  )
}

message(
  "Available grid identifiers: ",
  paste(
    available_id_columns,
    collapse = ", "
  )
)


# =============================================================================
# 8. CHECK OPTIONAL METADATA STATUS
# =============================================================================

if (
  all(optional_file_check$exists)
) {
  
  message(
    "Optional Zenodo grid metadata file is available."
  )
  
} else {
  
  message(
    "Optional Zenodo grid metadata is not available. ",
    "This does not prevent the main input checks ",
    "from completing."
  )
}


# =============================================================================
# 9. INPUT SUMMARY
# =============================================================================

input_summary <- tibble::tibble(
  
  required_files =
    nrow(file_check),
  
  available_files =
    sum(file_check$exists),
  
  missing_files =
    sum(!file_check$exists),
  
  grid_cells =
    nrow(atlas_grid),
  
  grid_layer =
    atlas_grid_layer,
  
  all_inputs_available =
    all(file_check$exists)
)

message("Input availability summary:")

print(
  input_summary,
  width = Inf
)


# =============================================================================
# 10. COMPLETION
# =============================================================================

message("==============================================")
message("ZENODO INPUT CHECKS COMPLETED")
message("==============================================")

message("All required input files are available.")
message("Zenodo atlas grid verified.")
message("No input datasets were modified.")
