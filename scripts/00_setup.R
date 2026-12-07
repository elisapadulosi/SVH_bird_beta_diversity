
# =============================================================================
# 00_setup.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
# Dataset: Czech breeding bird atlas, Zenodo record 22958308
#
# Purpose:
# Define project paths, check required packages,
# and create output directories.
#
# The updated workflow uses separate Zenodo directories
# to preserve the original project results.
# =============================================================================


# =============================================================================
# 1. CHECK PROJECT DIRECTORY
# =============================================================================

if (!file.exists("SVH_beta_diversity.Rproj")) {
  
  stop(
    "Project file not found. ",
    "Open the SVH_beta_diversity RStudio project ",
    "before running the scripts."
  )
}

if (!file.exists("scripts/00_setup.R")) {
  
  stop(
    "The scripts directory was not found. ",
    "Run the analysis from the project root."
  )
}


# =============================================================================
# 2. CHECK REQUIRED PACKAGES
# =============================================================================

required_packages <- c(
  "sf",
  "terra",
  "exactextractr",
  "dplyr",
  "tidyr",
  "readr",
  "tibble",
  "ggplot2",
  "patchwork",
  "vegan",
  "gdm",
  "purrr",
  "units",
  "spdep",
  "ggspatial",
  "viridis"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  
  stop(
    "Missing required packages: ",
    paste(
      missing_packages,
      collapse = ", "
    ),
    "\nInstall the missing packages before running ",
    "the analysis."
  )
}

# Load packages for compatibility with the
# existing analysis scripts.

invisible(
  lapply(
    required_packages,
    library,
    character.only = TRUE
  )
)


# =============================================================================
# 3. DEFINE PROJECT DIRECTORIES
# =============================================================================

# Raw input data

dir_raw <- "raw_data"

# Updated Zenodo outputs
# Keep these separate from the original project.

dir_processed <- "processed_data_zenodo"
dir_output <- "output_zenodo"
dir_figures <- "figures_zenodo"
dir_tables <- "tables_zenodo"


# ---------------------------------------------------------------------------
# 3.1 Raw input directories
# ---------------------------------------------------------------------------

dir_bird_raw <- file.path(
  dir_raw,
  "bird_atlas"
)

dir_grid_raw <- file.path(
  dir_raw,
  "grid"
)

dir_corine_raw <- file.path(
  dir_raw,
  "CORINE"
)

dir_spectral_raw <- file.path(
  dir_raw,
  "LANDSAT"
)


# ---------------------------------------------------------------------------
# 3.2 Processed data directories
# ---------------------------------------------------------------------------

dir_bird_processed <- file.path(
  dir_processed,
  "bird_community"
)

dir_grid_processed <- file.path(
  dir_processed,
  "grid"
)

dir_corine_processed <- file.path(
  dir_processed,
  "corine_composition"
)

dir_spectral_processed <- file.path(
  dir_processed,
  "spectral_composition"
)

dir_model_data <- file.path(
  dir_processed,
  "model_data"
)


# =============================================================================
# 4. CREATE OUTPUT DIRECTORIES
# =============================================================================

# Do not create or modify any of the original
# processed_data, output, figures or tables folders.

output_dirs <- c(
  dir_processed,
  
  dir_bird_processed,
  dir_grid_processed,
  dir_corine_processed,
  dir_spectral_processed,
  dir_model_data,
  
  dir_output,
  
  file.path(
    dir_output,
    "models"
  ),
  
  file.path(
    dir_output,
    "variance_partitioning"
  ),
  
  dir_figures,
  dir_tables
)

for (folder in output_dirs) {
  
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 5. DEFINE RAW INPUT FILE PATHS
# =============================================================================


# ---------------------------------------------------------------------------
# 5.1 Czech breeding bird atlas
# ---------------------------------------------------------------------------

# Source:
# https://zenodo.org/records/22958308
#
# P1: 1985-1989
# P2: 2014-2017

bird_records_p1_path <- file.path(
  dir_bird_raw,
  "records_1985_1989.csv"
)

bird_records_p2_path <- file.path(
  dir_bird_raw,
  "records_2014_2017.csv"
)

bird_events_p1_path <- file.path(
  dir_bird_raw,
  "events_1985_1989.csv"
)

bird_events_p2_path <- file.path(
  dir_bird_raw,
  "events_2014_2017.csv"
)


# ---------------------------------------------------------------------------
# 5.2 Zenodo atlas grid
# ---------------------------------------------------------------------------

# Original atlas grid:
# 678 cells in layer grid2.
#
# Analytical grid:
# 557 cells after the >= 80% Czechia coverage filter.

zenodo_grid_path <- file.path(
  dir_grid_raw,
  "grids.gpkg"
)

atlas_grid_path <- zenodo_grid_path

atlas_grid_layer <- "grid2"

zenodo_grid_metadata_path <- file.path(
  dir_grid_raw,
  "grids_metadata_1985-1989_2001-2003_2014-2017.csv"
)


# ---------------------------------------------------------------------------
# 5.3 CORINE Land Cover
# ---------------------------------------------------------------------------

# CORINE 1990 for P1

corine_p1_path <- file.path(
  dir_corine_raw,
  "CLC1990",
  "U2000_CLC1990_V2020_20u1.tif"
)

# CORINE 2018 for P2

corine_p2_path <- file.path(
  dir_corine_raw,
  "CLC2018",
  "U2018_CLC2018_V2020_20u1.tif"
)


# ---------------------------------------------------------------------------
# 5.4 Landsat multispectral composition
# ---------------------------------------------------------------------------

# Generated in Google Earth Engine from the
# shared 30-class multispectral classification.
#
# The file contains class proportions for
# each atlas grid cell and period.

spectral_composition_path <- file.path(
  dir_spectral_raw,
  "RS04C_multispectral_composition_grid_zenodo.csv"
)


# =============================================================================
# 6. GLOBAL OPTIONS
# =============================================================================

options(
  stringsAsFactors = FALSE,
  scipen = 999
)


# =============================================================================
# 7. PROJECT INFORMATION
# =============================================================================

message("==============================================")
message("SVH BETA DIVERSITY - ZENODO WORKFLOW")
message("==============================================")

message(
  "Project directory: ",
  normalizePath(
    getwd(),
    winslash = "/"
  )
)

message(
  "R version: ",
  getRversion()
)

message(
  "Processed data: ",
  dir_processed
)

message(
  "Model outputs: ",
  dir_output
)

message(
  "Figures: ",
  dir_figures
)

message(
  "Tables: ",
  dir_tables
)

message("Project setup completed successfully.")
