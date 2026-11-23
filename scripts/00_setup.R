# =============================================================================
# 00_setup.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
#
# Purpose:
# Define project paths, check required packages, and create output directories.
# =============================================================================


# =============================================================================
# 1. CHECK PROJECT DIRECTORY
# =============================================================================

# The script must be run from the root of the RStudio project.

if (!file.exists("SVH_beta_diversity.Rproj")) {
  stop(
    "Project file not found. ",
    "Open the SVH_beta_diversity RStudio project before running the scripts."
  )
}


# =============================================================================
# 2. CHECK AND LOAD REQUIRED PACKAGES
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
  "units"
)

# Identify packages that are not installed.

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

# Stop with a clear message if packages are missing.

if (length(missing_packages) > 0) {
  
  stop(
    "The following packages are missing: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them using install.packages()."
  )
}

# Load required packages.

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

# Main directories

dir_raw <- "raw_data"
dir_processed <- "processed_data"
dir_output <- "output"
dir_figures <- "figures"
dir_tables <- "tables"

# Raw data directories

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

# Processed data directories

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

# These folders are created automatically if they do not exist.

output_dirs <- c(
  dir_processed,
  dir_bird_processed,
  dir_grid_processed,
  dir_corine_processed,
  dir_spectral_processed,
  dir_model_data,
  dir_output,
  file.path(dir_output, "models"),
  file.path(dir_output, "variance_partitioning"),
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

bird_atlas_path <- file.path(
  dir_bird_raw,
  "Czech_bird_atlas_data.csv"
)


# ---------------------------------------------------------------------------
# 5.2 Atlas grid
# ---------------------------------------------------------------------------

# GeoPackage containing the atlas grid.
# The analysis uses the 10 x 10 km grid.

atlas_grid_path <- file.path(
  dir_grid_raw,
  "all_scales_atlas.gpkg"
)


# ---------------------------------------------------------------------------
# 5.3 CORINE Land Cover
# ---------------------------------------------------------------------------

# CORINE Land Cover 1990: P1

corine_p1_path <- file.path(
  dir_corine_raw,
  "CLC1990",
  "U2000_CLC1990_V2020_20u1.tif"
)

# CORINE Land Cover 2018: P2

corine_p2_path <- file.path(
  dir_corine_raw,
  "CLC2018",
  "U2018_CLC2018_V2020_20u1.tif"
)


# ---------------------------------------------------------------------------
# 5.4 Landsat multispectral composition
# ---------------------------------------------------------------------------

# CSV generated in Google Earth Engine by the spectral classification
# and grid-cell composition workflow.
#
# The CSV contains the proportional composition of 30 multispectral
# classes for each atlas grid cell in P1 and P2.

spectral_composition_path <- file.path(
  dir_spectral_raw,
  "RS04C_multispectral_composition_grid.csv"
)


# =============================================================================
# 6. SET GLOBAL OPTIONS
# =============================================================================

options(
  stringsAsFactors = FALSE,
  scipen = 999
)


# =============================================================================
# 7. COMPLETION
# =============================================================================

message("Project setup completed successfully.")