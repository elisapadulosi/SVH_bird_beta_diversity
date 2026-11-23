# =============================================================================
# 01_check_inputs.R
# Purpose:
# Check that all required input datasets are available before running
# the processing and analysis scripts.
#
# The original datasets are not included in the GitHub repository.
# Users must download them and place them in the directories described
# in README.md.
# =============================================================================


# =============================================================================
# 1. LOAD PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")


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
  exists = dir.exists(input_dirs)
)

message("Checking input directories...")

print(directory_check)


# =============================================================================
# 3. CHECK REQUIRED INPUT FILES
# =============================================================================

# Check the exact files used by the analyses.
#
# CORINE 1990 corresponds to P1.
# CORINE 2018 corresponds to P2.
#
# The Landsat CSV must be generated using the Google Earth Engine
# workflow before running the R analyses.

required_files <- c(
  "Czech breeding bird atlas" = bird_atlas_path,
  "Atlas grid" = atlas_grid_path,
  "CORINE 1990" = corine_p1_path,
  "CORINE 2018" = corine_p2_path,
  "Landsat composition" = spectral_composition_path
)

file_check <- tibble::tibble(
  dataset = names(required_files),
  file_path = unname(required_files),
  exists = file.exists(required_files)
)

message("Checking required input files...")

print(file_check, width = Inf)


# =============================================================================
# 4. SUMMARISE INPUT AVAILABILITY
# =============================================================================

input_summary <- tibble::tibble(
  total_required_files = nrow(file_check),
  
  available_files = sum(file_check$exists),
  
  missing_files = sum(!file_check$exists),
  
  all_inputs_available = all(file_check$exists)
)

message("Input availability summary:")

print(input_summary)


# =============================================================================
# 5. REPORT MISSING FILES
# =============================================================================

if (any(!file_check$exists)) {
  
  missing_files <- file_check %>%
    dplyr::filter(!exists)
  
  message("\nThe following input files are missing:")
  
  print(
    missing_files %>%
      dplyr::select(dataset, file_path),
    width = Inf
  )
  
  stop(
    "\nRequired input files are missing.\n",
    "Download the datasets and place them in the directories ",
    "specified in README.md.\n",
    "For Landsat, complete the Google Earth Engine workflow ",
    "and export the grid-cell composition CSV."
  )
  
}


# =============================================================================
# 6. COMPLETION
# =============================================================================

message("All required input files are available.")
message("Input checks completed successfully.")