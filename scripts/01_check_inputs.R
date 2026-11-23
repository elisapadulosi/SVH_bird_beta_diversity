# =============================================================================
# 01_check_inputs.R

# Purpose:
# Check the availability of raw input data before processing.
# =============================================================================

source("scripts/00_setup.R")

# =============================================================================
# 1. CHECK INPUT DIRECTORIES
# =============================================================================

input_dirs <- c(
  bird_atlas = dir_bird_raw,
  grid = dir_grid_raw,
  CORINE = dir_corine_raw,
  LANDSAT = dir_spectral_raw
)

directory_check <- tibble(
  dataset = names(input_dirs),
  directory = unname(input_dirs),
  exists = dir.exists(input_dirs)
)

print(directory_check)

# =============================================================================
# 2. LIST AVAILABLE FILES
# =============================================================================

list_input_files <- function(directory) {
  
  if (!dir.exists(directory)) {
    return(character(0))
  }
  
  list.files(
    directory,
    recursive = TRUE,
    full.names = TRUE
  )
}

bird_files <- list_input_files(dir_bird_raw)
grid_files <- list_input_files(dir_grid_raw)
corine_files <- list_input_files(dir_corine_raw)
spectral_files <- list_input_files(dir_spectral_raw)

# =============================================================================
# 3. SUMMARISE INPUT AVAILABILITY
# =============================================================================

input_summary <- tibble(
  dataset = c(
    "Bird atlas",
    "Atlas grid",
    "CORINE Land Cover",
    "Landsat multispectral composition"
  ),
  n_files = c(
    length(bird_files),
    length(grid_files),
    length(corine_files),
    length(spectral_files)
  )
)

print(input_summary)

# =============================================================================
# 4. CHECK REQUIRED FILE TYPES
# =============================================================================

file_type_check <- tibble(
  dataset = c(
    "Bird atlas",
    "Atlas grid",
    "CORINE",
    "Landsat"
  ),
  expected_extension = c(
    ".csv",
    ".gpkg",
    ".tif",
    ".csv"
  ),
  available = c(
    any(grepl("\\.csv$", bird_files, ignore.case = TRUE)),
    any(grepl("\\.gpkg$", grid_files, ignore.case = TRUE)),
    any(grepl("\\.tif$", corine_files, ignore.case = TRUE)),
    any(grepl("\\.csv$", spectral_files, ignore.case = TRUE))
  )
)

print(file_type_check)

# =============================================================================
# 5. REPORT
# =============================================================================

if (any(!directory_check$exists)) {
  warning("Some input directories are missing.")
}

if (any(!file_type_check$available)) {
  message(
    "Some input files are not available yet. ",
    "This is expected if GEE exports are still running."
  )
} else {
  message("All expected input file types are available.")
}