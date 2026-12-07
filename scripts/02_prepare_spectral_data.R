
# =============================================================================
# 02_prepare_spectral_data.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
# Dataset: Czech breeding bird atlas, Zenodo record 22958308
#
# Purpose:
# Import, validate and prepare Landsat-derived multispectral composition.
#
# Input:
# RS04C_multispectral_composition_grid_zenodo.csv
#
# P1: 1985-1989 (Landsat 5 TM)
# P2: 2014-2017 (Landsat 8 OLI)
#
# The 30 multispectral classes were defined using one shared
# k-means classifier trained on samples from both periods.
#
# The proportions of the 30 classes are calculated among
# valid classified pixels within each grid cell.
#
# The valid_fraction variable describes Landsat data coverage
# and is not one of the 30 class proportions.
#
# Outputs are written to processed_data_zenodo and tables_zenodo.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

EXPECTED_CELLS <- 557L
EXPECTED_CLASSES <- 30L
EXPECTED_COVERAGE_CELLS <- 549L

CLASS_TOLERANCE <- 1e-4
COVERAGE_THRESHOLD <- 0.80

message("==============================================")
message("PREPARING ZENODO LANDSAT COMPOSITION")
message("==============================================")


# =============================================================================
# 1. LOAD MULTISPECTRAL COMPOSITION
# =============================================================================

message("Loading Landsat multispectral composition...")

if (!file.exists(spectral_composition_path)) {
  
  stop(
    "Missing Landsat composition CSV:\n",
    spectral_composition_path,
    "\nComplete the GEE composition export first."
  )
}

spectral_raw <- readr::read_csv(
  spectral_composition_path,
  show_col_types = FALSE
)

message(
  "Rows imported: ",
  nrow(spectral_raw)
)


# =============================================================================
# 2. CHECK REQUIRED COLUMNS
# =============================================================================

spectral_cols <- sprintf(
  "spec_class_%02d",
  seq_len(EXPECTED_CLASSES)
)

metadata_columns <- c(
  "siteID",
  "period",
  "valid_pixels",
  "potential_pixels",
  "valid_fraction",
  "class_sum"
)

required_columns <- c(
  metadata_columns,
  spectral_cols
)

missing_columns <- setdiff(
  required_columns,
  names(spectral_raw)
)

if (length(missing_columns) > 0L) {
  
  stop(
    "Missing Landsat CSV columns:\n",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}

message(
  "All ",
  EXPECTED_CLASSES,
  " spectral class columns are present."
)


# =============================================================================
# 3. CLEAN AND VALIDATE IDENTIFIERS
# =============================================================================

spectral_data <- spectral_raw %>%
  dplyr::mutate(
    siteID = trimws(
      as.character(siteID)
    ),
    period = trimws(
      as.character(period)
    )
  )

if (
  anyNA(spectral_data$siteID) ||
  any(!nzchar(spectral_data$siteID))
) {
  stop(
    "Missing or empty Landsat siteID values."
  )
}

if (
  anyNA(spectral_data$period) ||
  !all(spectral_data$period %in% c("P1", "P2"))
) {
  stop(
    "Unexpected or missing period values ",
    "in the Landsat composition CSV."
  )
}

if (
  !setequal(
    unique(spectral_data$period),
    c("P1", "P2")
  )
) {
  stop(
    "The Landsat CSV must contain both P1 and P2."
  )
}

duplicates <- spectral_data %>%
  dplyr::count(
    siteID,
    period
  ) %>%
  dplyr::filter(n > 1L)

if (nrow(duplicates) > 0L) {
  
  stop(
    "Duplicate siteID-period combinations ",
    "found in Landsat composition."
  )
}


# =============================================================================
# 4. CHECK NUMERIC VARIABLES
# =============================================================================

numeric_columns <- c(
  "valid_pixels",
  "potential_pixels",
  "valid_fraction",
  "class_sum",
  spectral_cols
)

for (column in numeric_columns) {
  
  if (!is.numeric(spectral_data[[column]])) {
    
    stop(
      "Expected numeric values in column: ",
      column
    )
  }
  
  if (
    anyNA(spectral_data[[column]]) ||
    any(!is.finite(spectral_data[[column]]))
  ) {
    
    stop(
      "Missing or non-finite values in column: ",
      column
    )
  }
}


# =============================================================================
# 5. CHECK PIXEL COUNTS AND COVERAGE
# =============================================================================

if (
  any(spectral_data$potential_pixels <= 0) ||
  any(spectral_data$valid_pixels < 0) ||
  any(
    spectral_data$valid_pixels >
    spectral_data$potential_pixels
  )
) {
  
  stop(
    "Invalid Landsat pixel counts."
  )
}

if (
  any(spectral_data$valid_fraction < 0) ||
  any(spectral_data$valid_fraction > 1)
) {
  
  stop(
    "Landsat valid_fraction must be between 0 and 1."
  )
}

# The proportions used by the models require
# at least one valid classified pixel per cell.
#
# This check will be applied again after matching
# the Landsat table to the analytical atlas grid.

spectral_data <- spectral_data %>%
  dplyr::mutate(
    has_valid_spectral_data =
      valid_pixels > 0
  )


# =============================================================================
# 6. CHECK SPECTRAL CLASS COMPOSITIONS
# =============================================================================

spectral_matrix <- as.matrix(
  spectral_data[
    ,
    spectral_cols,
    drop = FALSE
  ]
)

storage.mode(spectral_matrix) <- "double"

if (
  any(!is.finite(spectral_matrix)) ||
  any(spectral_matrix < 0) ||
  any(spectral_matrix > 1)
) {
  
  stop(
    "Invalid spectral class proportions."
  )
}

spectral_data$class_sum_R <- rowSums(
  spectral_matrix
)

# A valid multispectral composition contains
# proportions that sum to one.
#
# Rows without any valid pixels may legitimately
# sum to zero before the atlas-grid selection.

valid_rows <- spectral_data$valid_pixels > 0

invalid_class_sums <- valid_rows &
  abs(
    spectral_data$class_sum_R - 1
  ) > CLASS_TOLERANCE

if (any(invalid_class_sums)) {
  
  stop(
    "Some Landsat compositions with valid pixels ",
    "do not sum to one."
  )
}

# Compare class sums calculated in R with the
# corresponding values exported by Google Earth Engine.

if (
  any(
    abs(
      spectral_data$class_sum_R -
      spectral_data$class_sum
    ) > CLASS_TOLERANCE
  )
) {
  
  stop(
    "GEE class_sum values differ from ",
    "the sums recalculated in R."
  )
}

# If no valid classified pixels were recorded,
# the corresponding class composition must be zero.

if (
  any(
    !valid_rows &
    abs(spectral_data$class_sum_R) >
    CLASS_TOLERANCE
  )
) {
  
  stop(
    "Some cells without valid pixels contain ",
    "nonzero spectral class proportions."
  )
}

message(
  "Spectral class composition checks passed."
)


# =============================================================================
# 7. LOAD AND CHECK THE ANALYTICAL ATLAS GRID
# =============================================================================

message(
  "Aligning Landsat data with the Zenodo grid..."
)

grid_path <- file.path(
  dir_grid_processed,
  "grid_10km.rds"
)

if (!file.exists(grid_path)) {
  
  stop(
    "Processed Zenodo grid not found:\n",
    grid_path,
    "\nRun 02_prepare_processed_data.R first."
  )
}

grid_10km <- readRDS(
  grid_path
)

if (!inherits(grid_10km, "sf")) {
  stop(
    "Processed Zenodo grid is not an sf object."
  )
}

if (!("siteID" %in% names(grid_10km))) {
  stop(
    "Processed Zenodo grid has no siteID column."
  )
}

grid_sites <- trimws(
  as.character(
    grid_10km$siteID
  )
)

if (
  anyNA(grid_sites) ||
  any(!nzchar(grid_sites)) ||
  anyDuplicated(grid_sites) > 0L
) {
  
  stop(
    "Invalid or duplicated analytical grid siteIDs."
  )
}

if (
  length(grid_sites) != EXPECTED_CELLS
) {
  
  stop(
    "Expected ", EXPECTED_CELLS,
    " Zenodo analytical grid cells; found ",
    length(grid_sites)
  )
}


# =============================================================================
# 8. VALIDATE LANDSAT COVERAGE OF THE STUDY GRID
# =============================================================================

for (selected_period in c("P1", "P2")) {
  
  available_sites <- spectral_data %>%
    dplyr::filter(
      period == selected_period
    ) %>%
    dplyr::pull(siteID)
  
  missing_sites <- setdiff(
    grid_sites,
    available_sites
  )
  
  message(
    selected_period,
    " missing retained grid cells: ",
    length(missing_sites)
  )
  
  if (length(missing_sites) > 0L) {
    
    stop(
      selected_period,
      ": missing Landsat composition for ",
      length(missing_sites),
      " analytical grid cells."
    )
  }
}


# =============================================================================
# 9. RETAIN AND ALIGN THE 557 ANALYTICAL CELLS
# =============================================================================

spectral_data <- spectral_data %>%
  dplyr::filter(
    siteID %in% grid_sites
  )

if (
  nrow(spectral_data) !=
  2L * EXPECTED_CELLS
) {
  
  stop(
    "Expected ",
    2L * EXPECTED_CELLS,
    " Landsat site-period records; found ",
    nrow(spectral_data)
  )
}

# All retained cells require valid multispectral
# compositions in both periods.

if (any(
  !spectral_data$has_valid_spectral_data
)) {
  
  stop(
    "One or more retained grid cells have ",
    "no valid Landsat-classified pixels."
  )
}

# Separate the periods and order them according
# to the same grid-site sequence.

spectral_composition_P1 <- spectral_data %>%
  dplyr::filter(
    period == "P1"
  ) %>%
  dplyr::mutate(
    siteID = factor(
      siteID,
      levels = grid_sites
    )
  ) %>%
  dplyr::arrange(siteID) %>%
  dplyr::mutate(
    siteID = as.character(siteID)
  )

spectral_composition_P2 <- spectral_data %>%
  dplyr::filter(
    period == "P2"
  ) %>%
  dplyr::mutate(
    siteID = factor(
      siteID,
      levels = grid_sites
    )
  ) %>%
  dplyr::arrange(siteID) %>%
  dplyr::mutate(
    siteID = as.character(siteID)
  )

if (
  nrow(spectral_composition_P1) != EXPECTED_CELLS ||
  nrow(spectral_composition_P2) != EXPECTED_CELLS
) {
  
  stop(
    "Unexpected number of Landsat grid cells."
  )
}

if (
  !identical(
    spectral_composition_P1$siteID,
    grid_sites
  ) ||
  !identical(
    spectral_composition_P2$siteID,
    grid_sites
  )
) {
  
  stop(
    "Landsat P1 and P2 siteIDs are not ",
    "aligned with the analytical grid."
  )
}

# Keep the combined dataset in a predictable order.

spectral_data <- dplyr::bind_rows(
  spectral_composition_P1,
  spectral_composition_P2
)

message(
  "Verified: 557 Landsat compositions per period."
)


# =============================================================================
# 10. SUMMARISE LANDSAT DATA COVERAGE
# =============================================================================

spectral_summary <- spectral_data %>%
  dplyr::group_by(period) %>%
  dplyr::summarise(
    
    n_cells = dplyr::n(),
    
    n_valid_cells = sum(
      has_valid_spectral_data
    ),
    
    mean_valid_fraction = mean(
      valid_fraction
    ),
    
    median_valid_fraction = median(
      valid_fraction
    ),
    
    n_below_50_percent = sum(
      valid_fraction < 0.50
    ),
    
    n_below_80_percent = sum(
      valid_fraction < COVERAGE_THRESHOLD
    ),
    
    .groups = "drop"
  )

print(
  spectral_summary,
  width = Inf
)


# =============================================================================
# 11. CHECK THE TEMPORAL LANDSAT COVERAGE SUBSET
# =============================================================================

# Temporal sensitivity analysis:
#
# Retain a site only when both P1 and P2 have
# at least 80% valid Landsat pixel coverage.

coverage_P1 <- spectral_composition_P1 %>%
  dplyr::select(
    siteID,
    valid_fraction_P1 = valid_fraction
  )

coverage_P2 <- spectral_composition_P2 %>%
  dplyr::select(
    siteID,
    valid_fraction_P2 = valid_fraction
  )

coverage_both <- dplyr::inner_join(
  coverage_P1,
  coverage_P2,
  by = "siteID"
)

coverage_both <- coverage_both %>%
  dplyr::mutate(
    passes_80_percent =
      valid_fraction_P1 >= COVERAGE_THRESHOLD &
      valid_fraction_P2 >= COVERAGE_THRESHOLD
  )

n_coverage_cells <- sum(
  coverage_both$passes_80_percent
)

message(
  "Cells with >=80% Landsat coverage ",
  "in both periods: ",
  n_coverage_cells
)

if (
  n_coverage_cells !=
  EXPECTED_COVERAGE_CELLS
) {
  
  stop(
    "Unexpected Landsat coverage subset size.\n",
    "Expected: ",
    EXPECTED_COVERAGE_CELLS,
    "\nObserved: ",
    n_coverage_cells,
    "\nCheck the GEE composition CSV ",
    "and the coverage definition."
  )
}


# =============================================================================
# 12. SAVE PROCESSED LANDSAT COMPOSITION
# =============================================================================

saveRDS(
  spectral_composition_P1,
  file.path(
    dir_spectral_processed,
    "spectral_composition_P1.rds"
  )
)

saveRDS(
  spectral_composition_P2,
  file.path(
    dir_spectral_processed,
    "spectral_composition_P2.rds"
  )
)

saveRDS(
  spectral_data,
  file.path(
    dir_spectral_processed,
    "spectral_composition_all_periods.rds"
  )
)

readr::write_csv(
  spectral_summary,
  file.path(
    dir_tables,
    "spectral_data_summary.csv"
  )
)


# =============================================================================
# 13. FINAL CHECKS
# =============================================================================

stopifnot(
  
  nrow(spectral_composition_P1) ==
    EXPECTED_CELLS,
  
  nrow(spectral_composition_P2) ==
    EXPECTED_CELLS,
  
  length(spectral_cols) ==
    EXPECTED_CLASSES,
  
  identical(
    spectral_composition_P1$siteID,
    spectral_composition_P2$siteID
  ),
  
  n_coverage_cells ==
    EXPECTED_COVERAGE_CELLS
)

message("==============================================")
message("ZENODO LANDSAT DATA PREPARATION COMPLETED")
message("==============================================")

message(
  "P1 cells: ",
  nrow(spectral_composition_P1)
)

message(
  "P2 cells: ",
  nrow(spectral_composition_P2)
)

message(
  "Spectral classes: ",
  length(spectral_cols)
)

message(
  "Coverage sensitivity subset: ",
  n_coverage_cells,
  " cells"
)

message(
  "Processed data saved to: ",
  dir_spectral_processed
)

message(
  "Original project data and outputs unchanged."
)
