# =============================================================================
# 02_prepare_spectral_data.R

# Purpose:
# Import, validate, and prepare Landsat-derived multispectral composition.
#
# Input:
# RS04C_multispectral_composition_grid.csv
#
# Periods:
# P1 = 1985–1989 (Landsat 5 TM)
# P2 = 2014–2017 (Landsat 8 OLI)
#
# The 30 multispectral classes were obtained using a common
# unsupervised k-means classification in Google Earth Engine.
#
# Each grid cell is represented by the proportions of valid
# classified pixels belonging to each spectral class.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")


# =============================================================================
# 1. LOAD MULTISPECTRAL COMPOSITION
# =============================================================================

message("Loading Landsat multispectral composition...")

spectral_path <- file.path(
  dir_spectral_raw,
  "RS04C_multispectral_composition_grid.csv"
)

if (!file.exists(spectral_path)) {
  stop(
    "Missing Landsat composition CSV: ",
    spectral_path
  )
}

spectral_raw <- readr::read_csv(
  spectral_path,
  show_col_types = FALSE
)

message("Rows imported: ", nrow(spectral_raw))

print(names(spectral_raw))


# =============================================================================
# 2. CHECK REQUIRED COLUMNS
# =============================================================================

required_columns <- c(
  "siteID",
  "period",
  "valid_pixels",
  "potential_pixels",
  "valid_fraction",
  "class_sum"
)

missing_columns <- setdiff(
  required_columns,
  names(spectral_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Expected class columns: spec_class_01 ... spec_class_30.

spectral_cols <- sprintf(
  "spec_class_%02d",
  1:30
)

missing_classes <- setdiff(
  spectral_cols,
  names(spectral_raw)
)

if (length(missing_classes) > 0) {
  stop(
    "Missing spectral class columns: ",
    paste(missing_classes, collapse = ", ")
  )
}


# =============================================================================
# 3. CLEAN IDENTIFIERS
# =============================================================================

spectral_data <- spectral_raw %>%
  dplyr::mutate(
    siteID = as.character(siteID),
    period = as.character(period)
  ) %>%
  dplyr::filter(
    period %in% c("P1", "P2")
  )

# Check unique site-period combinations.

duplicates <- spectral_data %>%
  dplyr::count(siteID, period) %>%
  dplyr::filter(n > 1)

if (nrow(duplicates) > 0) {
  stop("Duplicate siteID-period combinations found.")
}

# Confirm that the expected periods are present.

if (!setequal(unique(spectral_data$period), c("P1", "P2"))) {
  stop("Expected both P1 and P2 in the Landsat CSV.")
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
}


# =============================================================================
# 5. CHECK PIXEL COVERAGE
# =============================================================================

# Coverage must range from 0 to 1.

if (any(
  spectral_data$valid_fraction < 0 |
  spectral_data$valid_fraction > 1,
  na.rm = TRUE
)) {
  stop("Invalid spectral coverage values detected.")
}

# Check pixel counts.

if (any(
  spectral_data$valid_pixels < 0 |
  spectral_data$potential_pixels < 0 |
  spectral_data$valid_pixels > spectral_data$potential_pixels,
  na.rm = TRUE
)) {
  stop("Invalid pixel counts detected.")
}


# =============================================================================
# 6. CHECK SPECTRAL COMPOSITION
# =============================================================================

# Calculate the sum of the 30 class proportions.

spectral_matrix <- as.matrix(
  spectral_data[, spectral_cols, drop = FALSE]
)

spectral_data$class_sum_R <- rowSums(
  spectral_matrix
)

# Check that valid class proportions range from 0 to 1.

if (any(
  spectral_matrix < 0 | spectral_matrix > 1,
  na.rm = TRUE
)) {
  stop("Invalid spectral class proportions detected.")
}

# Cells with valid classified pixels must sum to 1.

valid_rows <- spectral_data$valid_pixels > 0

if (any(
  abs(spectral_data$class_sum_R[valid_rows] - 1) > 1e-4,
  na.rm = TRUE
)) {
  stop(
    "Some spectral compositions do not sum to 1."
  )
}

# Do not treat cells without valid pixels as valid compositions.

spectral_data <- spectral_data %>%
  dplyr::mutate(
    has_valid_spectral_data = valid_pixels > 0
  )

message("Spectral composition quality checks passed.")


# =============================================================================
# 7. ALIGN SPECTRAL DATA WITH THE SELECTED ATLAS GRID
# =============================================================================

message("Aligning Landsat data with the selected atlas grid...")

# Load grid after applying the 80% border-area threshold.
grid_10km <- readRDS(
  file.path(dir_grid_processed, "grid_10km.rds")
)

grid_sites <- as.character(grid_10km$siteID)

# Check that all selected grid cells are present
# in the original Landsat dataset.

for (selected_period in c("P1", "P2")) {
  
  available_sites <- spectral_data %>%
    dplyr::filter(period == selected_period) %>%
    dplyr::pull(siteID)
  
  missing_sites <- setdiff(
    grid_sites,
    available_sites
  )
  
  message(
    selected_period,
    ": missing selected grid cells = ",
    length(missing_sites)
  )
  
  if (length(missing_sites) > 0) {
    stop(
      "Missing Landsat data for selected atlas cells in ",
      selected_period
    )
  }
}

# Retain only cells belonging to the selected atlas grid.
spectral_data <- spectral_data %>%
  dplyr::filter(
    siteID %in% grid_sites
  )

# Check number of rows.
message(
  "Spectral composition rows after grid selection: ",
  nrow(spectral_data)
)

# Check that each period has exactly one row per grid cell.
period_counts <- spectral_data %>%
  dplyr::count(period)

print(period_counts)

if (
  any(period_counts$n != length(grid_sites))
) {
  stop(
    "Number of spectral records does not match the selected grid."
  )
}
# =============================================================================
# 8. SEPARATE P1 AND P2
# =============================================================================

spectral_composition_P1 <- spectral_data %>%
  dplyr::filter(period == "P1") %>%
  dplyr::arrange(siteID)

spectral_composition_P2 <- spectral_data %>%
  dplyr::filter(period == "P2") %>%
  dplyr::arrange(siteID)


# =============================================================================
# 9. COVERAGE SUMMARY
# =============================================================================

spectral_summary <- spectral_data %>%
  dplyr::group_by(period) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_valid_cells = sum(
      has_valid_spectral_data,
      na.rm = TRUE
    ),
    mean_valid_fraction = mean(
      valid_fraction,
      na.rm = TRUE
    ),
    median_valid_fraction = median(
      valid_fraction,
      na.rm = TRUE
    ),
    n_below_50_percent = sum(
      valid_fraction < 0.50,
      na.rm = TRUE
    ),
    n_below_80_percent = sum(
      valid_fraction < 0.80,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(spectral_summary)


# =============================================================================
# 10. SAVE PROCESSED DATA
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
# 11. FINAL MESSAGE
# =============================================================================

message("--------------------------------------------------")
message("LANDSAT DATA PREPARATION COMPLETED")
message("--------------------------------------------------")

message(
  "P1 rows: ",
  nrow(spectral_composition_P1)
)

message(
  "P2 rows: ",
  nrow(spectral_composition_P2)
)

message(
  "Spectral classes: ",
  length(spectral_cols)
)

message("Processed Landsat composition data saved successfully.")