# =============================================================================
# 02_prepare_processed_data.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
#
# Purpose:
# Prepare analysis-ready datasets from original input data.
#
# Part A: Atlas grid and bird community composition
# Part B: CORINE land-cover composition 
# Part C: Multispectral composition 
#
# Atlas periods:
# P1 = 1985–1989 (second breeding bird atlas)
# P2 = 2014–2017 (fourth breeding bird atlas)
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

# =============================================================================
# PART A — ATLAS GRID AND BIRD COMMUNITY DATA
# =============================================================================


# =============================================================================
# 1. LOAD AND PREPARE THE ATLAS GRID
# =============================================================================

message("Preparing the 10 x 10 km atlas grid...")

# Load the original atlas grid.
atlas_grid_raw <- sf::st_read(
  atlas_grid_path,
  layer = "all_scales_atlas_5",
  quiet = TRUE
)

# Keep 10 x 10 km atlas cells with at least 80% of their area within Czechia.

grid_10km <- atlas_grid_raw %>%
  dplyr::filter(
    scalingID == 1,
    croppedAreaPercent >= 0.80
  ) %>%
  dplyr::mutate(
    siteID = as.character(siteID)
  )

# Check that site identifiers are unique.
if (anyDuplicated(grid_10km$siteID) > 0) {
  stop("Duplicate siteID values found in the 10 km atlas grid.")
}

# Check for missing identifiers.
if (anyNA(grid_10km$siteID)) {
  stop("Missing siteID values found in the atlas grid.")
}

# Validate geometries and transform to an equal-area CRS.
grid_10km <- grid_10km %>%
  sf::st_make_valid() %>%
  sf::st_transform(3035)

# Check number of grid cells.
n_grid_cells <- nrow(grid_10km)

message("Atlas grid cells: ", n_grid_cells)

# Save processed grid.
saveRDS(
  grid_10km,
  file.path(dir_grid_processed, "grid_10km.rds")
)


# =============================================================================
# 2. LOAD ORIGINAL BIRD ATLAS DATA
# =============================================================================

message("Loading Czech breeding bird atlas data...")

bird_raw <- readr::read_csv(
  bird_atlas_path,
  show_col_types = FALSE
)

# Check required columns.
required_bird_columns <- c(
  "siteID",
  "scalingID",
  "samplingPeriodID",
  "scientificName",
  "taxonRank",
  "recordFilter",
  "breedingCategoryID",
  "startYear",
  "endYear"
)

missing_columns <- setdiff(
  required_bird_columns,
  names(bird_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required bird atlas columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# =============================================================================
# 3. SELECT THE TWO ATLAS PERIODS
# =============================================================================

# P1 corresponds to samplingPeriodID 2.
# P2 corresponds to samplingPeriodID 4.

bird_records_clean <- bird_raw %>%
  dplyr::filter(
    scalingID == 1,
    samplingPeriodID %in% c(2, 4),
    taxonRank == "species"
  ) %>%
  dplyr::filter(
    !is.na(siteID),
    !is.na(scientificName),
    !is.na(startYear),
    !is.na(endYear)
  ) %>%
  dplyr::mutate(
    siteID = as.character(siteID),
    scientificName = trimws(scientificName),
    period = dplyr::case_when(
      samplingPeriodID == 2 ~ "P1",
      samplingPeriodID == 4 ~ "P2"
    )
  ) %>%
  dplyr::filter(
    scientificName != "",
    siteID %in% grid_10km$siteID
  ) %>%
  dplyr::distinct(
    siteID,
    period,
    scientificName,
    .keep_all = TRUE
  )

# Check that period identifiers match the expected years.
unexpected_periods <- bird_records_clean %>%
  dplyr::filter(
    (period == "P1" &
       (startYear != 1985 | endYear != 1989)) |
      (period == "P2" &
         (startYear != 2014 | endYear != 2017))
  )

if (nrow(unexpected_periods) > 0) {
  stop("Some bird records have unexpected atlas-period years.")
}

# Save cleaned records.
saveRDS(
  bird_records_clean,
  file.path(
    dir_bird_processed,
    "bird_records_clean.rds"
  )
)


# =============================================================================
# 4. CHECK BIRD RECORDS BY PERIOD
# =============================================================================

bird_period_summary <- bird_records_clean %>%
  dplyr::group_by(period) %>%
  dplyr::summarise(
    n_cells = dplyr::n_distinct(siteID),
    n_species = dplyr::n_distinct(scientificName),
    n_cell_species_records = dplyr::n(),
    .groups = "drop"
  )

print(bird_period_summary)


# =============================================================================
# 5. CREATE BIRD PRESENCE–ABSENCE MATRICES
# =============================================================================

message("Creating bird presence-absence matrices...")

# Use the same species columns in both periods (important for temporal Jaccard).

all_species <- sort(
  unique(bird_records_clean$scientificName)
)

if (length(all_species) == 0) {
  stop("No bird species found after filtering.")
}

make_bird_pa <- function(data, selected_period, species_names) {
  
  # Retain cells with atlas records in the selected period.
  # A cell without records is not automatically treated as a cell with zero species.
  
  period_records <- data %>%
    dplyr::filter(period == selected_period)
  
  if (nrow(period_records) == 0) {
    stop("No bird records found for ", selected_period)
  }
  
  period_sites <- sort(unique(period_records$siteID))
  
  # Create presence-absence matrix.
  pa <- period_records %>%
    dplyr::distinct(siteID, scientificName) %>%
    dplyr::mutate(
      presence = 1L,
      scientificName = factor(
        scientificName,
        levels = species_names
      )
    ) %>%
    tidyr::pivot_wider(
      id_cols = siteID,
      names_from = scientificName,
      values_from = presence,
      values_fill = 0L,
      names_expand = TRUE
    )
  
  # Keep a consistent cell order.
  pa <- pa %>%
    dplyr::filter(siteID %in% period_sites) %>%
    dplyr::arrange(siteID) %>%
    dplyr::select(
      siteID,
      dplyr::all_of(species_names)
    )
  
  # Ensure that all species columns contain 0 or 1.
  species_matrix <- as.matrix(
    pa[, species_names, drop = FALSE]
  )
  
  if (!all(species_matrix %in% c(0, 1))) {
    stop("Presence-absence matrix contains values other than 0 and 1.")
  }
  
  return(pa)
}


# =============================================================================
# 6. CREATE P1 AND P2 MATRICES
# =============================================================================

bird_pa_P1 <- make_bird_pa(
  data = bird_records_clean,
  selected_period = "P1",
  species_names = all_species
)

bird_pa_P2 <- make_bird_pa(
  data = bird_records_clean,
  selected_period = "P2",
  species_names = all_species
)

# Verify identical species columns.
if (!identical(names(bird_pa_P1), names(bird_pa_P2))) {
  stop("P1 and P2 presence-absence matrices have different columns.")
}

# Verify unique cell identifiers.
stopifnot(
  anyDuplicated(bird_pa_P1$siteID) == 0,
  anyDuplicated(bird_pa_P2$siteID) == 0
)

# Verify that all retained grid cells have bird records in both periods

grid_ids <- as.character(grid_10km$siteID)

missing_P1 <- setdiff(grid_ids, bird_pa_P1$siteID)
missing_P2 <- setdiff(grid_ids, bird_pa_P2$siteID)

if (length(missing_P1) > 0 || length(missing_P2) > 0) {
  stop(
    "Some retained grid cells lack bird records in P1 or P2."
  )
}

message("All retained grid cells have bird records in both periods.")

# =============================================================================
# 7. SAVE BIRD PRESENCE–ABSENCE MATRICES
# =============================================================================

saveRDS(
  bird_pa_P1,
  file.path(
    dir_bird_processed,
    "bird_pa_P1.rds"
  )
)

saveRDS(
  bird_pa_P2,
  file.path(
    dir_bird_processed,
    "bird_pa_P2.rds"
  )
)


# =============================================================================
# 8. CREATE SUMMARY
# =============================================================================

bird_summary <- tibble::tibble(
  period = c("P1", "P2"),
  years = c("1985-1989", "2014-2017"),
  n_cells = c(
    nrow(bird_pa_P1),
    nrow(bird_pa_P2)
  ),
  n_species_columns = c(
    ncol(bird_pa_P1) - 1,
    ncol(bird_pa_P2) - 1
  ),
  mean_richness = c(
    mean(rowSums(bird_pa_P1[, -1, drop = FALSE])),
    mean(rowSums(bird_pa_P2[, -1, drop = FALSE]))
  )
)

print(bird_summary)

readr::write_csv(
  bird_summary,
  file.path(
    dir_tables,
    "bird_data_summary.csv"
  )
)


# =============================================================================
# 9. FINAL CHECKS
# =============================================================================

message("--------------------------------------------------")
message("PART A COMPLETED")
message("--------------------------------------------------")

message("Grid cells: ", nrow(grid_10km))
message("Species across both periods: ", length(all_species))
message("P1 cells with bird records: ", nrow(bird_pa_P1))
message("P2 cells with bird records: ", nrow(bird_pa_P2))

message("Bird community datasets saved successfully.")

# =============================================================================
# PART B — CORINE LAND-COVER COMPOSITION
#
# Purpose:
# Calculate proportional land-cover composition within each
# 10 x 10 km atlas grid cell.
#
# Periods:
# P1 = CORINE Land Cover 1990
# P2 = CORINE Land Cover 2018
#
# Method:
# Area-weighted extraction of categorical raster classes.
# =============================================================================


# =============================================================================
# 10. CHECK REQUIRED PACKAGES
# =============================================================================

if (!requireNamespace("exactextractr", quietly = TRUE)) {
  stop(
    "Package 'exactextractr' is required. ",
    "Install it with install.packages('exactextractr')."
  )
}

message("Preparing CORINE land-cover composition...")


# =============================================================================
# 11. CHECK CORINE INPUT FILES
# =============================================================================

corine_paths <- list(
  P1 = corine_p1_path,
  P2 = corine_p2_path
)

missing_corine <- unlist(corine_paths)[
  !file.exists(unlist(corine_paths))
]

if (length(missing_corine) > 0) {
  stop(
    "Missing CORINE raster files:\n",
    paste(missing_corine, collapse = "\n")
  )
}


# =============================================================================
# 12. FUNCTION: EXTRACT CORINE CLASS PROPORTIONS
# =============================================================================

make_corine_composition <- function(
    raster_path,
    grid_sf,
    period_label
) {
  
  message("Processing CORINE composition for ", period_label)
  
  # ---------------------------------------------------------------------------
  # 12.1 Load categorical CORINE raster
  # ---------------------------------------------------------------------------
  
  corine_raster <- terra::rast(raster_path)
  
  if (terra::nlyr(corine_raster) != 1) {
    stop("Expected a single-layer CORINE raster.")
  }
  
  names(corine_raster) <- "clc"
  
  # ---------------------------------------------------------------------------
  # 12.2 Transform grid to raster CRS
  # ---------------------------------------------------------------------------
  
  grid_extract <- sf::st_transform(
    grid_sf,
    terra::crs(corine_raster)
  )
  
  # ---------------------------------------------------------------------------
  # 12.3 Extract raster values and pixel coverage fractions
  # ---------------------------------------------------------------------------
  
  extracted <- exactextractr::exact_extract(
    corine_raster,
    grid_extract,
    progress = TRUE
  )
  
  # ---------------------------------------------------------------------------
  # 12.4 Calculate covered area for each CORINE class
  # ---------------------------------------------------------------------------
  
  corine_long <- purrr::map2_dfr(
    extracted,
    grid_extract$siteID,
    function(pixel_data, site_id) {
      
      if (is.null(pixel_data) || nrow(pixel_data) == 0) {
        return(tibble::tibble())
      }
      
      pixel_data %>%
        tibble::as_tibble() %>%
        dplyr::rename(
          clc = dplyr::any_of("value")
        ) %>%
        dplyr::filter(
          !is.na(clc),
          !is.na(coverage_fraction),
          coverage_fraction > 0
        ) %>%
        dplyr::group_by(clc) %>%
        dplyr::summarise(
          covered_area = sum(
            coverage_fraction,
            na.rm = TRUE
          ),
          .groups = "drop"
        ) %>%
        dplyr::mutate(
          siteID = as.character(site_id),
          period = period_label
        )
    }
  )
  
  if (nrow(corine_long) == 0) {
    stop("No valid CORINE pixels found for ", period_label)
  }
  
  # ---------------------------------------------------------------------------
  # 12.5 Convert class frequencies into proportions
  # ---------------------------------------------------------------------------
  
  corine_long <- corine_long %>%
    dplyr::group_by(siteID, period) %>%
    dplyr::mutate(
      total_covered_area = sum(covered_area),
      proportion = covered_area / total_covered_area
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      corine_class = paste0(
        "corine_",
        as.integer(clc)
      )
    ) %>%
    dplyr::select(
      siteID,
      period,
      corine_class,
      proportion
    )
  
  # ---------------------------------------------------------------------------
  # 12.6 Create wide composition table
  # ---------------------------------------------------------------------------
  
  corine_wide <- corine_long %>%
    dplyr::select(
      siteID,
      corine_class,
      proportion
    ) %>%
    tidyr::pivot_wider(
      names_from = corine_class,
      values_from = proportion,
      values_fill = 0
    ) %>%
    dplyr::arrange(siteID)
  
  # ---------------------------------------------------------------------------
  # 12.7 Return both long and wide tables
  # ---------------------------------------------------------------------------
  
  return(
    list(
      long = corine_long,
      wide = corine_wide
    )
  )
}


# =============================================================================
# 13. CALCULATE CORINE COMPOSITION FOR P1 AND P2
# =============================================================================

corine_P1 <- make_corine_composition(
  raster_path = corine_paths$P1,
  grid_sf = grid_10km,
  period_label = "P1"
)

corine_P2 <- make_corine_composition(
  raster_path = corine_paths$P2,
  grid_sf = grid_10km,
  period_label = "P2"
)


# =============================================================================
# 14. ALIGN CORINE CLASSES BETWEEN PERIODS
# =============================================================================

# Both periods must contain the same CORINE class columns for spatial and temporal dissimilarity calculations.

all_corine_classes <- sort(
  union(
    setdiff(names(corine_P1$wide), "siteID"),
    setdiff(names(corine_P2$wide), "siteID")
  )
)

align_corine_classes <- function(data, class_names) {
  
  missing_classes <- setdiff(
    class_names,
    names(data)
  )
  
  for (class_name in missing_classes) {
    data[[class_name]] <- 0
  }
  
  data %>%
    dplyr::select(
      siteID,
      dplyr::all_of(class_names)
    ) %>%
    dplyr::arrange(siteID)
}

corine_composition_P1 <- align_corine_classes(
  corine_P1$wide,
  all_corine_classes
)

corine_composition_P2 <- align_corine_classes(
  corine_P2$wide,
  all_corine_classes
)


# =============================================================================
# 15. QUALITY CONTROL
# =============================================================================

# Check that both periods have identical columns.

if (!identical(
  names(corine_composition_P1),
  names(corine_composition_P2)
)) {
  stop("CORINE class columns differ between P1 and P2.")
}

# Check unique cell identifiers.

if (
  anyDuplicated(corine_composition_P1$siteID) > 0 ||
  anyDuplicated(corine_composition_P2$siteID) > 0
) {
  stop("Duplicate siteID values found in CORINE composition.")
}

# Calculate row sums.

corine_sums_P1 <- rowSums(
  corine_composition_P1[, -1, drop = FALSE]
)

corine_sums_P2 <- rowSums(
  corine_composition_P2[, -1, drop = FALSE]
)

# Check sums equal 1, allowing small numerical differences.

tolerance <- 1e-6

if (any(abs(corine_sums_P1 - 1) > tolerance)) {
  stop("Some P1 CORINE proportions do not sum to 1.")
}

if (any(abs(corine_sums_P2 - 1) > tolerance)) {
  stop("Some P2 CORINE proportions do not sum to 1.")
}

message("CORINE composition quality checks passed.")


# =============================================================================
# 16. SAVE PROCESSED CORINE DATA
# =============================================================================

saveRDS(
  corine_composition_P1,
  file.path(
    dir_corine_processed,
    "corine_composition_P1.rds"
  )
)

saveRDS(
  corine_composition_P2,
  file.path(
    dir_corine_processed,
    "corine_composition_P2.rds"
  )
)

# Save long-format data for checks

saveRDS(
  corine_P1$long,
  file.path(
    dir_corine_processed,
    "corine_composition_P1_long.rds"
  )
)

saveRDS(
  corine_P2$long,
  file.path(
    dir_corine_processed,
    "corine_composition_P2_long.rds"
  )
)


# =============================================================================
# 17. CREATE CORINE DATA SUMMARY
# =============================================================================

corine_summary <- tibble::tibble(
  period = c("P1", "P2"),
  corine_year = c(1990, 2018),
  n_cells = c(
    nrow(corine_composition_P1),
    nrow(corine_composition_P2)
  ),
  n_classes = c(
    length(all_corine_classes),
    length(all_corine_classes)
  ),
  min_class_sum = c(
    min(corine_sums_P1),
    min(corine_sums_P2)
  ),
  max_class_sum = c(
    max(corine_sums_P1),
    max(corine_sums_P2)
  )
)

print(corine_summary)

readr::write_csv(
  corine_summary,
  file.path(
    dir_tables,
    "corine_data_summary.csv"
  )
)


# =============================================================================
# 18. FINAL MESSAGE
# =============================================================================

message("--------------------------------------------------")
message("PART B COMPLETED")
message("--------------------------------------------------")

message(
  "P1 CORINE cells: ",
  nrow(corine_composition_P1)
)

message(
  "P2 CORINE cells: ",
  nrow(corine_composition_P2)
)

message(
  "CORINE classes: ",
  length(all_corine_classes)
)

message("CORINE composition datasets saved successfully.")