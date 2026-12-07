
# =============================================================================
# 02_prepare_processed_data.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
# Dataset: Czech breeding bird atlas, Zenodo record 22958308
#
# Purpose:
# Prepare analysis-ready data for the updated Zenodo workflow.
#
# Part A: Atlas grid and bird presence-absence matrices
# Part B: CORINE land-cover composition
#
# P1: Bird atlas 1985-1989; CORINE 1990
# P2: Bird atlas 2014-2017; CORINE 2018
#
# Landsat composition is prepared separately in:
# scripts/02_prepare_spectral_data.R
#
# Outputs are written only to Zenodo-specific directories.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

EXPECTED_TOTAL_CELLS <- 678L
EXPECTED_ANALYSIS_CELLS <- 557L
EXPECTED_SPECIES <- 228L
EXPECTED_CORINE_CLASSES <- 30L

message("==============================================")
message("PREPARING ZENODO BIRD AND CORINE DATA")
message("==============================================")


# =============================================================================
# PART A - ATLAS GRID AND BIRD COMMUNITY DATA
# =============================================================================


# =============================================================================
# 1. LOAD ZENODO ATLAS GRID
# =============================================================================

message("Loading Zenodo atlas grid...")

if (!file.exists(atlas_grid_path)) {
  stop("Atlas grid not found: ", atlas_grid_path)
}

available_layers <- sf::st_layers(
  atlas_grid_path
)$name

if (!(atlas_grid_layer %in% available_layers)) {
  stop(
    "Required grid layer not found: ",
    atlas_grid_layer
  )
}

atlas_grid_raw <- sf::st_read(
  atlas_grid_path,
  layer = atlas_grid_layer,
  quiet = TRUE
)

if (nrow(atlas_grid_raw) != EXPECTED_TOTAL_CELLS) {
  stop(
    "Expected ", EXPECTED_TOTAL_CELLS,
    " original grid cells; found ",
    nrow(atlas_grid_raw)
  )
}

required_grid_columns <- c(
  "verbatimSiteID",
  "croppedAreaProportion"
)

missing_grid_columns <- setdiff(
  required_grid_columns,
  names(atlas_grid_raw)
)

if (length(missing_grid_columns) > 0L) {
  stop(
    "Missing grid columns: ",
    paste(missing_grid_columns, collapse = ", ")
  )
}

if (is.na(sf::st_crs(atlas_grid_raw))) {
  stop("Zenodo atlas grid has no CRS.")
}

if (any(sf::st_is_empty(atlas_grid_raw))) {
  stop("Zenodo atlas grid contains empty geometries.")
}

if (
  anyNA(atlas_grid_raw$croppedAreaProportion) ||
  any(
    atlas_grid_raw$croppedAreaProportion < 0 |
    atlas_grid_raw$croppedAreaProportion > 1
  )
) {
  stop("Invalid croppedAreaProportion values.")
}


# =============================================================================
# 2. FILTER AND PREPARE THE ANALYTICAL GRID
# =============================================================================

# Retain cells with at least 80% of their area
# within Czechia.

grid_10km <- atlas_grid_raw %>%
  
  dplyr::filter(
    croppedAreaProportion >= 0.80
  ) %>%
  
  dplyr::mutate(
    siteID = trimws(
      as.character(verbatimSiteID)
    )
  )

if (
  anyNA(grid_10km$siteID) ||
  any(!nzchar(grid_10km$siteID)) ||
  anyDuplicated(grid_10km$siteID) > 0L
) {
  stop("Invalid or duplicated analytical grid siteIDs.")
}

if (nrow(grid_10km) != EXPECTED_ANALYSIS_CELLS) {
  stop(
    "Expected ", EXPECTED_ANALYSIS_CELLS,
    " retained grid cells; found ",
    nrow(grid_10km)
  )
}

grid_10km <- grid_10km %>%
  sf::st_make_valid() %>%
  sf::st_transform(3035)

if (any(sf::st_is_empty(grid_10km))) {
  stop("Invalid analytical grid geometries.")
}

message(
  "Original grid cells: ",
  nrow(atlas_grid_raw)
)

message(
  "Retained grid cells: ",
  nrow(grid_10km)
)

message(
  "Excluded grid cells: ",
  nrow(atlas_grid_raw) - nrow(grid_10km)
)

saveRDS(
  grid_10km,
  file.path(
    dir_grid_processed,
    "grid_10km.rds"
  )
)

grid_ids <- as.character(
  grid_10km$siteID
)


# =============================================================================
# 3. LOAD ZENODO BIRD RECORDS
# =============================================================================

message("Loading bird atlas records...")

bird_raw_P1 <- readr::read_csv(
  bird_records_p1_path,
  show_col_types = FALSE
) %>%
  dplyr::mutate(
    period = "P1"
  )

bird_raw_P2 <- readr::read_csv(
  bird_records_p2_path,
  show_col_types = FALSE
) %>%
  dplyr::mutate(
    period = "P2"
  )

bird_raw <- dplyr::bind_rows(
  bird_raw_P1,
  bird_raw_P2
)

required_bird_columns <- c(
  "verbatimSiteID",
  "gridID",
  "scientificName",
  "taxonRank",
  "recordFilter",
  "breedingCategory",
  "period"
)

missing_bird_columns <- setdiff(
  required_bird_columns,
  names(bird_raw)
)

if (length(missing_bird_columns) > 0L) {
  stop(
    "Missing bird record columns: ",
    paste(missing_bird_columns, collapse = ", ")
  )
}


# =============================================================================
# 4. FILTER BIRD RECORDS
# =============================================================================

# The same selection criteria are used for P1 and P2:
#
# - Zenodo gridID == 2
# - taxonRank == "species"
# - recordFilter == 1
# - breeding categories A, B and C
# - retained analytical grid cells
#
# Repeated records of the same species within the
# same cell and period are reduced to one presence.

bird_records_clean <- bird_raw %>%
  
  dplyr::filter(
    gridID == 2,
    taxonRank == "species",
    recordFilter == 1,
    breedingCategory %in% c("A", "B", "C"),
    !is.na(verbatimSiteID),
    !is.na(scientificName)
  ) %>%
  
  dplyr::mutate(
    siteID = trimws(
      as.character(verbatimSiteID)
    ),
    scientificName = trimws(
      as.character(scientificName)
    )
  ) %>%
  
  dplyr::filter(
    nzchar(siteID),
    nzchar(scientificName),
    siteID %in% grid_ids
  ) %>%
  
  dplyr::distinct(
    siteID,
    period,
    scientificName,
    .keep_all = TRUE
  )

if (!all(
  c("P1", "P2") %in% bird_records_clean$period
)) {
  stop("Missing bird records in P1 or P2.")
}

saveRDS(
  bird_records_clean,
  file.path(
    dir_bird_processed,
    "bird_records_clean.rds"
  )
)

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
# 5. SHARED SPECIES LIST
# =============================================================================

# Both period matrices must use exactly the same
# species columns, including species absent in
# one period but present in the other.

all_species <- sort(
  unique(
    bird_records_clean$scientificName
  )
)

if (length(all_species) != EXPECTED_SPECIES) {
  stop(
    "Expected ", EXPECTED_SPECIES,
    " species across P1 and P2; found ",
    length(all_species),
    ". Check bird record filtering."
  )
}


# =============================================================================
# 6. CREATE PRESENCE-ABSENCE MATRICES
# =============================================================================

make_bird_pa <- function(
    data,
    selected_period,
    species_names,
    expected_site_ids
) {
  
  period_records <- data %>%
    dplyr::filter(
      period == selected_period
    )
  
  if (nrow(period_records) == 0L) {
    stop("No bird records for ", selected_period)
  }
  
  observed_ids <- unique(
    period_records$siteID
  )
  
  missing_ids <- setdiff(
    expected_site_ids,
    observed_ids
  )
  
  if (length(missing_ids) > 0L) {
    stop(
      selected_period,
      " lacks bird records for ",
      length(missing_ids),
      " retained grid cells."
    )
  }
  
  # Only cells with actual records are used.
  # Missing cells are not treated as zero-richness sites.
  
  pa <- period_records %>%
    
    dplyr::distinct(
      siteID,
      scientificName
    ) %>%
    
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
    ) %>%
    
    dplyr::arrange(siteID) %>%
    
    dplyr::select(
      siteID,
      dplyr::all_of(species_names)
    )
  
  if (
    nrow(pa) != length(expected_site_ids) ||
    !setequal(pa$siteID, expected_site_ids)
  ) {
    stop(
      "Unexpected siteIDs in ",
      selected_period,
      " presence-absence matrix."
    )
  }
  
  species_matrix <- as.matrix(
    pa[, species_names, drop = FALSE]
  )
  
  if (
    anyNA(species_matrix) ||
    !all(species_matrix %in% c(0, 1))
  ) {
    stop(
      "Invalid presence-absence values in ",
      selected_period
    )
  }
  
  pa
}


bird_pa_P1 <- make_bird_pa(
  data = bird_records_clean,
  selected_period = "P1",
  species_names = all_species,
  expected_site_ids = grid_ids
)

bird_pa_P2 <- make_bird_pa(
  data = bird_records_clean,
  selected_period = "P2",
  species_names = all_species,
  expected_site_ids = grid_ids
)

if (
  !identical(
    names(bird_pa_P1),
    names(bird_pa_P2)
  ) ||
  !identical(
    bird_pa_P1$siteID,
    bird_pa_P2$siteID
  )
) {
  stop(
    "P1 and P2 bird matrices are not aligned."
  )
}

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
# 7. BIRD DATA SUMMARY
# =============================================================================

bird_summary <- tibble::tibble(
  period = c("P1", "P2"),
  
  years = c(
    "1985-1989",
    "2014-2017"
  ),
  
  n_cells = c(
    nrow(bird_pa_P1),
    nrow(bird_pa_P2)
  ),
  
  n_species_columns = c(
    ncol(bird_pa_P1) - 1L,
    ncol(bird_pa_P2) - 1L
  ),
  
  mean_richness = c(
    mean(
      rowSums(
        bird_pa_P1[, -1, drop = FALSE]
      )
    ),
    mean(
      rowSums(
        bird_pa_P2[, -1, drop = FALSE]
      )
    )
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

message("Part A completed: bird community data.")


# =============================================================================
# PART B - CORINE LAND-COVER COMPOSITION
# =============================================================================


# =============================================================================
# 8. CHECK CORINE INPUTS
# =============================================================================

message("Preparing CORINE compositions...")

corine_paths <- list(
  P1 = corine_p1_path,
  P2 = corine_p2_path
)

missing_corine <- unlist(
  corine_paths
)[
  !file.exists(
    unlist(corine_paths)
  )
]

if (length(missing_corine) > 0L) {
  stop(
    "Missing CORINE raster files:\n",
    paste(missing_corine, collapse = "\n")
  )
}


# =============================================================================
# 9. EXTRACT CORINE CLASS PROPORTIONS
# =============================================================================

make_corine_composition <- function(
    raster_path,
    grid_sf,
    period_label
) {
  
  message(
    "Extracting CORINE composition: ",
    period_label
  )
  
  corine_raster <- terra::rast(
    raster_path
  )
  
  if (terra::nlyr(corine_raster) != 1L) {
    stop(
      "Expected a single-layer CORINE raster."
    )
  }
  
  names(corine_raster) <- "clc"
  
  grid_extract <- sf::st_transform(
    grid_sf,
    terra::crs(corine_raster)
  )
  
  # Area coverage is represented by fractional
  # raster-cell intersections, as in the
  # original processing workflow.
  
  extracted <- exactextractr::exact_extract(
    corine_raster,
    grid_extract,
    progress = TRUE
  )
  
  if (length(extracted) != nrow(grid_sf)) {
    stop(
      "CORINE extraction did not return ",
      "one result per grid cell."
    )
  }
  
  corine_long <- purrr::map2_dfr(
    extracted,
    grid_extract$siteID,
    
    function(pixel_data, site_id) {
      
      if (
        is.null(pixel_data) ||
        nrow(pixel_data) == 0L
      ) {
        return(tibble::tibble())
      }
      
      pixel_data <- tibble::as_tibble(
        pixel_data
      )
      
      # exactextractr returns the raster band under
      # its layer name ("clc"), along with
      # "coverage_fraction".
      #
      # The fallback handles installations that
      # return a generic "value" column.
      
      if (
        !("clc" %in% names(pixel_data)) &&
        "value" %in% names(pixel_data)
      ) {
        pixel_data <- dplyr::rename(
          pixel_data,
          clc = value
        )
      }
      
      if (!all(
        c("clc", "coverage_fraction") %in%
        names(pixel_data)
      )) {
        stop(
          "Unexpected CORINE extraction columns."
        )
      }
      
      pixel_data %>%
        
        dplyr::filter(
          !is.na(clc),
          !is.na(coverage_fraction),
          coverage_fraction > 0
        ) %>%
        
        dplyr::group_by(clc) %>%
        
        dplyr::summarise(
          covered_area = sum(
            coverage_fraction
          ),
          .groups = "drop"
        ) %>%
        
        dplyr::mutate(
          siteID = as.character(site_id),
          period = period_label
        )
    }
  )
  
  if (nrow(corine_long) == 0L) {
    stop(
      "No valid CORINE data for ",
      period_label
    )
  }
  
  # Verify that every retained cell has at least
  # one valid classified CORINE pixel.
  
  extracted_site_ids <- unique(
    corine_long$siteID
  )
  
  missing_sites <- setdiff(
    as.character(grid_sf$siteID),
    extracted_site_ids
  )
  
  if (length(missing_sites) > 0L) {
    stop(
      "CORINE ", period_label,
      ": no valid raster values for ",
      length(missing_sites),
      " retained cells."
    )
  }
  
  if (
    any(!is.finite(corine_long$covered_area)) ||
    any(corine_long$covered_area <= 0)
  ) {
    stop("Invalid CORINE extraction weights.")
  }
  
  corine_long <- corine_long %>%
    
    dplyr::group_by(
      siteID,
      period
    ) %>%
    
    dplyr::mutate(
      total_covered_area = sum(
        covered_area
      ),
      
      proportion =
        covered_area / total_covered_area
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
  
  list(
    long = corine_long,
    wide = corine_wide
  )
}


# =============================================================================
# 10. PROCESS BOTH CORINE PERIODS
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
# 11. ALIGN CLASS COLUMNS BETWEEN PERIODS
# =============================================================================

all_corine_classes <- sort(
  union(
    setdiff(
      names(corine_P1$wide),
      "siteID"
    ),
    setdiff(
      names(corine_P2$wide),
      "siteID"
    )
  )
)

if (
  length(all_corine_classes) !=
  EXPECTED_CORINE_CLASSES
) {
  stop(
    "Expected ", EXPECTED_CORINE_CLASSES,
    " CORINE classes; found ",
    length(all_corine_classes)
  )
}

align_corine_classes <- function(
    data,
    class_names,
    expected_site_ids
) {
  
  missing_classes <- setdiff(
    class_names,
    names(data)
  )
  
  for (class_name in missing_classes) {
    data[[class_name]] <- 0
  }
  
  data <- data %>%
    dplyr::select(
      siteID,
      dplyr::all_of(class_names)
    ) %>%
    dplyr::arrange(siteID)
  
  if (
    nrow(data) != length(expected_site_ids) ||
    !setequal(data$siteID, expected_site_ids) ||
    anyDuplicated(data$siteID) > 0L
  ) {
    stop(
      "CORINE siteID mismatch after alignment."
    )
  }
  
  data
}


corine_composition_P1 <- align_corine_classes(
  corine_P1$wide,
  all_corine_classes,
  grid_ids
)

corine_composition_P2 <- align_corine_classes(
  corine_P2$wide,
  all_corine_classes,
  grid_ids
)


# =============================================================================
# 12. CORINE QUALITY CHECKS
# =============================================================================

if (!identical(
  names(corine_composition_P1),
  names(corine_composition_P2)
)) {
  stop(
    "CORINE class columns differ between periods."
  )
}

if (!identical(
  corine_composition_P1$siteID,
  corine_composition_P2$siteID
)) {
  stop(
    "CORINE cell order differs between periods."
  )
}

check_corine_sums <- function(
    data,
    period_label
) {
  
  values <- as.matrix(
    data[, -1, drop = FALSE]
  )
  
  if (
    any(!is.finite(values)) ||
    any(values < 0) ||
    any(values > 1)
  ) {
    stop(
      "Invalid CORINE proportions: ",
      period_label
    )
  }
  
  sums <- rowSums(values)
  
  if (any(abs(sums - 1) > 1e-6)) {
    stop(
      "CORINE proportions do not sum to 1: ",
      period_label
    )
  }
  
  sums
}

corine_sums_P1 <- check_corine_sums(
  corine_composition_P1,
  "P1"
)

corine_sums_P2 <- check_corine_sums(
  corine_composition_P2,
  "P2"
)

message("CORINE quality checks passed.")


# =============================================================================
# 13. SAVE CORINE COMPOSITIONS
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
# 14. CORINE SUMMARY TABLE
# =============================================================================

corine_summary <- tibble::tibble(
  period = c("P1", "P2"),
  
  corine_year = c(
    1990L,
    2018L
  ),
  
  n_cells = c(
    nrow(corine_composition_P1),
    nrow(corine_composition_P2)
  ),
  
  n_classes = rep(
    length(all_corine_classes),
    2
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
# 15. FINAL CHECKS
# =============================================================================

stopifnot(
  nrow(grid_10km) ==
    EXPECTED_ANALYSIS_CELLS,
  
  nrow(bird_pa_P1) ==
    EXPECTED_ANALYSIS_CELLS,
  
  nrow(bird_pa_P2) ==
    EXPECTED_ANALYSIS_CELLS,
  
  nrow(corine_composition_P1) ==
    EXPECTED_ANALYSIS_CELLS,
  
  nrow(corine_composition_P2) ==
    EXPECTED_ANALYSIS_CELLS,
  
  length(all_species) ==
    EXPECTED_SPECIES,
  
  length(all_corine_classes) ==
    EXPECTED_CORINE_CLASSES
)

message("==============================================")
message("ZENODO BIRD AND CORINE DATA COMPLETED")
message("==============================================")

message(
  "Grid cells: ",
  EXPECTED_ANALYSIS_CELLS
)

message(
  "Bird species: ",
  length(all_species)
)

message(
  "CORINE classes: ",
  length(all_corine_classes)
)

message("Bird P1 and P2 matrices saved.")
message("CORINE P1 and P2 compositions saved.")
message("Original project outputs unchanged.")
