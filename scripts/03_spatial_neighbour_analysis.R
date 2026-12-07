
# =============================================================================
# 03_spatial_neighbour_analysis.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
#
# Purpose:
# Analyse bird community turnover among neighbouring Czech atlas cells
# using the updated Zenodo bird atlas and grid.
#
# Source:
# https://zenodo.org/records/22958308
#
# Period:
# P2 = 2014-2017
#
# Predictors:
# - CORINE 2018 land-cover dissimilarity
# - Landsat multispectral composition dissimilarity
#
# Methods:
# - Queen contiguity
# - Binary Jaccard dissimilarity
# - Bray-Curtis dissimilarity
# - Linear models
# - Variance partitioning using adjusted R-squared
#
# Outputs are saved in the Zenodo-specific directories.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting Zenodo neighbour-cell beta-diversity analysis...")


# =============================================================================
# 1. LOAD PROCESSED DATA
# =============================================================================

grid <- readRDS(
  file.path(dir_grid_processed, "grid_10km.rds")
)

bird <- readRDS(
  file.path(dir_bird_processed, "bird_pa_P2.rds")
)

corine <- readRDS(
  file.path(dir_corine_processed, "corine_composition_P2.rds")
)

spectral <- readRDS(
  file.path(dir_spectral_processed, "spectral_composition_P2.rds")
)


# =============================================================================
# 2. STANDARDISE SITE IDENTIFIERS
# =============================================================================

# All datasets use Zenodo verbatimSiteID as siteID.

grid <- grid %>%
  dplyr::mutate(siteID = as.character(siteID))

bird <- bird %>%
  dplyr::mutate(siteID = as.character(siteID))

corine <- corine %>%
  dplyr::mutate(siteID = as.character(siteID))

spectral <- spectral %>%
  dplyr::mutate(siteID = as.character(siteID))


# Verify unique and valid site identifiers.

input_datasets <- list(
  grid = grid,
  bird = bird,
  corine = corine,
  spectral = spectral
)

for (dataset_name in names(input_datasets)) {
  
  ids <- input_datasets[[dataset_name]]$siteID
  
  if (anyNA(ids) || anyDuplicated(ids) > 0) {
    stop(
      "Missing or duplicated siteID values in: ",
      dataset_name
    )
  }
}


# =============================================================================
# 3. IDENTIFY COMPOSITION COLUMNS
# =============================================================================

bird_cols <- setdiff(
  names(bird),
  "siteID"
)

corine_cols <- grep(
  "^corine_",
  names(corine),
  value = TRUE
)

spectral_cols <- sprintf(
  "spec_class_%02d",
  1:30
)

if (length(bird_cols) == 0) {
  stop("No bird species columns found.")
}

if (length(corine_cols) == 0) {
  stop("No CORINE composition columns found.")
}

if (!all(spectral_cols %in% names(spectral))) {
  stop("Missing Landsat spectral class columns.")
}

# Verify the Landsat quality-control variables.

required_spectral_metadata <- c(
  "siteID",
  "has_valid_spectral_data",
  "valid_pixels",
  "valid_fraction"
)

if (!all(required_spectral_metadata %in% names(spectral))) {
  stop("Missing required Landsat metadata.")
}


# =============================================================================
# 4. IDENTIFY CELLS WITH COMPLETE DATA
# =============================================================================

# Retain cells with valid spectral information.
# Cells with less than 80% coverage remain in the main analysis.

valid_spectral_sites <- spectral %>%
  dplyr::filter(
    !is.na(has_valid_spectral_data),
    has_valid_spectral_data == TRUE,
    !is.na(valid_pixels),
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

valid_sites <- Reduce(
  intersect,
  list(
    grid$siteID,
    bird$siteID,
    corine$siteID,
    valid_spectral_sites
  )
)

message(
  "Grid cells with complete input data: ",
  length(valid_sites)
)

if (length(valid_sites) < 3) {
  stop("Insufficient grid cells for analysis.")
}

if (length(valid_sites) != 557) {
  warning(
    "Expected 557 study cells, but found ",
    length(valid_sites),
    ". Check input datasets."
  )
}


# =============================================================================
# 5. PREPARE SPATIAL GRID
# =============================================================================

grid_valid <- grid %>%
  dplyr::filter(siteID %in% valid_sites) %>%
  dplyr::arrange(siteID) %>%
  sf::st_make_valid() %>%
  sf::st_transform(3035)

if (any(sf::st_is_empty(grid_valid))) {
  stop("Empty grid geometries detected.")
}

if (!all(sf::st_is_valid(grid_valid))) {
  stop("Invalid grid geometries detected.")
}



# =============================================================================
# 6. IDENTIFY NEIGHBOURING GRID CELLS
# =============================================================================

message("Identifying neighbouring Zenodo atlas cells...")

# Queen contiguity:
# Cells sharing a boundary or a corner are considered neighbours.
#
# st_touches() uses the actual Zenodo geometries.

neighbour_index <- sf::st_touches(grid_valid)

neighbour_counts <- lengths(neighbour_index)

message(
  "Cells with at least one neighbour: ",
  sum(neighbour_counts > 0)
)

message(
  "Cells without neighbours: ",
  sum(neighbour_counts == 0)
)

message(
  "Maximum neighbours per cell: ",
  max(neighbour_counts)
)

if (sum(neighbour_counts) == 0) {
  stop(
    "No neighbouring cells detected. ",
    "Check the Zenodo grid geometries."
  )
}

if (any(neighbour_counts == 0)) {
  warning(
    "Some cells have no neighbours and will not contribute ",
    "to the neighbour-cell models."
  )
}

# Convert neighbouring relationships into a table.

neighbour_list <- purrr::map_dfr(
  seq_along(neighbour_index),
  function(i) {
    
    neighbours <- neighbour_index[[i]]
    
    if (length(neighbours) == 0) {
      return(
        tibble::tibble(
          siteID = character(),
          neighbour_siteID = character()
        )
      )
    }
    
    tibble::tibble(
      siteID = grid_valid$siteID[i],
      neighbour_siteID = grid_valid$siteID[neighbours]
    )
  }
)


# =============================================================================
# 6.1 CHECK NEIGHBOUR RELATIONSHIP SYMMETRY
# =============================================================================

# If cell A is a neighbour of cell B,
# cell B must also be a neighbour of cell A.
#
# Use select() to swap the two identifiers safely.

reverse_pairs <- neighbour_list %>%
  dplyr::select(
    siteID = neighbour_siteID,
    neighbour_siteID = siteID
  )

# Identify any non-reciprocal relationships.

asymmetric_pairs <- dplyr::anti_join(
  neighbour_list,
  reverse_pairs,
  by = c("siteID", "neighbour_siteID")
)

message(
  "Asymmetric neighbour relationships: ",
  nrow(asymmetric_pairs)
)

if (nrow(asymmetric_pairs) > 0) {
  stop(
    "Asymmetric neighbour relationships detected. ",
    "Check the grid geometries and neighbour construction."
  )
}

message("Neighbour relationships are symmetric.")


# =============================================================================
# 6.2 SAVE NEIGHBOUR RELATIONSHIPS
# =============================================================================

saveRDS(
  neighbour_list,
  file.path(
    dir_model_data,
    "neighbour_list_P2.rds"
  )
)

message(
  "Directed neighbour relationships: ",
  nrow(neighbour_list)
)


# =============================================================================
# 7. PREPARE COMPOSITION MATRICES
# =============================================================================

site_order <- grid_valid$siteID

bird <- bird %>%
  dplyr::filter(siteID %in% site_order) %>%
  dplyr::arrange(match(siteID, site_order))

corine <- corine %>%
  dplyr::filter(siteID %in% site_order) %>%
  dplyr::arrange(match(siteID, site_order))

spectral <- spectral %>%
  dplyr::filter(siteID %in% site_order) %>%
  dplyr::arrange(match(siteID, site_order))

stopifnot(
  identical(bird$siteID, site_order),
  identical(corine$siteID, site_order),
  identical(spectral$siteID, site_order)
)

bird_matrix <- as.matrix(
  bird[, bird_cols, drop = FALSE]
)

corine_matrix <- as.matrix(
  corine[, corine_cols, drop = FALSE]
)

spectral_matrix <- as.matrix(
  spectral[, spectral_cols, drop = FALSE]
)

storage.mode(bird_matrix) <- "numeric"
storage.mode(corine_matrix) <- "numeric"
storage.mode(spectral_matrix) <- "numeric"

rownames(bird_matrix) <- site_order
rownames(corine_matrix) <- site_order
rownames(spectral_matrix) <- site_order


# =============================================================================
# 8. CHECK COMPOSITION MATRICES
# =============================================================================

if (
  any(!is.finite(bird_matrix)) ||
  any(!is.finite(corine_matrix)) ||
  any(!is.finite(spectral_matrix))
) {
  stop("Missing or non-finite composition values found.")
}

if (!all(bird_matrix %in% c(0, 1))) {
  stop("Bird matrix contains non-binary values.")
}

if (any(rowSums(bird_matrix) == 0)) {
  stop("Empty bird communities detected.")
}

if (any(corine_matrix < 0 | corine_matrix > 1)) {
  stop("Invalid CORINE proportions detected.")
}

if (any(spectral_matrix < 0 | spectral_matrix > 1)) {
  stop("Invalid Landsat proportions detected.")
}

if (any(abs(rowSums(corine_matrix) - 1) > 1e-4)) {
  stop("CORINE proportions do not sum to 1.")
}

if (any(abs(rowSums(spectral_matrix) - 1) > 1e-4)) {
  stop("Landsat proportions do not sum to 1.")
}

message("Composition matrix checks passed.")


# =============================================================================
# 9. CALCULATE DISSIMILARITY MATRICES
# =============================================================================

message("Calculating bird and environmental dissimilarities...")

# Bird beta diversity: binary Jaccard.

bird_dissim <- as.matrix(
  vegan::vegdist(
    bird_matrix,
    method = "jaccard",
    binary = TRUE
  )
)

# CORINE land-cover dissimilarity: Bray-Curtis.

corine_dissim <- as.matrix(
  vegan::vegdist(
    corine_matrix,
    method = "bray"
  )
)

# Landsat multispectral dissimilarity: Bray-Curtis.

spectral_dissim <- as.matrix(
  vegan::vegdist(
    spectral_matrix,
    method = "bray"
  )
)


# =============================================================================
# 10. EXTRACT NEIGHBOUR-PAIR DISSIMILARITIES
# =============================================================================

i <- match(
  neighbour_list$siteID,
  site_order
)

j <- match(
  neighbour_list$neighbour_siteID,
  site_order
)

if (anyNA(i) || anyNA(j)) {
  stop("Neighbour identifiers do not match matrix rows.")
}

neighbour_pair_metrics <- neighbour_list %>%
  dplyr::mutate(
    jaccard_birds = bird_dissim[cbind(i, j)],
    bc_corine = corine_dissim[cbind(i, j)],
    spectral_dissim = spectral_dissim[cbind(i, j)]
  )

metric_cols <- c(
  "jaccard_birds",
  "bc_corine",
  "spectral_dissim"
)

if (
  any(!is.finite(as.matrix(
    neighbour_pair_metrics[, metric_cols]
  )))
) {
  stop("Invalid neighbour-pair dissimilarities.")
}

saveRDS(
  neighbour_pair_metrics,
  file.path(dir_model_data, "neighbour_pair_metrics_P2.rds")
)


# =============================================================================
# 11. CALCULATE MEAN DISSIMILARITY PER FOCAL CELL
# =============================================================================

neighbour_grid_metrics <- neighbour_pair_metrics %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(
    n_neighbours = dplyr::n(),
    mean_jaccard_birds = mean(jaccard_birds),
    mean_bc_corine = mean(bc_corine),
    mean_spectral_dissim = mean(spectral_dissim),
    .groups = "drop"
  )

neighbour_model_data <- grid_valid %>%
  dplyr::left_join(
    neighbour_grid_metrics,
    by = "siteID"
  ) %>%
  dplyr::left_join(
    spectral %>%
      dplyr::select(
        siteID,
        valid_pixels,
        valid_fraction
      ),
    by = "siteID"
  ) %>%
  dplyr::filter(
    !is.na(n_neighbours),
    n_neighbours > 0,
    !is.na(mean_jaccard_birds),
    !is.na(mean_bc_corine),
    !is.na(mean_spectral_dissim)
  )

neighbour_model_df <- neighbour_model_data %>%
  sf::st_drop_geometry()


# =============================================================================
# 12. SAVE MODEL-READY DATA
# =============================================================================

saveRDS(
  neighbour_grid_metrics,
  file.path(dir_model_data, "neighbour_grid_metrics_P2.rds")
)

saveRDS(
  neighbour_model_data,
  file.path(dir_model_data, "neighbour_model_data_P2.rds")
)

saveRDS(
  neighbour_model_df,
  file.path(dir_model_data, "neighbour_model_df_P2.rds")
)


# =============================================================================
# 13. FIT LINEAR MODELS
# =============================================================================

message("Fitting neighbour-cell linear models...")

# Full model.

model_full <- lm(
  mean_jaccard_birds ~
    mean_bc_corine +
    mean_spectral_dissim,
  data = neighbour_model_df
)

# CORINE-only model.

model_corine <- lm(
  mean_jaccard_birds ~ mean_bc_corine,
  data = neighbour_model_df
)

# Multispectral-only model.

model_spectral <- lm(
  mean_jaccard_birds ~ mean_spectral_dissim,
  data = neighbour_model_df
)


# =============================================================================
# 14. EXTRACT MODEL RESULTS
# =============================================================================

get_adj_r2 <- function(model) {
  summary(model)$adj.r.squared
}

r2_full <- get_adj_r2(model_full)
r2_corine <- get_adj_r2(model_corine)
r2_spectral <- get_adj_r2(model_spectral)

model_summary <- tibble::tibble(
  model = c(
    "CORINE",
    "Multispectral",
    "Full"
  ),
  n_cells = nrow(neighbour_model_df),
  r2 = c(
    summary(model_corine)$r.squared,
    summary(model_spectral)$r.squared,
    summary(model_full)$r.squared
  ),
  adjusted_r2 = c(
    r2_corine,
    r2_spectral,
    r2_full
  )
)

print(model_summary)


# =============================================================================
# 15. VARIANCE PARTITIONING
# =============================================================================

# Two-predictor variance partitioning using adjusted R-squared.

unique_corine <- r2_full - r2_spectral

unique_spectral <- r2_full - r2_corine

shared <- r2_corine + r2_spectral - r2_full

unexplained <- 1 - r2_full

varpart_neighbour <- tibble::tibble(
  component = c(
    "Unique CORINE",
    "Unique multispectral",
    "Shared",
    "Unexplained"
  ),
  fraction = c(
    unique_corine,
    unique_spectral,
    shared,
    unexplained
  ),
  percent = 100 * fraction
)

# Negative adjusted fractions are retained,
# rather than automatically truncated to zero.

print(varpart_neighbour)


# =============================================================================
# 16. SAVE MODELS AND RESULTS
# =============================================================================

model_dir <- file.path(
  dir_output,
  "models"
)

varpart_dir <- file.path(
  dir_output,
  "variance_partitioning"
)

model_summary_dir <- file.path(
  dir_tables,
  "model_summaries"
)

varpart_table_dir <- file.path(
  dir_tables,
  "variance_partitioning"
)

# Create all required directories.

for (folder in c(
  model_dir,
  varpart_dir,
  model_summary_dir,
  varpart_table_dir
)) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

saveRDS(
  list(
    full = model_full,
    corine = model_corine,
    spectral = model_spectral
  ),
  file.path(
    model_dir,
    "neighbour_lm_models_P2.rds"
  )
)

saveRDS(
  varpart_neighbour,
  file.path(
    varpart_dir,
    "neighbour_variance_partitioning_P2.rds"
  )
)

readr::write_csv(
  model_summary,
  file.path(
    model_summary_dir,
    "neighbour_lm_model_summary_P2.csv"
  )
)

readr::write_csv(
  varpart_neighbour,
  file.path(
    varpart_table_dir,
    "neighbour_variance_partitioning_P2.csv"
  )
)


# =============================================================================
# 17. FINAL QUALITY CONTROL
# =============================================================================

if (
  abs(sum(varpart_neighbour$fraction) - 1) > 1e-8
) {
  stop("Variance partitioning fractions do not sum to 1.")
}

neighbour_summary <- neighbour_model_df %>%
  dplyr::summarise(
    n_focal_cells = dplyr::n(),
    min_neighbours = min(n_neighbours),
    median_neighbours = median(n_neighbours),
    max_neighbours = max(n_neighbours),
    mean_bird_jaccard = mean(mean_jaccard_birds),
    mean_corine_bc = mean(mean_bc_corine),
    mean_spectral_dissim = mean(mean_spectral_dissim)
  )

print(neighbour_summary)

message("--------------------------------------------------")
message("ZENODO NEIGHBOUR-CELL ANALYSIS COMPLETED")
message("--------------------------------------------------")

message(
  "Number of focal cells: ",
  nrow(neighbour_model_df)
)

message(
  "Full model adjusted R-squared: ",
  round(r2_full, 4)
)

message("Neighbour-cell results saved successfully.")
