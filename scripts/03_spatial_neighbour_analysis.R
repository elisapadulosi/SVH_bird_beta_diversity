# =============================================================================
# 03_spatial_neighbour_analysis.R
#
# Purpose:
# Analyse spatial bird community dissimilarity among neighbouring
# 10 x 10 km atlas grid cells.
#
# Period:
# P2 = 2014–2017
#
# Predictors:
# - CORINE land-cover composition dissimilarity (CLC2018)
# - Landsat-derived multispectral composition dissimilarity
#
# Methods:
# - Queen contiguity
# - Jaccard dissimilarity
# - Bray-Curtis dissimilarity
# - Linear models
# - Variance partitioning using adjusted R-squared
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting neighbour-cell spatial beta-diversity analysis...")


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

grid <- grid %>%
  dplyr::mutate(siteID = as.character(siteID))

bird <- bird %>%
  dplyr::mutate(siteID = as.character(siteID))

corine <- corine %>%
  dplyr::mutate(siteID = as.character(siteID))

spectral <- spectral %>%
  dplyr::mutate(siteID = as.character(siteID))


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
  stop("Some multispectral class columns are missing.")
}


# =============================================================================
# 4. IDENTIFY CELLS WITH VALID DATA
# =============================================================================

# Spectral compositions must contain valid classified pixels.

valid_spectral_sites <- spectral %>%
  dplyr::filter(
    has_valid_spectral_data,
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

# Keep sites available in all datasets.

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
  stop("Insufficient grid cells with complete input data.")
}


# =============================================================================
# 5. PREPARE SPATIAL GRID
# =============================================================================

grid_valid <- grid %>%
  dplyr::filter(siteID %in% valid_sites) %>%
  dplyr::arrange(siteID)

# Use an equal-area projected CRS.

grid_valid <- sf::st_transform(
  grid_valid,
  3035
)

# Repair invalid geometries if necessary.

grid_valid <- sf::st_make_valid(
  grid_valid
)

# Check unique site identifiers.

if (anyDuplicated(grid_valid$siteID) > 0) {
  stop("Duplicate siteIDs found in spatial grid.")
}


# =============================================================================
# 6. IDENTIFY NEIGHBOURING GRID CELLS
# =============================================================================

message("Identifying neighbouring atlas cells...")

# Queen contiguity:
# Two cells are neighbours if their boundaries touch,
# including at a shared corner.

neighbour_index <- sf::st_touches(
  grid_valid
)

# Convert neighbour indices into a table.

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

# Save neighbour relationships.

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

# Match all composition matrices to the same site order.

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

# Verify identical row order.

stopifnot(
  identical(bird$siteID, site_order),
  identical(corine$siteID, site_order),
  identical(spectral$siteID, site_order)
)

# Convert compositions to matrices.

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

if (anyNA(bird_matrix) ||
    anyNA(corine_matrix) ||
    anyNA(spectral_matrix)) {
  stop("Missing values found in composition matrices.")
}

if (!all(bird_matrix %in% c(0, 1))) {
  stop("Bird matrix must contain presence-absence data.")
}

# Avoid undefined Jaccard dissimilarities for empty communities.

if (any(rowSums(bird_matrix) == 0)) {
  stop("Some bird communities contain no recorded species.")
}

# Environmental compositions must sum to 1.

if (any(abs(rowSums(corine_matrix) - 1) > 1e-4)) {
  stop("CORINE proportions do not sum to 1.")
}

if (any(abs(rowSums(spectral_matrix) - 1) > 1e-4)) {
  stop("Multispectral proportions do not sum to 1.")
}


# =============================================================================
# 9. CALCULATE DISSIMILARITY MATRICES
# =============================================================================

message("Calculating composition dissimilarities...")

# Bird presence-absence:
# Binary Jaccard dissimilarity.

bird_dissim <- as.matrix(
  vegan::vegdist(
    bird_matrix,
    method = "jaccard",
    binary = TRUE
  )
)

# CORINE:
# Bray-Curtis dissimilarity between class proportions.

corine_dissim <- as.matrix(
  vegan::vegdist(
    corine_matrix,
    method = "bray"
  )
)

# Multispectral:
# Bray-Curtis dissimilarity between class proportions.
#
# For two composition vectors summing to 1, Bray-Curtis equals:
# 1 - sum(min(p_i, p_j))

spectral_dissim <- as.matrix(
  vegan::vegdist(
    spectral_matrix,
    method = "bray"
  )
)


# =============================================================================
# 10. EXTRACT DISSIMILARITY FOR NEIGHBOUR PAIRS
# =============================================================================

# Match site IDs to matrix row indices.

i <- match(
  neighbour_list$siteID,
  site_order
)

j <- match(
  neighbour_list$neighbour_siteID,
  site_order
)

# Retrieve the dissimilarity corresponding to each neighbour pair.

neighbour_pair_metrics <- neighbour_list %>%
  dplyr::mutate(
    jaccard_birds = bird_dissim[cbind(i, j)],
    bc_corine = corine_dissim[cbind(i, j)],
    spectral_dissim = spectral_dissim[cbind(i, j)]
  )

# Verify calculated values.

if (anyNA(
  neighbour_pair_metrics[, c(
    "jaccard_birds",
    "bc_corine",
    "spectral_dissim"
  )]
)) {
  stop("Missing dissimilarity values found.")
}

# Save pair-level dissimilarities.

saveRDS(
  neighbour_pair_metrics,
  file.path(
    dir_model_data,
    "neighbour_pair_metrics_P2.rds"
  )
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

# Add spatial geometry and coverage information.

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
  )

# Cells without neighbours cannot contribute to the models.

neighbour_model_data <- neighbour_model_data %>%
  dplyr::filter(
    !is.na(n_neighbours),
    n_neighbours > 0,
    !is.na(mean_jaccard_birds),
    !is.na(mean_bc_corine),
    !is.na(mean_spectral_dissim)
  )

# Create non-spatial model table.

neighbour_model_df <- neighbour_model_data %>%
  sf::st_drop_geometry()


# =============================================================================
# 12. SAVE MODEL-READY DATA
# =============================================================================

saveRDS(
  neighbour_grid_metrics,
  file.path(
    dir_model_data,
    "neighbour_grid_metrics_P2.rds"
  )
)

saveRDS(
  neighbour_model_data,
  file.path(
    dir_model_data,
    "neighbour_model_data_P2.rds"
  )
)

saveRDS(
  neighbour_model_df,
  file.path(
    dir_model_data,
    "neighbour_model_df_P2.rds"
  )
)


# =============================================================================
# 13. FIT LINEAR MODELS
# =============================================================================

message("Fitting neighbour-cell linear models...")

# Full model: CORINE + multispectral dissimilarity.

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
#
# Unique CORINE:
# Full model - multispectral-only model
#
# Unique multispectral:
# Full model - CORINE-only model
#
# Shared:
# Full model - unique CORINE - unique multispectral
#
# Negative adjusted fractions are retained rather than
# automatically rounded to zero.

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

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  varpart_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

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
    dir_tables,
    "model_summaries",
    "neighbour_lm_model_summary_P2.csv"
  )
)

readr::write_csv(
  varpart_neighbour,
  file.path(
    dir_tables,
    "variance_partitioning",
    "neighbour_variance_partitioning_P2.csv"
  )
)


# =============================================================================
# 17. FINAL QUALITY CONTROL
# =============================================================================

# Verify that variance fractions sum to 1.

if (abs(sum(varpart_neighbour$fraction) - 1) > 1e-8) {
  stop("Variance partitioning fractions do not sum to 1.")
}

# Check number of neighbouring cells.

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
message("NEIGHBOUR-CELL ANALYSIS COMPLETED")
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
