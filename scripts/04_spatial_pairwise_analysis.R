
# =============================================================================
# 04_spatial_pairwise_analysis.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
#
# Purpose:
# Analyse bird community turnover across all unique pairs
# of Czech breeding bird atlas grid cells.
#
# Data source:
# https://zenodo.org/records/22958308
#
# Period:
# P2 = 2014-2017
#
# Predictors:
# 1. Geographic distance
# 2. CORINE land-cover dissimilarity
# 3. Landsat multispectral dissimilarity
#
# Methods:
# - Binary Jaccard dissimilarity
# - Bray-Curtis dissimilarity
# - Linear models
# - Generalised dissimilarity modelling (GDM)
# - Three-predictor variance partitioning
#
# The analysis uses the Zenodo grid2 cells retained
# after applying the 80% geographic-area threshold.
#
# Outputs are saved in the Zenodo-specific directories.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

# Set FALSE to run pairwise data preparation and linear models only.
# Set TRUE to also fit all seven GDM models.

RUN_GDM <- TRUE

message("Starting Zenodo spatial pairwise analysis...")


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

# Standardise site identifiers.

grid$siteID <- as.character(grid$siteID)
bird$siteID <- as.character(bird$siteID)
corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)

# Check uniqueness and missing identifiers.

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
# 2. IDENTIFY VALID GRID CELLS
# =============================================================================

# Retain cells with valid spectral data.
# Low Landsat coverage is not an exclusion criterion
# in the main analysis.

required_spectral_metadata <- c(
  "has_valid_spectral_data",
  "valid_pixels",
  "valid_fraction"
)

if (!all(required_spectral_metadata %in% names(spectral))) {
  stop("Missing Landsat quality-control variables.")
}

valid_spectral <- spectral %>%
  dplyr::filter(
    !is.na(has_valid_spectral_data),
    has_valid_spectral_data == TRUE,
    !is.na(valid_pixels),
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

# Identify cells available in all datasets.

valid_sites <- Reduce(
  intersect,
  list(
    grid$siteID,
    bird$siteID,
    corine$siteID,
    valid_spectral
  )
)

valid_sites <- sort(valid_sites)

n_sites <- length(valid_sites)

if (n_sites < 3) {
  stop("Insufficient grid cells for pairwise analysis.")
}

n_expected_pairs <- choose(n_sites, 2)

message("Valid grid cells: ", n_sites)
message("Expected unique pairs: ", n_expected_pairs)

if (n_sites != 557) {
  warning(
    "Expected 557 cells, but found ",
    n_sites,
    ". Check input datasets."
  )
}


# =============================================================================
# 3. ALIGN DATASETS
# =============================================================================

align_data <- function(data, sites) {
  
  result <- data %>%
    dplyr::filter(siteID %in% sites) %>%
    dplyr::arrange(match(siteID, sites))
  
  if (!identical(result$siteID, sites)) {
    stop("Site alignment failed.")
  }
  
  if (anyDuplicated(result$siteID) > 0) {
    stop("Duplicate site identifiers detected.")
  }
  
  return(result)
}

grid <- align_data(grid, valid_sites)
bird <- align_data(bird, valid_sites)
corine <- align_data(corine, valid_sites)
spectral <- align_data(spectral, valid_sites)


# =============================================================================
# 4. IDENTIFY COMPOSITION COLUMNS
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

# Create composition matrices.

bird_mat <- as.matrix(
  bird[, bird_cols, drop = FALSE]
)

corine_mat <- as.matrix(
  corine[, corine_cols, drop = FALSE]
)

spectral_mat <- as.matrix(
  spectral[, spectral_cols, drop = FALSE]
)

storage.mode(bird_mat) <- "numeric"
storage.mode(corine_mat) <- "numeric"
storage.mode(spectral_mat) <- "numeric"

rownames(bird_mat) <- valid_sites
rownames(corine_mat) <- valid_sites
rownames(spectral_mat) <- valid_sites


# =============================================================================
# 5. QUALITY CONTROL
# =============================================================================

# Check missing or non-finite values.

if (
  any(!is.finite(bird_mat)) ||
  any(!is.finite(corine_mat)) ||
  any(!is.finite(spectral_mat))
) {
  stop("Missing or non-finite composition values found.")
}

# Bird presence-absence values.

if (!all(bird_mat %in% c(0, 1))) {
  stop("Bird data must contain 0 or 1.")
}

if (any(rowSums(bird_mat) == 0)) {
  stop("Empty bird communities detected.")
}

# Environmental proportions.

if (
  any(corine_mat < 0 | corine_mat > 1) ||
  any(spectral_mat < 0 | spectral_mat > 1)
) {
  stop("Invalid environmental composition proportions.")
}

if (any(abs(rowSums(corine_mat) - 1) > 1e-4)) {
  stop("CORINE proportions do not sum to 1.")
}

if (any(abs(rowSums(spectral_mat) - 1) > 1e-4)) {
  stop("Landsat proportions do not sum to 1.")
}

message("Composition quality checks passed.")


# =============================================================================
# 6. CALCULATE DISSIMILARITY MATRICES
# =============================================================================

message("Calculating dissimilarity matrices...")

# Bird community turnover: binary Jaccard.

bird_dissim <- as.matrix(
  vegan::vegdist(
    bird_mat,
    method = "jaccard",
    binary = TRUE
  )
)

# CORINE land-cover composition: Bray-Curtis.

corine_dissim <- as.matrix(
  vegan::vegdist(
    corine_mat,
    method = "bray"
  )
)

# Landsat multispectral composition: Bray-Curtis.

spectral_dissim <- as.matrix(
  vegan::vegdist(
    spectral_mat,
    method = "bray"
  )
)


# =============================================================================
# 7. CREATE ALL UNIQUE CELL PAIRS
# =============================================================================

# Generate each unordered pair exactly once.

pair_indices <- utils::combn(
  seq_len(n_sites),
  2
)

i <- pair_indices[1, ]
j <- pair_indices[2, ]

pairwise_df <- tibble::tibble(
  site_i = valid_sites[i],
  site_j = valid_sites[j],
  jaccard_birds = bird_dissim[cbind(i, j)],
  corine_bc = corine_dissim[cbind(i, j)],
  spectral_dissim = spectral_dissim[cbind(i, j)]
)

if (nrow(pairwise_df) != n_expected_pairs) {
  stop("Unexpected number of unique pairs.")
}

if (any(pairwise_df$site_i == pairwise_df$site_j)) {
  stop("Self-comparisons found in pairwise data.")
}

message(
  "Unique cell pairs created: ",
  nrow(pairwise_df)
)


# =============================================================================
# 8. CALCULATE GEOGRAPHIC DISTANCE
# =============================================================================

# The Zenodo grid contains decimalLongitude and decimalLatitude.
#
# These represent the geographic centres of atlas cells.
# They replace the old centroidDecimalLongitude and
# centroidDecimalLatitude variables.

required_coordinate_columns <- c(
  "decimalLongitude",
  "decimalLatitude"
)

if (!all(required_coordinate_columns %in% names(grid))) {
  stop(
    "Missing Zenodo grid coordinate columns."
  )
}

centroids <- grid %>%
  sf::st_drop_geometry() %>%
  dplyr::select(
    siteID,
    decimalLongitude,
    decimalLatitude
  )

# Check coordinates.

if (
  anyNA(centroids$decimalLongitude) ||
  anyNA(centroids$decimalLatitude)
) {
  stop("Missing atlas cell centre coordinates.")
}

if (
  any(!is.finite(centroids$decimalLongitude)) ||
  any(!is.finite(centroids$decimalLatitude))
) {
  stop("Invalid atlas cell centre coordinates.")
}

# Convert coordinate table to spatial points.

centroid_sf <- sf::st_as_sf(
  centroids,
  coords = c(
    "decimalLongitude",
    "decimalLatitude"
  ),
  crs = 4326
)

# Transform to projected CRS in metres.

centroid_sf <- sf::st_transform(
  centroid_sf,
  3035
)

xy <- sf::st_coordinates(centroid_sf)

x <- xy[, 1]
y <- xy[, 2]

# Calculate Euclidean distance between cell centres.

pairwise_df <- pairwise_df %>%
  dplyr::mutate(
    x_i = x[i],
    y_i = y[i],
    x_j = x[j],
    y_j = y[j],
    geo_distance_km = sqrt(
      (x_i - x_j)^2 +
        (y_i - y_j)^2
    ) / 1000
  )

if (any(pairwise_df$geo_distance_km <= 0)) {
  stop("Invalid geographic distances detected.")
}

message("Geographic distances calculated.")


# =============================================================================
# 9. CHECK AND SAVE PAIRWISE DATA
# =============================================================================

numeric_cols <- c(
  "jaccard_birds",
  "corine_bc",
  "spectral_dissim",
  "geo_distance_km",
  "x_i",
  "y_i",
  "x_j",
  "y_j"
)

pairwise_numeric <- as.matrix(
  pairwise_df[, numeric_cols, drop = FALSE]
)

if (any(!is.finite(pairwise_numeric))) {
  stop("Invalid or missing pairwise values.")
}

dissimilarity_cols <- c(
  "jaccard_birds",
  "corine_bc",
  "spectral_dissim"
)

for (column in dissimilarity_cols) {
  
  if (any(
    pairwise_df[[column]] < 0 |
    pairwise_df[[column]] > 1
  )) {
    stop(
      "Invalid dissimilarity values in: ",
      column
    )
  }
}

# Save the same output names used by downstream scripts.

saveRDS(
  pairwise_df,
  file.path(
    dir_model_data,
    "pairwise_df_P2.rds"
  )
)

saveRDS(
  pairwise_df,
  file.path(
    dir_model_data,
    "pairwise_model_data_P2.rds"
  )
)

message("Zenodo pairwise dataset saved.")


# =============================================================================
# 10. FIT LINEAR MODELS
# =============================================================================

message("Fitting pairwise linear models...")

# Full model.

lm_full <- lm(
  jaccard_birds ~
    geo_distance_km +
    corine_bc +
    spectral_dissim,
  data = pairwise_df
)

# Single-predictor models.

lm_distance <- lm(
  jaccard_birds ~ geo_distance_km,
  data = pairwise_df
)

lm_corine <- lm(
  jaccard_birds ~ corine_bc,
  data = pairwise_df
)

lm_spectral <- lm(
  jaccard_birds ~ spectral_dissim,
  data = pairwise_df
)

# Two-predictor models.

lm_distance_corine <- lm(
  jaccard_birds ~ geo_distance_km + corine_bc,
  data = pairwise_df
)

lm_distance_spectral <- lm(
  jaccard_birds ~ geo_distance_km + spectral_dissim,
  data = pairwise_df
)

lm_corine_spectral <- lm(
  jaccard_birds ~ corine_bc + spectral_dissim,
  data = pairwise_df
)


# =============================================================================
# 11. SUMMARISE LINEAR MODELS
# =============================================================================

lm_models <- list(
  distance = lm_distance,
  corine = lm_corine,
  spectral = lm_spectral,
  distance_corine = lm_distance_corine,
  distance_spectral = lm_distance_spectral,
  corine_spectral = lm_corine_spectral,
  full = lm_full
)

get_lm_adj_r2 <- function(model) {
  summary(model)$adj.r.squared
}

lm_summary <- tibble::tibble(
  model = names(lm_models),
  n_pairs = nrow(pairwise_df),
  r2 = vapply(
    lm_models,
    function(m) summary(m)$r.squared,
    numeric(1)
  ),
  adjusted_r2 = vapply(
    lm_models,
    get_lm_adj_r2,
    numeric(1)
  )
)

print(lm_summary)


# =============================================================================
# 12. THREE-PREDICTOR VARIANCE PARTITIONING
# =============================================================================

# Based on adjusted R-squared for linear models.
#
# Unique components are calculated by subtraction
# from the corresponding two-predictor models.
#
# All shared variation is grouped into one fraction.

three_predictor_partition <- function(
    full,
    distance_corine,
    distance_spectral,
    corine_spectral
) {
  
  unique_distance <- full - corine_spectral
  
  unique_corine <- full - distance_spectral
  
  unique_spectral <- full - distance_corine
  
  shared <- full -
    unique_distance -
    unique_corine -
    unique_spectral
  
  unexplained <- 1 - full
  
  tibble::tibble(
    component = c(
      "Unique geographic distance",
      "Unique CORINE",
      "Unique multispectral",
      "Shared",
      "Unexplained"
    ),
    fraction = c(
      unique_distance,
      unique_corine,
      unique_spectral,
      shared,
      unexplained
    ),
    percent = 100 * fraction
  )
}

extract_model_value <- function(
    summary_df,
    model_name,
    column
) {
  
  value <- summary_df[
    summary_df$model == model_name,
    column,
    drop = TRUE
  ]
  
  if (length(value) != 1 || !is.finite(value)) {
    stop(
      "Cannot retrieve model result: ",
      model_name
    )
  }
  
  as.numeric(value)
}

lm_varpart <- three_predictor_partition(
  full = extract_model_value(
    lm_summary,
    "full",
    "adjusted_r2"
  ),
  distance_corine = extract_model_value(
    lm_summary,
    "distance_corine",
    "adjusted_r2"
  ),
  distance_spectral = extract_model_value(
    lm_summary,
    "distance_spectral",
    "adjusted_r2"
  ),
  corine_spectral = extract_model_value(
    lm_summary,
    "corine_spectral",
    "adjusted_r2"
  )
)

print(lm_varpart)


# =============================================================================
# 13. PREPARE OUTPUT DIRECTORIES
# =============================================================================

model_dir <- file.path(
  dir_output,
  "models"
)

varpart_dir <- file.path(
  dir_output,
  "variance_partitioning"
)

table_model_dir <- file.path(
  dir_tables,
  "model_summaries"
)

table_varpart_dir <- file.path(
  dir_tables,
  "variance_partitioning"
)

for (directory in c(
  model_dir,
  varpart_dir,
  table_model_dir,
  table_varpart_dir
)) {
  
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 14. SAVE LINEAR MODEL RESULTS
# =============================================================================

saveRDS(
  lm_models,
  file.path(
    model_dir,
    "pairwise_lm_models_P2.rds"
  )
)

saveRDS(
  lm_varpart,
  file.path(
    varpart_dir,
    "pairwise_lm_varpart_P2.rds"
  )
)

readr::write_csv(
  lm_summary,
  file.path(
    table_model_dir,
    "pairwise_lm_model_summary_P2.csv"
  )
)

readr::write_csv(
  lm_varpart,
  file.path(
    table_varpart_dir,
    "pairwise_lm_varpart_P2.csv"
  )
)



# =============================================================================
# 15. GENERALISED DISSIMILARITY MODELLING
# =============================================================================

if (RUN_GDM) {
  
  message("Preparing conventional GDM analysis...")
  
  # ---------------------------------------------------------------------------
  # 15.1 TRANSFORM COMPOSITION DATA AND PERFORM PCA
  # ---------------------------------------------------------------------------
  
  # Square-root transformation for compositional proportions.
  # PCA axes represent site-level environmental gradients.
  
  corine_pca <- stats::prcomp(
    sqrt(corine_mat),
    center = TRUE,
    scale. = FALSE
  )
  
  spectral_pca <- stats::prcomp(
    sqrt(spectral_mat),
    center = TRUE,
    scale. = FALSE
  )
  
  n_pca_axes <- 3L
  
  stopifnot(
    length(n_pca_axes) == 1L,
    is.finite(n_pca_axes),
    n_pca_axes >= 1L
  )
  
  n_axes <- n_pca_axes
  
  # Record the percentage of variation represented by retained axes.
  
  pca_summary <- tibble::tibble(
    dataset = c("CORINE", "Landsat"),
    n_axes = n_axes,
    variance_explained = c(
      sum(corine_pca$sdev[seq_len(n_pca_axes)]^2) /
        sum(corine_pca$sdev^2),
      sum(spectral_pca$sdev[seq_len(n_pca_axes)]^2) /
        sum(spectral_pca$sdev^2)
    )
  )
  
  print(pca_summary)
  
  corine_scores <- corine_pca$x[, seq_len(n_pca_axes), drop = FALSE]
  spectral_scores <- spectral_pca$x[, seq_len(n_pca_axes), drop = FALSE]
  
  colnames(corine_scores) <- paste0("corine_PC", seq_len(n_pca_axes))
  colnames(spectral_scores) <- paste0("spectral_PC", seq_len(n_pca_axes))
  
  environmental_sites <- data.frame(
    siteID = valid_sites,
    corine_scores,
    spectral_scores,
    check.names = FALSE
  )
  
  # ---------------------------------------------------------------------------
  # 15.2 BUILD CONVENTIONAL GDM SITE-PAIR TABLE
  # ---------------------------------------------------------------------------
  
  # Values for both sites come from the actual
  # site-level environmental compositions.
  
  predictor_names <- c(
    paste0("corine_PC", seq_len(n_pca_axes)),
    paste0("spectral_PC", seq_len(n_pca_axes))
  )
  
  site1_env <- environmental_sites[i, predictor_names, drop = FALSE]
  site2_env <- environmental_sites[j, predictor_names, drop = FALSE]
  
  names(site1_env) <- paste0("s1.", predictor_names)
  names(site2_env) <- paste0("s2.", predictor_names)
  
  gdm_input <- data.frame(
    distance = pairwise_df$jaccard_birds,
    weights = rep(1, nrow(pairwise_df)),
    s1.xCoord = pairwise_df$x_i,
    s1.yCoord = pairwise_df$y_i,
    s2.xCoord = pairwise_df$x_j,
    s2.yCoord = pairwise_df$y_j,
    site1_env,
    site2_env,
    check.names = FALSE
  )
  
  if (anyNA(gdm_input) ||
      any(!is.finite(as.matrix(gdm_input)))) {
    stop("Missing or non-finite GDM input values.")
  }
  
  # ---------------------------------------------------------------------------
  # 15.3 DEFINE MODEL SUBSETS
  # ---------------------------------------------------------------------------
  
  corine_predictors <- paste0("corine_PC", seq_len(n_pca_axes))
  spectral_predictors <- paste0("spectral_PC", seq_len(n_pca_axes))
  
  gdm_model_settings <- list(
    distance = list(
      predictors = character(0),
      geo = TRUE
    ),
    corine = list(
      predictors = corine_predictors,
      geo = FALSE
    ),
    spectral = list(
      predictors = spectral_predictors,
      geo = FALSE
    ),
    distance_corine = list(
      predictors = corine_predictors,
      geo = TRUE
    ),
    distance_spectral = list(
      predictors = spectral_predictors,
      geo = TRUE
    ),
    corine_spectral = list(
      predictors = c(
        corine_predictors,
        spectral_predictors
      ),
      geo = FALSE
    ),
    full = list(
      predictors = c(
        corine_predictors,
        spectral_predictors
      ),
      geo = TRUE
    )
  )
  
  
  
  # ---------------------------------------------------------------------------
  # 15.4 FUNCTION TO FIT GDM
  # ---------------------------------------------------------------------------
  
  fit_gdm_model <- function(settings) {
    
    predictors <- settings$predictors
    
    # Geographic-only models have no environmental predictors.
    
    if (length(predictors) > 0) {
      
      site1_cols <- paste0("s1.", predictors)
      site2_cols <- paste0("s2.", predictors)
      
    } else {
      
      site1_cols <- character(0)
      site2_cols <- character(0)
      
    }
    
    # Required GDM columns.
    
    base_columns <- c(
      "distance",
      "weights",
      "s1.xCoord",
      "s1.yCoord",
      "s2.xCoord",
      "s2.yCoord"
    )
    
    columns <- c(
      base_columns,
      site1_cols,
      site2_cols
    )
    
    # Check that all columns exist.
    
    missing_columns <- setdiff(
      columns,
      names(gdm_input)
    )
    
    if (length(missing_columns) > 0) {
      stop(
        "Missing GDM columns: ",
        paste(missing_columns, collapse = ", ")
      )
    }
    
    model_data <- gdm_input[
      , columns, drop = FALSE
    ]
    
    # Check numeric data.
    
    if (
      anyNA(model_data) ||
      any(!is.finite(as.matrix(model_data)))
    ) {
      stop("Missing or non-finite GDM values.")
    }
    
    # Number of environmental predictors.
    
    n_environmental <- length(predictors)
    
    # Add one predictor for geographic distance
    # when geo = TRUE.
    
    n_predictors <- n_environmental +
      as.integer(settings$geo)
    
    if (n_predictors < 1) {
      stop("GDM requires at least one predictor.")
    }
    
    # Three I-splines for each predictor.
    
    spline_counts <- rep(
      3L,
      n_predictors
    )
    
    # Mark as GDM site-pair data.
    
    class(model_data) <- c(
      "gdmData",
      "data.frame"
    )
    
    # Fit model.
    
    model <- gdm::gdm(
      data = model_data,
      geo = settings$geo,
      splines = spline_counts
    )
    
    return(model)
  }
  
  # ---------------------------------------------------------------------------
  # 15.5 FIT GDM MODELS
  # ---------------------------------------------------------------------------
  
  gdm_models <- list()
  
  for (model_name in names(gdm_model_settings)) {
    
    message("Fitting GDM: ", model_name)
    
    gdm_models[[model_name]] <- fit_gdm_model(
      gdm_model_settings[[model_name]]
    )
  }
  
  # ---------------------------------------------------------------------------
  # 15.6 EXTRACT EXPLAINED DEVIANCE
  # ---------------------------------------------------------------------------
  
  gdm_summary <- tibble::tibble(
    model = names(gdm_models),
    n_pairs = nrow(pairwise_df),
    deviance_explained_percent = vapply(
      gdm_models,
      function(m) as.numeric(m$explained),
      numeric(1)
    )
  ) %>%
    dplyr::mutate(
      deviance_explained_fraction =
        deviance_explained_percent / 100
    )
  
  if (any(!is.finite(gdm_summary$deviance_explained_percent))) {
    stop("Invalid GDM explained deviance.")
  }
  
  print(gdm_summary)
  
  # ---------------------------------------------------------------------------
  # 15.7 DESCRIPTIVE DEVIANCE PARTITIONING
  # ---------------------------------------------------------------------------
  
  # These fractions describe in-sample changes
  # in explained deviance between GDM subsets.
  # They are not independent causal contributions.
  
  gdm_varpart <- three_predictor_partition(
    full = extract_model_value(
      gdm_summary,
      "full",
      "deviance_explained_fraction"
    ),
    distance_corine = extract_model_value(
      gdm_summary,
      "distance_corine",
      "deviance_explained_fraction"
    ),
    distance_spectral = extract_model_value(
      gdm_summary,
      "distance_spectral",
      "deviance_explained_fraction"
    ),
    corine_spectral = extract_model_value(
      gdm_summary,
      "corine_spectral",
      "deviance_explained_fraction"
    )
  )
  
  print(gdm_varpart)
  
  # ---------------------------------------------------------------------------
  # 15.8 SAVE RESULTS
  # ---------------------------------------------------------------------------
  
  saveRDS(
    gdm_models,
    file.path(model_dir, "pairwise_gdm_models_P2.rds")
  )
  
  saveRDS(
    gdm_varpart,
    file.path(varpart_dir, "pairwise_gdm_varpart_P2.rds")
  )
  
  saveRDS(
    list(
      corine = corine_pca,
      spectral = spectral_pca
    ),
    file.path(model_dir, "pairwise_gdm_pca_P2.rds")
  )
  
  readr::write_csv(
    gdm_summary,
    file.path(table_model_dir, "pairwise_gdm_model_summary_P2.csv")
  )
  
  readr::write_csv(
    gdm_varpart,
    file.path(table_varpart_dir, "pairwise_gdm_varpart_P2.csv")
  )
  
  readr::write_csv(
    pca_summary,
    file.path(table_model_dir, "pairwise_gdm_pca_summary_P2.csv")
  )
}
