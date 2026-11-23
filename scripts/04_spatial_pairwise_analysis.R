# =============================================================================
# 04_spatial_pairwise_analysis.R
#
# Purpose:
# Analyse bird community dissimilarity between all unique pairs
# of atlas grid cells in P2 (2014–2017).
#
# Predictors:
# 1. Geographic distance
# 2. CORINE land-cover composition dissimilarity
# 3. Multispectral composition dissimilarity
#
# Methods:
# - Jaccard dissimilarity
# - Bray-Curtis dissimilarity
# - Linear models
# - Generalised dissimilarity modelling (GDM)
# - Variance partitioning
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

# Set FALSE to prepare pairwise data and linear models only.
# Set TRUE to also fit all seven GDM models.
RUN_GDM <- TRUE

message("Starting spatial pairwise analysis...")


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

grid$siteID <- as.character(grid$siteID)
bird$siteID <- as.character(bird$siteID)
corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)


# =============================================================================
# 2. IDENTIFY VALID SITES
# =============================================================================

valid_spectral <- spectral %>%
  dplyr::filter(
    has_valid_spectral_data,
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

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
  stop("Insufficient sites for pairwise analysis.")
}

n_expected_pairs <- choose(n_sites, 2)

message("Valid grid cells: ", n_sites)
message("Expected unique pairs: ", n_expected_pairs)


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
  
  if (anyDuplicated(result$siteID)) {
    stop("Duplicate site identifiers found.")
  }
  
  result
}

grid <- align_data(grid, valid_sites)
bird <- align_data(bird, valid_sites)
corine <- align_data(corine, valid_sites)
spectral <- align_data(spectral, valid_sites)

bird_cols <- setdiff(names(bird), "siteID")
corine_cols <- grep("^corine_", names(corine), value = TRUE)
spectral_cols <- sprintf("spec_class_%02d", 1:30)

if (!all(spectral_cols %in% names(spectral))) {
  stop("Missing multispectral class columns.")
}

bird_mat <- as.matrix(bird[, bird_cols, drop = FALSE])
corine_mat <- as.matrix(corine[, corine_cols, drop = FALSE])
spectral_mat <- as.matrix(spectral[, spectral_cols, drop = FALSE])

storage.mode(bird_mat) <- "numeric"
storage.mode(corine_mat) <- "numeric"
storage.mode(spectral_mat) <- "numeric"

rownames(bird_mat) <- valid_sites
rownames(corine_mat) <- valid_sites
rownames(spectral_mat) <- valid_sites


# =============================================================================
# 4. QUALITY CONTROL
# =============================================================================

if (anyNA(bird_mat) ||
    anyNA(corine_mat) ||
    anyNA(spectral_mat)) {
  stop("Missing composition values found.")
}

if (!all(bird_mat %in% c(0, 1))) {
  stop("Bird data must contain 0 or 1.")
}

if (any(rowSums(bird_mat) == 0)) {
  stop("Empty bird communities detected.")
}

if (any(abs(rowSums(corine_mat) - 1) > 1e-4)) {
  stop("CORINE proportions do not sum to 1.")
}

if (any(abs(rowSums(spectral_mat) - 1) > 1e-4)) {
  stop("Spectral proportions do not sum to 1.")
}


# =============================================================================
# 5. CALCULATE DISSIMILARITY MATRICES
# =============================================================================

message("Calculating dissimilarity matrices...")

bird_dissim <- as.matrix(
  vegan::vegdist(
    bird_mat,
    method = "jaccard",
    binary = TRUE
  )
)

corine_dissim <- as.matrix(
  vegan::vegdist(
    corine_mat,
    method = "bray"
  )
)

spectral_dissim <- as.matrix(
  vegan::vegdist(
    spectral_mat,
    method = "bray"
  )
)


# =============================================================================
# 6. CREATE UNIQUE SITE PAIRS
# =============================================================================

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


# =============================================================================
# 7. GEOGRAPHIC DISTANCE
# =============================================================================

# Calculate projected coordinates in EPSG:3035.
# Use original atlas centroids where available.

centroids <- grid %>%
  sf::st_drop_geometry() %>%
  dplyr::select(
    siteID,
    centroidDecimalLongitude,
    centroidDecimalLatitude
  )

if (anyNA(centroids$centroidDecimalLongitude) ||
    anyNA(centroids$centroidDecimalLatitude)) {
  stop("Missing centroid coordinates.")
}

centroid_sf <- sf::st_as_sf(
  centroids,
  coords = c(
    "centroidDecimalLongitude",
    "centroidDecimalLatitude"
  ),
  crs = 4326
)

centroid_sf <- sf::st_transform(
  centroid_sf,
  3035
)

xy <- sf::st_coordinates(centroid_sf)

x <- xy[, 1]
y <- xy[, 2]

# Geographic distance between grid-cell centroids.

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


# =============================================================================
# 8. CHECK AND SAVE PAIRWISE DATA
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

if (anyNA(pairwise_df[, numeric_cols])) {
  stop("Missing pairwise values.")
}

if (any(!is.finite(as.matrix(pairwise_df[, numeric_cols])))) {
  stop("Non-finite pairwise values.")
}

saveRDS(
  pairwise_df,
  file.path(dir_model_data, "pairwise_df_P2.rds")
)

saveRDS(
  pairwise_df,
  file.path(dir_model_data, "pairwise_model_data_P2.rds")
)

message("Pairwise dataset saved.")


# =============================================================================
# 9. LINEAR MODELS
# =============================================================================

message("Fitting pairwise linear models...")

lm_full <- lm(
  jaccard_birds ~
    geo_distance_km +
    corine_bc +
    spectral_dissim,
  data = pairwise_df
)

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
# 10. LINEAR MODEL SUMMARY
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
# 11. THREE-PREDICTOR VARIANCE PARTITIONING
# =============================================================================

# Based on adjusted R-squared.
#
# The shared component is reported as one combined fraction.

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

extract_model_value <- function(summary_df, model_name, column) {
  value <- summary_df[
    summary_df$model == model_name,
    column,
    drop = TRUE
  ]
  
  if (length(value) != 1 || !is.finite(value)) {
    stop("Cannot retrieve model result: ", model_name)
  }
  
  as.numeric(value)
}

lm_varpart <- three_predictor_partition(
  full = extract_model_value(lm_summary, "full", "adjusted_r2"),
  distance_corine = extract_model_value(
    lm_summary, "distance_corine", "adjusted_r2"
  ),
  distance_spectral = extract_model_value(
    lm_summary, "distance_spectral", "adjusted_r2"
  ),
  corine_spectral = extract_model_value(
    lm_summary, "corine_spectral", "adjusted_r2"
  )
)

print(lm_varpart)


# =============================================================================
# 12. SAVE LINEAR MODEL RESULTS
# =============================================================================

model_dir <- file.path(dir_output, "models")
varpart_dir <- file.path(dir_output, "variance_partitioning")

table_model_dir <- file.path(dir_tables, "model_summaries")
table_varpart_dir <- file.path(dir_tables, "variance_partitioning")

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

saveRDS(
  lm_models,
  file.path(model_dir, "pairwise_lm_models_P2.rds")
)

saveRDS(
  lm_varpart,
  file.path(varpart_dir, "pairwise_lm_varpart_P2.rds")
)

readr::write_csv(
  lm_summary,
  file.path(table_model_dir, "pairwise_lm_model_summary_P2.csv")
)

readr::write_csv(
  lm_varpart,
  file.path(table_varpart_dir, "pairwise_lm_varpart_P2.csv")
)


# =============================================================================
# 13. OPTIONAL GDM MODELS
# =============================================================================

if (RUN_GDM) {
  
  message("Preparing GDM site-pair data...")
  
  # ---------------------------------------------------------------------------
  # 13.1 Build GDM input table
  # ---------------------------------------------------------------------------
  
  # Each dissimilarity is represented as a difference
  # between two artificial site-level values:
  #
  # s1.predictor = 0
  # s2.predictor = observed pairwise dissimilarity
  #
  # This allows GDM to use already-calculated pairwise
  # environmental dissimilarities as predictors.
  
  gdm_input <- data.frame(
    distance = pairwise_df$jaccard_birds,
    weights = rep(1, nrow(pairwise_df)),
    
    s1.xCoord = pairwise_df$x_i,
    s1.yCoord = pairwise_df$y_i,
    s2.xCoord = pairwise_df$x_j,
    s2.yCoord = pairwise_df$y_j,
    
    s1.geo_distance = 0,
    s1.corine = 0,
    s1.spectral = 0,
    
    s2.geo_distance = pairwise_df$geo_distance_km,
    s2.corine = pairwise_df$corine_bc,
    s2.spectral = pairwise_df$spectral_dissim
  )
  
  # The first six columns are required by gdm().
  # Predictor columns must follow consistently
  # for site 1 and site 2.
  
  if (anyNA(gdm_input) ||
      any(!is.finite(as.matrix(gdm_input)))) {
    stop("Invalid GDM input values.")
  }
  
  # Mark as a GDM site-pair table.
  class(gdm_input) <- c("gdmData", "data.frame")
  
  # ---------------------------------------------------------------------------
  # 13.2 Fit GDM subsets
  # ---------------------------------------------------------------------------
  
  fit_gdm_subset <- function(predictors) {
    
    site1_cols <- paste0("s1.", predictors)
    site2_cols <- paste0("s2.", predictors)
    
    selected_cols <- c(
      "distance",
      "weights",
      "s1.xCoord",
      "s1.yCoord",
      "s2.xCoord",
      "s2.yCoord",
      site1_cols,
      site2_cols
    )
    
    subset_data <- gdm_input[
      , selected_cols, drop = FALSE
    ]
    
    class(subset_data) <- c("gdmData", "data.frame")
    
    # Map GDM predictor names to observed pairwise variables.
    predictor_columns <- c(
      geo_distance = "geo_distance_km",
      corine = "corine_bc",
      spectral = "spectral_dissim"
    )
    
    # Calculate three knots from the actual pairwise
    # dissimilarity/distance distribution.
    predictor_knots <- unlist(
      lapply(predictors, function(pred) {
        
        values <- pairwise_df[[
          predictor_columns[[pred]]
        ]]
        
        as.numeric(
          stats::quantile(
            values,
            probs = c(0, 0.5, 1),
            na.rm = TRUE,
            names = FALSE
          )
        )
      }),
      use.names = FALSE
    )
    
    gdm::gdm(
      data = subset_data,
      geo = FALSE,
      knots = predictor_knots
    )
  }
  
  gdm_predictor_sets <- list(
    distance = "geo_distance",
    corine = "corine",
    spectral = "spectral",
    distance_corine = c("geo_distance", "corine"),
    distance_spectral = c("geo_distance", "spectral"),
    corine_spectral = c("corine", "spectral"),
    full = c("geo_distance", "corine", "spectral")
  )
  
  # Start with one model to detect formatting errors early.
  
  message("Testing full GDM model...")
  
  gdm_full <- fit_gdm_subset(
    gdm_predictor_sets$full
  )
  
  message("Full GDM fitted successfully.")
  
  gdm_models <- list(full = gdm_full)
  
  for (model_name in setdiff(names(gdm_predictor_sets), "full")) {
    
    message("Fitting GDM: ", model_name)
    
    gdm_models[[model_name]] <- fit_gdm_subset(
      gdm_predictor_sets[[model_name]]
    )
  }
  
  # Restore the intended order.
  
  gdm_models <- gdm_models[names(gdm_predictor_sets)]
  
  
  # ---------------------------------------------------------------------------
  # 13.3 Extract GDM deviance explained
  # ---------------------------------------------------------------------------
  
  get_gdm_deviance <- function(model) {
    
    value <- model$explained
    
    if (length(value) != 1 || !is.finite(value)) {
      stop("Invalid GDM deviance explained.")
    }
    
    # gdm usually reports explained deviance as a percentage.
    # Convert to a fraction if necessary.
    
    if (value > 1) {
      value <- value / 100
    }
    
    as.numeric(value)
  }
  
  gdm_summary <- tibble::tibble(
    model = names(gdm_models),
    n_pairs = nrow(pairwise_df),
    deviance_explained_fraction = vapply(
      gdm_models,
      get_gdm_deviance,
      numeric(1)
    )
  ) %>%
    dplyr::mutate(
      deviance_explained_percent =
        100 * deviance_explained_fraction
    )
  
  print(gdm_summary)
  
  
  # ---------------------------------------------------------------------------
  # 13.4 GDM variance partitioning
  # ---------------------------------------------------------------------------
  
  gdm_varpart <- three_predictor_partition(
    full = extract_model_value(
      gdm_summary, "full", "deviance_explained_fraction"
    ),
    distance_corine = extract_model_value(
      gdm_summary, "distance_corine", "deviance_explained_fraction"
    ),
    distance_spectral = extract_model_value(
      gdm_summary, "distance_spectral", "deviance_explained_fraction"
    ),
    corine_spectral = extract_model_value(
      gdm_summary, "corine_spectral", "deviance_explained_fraction"
    )
  )
  
  print(gdm_varpart)
  
  
  # ---------------------------------------------------------------------------
  # 13.5 Save GDM results
  # ---------------------------------------------------------------------------
  
  saveRDS(
    gdm_models,
    file.path(model_dir, "pairwise_gdm_models_P2.rds")
  )
  
  saveRDS(
    gdm_varpart,
    file.path(varpart_dir, "pairwise_gdm_varpart_P2.rds")
  )
  
  readr::write_csv(
    gdm_summary,
    file.path(table_model_dir, "pairwise_gdm_model_summary_P2.csv")
  )
  
  readr::write_csv(
    gdm_varpart,
    file.path(table_varpart_dir, "pairwise_gdm_varpart_P2.csv")
  )
}


# =============================================================================
# 14. FINAL SUMMARY
# =============================================================================

pairwise_summary <- pairwise_df %>%
  dplyr::summarise(
    n_pairs = dplyr::n(),
    mean_jaccard = mean(jaccard_birds),
    median_jaccard = median(jaccard_birds),
    mean_corine_bc = mean(corine_bc),
    median_corine_bc = median(corine_bc),
    mean_spectral_dissim = mean(spectral_dissim),
    median_spectral_dissim = median(spectral_dissim),
    mean_distance_km = mean(geo_distance_km),
    median_distance_km = median(geo_distance_km)
  )

print(pairwise_summary)

message("--------------------------------------------------")
message("PAIRWISE ANALYSIS COMPLETED")
message("--------------------------------------------------")

message("Grid cells: ", n_sites)
message("Unique pairs: ", nrow(pairwise_df))

if (!RUN_GDM) {
  message("GDM fitting skipped: RUN_GDM = FALSE")
}

message("Pairwise results saved successfully.")