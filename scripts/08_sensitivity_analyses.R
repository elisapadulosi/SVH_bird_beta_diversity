# =============================================================================
# 08_sensitivity_analyses.R
#
# Sensitivity analyses for the spatial and temporal SVH-beta models
#
# Analyses:
# 1. Landsat valid-pixel coverage
# 2. Neighbour-cell analysis: 557 vs 549 cells
# 3. Temporal analysis: 557 vs 549 cells
# 4. Pairwise GDM: 557 vs 549 cells
# 5. Neighbour-cell analysis: all cells vs cells with 8 neighbours
#
# IMPORTANT:
# - The original processed datasets are not modified.
# - Outputs are saved separately from the main analyses.
# - Pairwise GDM models use the same predictor encoding and knot
#   specification as the main analysis.
# =============================================================================


# =============================================================================
# 0. PACKAGES AND PATHS
# =============================================================================

library(dplyr)
library(tibble)
library(readr)
library(gdm)

# Run this script from the project root:
# C:/SVH_beta_diversity

if (!file.exists(
  "processed_data/model_data/pairwise_df_P2.rds"
)) {
  stop("Open the SVH_beta_diversity project before running this script.")
}

dir_output <- "tables/sensitivity_analyses"

dir.create(
  dir_output,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 1. LOAD PROCESSED DATA
# =============================================================================

spectral_P1 <- readRDS(
  "processed_data/spectral_composition/spectral_composition_P1.rds"
)

spectral_P2 <- readRDS(
  "processed_data/spectral_composition/spectral_composition_P2.rds"
)

neighbour_pair_metrics <- readRDS(
  "processed_data/model_data/neighbour_pair_metrics_P2.rds"
)

neighbour_grid_metrics <- readRDS(
  "processed_data/model_data/neighbour_grid_metrics_P2.rds"
)

temporal_data <- readRDS(
  "processed_data/model_data/temporal_model_data_P1_P2.rds"
)

pairwise_data <- readRDS(
  "processed_data/model_data/pairwise_df_P2.rds"
)


# =============================================================================
# 2. LANDSAT COVERAGE
# =============================================================================

# Identify cells with less than 80% valid classified pixels in either period.

coverage_threshold <- 0.80

coverage_P1 <- spectral_P1 %>%
  transmute(
    siteID = as.character(siteID),
    coverage_P1 = valid_fraction
  )

coverage_P2 <- spectral_P2 %>%
  transmute(
    siteID = as.character(siteID),
    coverage_P2 = valid_fraction
  )

coverage_table <- full_join(
  coverage_P1,
  coverage_P2,
  by = "siteID"
) %>%
  mutate(
    coverage_ok = !is.na(coverage_P1) &
      !is.na(coverage_P2) &
      coverage_P1 >= coverage_threshold &
      coverage_P2 >= coverage_threshold
  )

# Identify excluded cells
low_coverage_cells <- coverage_table %>%
  filter(!coverage_ok) %>%
  pull(siteID)

# Retained cells
retained_cells <- coverage_table %>%
  filter(coverage_ok) %>%
  pull(siteID)

coverage_summary <- coverage_table %>%
  summarise(
    total_cells = n(),
    retained_cells = sum(coverage_ok),
    excluded_cells = sum(!coverage_ok),
    below_80_P1 = sum(
      coverage_P1 < coverage_threshold,
      na.rm = TRUE
    ),
    below_80_P2 = sum(
      coverage_P2 < coverage_threshold,
      na.rm = TRUE
    )
  )

print(coverage_summary)

write_csv(
  coverage_table,
  file.path(dir_output, "landsat_coverage_by_cell.csv")
)

write_csv(
  coverage_summary,
  file.path(dir_output, "landsat_coverage_summary.csv")
)

# Expected results:
# Total cells: 557
# Retained: 549
# Excluded: 8

stopifnot(
  nrow(coverage_table) == 557,
  length(retained_cells) == 549,
  length(low_coverage_cells) == 8
)


# =============================================================================
# 3. FUNCTION: TWO-PREDICTOR VARIANCE PARTITIONING
# =============================================================================

# Uses adjusted R-squared from linear models.
# Negative fractions are retained rather than forced to zero.

fit_two_predictor_models <- function(
    df,
    response,
    predictor_a,
    predictor_b
) {
  
  formula_a <- reformulate(
    predictor_a,
    response = response
  )
  
  formula_b <- reformulate(
    predictor_b,
    response = response
  )
  
  formula_full <- reformulate(
    c(predictor_a, predictor_b),
    response = response
  )
  
  model_a <- lm(formula_a, data = df)
  model_b <- lm(formula_b, data = df)
  model_full <- lm(formula_full, data = df)
  
  r2_a <- summary(model_a)$adj.r.squared
  r2_b <- summary(model_b)$adj.r.squared
  r2_full <- summary(model_full)$adj.r.squared
  
  tibble(
    n_cells = nrow(df),
    
    adjusted_r2_full = 100 * r2_full,
    
    unique_corine = 100 * (r2_full - r2_b),
    
    unique_spectral = 100 * (r2_full - r2_a),
    
    shared = 100 * (r2_a + r2_b - r2_full),
    
    unexplained = 100 * (1 - r2_full)
  )
}


# =============================================================================
# 4. NEIGHBOUR: LANDSAT COVERAGE SENSITIVITY
# =============================================================================

# Remove comparisons involving excluded cells in either position.
# Then recalculate mean dissimilarities for every retained focal cell.

neighbour_pairs_sensitivity <- neighbour_pair_metrics %>%
  filter(
    !as.character(siteID) %in% low_coverage_cells,
    !as.character(neighbour_siteID) %in% low_coverage_cells
  )

neighbour_grid_sensitivity <- neighbour_pairs_sensitivity %>%
  group_by(siteID) %>%
  summarise(
    n_neighbours = n(),
    
    mean_jaccard_birds = mean(jaccard_birds),
    
    mean_bc_corine = mean(bc_corine),
    
    mean_spectral_dissim = mean(spectral_dissim),
    
    .groups = "drop"
  )

# Check that every retained cell has sufficient neighbours.

stopifnot(
  n_distinct(neighbour_grid_sensitivity$siteID) == 549,
  all(neighbour_grid_sensitivity$n_neighbours >= 2)
)

# Compare models.

neighbour_coverage_comparison <- bind_rows(
  
  fit_two_predictor_models(
    neighbour_grid_metrics,
    response = "mean_jaccard_birds",
    predictor_a = "mean_bc_corine",
    predictor_b = "mean_spectral_dissim"
  ) %>%
    mutate(analysis = "Original_557"),
  
  fit_two_predictor_models(
    neighbour_grid_sensitivity,
    response = "mean_jaccard_birds",
    predictor_a = "mean_bc_corine",
    predictor_b = "mean_spectral_dissim"
  ) %>%
    mutate(analysis = "Coverage_549")
  
) %>%
  select(analysis, everything())

print(neighbour_coverage_comparison)

write_csv(
  neighbour_coverage_comparison,
  file.path(dir_output, "neighbour_coverage_sensitivity.csv")
)


# =============================================================================
# 5. TEMPORAL: LANDSAT COVERAGE SENSITIVITY
# =============================================================================

temporal_sensitivity <- temporal_data %>%
  filter(
    as.character(siteID) %in% retained_cells
  )

stopifnot(nrow(temporal_sensitivity) == 549)

temporal_coverage_comparison <- bind_rows(
  
  fit_two_predictor_models(
    temporal_data,
    response = "temporal_jaccard_birds",
    predictor_a = "temporal_bc_corine",
    predictor_b = "temporal_spectral_dissim"
  ) %>%
    mutate(analysis = "Original_557"),
  
  fit_two_predictor_models(
    temporal_sensitivity,
    response = "temporal_jaccard_birds",
    predictor_a = "temporal_bc_corine",
    predictor_b = "temporal_spectral_dissim"
  ) %>%
    mutate(analysis = "Coverage_549")
  
) %>%
  select(analysis, everything())

print(temporal_coverage_comparison)

write_csv(
  temporal_coverage_comparison,
  file.path(dir_output, "temporal_coverage_sensitivity.csv")
)


# =============================================================================
# 6. NEIGHBOUR: COMPLETE 3 x 3 WINDOW SENSITIVITY
# =============================================================================

# Retain only focal cells with all eight neighbours.
# This is a focal-cell sensitivity analysis:
# neighbour means are not recalculated.

neighbour_8 <- neighbour_grid_metrics %>%
  filter(n_neighbours == 8)

stopifnot(nrow(neighbour_8) == 423)

neighbour_8_comparison <- bind_rows(
  
  fit_two_predictor_models(
    neighbour_grid_metrics,
    response = "mean_jaccard_birds",
    predictor_a = "mean_bc_corine",
    predictor_b = "mean_spectral_dissim"
  ) %>%
    mutate(analysis = "All_cells_557"),
  
  fit_two_predictor_models(
    neighbour_8,
    response = "mean_jaccard_birds",
    predictor_a = "mean_bc_corine",
    predictor_b = "mean_spectral_dissim"
  ) %>%
    mutate(analysis = "Eight_neighbours_423")
  
) %>%
  select(analysis, everything())

print(neighbour_8_comparison)

write_csv(
  neighbour_8_comparison,
  file.path(dir_output, "neighbour_eight_neighbours_sensitivity.csv")
)


# =============================================================================
# 7. NEIGHBOUR: CORRELATION SENSITIVITY
# =============================================================================

compare_correlations <- function(df, label) {
  
  tibble(
    analysis = label,
    n_cells = nrow(df),
    
    corine_birds = cor(
      df$mean_jaccard_birds,
      df$mean_bc_corine,
      method = "spearman",
      use = "complete.obs"
    ),
    
    spectral_birds = cor(
      df$mean_jaccard_birds,
      df$mean_spectral_dissim,
      method = "spearman",
      use = "complete.obs"
    )
  )
}

neighbour_correlation_comparison <- bind_rows(
  
  compare_correlations(
    neighbour_grid_metrics,
    "All_cells_557"
  ),
  
  compare_correlations(
    neighbour_8,
    "Eight_neighbours_423"
  )
)

print(neighbour_correlation_comparison)

write_csv(
  neighbour_correlation_comparison,
  file.path(dir_output, "neighbour_correlation_sensitivity.csv")
)


# =============================================================================
# 8. PAIRWISE: PREPARE SENSITIVITY DATASET
# =============================================================================

pairwise_sensitivity <- pairwise_data %>%
  filter(
    as.character(site_i) %in% retained_cells,
    as.character(site_j) %in% retained_cells
  )

# Verify complete pairwise matrices.

stopifnot(
  nrow(pairwise_data) == choose(557, 2),
  nrow(pairwise_sensitivity) == choose(549, 2)
)

cat(
  "Original pairwise comparisons:",
  nrow(pairwise_data),
  "\n"
)

cat(
  "Sensitivity pairwise comparisons:",
  nrow(pairwise_sensitivity),
  "\n"
)


# =============================================================================
# 9. FUNCTION: FIT PAIRWISE GDM
# =============================================================================

# This reproduces the predictor encoding used in the main analysis.
#
# Precomputed pairwise dissimilarities are represented as:
# s1.predictor = 0
# s2.predictor = observed dissimilarity
#
# Three I-spline knots are calculated from the observed distribution:
# minimum, median, maximum.

fit_gdm_model <- function(df, predictors) {
  
  predictor_columns <- c(
    geo_distance = "geo_distance_km",
    corine = "corine_bc",
    spectral = "spectral_dissim"
  )
  
  # Build GDM input.
  
  gdm_input <- data.frame(
    distance = df$jaccard_birds,
    weights = rep(1, nrow(df)),
    
    s1.xCoord = df$x_i,
    s1.yCoord = df$y_i,
    s2.xCoord = df$x_j,
    s2.yCoord = df$y_j
  )
  
  # All site-1 predictor columns first.
  
  for (pred in predictors) {
    gdm_input[[paste0("s1.", pred)]] <- 0
  }
  
  # Then all site-2 predictor columns.
  
  for (pred in predictors) {
    gdm_input[[paste0("s2.", pred)]] <-
      df[[predictor_columns[[pred]]]]
  }
  
  # Validate data.
  
  if (anyNA(gdm_input)) {
    stop("Missing values in GDM input.")
  }
  
  if (any(!is.finite(as.matrix(gdm_input)))) {
    stop("Non-finite values in GDM input.")
  }
  
  class(gdm_input) <- c("gdmData", "data.frame")
  
  # Calculate predictor knots.
  
  predictor_knots <- unlist(
    lapply(predictors, function(pred) {
      
      values <- df[[predictor_columns[[pred]]]]
      
      as.numeric(
        quantile(
          values,
          probs = c(0, 0.5, 1),
          na.rm = TRUE,
          names = FALSE
        )
      )
    }),
    use.names = FALSE
  )
  
  # Fit GDM.
  
  gdm::gdm(
    data = gdm_input,
    geo = FALSE,
    knots = predictor_knots
  )
}


# =============================================================================
# 10. FIT ALL SEVEN GDM SUBSETS
# =============================================================================

gdm_predictor_sets <- list(
  distance = "geo_distance",
  corine = "corine",
  spectral = "spectral",
  
  distance_corine = c(
    "geo_distance",
    "corine"
  ),
  
  distance_spectral = c(
    "geo_distance",
    "spectral"
  ),
  
  corine_spectral = c(
    "corine",
    "spectral"
  ),
  
  full = c(
    "geo_distance",
    "corine",
    "spectral"
  )
)

# Set TRUE to run the computationally intensive GDM analyses.
RUN_GDM <- TRUE

if (RUN_GDM) {
  
  # ----------------------------------------------------------
  # Original dataset: 557 cells
  # ----------------------------------------------------------
  
  message("Fitting original GDM models...")
  
  gdm_original_models <- list()
  
  for (model_name in names(gdm_predictor_sets)) {
    
    message("Original GDM: ", model_name)
    
    gdm_original_models[[model_name]] <- fit_gdm_model(
      df = pairwise_data,
      predictors = gdm_predictor_sets[[model_name]]
    )
  }
  
  # ----------------------------------------------------------
  # Sensitivity dataset: 549 cells
  # ----------------------------------------------------------
  
  message("Fitting sensitivity GDM models...")
  
  gdm_sensitivity_models <- list()
  
  for (model_name in names(gdm_predictor_sets)) {
    
    message("Sensitivity GDM: ", model_name)
    
    gdm_sensitivity_models[[model_name]] <- fit_gdm_model(
      df = pairwise_sensitivity,
      predictors = gdm_predictor_sets[[model_name]]
    )
  }
  
  
  # =============================================================================
  # 11. EXTRACT GDM EXPLAINED DEVIANCE
  # =============================================================================
  
  # gdm$explained is reported as percentage deviance explained.
  
  get_deviance_percent <- function(model) {
    as.numeric(model$explained)
  }
  
  make_gdm_summary <- function(models, label, n_pairs) {
    
    tibble(
      analysis = label,
      model = names(models),
      n_pairs = n_pairs,
      
      deviance_explained_percent = vapply(
        models,
        get_deviance_percent,
        numeric(1)
      )
    )
  }
  
  gdm_comparison <- bind_rows(
    
    make_gdm_summary(
      gdm_original_models,
      "Original_557",
      nrow(pairwise_data)
    ),
    
    make_gdm_summary(
      gdm_sensitivity_models,
      "Coverage_549",
      nrow(pairwise_sensitivity)
    )
  )
  
  print(gdm_comparison, n = Inf)
  
  write_csv(
    gdm_comparison,
    file.path(dir_output, "pairwise_gdm_sensitivity.csv")
  )
  
  
  # =============================================================================
  # 12. GDM VARIANCE PARTITIONING
  # =============================================================================
  
  three_predictor_partition <- function(models, label) {
    
    get_fraction <- function(model_name) {
      models[[model_name]]$explained / 100
    }
    
    full <- get_fraction("full")
    
    unique_distance <- full -
      get_fraction("corine_spectral")
    
    unique_corine <- full -
      get_fraction("distance_spectral")
    
    unique_spectral <- full -
      get_fraction("distance_corine")
    
    shared <- full -
      unique_distance -
      unique_corine -
      unique_spectral
    
    tibble(
      analysis = label,
      
      n_pairs = length(models$full$observed),
      
      deviance_explained_full = 100 * full,
      
      unique_distance = 100 * unique_distance,
      
      unique_corine = 100 * unique_corine,
      
      unique_spectral = 100 * unique_spectral,
      
      shared = 100 * shared,
      
      unexplained = 100 * (1 - full)
    )
  }
  
  pairwise_varpart_comparison <- bind_rows(
    
    three_predictor_partition(
      gdm_original_models,
      "Original_557"
    ),
    
    three_predictor_partition(
      gdm_sensitivity_models,
      "Coverage_549"
    )
  )
  
  print(pairwise_varpart_comparison, width = Inf)
  
  write_csv(
    pairwise_varpart_comparison,
    file.path(dir_output, "pairwise_gdm_varpart_sensitivity.csv")
  )
  
  
  # =============================================================================
  # 13. SAVE GDM MODELS
  # =============================================================================
  
  dir_models <- "models/sensitivity_analyses"
  
  dir.create(
    dir_models,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  saveRDS(
    gdm_original_models,
    file.path(dir_models, "gdm_original_557.rds")
  )
  
  saveRDS(
    gdm_sensitivity_models,
    file.path(dir_models, "gdm_sensitivity_549.rds")
  )
  
}


# =============================================================================
# 14. SAVE A COMPACT SUMMARY
# =============================================================================

sensitivity_overview <- bind_rows(
  
  neighbour_coverage_comparison %>%
    transmute(
      analysis_type = "Neighbour - coverage",
      dataset = analysis,
      n = n_cells,
      explained_percent = adjusted_r2_full
    ),
  
  temporal_coverage_comparison %>%
    transmute(
      analysis_type = "Temporal - coverage",
      dataset = analysis,
      n = n_cells,
      explained_percent = adjusted_r2_full
    ),
  
  neighbour_8_comparison %>%
    transmute(
      analysis_type = "Neighbour - eight neighbours",
      dataset = analysis,
      n = n_cells,
      explained_percent = adjusted_r2_full
    )
)

if (RUN_GDM) {
  
  sensitivity_overview <- bind_rows(
    sensitivity_overview,
    
    gdm_comparison %>%
      filter(model == "full") %>%
      transmute(
        analysis_type = "Pairwise GDM - coverage",
        dataset = analysis,
        n = n_pairs,
        explained_percent = deviance_explained_percent
      )
  )
}

write_csv(
  sensitivity_overview,
  file.path(dir_output, "sensitivity_overview.csv")
)

print(sensitivity_overview, n = Inf)


# =============================================================================
# 15. COMPLETION
# =============================================================================

message("Sensitivity analyses completed successfully.")
message("Tables saved in: ", dir_output)