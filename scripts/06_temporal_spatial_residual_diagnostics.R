
# =============================================================================
# 06_temporal_spatial_residual_diagnostics.R
#
# ZENODO - TEMPORAL TURNOVER SPATIAL DIAGNOSTICS
#
# P1: 1985-1989
# P2: 2014-2017
#
# Moran's I:
# - Queen contiguity
# - 8 nearest neighbours
# - 999 random permutations
#
# Scenarios:
# - All 557 valid cells
# - Cells with Landsat coverage >= 80% in both periods
#
# Models:
# - CORINE
# - Multispectral
# - Full
#
# Also tests spatial autocorrelation in the observed
# temporal bird Jaccard dissimilarity.
#
# Important:
# Moran permutation p-values are diagnostic and approximate.
# They do not automatically correct regression inference.
#
# Existing models and results are not overwritten.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting temporal spatial diagnostics...")

N_PERMUTATIONS <- 999L
K_NEIGHBOURS <- 8L
RANDOM_SEED <- 123L
COVERAGE_THRESHOLD <- 0.80

diagnostic_output_dir <- file.path(
  dir_output,
  "temporal_spatial_diagnostics"
)

diagnostic_table_dir <- file.path(
  dir_tables,
  "temporal_spatial_diagnostics"
)

diagnostic_figure_dir <- file.path(
  dir_figures,
  "temporal_spatial_diagnostics"
)

for (path in c(
  diagnostic_output_dir,
  diagnostic_table_dir,
  diagnostic_figure_dir
)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOAD DATA AND PREVIOUSLY FITTED MODELS
# =============================================================================

grid <- readRDS(
  file.path(
    dir_grid_processed,
    "grid_10km.rds"
  )
)

temporal_df <- readRDS(
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  )
)

models_all <- readRDS(
  file.path(
    dir_output,
    "models",
    "temporal_lm_models_P1_P2.rds"
  )
)

models_80 <- readRDS(
  file.path(
    dir_output,
    "models",
    "temporal_lm_models_coverage80_P1_P2.rds"
  )
)

if (!inherits(grid, "sf")) {
  stop("The grid must be an sf object.")
}

grid$siteID <- as.character(grid$siteID)
temporal_df$siteID <- as.character(temporal_df$siteID)

if (
  anyNA(grid$siteID) ||
  anyNA(temporal_df$siteID) ||
  anyDuplicated(grid$siteID) > 0L ||
  anyDuplicated(temporal_df$siteID) > 0L
) {
  stop("Invalid or duplicated siteID values.")
}

required_columns <- c(
  "siteID",
  "temporal_jaccard_birds",
  "valid_fraction_P1",
  "valid_fraction_P2"
)

if (!all(required_columns %in% names(temporal_df))) {
  stop("Missing temporal data columns.")
}

required_models <- c(
  "corine",
  "spectral",
  "full"
)

if (
  !all(required_models %in% names(models_all)) ||
  !all(required_models %in% names(models_80))
) {
  stop("Missing previously fitted temporal models.")
}

if (is.na(sf::st_crs(grid))) {
  stop("Grid coordinate reference system is missing.")
}


# =============================================================================
# 2. DEFINE ANALYSIS SCENARIOS
# =============================================================================

temporal_df_80 <- temporal_df %>%
  dplyr::filter(
    !is.na(valid_fraction_P1),
    !is.na(valid_fraction_P2),
    valid_fraction_P1 >= COVERAGE_THRESHOLD,
    valid_fraction_P2 >= COVERAGE_THRESHOLD
  )

scenarios <- list(
  all_557 = list(
    data = temporal_df,
    models = models_all
  ),
  
  coverage_80 = list(
    data = temporal_df_80,
    models = models_80
  )
)

message("Main cells: ", nrow(temporal_df))
message("Coverage >=80% cells: ", nrow(temporal_df_80))


# =============================================================================
# 3. SPATIAL NEIGHBOUR DEFINITIONS
# =============================================================================

build_spatial_neighbours <- function(
    spatial_data,
    k = 8L
) {
  
  spatial_data <- sf::st_transform(
    spatial_data,
    3035
  )
  
  spatial_data <- sf::st_make_valid(
    spatial_data
  )
  
  n <- nrow(spatial_data)
  
  if (n <= k) {
    stop("Too few sites for k-nearest neighbours.")
  }
  
  # 3A. Queen contiguity.
  #
  # st_touches identifies boundaries that touch
  # without overlapping polygon interiors.
  
  queen <- sf::st_touches(
    sf::st_geometry(spatial_data)
  )
  
  queen <- lapply(
    queen,
    as.integer
  )
  
  # 3B. Eight nearest neighbours.
  #
  # Distances between projected geometric centroids.
  # The nearest-neighbour graph is directed:
  # a site can be among another site's nearest
  # neighbours without the relationship being reciprocal.
  
  centroids <- sf::st_centroid(
    sf::st_geometry(spatial_data)
  )
  
  coordinates <- sf::st_coordinates(
    centroids
  )
  
  distance_matrix <- as.matrix(
    stats::dist(
      coordinates[, 1:2, drop = FALSE]
    )
  )
  
  diag(distance_matrix) <- Inf
  
  knn <- lapply(
    seq_len(n),
    function(i) {
      order(
        distance_matrix[i, ],
        seq_len(n)
      )[seq_len(k)]
    }
  )
  
  # Ensure valid neighbour indices.
  
  check_neighbours <- function(nb) {
    
    if (length(nb) != n) {
      stop("Incorrect number of neighbour lists.")
    }
    
    for (i in seq_len(n)) {
      
      ids <- nb[[i]]
      
      if (
        anyNA(ids) ||
        any(ids < 1L | ids > n) ||
        any(ids == i) ||
        anyDuplicated(ids) > 0L
      ) {
        stop("Invalid spatial neighbour relationships.")
      }
    }
  }
  
  check_neighbours(queen)
  check_neighbours(knn)
  
  list(
    queen = queen,
    knn8 = knn,
    projected_geometry = spatial_data
  )
}


# =============================================================================
# 4. GLOBAL MORAN'S I
# =============================================================================

# Row-standardised weights:
#
# w_ij = 1 / number_of_neighbours_i
#
# Moran's I = (n / S0) *
#             sum_i sum_j w_ij z_i z_j /
#             sum_i z_i^2
#
# z_i = value_i - mean(value)
#
# For row-standardised weights with no isolated
# sites, S0 = n.
#
# The function below also handles isolated
# sites by setting their spatial lag to zero.

moran_statistic <- function(
    values,
    neighbours
) {
  
  values <- as.numeric(values)
  
  n <- length(values)
  
  if (
    length(neighbours) != n ||
    any(!is.finite(values))
  ) {
    stop("Invalid values or neighbour list.")
  }
  
  neighbour_counts <- lengths(neighbours)
  
  active <- which(neighbour_counts > 0L)
  
  if (length(active) < 3L) {
    stop("Too few sites with neighbours.")
  }
  
  z <- values - mean(values)
  
  denominator <- sum(z^2)
  
  if (
    !is.finite(denominator) ||
    denominator <= 0
  ) {
    stop("Variable has zero or invalid variance.")
  }
  
  edge_i <- rep(
    seq_len(n),
    times = neighbour_counts
  )
  
  edge_j <- unlist(
    neighbours,
    use.names = FALSE
  )
  
  weights <- 1 / neighbour_counts[edge_i]
  
  s0 <- sum(weights)
  
  numerator <- sum(
    weights * z[edge_i] * z[edge_j]
  )
  
  (n / s0) * numerator / denominator
}


# =============================================================================
# 5. PERMUTATION TEST
# =============================================================================

moran_permutation_test <- function(
    values,
    neighbours,
    nperm = 999L
) {
  
  values <- as.numeric(values)
  
  observed <- moran_statistic(
    values,
    neighbours
  )
  
  n <- length(values)
  
  expected <- -1 / (n - 1)
  
  permutation_values <- replicate(
    nperm,
    moran_statistic(
      sample(values),
      neighbours
    )
  )
  
  # One-sided p-value for positive
  # spatial autocorrelation.
  
  p_positive <- (
    1 + sum(permutation_values >= observed)
  ) / (nperm + 1)
  
  # One-sided p-value for negative
  # spatial autocorrelation.
  
  p_negative <- (
    1 + sum(permutation_values <= observed)
  ) / (nperm + 1)
  
  # Two-sided test centred on the
  # empirical randomisation distribution.
  
  null_center <- mean(permutation_values)
  
  p_two_sided <- (
    1 + sum(
      abs(permutation_values - null_center) >=
        abs(observed - null_center)
    )
  ) / (nperm + 1)
  
  tibble::tibble(
    moran_I = observed,
    expected_I = expected,
    null_mean_I = null_center,
    null_sd_I = stats::sd(permutation_values),
    p_positive = p_positive,
    p_negative = p_negative,
    p_two_sided = p_two_sided,
    n_permutations = nperm,
    n_sites = n,
    n_isolated = sum(lengths(neighbours) == 0L)
  )
}


# =============================================================================
# 6. MODEL RESIDUALS
# =============================================================================

# Predictions are calculated on the matching
# scenario data frame in its original row order.
#
# The regression models are not refitted.

get_model_residuals <- function(
    model,
    data
) {
  
  if (!inherits(model, "lm")) {
    stop("Expected an lm model.")
  }
  
  if (stats::nobs(model) != nrow(data)) {
    stop(
      "Model observation count does not match ",
      "the scenario data."
    )
  }
  
  predicted <- as.numeric(
    stats::predict(
      model,
      newdata = data
    )
  )
  
  observed <- data$temporal_jaccard_birds
  
  residual_values <- observed - predicted
  
  if (
    length(residual_values) != nrow(data) ||
    any(!is.finite(residual_values))
  ) {
    stop("Invalid model residuals.")
  }
  
  # Check consistency with the saved fitted model.
  # This is intended to catch an incorrect
  # pairing of model objects and data.
  
  fitted_residuals <- as.numeric(
    stats::residuals(model)
  )
  
  if (
    !isTRUE(
      all.equal(
        residual_values,
        fitted_residuals,
        tolerance = 1e-8,
        check.attributes = FALSE
      )
    )
  ) {
    stop(
      "Saved model residuals do not match ",
      "the current scenario data order."
    )
  }
  
  residual_values
}


# =============================================================================
# 7. RUN DIAGNOSTICS
# =============================================================================

set.seed(RANDOM_SEED)

results_list <- list()
residual_data_list <- list()
neighbour_summary_list <- list()

for (scenario_name in names(scenarios)) {
  
  message("------------------------------------------")
  message("Scenario: ", scenario_name)
  
  scenario <- scenarios[[scenario_name]]
  
  data <- scenario$data
  models <- scenario$models
  
  n <- nrow(data)
  
  idx <- match(
    data$siteID,
    grid$siteID
  )
  
  if (anyNA(idx)) {
    stop(
      "Grid alignment failed: ",
      scenario_name
    )
  }
  
  spatial_data <- grid[
    idx,
    ,
    drop = FALSE
  ]
  
  if (!identical(
    as.character(spatial_data$siteID),
    data$siteID
  )) {
    stop("Spatial data are not aligned.")
  }
  
  neighbours <- build_spatial_neighbours(
    spatial_data,
    k = K_NEIGHBOURS
  )
  
  neighbour_sets <- neighbours[
    c("queen", "knn8")
  ]
  
  # Check consistency with the preceding
  # queen-neighbour spatial analysis.
  #
  # The 557-cell grid previously produced
  # 4124 directed queen links.
  
  if (scenario_name == "all_557") {
    
    n_queen_links <- sum(
      lengths(neighbour_sets$queen)
    )
    
    message(
      "Directed queen-neighbour links: ",
      n_queen_links
    )
    
    if (n_queen_links != 4124L) {
      warning(
        "Queen neighbour graph differs from ",
        "the earlier 4124-link analysis. ",
        "Check grid geometry and predicates."
      )
    }
  }
  
  # Record graph characteristics.
  
  for (neighbour_type in names(neighbour_sets)) {
    
    counts <- lengths(
      neighbour_sets[[neighbour_type]]
    )
    
    neighbour_summary_list[[
      paste(scenario_name, neighbour_type, sep = "_")
    ]] <- tibble::tibble(
      scenario = scenario_name,
      neighbour_type = neighbour_type,
      n_sites = n,
      directed_links = sum(counts),
      mean_neighbours = mean(counts),
      min_neighbours = min(counts),
      max_neighbours = max(counts),
      isolated_sites = sum(counts == 0L)
    )
  }
  
  # Construct observed and residual variables.
  
  variables <- list(
    observed_turnover =
      data$temporal_jaccard_birds,
    
    residual_corine =
      get_model_residuals(
        models$corine,
        data
      ),
    
    residual_spectral =
      get_model_residuals(
        models$spectral,
        data
      ),
    
    residual_full =
      get_model_residuals(
        models$full,
        data
      )
  )
  
  residual_data_list[[scenario_name]] <-
    tibble::tibble(
      siteID = data$siteID,
      scenario = scenario_name,
      observed_turnover =
        variables$observed_turnover,
      residual_corine =
        variables$residual_corine,
      residual_spectral =
        variables$residual_spectral,
      residual_full =
        variables$residual_full
    )
  
  for (neighbour_type in names(neighbour_sets)) {
    
    nb <- neighbour_sets[[neighbour_type]]
    
    for (variable_name in names(variables)) {
      
      message(
        "Moran test: ",
        scenario_name, " / ",
        neighbour_type, " / ",
        variable_name
      )
      
      test <- moran_permutation_test(
        values = variables[[variable_name]],
        neighbours = nb,
        nperm = N_PERMUTATIONS
      )
      
      test <- test %>%
        dplyr::mutate(
          scenario = scenario_name,
          neighbour_type = neighbour_type,
          variable = variable_name,
          .before = 1
        )
      
      key <- paste(
        scenario_name,
        neighbour_type,
        variable_name,
        sep = "__"
      )
      
      results_list[[key]] <- test
    }
  }
}


# =============================================================================
# 8. ASSEMBLE RESULT TABLES
# =============================================================================

moran_results <- dplyr::bind_rows(
  results_list
)

neighbour_summary <- dplyr::bind_rows(
  neighbour_summary_list
)

all_residuals <- dplyr::bind_rows(
  residual_data_list
)

moran_results <- moran_results %>%
  dplyr::mutate(
    positive_autocorrelation_p05 =
      moran_I > null_mean_I &
      p_positive <= 0.05,
    
    two_sided_p05 =
      p_two_sided <= 0.05
  )

message("==========================================")
message("TEMPORAL MORAN'S I RESULTS")
message("==========================================")

print(
  moran_results %>%
    dplyr::select(
      scenario,
      neighbour_type,
      variable,
      n_sites,
      moran_I,
      p_positive,
      p_two_sided,
      n_isolated
    ),
  n = Inf,
  width = Inf
)


# =============================================================================
# 9. SAVE RESULTS
# =============================================================================

readr::write_csv(
  moran_results,
  file.path(
    diagnostic_table_dir,
    "temporal_moran_results.csv"
  )
)

readr::write_csv(
  neighbour_summary,
  file.path(
    diagnostic_table_dir,
    "temporal_neighbour_summary.csv"
  )
)

readr::write_csv(
  all_residuals,
  file.path(
    diagnostic_table_dir,
    "temporal_model_residuals.csv"
  )
)

saveRDS(
  list(
    moran_results = moran_results,
    neighbour_summary = neighbour_summary,
    residuals = all_residuals
  ),
  file.path(
    diagnostic_output_dir,
    "temporal_spatial_diagnostics.rds"
  )
)


# =============================================================================
# 10. PLOT FULL-MODEL SPATIAL RESIDUALS
# =============================================================================

for (scenario_name in names(scenarios)) {
  
  data <- scenarios[[scenario_name]]$data
  
  residuals_df <-
    residual_data_list[[scenario_name]]
  
  idx <- match(
    residuals_df$siteID,
    grid$siteID
  )
  
  spatial_plot_data <- grid[
    idx,
    ,
    drop = FALSE
  ]
  
  spatial_plot_data$residual_full <-
    residuals_df$residual_full
  
  plot_residuals <- ggplot2::ggplot(
    spatial_plot_data
  ) +
    ggplot2::geom_sf(
      ggplot2::aes(
        fill = residual_full
      ),
      colour = NA
    ) +
    ggplot2::scale_fill_gradient2(
      midpoint = 0,
      name = "Residual"
    ) +
    ggplot2::labs(
      title = paste(
        "Temporal turnover - full LM residuals",
        scenario_name
      ),
      subtitle = "Bird Jaccard P1-P2"
    ) +
    ggplot2::theme_void(
      base_size = 12
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right"
    )
  
  ggplot2::ggsave(
    filename = file.path(
      diagnostic_figure_dir,
      paste0(
        "temporal_residual_map_",
        scenario_name,
        ".png"
      )
    ),
    plot = plot_residuals,
    width = 8,
    height = 6,
    dpi = 300
  )
}


# =============================================================================
# 11. GRAPHICAL COMPARISON OF MORAN'S I
# =============================================================================

moran_plot_data <- moran_results %>%
  dplyr::mutate(
    variable = factor(
      variable,
      levels = c(
        "observed_turnover",
        "residual_corine",
        "residual_spectral",
        "residual_full"
      ),
      labels = c(
        "Observed turnover",
        "CORINE residuals",
        "Landsat residuals",
        "Full-model residuals"
      )
    )
  )

moran_plot <- ggplot2::ggplot(
  moran_plot_data,
  ggplot2::aes(
    x = variable,
    y = moran_I
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_point(
    size = 2.4
  ) +
  ggplot2::facet_grid(
    scenario ~ neighbour_type
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Spatial autocorrelation of temporal turnover",
    subtitle = "Global Moran's I; two neighbourhood definitions",
    x = NULL,
    y = "Moran's I"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  )

ggplot2::ggsave(
  filename = file.path(
    diagnostic_figure_dir,
    "temporal_moran_comparison.png"
  ),
  plot = moran_plot,
  width = 11,
  height = 7,
  dpi = 300
)


# =============================================================================
# 12. SAVE SETTINGS
# =============================================================================

settings <- list(
  periods = c(
    P1 = "1985-1989",
    P2 = "2014-2017"
  ),
  neighbourhoods = c(
    "queen_contiguity",
    "8_nearest_neighbours"
  ),
  k_neighbours = K_NEIGHBOURS,
  n_permutations = N_PERMUTATIONS,
  random_seed = RANDOM_SEED,
  coverage_threshold = COVERAGE_THRESHOLD,
  permutation_inference = paste(
    "Diagnostic randomisation tests;",
    "not spatially corrected regression inference"
  )
)

saveRDS(
  settings,
  file.path(
    diagnostic_output_dir,
    "temporal_spatial_diagnostic_settings.rds"
  )
)

message("==========================================")
message("TEMPORAL SPATIAL DIAGNOSTICS COMPLETED")
message("==========================================")

message(
  "Tables: ",
  diagnostic_table_dir
)

message(
  "Figures: ",
  diagnostic_figure_dir
)

message(
  "Saved output: ",
  diagnostic_output_dir
)
