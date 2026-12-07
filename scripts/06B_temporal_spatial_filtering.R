
# =============================================================================
# 06B_temporal_spatial_filtering.R
#
# ZENODO - TEMPORAL SPATIAL EIGENVECTOR FILTERING
#
# P1: 1985-1989
# P2: 2014-2017
#
# Objectives:
# 1. Control broad and intermediate spatial structure with Moran
#    eigenvector maps (MEM).
# 2. Compare temporal CORINE and Landsat contributions after
#    accounting for geographic structure.
# 3. Examine residual Moran's I.
# 4. Evaluate predictive improvement using geographic blocked CV.
#
# Important methodological decisions:
# - Spatial eigenvectors depend only on grid geometry.
# - Eigenvectors are NOT selected from bird residuals.
# - Predefined filter sizes: 0, 10, 20, 30 positive MEM axes.
# - No automatic choice using the outcome.
# - Queen graph is used to derive MEM.
# - Queen and kNN8 are used for residual diagnostics.
# - Two coverage scenarios: all valid cells and >=80% coverage.
# - Previous models and outputs are not overwritten.
#
# Interpretation:
# - Adjusted R2 differences are descriptive.
# - Standard lm p-values are NOT used for spatial inference.
# - Blocked CV is a predictive sensitivity analysis, not a fully
#   independent external validation.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting Zenodo temporal spatial filtering...")

MEM_COUNTS <- c(0L, 10L, 20L, 30L)

N_PERMUTATIONS <- 999L
K_NEIGHBOURS <- 8L
N_SPATIAL_FOLDS <- 5L
COVERAGE_THRESHOLD <- 0.80
RANDOM_SEED <- 123L

set.seed(RANDOM_SEED)

output_dir <- file.path(
  dir_output,
  "temporal_spatial_filtering"
)

table_dir <- file.path(
  dir_tables,
  "temporal_spatial_filtering"
)

figure_dir <- file.path(
  dir_figures,
  "temporal_spatial_filtering"
)

for (path in c(output_dir, table_dir, figure_dir)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. INPUT DATA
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

if (!inherits(grid, "sf")) {
  stop("Grid must be an sf object.")
}

if (is.na(sf::st_crs(grid))) {
  stop("Grid has no coordinate reference system.")
}

grid$siteID <- as.character(grid$siteID)
temporal_df$siteID <- as.character(temporal_df$siteID)

if (
  anyNA(grid$siteID) ||
  anyNA(temporal_df$siteID) ||
  anyDuplicated(grid$siteID) > 0L ||
  anyDuplicated(temporal_df$siteID) > 0L
) {
  stop("Invalid or duplicated site identifiers.")
}

required_variables <- c(
  "siteID",
  "temporal_jaccard_birds",
  "temporal_bc_corine",
  "temporal_spectral_dissim",
  "valid_fraction_P1",
  "valid_fraction_P2"
)

if (!all(required_variables %in% names(temporal_df))) {
  stop("Missing temporal model variables.")
}

numeric_variables <- setdiff(
  required_variables,
  "siteID"
)

if (
  any(!is.finite(as.matrix(
    temporal_df[
      ,
      numeric_variables,
      drop = FALSE
    ]
  )))
) {
  stop("Invalid numeric temporal data.")
}

if (
  any(as.matrix(
    temporal_df[
      ,
      c(
        "temporal_jaccard_birds",
        "temporal_bc_corine",
        "temporal_spectral_dissim"
      ),
      drop = FALSE
    ]
  ) < 0) ||
  any(as.matrix(
    temporal_df[
      ,
      c(
        "temporal_jaccard_birds",
        "temporal_bc_corine",
        "temporal_spectral_dissim"
      ),
      drop = FALSE
    ]
  ) > 1)
) {
  stop("Dissimilarity outside [0,1].")
}

if (!all(temporal_df$siteID %in% grid$siteID)) {
  stop("Some temporal sites are missing from the grid.")
}


# =============================================================================
# 2. ANALYSIS SCENARIOS
# =============================================================================

scenarios <- list(
  all_557 = temporal_df,
  
  coverage_80 = temporal_df %>%
    dplyr::filter(
      valid_fraction_P1 >= COVERAGE_THRESHOLD,
      valid_fraction_P2 >= COVERAGE_THRESHOLD
    )
)

for (scenario_name in names(scenarios)) {
  
  n <- nrow(scenarios[[scenario_name]])
  
  message(
    "Scenario ",
    scenario_name,
    ": ",
    n,
    " cells"
  )
  
  if (n <= max(MEM_COUNTS) + 10L) {
    stop("Too few sites for MEM model fitting.")
  }
  
}

if (nrow(scenarios$all_557) != 557L) {
  warning("Expected 557 cells in the main scenario.")
}

if (nrow(scenarios$coverage_80) != 549L) {
  warning("Expected 549 cells in coverage_80.")
}


# =============================================================================
# 3. CONSTRUCT SPATIAL NEIGHBOUR GRAPHS
# =============================================================================

build_neighbours <- function(spatial_data) {
  
  spatial_data <- sf::st_transform(
    spatial_data,
    3035
  )
  
  spatial_data <- sf::st_make_valid(
    spatial_data
  )
  
  n <- nrow(spatial_data)
  
  # Queen contiguity.
  queen <- sf::st_touches(
    sf::st_geometry(spatial_data)
  )
  
  queen <- lapply(queen, as.integer)
  
  # Projected centroids for the kNN graph and geographic CV.
  centroid_geometry <- suppressWarnings(
    sf::st_centroid(
      sf::st_geometry(spatial_data)
    )
  )
  
  coords <- sf::st_coordinates(
    centroid_geometry
  )[, 1:2, drop = FALSE]
  
  if (any(!is.finite(coords))) {
    stop("Invalid projected centroid coordinates.")
  }
  
  d <- as.matrix(stats::dist(coords))
  
  diag(d) <- Inf
  
  k <- min(K_NEIGHBOURS, n - 1L)
  
  knn <- lapply(
    seq_len(n),
    function(i) {
      order(
        d[i, ],
        seq_len(n)
      )[seq_len(k)]
    }
  )
  
  # Confirm Queen graph reciprocity.
  for (i in seq_len(n)) {
    
    for (j in queen[[i]]) {
      
      if (!(i %in% queen[[j]])) {
        stop("Queen adjacency is not symmetric.")
      }
      
    }
  }
  
  list(
    queen = queen,
    knn8 = knn,
    coordinates = coords
  )
}


# =============================================================================
# 4. CONSTRUCT MORAN EIGENVECTOR BASIS
# =============================================================================

# Let W be the binary, symmetric Queen adjacency matrix.
#
# H = I - 11'/n
#
# Moran eigenvectors are derived from:
#
# H W H
#
# Only strictly positive-eigenvalue axes are considered.
#
# Their ordering is determined by geometry, not by the
# response, regression residuals or predictor associations.

build_mem_basis <- function(queen) {
  
  n <- length(queen)
  
  W <- matrix(
    0,
    nrow = n,
    ncol = n
  )
  
  for (i in seq_len(n)) {
    
    if (length(queen[[i]]) > 0L) {
      
      W[i, queen[[i]]] <- 1
      
    }
  }
  
  if (!isTRUE(all.equal(
    W,
    t(W),
    tolerance = 0
  ))) {
    stop("Adjacency matrix is not symmetric.")
  }
  
  diag(W) <- 0
  
  H <- diag(n) - matrix(
    1 / n,
    nrow = n,
    ncol = n
  )
  
  centred_operator <- H %*% W %*% H
  
  centred_operator <- (
    centred_operator + t(centred_operator)
  ) / 2
  
  eig <- eigen(
    centred_operator,
    symmetric = TRUE
  )
  
  positive <- which(
    eig$values > 1e-8
  )
  
  if (length(positive) < max(MEM_COUNTS)) {
    stop(
      "Insufficient positive Moran eigenvectors: ",
      length(positive)
    )
  }
  
  m <- max(MEM_COUNTS)
  
  scores <- eig$vectors[
    ,
    positive[seq_len(m)],
    drop = FALSE
  ]
  
  colnames(scores) <- sprintf(
    "MEM_%02d",
    seq_len(m)
  )
  
  # Rescale to unit sample standard deviation.
  # This is not needed for OLS fit but makes coefficients
  # numerically easier to inspect.
  
  scores <- sweep(
    scores,
    2,
    apply(scores, 2, stats::sd),
    "/"
  )
  
  if (
    any(!is.finite(scores)) ||
    any(abs(colMeans(scores)) > 1e-6)
  ) {
    stop("Invalid MEM basis.")
  }
  
  list(
    scores = scores,
    eigenvalues = eig$values[positive[seq_len(m)]],
    n_positive = length(positive),
    adjacency = W
  )
}


# =============================================================================
# 5. FORMULAE AND REGRESSION MODELS
# =============================================================================

mem_columns <- function(n_mem) {
  
  if (n_mem == 0L) {
    return(character(0))
  }
  
  sprintf(
    "MEM_%02d",
    seq_len(n_mem)
  )
}

make_formula <- function(
    n_mem,
    include_spectral
) {
  
  terms <- c(
    "temporal_bc_corine",
    
    if (include_spectral) {
      "temporal_spectral_dissim"
    },
    
    mem_columns(n_mem)
  )
  
  stats::reformulate(
    termlabels = terms,
    response = "temporal_jaccard_birds"
  )
}

fit_pair_of_models <- function(data, n_mem) {
  
  baseline <- stats::lm(
    make_formula(
      n_mem,
      include_spectral = FALSE
    ),
    data = data
  )
  
  full <- stats::lm(
    make_formula(
      n_mem,
      include_spectral = TRUE
    ),
    data = data
  )
  
  if (
    stats::nobs(baseline) != nrow(data) ||
    stats::nobs(full) != nrow(data)
  ) {
    stop("Unexpected row exclusions in regression.")
  }
  
  list(
    baseline = baseline,
    full = full
  )
}


# =============================================================================
# 6. MORAN'S I AND PERMUTATION DIAGNOSTICS
# =============================================================================

# This calculation supports directed kNN lists and
# symmetric Queen neighbours using row-standardized weights.

prepare_moran_graph <- function(neighbours) {
  
  n <- length(neighbours)
  
  counts <- lengths(neighbours)
  
  if (any(counts == 0L)) {
    warning(
      "Isolated cells detected in Moran graph."
    )
  }
  
  edge_i <- rep(
    seq_len(n),
    times = counts
  )
  
  edge_j <- unlist(
    neighbours,
    use.names = FALSE
  )
  
  if (
    anyNA(edge_j) ||
    any(edge_j < 1L | edge_j > n) ||
    any(edge_i == edge_j)
  ) {
    stop("Invalid Moran graph edges.")
  }
  
  weights <- 1 / counts[edge_i]
  
  list(
    n = n,
    edge_i = edge_i,
    edge_j = edge_j,
    weights = weights,
    S0 = sum(weights),
    n_isolated = sum(counts == 0L)
  )
}

calculate_moran <- function(
    values,
    graph
) {
  
  z <- as.numeric(values) -
    mean(values)
  
  denominator <- sum(z^2)
  
  if (
    length(z) != graph$n ||
    denominator <= 0 ||
    !is.finite(denominator)
  ) {
    stop("Invalid Moran test variable.")
  }
  
  numerator <- sum(
    graph$weights *
      z[graph$edge_i] *
      z[graph$edge_j]
  )
  
  (
    graph$n / graph$S0
  ) * numerator / denominator
}

moran_test <- function(
    values,
    graph,
    nperm
) {
  
  observed <- calculate_moran(
    values,
    graph
  )
  
  null_values <- replicate(
    nperm,
    calculate_moran(
      sample(values),
      graph
    )
  )
  
  null_mean <- mean(null_values)
  
  tibble::tibble(
    moran_I = observed,
    null_mean_I = null_mean,
    
    p_positive = (
      1 + sum(null_values >= observed)
    ) / (nperm + 1),
    
    p_two_sided = (
      1 + sum(
        abs(null_values - null_mean) >=
          abs(observed - null_mean)
      )
    ) / (nperm + 1),
    
    n_isolated = graph$n_isolated
  )
}


# =============================================================================
# 7. GEOGRAPHICALLY BLOCKED VALIDATION
# =============================================================================

# Five bands based on projected x coordinate and
# five bands based on projected y coordinate.
#
# Test cells are held out completely for each fold.
# Training models are fitted only to training responses.
#
# The MEM basis is computed from all grid geometries.
# Thus this is a transductive geographic CV design.

make_geographic_folds <- function(coords) {
  
  if (nrow(coords) < N_SPATIAL_FOLDS) {
    stop("Insufficient cells for spatial folds.")
  }
  
  list(
    x = dplyr::ntile(
      rank(
        coords[, 1],
        ties.method = "first"
      ),
      N_SPATIAL_FOLDS
    ),
    
    y = dplyr::ntile(
      rank(
        coords[, 2],
        ties.method = "first"
      ),
      N_SPATIAL_FOLDS
    )
  )
}

run_blocked_cv <- function(
    data,
    geographic_folds,
    n_mem,
    scenario_name
) {
  
  predictions <- list()
  fold_summaries <- list()
  
  counter <- 0L
  
  for (axis_name in names(geographic_folds)) {
    
    fold_id <- geographic_folds[[axis_name]]
    
    for (fold in seq_len(N_SPATIAL_FOLDS)) {
      
      train <- data[
        fold_id != fold,
        ,
        drop = FALSE
      ]
      
      test <- data[
        fold_id == fold,
        ,
        drop = FALSE
      ]
      
      if (
        nrow(test) < 3L ||
        nrow(train) <= n_mem + 10L
      ) {
        stop("Invalid spatial CV split.")
      }
      
      models <- fit_pair_of_models(
        train,
        n_mem
      )
      
      observed <- test$temporal_jaccard_birds
      
      for (model_name in names(models)) {
        
        predicted <- as.numeric(
          stats::predict(
            models[[model_name]],
            newdata = test
          )
        )
        
        if (
          length(predicted) != nrow(test) ||
          any(!is.finite(predicted))
        ) {
          stop("Invalid held-out predictions.")
        }
        
        errors <- observed - predicted
        
        counter <- counter + 1L
        
        predictions[[counter]] <- tibble::tibble(
          scenario = scenario_name,
          n_mem = n_mem,
          axis = axis_name,
          fold = fold,
          model = model_name,
          siteID = test$siteID,
          observed = observed,
          predicted = predicted,
          error = errors
        )
        
        fold_summaries[[counter]] <- tibble::tibble(
          scenario = scenario_name,
          n_mem = n_mem,
          axis = axis_name,
          fold = fold,
          model = model_name,
          n_test = nrow(test),
          rmse = sqrt(mean(errors^2)),
          mae = mean(abs(errors))
        )
        
      }
    }
  }
  
  list(
    predictions = dplyr::bind_rows(predictions),
    fold_summary = dplyr::bind_rows(fold_summaries)
  )
}


# =============================================================================
# 8. RUN ALL SCENARIOS
# =============================================================================

model_summary_list <- list()
moran_results_list <- list()
cv_predictions_list <- list()
cv_folds_list <- list()
mem_eigenvalues_list <- list()
spatial_objects <- list()

for (scenario_name in names(scenarios)) {
  
  message("==================================================")
  message("Scenario: ", scenario_name)
  message("==================================================")
  
  scenario_data <- scenarios[[scenario_name]]
  
  grid_index <- match(
    scenario_data$siteID,
    grid$siteID
  )
  
  if (anyNA(grid_index)) {
    stop("Grid alignment failed.")
  }
  
  spatial_grid <- grid[
    grid_index,
    ,
    drop = FALSE
  ]
  
  if (!identical(
    as.character(spatial_grid$siteID),
    scenario_data$siteID
  )) {
    stop("Grid and temporal data are not aligned.")
  }
  
  neighbour_data <- build_neighbours(
    spatial_grid
  )
  
  mem_basis <- build_mem_basis(
    neighbour_data$queen
  )
  
  if (
    scenario_name == "all_557"
  ) {
    
    queen_links <- sum(
      lengths(neighbour_data$queen)
    )
    
    message(
      "Queen directed links: ",
      queen_links
    )
    
    if (queen_links != 4124L) {
      warning(
        "Expected 4124 Queen links from ",
        "the previous spatial analysis."
      )
    }
  }
  
  spatial_objects[[scenario_name]] <- list(
    siteID = scenario_data$siteID,
    eigenvectors = mem_basis$scores,
    eigenvalues = mem_basis$eigenvalues,
    queen = neighbour_data$queen,
    knn8 = neighbour_data$knn8
  )
  
  mem_eigenvalues_list[[scenario_name]] <-
    tibble::tibble(
      scenario = scenario_name,
      axis = colnames(mem_basis$scores),
      eigenvalue = mem_basis$eigenvalues,
      n_positive_eigenvalues = mem_basis$n_positive
    )
  
  data_mem <- cbind(
    scenario_data,
    as.data.frame(
      mem_basis$scores
    )
  )
  
  geographic_folds <- make_geographic_folds(
    neighbour_data$coordinates
  )
  
  moran_graphs <- list(
    queen = prepare_moran_graph(
      neighbour_data$queen
    ),
    
    knn8 = prepare_moran_graph(
      neighbour_data$knn8
    )
  )
  
  for (n_mem in MEM_COUNTS) {
    
    message(
      "Fitting models with ",
      n_mem,
      " spatial eigenvectors..."
    )
    
    models <- fit_pair_of_models(
      data_mem,
      n_mem
    )
    
    baseline <- models$baseline
    full <- models$full
    
    baseline_summary <- summary(baseline)
    full_summary <- summary(full)
    
    # Additional contribution of Landsat, conditional
    # on CORINE and the chosen spatial basis.
    
    delta_r2 <- (
      full_summary$r.squared -
        baseline_summary$r.squared
    )
    
    delta_adjusted_r2 <- (
      full_summary$adj.r.squared -
        baseline_summary$adj.r.squared
    )
    
    # Residual Moran's I is calculated for both models
    # under both neighbour definitions.
    
    for (model_name in names(models)) {
      
      residual_values <- as.numeric(
        stats::residuals(
          models[[model_name]]
        )
      )
      
      for (graph_name in names(moran_graphs)) {
        
        moran <- moran_test(
          values = residual_values,
          graph = moran_graphs[[graph_name]],
          nperm = N_PERMUTATIONS
        )
        
        key <- paste(
          scenario_name,
          n_mem,
          model_name,
          graph_name,
          sep = "__"
        )
        
        moran_results_list[[key]] <- moran %>%
          dplyr::mutate(
            scenario = scenario_name,
            n_mem = n_mem,
            model = model_name,
            neighbour_type = graph_name,
            .before = 1
          )
      }
    }
    
    model_summary_list[[
      paste(
        scenario_name,
        n_mem,
        sep = "__"
      )
    ]] <- tibble::tibble(
      scenario = scenario_name,
      n_sites = nrow(data_mem),
      n_mem = n_mem,
      
      baseline_r2 =
        baseline_summary$r.squared,
      
      full_r2 =
        full_summary$r.squared,
      
      baseline_adjusted_r2 =
        baseline_summary$adj.r.squared,
      
      full_adjusted_r2 =
        full_summary$adj.r.squared,
      
      delta_r2_landsat =
        delta_r2,
      
      delta_adjusted_r2_landsat =
        delta_adjusted_r2,
      
      baseline_aic =
        stats::AIC(baseline),
      
      full_aic =
        stats::AIC(full),
      
      delta_aic_full_minus_baseline =
        stats::AIC(full) -
        stats::AIC(baseline),
      
      spectral_coefficient =
        unname(
          stats::coef(full)[
            "temporal_spectral_dissim"
          ]
        )
    )
    
    # Save the two fitted models.
    # Scenario- and MEM-specific filenames prevent
    # modification of previous script outputs.
    
    model_filename <- sprintf(
      "temporal_mem_models_%s_%02d.rds",
      scenario_name,
      n_mem
    )
    
    saveRDS(
      models,
      file.path(
        output_dir,
        model_filename
      )
    )
    
    # Geographic held-out predictive evaluation.
    
    cv <- run_blocked_cv(
      data = data_mem,
      geographic_folds = geographic_folds,
      n_mem = n_mem,
      scenario_name = scenario_name
    )
    
    cv_predictions_list[[
      paste(scenario_name, n_mem, sep = "__")
    ]] <- cv$predictions
    
    cv_folds_list[[
      paste(scenario_name, n_mem, sep = "__")
    ]] <- cv$fold_summary
    
  }
}


# =============================================================================
# 9. ASSEMBLE MODEL COMPARISONS
# =============================================================================

model_comparison <- dplyr::bind_rows(
  model_summary_list
)

moran_results <- dplyr::bind_rows(
  moran_results_list
)

cv_predictions <- dplyr::bind_rows(
  cv_predictions_list
)

cv_folds <- dplyr::bind_rows(
  cv_folds_list
)

mem_eigenvalues <- dplyr::bind_rows(
  mem_eigenvalues_list
)

message("==================================================")
message("SPATIAL FILTERING: IN-SAMPLE COMPARISONS")
message("==================================================")

print(
  model_comparison %>%
    dplyr::select(
      scenario,
      n_sites,
      n_mem,
      baseline_adjusted_r2,
      full_adjusted_r2,
      delta_adjusted_r2_landsat,
      spectral_coefficient
    ),
  n = Inf,
  width = Inf
)


# =============================================================================
# 10. SUMMARISE RESIDUAL SPATIAL AUTOCORRELATION
# =============================================================================

moran_comparison <- moran_results %>%
  dplyr::select(
    scenario,
    n_mem,
    model,
    neighbour_type,
    moran_I,
    p_positive,
    p_two_sided,
    n_isolated
  )

message("==================================================")
message("SPATIAL FILTERING: MORAN'S I")
message("==================================================")

print(
  moran_comparison,
  n = Inf,
  width = Inf
)


# =============================================================================
# 11. SUMMARISE SPATIAL BLOCKED CROSS-VALIDATION
# =============================================================================

# Pooled RMSE weights test errors according to the
# number of held-out observations.
#
# Every cell is evaluated once in x-blocked CV
# and once in y-blocked CV.

cv_pooled <- cv_predictions %>%
  dplyr::group_by(
    scenario,
    n_mem,
    model
  ) %>%
  dplyr::summarise(
    n_test_predictions = dplyr::n(),
    pooled_rmse = sqrt(mean(error^2)),
    pooled_mae = mean(abs(error)),
    .groups = "drop"
  )

cv_wide <- cv_pooled %>%
  dplyr::select(
    scenario,
    n_mem,
    model,
    pooled_rmse,
    pooled_mae
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      pooled_rmse,
      pooled_mae
    )
  ) %>%
  dplyr::mutate(
    delta_rmse_landsat =
      pooled_rmse_baseline -
      pooled_rmse_full,
    
    relative_rmse_improvement_percent =
      100 *
      delta_rmse_landsat /
      pooled_rmse_baseline,
    
    delta_mae_landsat =
      pooled_mae_baseline -
      pooled_mae_full
  ) %>%
  dplyr::arrange(
    scenario,
    n_mem
  )

cv_fold_wide <- cv_folds %>%
  tidyr::pivot_wider(
    id_cols = c(
      scenario,
      n_mem,
      axis,
      fold,
      n_test
    ),
    names_from = model,
    values_from = c(
      rmse,
      mae
    )
  ) %>%
  dplyr::mutate(
    delta_rmse_landsat =
      rmse_baseline -
      rmse_full,
    
    landsat_improves =
      delta_rmse_landsat > 0
  )

cv_fold_consistency <- cv_fold_wide %>%
  dplyr::group_by(
    scenario,
    n_mem
  ) %>%
  dplyr::summarise(
    folds_evaluated = dplyr::n(),
    folds_improved = sum(
      landsat_improves
    ),
    mean_fold_delta_rmse = mean(
      delta_rmse_landsat
    ),
    .groups = "drop"
  )

cv_summary <- cv_wide %>%
  dplyr::left_join(
    cv_fold_consistency,
    by = c(
      "scenario",
      "n_mem"
    )
  )

message("==================================================")
message("SPATIALLY BLOCKED PREDICTION RESULTS")
message("==================================================")

print(
  cv_summary,
  n = Inf,
  width = Inf
)


# =============================================================================
# 12. SAVE ALL RESULTS
# =============================================================================

readr::write_csv(
  model_comparison,
  file.path(
    table_dir,
    "temporal_mem_model_comparison.csv"
  )
)

readr::write_csv(
  moran_comparison,
  file.path(
    table_dir,
    "temporal_mem_moran_results.csv"
  )
)

readr::write_csv(
  cv_summary,
  file.path(
    table_dir,
    "temporal_mem_spatial_cv_summary.csv"
  )
)

readr::write_csv(
  cv_fold_wide,
  file.path(
    table_dir,
    "temporal_mem_spatial_cv_folds.csv"
  )
)

readr::write_csv(
  cv_predictions,
  file.path(
    table_dir,
    "temporal_mem_spatial_cv_predictions.csv"
  )
)

readr::write_csv(
  mem_eigenvalues,
  file.path(
    table_dir,
    "temporal_mem_eigenvalues.csv"
  )
)

saveRDS(
  spatial_objects,
  file.path(
    output_dir,
    "temporal_mem_spatial_basis.rds"
  )
)

saveRDS(
  list(
    model_comparison = model_comparison,
    moran_results = moran_comparison,
    cv_summary = cv_summary,
    cv_folds = cv_fold_wide
  ),
  file.path(
    output_dir,
    "temporal_mem_analysis_results.rds"
  )
)


# =============================================================================
# 13. DIAGNOSTIC FIGURES
# =============================================================================

# A. Additional adjusted R2 from Landsat.

plot_r2 <- ggplot2::ggplot(
  model_comparison,
  ggplot2::aes(
    x = n_mem,
    y = 100 * delta_adjusted_r2_landsat,
    colour = scenario,
    group = scenario
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_line(
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    size = 2.5
  ) +
  ggplot2::scale_x_continuous(
    breaks = MEM_COUNTS
  ) +
  ggplot2::labs(
    title = "Additional temporal variation associated with Landsat",
    subtitle = "Conditional on CORINE and fixed spatial MEM filters",
    x = "Number of Moran eigenvectors",
    y = "Additional adjusted R-squared (percentage points)",
    colour = "Scenario"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  file.path(
    figure_dir,
    "temporal_mem_landsat_adjusted_r2.png"
  ),
  plot = plot_r2,
  width = 8,
  height = 5,
  dpi = 300
)


# B. Residual Moran's I for the full model.

plot_moran_data <- moran_comparison %>%
  dplyr::filter(
    model == "full"
  )

plot_moran <- ggplot2::ggplot(
  plot_moran_data,
  ggplot2::aes(
    x = n_mem,
    y = moran_I,
    colour = neighbour_type,
    group = neighbour_type
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_line(
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    size = 2.5
  ) +
  ggplot2::facet_wrap(
    ~ scenario
  ) +
  ggplot2::scale_x_continuous(
    breaks = MEM_COUNTS
  ) +
  ggplot2::labs(
    title = "Residual spatial autocorrelation after MEM filtering",
    subtitle = "Full temporal linear model",
    x = "Number of Moran eigenvectors",
    y = "Residual Moran's I",
    colour = "Neighbourhood"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  file.path(
    figure_dir,
    "temporal_mem_residual_moran.png"
  ),
  plot = plot_moran,
  width = 9,
  height = 5,
  dpi = 300
)


# C. Spatially blocked predictive improvement.

plot_cv <- ggplot2::ggplot(
  cv_summary,
  ggplot2::aes(
    x = n_mem,
    y = delta_rmse_landsat,
    colour = scenario,
    group = scenario
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_line(
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    size = 2.5
  ) +
  ggplot2::scale_x_continuous(
    breaks = MEM_COUNTS
  ) +
  ggplot2::labs(
    title = "Held-out benefit of temporal Landsat change",
    subtitle = paste(
      "Positive values indicate lower prediction error",
      "after adding Landsat"
    ),
    x = "Number of Moran eigenvectors",
    y = "Baseline RMSE - Full RMSE",
    colour = "Scenario"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  file.path(
    figure_dir,
    "temporal_mem_spatial_cv_improvement.png"
  ),
  plot = plot_cv,
  width = 8,
  height = 5,
  dpi = 300
)


# =============================================================================
# 14. SAVE SETTINGS
# =============================================================================

analysis_settings <- list(
  periods = c(
    P1 = "1985-1989",
    P2 = "2014-2017"
  ),
  
  filter_method =
    "Positive Moran eigenvectors of centered binary Queen adjacency",
  
  eigenvector_selection =
    "Fixed geometry-only ordering; no response-driven selection",
  
  n_mem_candidates = MEM_COUNTS,
  
  n_permutations = N_PERMUTATIONS,
  
  residual_neighbourhoods = c(
    "Queen",
    "kNN8"
  ),
  
  spatial_cv =
    "Five x-strips and five y-strips",
  
  cv_geometry =
    "Full study grid known; spatial eigenvectors transductive",
  
  coverage_threshold = COVERAGE_THRESHOLD,
  
  random_seed = RANDOM_SEED,
  
  inference_note = paste(
    "Descriptive adjustment and predictive sensitivity only.",
    "Ordinary lm p-values are not spatially corrected.",
    "Permutation Moran p-values are diagnostic."
  )
)

saveRDS(
  analysis_settings,
  file.path(
    output_dir,
    "temporal_mem_analysis_settings.rds"
  )
)


# =============================================================================
# 15. FINAL REPORT
# =============================================================================

message("==================================================")
message("TEMPORAL SPATIAL FILTERING COMPLETED")
message("==================================================")

message(
  "Main cells: ",
  nrow(scenarios$all_557)
)

message(
  "Coverage sensitivity cells: ",
  nrow(scenarios$coverage_80)
)

message(
  "Spatial filter sizes: ",
  paste(MEM_COUNTS, collapse = ", ")
)

message("Tables: ", table_dir)
message("Figures: ", figure_dir)
message("Models and RDS: ", output_dir)

message("Previous Zenodo results were not overwritten.")
