
# =============================================================================
# 06C_temporal_spatial_error_model.R
#
# ZENODO - TEMPORAL SPATIAL ERROR MODELS (SEM)
#
# Bird atlas:
# P1 = 1985-1989
# P2 = 2014-2017
#
# RESPONSE:
# Temporal binary Jaccard dissimilarity of breeding birds.
#
# PREDICTORS:
# Temporal CORINE Bray-Curtis dissimilarity.
# Temporal Landsat Bray-Curtis dissimilarity.
#
# SPATIAL MODEL:
# y = X beta + u
# u = lambda * W * u + epsilon
#
# W: Row-standardized Queen adjacency matrix.
#
# Two scenarios:
# 1. All 557 valid atlas cells
# 2. At least 80% Landsat coverage in both periods
#
# Per scenario:
# - OLS baseline and full models, for reference
# - SEM baseline: CORINE
# - SEM full: CORINE + Landsat
# - Likelihood-ratio comparison
# - Landsat coefficient and Wald 95% CI
# - Moran's I of raw regression residuals
# - Moran's I of SEM spatial innovations
# - Queen and kNN8 neighbourhood diagnostics
#
# No previously saved Zenodo results are overwritten.
#
# Important:
# - SEM adjusts for spatial error dependence, not causal confounding.
# - Likelihood-ratio inference assumes the specified SEM is adequate.
# - Residual permutation tests are descriptive diagnostics.
# - Radiometric TM-OLI limitations remain relevant.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "sf",
  "spdep",
  "spatialreg",
  "dplyr",
  "tibble",
  "readr",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Install missing packages first: ",
    paste(missing_packages, collapse = ", "),
    "\nFor example: install.packages(c(",
    paste(
      sprintf('"%s"', missing_packages),
      collapse = ", "
    ),
    "))"
  )
}

message("Starting Zenodo temporal spatial error analysis...")

COVERAGE_THRESHOLD <- 0.80
N_PERMUTATIONS <- 999L
K_NEIGHBOURS <- 8L
RANDOM_SEED <- 123L

set.seed(RANDOM_SEED)

output_dir <- file.path(
  dir_output,
  "temporal_sem"
)

table_dir <- file.path(
  dir_tables,
  "temporal_sem"
)

figure_dir <- file.path(
  dir_figures,
  "temporal_sem"
)

for (path in c(
  output_dir,
  table_dir,
  figure_dir
)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOAD ZENODO DATA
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
  stop("Grid CRS is missing.")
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
  "temporal_bc_corine",
  "temporal_spectral_dissim",
  "valid_fraction_P1",
  "valid_fraction_P2"
)

if (!all(required_columns %in% names(temporal_df))) {
  stop("Missing temporal model columns.")
}

numeric_columns <- setdiff(
  required_columns,
  "siteID"
)

if (
  any(!is.finite(as.matrix(
    temporal_df[
      ,
      numeric_columns,
      drop = FALSE
    ]
  )))
) {
  stop("Missing or non-finite numeric values.")
}

dissimilarity_columns <- c(
  "temporal_jaccard_birds",
  "temporal_bc_corine",
  "temporal_spectral_dissim"
)

dissimilarity_values <- as.matrix(
  temporal_df[
    ,
    dissimilarity_columns,
    drop = FALSE
  ]
)

if (
  any(dissimilarity_values < 0) ||
  any(dissimilarity_values > 1)
) {
  stop("Dissimilarity values outside [0,1].")
}

if (!all(temporal_df$siteID %in% grid$siteID)) {
  stop("Some temporal sites are missing from the grid.")
}


# =============================================================================
# 2. DEFINE BOTH SCENARIOS
# =============================================================================

scenarios <- list(
  all_557 = temporal_df,
  
  coverage_80 = temporal_df |>
    dplyr::filter(
      valid_fraction_P1 >= COVERAGE_THRESHOLD,
      valid_fraction_P2 >= COVERAGE_THRESHOLD
    )
)

message(
  "Main scenario: ",
  nrow(scenarios$all_557),
  " cells"
)

message(
  "Coverage scenario: ",
  nrow(scenarios$coverage_80),
  " cells"
)

if (nrow(scenarios$all_557) != 557L) {
  stop("Expected 557 cells in main scenario.")
}

if (nrow(scenarios$coverage_80) != 549L) {
  stop("Expected 549 cells in coverage scenario.")
}


# =============================================================================
# 3. SPATIAL NEIGHBOUR GRAPHS
# =============================================================================

build_neighbour_graphs <- function(spatial_grid) {
  
  spatial_grid <- sf::st_transform(
    spatial_grid,
    3035
  )
  
  spatial_grid <- sf::st_make_valid(
    spatial_grid
  )
  
  n <- nrow(spatial_grid)
  
  # Queen adjacency: exactly the same topological
  # predicate used in earlier Zenodo analyses.
  
  queen <- sf::st_touches(
    sf::st_geometry(spatial_grid)
  )
  
  queen <- lapply(
    queen,
    as.integer
  )
  
  # Confirm no islands.
  # A non-isolated graph is preferable here,
  # because row-standardized spatial errors
  # are directly interpretable for all sites.
  
  queen_counts <- lengths(queen)
  
  if (any(queen_counts == 0L)) {
    stop(
      "Queen graph contains isolated cells. ",
      "Do not silently change the SEM neighbourhood."
    )
  }
  
  # Confirm reciprocal Queen adjacency.
  
  for (i in seq_len(n)) {
    
    for (j in queen[[i]]) {
      
      if (!(i %in% queen[[j]])) {
        stop("Queen adjacency is not reciprocal.")
      }
      
    }
  }
  
  # Convert sf neighbour indices to the spdep
  # "nb" format.
  
  queen_nb <- queen
  
  class(queen_nb) <- "nb"
  
  attr(queen_nb, "region.id") <-
    as.character(spatial_grid$siteID)
  
  attr(queen_nb, "type") <- "queen"
  attr(queen_nb, "sym") <- TRUE
  
  attr(queen_nb, "call") <-
    match.call()
  
  # Row-standardized weight matrix.
  
  queen_listw <- spdep::nb2listw(
    queen_nb,
    style = "W",
    zero.policy = FALSE
  )
  
  # Eight nearest neighbours for an independent
  # diagnostic definition of neighbourhood.
  
  centroids <- suppressWarnings(
    sf::st_centroid(
      sf::st_geometry(spatial_grid)
    )
  )
  
  xy <- sf::st_coordinates(
    centroids
  )[, 1:2, drop = FALSE]
  
  if (
    any(!is.finite(xy)) ||
    n <= K_NEIGHBOURS
  ) {
    stop("Invalid centroid coordinates.")
  }
  
  distances <- as.matrix(
    stats::dist(xy)
  )
  
  diag(distances) <- Inf
  
  knn <- lapply(
    seq_len(n),
    function(i) {
      order(
        distances[i, ],
        seq_len(n)
      )[seq_len(K_NEIGHBOURS)]
    }
  )
  
  list(
    queen = queen,
    queen_listw = queen_listw,
    knn8 = knn,
    queen_links = sum(queen_counts),
    queen_min = min(queen_counts),
    queen_max = max(queen_counts)
  )
}


# =============================================================================
# 4. GLOBAL MORAN'S I
# =============================================================================

prepare_moran_graph <- function(neighbours) {
  
  n <- length(neighbours)
  
  counts <- lengths(neighbours)
  
  if (any(counts == 0L)) {
    stop("Moran graph contains isolated cells.")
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
    stop("Invalid neighbour graph.")
  }
  
  weights <- 1 / counts[edge_i]
  
  list(
    n = n,
    edge_i = edge_i,
    edge_j = edge_j,
    weights = weights,
    S0 = sum(weights)
  )
}


calculate_moran <- function(
    values,
    graph
) {
  
  values <- as.numeric(values)
  
  if (
    length(values) != graph$n ||
    any(!is.finite(values))
  ) {
    stop("Invalid Moran values.")
  }
  
  z <- values - mean(values)
  
  denominator <- sum(z^2)
  
  if (
    !is.finite(denominator) ||
    denominator <= 0
  ) {
    stop("Cannot calculate Moran's I.")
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


moran_permutation_test <- function(
    values,
    graph,
    nperm = N_PERMUTATIONS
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
    
    n_permutations = nperm
  )
}


# =============================================================================
# 5. DEFINE MODEL FORMULAE
# =============================================================================

formula_baseline <-
  temporal_jaccard_birds ~
  temporal_bc_corine

formula_full <-
  temporal_jaccard_birds ~
  temporal_bc_corine +
  temporal_spectral_dissim


# =============================================================================
# 6. FIT SEM AND OLS MODELS
# =============================================================================

fit_sem_models <- function(
    data,
    queen_listw
) {
  
  # Ordinary linear models are fitted only as
  # descriptive reference models.
  
  ols_baseline <- stats::lm(
    formula_baseline,
    data = data
  )
  
  ols_full <- stats::lm(
    formula_full,
    data = data
  )
  
  # Spatial Error Models fitted by maximum likelihood.
  #
  # The same spatial weights are used for both
  # models, allowing a nested likelihood comparison.
  
  sem_baseline <- spatialreg::errorsarlm(
    formula = formula_baseline,
    data = data,
    listw = queen_listw,
    method = "eigen",
    zero.policy = FALSE,
    na.action = stats::na.fail,
    quiet = TRUE
  )
  
  sem_full <- spatialreg::errorsarlm(
    formula = formula_full,
    data = data,
    listw = queen_listw,
    method = "eigen",
    zero.policy = FALSE,
    na.action = stats::na.fail,
    quiet = TRUE
  )
  
  models <- list(
    ols_baseline = ols_baseline,
    ols_full = ols_full,
    sem_baseline = sem_baseline,
    sem_full = sem_full
  )
  
  for (model_name in names(models)) {
    
    if (
      stats::nobs(models[[model_name]]) != nrow(data)
    ) {
      stop(
        "Model observations do not match: ",
        model_name
      )
    }
  }
  
  models
}


# =============================================================================
# 7. LANDSAT COEFFICIENT AND INFERENCE
# =============================================================================

extract_landsat_coefficient <- function(
    model,
    scenario_name
) {
  
  coefficient_name <- "temporal_spectral_dissim"
  
  beta <- model$coefficients
  
  variance_matrix <- stats::vcov(model)
  
  if (
    !(coefficient_name %in% names(beta)) ||
    !(coefficient_name %in% rownames(variance_matrix))
  ) {
    stop(
      "Cannot identify Landsat coefficient ",
      "or its covariance estimate."
    )
  }
  
  estimate <- as.numeric(
    beta[[coefficient_name]]
  )
  
  se <- sqrt(
    variance_matrix[
      coefficient_name,
      coefficient_name
    ]
  )
  
  if (
    !is.finite(estimate) ||
    !is.finite(se) ||
    se <= 0
  ) {
    stop("Invalid Landsat coefficient uncertainty.")
  }
  
  z_value <- estimate / se
  
  # Asymptotic normal (Wald) inference.
  
  p_wald <- 2 * stats::pnorm(
    abs(z_value),
    lower.tail = FALSE
  )
  
  ci_lower <- estimate -
    stats::qnorm(0.975) * se
  
  ci_upper <- estimate +
    stats::qnorm(0.975) * se
  
  tibble::tibble(
    scenario = scenario_name,
    coefficient = coefficient_name,
    estimate = estimate,
    std_error = se,
    z_value = z_value,
    p_wald = p_wald,
    ci_lower_95 = ci_lower,
    ci_upper_95 = ci_upper,
    ci_excludes_zero = (
      ci_lower > 0 ||
        ci_upper < 0
    )
  )
}


# =============================================================================
# 8. SEM RESIDUALS AND SPATIAL INNOVATIONS
# =============================================================================

# In the SEM:
#
# y = X beta + u
# u = lambda W u + epsilon
#
# Therefore:
#
# Raw regression residual:
# u_hat = y - X beta_hat
#
# Estimated spatial innovation:
# epsilon_hat = u_hat - lambda_hat W u_hat
#
# These are different diagnostics.
#
# The raw residual u can remain spatially structured
# even under a correctly specified SEM.
# The innovations epsilon should show substantially
# less spatial autocorrelation if the model fits.

extract_sem_residuals <- function(
    model,
    formula,
    data,
    queen_listw
) {
  
  X <- stats::model.matrix(
    formula,
    data = data
  )
  
  beta <- model$coefficients
  
  if (
    is.null(names(beta)) ||
    !all(colnames(X) %in% names(beta))
  ) {
    stop("SEM design matrix and coefficients differ.")
  }
  
  fitted_trend <- as.numeric(
    X %*% beta[colnames(X)]
  )
  
  observed <- data$temporal_jaccard_birds
  
  raw <- observed - fitted_trend
  
  lambda <- as.numeric(model$lambda)
  
  if (
    length(lambda) != 1L ||
    !is.finite(lambda)
  ) {
    stop("Invalid SEM lambda.")
  }
  
  spatial_lag_raw <- as.numeric(
    spdep::lag.listw(
      queen_listw,
      raw,
      zero.policy = FALSE
    )
  )
  
  innovations <- raw -
    lambda * spatial_lag_raw
  
  if (
    any(!is.finite(raw)) ||
    any(!is.finite(innovations))
  ) {
    stop("Non-finite SEM residuals or innovations.")
  }
  
  list(
    fitted_trend = fitted_trend,
    raw = raw,
    innovations = innovations
  )
}


# =============================================================================
# 9. FIT ALL SCENARIOS
# =============================================================================

model_summary_list <- list()
coefficient_list <- list()
likelihood_list <- list()
moran_list <- list()
residual_list <- list()
model_objects <- list()
graph_summary_list <- list()

for (scenario_name in names(scenarios)) {
  
  message("==================================================")
  message("SCENARIO: ", scenario_name)
  message("==================================================")
  
  data <- scenarios[[scenario_name]]
  
  grid_idx <- match(
    data$siteID,
    grid$siteID
  )
  
  if (anyNA(grid_idx)) {
    stop("Grid alignment failed.")
  }
  
  spatial_grid <- grid[
    grid_idx,
    ,
    drop = FALSE
  ]
  
  if (!identical(
    as.character(spatial_grid$siteID),
    data$siteID
  )) {
    stop("Spatial grid order does not match model data.")
  }
  
  neighbours <- build_neighbour_graphs(
    spatial_grid
  )
  
  message(
    "Queen directed links: ",
    neighbours$queen_links
  )
  
  if (
    scenario_name == "all_557" &&
    neighbours$queen_links != 4124L
  ) {
    stop(
      "The 557-cell Queen graph differs from ",
      "the previously verified 4124-link graph."
    )
  }
  
  graph_summary_list[[scenario_name]] <-
    tibble::tibble(
      scenario = scenario_name,
      n_sites = nrow(data),
      queen_directed_links = neighbours$queen_links,
      queen_min_neighbours = neighbours$queen_min,
      queen_max_neighbours = neighbours$queen_max
    )
  
  message("Fitting OLS and spatial error models...")
  
  models <- fit_sem_models(
    data = data,
    queen_listw = neighbours$queen_listw
  )
  
  model_objects[[scenario_name]] <- models
  
  # Save fitted models separately for each scenario.
  
  saveRDS(
    models,
    file.path(
      output_dir,
      paste0(
        "temporal_sem_models_",
        scenario_name,
        ".rds"
      )
    )
  )
  
  # ---------------------------------------------------------------------------
  # 9A. Summarise model fit
  # ---------------------------------------------------------------------------
  
  sem_base <- models$sem_baseline
  sem_full <- models$sem_full
  
  ols_base <- models$ols_baseline
  ols_full <- models$ols_full
  
  model_summary_list[[scenario_name]] <-
    tibble::tibble(
      scenario = scenario_name,
      n_sites = nrow(data),
      
      ols_baseline_adjusted_r2 =
        summary(ols_base)$adj.r.squared,
      
      ols_full_adjusted_r2 =
        summary(ols_full)$adj.r.squared,
      
      sem_baseline_lambda =
        as.numeric(sem_base$lambda),
      
      sem_full_lambda =
        as.numeric(sem_full$lambda),
      
      sem_baseline_logLik =
        as.numeric(stats::logLik(sem_base)),
      
      sem_full_logLik =
        as.numeric(stats::logLik(sem_full)),
      
      sem_baseline_AIC =
        stats::AIC(sem_base),
      
      sem_full_AIC =
        stats::AIC(sem_full),
      
      delta_AIC_full_minus_baseline =
        stats::AIC(sem_full) -
        stats::AIC(sem_base)
    )
  
  # ---------------------------------------------------------------------------
  # 9B. Likelihood-ratio test
  # ---------------------------------------------------------------------------
  
  ll_baseline <- as.numeric(
    stats::logLik(sem_base)
  )
  
  ll_full <- as.numeric(
    stats::logLik(sem_full)
  )
  
  LR <- 2 * (
    ll_full - ll_baseline
  )
  
  if (LR < -1e-6) {
    stop(
      "Full SEM has substantially lower log-likelihood ",
      "than the nested baseline SEM."
    )
  }
  
  LR <- max(0, LR)
  
  p_LR <- stats::pchisq(
    LR,
    df = 1,
    lower.tail = FALSE
  )
  
  likelihood_list[[scenario_name]] <-
    tibble::tibble(
      scenario = scenario_name,
      n_sites = nrow(data),
      LR_statistic = LR,
      df = 1L,
      p_LR = p_LR,
      baseline_logLik = ll_baseline,
      full_logLik = ll_full,
      baseline_AIC = stats::AIC(sem_base),
      full_AIC = stats::AIC(sem_full),
      delta_AIC_full_minus_baseline =
        stats::AIC(sem_full) -
        stats::AIC(sem_base)
    )
  
  # ---------------------------------------------------------------------------
  # 9C. Landsat coefficient and confidence interval
  # ---------------------------------------------------------------------------
  
  coefficient_list[[scenario_name]] <-
    extract_landsat_coefficient(
      model = sem_full,
      scenario_name = scenario_name
    )
  
  # ---------------------------------------------------------------------------
  # 9D. Spatial residual diagnostics
  # ---------------------------------------------------------------------------
  
  moran_graphs <- list(
    queen = prepare_moran_graph(
      neighbours$queen
    ),
    
    knn8 = prepare_moran_graph(
      neighbours$knn8
    )
  )
  
  for (model_name in c(
    "baseline",
    "full"
  )) {
    
    model <- models[[
      paste0("sem_", model_name)
    ]]
    
    model_formula <- if (
      model_name == "baseline"
    ) {
      formula_baseline
    } else {
      formula_full
    }
    
    residuals_sem <- extract_sem_residuals(
      model = model,
      formula = model_formula,
      data = data,
      queen_listw = neighbours$queen_listw
    )
    
    residual_list[[
      paste(scenario_name, model_name, sep = "__")
    ]] <- tibble::tibble(
      scenario = scenario_name,
      model = model_name,
      siteID = data$siteID,
      observed = data$temporal_jaccard_birds,
      fitted_trend = residuals_sem$fitted_trend,
      raw_residual = residuals_sem$raw,
      innovation = residuals_sem$innovations
    )
    
    for (residual_type in c(
      "raw",
      "innovations"
    )) {
      
      values <- if (
        residual_type == "raw"
      ) {
        residuals_sem$raw
      } else {
        residuals_sem$innovations
      }
      
      for (graph_name in names(moran_graphs)) {
        
        test <- moran_permutation_test(
          values = values,
          graph = moran_graphs[[graph_name]],
          nperm = N_PERMUTATIONS
        )
        
        key <- paste(
          scenario_name,
          model_name,
          residual_type,
          graph_name,
          sep = "__"
        )
        
        moran_list[[key]] <- test |>
          dplyr::mutate(
            scenario = scenario_name,
            model = model_name,
            residual_type = residual_type,
            neighbour_type = graph_name,
            .before = 1
          )
      }
    }
  }
}


# =============================================================================
# 10. ASSEMBLE RESULTS
# =============================================================================

sem_model_summary <- dplyr::bind_rows(
  model_summary_list
)

sem_coefficients <- dplyr::bind_rows(
  coefficient_list
)

sem_likelihood_tests <- dplyr::bind_rows(
  likelihood_list
)

sem_moran_results <- dplyr::bind_rows(
  moran_list
)

sem_residuals <- dplyr::bind_rows(
  residual_list
)

sem_graph_summary <- dplyr::bind_rows(
  graph_summary_list
)


# =============================================================================
# 11. PRINT FINAL MODEL COMPARISON
# =============================================================================

message("==================================================")
message("SEM MODEL FIT")
message("==================================================")

print(
  sem_model_summary,
  n = Inf,
  width = Inf
)

message("==================================================")
message("LANDSAT COEFFICIENT AND 95% CI")
message("==================================================")

print(
  sem_coefficients,
  n = Inf,
  width = Inf
)

message("==================================================")
message("NESTED SEM LIKELIHOOD-RATIO TESTS")
message("==================================================")

print(
  sem_likelihood_tests,
  n = Inf,
  width = Inf
)

message("==================================================")
message("FULL SEM RESIDUAL DIAGNOSTICS")
message("==================================================")

print(
  sem_moran_results |>
    dplyr::filter(
      model == "full"
    ),
  n = Inf,
  width = Inf
)


# =============================================================================
# 12. SAVE ALL TABLES
# =============================================================================

readr::write_csv(
  sem_model_summary,
  file.path(
    table_dir,
    "temporal_sem_model_summary.csv"
  )
)

readr::write_csv(
  sem_coefficients,
  file.path(
    table_dir,
    "temporal_sem_landsat_coefficient.csv"
  )
)

readr::write_csv(
  sem_likelihood_tests,
  file.path(
    table_dir,
    "temporal_sem_likelihood_tests.csv"
  )
)

readr::write_csv(
  sem_moran_results,
  file.path(
    table_dir,
    "temporal_sem_moran_diagnostics.csv"
  )
)

readr::write_csv(
  sem_residuals,
  file.path(
    table_dir,
    "temporal_sem_residuals.csv"
  )
)

readr::write_csv(
  sem_graph_summary,
  file.path(
    table_dir,
    "temporal_sem_graph_summary.csv"
  )
)

saveRDS(
  list(
    model_summary = sem_model_summary,
    landsat_coefficients = sem_coefficients,
    likelihood_tests = sem_likelihood_tests,
    moran_diagnostics = sem_moran_results,
    graph_summary = sem_graph_summary
  ),
  file.path(
    output_dir,
    "temporal_sem_final_results.rds"
  )
)


# =============================================================================
# 13. FIGURE: LANDSAT COEFFICIENT WITH 95% CI
# =============================================================================

coefficient_plot <- ggplot2::ggplot(
  sem_coefficients,
  ggplot2::aes(
    x = scenario,
    y = estimate
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_pointrange(
    ggplot2::aes(
      ymin = ci_lower_95,
      ymax = ci_upper_95
    ),
    linewidth = 0.6
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Temporal Landsat association in spatial error models",
    subtitle = "Maximum-likelihood SEM; Wald 95% confidence intervals",
    x = NULL,
    y = "Landsat change coefficient"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  file.path(
    figure_dir,
    "temporal_sem_landsat_coefficient.png"
  ),
  plot = coefficient_plot,
  width = 8,
  height = 4,
  dpi = 300
)


# =============================================================================
# 14. FIGURE: SEM RESIDUAL AUTOCORRELATION
# =============================================================================

moran_plot_data <- sem_moran_results |>
  dplyr::filter(
    model == "full"
  ) |>
  dplyr::mutate(
    residual_type = factor(
      residual_type,
      levels = c(
        "raw",
        "innovations"
      ),
      labels = c(
        "Raw regression residuals",
        "SEM innovations"
      )
    )
  )

moran_plot <- ggplot2::ggplot(
  moran_plot_data,
  ggplot2::aes(
    x = residual_type,
    y = moran_I,
    shape = neighbour_type
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_point(
    size = 2.8,
    position = ggplot2::position_dodge(
      width = 0.35
    )
  ) +
  ggplot2::facet_wrap(
    ~ scenario
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Spatial autocorrelation before and after SEM filtering",
    subtitle = "Full temporal models",
    x = NULL,
    y = "Moran's I",
    shape = "Neighbourhood"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  )

ggplot2::ggsave(
  file.path(
    figure_dir,
    "temporal_sem_moran_diagnostics.png"
  ),
  plot = moran_plot,
  width = 10,
  height = 5,
  dpi = 300
)


# =============================================================================
# 15. SAVE ANALYSIS SETTINGS
# =============================================================================

settings <- list(
  atlas = "Zenodo 22958308",
  
  periods = c(
    P1 = "1985-1989",
    P2 = "2014-2017"
  ),
  
  response = "temporal_binary_Jaccard",
  
  baseline_predictors =
    "temporal_CORINE_Bray_Curtis",
  
  full_predictors = c(
    "temporal_CORINE_Bray_Curtis",
    "temporal_Landsat_Bray_Curtis"
  ),
  
  spatial_model = "Spatial Error Model",
  
  estimation = "maximum_likelihood",
  
  neighbourhood = "Queen_contiguity",
  
  weight_style = "row_standardized",
  
  coverage_threshold = COVERAGE_THRESHOLD,
  
  n_permutations = N_PERMUTATIONS,
  
  random_seed = RANDOM_SEED,
  
  notes = c(
    "SEM adjusts for spatial dependence of regression errors.",
    "SEM does not establish a causal environmental relationship.",
    "Landsat class labels are common across P1 and P2.",
    "Cross-sensor reflectance differences remain a limitation.",
    "Moran permutation results are descriptive diagnostics."
  )
)

saveRDS(
  settings,
  file.path(
    output_dir,
    "temporal_sem_analysis_settings.rds"
  )
)


# =============================================================================
# 16. FINAL REPORT
# =============================================================================

message("==================================================")
message("TEMPORAL SEM ANALYSIS COMPLETED")
message("==================================================")

message(
  "Scenarios: ",
  paste(names(scenarios), collapse = ", ")
)

message("Models saved in: ", output_dir)
message("Tables saved in: ", table_dir)
message("Figures saved in: ", figure_dir)

message("Previous Zenodo results remain unchanged.")
