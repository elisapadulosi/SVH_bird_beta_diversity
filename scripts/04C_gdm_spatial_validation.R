
# =============================================================================
# 04C_gdm_spatial_validation.R
#
# SPATIAL CROSS-VALIDATION OF GENERALISED DISSIMILARITY MODELS
#
# Project:
# Spectral Variation Hypothesis and bird beta diversity
#
# Data:
# Czech Breeding Bird Atlas - Zenodo
# Period P2 (2014-2017)
#
# Purpose:
# Evaluate the out-of-sample predictive performance of GDM
# using 3, 5 and 8 PCA axes per environmental dataset.
#
# Models:
# 1. Geographic distance + CORINE PCA
# 2. Geographic distance + CORINE PCA + Landsat PCA
#
# Validation:
# - Five geographic folds along the X coordinate
# - Five geographic folds along the Y coordinate
# - Training and test cells are completely separate
# - Training pairs contain training cells only
# - Test pairs contain held-out cells only
# - PCA is fitted only using training cells
# - Held-out cells are projected onto training PCA axes
#
# Evaluation:
# - Out-of-sample RMSE
# - Out-of-sample MAE
# - Predictive R-squared relative to training mean
# - Incremental predictive value of Landsat
#
# IMPORTANT:
# The geographic folds are not independent replicates.
# This analysis is a spatial sensitivity and validation check.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting Zenodo GDM spatial validation...")

set.seed(123)

AXIS_VALUES <- c(3L, 5L, 8L)

N_FOLDS <- 5L

cv_dir <- file.path(
  dir_output,
  "gdm_spatial_validation"
)

cv_table_dir <- file.path(
  dir_tables,
  "gdm_spatial_validation"
)

dir.create(
  cv_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  cv_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 1. LOAD PAIRWISE AND ENVIRONMENTAL DATA
# =============================================================================

message("Loading Zenodo processed data...")

corine <- readRDS(
  file.path(
    dir_corine_processed,
    "corine_composition_P2.rds"
  )
)

spectral <- readRDS(
  file.path(
    dir_spectral_processed,
    "spectral_composition_P2.rds"
  )
)

pairs <- readRDS(
  file.path(
    dir_model_data,
    "pairwise_df_P2.rds"
  )
)

# Standardise identifiers.

corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)

pairs$site_i <- as.character(pairs$site_i)
pairs$site_j <- as.character(pairs$site_j)


# =============================================================================
# 2. CHECK REQUIRED VARIABLES
# =============================================================================

required_pair_columns <- c(
  "site_i",
  "site_j",
  "jaccard_birds",
  "x_i",
  "y_i",
  "x_j",
  "y_j"
)

if (!all(required_pair_columns %in% names(pairs))) {
  stop("Required pairwise columns are missing.")
}

for (data_name in c("corine", "spectral")) {
  
  dataset <- get(data_name)
  
  if (
    anyNA(dataset$siteID) ||
    anyDuplicated(dataset$siteID) > 0
  ) {
    stop(
      "Invalid site identifiers in ",
      data_name
    )
  }
}

if (
  anyNA(pairs[, required_pair_columns])
) {
  stop("Missing values in pairwise data.")
}

pair_numeric <- as.matrix(
  pairs[, c(
    "jaccard_birds",
    "x_i",
    "y_i",
    "x_j",
    "y_j"
  )]
)

if (any(!is.finite(pair_numeric))) {
  stop("Non-finite pairwise values.")
}

if (
  any(pairs$jaccard_birds < 0 |
      pairs$jaccard_birds > 1)
) {
  stop("Bird Jaccard dissimilarity must be in [0,1].")
}

if (any(pairs$site_i == pairs$site_j)) {
  stop("Self-comparisons found in pairwise data.")
}

sites <- sort(
  unique(
    c(
      pairs$site_i,
      pairs$site_j
    )
  )
)

n_sites <- length(sites)

if (n_sites != 557L) {
  stop(
    "Expected 557 grid cells; found ",
    n_sites
  )
}

expected_pairs <- choose(n_sites, 2)

if (nrow(pairs) != expected_pairs) {
  stop("Unexpected number of pairwise comparisons.")
}

# Verify that every unordered site pair appears once.

pair_keys <- paste(
  pmin(pairs$site_i, pairs$site_j),
  pmax(pairs$site_i, pairs$site_j),
  sep = "__"
)

if (anyDuplicated(pair_keys) > 0) {
  stop("Duplicated unordered site pairs detected.")
}

message("Valid cells: ", n_sites)

message(
  "Unique pairs: ",
  nrow(pairs)
)


# =============================================================================
# 3. PREPARE ENVIRONMENTAL MATRICES
# =============================================================================

corine_cols <- grep(
  "^corine_",
  names(corine),
  value = TRUE
)

spectral_cols <- sprintf(
  "spec_class_%02d",
  1:30
)

if (length(corine_cols) == 0L) {
  stop("No CORINE composition columns found.")
}

if (!all(spectral_cols %in% names(spectral))) {
  stop("Missing Landsat spectral class columns.")
}

corine_index <- match(
  sites,
  corine$siteID
)

spectral_index <- match(
  sites,
  spectral$siteID
)

if (
  anyNA(corine_index) ||
  anyNA(spectral_index)
) {
  stop("Environmental site alignment failed.")
}

corine_mat <- as.matrix(
  corine[
    corine_index,
    corine_cols,
    drop = FALSE
  ]
)

spectral_mat <- as.matrix(
  spectral[
    spectral_index,
    spectral_cols,
    drop = FALSE
  ]
)

storage.mode(corine_mat) <- "numeric"
storage.mode(spectral_mat) <- "numeric"

rownames(corine_mat) <- sites
rownames(spectral_mat) <- sites

if (
  any(!is.finite(corine_mat)) ||
  any(!is.finite(spectral_mat))
) {
  stop("Invalid environmental composition values.")
}

if (
  any(corine_mat < 0 | corine_mat > 1) ||
  any(spectral_mat < 0 | spectral_mat > 1)
) {
  stop("Environmental proportions outside [0,1].")
}

if (
  any(abs(rowSums(corine_mat) - 1) > 1e-4) ||
  any(abs(rowSums(spectral_mat) - 1) > 1e-4)
) {
  stop("Environmental proportions do not sum to one.")
}

message("Environmental composition matrices validated.")


# =============================================================================
# 4. RECOVER GEOGRAPHIC COORDINATES
# =============================================================================

# Recover one coordinate pair per cell from
# the already prepared pairwise dataset.
#
# Coordinates are projected EPSG:3035 coordinates
# used in the original pairwise analysis.

coords_i <- pairs %>%
  dplyr::transmute(
    siteID = site_i,
    x = x_i,
    y = y_i
  )

coords_j <- pairs %>%
  dplyr::transmute(
    siteID = site_j,
    x = x_j,
    y = y_j
  )

all_coords <- dplyr::bind_rows(
  coords_i,
  coords_j
)

# Check consistency of repeated site coordinates.

coordinate_check <- all_coords %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(
    n_x = dplyr::n_distinct(x),
    n_y = dplyr::n_distinct(y),
    .groups = "drop"
  )

if (
  any(coordinate_check$n_x != 1L) ||
  any(coordinate_check$n_y != 1L)
) {
  stop("Inconsistent coordinates for grid cells.")
}

site_coords <- all_coords %>%
  dplyr::distinct(
    siteID,
    .keep_all = TRUE
  ) %>%
  dplyr::arrange(
    match(siteID, sites)
  )

if (!identical(site_coords$siteID, sites)) {
  stop("Geographic coordinate alignment failed.")
}


# =============================================================================
# 5. CONSTRUCT SPATIAL CROSS-VALIDATION FOLDS
# =============================================================================

# Five contiguous strips along each coordinate axis.
#
# Equal-number geographic strips are used rather than
# a random allocation of individual grid cells.
#
# Each orientation is analysed separately:
# - X: west-east geographic blocking
# - Y: south-north geographic blocking

make_spatial_folds <- function(
    coordinates,
    axis,
    n_folds
) {
  
  ordered_sites <- order(
    coordinates[[axis]],
    coordinates$siteID
  )
  
  fold_number <- integer(
    nrow(coordinates)
  )
  
  fold_number[ordered_sites] <- ceiling(
    seq_len(nrow(coordinates)) *
      n_folds / nrow(coordinates)
  )
  
  tibble::tibble(
    siteID = coordinates$siteID,
    orientation = axis,
    fold = fold_number
  )
}

spatial_folds <- dplyr::bind_rows(
  make_spatial_folds(
    site_coords,
    axis = "x",
    n_folds = N_FOLDS
  ),
  make_spatial_folds(
    site_coords,
    axis = "y",
    n_folds = N_FOLDS
  )
)

fold_summary <- spatial_folds %>%
  dplyr::count(
    orientation,
    fold,
    name = "n_sites"
  )

message("Spatial fold summary:")

print(fold_summary)

if (
  nrow(fold_summary) != 2L * N_FOLDS ||
  any(fold_summary$n_sites < 3)
) {
  stop("Invalid spatial fold configuration.")
}

readr::write_csv(
  spatial_folds,
  file.path(
    cv_table_dir,
    "spatial_fold_assignments.csv"
  )
)

readr::write_csv(
  fold_summary,
  file.path(
    cv_table_dir,
    "spatial_fold_summary.csv"
  )
)


# =============================================================================
# 6. FIT PCA USING TRAINING CELLS ONLY
# =============================================================================

fit_training_pca <- function(
    train_sites,
    test_sites,
    n_axes
) {
  
  # Square-root transformation of compositional data.
  
  corine_train <- sqrt(
    corine_mat[
      train_sites,
      ,
      drop = FALSE
    ]
  )
  
  corine_test <- sqrt(
    corine_mat[
      test_sites,
      ,
      drop = FALSE
    ]
  )
  
  spectral_train <- sqrt(
    spectral_mat[
      train_sites,
      ,
      drop = FALSE
    ]
  )
  
  spectral_test <- sqrt(
    spectral_mat[
      test_sites,
      ,
      drop = FALSE
    ]
  )
  
  # PCA models are fitted using training cells only.
  
  pca_corine <- stats::prcomp(
    corine_train,
    center = TRUE,
    scale. = FALSE
  )
  
  pca_spectral <- stats::prcomp(
    spectral_train,
    center = TRUE,
    scale. = FALSE
  )
  
  if (
    n_axes > ncol(pca_corine$x) ||
    n_axes > ncol(pca_spectral$x)
  ) {
    stop("Insufficient PCA dimensions.")
  }
  
  axes <- seq_len(n_axes)
  
  # Training scores.
  
  corine_train_scores <- pca_corine$x[
    ,
    axes,
    drop = FALSE
  ]
  
  spectral_train_scores <- pca_spectral$x[
    ,
    axes,
    drop = FALSE
  ]
  
  # Project test cells onto training PCA axes.
  #
  # The PCA is never refitted using test cells.
  
  corine_test_scores <- stats::predict(
    pca_corine,
    newdata = corine_test
  )[
    ,
    axes,
    drop = FALSE
  ]
  
  spectral_test_scores <- stats::predict(
    pca_spectral,
    newdata = spectral_test
  )[
    ,
    axes,
    drop = FALSE
  ]
  
  # Predictor names.
  
  corine_names <- paste0(
    "corine_PC",
    axes
  )
  
  spectral_names <- paste0(
    "spectral_PC",
    axes
  )
  
  colnames(corine_train_scores) <- corine_names
  colnames(corine_test_scores) <- corine_names
  
  colnames(spectral_train_scores) <- spectral_names
  colnames(spectral_test_scores) <- spectral_names
  
  # Assemble training scores.
  
  train_scores <- data.frame(
    siteID = train_sites,
    corine_train_scores,
    spectral_train_scores,
    check.names = FALSE
  )
  
  # Assemble held-out test scores.
  
  test_scores <- data.frame(
    siteID = test_sites,
    corine_test_scores,
    spectral_test_scores,
    check.names = FALSE
  )
  
  # PCA variance represented by retained axes.
  #
  # These values describe training-set variation.
  
  pca_variance <- tibble::tibble(
    dataset = c("CORINE", "Landsat"),
    n_axes = n_axes,
    variance_explained = c(
      sum(pca_corine$sdev[axes]^2) /
        sum(pca_corine$sdev^2),
      sum(pca_spectral$sdev[axes]^2) /
        sum(pca_spectral$sdev^2)
    )
  )
  
  list(
    train = train_scores,
    test = test_scores,
    corine_names = corine_names,
    spectral_names = spectral_names,
    variance = pca_variance
  )
}


# =============================================================================
# 7. BUILD GDM SITE-PAIR DATA
# =============================================================================

build_cv_gdm_data <- function(
    pair_data,
    site_scores,
    predictors
) {
  
  # Match pair identifiers with PCA scores.
  
  index_i <- match(
    pair_data$site_i,
    site_scores$siteID
  )
  
  index_j <- match(
    pair_data$site_j,
    site_scores$siteID
  )
  
  if (
    anyNA(index_i) ||
    anyNA(index_j)
  ) {
    stop("GDM site-score alignment failed.")
  }
  
  # Base columns required by GDM.
  
  result <- data.frame(
    distance = pair_data$jaccard_birds,
    weights = rep(1, nrow(pair_data)),
    s1.xCoord = pair_data$x_i,
    s1.yCoord = pair_data$y_i,
    s2.xCoord = pair_data$x_j,
    s2.yCoord = pair_data$y_j,
    check.names = FALSE
  )
  
  # Add environmental predictors.
  #
  # If predictors is empty, the GDM dataset
  # contains only geographic information.
  
  if (length(predictors) > 0L) {
    
    missing_predictors <- setdiff(
      predictors,
      names(site_scores)
    )
    
    if (length(missing_predictors) > 0L) {
      stop(
        "Missing PCA predictors: ",
        paste(missing_predictors, collapse = ", ")
      )
    }
    
    first_site <- site_scores[
      index_i,
      predictors,
      drop = FALSE
    ]
    
    second_site <- site_scores[
      index_j,
      predictors,
      drop = FALSE
    ]
    
    names(first_site) <- paste0(
      "s1.",
      predictors
    )
    
    names(second_site) <- paste0(
      "s2.",
      predictors
    )
    
    result <- cbind(
      result,
      first_site,
      second_site
    )
  }
  
  # Validate constructed site-pair table.
  
  if (
    anyNA(result) ||
    any(!is.finite(as.matrix(result)))
  ) {
    stop("Invalid GDM site-pair values.")
  }
  
  # GDM site-pair data class.
  
  class(result) <- c(
    "gdmData",
    "data.frame"
  )
  
  return(result)
}


# =============================================================================
# 8. FIT GDM MODELS
# =============================================================================

fit_cv_gdm <- function(
    train_data,
    n_environmental
) {
  
  # Count geographic distance as an additional predictor.
  #
  # The gdm package requires one spline value
  # for every environmental predictor plus geography.
  
  n_predictors <- n_environmental + 1L
  
  spline_counts <- rep(
    3L,
    n_predictors
  )
  
  fitted_model <- gdm::gdm(
    data = train_data,
    geo = TRUE,
    splines = spline_counts
  )
  
  return(fitted_model)
}


# =============================================================================
# 9. EVALUATE HELD-OUT PREDICTIONS
# =============================================================================

evaluate_predictions <- function(
    observed,
    predicted
) {
  
  if (length(observed) != length(predicted)) {
    stop("Observed and predicted vectors differ in length.")
  }
  
  if (
    any(!is.finite(observed)) ||
    any(!is.finite(predicted))
  ) {
    stop("Missing or non-finite prediction values.")
  }
  
  if (
    any(predicted < -1e-8 |
        predicted > 1 + 1e-8)
  ) {
    stop("GDM predictions outside [0,1].")
  }
  
  residuals <- observed - predicted
  
  squared_errors <- residuals^2
  
  absolute_errors <- abs(residuals)
  
  c(
    rmse = sqrt(mean(squared_errors)),
    mae = mean(absolute_errors),
    sse = sum(squared_errors),
    sae = sum(absolute_errors)
  )
}


# =============================================================================
# 10. RUN SPATIAL CROSS-VALIDATION
# =============================================================================

message("Starting spatial cross-validation models...")

cv_results <- list()

result_index <- 0L

for (current_orientation in c("x", "y")) {
  
  for (fold_id in seq_len(N_FOLDS)) {
    
    message(
      "--------------------------------------------------"
    )
    
    message(
      "Orientation: ",
      current_orientation,
      " | Fold: ",
      fold_id,
      "/",
      N_FOLDS
    )
    
    # ---------------------------------------------------------
    # 10.1 Identify training and held-out cells
    # ---------------------------------------------------------
    
    test_sites <- spatial_folds %>%
      dplyr::filter(
        orientation == current_orientation,
        fold == fold_id
      ) %>%
      dplyr::pull(siteID)
    
    train_sites <- setdiff(
      sites,
      test_sites
    )
    
    # Ensure no site leakage.
    
    if (
      length(intersect(
        train_sites,
        test_sites
      )) != 0L
    ) {
      stop("Training/test site overlap detected.")
    }
    
    # ---------------------------------------------------------
    # 10.2 Identify training pairs
    # ---------------------------------------------------------
    
    train_pairs <- pairs %>%
      dplyr::filter(
        site_i %in% train_sites,
        site_j %in% train_sites
      )
    
    # ---------------------------------------------------------
    # 10.3 Identify test pairs
    # ---------------------------------------------------------
    
    test_pairs <- pairs %>%
      dplyr::filter(
        site_i %in% test_sites,
        site_j %in% test_sites
      )
    
    if (
      nrow(train_pairs) !=
      choose(length(train_sites), 2)
    ) {
      stop("Training pair count is incorrect.")
    }
    
    if (
      nrow(test_pairs) !=
      choose(length(test_sites), 2)
    ) {
      stop("Test pair count is incorrect.")
    }
    
    message(
      "Training sites: ",
      length(train_sites)
    )
    
    message(
      "Test sites: ",
      length(test_sites)
    )
    
    message(
      "Training pairs: ",
      nrow(train_pairs)
    )
    
    message(
      "Test pairs: ",
      nrow(test_pairs)
    )
    
    # ---------------------------------------------------------
    # 10.4 Establish baseline
    # ---------------------------------------------------------
    
    # The baseline always predicts the mean Jaccard
    # dissimilarity among training pairs.
    
    training_mean <- mean(
      train_pairs$jaccard_birds
    )
    
    baseline_prediction <- rep(
      training_mean,
      nrow(test_pairs)
    )
    
    baseline_metrics <- evaluate_predictions(
      observed = test_pairs$jaccard_birds,
      predicted = baseline_prediction
    )
    
    # ---------------------------------------------------------
    # 10.5 Evaluate PCA configurations
    # ---------------------------------------------------------
    
    for (n_axes in AXIS_VALUES) {
      
      message(
        "PCA axes per dataset: ",
        n_axes
      )
      
      # Fit PCA using training cells only.
      
      pca_data <- fit_training_pca(
        train_sites = train_sites,
        test_sites = test_sites,
        n_axes = n_axes
      )
      
      # Define two directly comparable models.
      #
      # Both use the same training cells and test cells.
      
      model_predictors <- list(
        distance_corine = pca_data$corine_names,
        
        full = c(
          pca_data$corine_names,
          pca_data$spectral_names
        )
      )
      
      # -------------------------------------------------------
      # 10.6 Fit and predict both models
      # -------------------------------------------------------
      
      for (model_name in names(model_predictors)) {
        
        message(
          "Fitting GDM: ",
          model_name
        )
        
        predictors <- model_predictors[[model_name]]
        
        # Training site-pair data.
        
        train_gdm <- build_cv_gdm_data(
          pair_data = train_pairs,
          site_scores = pca_data$train,
          predictors = predictors
        )
        
        # Test site-pair data.
        
        test_gdm <- build_cv_gdm_data(
          pair_data = test_pairs,
          site_scores = pca_data$test,
          predictors = predictors
        )
        
        # Fit GDM on training data only.
        
        fitted_model <- fit_cv_gdm(
          train_data = train_gdm,
          n_environmental = length(predictors)
        )
        
        # -----------------------------------------------------
        # 10.7 Predict held-out site pairs
        # -----------------------------------------------------
        
        # IMPORTANT:
        # The gdm package implements predict.gdm().
        #
        # Access the method through stats::predict().
        # Its data argument is named "data", not "newdata".
        
        predicted <- as.numeric(
          stats::predict(
            fitted_model,
            data = test_gdm
          )
        )
        
        # -----------------------------------------------------
        # 10.8 Calculate prediction metrics
        # -----------------------------------------------------
        
        # The metrics object must be created before
        # it is referenced in the results table.
        
        metrics <- evaluate_predictions(
          observed = test_pairs$jaccard_birds,
          predicted = predicted
        )
        
        # -----------------------------------------------------
        # 10.9 Calculate predictive R-squared
        # -----------------------------------------------------
        
        # Compare test prediction SSE with
        # the training-mean baseline SSE.
        #
        # Negative predictive R-squared is possible.
        
        sse <- unname(
          metrics["sse"]
        )
        
        baseline_sse <- unname(
          baseline_metrics["sse"]
        )
        
        predictive_r2 <- if (
          baseline_sse > 0
        ) {
          1 - sse / baseline_sse
        } else {
          NA_real_
        }
        
        # -----------------------------------------------------
        # 10.10 Store fold results
        # -----------------------------------------------------
        
        result_index <- result_index + 1L
        
        cv_results[[result_index]] <- tibble::tibble(
          orientation = current_orientation,
          fold = fold_id,
          n_axes = n_axes,
          model = model_name,
          
          n_train_sites = length(train_sites),
          n_test_sites = length(test_sites),
          
          n_train_pairs = nrow(train_pairs),
          n_test_pairs = nrow(test_pairs),
          
          rmse = unname(metrics["rmse"]),
          mae = unname(metrics["mae"]),
          
          sse = unname(metrics["sse"]),
          sae = unname(metrics["sae"]),
          
          baseline_rmse = unname(
            baseline_metrics["rmse"]
          ),
          
          baseline_sse = unname(
            baseline_metrics["sse"]
          ),
          
          predictive_r2 = predictive_r2,
          
          train_deviance_percent =
            as.numeric(fitted_model$explained)
        )
        
        message(
          "Test RMSE: ",
          round(
            unname(metrics["rmse"]),
            5
          )
        )
      }
    }
  }
}


# =============================================================================
# 11. COMBINE CROSS-VALIDATION RESULTS
# =============================================================================

cv_fold_results <- dplyr::bind_rows(
  cv_results
)

expected_evaluations <-
  2L *
  N_FOLDS *
  length(AXIS_VALUES) *
  2L

if (
  nrow(cv_fold_results) != expected_evaluations
) {
  stop(
    "Expected ",
    expected_evaluations,
    " model evaluations; found ",
    nrow(cv_fold_results)
  )
}

message(
  "Total GDM evaluations: ",
  nrow(cv_fold_results)
)


# =============================================================================
# 12. COMPARE BASE AND FULL MODELS
# =============================================================================

# Each comparison uses exactly the same:
# - Test cells
# - Test pairs
# - PCA axis count
# - Geographic fold

cv_comparison <- cv_fold_results %>%
  dplyr::select(
    orientation,
    fold,
    n_axes,
    n_test_sites,
    n_test_pairs,
    model,
    rmse,
    mae,
    sse,
    predictive_r2
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      rmse,
      mae,
      sse,
      predictive_r2
    )
  ) %>%
  dplyr::mutate(
    # Positive delta means the Landsat model
    # improves predictive performance.
    
    delta_rmse =
      rmse_distance_corine - rmse_full,
    
    delta_mae =
      mae_distance_corine - mae_full,
    
    delta_sse =
      sse_distance_corine - sse_full,
    
    delta_predictive_r2 =
      predictive_r2_full -
      predictive_r2_distance_corine
  )

if (
  nrow(cv_comparison) !=
  2L * N_FOLDS * length(AXIS_VALUES)
) {
  stop("Unexpected number of GDM comparisons.")
}


# =============================================================================
# 13. SUMMARISE PERFORMANCE BY PCA COMPLEXITY
# =============================================================================

# The pooled RMSE combines squared errors across
# held-out pairs for the selected fold evaluations.
#
# Because the same cells are reused across X and Y
# blocking schemes, these are descriptive metrics.

cv_axis_summary <- cv_comparison %>%
  dplyr::group_by(n_axes) %>%
  dplyr::summarise(
    n_evaluations = dplyr::n(),
    
    mean_base_rmse = mean(
      rmse_distance_corine
    ),
    
    mean_full_rmse = mean(
      rmse_full
    ),
    
    mean_delta_rmse = mean(
      delta_rmse
    ),
    
    mean_delta_mae = mean(
      delta_mae
    ),
    
    folds_landsat_improves = sum(
      delta_rmse > 0
    ),
    
    pooled_base_rmse = sqrt(
      sum(sse_distance_corine) /
        sum(n_test_pairs)
    ),
    
    pooled_full_rmse = sqrt(
      sum(sse_full) /
        sum(n_test_pairs)
    ),
    
    pooled_delta_rmse =
      pooled_base_rmse -
      pooled_full_rmse,
    
    mean_base_predictive_r2 = mean(
      predictive_r2_distance_corine,
      na.rm = TRUE
    ),
    
    mean_full_predictive_r2 = mean(
      predictive_r2_full,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

message("--------------------------------------------------")
message("SPATIAL CV: PCA COMPLEXITY COMPARISON")
message("--------------------------------------------------")

print(
  cv_axis_summary,
  width = Inf
)


# =============================================================================
# 14. SUMMARISE EACH SPATIAL ORIENTATION
# =============================================================================

cv_orientation_summary <- cv_comparison %>%
  dplyr::group_by(
    orientation,
    n_axes
  ) %>%
  dplyr::summarise(
    n_folds = dplyr::n(),
    
    mean_base_rmse = mean(
      rmse_distance_corine
    ),
    
    mean_full_rmse = mean(
      rmse_full
    ),
    
    mean_delta_rmse = mean(
      delta_rmse
    ),
    
    folds_landsat_improves = sum(
      delta_rmse > 0
    ),
    
    pooled_base_rmse = sqrt(
      sum(sse_distance_corine) /
        sum(n_test_pairs)
    ),
    
    pooled_full_rmse = sqrt(
      sum(sse_full) /
        sum(n_test_pairs)
    ),
    
    pooled_delta_rmse =
      pooled_base_rmse -
      pooled_full_rmse,
    
    .groups = "drop"
  )

message("--------------------------------------------------")
message("SPATIAL CV: ORIENTATION COMPARISON")
message("--------------------------------------------------")

print(
  cv_orientation_summary,
  width = Inf
)


# =============================================================================
# 15. SAVE VALIDATION RESULTS
# =============================================================================

readr::write_csv(
  cv_fold_results,
  file.path(
    cv_table_dir,
    "gdm_spatial_cv_fold_results.csv"
  )
)

readr::write_csv(
  cv_comparison,
  file.path(
    cv_table_dir,
    "gdm_spatial_cv_comparison.csv"
  )
)

readr::write_csv(
  cv_axis_summary,
  file.path(
    cv_table_dir,
    "gdm_spatial_cv_axis_summary.csv"
  )
)

readr::write_csv(
  cv_orientation_summary,
  file.path(
    cv_table_dir,
    "gdm_spatial_cv_orientation_summary.csv"
  )
)

saveRDS(
  list(
    fold_assignments = spatial_folds,
    fold_results = cv_fold_results,
    comparison = cv_comparison,
    axis_summary = cv_axis_summary,
    orientation_summary = cv_orientation_summary,
    
    settings = list(
      axis_values = AXIS_VALUES,
      n_folds = N_FOLDS,
      fold_types = c("x", "y"),
      seed = 123,
      pca_training_only = TRUE,
      models = c(
        "distance_corine",
        "full"
      )
    )
  ),
  file.path(
    cv_dir,
    "gdm_spatial_cv_results.rds"
  )
)


# =============================================================================
# 16. FINAL REPORT
# =============================================================================

message("--------------------------------------------------")
message("ZENODO GDM SPATIAL VALIDATION COMPLETED")
message("--------------------------------------------------")

message(
  "Grid cells: ",
  n_sites
)

message(
  "PCA configurations: ",
  paste(AXIS_VALUES, collapse = ", ")
)

message(
  "Spatial orientations: X and Y"
)

message(
  "Folds per orientation: ",
  N_FOLDS
)

message(
  "Total GDM models evaluated: ",
  nrow(cv_fold_results)
)

message(
  "Output directory: ",
  cv_dir
)

message(
  "Tables directory: ",
  cv_table_dir
)

message("Spatial validation results saved successfully.")
