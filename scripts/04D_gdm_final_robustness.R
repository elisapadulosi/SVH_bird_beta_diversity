
# =============================================================================
# 04D_gdm_final_robustness.R
#
# FINAL SPATIAL ROBUSTNESS AND PCA MODEL COMPARISON
#
# Czech Breeding Bird Atlas - Zenodo
# Period P2: 2014-2017
#
# Candidate PCA axes per dataset: 5, 8, 10
#
# Scenarios:
# 1. All 557 valid atlas cells
# 2. Cells with Landsat valid_fraction >= 0.80
#
# Spatial validation:
# - Two reproducible geographic K-means partitions
# - Five geographic folds per partition
# - 15-km training buffer around test cells
# - Training/test site separation
# - PCA fitted on training cells only
#
# Models:
# - Base: geographic distance + CORINE PCA
# - Full: geographic distance + CORINE PCA + Landsat PCA
#
# Main metrics:
# - Held-out RMSE and MAE
# - Improvement from Landsat
# - Stability across geographic partitions
#
# IMPORTANT:
# The results are exploratory model-selection evidence.
# Folds and scenarios are not independent replicates.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting final GDM robustness analysis...")

AXIS_VALUES <- c(5L, 8L, 10L)

N_FOLDS <- 5L

PARTITION_SEEDS <- c(101L, 202L)

SPATIAL_BUFFER_M <- 15000

COVERAGE_THRESHOLD <- 0.80

# Use FALSE to calculate everything again.
# TRUE reuses previously completed fold/axis results.

RESUME_RESULTS <- TRUE

result_dir <- file.path(
  dir_output,
  "gdm_final_robustness"
)

table_dir <- file.path(
  dir_tables,
  "gdm_final_robustness"
)

checkpoint_dir <- file.path(
  result_dir,
  "checkpoints"
)

for (p in c(result_dir, table_dir, checkpoint_dir)) {
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOAD DATA
# =============================================================================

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

corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)

pairs$site_i <- as.character(pairs$site_i)
pairs$site_j <- as.character(pairs$site_j)

required_pair_cols <- c(
  "site_i",
  "site_j",
  "jaccard_birds",
  "x_i",
  "y_i",
  "x_j",
  "y_j"
)

if (!all(required_pair_cols %in% names(pairs))) {
  stop("Missing required pairwise columns.")
}

if (
  anyNA(pairs[, required_pair_cols]) ||
  any(!is.finite(as.matrix(
    pairs[, c(
      "jaccard_birds",
      "x_i", "y_i", "x_j", "y_j"
    )]
  )))
) {
  stop("Invalid pairwise values.")
}

if (
  any(pairs$site_i == pairs$site_j) ||
  any(pairs$jaccard_birds < 0 |
      pairs$jaccard_birds > 1)
) {
  stop("Invalid pairwise dissimilarities.")
}

for (d in list(corine, spectral)) {
  if (
    anyNA(d$siteID) ||
    anyDuplicated(d$siteID) > 0
  ) {
    stop("Missing or duplicated site identifiers.")
  }
}

sites <- sort(
  unique(c(pairs$site_i, pairs$site_j))
)

if (
  length(sites) != 557L ||
  nrow(pairs) != choose(length(sites), 2)
) {
  stop("Expected 557 cells and 154846 pairs.")
}

pair_keys <- paste(
  pmin(pairs$site_i, pairs$site_j),
  pmax(pairs$site_i, pairs$site_j),
  sep = "__"
)

if (anyDuplicated(pair_keys) > 0) {
  stop("Duplicate unordered site pairs.")
}

message("Cells: ", length(sites))
message("Pairs: ", nrow(pairs))


# =============================================================================
# 2. PREPARE COMPOSITION MATRICES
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

if (
  length(corine_cols) == 0L ||
  !all(spectral_cols %in% names(spectral))
) {
  stop("Missing environmental composition columns.")
}

ci <- match(sites, corine$siteID)
si <- match(sites, spectral$siteID)

if (anyNA(ci) || anyNA(si)) {
  stop("Site alignment failed.")
}

corine_mat <- as.matrix(
  corine[ci, corine_cols, drop = FALSE]
)

spectral_mat <- as.matrix(
  spectral[si, spectral_cols, drop = FALSE]
)

storage.mode(corine_mat) <- "numeric"
storage.mode(spectral_mat) <- "numeric"

rownames(corine_mat) <- sites
rownames(spectral_mat) <- sites

if (
  any(!is.finite(corine_mat)) ||
  any(!is.finite(spectral_mat)) ||
  any(corine_mat < 0 | corine_mat > 1) ||
  any(spectral_mat < 0 | spectral_mat > 1)
) {
  stop("Invalid environmental compositions.")
}

if (
  any(abs(rowSums(corine_mat) - 1) > 1e-4) ||
  any(abs(rowSums(spectral_mat) - 1) > 1e-4)
) {
  stop("Composition proportions do not sum to one.")
}

coverage <- spectral$valid_fraction[si]

if (
  any(!is.finite(coverage)) ||
  any(coverage < 0 | coverage > 1)
) {
  stop("Invalid Landsat coverage fractions.")
}

names(coverage) <- sites


# =============================================================================
# 3. RECOVER GEOGRAPHIC COORDINATES
# =============================================================================

coords <- dplyr::bind_rows(
  pairs %>%
    dplyr::transmute(
      siteID = site_i,
      x = x_i,
      y = y_i
    ),
  pairs %>%
    dplyr::transmute(
      siteID = site_j,
      x = x_j,
      y = y_j
    )
)

coordinate_check <- coords %>%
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
  stop("Inconsistent site coordinates.")
}

coords <- coords %>%
  dplyr::distinct(siteID, .keep_all = TRUE) %>%
  dplyr::arrange(match(siteID, sites))

if (!identical(coords$siteID, sites)) {
  stop("Coordinate alignment failed.")
}

rownames(coords) <- coords$siteID


# =============================================================================
# 4. DEFINE ANALYSIS SCENARIOS
# =============================================================================

high_coverage_sites <- sites[
  coverage[sites] >= COVERAGE_THRESHOLD
]

scenarios <- list(
  all_557 = sites,
  coverage_80 = high_coverage_sites
)

message(
  "High-coverage sites: ",
  length(high_coverage_sites)
)

if (length(high_coverage_sites) != 549L) {
  stop(
    "Expected 549 high-coverage sites; found ",
    length(high_coverage_sites)
  )
}


# =============================================================================
# 5. SPATIAL PARTITIONS
# =============================================================================

# Geographic K-means creates spatially coherent groups.
# Coordinates are standardised to balance the two axes.
#
# Two predetermined seeds provide alternative partitions.
# They are sensitivity checks, not independent samples.

create_spatial_partition <- function(
    scenario_sites,
    seed
) {
  
  xy <- as.matrix(
    coords[
      scenario_sites,
      c("x", "y"),
      drop = FALSE
    ]
  )
  
  scaled_xy <- scale(xy)
  
  set.seed(seed)
  
  clusters <- stats::kmeans(
    scaled_xy,
    centers = N_FOLDS,
    nstart = 30,
    iter.max = 100
  )$cluster
  
  result <- tibble::tibble(
    siteID = scenario_sites,
    fold = as.integer(clusters),
    partition_seed = seed
  )
  
  fold_sizes <- table(result$fold)
  
  if (
    length(fold_sizes) != N_FOLDS ||
    any(fold_sizes < 10)
  ) {
    stop("Invalid geographic partition sizes.")
  }
  
  result
}


# =============================================================================
# 6. SPATIAL TRAINING BUFFER
# =============================================================================

# Remove training sites closer than the specified
# distance to any held-out test cell.
#
# Coordinates are projected metres (EPSG:3035).

apply_training_buffer <- function(
    train_sites,
    test_sites
) {
  
  train_xy <- as.matrix(
    coords[train_sites, c("x", "y"), drop = FALSE]
  )
  
  test_xy <- as.matrix(
    coords[test_sites, c("x", "y"), drop = FALSE]
  )
  
  dx <- outer(
    train_xy[, 1],
    test_xy[, 1],
    "-"
  )
  
  dy <- outer(
    train_xy[, 2],
    test_xy[, 2],
    "-"
  )
  
  min_dist_squared <- apply(
    dx^2 + dy^2,
    1,
    min
  )
  
  retained <- train_sites[
    min_dist_squared >= SPATIAL_BUFFER_M^2
  ]
  
  retained
}


# =============================================================================
# 7. FIT PCA ON TRAINING SITES
# =============================================================================

fit_fold_pca <- function(
    train_sites,
    test_sites,
    n_axes
) {
  
  cor_train <- sqrt(
    corine_mat[train_sites, , drop = FALSE]
  )
  
  cor_test <- sqrt(
    corine_mat[test_sites, , drop = FALSE]
  )
  
  spec_train <- sqrt(
    spectral_mat[train_sites, , drop = FALSE]
  )
  
  spec_test <- sqrt(
    spectral_mat[test_sites, , drop = FALSE]
  )
  
  pca_cor <- stats::prcomp(
    cor_train,
    center = TRUE,
    scale. = FALSE
  )
  
  pca_spec <- stats::prcomp(
    spec_train,
    center = TRUE,
    scale. = FALSE
  )
  
  axes <- seq_len(n_axes)
  
  if (
    length(pca_cor$sdev) < n_axes ||
    length(pca_spec$sdev) < n_axes ||
    any(pca_cor$sdev[axes] <= 1e-10) ||
    any(pca_spec$sdev[axes] <= 1e-10)
  ) {
    stop("Insufficient non-zero PCA axes.")
  }
  
  cor_names <- paste0("corine_PC", axes)
  spec_names <- paste0("spectral_PC", axes)
  
  cor_train_scores <- pca_cor$x[
    , axes, drop = FALSE
  ]
  
  spec_train_scores <- pca_spec$x[
    , axes, drop = FALSE
  ]
  
  cor_test_scores <- stats::predict(
    pca_cor,
    newdata = cor_test
  )[, axes, drop = FALSE]
  
  spec_test_scores <- stats::predict(
    pca_spec,
    newdata = spec_test
  )[, axes, drop = FALSE]
  
  colnames(cor_train_scores) <- cor_names
  colnames(cor_test_scores) <- cor_names
  
  colnames(spec_train_scores) <- spec_names
  colnames(spec_test_scores) <- spec_names
  
  train_scores <- data.frame(
    siteID = train_sites,
    cor_train_scores,
    spec_train_scores,
    check.names = FALSE
  )
  
  test_scores <- data.frame(
    siteID = test_sites,
    cor_test_scores,
    spec_test_scores,
    check.names = FALSE
  )
  
  list(
    train = train_scores,
    test = test_scores,
    corine_predictors = cor_names,
    spectral_predictors = spec_names
  )
}


# =============================================================================
# 8. CONSTRUCT GDM SITE-PAIR DATA
# =============================================================================

build_gdm_pairs <- function(
    pair_data,
    site_scores,
    predictors
) {
  
  idx_i <- match(
    pair_data$site_i,
    site_scores$siteID
  )
  
  idx_j <- match(
    pair_data$site_j,
    site_scores$siteID
  )
  
  if (anyNA(idx_i) || anyNA(idx_j)) {
    stop("GDM site-score matching failed.")
  }
  
  result <- data.frame(
    distance = pair_data$jaccard_birds,
    weights = rep(1, nrow(pair_data)),
    s1.xCoord = pair_data$x_i,
    s1.yCoord = pair_data$y_i,
    s2.xCoord = pair_data$x_j,
    s2.yCoord = pair_data$y_j,
    check.names = FALSE
  )
  
  if (length(predictors) > 0L) {
    
    if (!all(predictors %in% names(site_scores))) {
      stop("Missing PCA predictor columns.")
    }
    
    first <- site_scores[
      idx_i,
      predictors,
      drop = FALSE
    ]
    
    second <- site_scores[
      idx_j,
      predictors,
      drop = FALSE
    ]
    
    names(first) <- paste0(
      "s1.",
      predictors
    )
    
    names(second) <- paste0(
      "s2.",
      predictors
    )
    
    result <- cbind(
      result,
      first,
      second
    )
  }
  
  if (
    anyNA(result) ||
    any(!is.finite(as.matrix(result)))
  ) {
    stop("Invalid GDM site-pair data.")
  }
  
  class(result) <- c(
    "gdmData",
    "data.frame"
  )
  
  result
}


# =============================================================================
# 9. FIT AND PREDICT GDM
# =============================================================================

fit_gdm <- function(
    train_gdm,
    n_environmental
) {
  
  n_predictors <- n_environmental + 1L
  
  model <- gdm::gdm(
    data = train_gdm,
    geo = TRUE,
    splines = rep(3L, n_predictors)
  )
  
  if (
    length(model$explained) != 1L ||
    !is.finite(model$explained)
  ) {
    stop("GDM fit returned invalid deviance.")
  }
  
  model
}

evaluate_model <- function(
    model,
    test_gdm
) {
  
  predicted <- as.numeric(
    stats::predict(
      model,
      data = test_gdm
    )
  )
  
  observed <- test_gdm$distance
  
  if (
    length(predicted) != length(observed) ||
    any(!is.finite(predicted)) ||
    any(predicted < -1e-8 |
        predicted > 1 + 1e-8)
  ) {
    stop("Invalid held-out predictions.")
  }
  
  errors <- observed - predicted
  
  c(
    rmse = sqrt(mean(errors^2)),
    mae = mean(abs(errors)),
    sse = sum(errors^2)
  )
}


# =============================================================================
# 10. RUN CROSS-VALIDATION
# =============================================================================

all_results <- list()
fold_records <- list()

result_index <- 0L
fold_index <- 0L

for (scenario_name in names(scenarios)) {
  
  scenario_sites <- scenarios[[scenario_name]]
  
  message("==============================================")
  message("Scenario: ", scenario_name)
  message("Cells: ", length(scenario_sites))
  message("==============================================")
  
  for (seed in PARTITION_SEEDS) {
    
    partition <- create_spatial_partition(
      scenario_sites,
      seed
    )
    
    for (fold_id in seq_len(N_FOLDS)) {
      
      test_sites <- partition$siteID[
        partition$fold == fold_id
      ]
      
      train_sites_initial <- setdiff(
        scenario_sites,
        test_sites
      )
      
      train_sites <- apply_training_buffer(
        train_sites_initial,
        test_sites
      )
      
      if (
        length(intersect(
          train_sites,
          test_sites
        )) > 0L
      ) {
        stop("Training/test site overlap.")
      }
      
      if (
        length(train_sites) < 100L ||
        length(test_sites) < 10L
      ) {
        stop(
          "Too few cells after spatial buffering."
        )
      }
      
      train_pairs <- pairs[
        pairs$site_i %in% train_sites &
          pairs$site_j %in% train_sites,
        ,
        drop = FALSE
      ]
      
      test_pairs <- pairs[
        pairs$site_i %in% test_sites &
          pairs$site_j %in% test_sites,
        ,
        drop = FALSE
      ]
      
      if (
        nrow(train_pairs) != choose(
          length(train_sites), 2
        ) ||
        nrow(test_pairs) != choose(
          length(test_sites), 2
        )
      ) {
        stop("Unexpected training/test pair counts.")
      }
      
      fold_index <- fold_index + 1L
      
      fold_records[[fold_index]] <- tibble::tibble(
        scenario = scenario_name,
        partition_seed = seed,
        fold = fold_id,
        n_test_sites = length(test_sites),
        n_train_sites = length(train_sites),
        n_buffer_excluded =
          length(train_sites_initial) -
          length(train_sites),
        n_train_pairs = nrow(train_pairs),
        n_test_pairs = nrow(test_pairs)
      )
      
      for (n_axes in AXIS_VALUES) {
        
        checkpoint_file <- file.path(
          checkpoint_dir,
          paste0(
            scenario_name,
            "_seed", seed,
            "_fold", fold_id,
            "_axes", n_axes,
            ".rds"
          )
        )
        
        if (
          RESUME_RESULTS &&
          file.exists(checkpoint_file)
        ) {
          
          message(
            "Loading completed result: ",
            basename(checkpoint_file)
          )
          
          fold_result <- readRDS(
            checkpoint_file
          )
          
        } else {
          
          message(
            "Scenario: ", scenario_name,
            " | Seed: ", seed,
            " | Fold: ", fold_id,
            " | PCA: ", n_axes
          )
          
          # Fit PCA using training data only.
          
          pca <- fit_fold_pca(
            train_sites,
            test_sites,
            n_axes
          )
          
          # Baseline model: geography + CORINE.
          
          base_predictors <- pca$corine_predictors
          
          base_train <- build_gdm_pairs(
            train_pairs,
            pca$train,
            base_predictors
          )
          
          base_test <- build_gdm_pairs(
            test_pairs,
            pca$test,
            base_predictors
          )
          
          base_model <- fit_gdm(
            base_train,
            length(base_predictors)
          )
          
          base_metrics <- evaluate_model(
            base_model,
            base_test
          )
          
          # Full model: geography + CORINE + Landsat.
          
          full_predictors <- c(
            pca$corine_predictors,
            pca$spectral_predictors
          )
          
          full_train <- build_gdm_pairs(
            train_pairs,
            pca$train,
            full_predictors
          )
          
          full_test <- build_gdm_pairs(
            test_pairs,
            pca$test,
            full_predictors
          )
          
          full_model <- fit_gdm(
            full_train,
            length(full_predictors)
          )
          
          full_metrics <- evaluate_model(
            full_model,
            full_test
          )
          
          fold_result <- tibble::tibble(
            scenario = scenario_name,
            partition_seed = seed,
            fold = fold_id,
            n_axes = n_axes,
            n_test_sites = length(test_sites),
            n_test_pairs = nrow(test_pairs),
            
            base_rmse = unname(
              base_metrics["rmse"]
            ),
            full_rmse = unname(
              full_metrics["rmse"]
            ),
            
            base_mae = unname(
              base_metrics["mae"]
            ),
            full_mae = unname(
              full_metrics["mae"]
            ),
            
            base_sse = unname(
              base_metrics["sse"]
            ),
            full_sse = unname(
              full_metrics["sse"]
            ),
            
            delta_rmse =
              unname(base_metrics["rmse"]) -
              unname(full_metrics["rmse"]),
            
            delta_mae =
              unname(base_metrics["mae"]) -
              unname(full_metrics["mae"]),
            
            base_train_deviance =
              as.numeric(base_model$explained),
            
            full_train_deviance =
              as.numeric(full_model$explained)
          )
          
          saveRDS(
            fold_result,
            checkpoint_file
          )
        }
        
        result_index <- result_index + 1L
        
        all_results[[result_index]] <- fold_result
        
      }
    }
  }
}


# =============================================================================
# 11. COMBINE RESULTS
# =============================================================================

cv_results <- dplyr::bind_rows(
  all_results
)

fold_summary <- dplyr::bind_rows(
  fold_records
)

expected_rows <- (
  length(scenarios) *
    length(PARTITION_SEEDS) *
    N_FOLDS *
    length(AXIS_VALUES)
)

if (nrow(cv_results) != expected_rows) {
  stop("Unexpected number of CV results.")
}

if (
  anyNA(cv_results) ||
  any(!is.finite(as.matrix(
    cv_results[, c(
      "base_rmse",
      "full_rmse",
      "base_sse",
      "full_sse"
    )]
  )))
) {
  stop("Invalid cross-validation results.")
}


# =============================================================================
# 12. SUMMARISE BY SCENARIO AND PCA AXES
# =============================================================================

cv_summary <- cv_results %>%
  dplyr::group_by(
    scenario,
    n_axes
  ) %>%
  dplyr::summarise(
    n_evaluations = dplyr::n(),
    
    mean_base_rmse = mean(base_rmse),
    mean_full_rmse = mean(full_rmse),
    
    mean_delta_rmse = mean(delta_rmse),
    
    pooled_base_rmse = sqrt(
      sum(base_sse) /
        sum(n_test_pairs)
    ),
    
    pooled_full_rmse = sqrt(
      sum(full_sse) /
        sum(n_test_pairs)
    ),
    
    folds_improved = sum(
      delta_rmse > 0
    ),
    
    mean_base_train_deviance = mean(
      base_train_deviance
    ),
    
    mean_full_train_deviance = mean(
      full_train_deviance
    ),
    
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    pooled_delta_rmse =
      pooled_base_rmse -
      pooled_full_rmse,
    
    relative_rmse_improvement_percent =
      100 * pooled_delta_rmse /
      pooled_base_rmse
  )


# =============================================================================
# 13. COMPARISON ACROSS BOTH SCENARIOS
# =============================================================================

# Treat scenarios equally in the summary.
# These are related sensitivity analyses, not
# statistically independent validation datasets.

candidate_summary <- cv_summary %>%
  dplyr::group_by(n_axes) %>%
  dplyr::summarise(
    mean_pooled_full_rmse = mean(
      pooled_full_rmse
    ),
    
    mean_pooled_delta_rmse = mean(
      pooled_delta_rmse
    ),
    
    minimum_scenario_delta_rmse = min(
      pooled_delta_rmse
    ),
    
    total_folds_improved = sum(
      folds_improved
    ),
    
    n_evaluations = sum(
      n_evaluations
    ),
    
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    mean_pooled_full_rmse,
    n_axes
  )

message("==============================================")
message("FINAL SPATIAL VALIDATION RESULTS")
message("==============================================")

print(
  cv_summary,
  width = Inf
)

message("==============================================")
message("PCA CANDIDATE COMPARISON")
message("==============================================")

print(
  candidate_summary,
  width = Inf
)

# The lowest mean RMSE is a descriptive leader.
# It is not automatically a statistically
# confirmed optimal number of PCA axes.

candidate_axes <- candidate_summary$n_axes[1]

message(
  "Lowest mean pooled RMSE among candidates: ",
  candidate_axes,
  " PCA axes per dataset."
)

message(
  "Interpret together with effect sizes, fold stability, ",
  "and model complexity."
)


# =============================================================================
# 14. SAVE OUTPUTS
# =============================================================================

readr::write_csv(
  cv_results,
  file.path(
    table_dir,
    "gdm_final_cv_fold_results.csv"
  )
)

readr::write_csv(
  fold_summary,
  file.path(
    table_dir,
    "gdm_final_fold_details.csv"
  )
)

readr::write_csv(
  cv_summary,
  file.path(
    table_dir,
    "gdm_final_cv_summary.csv"
  )
)

readr::write_csv(
  candidate_summary,
  file.path(
    table_dir,
    "gdm_final_pca_candidates.csv"
  )
)

saveRDS(
  list(
    fold_results = cv_results,
    fold_details = fold_summary,
    summary = cv_summary,
    candidates = candidate_summary,
    settings = list(
      axis_values = AXIS_VALUES,
      partition_seeds = PARTITION_SEEDS,
      n_folds = N_FOLDS,
      spatial_buffer_m = SPATIAL_BUFFER_M,
      coverage_threshold = COVERAGE_THRESHOLD
    )
  ),
  file.path(
    result_dir,
    "gdm_final_robustness_results.rds"
  )
)

message("==============================================")
message("FINAL GDM ROBUSTNESS ANALYSIS COMPLETED")
message("==============================================")

message("All results saved successfully.")
