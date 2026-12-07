
# =============================================================================
# 04B_gdm_robustness.R
#
# ROBUSTNESS CHECKS FOR SPATIAL GDM
#
# Czech Breeding Bird Atlas - Zenodo
# Period P2: 2014-2017
#
# Checks:
# 1. PCA sensitivity: 3, 5 and 8 axes
# 2. Landsat coverage sensitivity: >= 80%
#
# All outputs are stored separately.
# Existing pairwise models are not overwritten.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting Zenodo GDM robustness analysis...")

robustness_dir <- file.path(
  dir_output,
  "gdm_robustness"
)

robustness_tables_dir <- file.path(
  dir_tables,
  "gdm_robustness"
)

dir.create(
  robustness_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  robustness_tables_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

set.seed(123)


# =============================================================================
# 1. LOAD DATA
# =============================================================================

bird <- readRDS(
  file.path(dir_bird_processed, "bird_pa_P2.rds")
)

corine <- readRDS(
  file.path(dir_corine_processed, "corine_composition_P2.rds")
)

spectral <- readRDS(
  file.path(dir_spectral_processed, "spectral_composition_P2.rds")
)

pairwise_df <- readRDS(
  file.path(dir_model_data, "pairwise_df_P2.rds")
)

bird$siteID <- as.character(bird$siteID)
corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)

pairwise_df$site_i <- as.character(pairwise_df$site_i)
pairwise_df$site_j <- as.character(pairwise_df$site_j)

# Validate site identifiers.

for (dataset in list(bird, corine, spectral)) {
  
  if (
    anyNA(dataset$siteID) ||
    anyDuplicated(dataset$siteID) > 0
  ) {
    stop("Missing or duplicated site identifiers.")
  }
}

sites <- sort(
  Reduce(
    intersect,
    list(
      bird$siteID,
      corine$siteID,
      spectral$siteID
    )
  )
)

if (length(sites) != 557L) {
  stop(
    "Expected 557 sites; found ",
    length(sites)
  )
}

if (
  nrow(pairwise_df) != choose(length(sites), 2)
) {
  stop("Unexpected number of pairwise comparisons.")
}

if (
  !all(pairwise_df$site_i %in% sites) ||
  !all(pairwise_df$site_j %in% sites)
) {
  stop("Pairwise identifiers do not match site data.")
}

# Align compositions to the same site order.

corine <- corine[
  match(sites, corine$siteID),
  ,
  drop = FALSE
]

spectral <- spectral[
  match(sites, spectral$siteID),
  ,
  drop = FALSE
]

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
  length(corine_cols) == 0 ||
  !all(spectral_cols %in% names(spectral))
) {
  stop("Environmental composition columns are missing.")
}

corine_mat <- as.matrix(
  corine[, corine_cols, drop = FALSE]
)

spectral_mat <- as.matrix(
  spectral[, spectral_cols, drop = FALSE]
)

storage.mode(corine_mat) <- "numeric"
storage.mode(spectral_mat) <- "numeric"

rownames(corine_mat) <- sites
rownames(spectral_mat) <- sites

if (
  any(!is.finite(corine_mat)) ||
  any(!is.finite(spectral_mat))
) {
  stop("Non-finite composition values found.")
}

if (
  any(abs(rowSums(corine_mat) - 1) > 1e-4) ||
  any(abs(rowSums(spectral_mat) - 1) > 1e-4)
) {
  stop("Composition proportions do not sum to one.")
}

if (
  any(corine_mat < 0) ||
  any(spectral_mat < 0)
) {
  stop("Negative environmental proportions found.")
}

if (
  anyNA(spectral$valid_fraction) ||
  any(!is.finite(spectral$valid_fraction))
) {
  stop("Invalid Landsat coverage metadata.")
}

if (
  any(spectral$valid_fraction < 0 |
      spectral$valid_fraction > 1)
) {
  stop("Landsat valid_fraction is outside [0,1].")
}

message("Input data validated.")


# =============================================================================
# 2. DEFINE HELPER FUNCTIONS
# =============================================================================

# Perform PCA on square-root transformed composition.
# Each PCA is fitted separately for CORINE and Landsat.

prepare_pca_scores <- function(
    corine_data,
    spectral_data,
    n_axes
) {
  
  corine_pca <- stats::prcomp(
    sqrt(corine_data),
    center = TRUE,
    scale. = FALSE
  )
  
  spectral_pca <- stats::prcomp(
    sqrt(spectral_data),
    center = TRUE,
    scale. = FALSE
  )
  
  if (
    n_axes > ncol(corine_pca$x) ||
    n_axes > ncol(spectral_pca$x)
  ) {
    stop("Requested more PCA axes than available.")
  }
  
  corine_scores <- corine_pca$x[
    ,
    seq_len(n_axes),
    drop = FALSE
  ]
  
  spectral_scores <- spectral_pca$x[
    ,
    seq_len(n_axes),
    drop = FALSE
  ]
  
  colnames(corine_scores) <- paste0(
    "corine_PC",
    seq_len(n_axes)
  )
  
  colnames(spectral_scores) <- paste0(
    "spectral_PC",
    seq_len(n_axes)
  )
  
  score_table <- data.frame(
    siteID = rownames(corine_data),
    corine_scores,
    spectral_scores,
    check.names = FALSE
  )
  
  explained <- tibble::tibble(
    dataset = c("CORINE", "Landsat"),
    n_axes = n_axes,
    variance_explained = c(
      sum(corine_pca$sdev[
        seq_len(n_axes)
      ]^2) / sum(corine_pca$sdev^2),
      
      sum(spectral_pca$sdev[
        seq_len(n_axes)
      ]^2) / sum(spectral_pca$sdev^2)
    )
  )
  
  list(
    scores = score_table,
    explained = explained
  )
}


# Create GDM site-pair data from environmental site scores.


# Create GDM site-pair data from environmental site scores.

build_gdm_data <- function(
    pairs,
    site_scores,
    predictors
) {
  
  # Match pair identifiers with environmental site scores.
  
  index_i <- match(
    pairs$site_i,
    site_scores$siteID
  )
  
  index_j <- match(
    pairs$site_j,
    site_scores$siteID
  )
  
  if (anyNA(index_i) || anyNA(index_j)) {
    stop("Site matching failed in GDM data.")
  }
  
  # Required GDM columns.
  
  result <- data.frame(
    distance = pairs$jaccard_birds,
    weights = rep(1, nrow(pairs)),
    s1.xCoord = pairs$x_i,
    s1.yCoord = pairs$y_i,
    s2.xCoord = pairs$x_j,
    s2.yCoord = pairs$y_j,
    check.names = FALSE
  )
  
  # Add environmental predictors only when present.
  #
  # The geographic-only model has zero environmental
  # predictors and therefore uses the six base columns.
  
  if (length(predictors) > 0L) {
    
    missing_predictors <- setdiff(
      predictors,
      names(site_scores)
    )
    
    if (length(missing_predictors) > 0L) {
      stop(
        "Missing environmental predictors: ",
        paste(missing_predictors, collapse = ", ")
      )
    }
    
    site1 <- site_scores[
      index_i,
      predictors,
      drop = FALSE
    ]
    
    site2 <- site_scores[
      index_j,
      predictors,
      drop = FALSE
    ]
    
    names(site1) <- paste0(
      "s1.",
      predictors
    )
    
    names(site2) <- paste0(
      "s2.",
      predictors
    )
    
    result <- cbind(
      result,
      site1,
      site2
    )
  }
  
  # Check all numeric values.
  
  if (
    anyNA(result) ||
    any(!is.finite(as.matrix(result)))
  ) {
    stop("Invalid GDM site-pair values.")
  }
  
  # Assign the expected GDM class.
  
  class(result) <- c(
    "gdmData",
    "data.frame"
  )
  
  return(result)
}



# Fit a single GDM model.

fit_robustness_gdm <- function(
    pairs,
    site_scores,
    predictors,
    use_geo
) {
  
  model_data <- build_gdm_data(
    pairs,
    site_scores,
    predictors
  )
  
  n_predictors <- length(predictors) +
    as.integer(use_geo)
  
  if (n_predictors < 1L) {
    stop("GDM requires at least one predictor.")
  }
  
  gdm::gdm(
    data = model_data,
    geo = use_geo,
    splines = rep(3L, n_predictors)
  )
}


# Define consistent subsets of predictors.

define_model_settings <- function(n_axes) {
  
  corine_predictors <- paste0(
    "corine_PC",
    seq_len(n_axes)
  )
  
  spectral_predictors <- paste0(
    "spectral_PC",
    seq_len(n_axes)
  )
  
  list(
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
}


# Fit all seven models and collect results.

run_gdm_set <- function(
    pairs,
    corine_data,
    spectral_data,
    n_axes,
    scenario
) {
  
  message(
    "Running scenario: ",
    scenario,
    " | PCA axes: ",
    n_axes
  )
  
  pca <- prepare_pca_scores(
    corine_data,
    spectral_data,
    n_axes
  )
  
  settings <- define_model_settings(n_axes)
  
  models <- list()
  
  for (model_name in names(settings)) {
    
    message("  Fitting: ", model_name)
    
    models[[model_name]] <- fit_robustness_gdm(
      pairs = pairs,
      site_scores = pca$scores,
      predictors = settings[[model_name]]$predictors,
      use_geo = settings[[model_name]]$geo
    )
  }
  
  summary_df <- tibble::tibble(
    scenario = scenario,
    n_axes = n_axes,
    model = names(models),
    n_sites = nrow(corine_data),
    n_pairs = nrow(pairs),
    deviance_percent = vapply(
      models,
      function(m) as.numeric(m$explained),
      numeric(1)
    )
  )
  
  # Describe unique and combined shared fractions.
  # These are descriptive, in-sample fractions.
  
  dev <- stats::setNames(
    summary_df$deviance_percent,
    summary_df$model
  )
  
  unique_distance <- dev["full"] -
    dev["corine_spectral"]
  
  unique_corine <- dev["full"] -
    dev["distance_spectral"]
  
  unique_spectral <- dev["full"] -
    dev["distance_corine"]
  
  shared <- dev["full"] -
    unique_distance -
    unique_corine -
    unique_spectral
  
  partition_df <- tibble::tibble(
    scenario = scenario,
    n_axes = n_axes,
    full_deviance_percent = unname(dev["full"]),
    unique_distance_percent = unname(unique_distance),
    unique_corine_percent = unname(unique_corine),
    unique_spectral_percent = unname(unique_spectral),
    shared_percent = unname(shared),
    unexplained_percent = 100 - unname(dev["full"])
  )
  
  saveRDS(
    models,
    file.path(
      robustness_dir,
      paste0(
        "gdm_models_",
        scenario,
        "_",
        n_axes,
        "axes.rds"
      )
    )
  )
  
  list(
    summary = summary_df,
    partition = partition_df,
    pca = dplyr::mutate(
      pca$explained,
      scenario = scenario
    )
  )
}


# =============================================================================
# 3. PCA SENSITIVITY ANALYSIS
# =============================================================================

message("Starting PCA sensitivity analysis...")

axis_values <- c(3L, 5L, 8L)

pca_results <- lapply(
  axis_values,
  function(n_axes) {
    
    run_gdm_set(
      pairs = pairwise_df,
      corine_data = corine_mat,
      spectral_data = spectral_mat,
      n_axes = n_axes,
      scenario = "all_557"
    )
  }
)

pca_model_summary <- dplyr::bind_rows(
  lapply(pca_results, `[[`, "summary")
)

pca_partition_summary <- dplyr::bind_rows(
  lapply(pca_results, `[[`, "partition")
)

pca_explained_summary <- dplyr::bind_rows(
  lapply(pca_results, `[[`, "pca")
)

message("PCA sensitivity model results:")

print(pca_model_summary)

message("PCA sensitivity partitioning:")

print(pca_partition_summary)

message("PCA variance represented:")

print(pca_explained_summary)


# =============================================================================
# 4. LANDSAT COVERAGE SENSITIVITY
# =============================================================================

message("Starting Landsat coverage sensitivity analysis...")

coverage_threshold <- 0.80

high_coverage_sites <- spectral$siteID[
  spectral$valid_fraction >= coverage_threshold
]

message(
  "Cells with Landsat coverage >= 80%: ",
  length(high_coverage_sites)
)

message(
  "Cells excluded: ",
  length(sites) - length(high_coverage_sites)
)

if (length(high_coverage_sites) != 549L) {
  warning(
    "Expected 549 high-coverage cells; found ",
    length(high_coverage_sites)
  )
}

# Keep pairs only when both sites meet
# the Landsat coverage threshold.

coverage_pairs <- pairwise_df %>%
  dplyr::filter(
    site_i %in% high_coverage_sites,
    site_j %in% high_coverage_sites
  )

coverage_sites <- sites[
  sites %in% high_coverage_sites
]

coverage_corine <- corine_mat[
  coverage_sites,
  ,
  drop = FALSE
]

coverage_spectral <- spectral_mat[
  coverage_sites,
  ,
  drop = FALSE
]

if (
  nrow(coverage_pairs) != choose(length(coverage_sites), 2)
) {
  stop("Unexpected number of high-coverage pairs.")
}

message(
  "High-coverage unique pairs: ",
  nrow(coverage_pairs)
)

# Use the same three-axis specification
# as the primary GDM.

coverage_results <- run_gdm_set(
  pairs = coverage_pairs,
  corine_data = coverage_corine,
  spectral_data = coverage_spectral,
  n_axes = 3L,
  scenario = "coverage_80"
)

message("High-coverage model results:")

print(coverage_results$summary)

message("High-coverage partitioning:")

print(coverage_results$partition)


# =============================================================================
# 5. COMBINE ROBUSTNESS RESULTS
# =============================================================================

all_model_results <- dplyr::bind_rows(
  pca_model_summary,
  coverage_results$summary
)

all_partition_results <- dplyr::bind_rows(
  pca_partition_summary,
  coverage_results$partition
)

all_pca_results <- dplyr::bind_rows(
  pca_explained_summary,
  coverage_results$pca
)

# A compact summary for scientific interpretation.

robustness_comparison <- all_partition_results %>%
  dplyr::select(
    scenario,
    n_axes,
    full_deviance_percent,
    unique_distance_percent,
    unique_corine_percent,
    unique_spectral_percent,
    shared_percent,
    unexplained_percent
  )

message("--------------------------------------------------")
message("FINAL GDM ROBUSTNESS COMPARISON")
message("--------------------------------------------------")

print(robustness_comparison)


# =============================================================================
# 6. SAVE ROBUSTNESS OUTPUTS
# =============================================================================

readr::write_csv(
  all_model_results,
  file.path(
    robustness_tables_dir,
    "gdm_robustness_model_results.csv"
  )
)

readr::write_csv(
  all_partition_results,
  file.path(
    robustness_tables_dir,
    "gdm_robustness_partitioning.csv"
  )
)

readr::write_csv(
  all_pca_results,
  file.path(
    robustness_tables_dir,
    "gdm_robustness_pca_variance.csv"
  )
)

readr::write_csv(
  robustness_comparison,
  file.path(
    robustness_tables_dir,
    "gdm_robustness_comparison.csv"
  )
)

saveRDS(
  list(
    models = all_model_results,
    partitioning = all_partition_results,
    pca = all_pca_results
  ),
  file.path(
    robustness_dir,
    "gdm_robustness_summary.rds"
  )
)

message("--------------------------------------------------")
message("GDM ROBUSTNESS CHECKS COMPLETED")
message("--------------------------------------------------")

message("Outputs saved in Zenodo robustness directories.")
