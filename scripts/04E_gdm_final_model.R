
# =============================================================================
# 04E_gdm_final_model.R
#
# FINAL SPATIAL GENERALISED DISSIMILARITY MODELLING
#
# Spectral Variation Hypothesis - Czech breeding birds
# Zenodo atlas, period P2 (2014-2017)
#
# Selected specification:
# - 8 PCA axes from CORINE composition
# - 8 PCA axes from Landsat spectral composition
# - Geographic distance included through geo = TRUE
# - 3 I-splines for each predictor
#
# Response:
# - Pairwise binary Jaccard dissimilarity of birds
#
# Models:
# 1. Geographic distance
# 2. CORINE
# 3. Multispectral
# 4. Geographic distance + CORINE
# 5. Geographic distance + multispectral
# 6. CORINE + multispectral
# 7. Full model
#
# Outputs:
# - GDM model objects
# - GDM deviance summary
# - Descriptive deviance partitioning
# - PCA objects, loadings, scores, variance tables
# - PCA scree plots
# - GDM I-spline curves
# - Model diagnostics
#
# All output paths are Zenodo-specific.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting FINAL Zenodo GDM analysis...")

N_PCA_AXES <- 8L
N_SPLINES <- 3L

model_dir <- file.path(
  dir_output,
  "gdm_final"
)

table_dir <- file.path(
  dir_tables,
  "gdm_final"
)

figure_dir <- file.path(
  dir_figures,
  "gdm_final"
)

for (directory in c(
  model_dir,
  table_dir,
  figure_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOAD ZENODO DATA
# =============================================================================

message("Loading processed Zenodo datasets...")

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

pairwise_df <- readRDS(
  file.path(
    dir_model_data,
    "pairwise_df_P2.rds"
  )
)

corine$siteID <- as.character(corine$siteID)
spectral$siteID <- as.character(spectral$siteID)

pairwise_df$site_i <- as.character(
  pairwise_df$site_i
)

pairwise_df$site_j <- as.character(
  pairwise_df$site_j
)


# =============================================================================
# 2. QUALITY CONTROL
# =============================================================================

required_pair_cols <- c(
  "site_i",
  "site_j",
  "jaccard_birds",
  "x_i",
  "y_i",
  "x_j",
  "y_j"
)

if (!all(required_pair_cols %in% names(pairwise_df))) {
  stop("Missing required pairwise columns.")
}

for (dataset in list(corine, spectral)) {
  if (
    anyNA(dataset$siteID) ||
    anyDuplicated(dataset$siteID) > 0
  ) {
    stop("Missing or duplicated site identifiers.")
  }
}

if (
  anyNA(pairwise_df[, required_pair_cols])
) {
  stop("Missing pairwise values.")
}

numeric_pair_cols <- c(
  "jaccard_birds",
  "x_i",
  "y_i",
  "x_j",
  "y_j"
)

if (
  any(!is.finite(as.matrix(
    pairwise_df[
      ,
      numeric_pair_cols,
      drop = FALSE
    ]
  )))
) {
  stop("Non-finite pairwise values.")
}

if (
  any(pairwise_df$jaccard_birds < 0 |
      pairwise_df$jaccard_birds > 1)
) {
  stop("Invalid Jaccard dissimilarity.")
}

if (any(pairwise_df$site_i == pairwise_df$site_j)) {
  stop("Self-comparisons found.")
}

sites <- sort(
  unique(c(
    pairwise_df$site_i,
    pairwise_df$site_j
  ))
)

n_sites <- length(sites)
n_pairs <- nrow(pairwise_df)

if (
  n_sites != 557L ||
  n_pairs != choose(n_sites, 2)
) {
  stop("Expected 557 cells and 154846 unique pairs.")
}

pair_keys <- paste(
  pmin(pairwise_df$site_i, pairwise_df$site_j),
  pmax(pairwise_df$site_i, pairwise_df$site_j),
  sep = "__"
)

if (anyDuplicated(pair_keys) > 0) {
  stop("Duplicated site pairs detected.")
}

message("Valid sites: ", n_sites)
message("Unique pairs: ", n_pairs)


# =============================================================================
# 3. ALIGN COMPOSITION DATA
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
  stop("Missing or non-finite composition values.")
}

if (
  any(corine_mat < 0 | corine_mat > 1) ||
  any(spectral_mat < 0 | spectral_mat > 1)
) {
  stop("Composition proportions outside [0,1].")
}

if (
  any(abs(rowSums(corine_mat) - 1) > 1e-4) ||
  any(abs(rowSums(spectral_mat) - 1) > 1e-4)
) {
  stop("Environmental proportions do not sum to one.")
}

message("Composition quality checks passed.")


# =============================================================================
# 4. FINAL PCA: CORINE AND LANDSAT
# =============================================================================

message("Fitting final 8-axis PCA models...")

# Apply square-root transformation to class proportions.

corine_transformed <- sqrt(corine_mat)
spectral_transformed <- sqrt(spectral_mat)

# Fit two independent PCA models.

corine_pca <- stats::prcomp(
  corine_transformed,
  center = TRUE,
  scale. = FALSE
)

spectral_pca <- stats::prcomp(
  spectral_transformed,
  center = TRUE,
  scale. = FALSE
)

axes <- seq_len(N_PCA_AXES)

if (
  any(corine_pca$sdev[axes] <= 1e-10) ||
  any(spectral_pca$sdev[axes] <= 1e-10)
) {
  stop("Insufficient non-zero PCA dimensions.")
}

# Extract retained PCA scores.

corine_scores <- corine_pca$x[
  ,
  axes,
  drop = FALSE
]

spectral_scores <- spectral_pca$x[
  ,
  axes,
  drop = FALSE
]

corine_predictors <- paste0(
  "corine_PC",
  axes
)

spectral_predictors <- paste0(
  "spectral_PC",
  axes
)

colnames(corine_scores) <- corine_predictors
colnames(spectral_scores) <- spectral_predictors

site_environment <- data.frame(
  siteID = sites,
  corine_scores,
  spectral_scores,
  check.names = FALSE
)

# Save PCA objects for full reproducibility.

saveRDS(
  list(
    corine = corine_pca,
    spectral = spectral_pca,
    n_axes = N_PCA_AXES
  ),
  file.path(
    model_dir,
    "final_pca_models_P2.rds"
  )
)

saveRDS(
  site_environment,
  file.path(
    model_dir,
    "final_pca_site_scores_P2.rds"
  )
)

readr::write_csv(
  site_environment,
  file.path(
    table_dir,
    "final_pca_site_scores_P2.csv"
  )
)


# =============================================================================
# 5. PCA VARIANCE EXPLAINED
# =============================================================================

extract_pca_variance <- function(
    pca,
    dataset_name
) {
  
  eigenvalues <- pca$sdev^2
  
  explained <- eigenvalues / sum(eigenvalues)
  
  tibble::tibble(
    dataset = dataset_name,
    axis = seq_along(explained),
    variance_fraction = explained,
    variance_percent = 100 * explained,
    cumulative_fraction = cumsum(explained),
    cumulative_percent = 100 * cumsum(explained),
    retained = axis <= N_PCA_AXES
  )
}

pca_variance <- dplyr::bind_rows(
  extract_pca_variance(
    corine_pca,
    "CORINE"
  ),
  extract_pca_variance(
    spectral_pca,
    "Landsat"
  )
)

pca_retained_summary <- pca_variance %>%
  dplyr::filter(
    axis == N_PCA_AXES
  ) %>%
  dplyr::select(
    dataset,
    retained_axes = axis,
    cumulative_percent
  )

message("Variance represented by selected PCA axes:")

print(pca_retained_summary)

readr::write_csv(
  pca_variance,
  file.path(
    table_dir,
    "final_pca_variance_P2.csv"
  )
)

readr::write_csv(
  pca_retained_summary,
  file.path(
    table_dir,
    "final_pca_retained_summary_P2.csv"
  )
)


# =============================================================================
# 6. PCA LOADINGS
# =============================================================================

extract_pca_loadings <- function(
    pca,
    dataset_name
) {
  
  loadings <- pca$rotation[
    ,
    axes,
    drop = FALSE
  ]
  
  result <- as.data.frame(loadings)
  
  names(result) <- paste0(
    "PC",
    axes
  )
  
  result <- tibble::rownames_to_column(
    result,
    var = "environmental_class"
  )
  
  result$dataset <- dataset_name
  
  result
}

pca_loadings <- dplyr::bind_rows(
  extract_pca_loadings(
    corine_pca,
    "CORINE"
  ),
  extract_pca_loadings(
    spectral_pca,
    "Landsat"
  )
)

readr::write_csv(
  pca_loadings,
  file.path(
    table_dir,
    "final_pca_loadings_P2.csv"
  )
)

# Identify classes with the strongest absolute loadings.
# PCA loading signs are arbitrary and should not be
# interpreted without their associated class labels.

top_pca_loadings <- pca_loadings %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(
      paste0("PC", axes)
    ),
    names_to = "axis",
    values_to = "loading"
  ) %>%
  dplyr::group_by(dataset, axis) %>%
  dplyr::slice_max(
    order_by = abs(loading),
    n = 5,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()

readr::write_csv(
  top_pca_loadings,
  file.path(
    table_dir,
    "final_pca_top_loadings_P2.csv"
  )
)


# =============================================================================
# 7. PCA SCREE PLOT
# =============================================================================

pca_plot <- pca_variance %>%
  dplyr::filter(axis <= 15) %>%
  ggplot2::ggplot(
    ggplot2::aes(
      x = axis,
      y = cumulative_percent,
      colour = dataset
    )
  ) +
  ggplot2::geom_line(
    linewidth = 0.9
  ) +
  ggplot2::geom_point(
    size = 2
  ) +
  ggplot2::geom_vline(
    xintercept = N_PCA_AXES,
    linetype = "dashed"
  ) +
  ggplot2::scale_x_continuous(
    breaks = 1:15
  ) +
  ggplot2::labs(
    title = "Environmental PCA variance explained",
    subtitle = "Selected model: 8 PCA axes per dataset",
    x = "Number of PCA axes",
    y = "Cumulative variance explained (%)",
    colour = "Dataset"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  filename = file.path(
    figure_dir,
    "final_pca_variance_P2.png"
  ),
  plot = pca_plot,
  width = 8,
  height = 5,
  dpi = 300
)


# =============================================================================
# 8. DEFINE GDM MODEL SUBSETS
# =============================================================================

gdm_settings <- list(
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


# =============================================================================
# 9. BUILD GDM SITE-PAIR DATA
# =============================================================================

build_gdm_data <- function(
    pair_data,
    site_scores,
    predictors
) {
  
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
  
  result <- data.frame(
    distance = pair_data$jaccard_birds,
    weights = rep(1, nrow(pair_data)),
    
    s1.xCoord = pair_data$x_i,
    s1.yCoord = pair_data$y_i,
    
    s2.xCoord = pair_data$x_j,
    s2.yCoord = pair_data$y_j,
    
    check.names = FALSE
  )
  
  # The geographic-only model does not
  # require environmental predictor columns.
  
  if (length(predictors) > 0L) {
    
    if (!all(predictors %in% names(site_scores))) {
      stop("Missing PCA predictor columns.")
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
# 10. FIT THE SEVEN FINAL GDM MODELS
# =============================================================================

message("Fitting final GDM models...")

fit_gdm_subset <- function(settings) {
  
  model_data <- build_gdm_data(
    pair_data = pairwise_df,
    site_scores = site_environment,
    predictors = settings$predictors
  )
  
  n_environmental <- length(
    settings$predictors
  )
  
  n_predictors <- n_environmental +
    as.integer(settings$geo)
  
  if (n_predictors < 1L) {
    stop("GDM requires at least one predictor.")
  }
  
  spline_counts <- rep(
    N_SPLINES,
    n_predictors
  )
  
  fitted_model <- gdm::gdm(
    data = model_data,
    geo = settings$geo,
    splines = spline_counts
  )
  
  if (
    length(fitted_model$explained) != 1L ||
    !is.finite(fitted_model$explained)
  ) {
    stop("Invalid GDM explained deviance.")
  }
  
  fitted_model
}

gdm_models <- list()

for (model_name in names(gdm_settings)) {
  
  message("Fitting GDM: ", model_name)
  
  fitted_model <- fit_gdm_subset(
    gdm_settings[[model_name]]
  )
  
  gdm_models[[model_name]] <- fitted_model
  
  # Save every model separately.
  
  saveRDS(
    fitted_model,
    file.path(
      model_dir,
      paste0(
        "final_gdm_",
        model_name,
        "_P2.rds"
      )
    )
  )
}

saveRDS(
  gdm_models,
  file.path(
    model_dir,
    "final_gdm_all_models_P2.rds"
  )
)


# =============================================================================
# 11. GDM MODEL SUMMARY
# =============================================================================

# The gdm package reports deviance explained
# as a percentage, not a fraction.

gdm_summary <- tibble::tibble(
  model = names(gdm_models),
  
  n_sites = n_sites,
  n_pairs = n_pairs,
  
  n_environmental_predictors = vapply(
    gdm_settings,
    function(x) length(x$predictors),
    integer(1)
  ),
  
  geographic_distance = vapply(
    gdm_settings,
    function(x) x$geo,
    logical(1)
  ),
  
  deviance_explained_percent = vapply(
    gdm_models,
    function(model) {
      as.numeric(model$explained)
    },
    numeric(1)
  )
) %>%
  dplyr::mutate(
    deviance_explained_fraction =
      deviance_explained_percent / 100
  )

message("--------------------------------------------------")
message("FINAL GDM MODEL SUMMARY")
message("--------------------------------------------------")

print(gdm_summary, width = Inf)

readr::write_csv(
  gdm_summary,
  file.path(
    table_dir,
    "final_gdm_model_summary_P2.csv"
  )
)


# =============================================================================
# 12. DESCRIPTIVE GDM DEVIANCE PARTITIONING
# =============================================================================

# These fractions are differences between
# independently fitted nonlinear models.
#
# They are descriptive in-sample contributions,
# not independent causal effects.
#
# The shared component combines all overlap
# among the three predictor groups.

deviance_values <- stats::setNames(
  gdm_summary$deviance_explained_fraction,
  gdm_summary$model
)

full <- deviance_values[["full"]]

unique_distance <- full -
  deviance_values[["corine_spectral"]]

unique_corine <- full -
  deviance_values[["distance_spectral"]]

unique_spectral <- full -
  deviance_values[["distance_corine"]]

shared <- full -
  unique_distance -
  unique_corine -
  unique_spectral

unexplained <- 1 - full

gdm_varpart <- tibble::tibble(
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
  )
) %>%
  dplyr::mutate(
    percent = 100 * fraction
  )

if (
  abs(sum(gdm_varpart$fraction) - 1) > 1e-8
) {
  stop("Deviance partitioning does not sum to one.")
}

if (any(gdm_varpart$fraction < 0)) {
  warning(
    "A negative descriptive GDM partition was obtained. ",
    "Do not truncate it; interpret the model comparison."
  )
}

message("--------------------------------------------------")
message("FINAL GDM DEVIANCE PARTITIONING")
message("--------------------------------------------------")

print(gdm_varpart)

readr::write_csv(
  gdm_varpart,
  file.path(
    table_dir,
    "final_gdm_varpart_P2.csv"
  )
)

saveRDS(
  gdm_varpart,
  file.path(
    model_dir,
    "final_gdm_varpart_P2.rds"
  )
)


# =============================================================================
# 13. FINAL MODEL FITTED-VALUE DIAGNOSTICS
# =============================================================================

message("Calculating final GDM diagnostics...")

# Predict using the full model on the data
# used to fit it.
#
# These values describe in-sample fit only.

full_gdm_data <- build_gdm_data(
  pair_data = pairwise_df,
  site_scores = site_environment,
  predictors = gdm_settings$full$predictors
)

full_predictions <- as.numeric(
  stats::predict(
    gdm_models$full,
    data = full_gdm_data
  )
)

if (
  length(full_predictions) != n_pairs ||
  any(!is.finite(full_predictions)) ||
  any(full_predictions < -1e-8 |
      full_predictions > 1 + 1e-8)
) {
  stop("Invalid full-model predictions.")
}

full_residuals <-
  pairwise_df$jaccard_birds -
  full_predictions

full_diagnostics <- tibble::tibble(
  n_pairs = n_pairs,
  
  mean_observed = mean(
    pairwise_df$jaccard_birds
  ),
  
  mean_predicted = mean(
    full_predictions
  ),
  
  rmse_in_sample = sqrt(
    mean(full_residuals^2)
  ),
  
  mae_in_sample = mean(
    abs(full_residuals)
  ),
  
  mean_residual = mean(
    full_residuals
  ),
  
  explained_deviance_percent =
    as.numeric(
      gdm_models$full$explained
    )
)

message("Full model diagnostics:")

print(full_diagnostics)

readr::write_csv(
  full_diagnostics,
  file.path(
    table_dir,
    "final_gdm_diagnostics_P2.csv"
  )
)

# Preserve fitted and observed values for later checks.

prediction_data <- tibble::tibble(
  site_i = pairwise_df$site_i,
  site_j = pairwise_df$site_j,
  observed_jaccard = pairwise_df$jaccard_birds,
  predicted_jaccard = full_predictions,
  residual = full_residuals
)

saveRDS(
  prediction_data,
  file.path(
    model_dir,
    "final_gdm_predictions_P2.rds"
  )
)

# A random sample is used only for plotting.
# All observations are retained in the saved RDS.

set.seed(123)

plot_indices <- sample(
  seq_len(nrow(prediction_data)),
  size = min(10000L, nrow(prediction_data))
)

diagnostic_plot <- ggplot2::ggplot(
  prediction_data[plot_indices, ],
  ggplot2::aes(
    x = predicted_jaccard,
    y = observed_jaccard
  )
) +
  ggplot2::geom_point(
    alpha = 0.12,
    size = 0.5
  ) +
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  ggplot2::labs(
    title = "Final GDM: observed vs predicted dissimilarity",
    subtitle = "In-sample diagnostic (10,000 sampled pairs)",
    x = "Predicted bird Jaccard dissimilarity",
    y = "Observed bird Jaccard dissimilarity"
  ) +
  ggplot2::theme_bw(
    base_size = 12
  )

ggplot2::ggsave(
  filename = file.path(
    figure_dir,
    "final_gdm_observed_vs_predicted_P2.png"
  ),
  plot = diagnostic_plot,
  width = 7,
  height = 6,
  dpi = 300
)


# =============================================================================
# 14. EXTRACT GDM I-SPLINE CURVES
# =============================================================================

message("Extracting GDM I-spline curves...")

# I-spline curves describe the fitted nonlinear
# contribution of each environmental predictor.
#
# PCA-axis directions and signs are arbitrary.
# Interpret each axis jointly with its PCA loadings.
#
# Geographic distance is fitted as a separate
# geographic predictor when geo = TRUE.

extract_final_isplines <- function(model) {
  
  if (!("isplineExtract" %in%
        getNamespaceExports("gdm"))) {
    warning(
      "isplineExtract is not exported by this gdm version."
    )
    return(NULL)
  }
  
  curves <- tryCatch(
    gdm::isplineExtract(model),
    error = function(e) {
      warning(
        "Could not extract I-splines: ",
        conditionMessage(e)
      )
      NULL
    }
  )
  
  if (is.null(curves)) {
    return(NULL)
  }
  
  if (
    !all(c("x", "y") %in% names(curves))
  ) {
    warning("Unexpected I-spline output structure.")
    return(NULL)
  }
  
  x_values <- as.matrix(curves$x)
  y_values <- as.matrix(curves$y)
  
  if (
    !identical(dim(x_values), dim(y_values)) ||
    ncol(x_values) == 0L
  ) {
    warning("I-spline matrix dimensions do not match.")
    return(NULL)
  }
  
  predictor_names <- colnames(y_values)
  
  if (
    is.null(predictor_names) ||
    length(predictor_names) != ncol(y_values) ||
    anyNA(predictor_names) ||
    any(!nzchar(predictor_names))
  ) {
    predictor_names <- paste0(
      "Predictor_",
      seq_len(ncol(y_values))
    )
  }
  
  curve_data <- purrr::map_dfr(
    seq_len(ncol(x_values)),
    function(k) {
      
      tibble::tibble(
        predictor = predictor_names[k],
        predictor_value = x_values[, k],
        spline_value = y_values[, k]
      )
    }
  )
  
  curve_data
}

ispline_data <- extract_final_isplines(
  gdm_models$full
)

if (!is.null(ispline_data)) {
  
  if (any(!is.finite(as.matrix(
    ispline_data[, c(
      "predictor_value",
      "spline_value"
    )]
  )))) {
    warning("Non-finite I-spline values detected.")
  } else {
    
    readr::write_csv(
      ispline_data,
      file.path(
        table_dir,
        "final_gdm_isplines_P2.csv"
      )
    )
    
    ispline_plot <- ggplot2::ggplot(
      ispline_data,
      ggplot2::aes(
        x = predictor_value,
        y = spline_value
      )
    ) +
      ggplot2::geom_line(
        linewidth = 0.8
      ) +
      ggplot2::facet_wrap(
        ~ predictor,
        scales = "free_x",
        ncol = 4
      ) +
      ggplot2::labs(
        title = "Final GDM I-spline functions",
        subtitle = "Eight PCA axes per dataset",
        x = "Predictor value",
        y = "Cumulative I-spline contribution"
      ) +
      ggplot2::theme_bw(
        base_size = 10
      )
    
    ggplot2::ggsave(
      filename = file.path(
        figure_dir,
        "final_gdm_isplines_P2.png"
      ),
      plot = ispline_plot,
      width = 14,
      height = 12,
      dpi = 300
    )
    
    message("I-spline curves saved successfully.")
  }
  
} else {
  
  message(
    "I-spline extraction was skipped. ",
    "All fitted GDM models remain saved."
  )
}


# =============================================================================
# 15. SAVE ANALYSIS SETTINGS
# =============================================================================

analysis_settings <- list(
  period = "P2_2014_2017",
  atlas_source = "Zenodo 22958308",
  n_sites = n_sites,
  n_pairs = n_pairs,
  n_corine_pca = N_PCA_AXES,
  n_spectral_pca = N_PCA_AXES,
  composition_transformation = "square_root",
  pca_center = TRUE,
  pca_scale = FALSE,
  gdm_splines_per_predictor = N_SPLINES,
  geographic_distance = "EPSG3035_projected_coordinates",
  gdm_geo = TRUE,
  response = "binary_Jaccard",
  model_selection = paste(
    "8 axes selected from spatial cross-validation",
    "and Landsat coverage sensitivity analyses"
  ),
  gdm_version = as.character(
    utils::packageVersion("gdm")
  ),
  r_version = R.version.string
)

saveRDS(
  analysis_settings,
  file.path(
    model_dir,
    "final_gdm_analysis_settings_P2.rds"
  )
)


# =============================================================================
# 16. FINAL REPORT
# =============================================================================

message("--------------------------------------------------")
message("FINAL ZENODO GDM ANALYSIS COMPLETED")
message("--------------------------------------------------")

message("Grid cells: ", n_sites)

message("Unique site pairs: ", n_pairs)

message("CORINE PCA axes: ", N_PCA_AXES)

message("Landsat PCA axes: ", N_PCA_AXES)

message(
  "Full GDM deviance explained (%): ",
  round(
    as.numeric(gdm_models$full$explained),
    3
  )
)

message(
  "Unique multispectral contribution (%): ",
  round(
    100 * unique_spectral,
    3
  )
)

message("Model objects: ", model_dir)
message("Tables: ", table_dir)
message("Figures: ", figure_dir)

message("Final GDM results saved successfully.")
