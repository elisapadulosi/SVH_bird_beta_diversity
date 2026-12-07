
# =============================================================================
# 05_temporal_turnover_analysis.R
#
# TEMPORAL BIRD COMMUNITY TURNOVER - ZENODO ATLAS
#
# P1: 1985-1989
# P2: 2014-2017
#
# Environmental periods:
# CORINE: CLC1990 and CLC2018
# Landsat: multispectral compositions P1 and P2
#
# Methods:
# - Temporal binary Jaccard dissimilarity
# - Temporal CORINE Bray-Curtis dissimilarity
# - Temporal Landsat Bray-Curtis dissimilarity
# - Linear regression
# - Adjusted R-squared variance partitioning
# - Landsat coverage sensitivity analysis
#
# Outputs are saved exclusively in Zenodo directories.
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting Zenodo temporal turnover analysis...")

# IMPORTANT:
#
# Set this to TRUE only after verifying that P1 and P2
# spectral_class values refer to the same spectral classes.
#
# For example, both images must use a common fitted
# classifier and identical class labels, or a documented
# cross-period class alignment.
#
# Separate K-means fits without class alignment are
# NOT sufficient for temporal Bray-Curtis comparisons.

# Confirmed from 04B_Spectral_clustering.js:
# - One pooled P1/P2 training sample
# - Common feature standardization
# - One fitted 30-class K-means classifier
# - Same classifier applied to both periods
#
# This confirms class-label correspondence.
# Radiometric comparability of 04A composites
# remains a separate methodological consideration.

CONFIRM_SPECTRAL_CLASS_COMPARABILITY <- TRUE

if (!CONFIRM_SPECTRAL_CLASS_COMPARABILITY) {
  stop(
    "Temporal Landsat class comparability has not been confirmed. ",
    "Verify the P1/P2 Earth Engine classification workflow ",
    "before setting CONFIRM_SPECTRAL_CLASS_COMPARABILITY = TRUE."
  )
}

COVERAGE_THRESHOLD <- 0.80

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

table_temporal_dir <- file.path(
  dir_tables,
  "temporal"
)

for (directory in c(
  dir_model_data,
  model_dir,
  varpart_dir,
  table_model_dir,
  table_varpart_dir,
  table_temporal_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOAD PROCESSED DATA
# =============================================================================

grid <- readRDS(
  file.path(
    dir_grid_processed,
    "grid_10km.rds"
  )
)

bird_P1 <- readRDS(
  file.path(
    dir_bird_processed,
    "bird_pa_P1.rds"
  )
)

bird_P2 <- readRDS(
  file.path(
    dir_bird_processed,
    "bird_pa_P2.rds"
  )
)

corine_P1 <- readRDS(
  file.path(
    dir_corine_processed,
    "corine_composition_P1.rds"
  )
)

corine_P2 <- readRDS(
  file.path(
    dir_corine_processed,
    "corine_composition_P2.rds"
  )
)

spectral_P1 <- readRDS(
  file.path(
    dir_spectral_processed,
    "spectral_composition_P1.rds"
  )
)

spectral_P2 <- readRDS(
  file.path(
    dir_spectral_processed,
    "spectral_composition_P2.rds"
  )
)


# =============================================================================
# 2. STANDARDISE AND CHECK SITE IDENTIFIERS
# =============================================================================

datasets <- list(
  grid = grid,
  bird_P1 = bird_P1,
  bird_P2 = bird_P2,
  corine_P1 = corine_P1,
  corine_P2 = corine_P2,
  spectral_P1 = spectral_P1,
  spectral_P2 = spectral_P2
)

for (dataset_name in names(datasets)) {
  
  dataset <- datasets[[dataset_name]]
  
  if (!("siteID" %in% names(dataset))) {
    stop("Missing siteID in: ", dataset_name)
  }
  
  dataset$siteID <- as.character(dataset$siteID)
  
  if (
    anyNA(dataset$siteID) ||
    any(!nzchar(dataset$siteID)) ||
    anyDuplicated(dataset$siteID) > 0L
  ) {
    stop(
      "Invalid or duplicated siteID in: ",
      dataset_name
    )
  }
  
  datasets[[dataset_name]] <- dataset
}

grid <- datasets$grid

bird_P1 <- datasets$bird_P1
bird_P2 <- datasets$bird_P2

corine_P1 <- datasets$corine_P1
corine_P2 <- datasets$corine_P2

spectral_P1 <- datasets$spectral_P1
spectral_P2 <- datasets$spectral_P2


# =============================================================================
# 3. IDENTIFY COMPOSITION COLUMNS
# =============================================================================

# Bird species must be comparable between periods.
# Reorder both period matrices using identical columns.

bird_cols_P1 <- setdiff(
  names(bird_P1),
  "siteID"
)

bird_cols_P2 <- setdiff(
  names(bird_P2),
  "siteID"
)

if (!setequal(bird_cols_P1, bird_cols_P2)) {
  stop(
    "Bird species columns differ between periods. ",
    "Check the P1/P2 species union."
  )
}

bird_cols <- sort(bird_cols_P1)

# CORINE classes must use identical class codes.

corine_cols_P1 <- grep(
  "^corine_",
  names(corine_P1),
  value = TRUE
)

corine_cols_P2 <- grep(
  "^corine_",
  names(corine_P2),
  value = TRUE
)

if (!setequal(corine_cols_P1, corine_cols_P2)) {
  stop(
    "CORINE composition classes differ between periods."
  )
}

corine_cols <- sort(corine_cols_P1)

# Landsat: same 30 class identifiers across periods.
# This column check does NOT prove that the class
# definitions are environmentally comparable.

spectral_cols <- sprintf(
  "spec_class_%02d",
  1:30
)

if (
  !all(spectral_cols %in% names(spectral_P1)) ||
  !all(spectral_cols %in% names(spectral_P2))
) {
  stop("Missing Landsat spectral class columns.")
}

if (
  length(bird_cols) == 0L ||
  length(corine_cols) == 0L
) {
  stop("No species or CORINE class columns found.")
}


# =============================================================================
# 4. IDENTIFY SITES WITH VALID TEMPORAL DATA
# =============================================================================

required_spectral_metadata <- c(
  "has_valid_spectral_data",
  "valid_pixels",
  "valid_fraction"
)

for (dataset in list(spectral_P1, spectral_P2)) {
  if (
    !all(required_spectral_metadata %in% names(dataset))
  ) {
    stop("Missing spectral quality-control metadata.")
  }
}

valid_spectral_sites <- function(data) {
  
  data %>%
    dplyr::filter(
      !is.na(has_valid_spectral_data),
      has_valid_spectral_data == TRUE,
      !is.na(valid_pixels),
      is.finite(valid_pixels),
      valid_pixels > 0,
      !is.na(valid_fraction),
      is.finite(valid_fraction),
      valid_fraction > 0,
      valid_fraction <= 1
    ) %>%
    dplyr::pull(siteID)
}

valid_spectral_P1 <- valid_spectral_sites(spectral_P1)
valid_spectral_P2 <- valid_spectral_sites(spectral_P2)

temporal_sites <- Reduce(
  intersect,
  list(
    grid$siteID,
    bird_P1$siteID,
    bird_P2$siteID,
    corine_P1$siteID,
    corine_P2$siteID,
    valid_spectral_P1,
    valid_spectral_P2
  )
)

temporal_sites <- sort(temporal_sites)

n_sites <- length(temporal_sites)

message(
  "Grid cells with complete temporal data: ",
  n_sites
)

if (n_sites < 3L) {
  stop("Insufficient cells for temporal turnover analysis.")
}

if (n_sites != 557L) {
  warning(
    "Expected 557 temporal cells, found ",
    n_sites
  )
}


# =============================================================================
# 5. ALIGN COMPOSITION MATRICES
# =============================================================================

align_matrix <- function(
    data,
    site_ids,
    columns
) {
  
  idx <- match(site_ids, data$siteID)
  
  if (anyNA(idx)) {
    stop("Site alignment failed.")
  }
  
  mat <- as.matrix(
    data[idx, columns, drop = FALSE]
  )
  
  storage.mode(mat) <- "numeric"
  rownames(mat) <- site_ids
  
  if (any(!is.finite(mat))) {
    stop("Missing or non-finite composition values.")
  }
  
  mat
}

bird_matrix_P1 <- align_matrix(
  bird_P1, temporal_sites, bird_cols
)

bird_matrix_P2 <- align_matrix(
  bird_P2, temporal_sites, bird_cols
)

corine_matrix_P1 <- align_matrix(
  corine_P1, temporal_sites, corine_cols
)

corine_matrix_P2 <- align_matrix(
  corine_P2, temporal_sites, corine_cols
)

spectral_matrix_P1 <- align_matrix(
  spectral_P1, temporal_sites, spectral_cols
)

spectral_matrix_P2 <- align_matrix(
  spectral_P2, temporal_sites, spectral_cols
)


# =============================================================================
# 6. QUALITY CONTROL
# =============================================================================

# Birds: binary presence-absence.

if (
  !all(bird_matrix_P1 %in% c(0, 1)) ||
  !all(bird_matrix_P2 %in% c(0, 1))
) {
  stop("Bird data must contain only 0 and 1.")
}

if (
  any(rowSums(bird_matrix_P1) == 0) ||
  any(rowSums(bird_matrix_P2) == 0)
) {
  stop("Empty bird communities detected.")
}

# Environmental proportions.

check_proportions <- function(mat, label) {
  
  if (
    any(mat < 0 | mat > 1) ||
    any(abs(rowSums(mat) - 1) > 1e-4)
  ) {
    stop("Invalid composition proportions: ", label)
  }
}

check_proportions(
  corine_matrix_P1, "CORINE P1"
)

check_proportions(
  corine_matrix_P2, "CORINE P2"
)

check_proportions(
  spectral_matrix_P1, "Landsat P1"
)

check_proportions(
  spectral_matrix_P2, "Landsat P2"
)

message("All temporal composition checks passed.")


# =============================================================================
# 7. CALCULATE TEMPORAL DISSIMILARITIES
# =============================================================================

message("Calculating temporal dissimilarities...")

# Binary Jaccard:
# 1 - shared species / union of species.

shared_species <- rowSums(
  bird_matrix_P1 == 1 &
    bird_matrix_P2 == 1
)

species_union <- rowSums(
  bird_matrix_P1 == 1 |
    bird_matrix_P2 == 1
)

if (any(species_union == 0)) {
  stop("Undefined temporal Jaccard dissimilarity.")
}

temporal_jaccard <- 1 -
  shared_species / species_union

# Bray-Curtis for environmental compositions.
# Since both periods sum to 1:
#
# Bray-Curtis = sum(abs(P1 - P2)) / 2

temporal_corine <- rowSums(
  abs(corine_matrix_P1 - corine_matrix_P2)
) / (
  rowSums(corine_matrix_P1) +
    rowSums(corine_matrix_P2)
)

temporal_spectral <- rowSums(
  abs(spectral_matrix_P1 - spectral_matrix_P2)
) / (
  rowSums(spectral_matrix_P1) +
    rowSums(spectral_matrix_P2)
)

dissimilarity_matrix <- cbind(
  temporal_jaccard,
  temporal_corine,
  temporal_spectral
)

if (
  any(!is.finite(dissimilarity_matrix)) ||
  any(dissimilarity_matrix < -1e-8) ||
  any(dissimilarity_matrix > 1 + 1e-8)
) {
  stop("Invalid temporal dissimilarities.")
}


# =============================================================================
# 8. CREATE TEMPORAL MODEL DATA
# =============================================================================

temporal_model_df <- tibble::tibble(
  siteID = temporal_sites,
  
  temporal_jaccard_birds = temporal_jaccard,
  
  temporal_bc_corine = temporal_corine,
  
  temporal_spectral_dissim = temporal_spectral,
  
  bird_richness_P1 = rowSums(bird_matrix_P1),
  
  bird_richness_P2 = rowSums(bird_matrix_P2),
  
  bird_species_shared = shared_species,
  
  bird_species_union = species_union
)

# Coverage metadata aligned by siteID.

coverage_P1 <- spectral_P1 %>%
  dplyr::select(
    siteID,
    valid_fraction_P1 = valid_fraction,
    valid_pixels_P1 = valid_pixels
  )

coverage_P2 <- spectral_P2 %>%
  dplyr::select(
    siteID,
    valid_fraction_P2 = valid_fraction,
    valid_pixels_P2 = valid_pixels
  )

temporal_model_df <- temporal_model_df %>%
  dplyr::left_join(
    coverage_P1,
    by = "siteID"
  ) %>%
  dplyr::left_join(
    coverage_P2,
    by = "siteID"
  )

if (
  nrow(temporal_model_df) != n_sites ||
  anyNA(temporal_model_df)
) {
  stop("Temporal model data are incomplete.")
}

# Retain geometry for spatial analyses and maps.

temporal_model_data <- grid %>%
  dplyr::inner_join(
    temporal_model_df,
    by = "siteID"
  )

if (nrow(temporal_model_data) != n_sites) {
  stop("Temporal geometry alignment failed.")
}


# =============================================================================
# 9. SAVE MODEL-READY DATA
# =============================================================================

saveRDS(
  temporal_model_df,
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  )
)

saveRDS(
  temporal_model_data,
  file.path(
    dir_model_data,
    "temporal_model_data_P1_P2.rds"
  )
)

readr::write_csv(
  temporal_model_df,
  file.path(
    table_temporal_dir,
    "temporal_model_data_P1_P2.csv"
  )
)


# =============================================================================
# 10. MODEL AND PARTITIONING FUNCTIONS
# =============================================================================

fit_temporal_models <- function(data) {
  
  model_corine <- stats::lm(
    temporal_jaccard_birds ~ temporal_bc_corine,
    data = data
  )
  
  model_spectral <- stats::lm(
    temporal_jaccard_birds ~ temporal_spectral_dissim,
    data = data
  )
  
  model_full <- stats::lm(
    temporal_jaccard_birds ~
      temporal_bc_corine +
      temporal_spectral_dissim,
    data = data
  )
  
  models <- list(
    corine = model_corine,
    spectral = model_spectral,
    full = model_full
  )
  
  model_summary <- tibble::tibble(
    model = c(
      "CORINE",
      "Multispectral",
      "Full"
    ),
    
    n_cells = nrow(data),
    
    r2 = vapply(
      models,
      function(m) summary(m)$r.squared,
      numeric(1)
    ),
    
    adjusted_r2 = vapply(
      models,
      function(m) summary(m)$adj.r.squared,
      numeric(1)
    )
  )
  
  # Partition using adjusted R-squared.
  
  r_corine <- summary(
    model_corine
  )$adj.r.squared
  
  r_spectral <- summary(
    model_spectral
  )$adj.r.squared
  
  r_full <- summary(
    model_full
  )$adj.r.squared
  
  unique_corine <- r_full - r_spectral
  unique_spectral <- r_full - r_corine
  
  shared <- r_corine + r_spectral - r_full
  unexplained <- 1 - r_full
  
  varpart <- tibble::tibble(
    component = c(
      "Unique CORINE",
      "Unique multispectral",
      "Shared",
      "Unexplained"
    ),
    
    fraction = c(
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
    abs(sum(varpart$fraction) - 1) > 1e-8
  ) {
    stop("Variance partitioning does not sum to one.")
  }
  
  # Negative adjusted-R2 fractions are mathematically
  # possible and should not be silently truncated.
  
  if (any(varpart$fraction < 0)) {
    warning(
      "Negative partitioning fraction detected. ",
      "Inspect and interpret without truncation."
    )
  }
  
  list(
    models = models,
    summary = model_summary,
    varpart = varpart
  )
}


# =============================================================================
# 11. MAIN TEMPORAL LINEAR MODELS
# =============================================================================

message("Fitting main temporal linear models...")

main_results <- fit_temporal_models(
  temporal_model_df
)

model_corine <- main_results$models$corine
model_spectral <- main_results$models$spectral
model_full <- main_results$models$full

model_summary <- main_results$summary
varpart_temporal <- main_results$varpart

message("Main temporal model summary:")

print(model_summary)

message("Main temporal variance partitioning:")

print(varpart_temporal)


# =============================================================================
# 12. LANDSAT COVERAGE SENSITIVITY ANALYSIS
# =============================================================================

message("Running Landsat coverage sensitivity...")

# Both periods must meet the 80% threshold.

temporal_high_coverage <- temporal_model_df %>%
  dplyr::filter(
    valid_fraction_P1 >= COVERAGE_THRESHOLD,
    valid_fraction_P2 >= COVERAGE_THRESHOLD
  )

message(
  "Cells retained with >= 80% Landsat coverage: ",
  nrow(temporal_high_coverage)
)

message(
  "Cells excluded: ",
  nrow(temporal_model_df) -
    nrow(temporal_high_coverage)
)

if (nrow(temporal_high_coverage) < 3L) {
  stop("Too few cells for coverage sensitivity.")
}

coverage_results <- fit_temporal_models(
  temporal_high_coverage
)

coverage_model_summary <- coverage_results$summary
coverage_varpart <- coverage_results$varpart

message("Coverage sensitivity model summary:")

print(coverage_model_summary)

message("Coverage sensitivity variance partitioning:")

print(coverage_varpart)


# =============================================================================
# 13. COMPARE MAIN AND SENSITIVITY RESULTS
# =============================================================================

model_comparison <- dplyr::bind_rows(
  main_results$summary %>%
    dplyr::mutate(scenario = "all_valid"),
  
  coverage_model_summary %>%
    dplyr::mutate(scenario = "coverage_80")
) %>%
  dplyr::select(
    scenario,
    dplyr::everything()
  )

varpart_comparison <- dplyr::bind_rows(
  main_results$varpart %>%
    dplyr::mutate(scenario = "all_valid"),
  
  coverage_varpart %>%
    dplyr::mutate(scenario = "coverage_80")
) %>%
  dplyr::select(
    scenario,
    dplyr::everything()
  )


# =============================================================================
# 14. SUMMARY STATISTICS
# =============================================================================

temporal_summary <- temporal_model_df %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    
    mean_jaccard = mean(
      temporal_jaccard_birds
    ),
    
    median_jaccard = median(
      temporal_jaccard_birds
    ),
    
    mean_corine_bc = mean(
      temporal_bc_corine
    ),
    
    median_corine_bc = median(
      temporal_bc_corine
    ),
    
    mean_spectral_dissim = mean(
      temporal_spectral_dissim
    ),
    
    median_spectral_dissim = median(
      temporal_spectral_dissim
    ),
    
    mean_richness_P1 = mean(
      bird_richness_P1
    ),
    
    mean_richness_P2 = mean(
      bird_richness_P2
    )
  )

message("Temporal turnover summary:")

print(temporal_summary)


# =============================================================================
# 15. SAVE MODEL OBJECTS AND TABLES
# =============================================================================

saveRDS(
  main_results$models,
  file.path(
    model_dir,
    "temporal_lm_models_P1_P2.rds"
  )
)

saveRDS(
  varpart_temporal,
  file.path(
    varpart_dir,
    "temporal_variance_partitioning_P1_P2.rds"
  )
)

saveRDS(
  coverage_results$models,
  file.path(
    model_dir,
    "temporal_lm_models_coverage80_P1_P2.rds"
  )
)

saveRDS(
  coverage_varpart,
  file.path(
    varpart_dir,
    "temporal_variance_partitioning_coverage80_P1_P2.rds"
  )
)

readr::write_csv(
  model_summary,
  file.path(
    table_model_dir,
    "temporal_lm_model_summary_P1_P2.csv"
  )
)

readr::write_csv(
  varpart_temporal,
  file.path(
    table_varpart_dir,
    "temporal_variance_partitioning_P1_P2.csv"
  )
)

readr::write_csv(
  model_comparison,
  file.path(
    table_temporal_dir,
    "temporal_model_coverage_comparison.csv"
  )
)

readr::write_csv(
  varpart_comparison,
  file.path(
    table_temporal_dir,
    "temporal_varpart_coverage_comparison.csv"
  )
)

readr::write_csv(
  temporal_summary,
  file.path(
    table_temporal_dir,
    "temporal_summary_P1_P2.csv"
  )
)


# =============================================================================
# 16. SAVE ANALYSIS SETTINGS
# =============================================================================

temporal_settings <- list(
  atlas = "Zenodo 22958308",
  
  period_P1 = "1985-1989",
  period_P2 = "2014-2017",
  
  corine_P1 = "CLC1990",
  corine_P2 = "CLC2018",
  
  n_sites_main = nrow(temporal_model_df),
  
  n_sites_coverage80 =
    nrow(temporal_high_coverage),
  
  bird_dissimilarity = "binary_Jaccard",
  
  environmental_dissimilarity = "Bray_Curtis",
  
  spectral_classes_comparable =
    CONFIRM_SPECTRAL_CLASS_COMPARABILITY,
  
  coverage_threshold = COVERAGE_THRESHOLD,
  
  model_method = "linear_regression",
  
  variance_partitioning = "adjusted_R2"
)

saveRDS(
  temporal_settings,
  file.path(
    model_dir,
    "temporal_analysis_settings_P1_P2.rds"
  )
)


# =============================================================================
# 17. FINAL REPORT
# =============================================================================

message("--------------------------------------------------")
message("ZENODO TEMPORAL TURNOVER ANALYSIS COMPLETED")
message("--------------------------------------------------")

message(
  "Main analysis cells: ",
  nrow(temporal_model_df)
)

message(
  "Coverage sensitivity cells: ",
  nrow(temporal_high_coverage)
)

message(
  "Full model adjusted R-squared: ",
  round(
    summary(model_full)$adj.r.squared,
    4
  )
)

message(
  "Unique multispectral fraction: ",
  round(
    varpart_temporal$percent[
      varpart_temporal$component ==
        "Unique multispectral"
    ],
    3
  ),
  "%"
)

message("Temporal analysis results saved successfully.")
