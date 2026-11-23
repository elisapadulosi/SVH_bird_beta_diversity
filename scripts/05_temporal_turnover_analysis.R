# =============================================================================
# 05_temporal_turnover_analysis.R
# Purpose:
# Analyse temporal bird community turnover between two atlas periods.
#
# P1 = 1985–1989
# P2 = 2014–2017
#
# Environmental comparisons:
# CORINE: CLC1990 vs CLC2018
# Landsat: P1 vs P2 multispectral composition
#
# Methods:
# - Temporal Jaccard dissimilarity
# - CORINE Bray-Curtis dissimilarity
# - Multispectral composition dissimilarity
# - Linear models
# - Variance partitioning using adjusted R-squared
# =============================================================================


# =============================================================================
# 0. PROJECT SETUP
# =============================================================================

source("scripts/00_setup.R")

message("Starting temporal bird community turnover analysis...")


# =============================================================================
# 1. LOAD PROCESSED DATA
# =============================================================================

grid <- readRDS(
  file.path(dir_grid_processed, "grid_10km.rds")
)

bird_P1 <- readRDS(
  file.path(dir_bird_processed, "bird_pa_P1.rds")
)

bird_P2 <- readRDS(
  file.path(dir_bird_processed, "bird_pa_P2.rds")
)

corine_P1 <- readRDS(
  file.path(dir_corine_processed, "corine_composition_P1.rds")
)

corine_P2 <- readRDS(
  file.path(dir_corine_processed, "corine_composition_P2.rds")
)

spectral_P1 <- readRDS(
  file.path(dir_spectral_processed, "spectral_composition_P1.rds")
)

spectral_P2 <- readRDS(
  file.path(dir_spectral_processed, "spectral_composition_P2.rds")
)


# =============================================================================
# 2. STANDARDISE SITE IDENTIFIERS
# =============================================================================

grid$siteID <- as.character(grid$siteID)

bird_P1$siteID <- as.character(bird_P1$siteID)
bird_P2$siteID <- as.character(bird_P2$siteID)

corine_P1$siteID <- as.character(corine_P1$siteID)
corine_P2$siteID <- as.character(corine_P2$siteID)

spectral_P1$siteID <- as.character(spectral_P1$siteID)
spectral_P2$siteID <- as.character(spectral_P2$siteID)


# =============================================================================
# 3. IDENTIFY COMPOSITION COLUMNS
# =============================================================================

bird_cols <- setdiff(
  names(bird_P1),
  "siteID"
)

corine_cols <- grep(
  "^corine_",
  names(corine_P1),
  value = TRUE
)

spectral_cols <- sprintf(
  "spec_class_%02d",
  1:30
)

# Both periods must have identical composition columns.

if (!identical(names(bird_P1), names(bird_P2))) {
  stop("Bird species columns differ between periods.")
}

if (!identical(names(corine_P1), names(corine_P2))) {
  stop("CORINE class columns differ between periods.")
}

if (!all(spectral_cols %in% names(spectral_P1)) ||
    !all(spectral_cols %in% names(spectral_P2))) {
  stop("Missing multispectral class columns.")
}


# =============================================================================
# 4. IDENTIFY CELLS WITH COMPLETE TEMPORAL DATA
# =============================================================================

# Require valid multispectral information in both periods.

valid_spectral_P1 <- spectral_P1 %>%
  dplyr::filter(
    has_valid_spectral_data,
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

valid_spectral_P2 <- spectral_P2 %>%
  dplyr::filter(
    has_valid_spectral_data,
    valid_pixels > 0
  ) %>%
  dplyr::pull(siteID)

# Keep cells available in every dataset.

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

message(
  "Grid cells with complete temporal data: ",
  length(temporal_sites)
)

if (length(temporal_sites) < 3) {
  stop("Insufficient cells with complete temporal data.")
}


# =============================================================================
# 5. ALIGN COMPOSITION MATRICES
# =============================================================================

# All datasets must follow the same site order.

align_sites <- function(data, site_ids, columns) {
  
  result <- data %>%
    dplyr::filter(siteID %in% site_ids) %>%
    dplyr::arrange(match(siteID, site_ids))
  
  if (!identical(result$siteID, site_ids)) {
    stop("Site alignment failed.")
  }
  
  mat <- as.matrix(
    result[, columns, drop = FALSE]
  )
  
  storage.mode(mat) <- "numeric"
  
  rownames(mat) <- site_ids
  
  if (anyNA(mat)) {
    stop("Missing composition values detected.")
  }
  
  return(mat)
}


# Bird presence-absence matrices.

bird_matrix_P1 <- align_sites(
  bird_P1,
  temporal_sites,
  bird_cols
)

bird_matrix_P2 <- align_sites(
  bird_P2,
  temporal_sites,
  bird_cols
)


# CORINE composition matrices.

corine_matrix_P1 <- align_sites(
  corine_P1,
  temporal_sites,
  corine_cols
)

corine_matrix_P2 <- align_sites(
  corine_P2,
  temporal_sites,
  corine_cols
)


# Multispectral composition matrices.

spectral_matrix_P1 <- align_sites(
  spectral_P1,
  temporal_sites,
  spectral_cols
)

spectral_matrix_P2 <- align_sites(
  spectral_P2,
  temporal_sites,
  spectral_cols
)


# =============================================================================
# 6. QUALITY CONTROL
# =============================================================================

# Bird data must be binary.

if (!all(bird_matrix_P1 %in% c(0, 1)) ||
    !all(bird_matrix_P2 %in% c(0, 1))) {
  stop("Bird matrices must contain presence-absence values.")
}

# Avoid undefined dissimilarity for empty bird communities.

if (any(rowSums(bird_matrix_P1) == 0) ||
    any(rowSums(bird_matrix_P2) == 0)) {
  stop("Some bird communities have no recorded species.")
}

# Environmental proportions must sum to 1.

check_composition <- function(mat, label) {
  
  if (any(abs(rowSums(mat) - 1) > 1e-4)) {
    stop(label, " proportions do not sum to 1.")
  }
}

check_composition(corine_matrix_P1, "CORINE P1")
check_composition(corine_matrix_P2, "CORINE P2")

check_composition(spectral_matrix_P1, "Spectral P1")
check_composition(spectral_matrix_P2, "Spectral P2")


# =============================================================================
# 7. DISSIMILARITY FUNCTIONS
# =============================================================================

# Binary Jaccard dissimilarity:
# 1 - shared presences / union of presences.

jaccard_binary <- function(x, y) {
  
  intersection <- sum(x == 1 & y == 1)
  
  union <- sum(x == 1 | y == 1)
  
  if (union == 0) {
    return(NA_real_)
  }
  
  1 - intersection / union
}


# Bray-Curtis dissimilarity.

bray_curtis <- function(x, y) {
  
  denominator <- sum(x + y)
  
  if (denominator == 0) {
    return(NA_real_)
  }
  
  sum(abs(x - y)) / denominator
}


# =============================================================================
# 8. CALCULATE TEMPORAL DISSIMILARITIES
# =============================================================================

message("Calculating temporal dissimilarities...")

n_sites <- length(temporal_sites)

temporal_jaccard <- numeric(n_sites)
temporal_corine <- numeric(n_sites)
temporal_spectral <- numeric(n_sites)

for (i in seq_len(n_sites)) {
  
  # Bird community turnover.
  
  temporal_jaccard[i] <- jaccard_binary(
    bird_matrix_P1[i, ],
    bird_matrix_P2[i, ]
  )
  
  # CORINE land-cover composition change.
  
  temporal_corine[i] <- bray_curtis(
    corine_matrix_P1[i, ],
    corine_matrix_P2[i, ]
  )
  
  # Landsat multispectral composition change.
  
  temporal_spectral[i] <- bray_curtis(
    spectral_matrix_P1[i, ],
    spectral_matrix_P2[i, ]
  )
}


# =============================================================================
# 9. CREATE TEMPORAL MODEL DATA
# =============================================================================

temporal_model_df <- tibble::tibble(
  siteID = temporal_sites,
  temporal_jaccard_birds = temporal_jaccard,
  temporal_bc_corine = temporal_corine,
  temporal_spectral_dissim = temporal_spectral
)

# Add spectral coverage information.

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

# Check complete cases.

model_columns <- c(
  "temporal_jaccard_birds",
  "temporal_bc_corine",
  "temporal_spectral_dissim"
)

if (anyNA(temporal_model_df[, model_columns])) {
  stop("Missing temporal dissimilarities detected.")
}

if (any(
  !is.finite(as.matrix(temporal_model_df[, model_columns]))
)) {
  stop("Non-finite temporal dissimilarities detected.")
}

# Add grid geometry.

temporal_model_data <- grid %>%
  dplyr::inner_join(
    temporal_model_df,
    by = "siteID"
  )


# =============================================================================
# 10. SAVE MODEL-READY DATA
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


# =============================================================================
# 11. FIT LINEAR MODELS
# =============================================================================

message("Fitting temporal linear models...")

# Full model.

model_full <- lm(
  temporal_jaccard_birds ~
    temporal_bc_corine +
    temporal_spectral_dissim,
  data = temporal_model_df
)

# CORINE-only model.

model_corine <- lm(
  temporal_jaccard_birds ~ temporal_bc_corine,
  data = temporal_model_df
)

# Multispectral-only model.

model_spectral <- lm(
  temporal_jaccard_birds ~ temporal_spectral_dissim,
  data = temporal_model_df
)


# =============================================================================
# 12. MODEL SUMMARY
# =============================================================================

get_adj_r2 <- function(model) {
  summary(model)$adj.r.squared
}

r2_full <- get_adj_r2(model_full)
r2_corine <- get_adj_r2(model_corine)
r2_spectral <- get_adj_r2(model_spectral)

model_summary <- tibble::tibble(
  model = c(
    "CORINE",
    "Multispectral",
    "Full"
  ),
  n_cells = nrow(temporal_model_df),
  r2 = c(
    summary(model_corine)$r.squared,
    summary(model_spectral)$r.squared,
    summary(model_full)$r.squared
  ),
  adjusted_r2 = c(
    r2_corine,
    r2_spectral,
    r2_full
  )
)

print(model_summary)


# =============================================================================
# 13. VARIANCE PARTITIONING
# =============================================================================

# Unique CORINE.

unique_corine <- r2_full - r2_spectral

# Unique multispectral.

unique_spectral <- r2_full - r2_corine

# Shared contribution.

shared <- r2_corine + r2_spectral - r2_full

# Unexplained variation.

unexplained <- 1 - r2_full

varpart_temporal <- tibble::tibble(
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
  ),
  percent = 100 * fraction
)

print(varpart_temporal)


# =============================================================================
# 14. SAVE MODELS AND RESULTS
# =============================================================================

model_dir <- file.path(
  dir_output,
  "models"
)

varpart_dir <- file.path(
  dir_output,
  "variance_partitioning"
)

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  varpart_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  list(
    full = model_full,
    corine = model_corine,
    spectral = model_spectral
  ),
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

readr::write_csv(
  model_summary,
  file.path(
    dir_tables,
    "model_summaries",
    "temporal_lm_model_summary_P1_P2.csv"
  )
)

readr::write_csv(
  varpart_temporal,
  file.path(
    dir_tables,
    "variance_partitioning",
    "temporal_variance_partitioning_P1_P2.csv"
  )
)


# =============================================================================
# 15. FINAL QUALITY CONTROL
# =============================================================================

# Variance fractions must sum to 1.

if (abs(sum(varpart_temporal$fraction) - 1) > 1e-8) {
  stop("Variance partitioning fractions do not sum to 1.")
}

# Summary statistics.

temporal_summary <- temporal_model_df %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_jaccard = mean(temporal_jaccard_birds),
    median_jaccard = median(temporal_jaccard_birds),
    mean_corine_bc = mean(temporal_bc_corine),
    median_corine_bc = median(temporal_bc_corine),
    mean_spectral_dissim = mean(temporal_spectral_dissim),
    median_spectral_dissim = median(temporal_spectral_dissim)
  )

print(temporal_summary)

message("--------------------------------------------------")
message("TEMPORAL ANALYSIS COMPLETED")
message("--------------------------------------------------")

message(
  "Number of grid cells: ",
  nrow(temporal_model_df)
)

message(
  "Full model adjusted R-squared: ",
  round(r2_full, 4)
)

message("Temporal analysis results saved successfully.")