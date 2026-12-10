
# =============================================================================
# 07A_make_analysis_figures_zenodo.R
#
# CZECH BREEDING BIRD BETA DIVERSITY
# FINAL ANALYSIS FIGURES - ZENODO UPDATE
#
# Based on the original:
# 06_make_analysis_figures.R
#
# Analyses:
# 1. Neighbour-cell spatial analysis (P2)
# 2. All-pairs spatial analysis (P2)
# 3. Temporal turnover analysis (P1 versus P2)
#
# Spatial pairwise variance partitioning:
# FINAL 8-PC CORINE + 8-PC Landsat GDM
#
# Temporal variance partitioning:
# Adjusted R-squared from the original temporal LM analysis.
# SEM inference is reported separately, not conflated with LM R2.
#
# Figure outputs:
# - Individual PNG, 300 dpi
# - Individual vector PDF
# - Composite multipanel figures
#
# Existing original figures and Zenodo analytical outputs
# are not overwritten.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "tibble",
  "readr",
  "patchwork",
  "mgcv"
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
    "Missing R packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them with install.packages(c(",
    paste(
      sprintf('"%s"', missing_packages),
      collapse = ", "
    ),
    "))"
  )
}

message("Preparing publication figures from Zenodo analyses...")

set.seed(123)

MAX_PAIRWISE_PLOT_POINTS <- 25000L

figure_root <- file.path(
  dir_figures,
  "publication_07A"
)

dir_neighbour <- file.path(
  figure_root,
  "spatial_neighbour"
)

dir_pairwise <- file.path(
  figure_root,
  "spatial_pairwise"
)

dir_temporal <- file.path(
  figure_root,
  "temporal_turnover"
)

dir_composite <- file.path(
  figure_root,
  "multipanel"
)

objects_dir <- file.path(
  dir_output,
  "publication_07A"
)

for (directory in c(
  dir_neighbour,
  dir_pairwise,
  dir_temporal,
  dir_composite,
  objects_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. COLOURS AND THEME
# =============================================================================

# Colours retained from the original figure script.

colour_corine <- "#3B528B"
colour_spectral <- "#21918C"
colour_distance <- "#FDE725"

colour_shared <- "#8A8A8A"
colour_unexplained <- "#D9D9D9"

predictor_colours <- c(
  "Unique geographic distance" = colour_distance,
  "Unique CORINE" = colour_corine,
  "Unique multispectral" = colour_spectral,
  "Shared CORINE + multispectral" = "#756BB1",
  "Shared CORINE + geographic distance" = "#9E9AC8",
  "Shared multispectral + geographic distance" = "#74C476",
  "Shared by all three" = "#636363",
  "Shared" = colour_shared,
  "Unexplained" = colour_unexplained
)

theme_analysis <- function(base_size = 12) {
  
  ggplot2::theme_classic(
    base_size = base_size
  ) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(
        size = base_size,
        colour = "black"
      ),
      
      axis.text = ggplot2::element_text(
        size = base_size - 1,
        colour = "black"
      ),
      
      axis.line = ggplot2::element_line(
        colour = "grey30",
        linewidth = 0.35
      ),
      
      axis.ticks = ggplot2::element_line(
        colour = "grey30",
        linewidth = 0.35
      ),
      
      plot.title = ggplot2::element_blank(),
      
      plot.subtitle = ggplot2::element_blank(),
      
      legend.position = "none",
      
      plot.margin = ggplot2::margin(
        8, 12, 8, 8
      )
    )
}


# =============================================================================
# 2. HELPER: READ EXISTING FILES SAFELY
# =============================================================================

# Different analysis versions may have saved an object
# under slightly different filenames.
#
# We look only in explicit Zenodo output locations.
# If none exists, the script stops with useful details.

read_first_existing_rds <- function(
    paths,
    label
) {
  
  existing <- paths[file.exists(paths)]
  
  if (length(existing) == 0L) {
    
    stop(
      "Cannot find ",
      label,
      ". Checked:\n",
      paste(paths, collapse = "\n")
    )
  }
  
  message(
    "Loading ",
    label,
    ": ",
    existing[1]
  )
  
  readRDS(existing[1])
}

check_columns <- function(
    data,
    columns,
    label
) {
  
  missing <- setdiff(
    columns,
    names(data)
  )
  
  if (length(missing) > 0L) {
    stop(
      label,
      " is missing columns: ",
      paste(missing, collapse = ", ")
    )
  }
  
  if (
    any(!is.finite(as.matrix(
      data[, columns, drop = FALSE]
    )))
  ) {
    stop(
      label,
      " contains non-finite numeric values."
    )
  }
}


# =============================================================================
# 3. LOAD MODEL-READY DATA
# =============================================================================

neighbour_df <- read_first_existing_rds(
  c(
    file.path(
      dir_model_data,
      "neighbour_model_df_P2.rds"
    ),
    
    file.path(
      dir_model_data,
      "neighbour_df_P2.rds"
    )
  ),
  "neighbour-cell dataset"
)

pairwise_df <- read_first_existing_rds(
  c(
    file.path(
      dir_model_data,
      "pairwise_df_P2.rds"
    ),
    
    file.path(
      dir_model_data,
      "pairwise_model_data_P2.rds"
    )
  ),
  "pairwise spatial dataset"
)

temporal_df <- read_first_existing_rds(
  c(
    file.path(
      dir_model_data,
      "temporal_model_df_P1_P2.rds"
    )
  ),
  "temporal turnover dataset"
)


# =============================================================================
# 4. VALIDATE MODEL-READY DATA
# =============================================================================

check_columns(
  neighbour_df,
  
  c(
    "mean_jaccard_birds",
    "mean_bc_corine",
    "mean_spectral_dissim"
  ),
  
  "Neighbour-cell dataset"
)

check_columns(
  pairwise_df,
  
  c(
    "jaccard_birds",
    "corine_bc",
    "spectral_dissim",
    "geo_distance_km"
  ),
  
  "Pairwise dataset"
)

check_columns(
  temporal_df,
  
  c(
    "temporal_jaccard_birds",
    "temporal_bc_corine",
    "temporal_spectral_dissim"
  ),
  
  "Temporal dataset"
)

if (nrow(neighbour_df) != 557L) {
  stop(
    "Expected 557 neighbour focal cells; found ",
    nrow(neighbour_df)
  )
}

if (nrow(pairwise_df) != choose(557, 2)) {
  stop(
    "Expected 154846 pairwise comparisons; found ",
    nrow(pairwise_df)
  )
}

if (nrow(temporal_df) != 557L) {
  stop(
    "Expected 557 temporal cells; found ",
    nrow(temporal_df)
  )
}

message(
  "Validated: ",
  nrow(neighbour_df),
  " neighbour cells, ",
  nrow(pairwise_df),
  " pairwise comparisons, ",
  nrow(temporal_df),
  " temporal cells."
)


# =============================================================================
# 5. LOAD VARIANCE PARTITIONING
# =============================================================================

# Neighbour: adjusted R2 from spatial LM.

neighbour_varpart <- read_first_existing_rds(
  c(
    file.path(
      dir_output,
      "variance_partitioning",
      "neighbour_variance_partitioning_P2.rds"
    ),
    
    file.path(
      dir_output,
      "variance_partitioning",
      "neighbour_varpart_P2.rds"
    )
  ),
  "neighbour LM variance partitioning"
)

# Pairwise: selected FINAL GDM, not the older 3-axis GDM.

# Calculate a detailed three-way GDM deviance partition from the
# seven EXISTING final models. The models are NOT refitted here.
# Retain the original five-component table produced by 04E.
final_gdm_summary_path <- file.path(
  dir_tables,
  "gdm_final",
  "final_gdm_model_summary_P2.csv"
)

if (!file.exists(final_gdm_summary_path)) {
  stop(
    "Missing FINAL 8-PC GDM model summary:\n",
    final_gdm_summary_path,
    "\nRun 04E_gdm_final_model.R first."
  )
}

gdm_summary <- readr::read_csv(
  final_gdm_summary_path,
  show_col_types = FALSE
)

required_gdm_models <- c(
  "distance", "corine", "spectral",
  "distance_corine", "distance_spectral",
  "corine_spectral", "full"
)

if (
  !all(c("model", "deviance_explained_fraction") %in% names(gdm_summary)) ||
  !setequal(gdm_summary$model, required_gdm_models) ||
  anyDuplicated(gdm_summary$model) > 0L
) {
  stop("Invalid final GDM model summary: expected the seven model combinations.")
}

d <- stats::setNames(
  as.numeric(gdm_summary$deviance_explained_fraction),
  gdm_summary$model
)

if (any(!is.finite(d)) || any(d < 0 | d > 1)) {
  stop("Invalid GDM deviance-explained fractions.")
}

# Three unique fractions.
u_corine   <- d["full"] - d["distance_spectral"]
u_spectral <- d["full"] - d["distance_corine"]
u_distance <- d["full"] - d["corine_spectral"]

# Commonality shared across all three sets of predictors.
shared_three <- (
  d["corine"] + d["spectral"] + d["distance"] -
    d["corine_spectral"] - d["distance_corine"] -
    d["distance_spectral"] + d["full"]
)

# Pairwise-only shared fractions (exclude the triple overlap).
shared_corine_spectral <- (
  d["corine"] + d["spectral"] -
    d["corine_spectral"] - shared_three
)
shared_corine_distance <- (
  d["corine"] + d["distance"] -
    d["distance_corine"] - shared_three
)
shared_spectral_distance <- (
  d["spectral"] + d["distance"] -
    d["distance_spectral"] - shared_three
)

pairwise_varpart <- tibble::tibble(
  component = c(
    "Unique geographic distance",
    "Unique CORINE",
    "Unique multispectral",
    "Shared CORINE + multispectral",
    "Shared CORINE + geographic distance",
    "Shared multispectral + geographic distance",
    "Shared by all three",
    "Unexplained"
  ),
  fraction = unname(c(
    u_distance, u_corine, u_spectral,
    shared_corine_spectral,
    shared_corine_distance,
    shared_spectral_distance,
    shared_three,
    1 - d["full"]
  ))
)

# Verify that the seven explained fractions recover the full GDM.
if (
  abs(sum(pairwise_varpart$fraction) - 1) > 1e-8 ||
  abs(sum(head(pairwise_varpart$fraction, -1)) - d["full"]) > 1e-8
) {
  stop("Detailed GDM partition does not reproduce the full model deviance.")
}

# A new result file; do not overwrite the original aggregate partition.
readr::write_csv(
  dplyr::mutate(pairwise_varpart, percent = 100 * fraction),
  file.path(dir_tables, "gdm_final", "final_gdm_varpart_detailed_P2.csv")
)

# Temporal: adjusted R2 from linear models.
#
# We do not present SEM results as an R2 partition.

temporal_varpart <- read_first_existing_rds(
  c(
    file.path(
      dir_output,
      "variance_partitioning",
      "temporal_variance_partitioning_P1_P2.rds"
    )
  ),
  "temporal LM variance partitioning"
)


# =============================================================================
# 6. STANDARDISE AND VALIDATE PARTITION TABLES
# =============================================================================

prepare_varpart <- function(
    data,
    label,
    expected_components
) {
  
  if (!is.data.frame(data)) {
    stop(
      label,
      " variance partitioning is not a data frame."
    )
  }
  
  if (!all(
    c("component", "fraction") %in% names(data)
  )) {
    stop(
      label,
      " needs component and fraction columns."
    )
  }
  
  data <- data %>%
    dplyr::mutate(
      component = as.character(component),
      fraction = as.numeric(fraction),
      percent = 100 * fraction
    )
  
  if (
    anyNA(data$component) ||
    any(!is.finite(data$fraction)) ||
    anyDuplicated(data$component) > 0L
  ) {
    stop(
      "Invalid variance partitioning in ",
      label
    )
  }
  
  if (!setequal(
    data$component,
    expected_components
  )) {
    stop(
      "Unexpected partition components in ",
      label,
      ". Found: ",
      paste(
        data$component,
        collapse = ", "
      )
    )
  }
  
  if (
    abs(sum(data$fraction) - 1) > 1e-6
  ) {
    stop(
      label,
      " partition fractions do not sum to one."
    )
  }
  
  data
}

neighbour_varpart <- prepare_varpart(
  neighbour_varpart,
  "Neighbour LM",
  
  c(
    "Unique CORINE",
    "Unique multispectral",
    "Shared",
    "Unexplained"
  )
)

pairwise_varpart <- prepare_varpart(
  pairwise_varpart,
  "Final GDM",
  
  c(
    "Unique geographic distance",
    "Unique CORINE",
    "Unique multispectral",
    "Shared CORINE + multispectral",
    "Shared CORINE + geographic distance",
    "Shared multispectral + geographic distance",
    "Shared by all three",
    "Unexplained"
  )
)

temporal_varpart <- prepare_varpart(
  temporal_varpart,
  "Temporal LM",
  
  c(
    "Unique CORINE",
    "Unique multispectral",
    "Shared",
    "Unexplained"
  )
)


# =============================================================================
# 7. HELPER: SAVE PNG AND PDF
# =============================================================================

save_analysis_plot <- function(
    plot,
    folder,
    filename,
    width = 6.4,
    height = 5
) {
  
  ggplot2::ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".png")
    ),
    
    plot = plot,
    
    width = width,
    height = height,
    
    units = "in",
    dpi = 300,
    bg = "white"
  )
  
  ggplot2::ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".pdf")
    ),
    
    plot = plot,
    
    width = width,
    height = height,
    
    units = "in",
    bg = "white"
  )
}


# =============================================================================
# 8. HELPER: SCATTERPLOTS
# =============================================================================

make_scatter <- function(
    data,
    x_var,
    y_var,
    x_label,
    y_label,
    line_colour,
    method = "lm",
    point_size = 1.3,
    point_alpha = 0.28
) {
  
  if (!method %in% c("lm", "gam")) {
    stop("Unknown scatter smoother.")
  }
  
  p <- ggplot2::ggplot(
    data,
    
    ggplot2::aes(
      x = .data[[x_var]],
      y = .data[[y_var]]
    )
  ) +
    
    ggplot2::geom_point(
      size = point_size,
      alpha = point_alpha,
      colour = "grey25"
    )
  
  if (method == "gam") {
    
    # Descriptive marginal smoother only.
    # This is NOT a fitted GDM response curve.
    
    p <- p +
      ggplot2::geom_smooth(
        method = "gam",
        formula = y ~ s(x, bs = "cs", k = 8),
        colour = line_colour,
        fill = line_colour,
        alpha = 0.13,
        linewidth = 0.9,
        se = TRUE
      )
    
  } else {
    
    p <- p +
      ggplot2::geom_smooth(
        method = "lm",
        formula = y ~ x,
        colour = line_colour,
        fill = line_colour,
        alpha = 0.13,
        linewidth = 0.9,
        se = TRUE
      )
    
  }
  
  p +
    ggplot2::labs(
      x = x_label,
      y = y_label
    ) +
    theme_analysis()
}


# =============================================================================
# 9. HELPER: VARIANCE PARTITIONING
# =============================================================================

# Following the original design:
# Explained and unexplained fractions are separated,
# so small explained components remain readable.
#
# Negative adjusted-R2 fractions are retained.
# They are displayed as bars extending left of zero.

make_varpart_plot <- function(
    varpart_df,
    x_label = "Explained variation (%)"
) {
  
  component_levels <- c(
    "Unique geographic distance",
    "Unique CORINE",
    "Unique multispectral",
    "Shared CORINE + multispectral",
    "Shared CORINE + geographic distance",
    "Shared multispectral + geographic distance",
    "Shared by all three",
    "Shared",
    "Unexplained"
  )
  
  data <- varpart_df %>%
    dplyr::mutate(
      component = factor(
        component,
        levels = rev(component_levels)
      ),
      label = sprintf("%.2f%%", percent)
    )
  
  explained <- data %>%
    dplyr::filter(
      as.character(component) != "Unexplained"
    )
  
  unexplained <- data %>%
    dplyr::filter(
      as.character(component) == "Unexplained"
    )
  
  make_panel <- function(
    panel_data,
    panel_title,
    axis_label
  ) {
    
    values <- panel_data$percent
    
    max_positive <- max(
      c(0, values),
      na.rm = TRUE
    )
    
    min_negative <- min(
      c(0, values),
      na.rm = TRUE
    )
    
    span <- max(
      max_positive - min_negative,
      1
    )
    
    ggplot2::ggplot(
      panel_data,
      ggplot2::aes(
        x = percent,
        y = component,
        fill = component
      )
    ) +
      ggplot2::geom_vline(
        xintercept = 0,
        linewidth = 0.35,
        colour = "grey55"
      ) +
      ggplot2::geom_col(
        width = 0.58
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = label),
        hjust = dplyr::if_else(
          panel_data$percent >= 0,
          -0.15,
          1.15
        ),
        fontface = "bold",
        size = 3.8
      ) +
      ggplot2::scale_fill_manual(
        values = predictor_colours,
        drop = FALSE
      ) +
      ggplot2::scale_x_continuous(
        limits = c(
          min_negative - 0.15 * span,
          max_positive + 0.25 * span
        )
      ) +
      ggplot2::labs(
        title = panel_title,
        x = axis_label,
        y = NULL
      ) +
      theme_analysis(base_size = 12) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold",
          size = 12,
          hjust = 0
        ),
        plot.margin = ggplot2::margin(
          8, 15, 8, 8
        )
      )
  }
  
  p_explained <- make_panel(
    explained,
    "Explained components",
    NULL
  )
  
  p_unexplained <- make_panel(
    unexplained,
    "Unexplained variation",
    x_label
  )
  
  p_explained /
    p_unexplained +
    patchwork::plot_layout(
      heights = c(
        max(2, nrow(explained)),
        1.5
      )
    )
}


# =============================================================================
# 10. NEIGHBOUR-CELL SCATTERPLOTS
# =============================================================================

message("Creating neighbour-cell figures...")

p_neighbour_corine <- make_scatter(
  data = neighbour_df,
  
  x_var = "mean_bc_corine",
  y_var = "mean_jaccard_birds",
  
  x_label = "Mean CORINE Bray-Curtis dissimilarity",
  y_label = "Mean bird Jaccard dissimilarity",
  
  line_colour = colour_corine,
  
  method = "lm"
)

p_neighbour_spectral <- make_scatter(
  data = neighbour_df,
  
  x_var = "mean_spectral_dissim",
  y_var = "mean_jaccard_birds",
  
  x_label = "Mean Landsat Bray-Curtis dissimilarity",
  y_label = "Mean bird Jaccard dissimilarity",
  
  line_colour = colour_spectral,
  
  method = "lm"
)

p_neighbour_varpart <- make_varpart_plot(
  neighbour_varpart,
  x_label = "Adjusted R-squared partition (%)"
)


# =============================================================================
# 11. SAVE NEIGHBOUR-CELL FIGURES
# =============================================================================

save_analysis_plot(
  p_neighbour_corine,
  dir_neighbour,
  "scatter_neighbour_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_neighbour_spectral,
  dir_neighbour,
  "scatter_neighbour_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_neighbour_varpart,
  dir_neighbour,
  "variance_partitioning_neighbour_LM",
  width = 7.2,
  height = 5.6
)


# =============================================================================
# 12. PAIRWISE SCATTERPLOTS
# =============================================================================

message("Creating pairwise figures...")

# Use a reproducible subset for visualisation ONLY.
# The complete 154846 pairs remain in the model data.
#
# Neither the GDM nor the variance partitioning
# is recalculated from this sample.

plot_indices <- sample(
  seq_len(nrow(pairwise_df)),
  size = min(
    MAX_PAIRWISE_PLOT_POINTS,
    nrow(pairwise_df)
  )
)

pairwise_plot_df <- pairwise_df[
  plot_indices,
  ,
  drop = FALSE
]

message(
  "Pairwise plot sample: ",
  nrow(pairwise_plot_df),
  " of ",
  nrow(pairwise_df),
  " pairs."
)

p_pairwise_corine <- make_scatter(
  data = pairwise_plot_df,
  
  x_var = "corine_bc",
  y_var = "jaccard_birds",
  
  x_label = "CORINE Bray-Curtis dissimilarity",
  y_label = "Bird Jaccard dissimilarity",
  
  line_colour = colour_corine,
  
  method = "gam",
  point_size = 0.32,
  point_alpha = 0.09
)

p_pairwise_spectral <- make_scatter(
  data = pairwise_plot_df,
  
  x_var = "spectral_dissim",
  y_var = "jaccard_birds",
  
  x_label = "Landsat Bray-Curtis dissimilarity",
  y_label = "Bird Jaccard dissimilarity",
  
  line_colour = colour_spectral,
  
  method = "gam",
  point_size = 0.32,
  point_alpha = 0.09
)

p_pairwise_distance <- make_scatter(
  data = pairwise_plot_df,
  
  x_var = "geo_distance_km",
  y_var = "jaccard_birds",
  
  x_label = "Geographic distance (km)",
  y_label = "Bird Jaccard dissimilarity",
  
  line_colour = colour_distance,
  
  method = "gam",
  point_size = 0.32,
  point_alpha = 0.09
)

p_pairwise_varpart <- make_varpart_plot(
  pairwise_varpart,
  x_label = "GDM deviance partition (%)"
)


# =============================================================================
# 13. SAVE PAIRWISE FIGURES
# =============================================================================

save_analysis_plot(
  p_pairwise_corine,
  dir_pairwise,
  "scatter_pairwise_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_pairwise_spectral,
  dir_pairwise,
  "scatter_pairwise_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_pairwise_distance,
  dir_pairwise,
  "scatter_pairwise_jaccard_vs_geographic_distance"
)

save_analysis_plot(
  p_pairwise_varpart,
  dir_pairwise,
  "variance_partitioning_pairwise_FINAL_8PC_GDM",
  width = 9.4,
  height = 8.2
)


# =============================================================================
# 14. TEMPORAL SCATTERPLOTS
# =============================================================================

message("Creating temporal figures...")

p_temporal_corine <- make_scatter(
  data = temporal_df,
  
  x_var = "temporal_bc_corine",
  y_var = "temporal_jaccard_birds",
  
  x_label = "Temporal CORINE Bray-Curtis dissimilarity",
  y_label = "Temporal bird Jaccard dissimilarity",
  
  line_colour = colour_corine,
  
  method = "lm"
)

p_temporal_spectral <- make_scatter(
  data = temporal_df,
  
  x_var = "temporal_spectral_dissim",
  y_var = "temporal_jaccard_birds",
  
  x_label = "Temporal Landsat Bray-Curtis dissimilarity",
  y_label = "Temporal bird Jaccard dissimilarity",
  
  line_colour = colour_spectral,
  
  method = "lm"
)

p_temporal_varpart <- make_varpart_plot(
  temporal_varpart,
  x_label = "Adjusted R-squared partition (%)"
)


# =============================================================================
# 15. SAVE TEMPORAL FIGURES
# =============================================================================

save_analysis_plot(
  p_temporal_corine,
  dir_temporal,
  "scatter_temporal_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_temporal_spectral,
  dir_temporal,
  "scatter_temporal_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_temporal_varpart,
  dir_temporal,
  "variance_partitioning_temporal_LM",
  width = 7.2,
  height = 5.6
)


# =============================================================================
# 16. COMPOSITE FIGURES
# =============================================================================

message("Creating publication multipanel figures...")

# Add panel letters at the assembly stage.
#
# The individual figures have no panel labels.

p_neighbour_combined <- (
  p_neighbour_corine +
    p_neighbour_spectral +
    patchwork::plot_layout(ncol = 2)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

p_pairwise_combined <- (
  p_pairwise_corine +
    p_pairwise_spectral +
    p_pairwise_distance +
    patchwork::plot_layout(ncol = 3)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

p_temporal_combined <- (
  p_temporal_corine +
    p_temporal_spectral +
    patchwork::plot_layout(ncol = 2)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

save_analysis_plot(
  p_neighbour_combined,
  dir_composite,
  "Fig_neighbour_relationships",
  width = 12,
  height = 5
)

save_analysis_plot(
  p_pairwise_combined,
  dir_composite,
  "Fig_pairwise_relationships",
  width = 16.5,
  height = 5
)

save_analysis_plot(
  p_temporal_combined,
  dir_composite,
  "Fig_temporal_relationships",
  width = 12,
  height = 5
)

# Variance partitions should remain visually distinct
# because neighbour/temporal adjusted R2 and GDM
# deviance are different quantities.
#
# Therefore they are saved as separate plots rather
# than forced onto one shared numerical scale.


# =============================================================================
# 17. SAVE PLOT OBJECTS
# =============================================================================

plot_objects <- list(
  neighbour_scatter_corine = p_neighbour_corine,
  neighbour_scatter_spectral = p_neighbour_spectral,
  neighbour_varpart = p_neighbour_varpart,
  
  pairwise_scatter_corine = p_pairwise_corine,
  pairwise_scatter_spectral = p_pairwise_spectral,
  pairwise_scatter_distance = p_pairwise_distance,
  pairwise_varpart = p_pairwise_varpart,
  
  temporal_scatter_corine = p_temporal_corine,
  temporal_scatter_spectral = p_temporal_spectral,
  temporal_varpart = p_temporal_varpart,
  
  neighbour_combined = p_neighbour_combined,
  pairwise_combined = p_pairwise_combined,
  temporal_combined = p_temporal_combined
)

saveRDS(
  plot_objects,
  file.path(
    objects_dir,
    "analysis_plot_objects_zenodo.rds"
  )
)

saveRDS(
  list(
    sampled_pairwise_rows = plot_indices,
    n_pairwise_total = nrow(pairwise_df),
    n_pairwise_plotted = nrow(pairwise_plot_df),
    random_seed = 123L,
    pairwise_smoother = "Descriptive GAM; not GDM",
    gdm_specification = "8 CORINE PCs + 8 Landsat PCs",
    temporal_partition = "Adjusted R2 from LM",
    sem_inference = "Separate analysis in script 06C"
  ),
  file.path(
    objects_dir,
    "figure_generation_settings.rds"
  )
)


# =============================================================================
# 18. FINAL REPORT
# =============================================================================

message("==================================================")
message("ZENODO ANALYSIS FIGURES COMPLETED")
message("==================================================")

message("Neighbour figures: ", dir_neighbour)
message("Pairwise figures: ", dir_pairwise)
message("Temporal figures: ", dir_temporal)
message("Multipanel figures: ", dir_composite)
message("Plot objects: ", objects_dir)

message("Final GDM partitioning: 8 PCA axes per dataset.")
message("Temporal partitioning: adjusted R2, including negatives.")
message("Original analysis figures remain unchanged.")
