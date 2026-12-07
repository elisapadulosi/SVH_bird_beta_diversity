
# =============================================================================
# 07D_make_gdm_sem_figures_zenodo.R
#
# CZECH BREEDING BIRD BETA DIVERSITY
# ADDITIONAL PUBLICATION FIGURES: FINAL GDM AND TEMPORAL SEM
#
# Figure 4 - Final spatial GDM
#   (a) Deviance explained by seven GDM models
#   (b) Environmental variation retained by eight PCA axes
#   (c) Selected GDM I-spline functions
#
# Figure 5 - Temporal Spatial Error Model
#   (a) Landsat coefficient and 95% confidence interval
#   (b) AIC difference: full SEM minus CORINE-only SEM
#   (c) Moran's I: raw residuals vs SEM innovations
#
# All values are read from the completed Zenodo analyses.
# No statistical models are fitted or modified.
#
# Input:
# - 04E_gdm_final_model.R
# - 06C_temporal_spatial_error_model.R
#
# Output:
# figures_zenodo/publication_07D/
# output_zenodo/publication_07D/
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "patchwork"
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
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running the script."
  )
}

message("Preparing publication GDM and SEM figures...")

figure_dir <- file.path(
  dir_figures,
  "publication_07D"
)

object_dir <- file.path(
  dir_output,
  "publication_07D"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  object_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 1. COLOURS AND THEME
# =============================================================================

colour_corine <- "#3B528B"
colour_spectral <- "#21918C"
colour_distance <- "#FDE725"

colour_shared <- "#8A8A8A"
colour_unexplained <- "#D9D9D9"

model_colours <- c(
  "Geographic distance" = colour_distance,
  "CORINE" = colour_corine,
  "Landsat" = colour_spectral,
  "Other combinations" = colour_shared,
  "Full model" = "#333333"
)

predictor_colours <- c(
  "CORINE" = colour_corine,
  "Landsat" = colour_spectral,
  "Geographic distance" = "#B58D00"
)

theme_publication <- function(base_size = 12) {
  
  ggplot2::theme_classic(
    base_size = base_size
  ) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(
        colour = "black"
      ),
      
      axis.text = ggplot2::element_text(
        colour = "black"
      ),
      
      axis.line = ggplot2::element_line(
        linewidth = 0.35,
        colour = "grey35"
      ),
      
      axis.ticks = ggplot2::element_line(
        linewidth = 0.35,
        colour = "grey35"
      ),
      
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      
      plot.title = ggplot2::element_blank(),
      
      plot.subtitle = ggplot2::element_blank(),
      
      plot.margin = ggplot2::margin(
        10, 12, 10, 10
      )
    )
}


# =============================================================================
# 2. HELPERS
# =============================================================================

read_required_csv <- function(
    folder,
    filename
) {
  
  path <- file.path(
    folder,
    filename
  )
  
  if (!file.exists(path)) {
    stop(
      "Required result not found:\n",
      path,
      "\nRun the corresponding analysis script first."
    )
  }
  
  message("Reading: ", path)
  
  readr::read_csv(
    path,
    show_col_types = FALSE
  )
}


require_columns <- function(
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
      " missing columns: ",
      paste(missing, collapse = ", ")
    )
  }
}


save_publication_figure <- function(
    plot_object,
    filename,
    width,
    height
) {
  
  png_path <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )
  
  pdf_path <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )
  
  ggplot2::ggsave(
    filename = png_path,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    filename = pdf_path,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  
  message("Saved: ", filename)
}


# =============================================================================
# 3. LOAD FINAL GDM RESULTS
# =============================================================================

gdm_table_dir <- file.path(
  dir_tables,
  "gdm_final"
)

gdm_summary <- read_required_csv(
  gdm_table_dir,
  "final_gdm_model_summary_P2.csv"
)

pca_summary <- read_required_csv(
  gdm_table_dir,
  "final_pca_retained_summary_P2.csv"
)

ispline_data <- read_required_csv(
  gdm_table_dir,
  "final_gdm_isplines_P2.csv"
)

require_columns(
  gdm_summary,
  c(
    "model",
    "deviance_explained_percent"
  ),
  "GDM summary"
)

require_columns(
  pca_summary,
  c(
    "dataset",
    "retained_axes",
    "cumulative_percent"
  ),
  "PCA summary"
)

require_columns(
  ispline_data,
  c(
    "predictor",
    "predictor_value",
    "spline_value"
  ),
  "GDM I-splines"
)

if (
  nrow(gdm_summary) != 7L ||
  !("full" %in% gdm_summary$model)
) {
  stop("Unexpected final GDM model summary.")
}

if (
  nrow(pca_summary) != 2L ||
  !setequal(
    pca_summary$dataset,
    c("CORINE", "Landsat")
  ) ||
  any(pca_summary$retained_axes != 8L)
) {
  stop("Unexpected retained PCA specification.")
}

if (
  any(!is.finite(
    gdm_summary$deviance_explained_percent
  )) ||
  any(!is.finite(
    pca_summary$cumulative_percent
  ))
) {
  stop("Invalid GDM or PCA summary values.")
}


# =============================================================================
# 4. FIGURE 4A - GDM DEVIANCE EXPLAINED
# =============================================================================

model_labels <- c(
  distance = "Geographic distance",
  corine = "CORINE",
  spectral = "Landsat",
  distance_corine = "Distance + CORINE",
  distance_spectral = "Distance + Landsat",
  corine_spectral = "CORINE + Landsat",
  full = "Full model"
)

model_order <- c(
  "Full model",
  "CORINE + Landsat",
  "Distance + Landsat",
  "Distance + CORINE",
  "Landsat",
  "CORINE",
  "Geographic distance"
)

gdm_plot_data <- gdm_summary %>%
  dplyr::mutate(
    model_label = unname(
      model_labels[model]
    ),
    
    colour_group = dplyr::case_when(
      model == "distance" ~
        "Geographic distance",
      
      model == "corine" ~
        "CORINE",
      
      model == "spectral" ~
        "Landsat",
      
      model == "full" ~
        "Full model",
      
      TRUE ~
        "Other combinations"
    ),
    
    model_label = factor(
      model_label,
      levels = rev(model_order)
    ),
    
    value_label = sprintf(
      "%.1f%%",
      deviance_explained_percent
    )
  )

if (anyNA(gdm_plot_data$model_label)) {
  stop("Unrecognised GDM model name.")
}

p_gdm_deviance <- ggplot2::ggplot(
  gdm_plot_data,
  
  ggplot2::aes(
    x = deviance_explained_percent,
    y = model_label,
    fill = colour_group
  )
) +
  
  ggplot2::geom_col(
    width = 0.65
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label = value_label
    ),
    hjust = -0.15,
    size = 3.4
  ) +
  
  ggplot2::scale_fill_manual(
    values = model_colours
  ) +
  
  ggplot2::scale_x_continuous(
    limits = c(0, 36),
    breaks = seq(0, 35, 5),
    expand = c(0, 0)
  ) +
  
  ggplot2::labs(
    x = "Deviance explained (%)",
    y = NULL
  ) +
  
  theme_publication(11) +
  
  ggplot2::theme(
    legend.position = "none"
  )


# =============================================================================
# 5. FIGURE 4B - PCA VARIANCE RETAINED
# =============================================================================

pca_plot_data <- pca_summary %>%
  dplyr::mutate(
    dataset = factor(
      dataset,
      levels = c(
        "CORINE",
        "Landsat"
      )
    ),
    
    value_label = sprintf(
      "%.1f%%",
      cumulative_percent
    )
  )

p_gdm_pca <- ggplot2::ggplot(
  pca_plot_data,
  
  ggplot2::aes(
    x = dataset,
    y = cumulative_percent,
    fill = dataset
  )
) +
  
  ggplot2::geom_col(
    width = 0.55
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label = value_label
    ),
    vjust = -0.6,
    fontface = "bold",
    size = 4
  ) +
  
  ggplot2::scale_fill_manual(
    values = predictor_colours
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(0, 105),
    breaks = seq(0, 100, 25),
    expand = c(0, 0)
  ) +
  
  ggplot2::labs(
    x = NULL,
    y = "PCA variance retained (%)"
  ) +
  
  theme_publication(11) +
  
  ggplot2::theme(
    legend.position = "none"
  )


# =============================================================================
# 6. FIGURE 4C - SELECTED GDM I-SPLINES
# =============================================================================

# Select the main curves identified during the
# interpretation of the final GDM.
#
# Curves represent nonlinear GDM transformations.
# They are NOT partial-effect regression curves
# and their maxima are NOT percentages of deviance.

selected_predictors <- c(
  "Geographic",
  "corine_PC1",
  "spectral_PC1",
  "spectral_PC5",
  "spectral_PC7",
  "spectral_PC8"
)

if (!all(
  selected_predictors %in%
  ispline_data$predictor
)) {
  stop(
    "One or more selected I-spline predictors ",
    "are missing from the saved final GDM results."
  )
}

spline_plot_data <- ispline_data %>%
  dplyr::filter(
    predictor %in%
      selected_predictors
  ) %>%
  dplyr::mutate(
    predictor_group = dplyr::case_when(
      predictor == "Geographic" ~
        "Geographic distance",
      
      grepl("^corine_", predictor) ~
        "CORINE",
      
      TRUE ~
        "Landsat"
    ),
    
    predictor_label = dplyr::recode(
      predictor,
      "Geographic" =
        "Geographic distance",
      
      "corine_PC1" =
        "CORINE PC1",
      
      "spectral_PC1" =
        "Landsat PC1",
      
      "spectral_PC5" =
        "Landsat PC5",
      
      "spectral_PC7" =
        "Landsat PC7",
      
      "spectral_PC8" =
        "Landsat PC8"
    ),
    
    predictor_label = factor(
      predictor_label,
      levels = c(
        "Geographic distance",
        "CORINE PC1",
        "Landsat PC1",
        "Landsat PC5",
        "Landsat PC7",
        "Landsat PC8"
      )
    )
  )

if (
  any(!is.finite(
    spline_plot_data$predictor_value
  )) ||
  any(!is.finite(
    spline_plot_data$spline_value
  ))
) {
  stop("Non-finite GDM I-spline values.")
}

p_gdm_splines <- ggplot2::ggplot(
  spline_plot_data,
  
  ggplot2::aes(
    x = predictor_value,
    y = spline_value,
    colour = predictor_group
  )
) +
  
  ggplot2::geom_line(
    linewidth = 0.9
  ) +
  
  ggplot2::facet_wrap(
    ~ predictor_label,
    scales = "free_x",
    ncol = 3
  ) +
  
  ggplot2::scale_colour_manual(
    values = predictor_colours
  ) +
  
  ggplot2::labs(
    x = "Predictor value",
    y = "Cumulative I-spline contribution"
  ) +
  
  theme_publication(11) +
  
  ggplot2::theme(
    legend.position = "none",
    
    strip.background =
      ggplot2::element_blank(),
    
    strip.text =
      ggplot2::element_text(
        face = "bold",
        size = 10
      ),
    
    panel.spacing =
      grid::unit(0.7, "lines")
  )


# =============================================================================
# 7. ASSEMBLE FIGURE 4 - FINAL GDM
# =============================================================================

# Top row:
# (a) Model comparison
# (b) Retained PCA variance
#
# Bottom:
# (c) Selected I-spline functions

gdm_top <- (
  p_gdm_deviance |
    p_gdm_pca
) +
  patchwork::plot_layout(
    widths = c(1.7, 1)
  )

gdm_bottom <- patchwork::wrap_elements(
  full = p_gdm_splines
)

p_figure_gdm <- (
  gdm_top /
    gdm_bottom
) +
  patchwork::plot_layout(
    heights = c(1, 1.45)
  ) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  ggplot2::theme(
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 15
    )
  )

save_publication_figure(
  p_figure_gdm,
  "Fig4_final_spatial_GDM_zenodo",
  width = 13.5,
  height = 11
)


# =============================================================================
# 8. LOAD FINAL TEMPORAL SEM RESULTS
# =============================================================================

sem_table_dir <- file.path(
  dir_tables,
  "temporal_sem"
)

sem_coefficients <- read_required_csv(
  sem_table_dir,
  "temporal_sem_landsat_coefficient.csv"
)

sem_likelihood <- read_required_csv(
  sem_table_dir,
  "temporal_sem_likelihood_tests.csv"
)

sem_moran <- read_required_csv(
  sem_table_dir,
  "temporal_sem_moran_diagnostics.csv"
)

require_columns(
  sem_coefficients,
  c(
    "scenario",
    "estimate",
    "ci_lower_95",
    "ci_upper_95",
    "p_wald"
  ),
  "SEM coefficients"
)

require_columns(
  sem_likelihood,
  c(
    "scenario",
    "delta_AIC_full_minus_baseline",
    "p_LR"
  ),
  "SEM likelihood comparison"
)

require_columns(
  sem_moran,
  c(
    "scenario",
    "model",
    "residual_type",
    "neighbour_type",
    "moran_I"
  ),
  "SEM Moran diagnostics"
)

expected_scenarios <- c(
  "all_557",
  "coverage_80"
)

if (
  !setequal(
    sem_coefficients$scenario,
    expected_scenarios
  ) ||
  !setequal(
    sem_likelihood$scenario,
    expected_scenarios
  )
) {
  stop("Unexpected SEM analysis scenarios.")
}

scenario_labels <- c(
  all_557 = "557 cells",
  coverage_80 = "549 cells"
)


# =============================================================================
# 9. FIGURE 5A - LANDSAT COEFFICIENT WITH 95% CI
# =============================================================================

sem_coef_plot_data <- sem_coefficients %>%
  dplyr::mutate(
    scenario_label = factor(
      unname(
        scenario_labels[scenario]
      ),
      levels = c(
        "549 cells",
        "557 cells"
      )
    )
  )

p_sem_coefficient <- ggplot2::ggplot(
  sem_coef_plot_data,
  
  ggplot2::aes(
    x = estimate,
    y = scenario_label
  )
) +
  
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55"
  ) +
  
  ggplot2::geom_errorbarh(
    ggplot2::aes(
      xmin = ci_lower_95,
      xmax = ci_upper_95
    ),
    height = 0.15,
    linewidth = 0.75,
    colour = colour_spectral
  ) +
  
  ggplot2::geom_point(
    size = 3,
    colour = colour_spectral
  ) +
  
  ggplot2::labs(
    x = "Landsat change coefficient (95% CI)",
    y = NULL
  ) +
  
  theme_publication(11)


# =============================================================================
# 10. FIGURE 5B - SEM AIC COMPARISON
# =============================================================================

# Delta AIC is:
#
# AIC(full SEM) - AIC(CORINE-only SEM)
#
# Negative values favour the full model.
#
# This is a relative model-selection measure,
# not a percentage of variance explained.

sem_aic_plot_data <- sem_likelihood %>%
  dplyr::mutate(
    scenario_label = factor(
      unname(
        scenario_labels[scenario]
      ),
      levels = c(
        "549 cells",
        "557 cells"
      )
    )
  )

p_sem_aic <- ggplot2::ggplot(
  sem_aic_plot_data,
  
  ggplot2::aes(
    x = delta_AIC_full_minus_baseline,
    y = scenario_label
  )
) +
  
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = delta_AIC_full_minus_baseline,
      yend = scenario_label
    ),
    linewidth = 1.7,
    colour = colour_spectral
  ) +
  
  ggplot2::geom_point(
    size = 3,
    colour = colour_spectral
  ) +
  
  ggplot2::scale_x_continuous(
    limits = c(-3.2, 0.5)
  ) +
  
  ggplot2::labs(
    x = "Delta AIC (full - CORINE-only)",
    y = NULL
  ) +
  
  theme_publication(11)


# =============================================================================
# 11. FIGURE 5C - SEM SPATIAL DIAGNOSTICS
# =============================================================================

# Compare raw regression residuals and innovations.
#
# Moran's I of the innovations should be near zero
# when the fitted SEM captures the spatial dependence
# at the examined neighbourhood scales.
#
# These are descriptive diagnostics; no new tests
# are performed in this script.

sem_moran_plot_data <- sem_moran %>%
  dplyr::filter(
    model == "full",
    residual_type %in%
      c("raw", "innovations")
  ) %>%
  dplyr::mutate(
    scenario_label = unname(
      scenario_labels[scenario]
    ),
    
    residual_label = dplyr::recode(
      residual_type,
      raw = "Raw residuals",
      innovations = "SEM innovations"
    ),
    
    residual_label = factor(
      residual_label,
      levels = c(
        "Raw residuals",
        "SEM innovations"
      )
    ),
    
    neighbour_label = dplyr::recode(
      neighbour_type,
      queen = "Queen",
      knn8 = "8 nearest neighbours"
    )
  )

if (nrow(sem_moran_plot_data) != 8L) {
  stop(
    "Expected eight SEM Moran diagnostic results ",
    "(2 scenarios x 2 residual types x 2 graphs)."
  )
}

p_sem_moran <- ggplot2::ggplot(
  sem_moran_plot_data,
  
  ggplot2::aes(
    x = residual_label,
    y = moran_I,
    colour = neighbour_label,
    group = neighbour_label
  )
) +
  
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey55"
  ) +
  
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.4
    ),
    size = 2.8
  ) +
  
  ggplot2::facet_wrap(
    ~ scenario_label,
    nrow = 1
  ) +
  
  ggplot2::scale_colour_manual(
    values = c(
      "Queen" = colour_corine,
      "8 nearest neighbours" = colour_spectral
    )
  ) +
  
  ggplot2::labs(
    x = NULL,
    y = "Moran's I",
    colour = "Neighbourhood"
  ) +
  
  theme_publication(11) +
  
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 0,
      hjust = 0.5
    ),
    
    strip.background =
      ggplot2::element_blank(),
    
    strip.text =
      ggplot2::element_text(
        face = "bold"
      ),
    
    legend.position = "bottom"
  )


# =============================================================================
# 12. ASSEMBLE FIGURE 5 - TEMPORAL SEM
# =============================================================================

sem_top <- (
  p_sem_coefficient |
    p_sem_aic
) +
  patchwork::plot_layout(
    widths = c(1.2, 1)
  )

sem_bottom <- patchwork::wrap_elements(
  full = p_sem_moran
)

p_figure_sem <- (
  sem_top /
    sem_bottom
) +
  patchwork::plot_layout(
    heights = c(1, 1.3)
  ) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  ggplot2::theme(
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 15
    )
  )

save_publication_figure(
  p_figure_sem,
  "Fig5_temporal_SEM_zenodo",
  width = 12,
  height = 8.5
)


# =============================================================================
# 13. SAVE PLOT OBJECTS
# =============================================================================

figure_objects <- list(
  gdm_deviance = p_gdm_deviance,
  gdm_pca = p_gdm_pca,
  gdm_splines = p_gdm_splines,
  
  sem_coefficient = p_sem_coefficient,
  sem_aic = p_sem_aic,
  sem_moran = p_sem_moran,
  
  gdm_multipanel = p_figure_gdm,
  sem_multipanel = p_figure_sem
)

saveRDS(
  figure_objects,
  file.path(
    object_dir,
    "gdm_sem_figure_objects_zenodo.rds"
  )
)

settings <- list(
  atlas = "Zenodo 22958308",
  
  gdm_period = "P2_2014_2017",
  
  gdm_configuration =
    "8 CORINE PCs + 8 Landsat PCs + geographic distance",
  
  gdm_model_source =
    "04E_gdm_final_model.R",
  
  temporal_sem_source =
    "06C_temporal_spatial_error_model.R",
  
  sem_scenarios = c(
    all_557 = 557L,
    coverage_80 = 549L
  ),
  
  figures = c(
    "Fig4_final_spatial_GDM_zenodo",
    "Fig5_temporal_SEM_zenodo"
  ),
  
  notes = c(
    "GDM curves are I-spline transformations, not LM effects.",
    "GDM deviance is not equivalent to linear-model R-squared.",
    "SEM coefficient intervals are asymptotic Wald intervals.",
    "SEM Moran statistics are descriptive residual diagnostics.",
    "No statistical model is refitted in this script."
  )
)

saveRDS(
  settings,
  file.path(
    object_dir,
    "gdm_sem_figure_settings_zenodo.rds"
  )
)


# =============================================================================
# 14. FINAL REPORT
# =============================================================================

message("==================================================")
message("ZENODO GDM AND SEM FIGURES COMPLETED")
message("==================================================")

message("GDM figure: Fig4_final_spatial_GDM_zenodo")
message("SEM figure: Fig5_temporal_SEM_zenodo")

message("Output folder: ", figure_dir)

message("PNG: 300 dpi")
message("PDF: vector graphics")

message("Previous figures and models remain unchanged.")
