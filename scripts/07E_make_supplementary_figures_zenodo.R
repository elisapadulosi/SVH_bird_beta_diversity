
# =============================================================================
# 07E_make_supplementary_figures_zenodo.R
#
# CZECH BREEDING BIRD BETA DIVERSITY
# SUPPLEMENTARY FIGURES - ZENODO UPDATE
#
# FIGURE S1
# Complete final GDM I-spline functions:
# - Geographic distance
# - CORINE PC1-PC8
# - Landsat PC1-PC8
#
# FIGURE S2
# Temporal Spatial Error Model:
# (a) Landsat coefficient and 95% confidence intervals
# (b) Delta AIC for including Landsat
# (c) Spatial autocorrelation diagnostics (Moran's I)
#
# INPUT:
# - Final GDM I-spline CSV produced by 04E
# - Plot objects produced by 07D
#
# OUTPUT:
# figures_zenodo/publication_07E_supplementary/
# output_zenodo/publication_07E_supplementary/
#
# All original and main-text figures remain unchanged.
# No models are fitted or modified.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "ggplot2",
  "dplyr",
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
    "\nInstall them before running this script."
  )
}

message("Preparing supplementary publication figures...")


# =============================================================================
# 1. OUTPUT DIRECTORIES
# =============================================================================

supp_figure_dir <- file.path(
  dir_figures,
  "publication_07E_supplementary"
)

supp_output_dir <- file.path(
  dir_output,
  "publication_07E_supplementary"
)

dir.create(
  supp_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  supp_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 2. COLOURS
# =============================================================================

# Keep the visual identity of the main figures.

colour_corine <- "#3B528B"

colour_landsat <- "#21918C"

# Darker gold for a readable geographic-distance line.
# The geographic-distance bars in the main figures use
# the brighter yellow #FDE725.

colour_geographic <- "#B58D00"

colour_reference <- "#777777"


# =============================================================================
# 3. CLEAN PUBLICATION THEME
# =============================================================================

theme_supplementary <- function(base_size = 12) {
  
  ggplot2::theme_classic(
    base_size = base_size
  ) +
    
    ggplot2::theme(
      
      plot.title = ggplot2::element_blank(),
      
      plot.subtitle = ggplot2::element_blank(),
      
      plot.caption = ggplot2::element_blank(),
      
      axis.title = ggplot2::element_text(
        size = 12,
        colour = "black"
      ),
      
      axis.text = ggplot2::element_text(
        size = 10,
        colour = "grey25"
      ),
      
      axis.line = ggplot2::element_line(
        linewidth = 0.35,
        colour = "grey40"
      ),
      
      axis.ticks = ggplot2::element_line(
        linewidth = 0.30,
        colour = "grey40"
      ),
      
      strip.background = ggplot2::element_blank(),
      
      strip.text = ggplot2::element_text(
        size = 11,
        face = "bold",
        colour = "black"
      ),
      
      panel.spacing = grid::unit(
        1.1,
        "lines"
      ),
      
      plot.margin = ggplot2::margin(
        12, 12, 12, 12
      ),
      
      legend.title = ggplot2::element_text(
        size = 11,
        face = "bold"
      ),
      
      legend.text = ggplot2::element_text(
        size = 10
      ),
      
      plot.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      )
    )
}


# =============================================================================
# 4. FIGURE EXPORT HELPER
# =============================================================================

save_supplementary <- function(
    plot_object,
    filename,
    width,
    height
) {
  
  png_path <- file.path(
    supp_figure_dir,
    paste0(filename, ".png")
  )
  
  pdf_path <- file.path(
    supp_figure_dir,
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
  
  message(
    "Saved supplementary figure: ",
    filename
  )
}


# =============================================================================
# 5. LOAD FINAL GDM I-SPLINES
# =============================================================================

ispline_path <- file.path(
  dir_tables,
  "gdm_final",
  "final_gdm_isplines_P2.csv"
)

if (!file.exists(ispline_path)) {
  
  stop(
    "Final GDM I-spline CSV not found:\n",
    ispline_path,
    "\nCheck the output of script 04E."
  )
}

ispline_df <- utils::read.csv(
  ispline_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_ispline_columns <- c(
  "predictor",
  "predictor_value",
  "spline_value"
)

missing_ispline_columns <- setdiff(
  required_ispline_columns,
  names(ispline_df)
)

if (length(missing_ispline_columns) > 0L) {
  
  stop(
    "Missing I-spline columns: ",
    paste(
      missing_ispline_columns,
      collapse = ", "
    )
  )
}


# =============================================================================
# 6. VALIDATE THE FINAL 8-PC GDM
# =============================================================================

# Expected final model:
# 1 geographic-distance predictor
# 8 CORINE principal components
# 8 Landsat principal components
#
# Total: 17 predictor functions.

expected_predictors <- c(
  "Geographic",
  paste0(
    "corine_PC",
    1:8
  ),
  paste0(
    "spectral_PC",
    1:8
  )
)

observed_predictors <- unique(
  as.character(
    ispline_df$predictor
  )
)

missing_predictors <- setdiff(
  expected_predictors,
  observed_predictors
)

unexpected_predictors <- setdiff(
  observed_predictors,
  expected_predictors
)

if (
  length(missing_predictors) > 0L ||
  length(unexpected_predictors) > 0L
) {
  
  stop(
    "I-spline predictors do not match ",
    "the final 8-PC GDM.\n",
    "Missing: ",
    paste(
      missing_predictors,
      collapse = ", "
    ),
    "\nUnexpected: ",
    paste(
      unexpected_predictors,
      collapse = ", "
    )
  )
}

if (
  anyNA(ispline_df$predictor_value) ||
  anyNA(ispline_df$spline_value) ||
  any(!is.finite(
    ispline_df$predictor_value
  )) ||
  any(!is.finite(
    ispline_df$spline_value
  ))
) {
  
  stop(
    "The I-spline data contain ",
    "missing or non-finite numeric values."
  )
}

if (
  any(ispline_df$spline_value < -1e-8)
) {
  
  stop(
    "Unexpected negative cumulative ",
    "I-spline contributions."
  )
}

message(
  "Verified: all 17 final GDM predictor functions."
)


# =============================================================================
# 7. PREPARE CLEAN PREDICTOR LABELS
# =============================================================================

# Use reader-friendly labels rather than raw R names:
#
# Geographic distance
# CORINE PC1 ... PC8
# Landsat PC1 ... PC8

predictor_labels <- c(
  Geographic = "Geographic distance",
  
  stats::setNames(
    paste0(
      "CORINE PC",
      1:8
    ),
    paste0(
      "corine_PC",
      1:8
    )
  ),
  
  stats::setNames(
    paste0(
      "Landsat PC",
      1:8
    ),
    paste0(
      "spectral_PC",
      1:8
    )
  )
)

predictor_order <- unname(
  predictor_labels[
    expected_predictors
  ]
)

ispline_plot_df <- ispline_df %>%
  dplyr::mutate(
    
    predictor_label = unname(
      predictor_labels[
        as.character(predictor)
      ]
    ),
    
    predictor_label = factor(
      predictor_label,
      levels = predictor_order
    ),
    
    predictor_group = dplyr::case_when(
      
      predictor == "Geographic" ~
        "Geographic distance",
      
      grepl(
        "^corine_PC",
        predictor
      ) ~
        "CORINE",
      
      grepl(
        "^spectral_PC",
        predictor
      ) ~
        "Landsat",
      
      TRUE ~
        NA_character_
    )
  )

if (
  anyNA(ispline_plot_df$predictor_label) ||
  anyNA(ispline_plot_df$predictor_group)
) {
  
  stop(
    "Could not label all GDM predictors."
  )
}


# =============================================================================
# 8. FIGURE S1: ALL FINAL GDM I-SPLINES
# =============================================================================

message("Creating Supplementary Figure S1...")

# Important scientific design choices:
#
# 1. SAME y-axis scale across all 17 curves.
#    This permits visual comparison of cumulative
#    fitted I-spline heights.
#
# 2. DIFFERENT x-axis scales for each predictor.
#    Geographic distance is in metres;
#    PCA scores are dimensionless.
#
# 3. No internal title or subtitle.
#    These belong in the manuscript caption.
#
# 4. Coloured lines follow the main-text palette.
#
# 5. No shaded confidence intervals:
#    the saved I-spline data describe fitted curves,
#    not uncertainty intervals.

ispline_colours <- c(
  "Geographic distance" = colour_geographic,
  "CORINE" = colour_corine,
  "Landsat" = colour_landsat
)

p_supp_gdm_isplines <- ggplot2::ggplot(
  
  data = ispline_plot_df,
  
  mapping = ggplot2::aes(
    x = predictor_value,
    y = spline_value,
    colour = predictor_group
  )
  
) +
  
  ggplot2::geom_line(
    linewidth = 0.95,
    lineend = "round"
  ) +
  
  ggplot2::facet_wrap(
    ~ predictor_label,
    ncol = 4,
    scales = "free_x",
    drop = FALSE
  ) +
  
  ggplot2::scale_colour_manual(
    values = ispline_colours,
    breaks = c(
      "Geographic distance",
      "CORINE",
      "Landsat"
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      max(
        0.01,
        max(
          ispline_plot_df$spline_value
        ) * 1.06
      )
    ),
    expand = ggplot2::expansion(
      mult = c(0, 0)
    )
  ) +
  
  ggplot2::labs(
    x = "Predictor value",
    y = "Cumulative I-spline contribution",
    colour = "Predictor group"
  ) +
  
  theme_supplementary(
    base_size = 12
  ) +
  
  ggplot2::theme(
    
    legend.position = "top",
    
    legend.justification = "left",
    
    legend.key.width = grid::unit(
      1.2,
      "cm"
    ),
    
    strip.text = ggplot2::element_text(
      size = 10.5,
      face = "bold"
    ),
    
    axis.text.x = ggplot2::element_text(
      size = 9
    ),
    
    axis.text.y = ggplot2::element_text(
      size = 9
    )
  )

save_supplementary(
  plot_object = p_supp_gdm_isplines,
  filename = "Figure_S1_final_GDM_isplines",
  width = 15,
  height = 13
)


# =============================================================================
# 9. LOAD SAVED TEMPORAL SEM FIGURES
# =============================================================================

# Script 07D has already created and checked
# the SEM coefficient, AIC and Moran plots.
#
# Reuse the exact ggplot objects to avoid
# introducing inconsistencies between the
# published main and supplementary results.

sem_objects_path <- file.path(
  dir_output,
  "publication_07D",
  "gdm_sem_figure_objects_zenodo.rds"
)

if (!file.exists(sem_objects_path)) {
  
  stop(
    "SEM plot objects not found:\n",
    sem_objects_path,
    "\nRun script ",
    "07D_make_gdm_sem_figures_zenodo.R first."
  )
}

sem_objects <- readRDS(
  sem_objects_path
)

required_sem_objects <- c(
  "sem_coefficient",
  "sem_aic",
  "sem_moran"
)

missing_sem_objects <- setdiff(
  required_sem_objects,
  names(sem_objects)
)

if (length(missing_sem_objects) > 0L) {
  
  stop(
    "Missing SEM plot objects: ",
    paste(
      missing_sem_objects,
      collapse = ", "
    )
  )
}

for (object_name in required_sem_objects) {
  
  if (
    !inherits(
      sem_objects[[object_name]],
      "ggplot"
    )
  ) {
    
    stop(
      "SEM object is not a ggplot: ",
      object_name
    )
  }
}


# =============================================================================
# 10. PREPARE CLEAN SEM PANELS
# =============================================================================

message("Creating Supplementary Figure S2...")

# Keep the same data and values used in 07D.
#
# Make only visual adjustments:
# - consistent type sizes
# - horizontal labels in Moran panel
# - uniform white background
# - no internal titles

p_supp_sem_coefficient <-
  sem_objects$sem_coefficient +
  
  theme_supplementary(
    base_size = 12
  )


p_supp_sem_aic <-
  sem_objects$sem_aic +
  
  theme_supplementary(
    base_size = 12
  )


p_supp_sem_moran <-
  sem_objects$sem_moran +
  
  theme_supplementary(
    base_size = 12
  ) +
  
  ggplot2::theme(
    
    axis.text.x = ggplot2::element_text(
      angle = 0,
      hjust = 0.5,
      size = 10
    ),
    
    legend.position = "bottom",
    
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 11
    )
  )


# =============================================================================
# 11. ASSEMBLE FIGURE S2
# =============================================================================

# Layout:
#
# (a) Landsat beta and 95% CI
# (b) Delta AIC
#
# (c) Moran's I diagnostics
#
# This reproduces the clear visual structure
# of the previously inspected SEM figure.

sem_top <- (
  
  p_supp_sem_coefficient |
    
    p_supp_sem_aic
  
) +
  
  patchwork::plot_layout(
    widths = c(
      1.2,
      1
    )
  )


sem_bottom <- patchwork::wrap_elements(
  full = p_supp_sem_moran
)


p_supp_sem <- (
  
  sem_top /
    
    sem_bottom
  
) +
  
  patchwork::plot_layout(
    heights = c(
      1,
      1.30
    )
  ) +
  
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  
  ggplot2::theme(
    
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 15,
      colour = "black"
    ),
    
    plot.tag.position = c(
      0.01,
      0.99
    )
  )


save_supplementary(
  plot_object = p_supp_sem,
  filename = "Figure_S2_temporal_SEM_diagnostics",
  width = 12,
  height = 8.5
)


# =============================================================================
# 12. SAVE EDITABLE R PLOT OBJECTS
# =============================================================================

supplementary_objects <- list(
  
  figure_S1 = p_supp_gdm_isplines,
  
  figure_S2 = p_supp_sem,
  
  sem_coefficient =
    p_supp_sem_coefficient,
  
  sem_aic =
    p_supp_sem_aic,
  
  sem_moran =
    p_supp_sem_moran
)

saveRDS(
  supplementary_objects,
  file.path(
    supp_output_dir,
    "supplementary_plot_objects_zenodo.rds"
  )
)


# =============================================================================
# 13. SAVE REPRODUCIBILITY METADATA
# =============================================================================

supplementary_metadata <- list(
  
  study = "Czech breeding bird beta diversity",
  
  atlas = "Zenodo 22958308",
  
  periods = c(
    P1 = "1985-1989",
    P2 = "2014-2017"
  ),
  
  figure_S1 = list(
    model = "Final spatial GDM",
    number_of_grid_cells = 557L,
    corine_PCA_axes = 8L,
    landsat_PCA_axes = 8L,
    total_predictors = 17L,
    source_file = ispline_path,
    common_y_scale = TRUE,
    independent_x_scales = TRUE
  ),
  
  figure_S2 = list(
    model = "Temporal spatial error model",
    scenarios = c(
      557L,
      549L
    ),
    source_file = sem_objects_path,
    panels = c(
      "Landsat coefficient with 95% CI",
      "Delta AIC",
      "Residual Moran's I"
    )
  ),
  
  visual_style = list(
    corine = colour_corine,
    landsat = colour_landsat,
    geographic = colour_geographic,
    theme = "Clean theme_classic"
  ),
  
  note = paste(
    "Figures are reconstructed from already",
    "completed analyses. No models are refitted."
  )
)

saveRDS(
  supplementary_metadata,
  file.path(
    supp_output_dir,
    "supplementary_figure_metadata_zenodo.rds"
  )
)


# =============================================================================
# 14. FINAL QUALITY CHECKS
# =============================================================================

stopifnot(
  
  length(
    unique(
      ispline_plot_df$predictor
    )
  ) == 17L,
  
  file.exists(
    file.path(
      supp_figure_dir,
      "Figure_S1_final_GDM_isplines.png"
    )
  ),
  
  file.exists(
    file.path(
      supp_figure_dir,
      "Figure_S1_final_GDM_isplines.pdf"
    )
  ),
  
  file.exists(
    file.path(
      supp_figure_dir,
      "Figure_S2_temporal_SEM_diagnostics.png"
    )
  ),
  
  file.exists(
    file.path(
      supp_figure_dir,
      "Figure_S2_temporal_SEM_diagnostics.pdf"
    )
  )
)

message("================================================")
message("SUPPLEMENTARY FIGURES COMPLETED")
message("================================================")

message("Figure S1: 17 final GDM I-splines")
message("Figure S2: temporal SEM diagnostics")

message("Output: ", supp_figure_dir)

message("PNG: 300 dpi")
message("PDF: vector graphics")

message("No statistical models were refitted.")
message("Main-text and original figures unchanged.")
