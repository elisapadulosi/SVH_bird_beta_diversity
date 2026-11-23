# =============================================================================
# 06_make_analysis_figures.R
# Purpose:
# Create scatterplots and variance-partitioning figures for:
#
# 1. Neighbour-cell spatial analysis
# 2. Pairwise spatial analysis
# 3. Temporal turnover analysis
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

library(ggplot2)
library(dplyr)
library(patchwork)

message("Creating analysis figures...")


# =============================================================================
# 1. COLOURS AND THEME
# =============================================================================

# Viridis-inspired colours, consistent across analyses.

colour_corine <- "#3B528B"
colour_spectral <- "#21918C"
colour_distance <- "#FDE725"

colour_shared <- "#8A8A8A"
colour_unexplained <- "#D9D9D9"

predictor_colours <- c(
  "Unique CORINE" = colour_corine,
  "Unique multispectral" = colour_spectral,
  "Unique geographic distance" = colour_distance,
  "Shared" = colour_shared,
  "Unexplained" = colour_unexplained
)

# Consistent theme for publication figures.

theme_analysis <- function(base_size = 13) {
  
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(
        size = base_size,
        colour = "black"
      ),
      axis.text = element_text(
        size = base_size - 1,
        colour = "black"
      ),
      axis.line = element_line(
        colour = "grey30",
        linewidth = 0.35
      ),
      axis.ticks = element_line(
        colour = "grey30",
        linewidth = 0.35
      ),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      legend.position = "none",
      plot.margin = margin(8, 12, 8, 8)
    )
}


# =============================================================================
# 2. OUTPUT FOLDERS
# =============================================================================

dir_fig_neighbour <- file.path(
  dir_figures,
  "spatial_neighbour"
)

dir_fig_pairwise <- file.path(
  dir_figures,
  "spatial_pairwise"
)

dir_fig_temporal <- file.path(
  dir_figures,
  "temporal_turnover"
)

for (directory in c(
  dir_fig_neighbour,
  dir_fig_pairwise,
  dir_fig_temporal
)) {
  
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 3. LOAD MODEL-READY DATA
# =============================================================================

neighbour_df <- readRDS(
  file.path(
    dir_model_data,
    "neighbour_model_df_P2.rds"
  )
)

pairwise_df <- readRDS(
  file.path(
    dir_model_data,
    "pairwise_model_data_P2.rds"
  )
)

temporal_df <- readRDS(
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  )
)


# =============================================================================
# 4. LOAD VARIANCE PARTITIONING RESULTS
# =============================================================================

neighbour_varpart <- readRDS(
  file.path(
    dir_output,
    "variance_partitioning",
    "neighbour_variance_partitioning_P2.rds"
  )
)

pairwise_varpart <- readRDS(
  file.path(
    dir_output,
    "variance_partitioning",
    "pairwise_gdm_varpart_P2.rds"
  )
)

temporal_varpart <- readRDS(
  file.path(
    dir_output,
    "variance_partitioning",
    "temporal_variance_partitioning_P1_P2.rds"
  )
)


# =============================================================================
# 5. HELPER: SAVE PLOTS
# =============================================================================

save_analysis_plot <- function(
    plot,
    folder,
    filename,
    width = 6,
    height = 5
) {
  
  ggsave(
    filename = file.path(folder, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(folder, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}


# =============================================================================
# 6. HELPER: SCATTERPLOT
# =============================================================================

make_scatter <- function(
    data,
    x_var,
    y_var,
    x_label,
    y_label,
    line_colour,
    method = "lm",
    point_size = 1.5,
    point_alpha = 0.35
) {
  
  p <- ggplot(
    data,
    aes(
      x = .data[[x_var]],
      y = .data[[y_var]]
    )
  ) +
    geom_point(
      size = point_size,
      alpha = point_alpha,
      colour = "grey25"
    )
  
  if (method == "gam") {
    
    p <- p +
      geom_smooth(
        method = "gam",
        formula = y ~ s(x, bs = "cs"),
        colour = line_colour,
        fill = line_colour,
        alpha = 0.12,
        linewidth = 0.9,
        se = TRUE
      )
    
  } else {
    
    p <- p +
      geom_smooth(
        method = "lm",
        formula = y ~ x,
        colour = line_colour,
        fill = line_colour,
        alpha = 0.12,
        linewidth = 0.9,
        se = TRUE
      )
  }
  
  p +
    labs(
      x = x_label,
      y = y_label
    ) +
    theme_analysis()
}


# =============================================================================
# 7. HELPER: VARIANCE PARTITIONING
# =============================================================================

# Separate explained and unexplained variation into two
# vertically stacked sections with independent horizontal axes.
#
# This keeps small percentages readable.
# Negative adjusted-R2 fractions are kept

make_varpart_plot <- function(varpart_df) {
  
  data <- varpart_df %>%
    mutate(
      group = if_else(
        component == "Unexplained",
        "Unexplained variation",
        "Explained components"
      ),
      component = factor(
        component,
        levels = c(
          "Unique geographic distance",
          "Unique CORINE",
          "Unique multispectral",
          "Shared",
          "Unexplained"
        )
      ),
      label = paste0(
        sprintf("%.2f", percent),
        "%"
      )
    )
  
  ggplot(
    data,
    aes(
      x = percent,
      y = component,
      fill = component
    )
  ) +
    geom_col(
      width = 0.62,
      colour = NA
    ) +
    geom_text(
      aes(
        label = label,
        hjust = if_else(percent < 0, 1.1, -0.12)
      ),
      size = 4.0,
      fontface = "bold",
      colour = "black",
      show.legend = FALSE
    ) +
    facet_grid(
      group ~ .,
      scales = "free_x",
      space = "free_y"
    ) +
    scale_fill_manual(
      values = predictor_colours,
      drop = FALSE
    ) +
    scale_x_continuous(
      expand = expansion(mult = c(0.12, 0.20))
    ) +
    labs(
      x = "Variation explained (%)",
      y = NULL
    ) +
    theme_analysis(base_size = 12) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(
        size = 11,
        face = "bold",
        hjust = 0
      ),
      panel.spacing.y = unit(0.7, "cm"),
      axis.text.y = element_text(
        size = 11
      )
    )
}


# =============================================================================
# 8. NEIGHBOUR-CELL SCATTERPLOTS
# =============================================================================

message("Creating neighbour-cell figures...")

p_neighbour_corine <- make_scatter(
  data = neighbour_df,
  x_var = "mean_bc_corine",
  y_var = "mean_jaccard_birds",
  x_label = "Mean CORINE dissimilarity",
  y_label = "Mean bird Jaccard dissimilarity",
  line_colour = colour_corine,
  method = "lm"
)

p_neighbour_spectral <- make_scatter(
  data = neighbour_df,
  x_var = "mean_spectral_dissim",
  y_var = "mean_jaccard_birds",
  x_label = "Mean multispectral dissimilarity",
  y_label = "Mean bird Jaccard dissimilarity",
  line_colour = colour_spectral,
  method = "lm"
)

p_neighbour_varpart <- make_varpart_plot(
  neighbour_varpart
)


# =============================================================================
# 9. SAVE NEIGHBOUR-CELL FIGURES
# =============================================================================

save_analysis_plot(
  p_neighbour_corine,
  dir_fig_neighbour,
  "scatter_neighbour_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_neighbour_spectral,
  dir_fig_neighbour,
  "scatter_neighbour_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_neighbour_varpart,
  dir_fig_neighbour,
  "variance_partitioning_neighbour",
  width = 7,
  height = 5.5
)


# =============================================================================
# 10. PAIRWISE SCATTERPLOTS
# =============================================================================

message("Creating pairwise figures...")

p_pairwise_spectral <- make_scatter(
  data = pairwise_df,
  x_var = "spectral_dissim",
  y_var = "jaccard_birds",
  x_label = "Multispectral dissimilarity",
  y_label = "Bird Jaccard dissimilarity",
  line_colour = colour_spectral,
  method = "gam",
  point_size = 0.25,
  point_alpha = 0.08
)

p_pairwise_corine <- make_scatter(
  data = pairwise_df,
  x_var = "corine_bc",
  y_var = "jaccard_birds",
  x_label = "CORINE dissimilarity",
  y_label = "Bird Jaccard dissimilarity",
  line_colour = colour_corine,
  method = "gam",
  point_size = 0.25,
  point_alpha = 0.08
)

p_pairwise_distance <- make_scatter(
  data = pairwise_df,
  x_var = "geo_distance_km",
  y_var = "jaccard_birds",
  x_label = "Geographic distance (km)",
  y_label = "Bird Jaccard dissimilarity",
  line_colour = colour_distance,
  method = "gam",
  point_size = 0.25,
  point_alpha = 0.08
)

p_pairwise_varpart <- make_varpart_plot(
  pairwise_varpart
)


# =============================================================================
# 11. SAVE PAIRWISE FIGURES
# =============================================================================

save_analysis_plot(
  p_pairwise_spectral,
  dir_fig_pairwise,
  "scatter_pairwise_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_pairwise_corine,
  dir_fig_pairwise,
  "scatter_pairwise_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_pairwise_distance,
  dir_fig_pairwise,
  "scatter_pairwise_jaccard_vs_geographic_distance"
)

save_analysis_plot(
  p_pairwise_varpart,
  dir_fig_pairwise,
  "variance_partitioning_pairwise_gdm",
  width = 7,
  height = 6
)


# =============================================================================
# 12. TEMPORAL SCATTERPLOTS
# =============================================================================

message("Creating temporal figures...")

p_temporal_corine <- make_scatter(
  data = temporal_df,
  x_var = "temporal_bc_corine",
  y_var = "temporal_jaccard_birds",
  x_label = "CORINE temporal dissimilarity",
  y_label = "Bird temporal Jaccard dissimilarity",
  line_colour = colour_corine,
  method = "lm"
)

p_temporal_spectral <- make_scatter(
  data = temporal_df,
  x_var = "temporal_spectral_dissim",
  y_var = "temporal_jaccard_birds",
  x_label = "Multispectral temporal dissimilarity",
  y_label = "Bird temporal Jaccard dissimilarity",
  line_colour = colour_spectral,
  method = "lm"
)

p_temporal_varpart <- make_varpart_plot(
  temporal_varpart
)


# =============================================================================
# 13. SAVE TEMPORAL FIGURES
# =============================================================================

save_analysis_plot(
  p_temporal_corine,
  dir_fig_temporal,
  "scatter_temporal_jaccard_vs_corine_bc"
)

save_analysis_plot(
  p_temporal_spectral,
  dir_fig_temporal,
  "scatter_temporal_jaccard_vs_spectral_dissimilarity"
)

save_analysis_plot(
  p_temporal_varpart,
  dir_fig_temporal,
  "variance_partitioning_temporal",
  width = 7,
  height = 5.5
)


# =============================================================================
# 14. SAVE PLOT OBJECTS
# =============================================================================

plot_objects <- list(
  
  neighbour_scatter_corine = p_neighbour_corine,
  neighbour_scatter_spectral = p_neighbour_spectral,
  neighbour_varpart = p_neighbour_varpart,
  
  pairwise_scatter_spectral = p_pairwise_spectral,
  pairwise_scatter_corine = p_pairwise_corine,
  pairwise_scatter_distance = p_pairwise_distance,
  pairwise_varpart = p_pairwise_varpart,
  
  temporal_scatter_corine = p_temporal_corine,
  temporal_scatter_spectral = p_temporal_spectral,
  temporal_varpart = p_temporal_varpart
  
)

saveRDS(
  plot_objects,
  file.path(
    dir_output,
    "analysis_plot_objects.rds"
  )
)

message("--------------------------------------------------")
message("ANALYSIS FIGURES COMPLETED")
message("--------------------------------------------------")

message("Scatterplots and variance partitioning figures saved.")