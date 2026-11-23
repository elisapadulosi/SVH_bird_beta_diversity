# =============================================================================
# 09_make_final_multipanel_figures.R
#
# Create final multipanel figures for:
#
# 1. Neighbour-cell spatial analysis
# 2. Pairwise spatial analysis
# 3. Temporal turnover analysis
#
# Figure layout:
#
# Neighbour:
# (a) Bird map       (b) CORINE map       (c) Multispectral map
# (d) CORINE scatter (e) Spectral scatter (f) Variance partitioning
#
# Pairwise:
# (a) Spectral scatter   (b) CORINE scatter
# (c) Distance scatter   (d) GDM variance partitioning
#
# Temporal:
# (a) Bird map       (b) CORINE map       (c) Multispectral map
# (d) CORINE scatter (e) Spectral scatter (f) Variance partitioning
#
# =============================================================================

# =============================================================================
# 1. SETUP
# =============================================================================

source("scripts/00_setup.R")

library(ggplot2)
library(patchwork)

# =============================================================================
# 2. OUTPUT DIRECTORY
# =============================================================================

dir_multipanel <- file.path(
  dir_figures,
  "multipanel"
)

dir.create(
  dir_multipanel,
  recursive = TRUE,
  showWarnings = FALSE
)

# =============================================================================
# 3. LOAD SAVED PLOT OBJECTS
# =============================================================================

map_objects <- readRDS(
  file.path(
    dir_output,
    "analysis_map_objects.rds"
  )
)

plot_objects <- readRDS(
  file.path(
    dir_output,
    "analysis_plot_objects.rds"
  )
)

venn_objects <- readRDS(
  file.path(
    dir_output,
    "analysis_venn_objects.rds"
  )
)

# =============================================================================
# REMOVE AXES FROM VENN DIAGRAMS
# =============================================================================

clean_venn <- function(p) {
  
  p +
    theme_void() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      panel.grid = element_blank()
    )
}

venn_objects$neighbour_varpart <- clean_venn(
  venn_objects$neighbour_varpart
)

venn_objects$pairwise_varpart <- clean_venn(
  venn_objects$pairwise_varpart
)

venn_objects$temporal_varpart <- clean_venn(
  venn_objects$temporal_varpart
)
# =============================================================================
# 4. CHECK REQUIRED PLOT OBJECTS
# =============================================================================

required_maps <- c(
  "neighbour_bird_map",
  "neighbour_corine_map",
  "neighbour_spectral_map",
  "temporal_bird_map",
  "temporal_corine_map",
  "temporal_spectral_map"
)

required_scatterplots <- c(
  "neighbour_scatter_corine",
  "neighbour_scatter_spectral",
  "pairwise_scatter_spectral",
  "pairwise_scatter_corine",
  "pairwise_scatter_distance",
  "temporal_scatter_corine",
  "temporal_scatter_spectral"
)

required_venn <- c(
  "neighbour_varpart",
  "pairwise_varpart",
  "temporal_varpart"
)

check_objects <- function(
    object_list,
    required_names,
    list_name
) {
  
  missing <- setdiff(
    required_names,
    names(object_list)
  )
  
  if (length(missing) > 0) {
    
    stop(
      "Missing objects in ",
      list_name,
      ": ",
      paste(missing, collapse = ", ")
    )
  }
}

check_objects(
  map_objects,
  required_maps,
  "map_objects"
)

check_objects(
  plot_objects,
  required_scatterplots,
  "plot_objects"
)

check_objects(
  venn_objects,
  required_venn,
  "venn_objects"
)

message("All required plot objects found.")

# =============================================================================
# 5. COMMON FIGURE THEME
# =============================================================================

theme_multipanel <- theme(
  plot.title = element_blank(),
  
  plot.subtitle = element_blank(),
  
  plot.tag = element_text(
    face = "bold",
    size = 16,
    colour = "black"
  ),
  
  plot.tag.position = c(0.01, 0.99),
  
  legend.title = element_text(
    size = 11,
    face = "bold"
  ),
  
  legend.text = element_text(
    size = 10
  ),
  
  plot.margin = margin(
    8, 8, 8, 8
  )
)

# =============================================================================
# 6. HELPER FUNCTION TO SAVE FIGURES
# =============================================================================

save_multipanel <- function(
    plot_object,
    filename,
    width,
    height
) {
  
  # PNG
  
  ggsave(
    filename = file.path(
      dir_multipanel,
      paste0(filename, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  
  # PDF
  
  ggsave(
    filename = file.path(
      dir_multipanel,
      paste0(filename, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    bg = "white",
    limitsize = FALSE
  )
}

# =============================================================================
# 7. NEIGHBOUR-CELL MULTIPANEL
# =============================================================================

# ---------------------------------------------------------------------------
# Top row: three maps
# ---------------------------------------------------------------------------

neighbour_maps <- (
  map_objects$neighbour_bird_map |
    map_objects$neighbour_corine_map |
    map_objects$neighbour_spectral_map
) +
  plot_layout(
    widths = c(1, 1, 1),
    guides = "keep"
  )

# ---------------------------------------------------------------------------
# Bottom row: two scatterplots and Venn diagram
# ---------------------------------------------------------------------------

neighbour_results <- (
  plot_objects$neighbour_scatter_corine |
    plot_objects$neighbour_scatter_spectral |
    venn_objects$neighbour_varpart
) +
  plot_layout(
    widths = c(1, 1, 1.15),
    guides = "keep"
  )

# ---------------------------------------------------------------------------
# Combine rows
# ---------------------------------------------------------------------------

p_neighbour_multipanel <- (
  neighbour_maps /
    neighbour_results
) +
  plot_layout(
    heights = c(1, 1.15),
    guides = "keep"
  ) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel

# Display

print(p_neighbour_multipanel)

# Save

save_multipanel(
  plot_object = p_neighbour_multipanel,
  filename = "multipanel_neighbour_analysis",
  width = 19,
  height = 10
)

# =============================================================================
# 8. PAIRWISE MULTIPANEL
# =============================================================================

# ---------------------------------------------------------------------------
# Top row
# ---------------------------------------------------------------------------

pairwise_top <- (
  plot_objects$pairwise_scatter_spectral |
    plot_objects$pairwise_scatter_corine
) +
  plot_layout(
    widths = c(1, 1)
  )

# ---------------------------------------------------------------------------
# Bottom row
# ---------------------------------------------------------------------------

pairwise_bottom <- (
  plot_objects$pairwise_scatter_distance |
    venn_objects$pairwise_varpart
) +
  plot_layout(
    widths = c(1, 1.15)
  )

# ---------------------------------------------------------------------------
# Combine rows
# ---------------------------------------------------------------------------

p_pairwise_multipanel <- (
  pairwise_top /
    pairwise_bottom
) +
  plot_layout(
    heights = c(1, 1.1)
  ) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel

# Display

print(p_pairwise_multipanel)

# Save

save_multipanel(
  plot_object = p_pairwise_multipanel,
  filename = "multipanel_pairwise_analysis",
  width = 15,
  height = 11
)

# =============================================================================
# 9. TEMPORAL MULTIPANEL
# =============================================================================

# ---------------------------------------------------------------------------
# Top row: temporal maps
# ---------------------------------------------------------------------------

temporal_maps <- (
  map_objects$temporal_bird_map |
    map_objects$temporal_corine_map |
    map_objects$temporal_spectral_map
) +
  plot_layout(
    widths = c(1, 1, 1),
    guides = "keep"
  )

# ---------------------------------------------------------------------------
# Bottom row: scatterplots and Venn diagram
# ---------------------------------------------------------------------------

temporal_results <- (
  plot_objects$temporal_scatter_corine |
    plot_objects$temporal_scatter_spectral |
    venn_objects$temporal_varpart
) +
  plot_layout(
    widths = c(1, 1, 1.15),
    guides = "keep"
  )

# ---------------------------------------------------------------------------
# Combine rows
# ---------------------------------------------------------------------------

p_temporal_multipanel <- (
  temporal_maps /
    temporal_results
) +
  plot_layout(
    heights = c(1, 1.15),
    guides = "keep"
  ) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel

# Display

print(p_temporal_multipanel)

# Save

save_multipanel(
  plot_object = p_temporal_multipanel,
  filename = "multipanel_temporal_analysis",
  width = 19,
  height = 10
)

# =============================================================================
# 10. SAVE MULTIPANEL OBJECTS
# =============================================================================

multipanel_objects <- list(
  
  neighbour_multipanel = p_neighbour_multipanel,
  
  pairwise_multipanel = p_pairwise_multipanel,
  
  temporal_multipanel = p_temporal_multipanel
  
)

saveRDS(
  multipanel_objects,
  file.path(
    dir_output,
    "multipanel_plot_objects.rds"
  )
)

message(
  "All three multipanel figures saved successfully."
)