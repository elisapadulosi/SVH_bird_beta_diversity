
# =============================================================================
# 07C_make_final_multipanel_zenodo.R
#
# CZECH BREEDING BIRD BETA DIVERSITY
# FINAL MULTIPANEL FIGURES - ZENODO
#
# Based on the original:
# 09_make_final_multipanel_figures.R
#
# Figure 1: Neighbour-cell spatial analysis
#   (a) Bird map
#   (b) CORINE map
#   (c) Landsat map
#   (d) CORINE scatterplot
#   (e) Landsat scatterplot
#   (f) LM variance partitioning
#
# Figure 2: All-pairs spatial analysis
#   (a) Landsat scatterplot
#   (b) CORINE scatterplot
#   (c) Geographic distance scatterplot
#   (d) Final 8-PC GDM deviance partitioning
#
# Figure 3: Temporal turnover analysis
#   (a) Bird turnover map
#   (b) CORINE change map
#   (c) Landsat change map
#   (d) CORINE temporal scatterplot
#   (e) Landsat temporal scatterplot
#   (f) Temporal LM variance partitioning
#
# NOTES:
# - Maps are supplied by 07B.
# - Scatterplots and partitions are supplied by 07A.
# - The GDM partition uses the final 8-PC specification.
# - Temporal variance partitioning refers to adjusted R2.
# - SEM results are separate inferential diagnostics.
# - No old original figures are overwritten.
#
# OUTPUT:
# figures_zenodo/publication_07C/
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "ggplot2",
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
    "\nInstall them using install.packages()."
  )
}

message("Preparing final Zenodo multipanel figures...")


# =============================================================================
# 1. OUTPUT DIRECTORIES
# =============================================================================

dir_multipanel <- file.path(
  dir_figures,
  "publication_07C"
)

dir_objects <- file.path(
  dir_output,
  "publication_07C"
)

for (directory in c(
  dir_multipanel,
  dir_objects
)) {
  
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 2. LOAD NEW ZENODO PLOT OBJECTS
# =============================================================================

map_object_path <- file.path(
  dir_output,
  "publication_07B",
  "analysis_map_objects_zenodo.rds"
)

plot_object_path <- file.path(
  dir_output,
  "publication_07A",
  "analysis_plot_objects_zenodo.rds"
)

if (!file.exists(map_object_path)) {
  
  stop(
    "Zenodo map objects not found:\n",
    map_object_path,
    "\nRun 07B_make_analysis_maps_zenodo.R first."
  )
}

if (!file.exists(plot_object_path)) {
  
  stop(
    "Zenodo analysis plots not found:\n",
    plot_object_path,
    "\nRun 07A_make_analysis_figures_zenodo.R first."
  )
}

map_objects <- readRDS(
  map_object_path
)

plot_objects <- readRDS(
  plot_object_path
)

message("Zenodo map objects loaded.")
message("Zenodo analysis plot objects loaded.")


# =============================================================================
# 3. VERIFY THAT THE MAPS USE THE DESIRED PROJECTION
# =============================================================================

map_metadata_path <- file.path(
  dir_output,
  "publication_07B",
  "analysis_map_metadata_zenodo.rds"
)

if (file.exists(map_metadata_path)) {
  
  map_metadata <- readRDS(
    map_metadata_path
  )
  
  message(
    "Map projection: ",
    map_metadata$map_crs
  )
  
  if (
    !identical(
      map_metadata$map_crs,
      "EPSG:4326"
    )
  ) {
    
    warning(
      "Maps were not generated with EPSG:4326. ",
      "If you want the straight north-up maps, ",
      "set MAP_CRS <- 4326 in script 07B, ",
      "run 07B again, then rerun this script."
    )
  }
  
  if (
    map_metadata$n_grid_cells != 678L ||
    map_metadata$n_retained_cells != 557L ||
    map_metadata$n_excluded_cells != 121L
  ) {
    
    stop(
      "Map metadata do not match ",
      "the updated Zenodo grid."
    )
  }
}


# =============================================================================
# 4. VERIFY REQUIRED PLOT OBJECTS
# =============================================================================

required_maps <- c(
  "neighbour_bird_map",
  "neighbour_corine_map",
  "neighbour_spectral_map",
  "temporal_bird_map",
  "temporal_corine_map",
  "temporal_spectral_map"
)

required_plots <- c(
  "neighbour_scatter_corine",
  "neighbour_scatter_spectral",
  "neighbour_varpart",
  
  "pairwise_scatter_spectral",
  "pairwise_scatter_corine",
  "pairwise_scatter_distance",
  "pairwise_varpart",
  
  "temporal_scatter_corine",
  "temporal_scatter_spectral",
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
  
  if (length(missing) > 0L) {
    
    stop(
      "Missing objects in ",
      list_name,
      ": ",
      paste(missing, collapse = ", ")
    )
  }
  
  for (object_name in required_names) {
    
    obj <- object_list[[object_name]]
    
    if (!inherits(obj, "ggplot")) {
      
      stop(
        list_name,
        "$",
        object_name,
        " is not a ggplot/patchwork object."
      )
    }
  }
}

check_objects(
  map_objects,
  required_maps,
  "map_objects"
)

check_objects(
  plot_objects,
  required_plots,
  "plot_objects"
)

message("All required plot objects verified.")


# =============================================================================
# 5. COMMON MULTIPANEL THEME
# =============================================================================

theme_multipanel <- ggplot2::theme(
  
  plot.title = ggplot2::element_blank(),
  
  plot.subtitle = ggplot2::element_blank(),
  
  plot.tag = ggplot2::element_text(
    face = "bold",
    size = 15,
    colour = "black"
  ),
  
  plot.tag.position = c(
    0.012,
    0.985
  ),
  
  legend.title = ggplot2::element_text(
    size = 10,
    face = "bold"
  ),
  
  legend.text = ggplot2::element_text(
    size = 9
  ),
  
  plot.margin = ggplot2::margin(
    7, 7, 7, 7
  )
)


# =============================================================================
# 6. HELPER: SINGLE-PANEL WRAPPING
# =============================================================================

# Our 07A variance-partition plots contain two internal
# panels with independent x-axis scales.
#
# We want the entire partition to occupy ONE labelled
# position in the final 6-panel or 4-panel figure.
#
# wrap_elements() treats this composite as a single
# element in the enclosing patchwork layout.
#
# It also prevents the internal explained/unexplained
# charts from receiving separate external panel tags.

wrap_partition <- function(plot_object) {
  
  patchwork::wrap_elements(
    full = plot_object
  )
}


# =============================================================================
# 7. HELPER: FIGURE EXPORT
# =============================================================================

save_multipanel <- function(
    plot_object,
    filename,
    width,
    height
) {
  
  png_path <- file.path(
    dir_multipanel,
    paste0(filename, ".png")
  )
  
  pdf_path <- file.path(
    dir_multipanel,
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
# 8. NEIGHBOUR-CELL MULTIPANEL
# =============================================================================

message("Creating neighbour-cell multipanel...")

# Original layout:
#
# (a) Bird map      (b) CORINE map      (c) Landsat map
#
# (d) CORINE plot   (e) Landsat plot    (f) LM partition


# 8A. Three maps across the top.

neighbour_maps <- (
  map_objects$neighbour_bird_map |
    map_objects$neighbour_corine_map |
    map_objects$neighbour_spectral_map
) +
  patchwork::plot_layout(
    widths = c(1, 1, 1),
    guides = "keep"
  )


# 8B. Two scatterplots and variance partition below.

neighbour_results <- (
  plot_objects$neighbour_scatter_corine |
    plot_objects$neighbour_scatter_spectral |
    wrap_partition(
      plot_objects$neighbour_varpart
    )
) +
  patchwork::plot_layout(
    widths = c(
      1,
      1,
      1.25
    ),
    guides = "keep"
  )


# 8C. Assemble the two rows.

p_neighbour_multipanel <- (
  neighbour_maps /
    neighbour_results
) +
  patchwork::plot_layout(
    heights = c(
      1,
      1.20
    ),
    guides = "keep"
  ) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel


# Save.

save_multipanel(
  plot_object = p_neighbour_multipanel,
  filename = "multipanel_neighbour_analysis_zenodo",
  width = 19,
  height = 10.5
)


# =============================================================================
# 9. PAIRWISE SPATIAL MULTIPANEL
# =============================================================================

message("Creating pairwise spatial multipanel...")

# Original layout:
#
# (a) Landsat scatter          (b) CORINE scatter
#
# (c) Geographic distance      (d) GDM partition


# 9A. Top row.

pairwise_top <- (
  plot_objects$pairwise_scatter_spectral |
    plot_objects$pairwise_scatter_corine
) +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    )
  )


# 9B. Bottom row.
#
# IMPORTANT:
# The GDM partition comes from the final
# 8-PC GDM fitted in script 04E.
#
# The three pairwise scatterplots show marginal
# descriptive GAM smooths, not fitted GDM curves.

pairwise_bottom <- (
  plot_objects$pairwise_scatter_distance |
    wrap_partition(
      plot_objects$pairwise_varpart
    )
) +
  patchwork::plot_layout(
    widths = c(
      1,
      1.25
    )
  )


# 9C. Assemble.

p_pairwise_multipanel <- (
  pairwise_top /
    pairwise_bottom
) +
  patchwork::plot_layout(
    heights = c(
      1,
      1.15
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel


save_multipanel(
  plot_object = p_pairwise_multipanel,
  filename = "multipanel_pairwise_analysis_zenodo",
  width = 15,
  height = 11
)


# =============================================================================
# 10. TEMPORAL TURNOVER MULTIPANEL
# =============================================================================

message("Creating temporal turnover multipanel...")

# Original layout:
#
# (a) Bird turnover map
# (b) CORINE temporal change map
# (c) Landsat temporal change map
#
# (d) CORINE temporal scatter
# (e) Landsat temporal scatter
# (f) Temporal LM variance partition


# 10A. Top row: three maps.

temporal_maps <- (
  map_objects$temporal_bird_map |
    map_objects$temporal_corine_map |
    map_objects$temporal_spectral_map
) +
  patchwork::plot_layout(
    widths = c(
      1,
      1,
      1
    ),
    guides = "keep"
  )


# 10B. Bottom row.
#
# Note:
# Temporal partitioning uses adjusted R-squared
# from the LM, including the small negative
# unique CORINE component.
#
# Spatially adjusted SEM results are presented
# separately, not as this LM partition.

temporal_results <- (
  plot_objects$temporal_scatter_corine |
    plot_objects$temporal_scatter_spectral |
    wrap_partition(
      plot_objects$temporal_varpart
    )
) +
  patchwork::plot_layout(
    widths = c(
      1,
      1,
      1.25
    ),
    guides = "keep"
  )


# 10C. Assemble.

p_temporal_multipanel <- (
  temporal_maps /
    temporal_results
) +
  patchwork::plot_layout(
    heights = c(
      1,
      1.20
    ),
    guides = "keep"
  ) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme_multipanel


save_multipanel(
  plot_object = p_temporal_multipanel,
  filename = "multipanel_temporal_analysis_zenodo",
  width = 19,
  height = 10.5
)


# =============================================================================
# 11. SAVE MULTIPANEL OBJECTS
# =============================================================================

multipanel_objects <- list(
  neighbour_multipanel = p_neighbour_multipanel,
  pairwise_multipanel = p_pairwise_multipanel,
  temporal_multipanel = p_temporal_multipanel
)

saveRDS(
  multipanel_objects,
  file.path(
    dir_objects,
    "multipanel_plot_objects_zenodo.rds"
  )
)


# =============================================================================
# 12. SAVE COMPOSITION SETTINGS
# =============================================================================

multipanel_settings <- list(
  
  atlas = "Zenodo 22958308",
  
  periods = c(
    P1 = "1985-1989",
    P2 = "2014-2017"
  ),
  
  n_original_cells = 678L,
  
  n_analysis_cells = 557L,
  
  maps_source = map_object_path,
  
  plots_source = plot_object_path,
  
  pairwise_gdm =
    "Final 8-PC CORINE + 8-PC Landsat GDM",
  
  temporal_variance_partition =
    "LM adjusted R-squared",
  
  sem_inference =
    "Reported separately from LM partition",
  
  figure_design =
    "Updated version of original multipanel layout",
  
  figure_files = c(
    "multipanel_neighbour_analysis_zenodo",
    "multipanel_pairwise_analysis_zenodo",
    "multipanel_temporal_analysis_zenodo"
  )
  
)

saveRDS(
  multipanel_settings,
  file.path(
    dir_objects,
    "multipanel_settings_zenodo.rds"
  )
)


# =============================================================================
# 13. FINAL REPORT
# =============================================================================

message("==================================================")
message("FINAL ZENODO MULTIPANEL FIGURES COMPLETED")
message("==================================================")

message("Neighbour multipanel: 6 panels")
message("Pairwise multipanel: 4 panels")
message("Temporal multipanel: 6 panels")

message("Output folder: ", dir_multipanel)

message("PNG: 300 dpi")
message("PDF: vector graphics")

message("Original figure files remain unchanged.")
