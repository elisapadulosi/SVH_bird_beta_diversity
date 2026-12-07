
# =============================================================================
# 07B_make_analysis_maps_zenodo.R
#
# CZECH BREEDING BIRD BETA DIVERSITY
# FINAL ANALYSIS MAPS - ZENODO UPDATE
#
# Based on the original:
# 07_make_analysis_maps.R
#
# ZENODO GRID:
# - grids.gpkg, layer grid2
# - 678 original cells
# - 557 retained analytical cells
# - 121 excluded cells
#
# MAPS:
#
# SPATIAL NEIGHBOUR ANALYSIS, P2 (2014-2017)
# 1. Mean bird Jaccard dissimilarity
# 2. Mean CORINE Bray-Curtis dissimilarity
# 3. Mean Landsat Bray-Curtis dissimilarity
#
# TEMPORAL ANALYSIS, P1 vs P2
# 4. Bird temporal Jaccard dissimilarity
# 5. CORINE temporal Bray-Curtis dissimilarity
# 6. Landsat temporal Bray-Curtis dissimilarity
#
# DESIGN:
# - Viridis colour scales
# - Excluded cells in grey
# - Dark outline around excluded cells
# - Black external atlas-grid boundary
# - Geographic scale bar
# - Identical spatial extent
# - No internal figure titles
# - Individual colour legends
#
# OUTPUT:
# figures_zenodo/publication_07B/
#
# All existing results and original figures remain unchanged.
# =============================================================================


# =============================================================================
# 0. SETUP
# =============================================================================

source("scripts/00_setup.R")

required_packages <- c(
  "sf",
  "dplyr",
  "ggplot2",
  "viridis",
  "ggspatial",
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
    "\nInstall them using: install.packages(c(",
    paste(
      sprintf('"%s"', missing_packages),
      collapse = ", "
    ),
    "))"
  )
}

message("Preparing final Zenodo analysis maps...")

EXPECTED_ALL_CELLS <- 678L
EXPECTED_RETAINED_CELLS <- 557L
EXPECTED_EXCLUDED_CELLS <- 121L

# Geographic coordinates for north-up maps
# and horizontally/vertically aligned atlas cells.
# This affects visualisation only, not the analyses.

MAP_CRS <- 4326

figure_root <- file.path(
  dir_figures,
  "publication_07B"
)

dir_neighbour_maps <- file.path(
  figure_root,
  "spatial_neighbour"
)

dir_temporal_maps <- file.path(
  figure_root,
  "temporal_turnover"
)

dir_multipanel <- file.path(
  figure_root,
  "multipanel"
)

objects_dir <- file.path(
  dir_output,
  "publication_07B"
)

for (directory in c(
  dir_neighbour_maps,
  dir_temporal_maps,
  dir_multipanel,
  objects_dir
)) {
  
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# =============================================================================
# 1. LOCATE THE NEW ZENODO GEOPACKAGE
# =============================================================================

# The downloaded Zenodo files may be stored in different
# subfolders of raw_data/.
#
# Search for grids.gpkg without assuming the old grid path.

candidate_grid_paths <- c(
  file.path(
    "raw_data",
    "grids.gpkg"
  ),
  
  file.path(
    "raw_data",
    "grid",
    "grids.gpkg"
  ),
  
  file.path(
    "raw_data",
    "BIRDS",
    "grids.gpkg"
  ),
  
  file.path(
    "raw_data",
    "ZENODO",
    "grids.gpkg"
  )
)

recursive_matches <- list.files(
  path = "raw_data",
  pattern = "^grids\\.gpkg$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

candidate_grid_paths <- unique(
  c(
    candidate_grid_paths,
    recursive_matches
  )
)

existing_grid_paths <- candidate_grid_paths[
  file.exists(candidate_grid_paths)
]

if (length(existing_grid_paths) == 0L) {
  
  stop(
    "Cannot find the new Zenodo grids.gpkg in raw_data/.\n",
    "Place the Zenodo GeoPackage inside raw_data/ ",
    "or add its exact path to candidate_grid_paths."
  )
}

if (length(existing_grid_paths) > 1L) {
  
  stop(
    "Multiple grids.gpkg files were found:\n",
    paste(existing_grid_paths, collapse = "\n"),
    "\nSpecify the intended Zenodo file explicitly."
  )
}

grid_gpkg_path <- existing_grid_paths[1]

message(
  "New Zenodo GeoPackage: ",
  grid_gpkg_path
)

available_layers <- sf::st_layers(
  grid_gpkg_path
)$name

if (!("grid2" %in% available_layers)) {
  stop(
    "Layer 'grid2' not found in ",
    grid_gpkg_path,
    ". Available layers: ",
    paste(available_layers, collapse = ", ")
  )
}


# =============================================================================
# 2. LOAD THE COMPLETE ZENODO GRID
# =============================================================================

grid_all <- sf::st_read(
  dsn = grid_gpkg_path,
  layer = "grid2",
  quiet = TRUE
)

message(
  "Original Zenodo grid cells: ",
  nrow(grid_all)
)

if (nrow(grid_all) != EXPECTED_ALL_CELLS) {
  
  stop(
    "Expected ",
    EXPECTED_ALL_CELLS,
    " cells in Zenodo grid2, found ",
    nrow(grid_all),
    ". Check the source GeoPackage and layer."
  )
}

if (is.na(sf::st_crs(grid_all))) {
  stop("The original Zenodo grid has no CRS.")
}

if (any(sf::st_is_empty(grid_all))) {
  stop("The original Zenodo grid contains empty geometries.")
}


# =============================================================================
# 3. LOAD THE RETAINED ANALYTICAL GRID
# =============================================================================

grid_retained <- readRDS(
  file.path(
    dir_grid_processed,
    "grid_10km.rds"
  )
)

if (!inherits(grid_retained, "sf")) {
  stop("Processed grid_10km.rds is not an sf object.")
}

if (!("siteID" %in% names(grid_retained))) {
  stop("Processed analytical grid has no siteID.")
}

grid_retained$siteID <- trimws(
  as.character(grid_retained$siteID)
)

if (
  anyNA(grid_retained$siteID) ||
  any(!nzchar(grid_retained$siteID)) ||
  anyDuplicated(grid_retained$siteID) > 0L
) {
  stop("Invalid retained analytical siteIDs.")
}

if (nrow(grid_retained) != EXPECTED_RETAINED_CELLS) {
  
  stop(
    "Expected ",
    EXPECTED_RETAINED_CELLS,
    " processed grid cells, found ",
    nrow(grid_retained)
  )
}


# =============================================================================
# 4. IDENTIFY THE CORRECT ORIGINAL GRID ID COLUMN
# =============================================================================

# The Zenodo grid uses verbatimSiteID in its source data.
# The processed datasets use siteID.
#
# We identify the original column through its exact match
# with the 557 retained analytical identifiers.
#
# This avoids silently using the wrong ID column.

possible_id_columns <- c(
  "verbatimSiteID",
  "siteID"
)

possible_id_columns <- intersect(
  possible_id_columns,
  names(grid_all)
)

if (length(possible_id_columns) == 0L) {
  stop(
    "Neither verbatimSiteID nor siteID exists ",
    "in the original Zenodo grid."
  )
}

id_match_counts <- vapply(
  possible_id_columns,
  function(column) {
    
    values <- trimws(
      as.character(grid_all[[column]])
    )
    
    sum(
      grid_retained$siteID %in% values
    )
  },
  integer(1)
)

valid_id_columns <- names(id_match_counts)[
  id_match_counts == EXPECTED_RETAINED_CELLS
]

if (length(valid_id_columns) == 0L) {
  
  stop(
    "No original grid ID column matches all 557 ",
    "processed analytical siteIDs.\n",
    "Matches by candidate column:\n",
    paste(
      names(id_match_counts),
      id_match_counts,
      sep = ": ",
      collapse = "\n"
    )
  )
}

# Prefer the source identifier if both columns match.

original_id_column <- if (
  "verbatimSiteID" %in% valid_id_columns
) {
  "verbatimSiteID"
} else {
  valid_id_columns[1]
}

message(
  "Original grid identifier column: ",
  original_id_column
)

grid_all$siteID <- trimws(
  as.character(
    grid_all[[original_id_column]]
  )
)

if (
  anyNA(grid_all$siteID) ||
  any(!nzchar(grid_all$siteID)) ||
  anyDuplicated(grid_all$siteID) > 0L
) {
  stop("Invalid or duplicated original Zenodo grid IDs.")
}

if (
  !all(grid_retained$siteID %in% grid_all$siteID)
) {
  stop("The retained grid does not match the original grid.")
}


# =============================================================================
# 5. CHECK THE GEOGRAPHIC COVERAGE FILTER
# =============================================================================

grid_all$retained_analysis <-
  grid_all$siteID %in% grid_retained$siteID

n_retained <- sum(
  grid_all$retained_analysis
)

n_excluded <- sum(
  !grid_all$retained_analysis
)

message(
  "Retained analytical cells: ",
  n_retained
)

message(
  "Excluded cells: ",
  n_excluded
)

if (
  n_retained != EXPECTED_RETAINED_CELLS ||
  n_excluded != EXPECTED_EXCLUDED_CELLS
) {
  stop("Unexpected retained/excluded grid counts.")
}

if ("croppedAreaProportion" %in% names(grid_all)) {
  
  coverage <- suppressWarnings(
    as.numeric(
      grid_all$croppedAreaProportion
    )
  )
  
  if (
    anyNA(coverage) ||
    any(!is.finite(coverage))
  ) {
    stop("Invalid croppedAreaProportion values.")
  }
  
  expected_retained <- coverage >= 0.80
  
  if (
    !identical(
      as.logical(grid_all$retained_analysis),
      as.logical(expected_retained)
    )
  ) {
    stop(
      "The retained processed grid is inconsistent ",
      "with croppedAreaProportion >= 0.80."
    )
  }
  
  message(
    "Geographic coverage threshold verified: >= 0.80"
  )
  
} else {
  
  message(
    "croppedAreaProportion unavailable in grid2; ",
    "retained cells are identified from processed grid IDs."
  )
}


# =============================================================================
# 6. PREPARE MAP GEOMETRIES
# =============================================================================

# Use ETRS89 / LAEA Europe (EPSG:3035) for maps.
#
# This permits a consistent metric map and geographic
# scale bar for all panels.
#
# Source grid geometry is retained; only the display
# projection changes.

grid_all <- sf::st_make_valid(
  grid_all
)

grid_all <- sf::st_transform(
  grid_all,
  MAP_CRS
)

if (any(sf::st_is_empty(grid_all))) {
  stop("Invalid geometries after projection.")
}

# Create the external outline of all 678 atlas cells.
# This is the atlas-grid boundary, not the
# exact national administrative boundary.

atlas_union <- sf::st_union(
  sf::st_geometry(grid_all)
)

atlas_outline <- sf::st_sf(
  geometry = sf::st_boundary(
    atlas_union
  )
)

# Separate retained and excluded geometry.

grid_excluded <- grid_all[
  !grid_all$retained_analysis,
  ,
  drop = FALSE
]

if (
  nrow(grid_excluded) != EXPECTED_EXCLUDED_CELLS
) {
  stop("Unexpected number of excluded polygons.")
}


# =============================================================================
# 7. LOAD FINAL ANALYSIS DATA
# =============================================================================

neighbour_path <- file.path(
  dir_model_data,
  "neighbour_model_df_P2.rds"
)

if (!file.exists(neighbour_path)) {
  
  neighbour_path <- file.path(
    dir_model_data,
    "neighbour_df_P2.rds"
  )
}

if (!file.exists(neighbour_path)) {
  
  stop(
    "Cannot find neighbour-cell analysis data in ",
    dir_model_data
  )
}

neighbour_df <- readRDS(
  neighbour_path
)

temporal_df <- readRDS(
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  )
)

neighbour_df$siteID <- trimws(
  as.character(neighbour_df$siteID)
)

temporal_df$siteID <- trimws(
  as.character(temporal_df$siteID)
)

if (
  anyNA(neighbour_df$siteID) ||
  anyNA(temporal_df$siteID) ||
  anyDuplicated(neighbour_df$siteID) > 0L ||
  anyDuplicated(temporal_df$siteID) > 0L
) {
  stop("Invalid analysis site identifiers.")
}

if (
  nrow(neighbour_df) != EXPECTED_RETAINED_CELLS ||
  nrow(temporal_df) != EXPECTED_RETAINED_CELLS
) {
  stop("Expected 557 rows in both model datasets.")
}

if (
  !setequal(
    neighbour_df$siteID,
    grid_retained$siteID
  ) ||
  !setequal(
    temporal_df$siteID,
    grid_retained$siteID
  )
) {
  stop("Model data and retained grid siteIDs do not match.")
}


# =============================================================================
# 8. CHECK MAPPING VARIABLES
# =============================================================================

neighbour_variables <- c(
  "mean_jaccard_birds",
  "mean_bc_corine",
  "mean_spectral_dissim"
)

temporal_variables <- c(
  "temporal_jaccard_birds",
  "temporal_bc_corine",
  "temporal_spectral_dissim"
)

if (
  !all(neighbour_variables %in% names(neighbour_df))
) {
  stop("Missing neighbour-cell mapping variables.")
}

if (
  !all(temporal_variables %in% names(temporal_df))
) {
  stop("Missing temporal mapping variables.")
}

for (item in list(
  neighbour_df[neighbour_variables],
  temporal_df[temporal_variables]
)) {
  
  values <- as.matrix(item)
  
  if (
    any(!is.finite(values)) ||
    any(values < 0) ||
    any(values > 1)
  ) {
    stop(
      "Mapped dissimilarities must be finite ",
      "and between zero and one."
    )
  }
}


# =============================================================================
# 9. JOIN RESULTS TO THE COMPLETE GRID
# =============================================================================

# Use the full 678-cell grid.
#
# Non-analysed cells retain NA values and will
# be shown in grey.
#
# Restrict joins to siteID and the mapped variables.
# This prevents name collisions with sf metadata.

neighbour_attributes <- neighbour_df |>
  dplyr::select(
    siteID,
    dplyr::all_of(
      neighbour_variables
    )
  )

temporal_attributes <- temporal_df |>
  dplyr::select(
    siteID,
    dplyr::all_of(
      temporal_variables
    )
  )

neighbour_map_data <- grid_all |>
  dplyr::left_join(
    neighbour_attributes,
    by = "siteID"
  )

temporal_map_data <- grid_all |>
  dplyr::left_join(
    temporal_attributes,
    by = "siteID"
  )

if (
  nrow(neighbour_map_data) != EXPECTED_ALL_CELLS ||
  nrow(temporal_map_data) != EXPECTED_ALL_CELLS
) {
  stop("Spatial joins changed the number of grid cells.")
}

# Every mapping variable must have exactly
# 557 valid observations.

for (variable in neighbour_variables) {
  
  valid_count <- sum(
    !is.na(
      neighbour_map_data[[variable]]
    )
  )
  
  if (valid_count != EXPECTED_RETAINED_CELLS) {
    
    stop(
      "Expected 557 values for ",
      variable,
      "; found ",
      valid_count
    )
  }
}

for (variable in temporal_variables) {
  
  valid_count <- sum(
    !is.na(
      temporal_map_data[[variable]]
    )
  )
  
  if (valid_count != EXPECTED_RETAINED_CELLS) {
    
    stop(
      "Expected 557 values for ",
      variable,
      "; found ",
      valid_count
    )
  }
}


# =============================================================================
# 10. COMMON MAP EXTENT
# =============================================================================

bbox <- sf::st_bbox(
  grid_all
)

x_range <- as.numeric(
  bbox["xmax"] - bbox["xmin"]
)

y_range <- as.numeric(
  bbox["ymax"] - bbox["ymin"]
)

x_padding <- x_range * 0.035

y_padding <- y_range * 0.070

map_xlim <- c(
  as.numeric(bbox["xmin"]) - x_padding,
  as.numeric(bbox["xmax"]) + x_padding
)

map_ylim <- c(
  as.numeric(bbox["ymin"]) - y_padding,
  as.numeric(bbox["ymax"]) + y_padding
)


# =============================================================================
# 11. MAP DESIGN
# =============================================================================

# Viridis palette:
# low dissimilarity  -> dark purple/blue
# high dissimilarity -> yellow
#
# Each map has its own legend range because
# the six response variables have different
# empirical distributions.
#
# This also means that identical colours in different
# maps do not necessarily represent identical numeric
# dissimilarity values.
#
# The dissimilarity values are printed in the
# corresponding individual colour legends.

make_grid_map <- function(
    data,
    fill_var,
    legend_title
) {
  
  if (!(fill_var %in% names(data))) {
    stop(
      "Mapping variable not found: ",
      fill_var
    )
  }
  
  retained <- data[
    data$retained_analysis,
    ,
    drop = FALSE
  ]
  
  excluded <- data[
    !data$retained_analysis,
    ,
    drop = FALSE
  ]
  
  if (
    nrow(retained) != EXPECTED_RETAINED_CELLS ||
    nrow(excluded) != EXPECTED_EXCLUDED_CELLS
  ) {
    stop("Incorrect number of mapped grid cells.")
  }
  
  if (
    anyNA(retained[[fill_var]]) ||
    any(!is.na(excluded[[fill_var]]))
  ) {
    stop(
      "Unexpected missing-data pattern in ",
      fill_var
    )
  }
  
  ggplot2::ggplot() +
    
    # Excluded cells: grey polygons with dark outlines.
    
    ggplot2::geom_sf(
      data = excluded,
      fill = "grey85",
      colour = "grey35",
      linewidth = 0.15
    ) +
    
    # Included cells: continuous viridis fill.
    
    ggplot2::geom_sf(
      data = retained,
      ggplot2::aes(
        fill = .data[[fill_var]]
      ),
      colour = NA
    ) +
    
    # Full outer atlas-grid boundary.
    
    ggplot2::geom_sf(
      data = atlas_outline,
      inherit.aes = FALSE,
      fill = NA,
      colour = "black",
      linewidth = 0.40
    ) +
    
    ggplot2::scale_fill_viridis_c(
      option = "viridis",
      direction = 1,
      begin = 0,
      end = 1,
      name = legend_title,
      guide = ggplot2::guide_colourbar(
        title.position = "top",
        title.hjust = 0.5,
        barheight = grid::unit(3.2, "cm"),
        barwidth = grid::unit(0.35, "cm"),
        ticks = TRUE,
        frame.colour = NA
      )
    ) +
    
    # Scale bar calculated in the map's
    # projected metric coordinate system.
    
    ggspatial::annotation_scale(
      location = "bl",
      width_hint = 0.18,
      unit_category = "metric",
      style = "bar",
      text_cex = 0.75,
      line_width = 0.6,
      pad_x = grid::unit(0.35, "cm"),
      pad_y = grid::unit(0.25, "cm")
    ) +
    
    ggplot2::coord_sf(
      crs = sf::st_crs(MAP_CRS),
      xlim = map_xlim,
      ylim = map_ylim,
      expand = FALSE,
      datum = NA
    ) +
    
    ggplot2::labs(
      x = NULL,
      y = NULL
    ) +
    
    ggplot2::theme_void(
      base_size = 13
    ) +
    
    ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      
      plot.subtitle = ggplot2::element_blank(),
      
      legend.position = "right",
      
      legend.title = ggplot2::element_text(
        size = 10.5,
        face = "bold",
        lineheight = 1.05
      ),
      
      legend.text = ggplot2::element_text(
        size = 10
      ),
      
      plot.margin = ggplot2::margin(
        5, 5, 5, 5
      ),
      
      panel.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      )
    )
}


# =============================================================================
# 12. SAVE MAP FUNCTION
# =============================================================================

save_map <- function(
    plot_object,
    filename,
    output_dir,
    width = 7,
    height = 5
) {
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
}


# =============================================================================
# 13. NEIGHBOUR-CELL MAPS (P2)
# =============================================================================

message("Creating neighbour-cell spatial maps...")

# A. Mean bird community dissimilarity.

p_map_neigh_bird <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_jaccard_birds",
  legend_title = "Mean bird\nJaccard"
)

# B. Mean CORINE dissimilarity.

p_map_neigh_corine <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_bc_corine",
  legend_title = "Mean CORINE\nBray-Curtis"
)

# C. Mean multispectral dissimilarity.

p_map_neigh_spectral <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_spectral_dissim",
  legend_title = "Mean Landsat\nBray-Curtis"
)


# =============================================================================
# 14. SAVE NEIGHBOUR-CELL MAPS
# =============================================================================

save_map(
  p_map_neigh_bird,
  "map_neighbour_bird_jaccard",
  dir_neighbour_maps
)

save_map(
  p_map_neigh_corine,
  "map_neighbour_corine_bc",
  dir_neighbour_maps
)

save_map(
  p_map_neigh_spectral,
  "map_neighbour_multispectral",
  dir_neighbour_maps
)


# =============================================================================
# 15. TEMPORAL MAPS (P1 VS P2)
# =============================================================================

message("Creating temporal turnover maps...")

# A. Temporal bird community turnover.

p_map_temp_bird <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_jaccard_birds",
  legend_title = "Bird temporal\nJaccard"
)

# B. Temporal CORINE composition change.

p_map_temp_corine <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_bc_corine",
  legend_title = "CORINE temporal\nBray-Curtis"
)

# C. Temporal Landsat composition change.

p_map_temp_spectral <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_spectral_dissim",
  legend_title = "Landsat temporal\nBray-Curtis"
)


# =============================================================================
# 16. SAVE TEMPORAL MAPS
# =============================================================================

save_map(
  p_map_temp_bird,
  "map_temporal_bird_jaccard",
  dir_temporal_maps
)

save_map(
  p_map_temp_corine,
  "map_temporal_corine_bc",
  dir_temporal_maps
)

save_map(
  p_map_temp_spectral,
  "map_temporal_multispectral",
  dir_temporal_maps
)


# =============================================================================
# 17. MULTIPANEL MAP FIGURES
# =============================================================================

# Assemble 3-panel figures using the same spatial extent
# and individual legends.
#
# Each individual map remains available separately.

message("Creating multipanel map figures...")

p_neighbour_maps_combined <- (
  p_map_neigh_bird +
    p_map_neigh_corine +
    p_map_neigh_spectral +
    patchwork::plot_layout(ncol = 3)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

p_temporal_maps_combined <- (
  p_map_temp_bird +
    p_map_temp_corine +
    p_map_temp_spectral +
    patchwork::plot_layout(ncol = 3)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

save_map(
  p_neighbour_maps_combined,
  "Fig_neighbour_spatial_maps",
  dir_multipanel,
  width = 17,
  height = 5.3
)

save_map(
  p_temporal_maps_combined,
  "Fig_temporal_turnover_maps",
  dir_multipanel,
  width = 17,
  height = 5.3
)


# =============================================================================
# 18. SAVE PLOT OBJECTS
# =============================================================================

map_objects <- list(
  neighbour_bird_map = p_map_neigh_bird,
  neighbour_corine_map = p_map_neigh_corine,
  neighbour_spectral_map = p_map_neigh_spectral,
  
  temporal_bird_map = p_map_temp_bird,
  temporal_corine_map = p_map_temp_corine,
  temporal_spectral_map = p_map_temp_spectral,
  
  neighbour_combined = p_neighbour_maps_combined,
  temporal_combined = p_temporal_maps_combined
)

saveRDS(
  map_objects,
  file.path(
    objects_dir,
    "analysis_map_objects_zenodo.rds"
  )
)


# =============================================================================
# 19. SAVE MAP METADATA
# =============================================================================

map_metadata <- list(
  atlas = "Zenodo 22958308",
  
  source_geopackage = grid_gpkg_path,
  source_layer = "grid2",
  
  original_id_column = original_id_column,
  
  n_grid_cells = nrow(grid_all),
  
  n_retained_cells = n_retained,
  n_excluded_cells = n_excluded,
  
  geographic_coverage_threshold = 0.80,
  
  map_crs = paste0("EPSG:", MAP_CRS),
  
  common_map_extent = list(
    xlim = map_xlim,
    ylim = map_ylim
  ),
  
  map_palette = "viridis",
  
  note = paste(
    "The black outline represents the complete",
    "Zenodo atlas-grid footprint rather than the",
    "exact national administrative boundary."
  )
)

saveRDS(
  map_metadata,
  file.path(
    objects_dir,
    "analysis_map_metadata_zenodo.rds"
  )
)


# =============================================================================
# 20. FINAL QUALITY CONTROL
# =============================================================================

stopifnot(
  nrow(grid_all) == EXPECTED_ALL_CELLS,
  
  sum(grid_all$retained_analysis) ==
    EXPECTED_RETAINED_CELLS,
  
  sum(!grid_all$retained_analysis) ==
    EXPECTED_EXCLUDED_CELLS,
  
  nrow(neighbour_map_data) == EXPECTED_ALL_CELLS,
  
  nrow(temporal_map_data) == EXPECTED_ALL_CELLS
)

message("==================================================")
message("ZENODO ANALYSIS MAPS COMPLETED")
message("==================================================")

message("Original grid cells: ", nrow(grid_all))
message("Retained analysis cells: ", n_retained)
message("Excluded cells: ", n_excluded)

message("Neighbour maps: ", dir_neighbour_maps)
message("Temporal maps: ", dir_temporal_maps)
message("Multipanel maps: ", dir_multipanel)

message("All six maps saved as PNG and PDF.")
message("Original figures remain unchanged.")
