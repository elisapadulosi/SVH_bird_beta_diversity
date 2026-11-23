# =============================================================================
# 07_make_analysis_maps.R
#
# Create final spatial maps for:
# 1. Neighbour-cell analysis (P2: 2014-2017)
# 2. Temporal turnover analysis (P1 vs P2)
#
# MAP DESIGN
# - 557 retained cells coloured with viridis
# - 114 excluded cells shown in grey
# - Dark outlines around excluded cells
# - Black outer atlas-grid boundary
# - Geographic scale bar
# - No internal titles
# - Individual legends
# - Common geographic extent
#
# Projection:
# EPSG:4326 for visualisation only.
# Statistical analyses are not affected.
# =============================================================================


# =============================================================================
# 1. SETUP
# =============================================================================

source("scripts/00_setup.R")

library(sf)
library(dplyr)
library(ggplot2)
library(viridis)
library(ggspatial)
library(grid)


# =============================================================================
# 2. OUTPUT DIRECTORIES
# =============================================================================

dir_neighbour_maps <- file.path(
  dir_figures,
  "spatial_neighbour"
)

dir_temporal_maps <- file.path(
  dir_figures,
  "temporal_turnover"
)

dir.create(
  dir_neighbour_maps,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dir_temporal_maps,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 3. LOAD ORIGINAL ATLAS GRID
# =============================================================================

# Load the original 10 x 10 km atlas grid.
# This includes the cells later excluded by the 80% geographic coverage filter

grid_all <- sf::st_read(
  "raw_data/grid/all_scales_atlas.gpkg",
  layer = "all_scales_atlas_5",
  quiet = TRUE
)

# Keep the 10 x 10 km atlas scale.
# Transform to EPSG:4326 for map visualisation.

grid_all <- grid_all %>%
  dplyr::filter(scalingID == 1) %>%
  dplyr::mutate(
    siteID = trimws(as.character(siteID))
  ) %>%
  sf::st_transform(4326)

# Check number of cells

message(
  "Original atlas grid cells: ",
  nrow(grid_all)
)

if (nrow(grid_all) != 671) {
  stop(
    "Expected 671 original atlas cells, found ",
    nrow(grid_all)
  )
}

# Check for duplicated IDs

if (anyDuplicated(grid_all$siteID) > 0) {
  stop("Duplicated siteID values in original atlas grid.")
}


# =============================================================================
# 4. LOAD MODEL DATA
# =============================================================================

neighbour_data <- readRDS(
  file.path(
    dir_model_data,
    "neighbour_model_df_P2.rds"
  )
)

temporal_data <- readRDS(
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  )
)

# Standardise site IDs

neighbour_data <- neighbour_data %>%
  dplyr::mutate(
    siteID = trimws(as.character(siteID))
  )

temporal_data <- temporal_data %>%
  dplyr::mutate(
    siteID = trimws(as.character(siteID))
  )

# Check duplicated IDs

if (anyDuplicated(neighbour_data$siteID) > 0) {
  stop("Duplicated siteID values in neighbour data.")
}

if (anyDuplicated(temporal_data$siteID) > 0) {
  stop("Duplicated siteID values in temporal data.")
}


# =============================================================================
# 5. VERIFY SITE ID MATCHING
# =============================================================================

missing_neighbour_ids <- setdiff(
  neighbour_data$siteID,
  grid_all$siteID
)

missing_temporal_ids <- setdiff(
  temporal_data$siteID,
  grid_all$siteID
)

if (length(missing_neighbour_ids) > 0) {
  stop(
    "Neighbour siteIDs not found in original grid: ",
    paste(head(missing_neighbour_ids, 10), collapse = ", ")
  )
}

if (length(missing_temporal_ids) > 0) {
  stop(
    "Temporal siteIDs not found in original grid: ",
    paste(head(missing_temporal_ids, 10), collapse = ", ")
  )
}


# =============================================================================
# 6. JOIN MODEL RESULTS TO ORIGINAL GRID
# =============================================================================

# All 671 grid cells are shown in the map data.
# Cells excluded from the analyses have NA values.

neighbour_map_data <- grid_all %>%
  dplyr::left_join(
    neighbour_data %>%
      dplyr::select(
        siteID,
        mean_jaccard_birds,
        mean_bc_corine,
        mean_spectral_dissim
      ),
    by = "siteID"
  )

temporal_map_data <- grid_all %>%
  dplyr::left_join(
    temporal_data %>%
      dplyr::select(
        siteID,
        temporal_jaccard_birds,
        temporal_bc_corine,
        temporal_spectral_dissim
      ),
    by = "siteID"
  )


# =============================================================================
# 7. CHECK RETAINED AND EXCLUDED CELLS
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

neighbour_counts <- colSums(
  !is.na(
    sf::st_drop_geometry(neighbour_map_data)[
      neighbour_variables
    ]
  )
)

temporal_counts <- colSums(
  !is.na(
    sf::st_drop_geometry(temporal_map_data)[
      temporal_variables
    ]
  )
)

print(neighbour_counts)
print(temporal_counts)

# Every mapped variable must contain exactly 557 valid cells.

if (!all(neighbour_counts == 557)) {
  stop("Not all neighbour variables contain 557 valid cells.")
}

if (!all(temporal_counts == 557)) {
  stop("Not all temporal variables contain 557 valid cells.")
}

message("Coloured cells: 557")
message("Excluded grey cells: 114")


# =============================================================================
# 8. CREATE OUTER ATLAS GRID BOUNDARY
# =============================================================================

# Validate geometries before combining them.

grid_all <- sf::st_make_valid(grid_all)

# Create an outline around the complete atlas grid.
# This is the atlas-grid outline, not the exact national border.

atlas_outline <- sf::st_sf(
  geometry = sf::st_boundary(
    sf::st_union(
      sf::st_geometry(grid_all)
    )
  )
)


# =============================================================================
# 9. COMMON GEOGRAPHIC EXTENT
# =============================================================================

map_bbox <- sf::st_bbox(grid_all)

# Add a little space around the grid.
# This also provides room for the scale bar.

x_padding <- as.numeric(
  (map_bbox["xmax"] - map_bbox["xmin"]) * 0.035
)

y_padding <- as.numeric(
  (map_bbox["ymax"] - map_bbox["ymin"]) * 0.07
)

x_limits <- c(
  as.numeric(map_bbox["xmin"]) - x_padding,
  as.numeric(map_bbox["xmax"]) + x_padding
)

y_limits <- c(
  as.numeric(map_bbox["ymin"]) - y_padding,
  as.numeric(map_bbox["ymax"]) + y_padding
)


# =============================================================================
# 10. MAP FUNCTION
# =============================================================================

make_grid_map <- function(
    data,
    fill_var,
    legend_title
) {
  
  # Separate analysed and excluded cells.
  # This allows different border styles.
  
  data_excluded <- data %>%
    dplyr::filter(
      is.na(.data[[fill_var]])
    )
  
  data_retained <- data %>%
    dplyr::filter(
      !is.na(.data[[fill_var]])
    )
  
  # Check numbers before plotting
  
  if (nrow(data_retained) != 557) {
    stop(
      "Incorrect number of coloured cells for ",
      fill_var
    )
  }
  
  if (nrow(data_excluded) != 114) {
    stop(
      "Incorrect number of excluded cells for ",
      fill_var
    )
  }
  
  # ---------------------------------------------------------------------------
  # Create map
  # ---------------------------------------------------------------------------
  
  ggplot() +
    
    # -------------------------------------------------------------------------
  # Excluded cells: grey with dark outlines
  # -------------------------------------------------------------------------
  
  geom_sf(
    data = data_excluded,
    fill = "grey85",
    colour = "grey30",
    linewidth = 0.12
  ) +
    
    # -------------------------------------------------------------------------
  # Retained cells: viridis colours
  # -------------------------------------------------------------------------
  
  geom_sf(
    data = data_retained,
    aes(
      fill = .data[[fill_var]]
    ),
    colour = NA,
    linewidth = 0
  ) +
    
    # -------------------------------------------------------------------------
  # Outer atlas-grid boundary
  # -------------------------------------------------------------------------
  
  geom_sf(
    data = atlas_outline,
    inherit.aes = FALSE,
    fill = NA,
    colour = "black",
    linewidth = 0.35
  ) +
    
    # -------------------------------------------------------------------------
  # Viridis colour scale
  # Low values = purple / blue
  # High values = yellow
  # -------------------------------------------------------------------------
  
  scale_fill_viridis_c(
    option = "viridis",
    direction = 1,
    begin = 0,
    end = 1,
    na.value = "grey85",
    
    guide = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      
      barheight = unit(3.2, "cm"),
      barwidth = unit(0.35, "cm"),
      
      ticks = TRUE,
      frame.colour = NA
    )
  ) +
    
    # -------------------------------------------------------------------------
  # Geographic scale bar
  # -------------------------------------------------------------------------
  
  ggspatial::annotation_scale(
    location = "bl",
    width_hint = 0.18,
    unit_category = "metric",
    style = "bar",
    text_cex = 0.75,
    line_width = 0.6,
    pad_x = unit(0.35, "cm"),
    pad_y = unit(0.25, "cm")
  ) +
    
    # -------------------------------------------------------------------------
  # Map coordinates
  # -------------------------------------------------------------------------
  
  coord_sf(
    crs = sf::st_crs(4326),
    xlim = x_limits,
    ylim = y_limits,
    expand = FALSE,
    datum = NA
  ) +
    
    labs(
      x = NULL,
      y = NULL,
      fill = legend_title
    ) +
    
    # -------------------------------------------------------------------------
  # Theme
  # -------------------------------------------------------------------------
  
  theme_void(
    base_size = 14
  ) +
    
    theme(
      plot.title = element_blank(),
      
      legend.position = "right",
      
      legend.title = element_text(
        size = 12,
        face = "bold",
        lineheight = 1.0
      ),
      
      legend.text = element_text(
        size = 11
      ),
      
      legend.margin = margin(
        0, 0, 0, 3
      ),
      
      plot.margin = margin(
        5, 5, 5, 5
      ),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      )
    )
}


# =============================================================================
# 11. NEIGHBOUR-CELL MAPS
# =============================================================================

# (a) Mean bird Jaccard dissimilarity

p_map_neigh_bird <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_jaccard_birds",
  legend_title = "Mean bird\nJaccard"
)

# (b) Mean CORINE Bray-Curtis dissimilarity

p_map_neigh_corine <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_bc_corine",
  legend_title = "Mean CORINE\nBray-Curtis"
)

# (c) Mean multispectral dissimilarity

p_map_neigh_spectral <- make_grid_map(
  data = neighbour_map_data,
  fill_var = "mean_spectral_dissim",
  legend_title = "Mean multispectral\ndissimilarity"
)


# =============================================================================
# 12. TEMPORAL MAPS
# =============================================================================

# (a) Bird temporal turnover

p_map_temp_bird <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_jaccard_birds",
  legend_title = "Bird temporal\nJaccard"
)

# (b) CORINE temporal dissimilarity

p_map_temp_corine <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_bc_corine",
  legend_title = "CORINE temporal\nBray-Curtis"
)

# (c) Multispectral temporal dissimilarity

p_map_temp_spectral <- make_grid_map(
  data = temporal_map_data,
  fill_var = "temporal_spectral_dissim",
  legend_title = "Multispectral temporal\ndissimilarity"
)


# =============================================================================
# 13. SAVE MAP FUNCTION
# =============================================================================

save_map <- function(
    plot_object,
    filename,
    output_dir
) {
  
  # PNG
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".png")
    ),
    plot = plot_object,
    width = 7,
    height = 5,
    dpi = 300,
    bg = "white"
  )
  
  # PDF
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot_object,
    width = 7,
    height = 5,
    bg = "white"
  )
}


# =============================================================================
# 14. SAVE NEIGHBOUR MAPS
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
# 15. SAVE TEMPORAL MAPS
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
# 16. SAVE PLOT OBJECTS FOR MULTIPANEL
# =============================================================================

map_objects <- list(
  
  neighbour_bird_map = p_map_neigh_bird,
  
  neighbour_corine_map = p_map_neigh_corine,
  
  neighbour_spectral_map = p_map_neigh_spectral,
  
  temporal_bird_map = p_map_temp_bird,
  
  temporal_corine_map = p_map_temp_corine,
  
  temporal_spectral_map = p_map_temp_spectral
  
)

saveRDS(
  map_objects,
  file.path(
    dir_output,
    "analysis_map_objects.rds"
  )
)

message("All six maps saved successfully.")