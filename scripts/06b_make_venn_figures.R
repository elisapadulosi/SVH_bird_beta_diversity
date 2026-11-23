# =============================================================================
# 06b_make_venn_figures.R
#
# Create variance-partitioning Venn diagrams for:
# 1. Neighbour-cell spatial analysis
# 2. Pairwise spatial analysis (GDM)
# 3. Temporal turnover analysis
#
# Circle areas are schematic and are NOT proportional to explained variation.
# =============================================================================

source("scripts/00_setup.R")

library(ggplot2)
library(dplyr)
library(tibble)

# =============================================================================
# 1. OUTPUT DIRECTORY
# =============================================================================

dir_venn <- file.path(dir_figures, "variance_partitioning")

dir.create(
  dir_venn,
  recursive = TRUE,
  showWarnings = FALSE
)

# =============================================================================
# 2. COLOURS
# =============================================================================

col_corine <- "#3B528B"
col_spectral <- "#21918C"
col_distance <- "#FDE725"

# =============================================================================
# 3. HELPER FUNCTIONS
# =============================================================================

# Format percentages to one decimal place.

fmt <- function(x) {
  sprintf("%.1f%%", x)
}

# Create coordinates for a circle.

make_circle <- function(x0, y0, radius, group) {
  
  theta <- seq(0, 2 * pi, length.out = 400)
  
  data.frame(
    x = x0 + radius * cos(theta),
    y = y0 + radius * sin(theta),
    group = group
  )
}

# Retrieve one variance-partitioning component.

get_component <- function(tab, component_name) {
  
  value <- tab %>%
    filter(component == component_name) %>%
    pull(percent)
  
  if (length(value) != 1) {
    stop("Missing or duplicated component: ", component_name)
  }
  
  as.numeric(value)
}

# Add percentage labels.

add_value <- function(
    p, x, y, value,
    size = 5.2,
    colour = "black"
) {
  
  p +
    annotate(
      "text",
      x = x,
      y = y,
      label = fmt(value),
      size = size,
      colour = colour,
      fontface = "bold"
    )
}

# =============================================================================
# 4. TWO-PREDICTOR VENN
# =============================================================================

make_two_predictor_venn <- function(
    varpart,
    left_label,
    right_label
) {
  
  unique_left <- get_component(
    varpart, "Unique CORINE"
  )
  
  unique_right <- get_component(
    varpart, "Unique multispectral"
  )
  
  shared <- get_component(
    varpart, "Shared"
  )
  
  unexplained <- get_component(
    varpart, "Unexplained"
  )
  
  total_left <- unique_left + shared
  total_right <- unique_right + shared
  
  circle_left <- make_circle(
    x0 = -0.65,
    y0 = 0,
    radius = 1.12,
    group = "CORINE"
  )
  
  circle_right <- make_circle(
    x0 = 0.65,
    y0 = 0,
    radius = 1.12,
    group = "Multispectral"
  )
  
  p <- ggplot() +
    
    geom_polygon(
      data = circle_left,
      aes(x, y),
      fill = col_corine,
      colour = col_corine,
      alpha = 0.38,
      linewidth = 1.1
    ) +
    
    geom_polygon(
      data = circle_right,
      aes(x, y),
      fill = col_spectral,
      colour = col_spectral,
      alpha = 0.38,
      linewidth = 1.1
    ) +
    
    annotate(
      "text",
      x = -1.12,
      y = 0.38,
      label = left_label,
      size = 4.2,
      lineheight = 0.95
    ) +
    
    annotate(
      "text",
      x = 1.12,
      y = 0.38,
      label = right_label,
      size = 4.2,
      lineheight = 0.95
    ) +
    
    annotate(
      "text",
      x = 0,
      y = 0.45,
      label = "Shared",
      size = 4.3,
      fontface = "bold"
    )
  
  p <- add_value(p, -1.12, -0.12, unique_left)
  p <- add_value(p, 1.12, -0.12, unique_right)
  p <- add_value(p, 0, 0.02, shared)
  
  p <- p +
    
    annotate(
      "text",
      x = -1.65,
      y = 1.35,
      label = paste0("Total = ", fmt(total_left)),
      colour = col_corine,
      fontface = "bold",
      size = 4.7,
      hjust = 0
    ) +
    
    annotate(
      "text",
      x = 1.65,
      y = 1.35,
      label = paste0("Total = ", fmt(total_right)),
      colour = col_spectral,
      fontface = "bold",
      size = 4.7,
      hjust = 1
    ) +
    
    annotate(
      "text",
      x = 0,
      y = -1.50,
      label = paste0("Unexplained: ", fmt(unexplained)),
      fontface = "bold",
      size = 5.2
    ) +
    
    coord_equal(
      xlim = c(-2.3, 2.3),
      ylim = c(-1.8, 1.7),
      clip = "off"
    ) +
    
    theme_void(base_size = 14) +
    
    theme(
      plot.margin = margin(10, 20, 10, 20)
    )
  
  return(p)
}

# =============================================================================
# 5. THREE-PREDICTOR VENN
# =============================================================================

# Extract deviance explained from a fitted GDM.
# gdm$explained is reported as a percentage.

get_gdm_fraction <- function(model) {
  
  value <- as.numeric(model$explained)
  
  if (length(value) != 1 || !is.finite(value)) {
    stop("Invalid GDM deviance-explained value.")
  }
  
  value / 100
}

make_three_predictor_venn <- function(gdm_models) {
  
  # ---------------------------------------------------------------------------
  # 5.1 Extract explained deviance from the seven GDM models
  # ---------------------------------------------------------------------------
  
  required_models <- c(
    "distance",
    "corine",
    "spectral",
    "distance_corine",
    "distance_spectral",
    "corine_spectral",
    "full"
  )
  
  if (!all(required_models %in% names(gdm_models))) {
    stop(
      "Missing GDM models: ",
      paste(
        setdiff(required_models, names(gdm_models)),
        collapse = ", "
      )
    )
  }
  
  A <- get_gdm_fraction(gdm_models$distance)
  B <- get_gdm_fraction(gdm_models$corine)
  C <- get_gdm_fraction(gdm_models$spectral)
  
  AB <- get_gdm_fraction(gdm_models$distance_corine)
  AC <- get_gdm_fraction(gdm_models$distance_spectral)
  BC <- get_gdm_fraction(gdm_models$corine_spectral)
  
  ABC <- get_gdm_fraction(gdm_models$full)
  
  # ---------------------------------------------------------------------------
  # 5.2 Calculate the seven Venn fractions
  # ---------------------------------------------------------------------------
  
  # Unique contributions
  
  unique_distance <- ABC - BC
  unique_corine <- ABC - AC
  unique_spectral <- ABC - AB
  
  # Pairwise shared contributions (excluding the three-way overlap)
  
  shared_distance_corine <- AC + BC - C - ABC
  
  shared_distance_spectral <- AB + BC - B - ABC
  
  shared_corine_spectral <- AB + AC - A - ABC
  
  # Shared among all three predictors
  
  shared_all <- A + B + C - AB - AC - BC + ABC
  
  unexplained <- 1 - ABC
  
  # Convert to percentages
  
  values <- 100 * c(
    unique_distance = unique_distance,
    unique_corine = unique_corine,
    unique_spectral = unique_spectral,
    shared_distance_corine = shared_distance_corine,
    shared_distance_spectral = shared_distance_spectral,
    shared_corine_spectral = shared_corine_spectral,
    shared_all = shared_all,
    unexplained = unexplained,
    total_distance = A,
    total_corine = B,
    total_spectral = C
  )
  
  # Check that the seven fractions sum to the full model.
  
  seven_fractions <- sum(
    values[c(
      "unique_distance",
      "unique_corine",
      "unique_spectral",
      "shared_distance_corine",
      "shared_distance_spectral",
      "shared_corine_spectral",
      "shared_all"
    )]
  )
  
  if (
    !isTRUE(
      all.equal(
        seven_fractions,
        ABC * 100,
        tolerance = 1e-6
      )
    )
  ) {
    stop("Venn fractions do not sum to full-model deviance explained.")
  }
  
  # Print the underlying fractions
  
  print(round(values, 3))
  
  if (any(values[1:7] < -0.05)) {
    warning(
      "Some variance-partitioning fractions are negative. ",
      "These cannot be represented literally by Venn areas."
    )
  }
  
  # ---------------------------------------------------------------------------
  # 5.3 Create circles
  # ---------------------------------------------------------------------------
  
  circle_distance <- make_circle(
    0, 0.85, 1.12, "Distance"
  )
  
  circle_corine <- make_circle(
    -0.72, 0, 1.12, "CORINE"
  )
  
  circle_spectral <- make_circle(
    0.72, 0, 1.12, "Multispectral"
  )
  
  # ---------------------------------------------------------------------------
  # 5.4 Build figure
  # ---------------------------------------------------------------------------
  
  p <- ggplot() +
    
    geom_polygon(
      data = circle_corine,
      aes(x, y),
      fill = col_corine,
      colour = col_corine,
      alpha = 0.38,
      linewidth = 1.1
    ) +
    
    geom_polygon(
      data = circle_spectral,
      aes(x, y),
      fill = col_spectral,
      colour = col_spectral,
      alpha = 0.38,
      linewidth = 1.1
    ) +
    
    geom_polygon(
      data = circle_distance,
      aes(x, y),
      fill = col_distance,
      colour = "#D9B900",
      alpha = 0.38,
      linewidth = 1.1
    ) +
    
    # Unique regions
    
    annotate(
      "text",
      x = 0,
      y = 1.50,
      label = "Distance\nalone",
      size = 4.1,
      lineheight = 0.95
    ) +
    
    annotate(
      "text",
      x = -1.30,
      y = -0.35,
      label = "CORINE\nalone",
      size = 4.1,
      lineheight = 0.95
    ) +
    
    annotate(
      "text",
      x = 1.30,
      y = -0.35,
      label = "Multispectral\nalone",
      size = 4.1,
      lineheight = 0.95
    ) +
    
    # Shared region labels
    
    annotate(
      "text",
      x = -0.77,
      y = 0.80,
      label = "Distance +\nCORINE",
      size = 3.5,
      lineheight = 0.92
    ) +
    
    annotate(
      "text",
      x = 0.77,
      y = 0.80,
      label = "Distance +\nmultispectral",
      size = 3.5,
      lineheight = 0.92
    ) +
    
    annotate(
      "text",
      x = 0,
      y = -0.45,
      label = "CORINE +\nmultispectral",
      size = 3.5,
      lineheight = 0.92
    ) +
    
    annotate(
      "text",
      x = 0,
      y = 0.37,
      label = "All shared",
      size = 3.8,
      fontface = "bold"
    )
  
  # ---------------------------------------------------------------------------
  # 5.5 Add percentages
  # ---------------------------------------------------------------------------
  
  p <- add_value(
    p, 0, 1.17,
    values["unique_distance"],
    size = 4.7
  )
  
  p <- add_value(
    p, -1.30, -0.70,
    values["unique_corine"],
    size = 4.7
  )
  
  p <- add_value(
    p, 1.30, -0.70,
    values["unique_spectral"],
    size = 4.7
  )
  
  p <- add_value(
    p, -0.77, 0.49,
    values["shared_distance_corine"],
    size = 4.1
  )
  
  p <- add_value(
    p, 0.77, 0.49,
    values["shared_distance_spectral"],
    size = 4.1
  )
  
  p <- add_value(
    p, 0, -0.82,
    values["shared_corine_spectral"],
    size = 4.5
  )
  
  p <- add_value(
    p, 0, 0.08,
    values["shared_all"],
    size = 4.5
  )
  
  # ---------------------------------------------------------------------------
  # 5.6 Totals and unexplained percentage
  # ---------------------------------------------------------------------------
  
  p <- p +
    
    annotate(
      "text",
      x = 0,
      y = 2.15,
      label = paste0(
        "Total = ",
        fmt(values["total_distance"])
      ),
      fontface = "bold",
      colour = "#BA9900",
      size = 4.8
    ) +
    
    annotate(
      "text",
      x = -2.05,
      y = -1.05,
      label = paste0(
        "Total = ",
        fmt(values["total_corine"])
      ),
      fontface = "bold",
      colour = col_corine,
      size = 4.8
    ) +
    
    annotate(
      "text",
      x = 2.05,
      y = -1.05,
      label = paste0(
        "Total = ",
        fmt(values["total_spectral"])
      ),
      fontface = "bold",
      colour = col_spectral,
      size = 4.8
    ) +
    
    annotate(
      "text",
      x = 0,
      y = -1.55,
      label = paste0(
        "Unexplained: ",
        fmt(values["unexplained"])
      ),
      fontface = "bold",
      size = 5.2
    ) +
    
    coord_equal(
      xlim = c(-2.45, 2.45),
      ylim = c(-1.85, 2.40),
      clip = "off"
    ) +
    
    theme_void(base_size = 14) +
    
    theme(
      plot.margin = margin(10, 20, 10, 20)
    )
  
  return(p)
}

# =============================================================================
# 6. LOAD SAVED ANALYSIS RESULTS
# =============================================================================

neighbour_varpart <- readRDS(
  file.path(
    dir_output,
    "variance_partitioning",
    "neighbour_variance_partitioning_P2.rds"
  )
)

temporal_varpart <- readRDS(
  file.path(
    dir_output,
    "variance_partitioning",
    "temporal_variance_partitioning_P1_P2.rds"
  )
)

gdm_models <- readRDS(
  file.path(
    dir_output,
    "models",
    "pairwise_gdm_models_P2.rds"
  )
)

# =============================================================================
# 7. CREATE NEIGHBOUR VENN
# =============================================================================

p_neighbour_venn <- make_two_predictor_venn(
  varpart = neighbour_varpart,
  left_label = "CORINE\nalone",
  right_label = "Multispectral\nalone"
)

# =============================================================================
# 8. CREATE PAIRWISE VENN
# =============================================================================

p_pairwise_venn <- make_three_predictor_venn(
  gdm_models = gdm_models
)

# =============================================================================
# 9. CREATE TEMPORAL VENN
# =============================================================================

p_temporal_venn <- make_two_predictor_venn(
  varpart = temporal_varpart,
  left_label = "CORINE\nalone",
  right_label = "Multispectral\nalone"
)

# =============================================================================
# 10. SAVE FIGURES
# =============================================================================

save_venn <- function(plot, filename, width = 7, height = 5.5) {
  
  ggsave(
    filename = file.path(
      dir_venn,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      dir_venn,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}

save_venn(
  p_neighbour_venn,
  "venn_neighbour",
  width = 7,
  height = 5.3
)

save_venn(
  p_pairwise_venn,
  "venn_pairwise",
  width = 8,
  height = 6.5
)

save_venn(
  p_temporal_venn,
  "venn_temporal",
  width = 7,
  height = 5.3
)

# =============================================================================
# 11. SAVE PLOT OBJECTS
# =============================================================================

saveRDS(
  list(
    neighbour_varpart = p_neighbour_venn,
    pairwise_varpart = p_pairwise_venn,
    temporal_varpart = p_temporal_venn
  ),
  file.path(
    dir_output,
    "analysis_venn_objects.rds"
  )
)

message("All three Venn diagrams saved successfully.")