
# =============================================================================
# run_all_zenodo.R
#
# Project: Spectral Variation Hypothesis and bird beta diversity
# Dataset: Czech breeding bird atlas, Zenodo record 22958308
#
# Purpose:
# Run the updated Zenodo analysis and publication figure workflow.
#
# MODES:
#   "figures" - Recreate figures from existing analysis results
#   "full"    - Prepare data, rerun models and recreate figures
#
# IMPORTANT:
# - Run from the SVH_beta_diversity project root.
# - Complete the Google Earth Engine workflow separately.
# - The full mode overwrites existing Zenodo outputs.
# - The old analysis scripts are not called.
#
# Run:
#   source("scripts/run_all_zenodo.R")
# =============================================================================


# =============================================================================
# 1. SETTINGS
# =============================================================================

# Choose "figures" or "full".
# Figures is the safer default.

RUN_MODE <- "figures"

# Optional additional GDM robustness and validation scripts.
# These are not required to fit the final GDM.

RUN_EXTRA_GDM_CHECKS <- FALSE

# Optional temporal MEM sensitivity analysis.
# Not part of the final SEM inference.

RUN_MEM_SENSITIVITY <- FALSE


# =============================================================================
# 2. CHECK PROJECT ROOT
# =============================================================================

if (
  !file.exists("SVH_beta_diversity.Rproj") ||
  !file.exists("scripts/00_setup.R")
) {
  stop(
    "Project root not found. ",
    "Open SVH_beta_diversity.Rproj first."
  )
}

if (
  length(RUN_MODE) != 1L ||
  is.na(RUN_MODE) ||
  !(RUN_MODE %in% c("figures", "full"))
) {
  stop("RUN_MODE must be 'figures' or 'full'.")
}


# =============================================================================
# 3. LOAD SETUP
# =============================================================================

source("scripts/00_setup.R")

message("==============================================")
message("SVH BETA DIVERSITY - ZENODO WORKFLOW")
message("==============================================")
message("Mode: ", RUN_MODE)


# =============================================================================
# 4. DEFINE WORKFLOW
# =============================================================================

# Main data preparation.

data_scripts <- c(
  "scripts/01_check_inputs.R",
  "scripts/02_prepare_processed_data.R",
  "scripts/02_prepare_spectral_data.R"
)

# Main spatial analysis.

spatial_scripts <- c(
  "scripts/03_spatial_neighbour_analysis.R",
  "scripts/04_spatial_pairwise_analysis.R"
)

# Additional, optional GDM checks.

extra_gdm_scripts <- c(
  "scripts/04B_gdm_robustness.R",
  "scripts/04C_gdm_spatial_validation.R"
)

# Final GDM robustness and model.

final_gdm_scripts <- c(
  "scripts/04D_gdm_final_robustness.R",
  "scripts/04E_gdm_final_model.R"
)

# Main temporal analysis.

temporal_initial_scripts <- c(
  "scripts/05_temporal_turnover_analysis.R",
  "scripts/06_temporal_spatial_residual_diagnostics.R"
)

# Optional spatial filtering.

mem_script <- "scripts/06B_temporal_spatial_filtering.R"

# Final temporal spatial model.

sem_script <- "scripts/06C_temporal_spatial_error_model.R"

# Publication figures.
# The order is important:
#
# 07C uses plot objects from 07A and 07B.
# 07E uses plot objects from 07D.

figure_scripts <- c(
  "scripts/07A_make_analysis_figures_zenodo.R",
  "scripts/07B_make_analysis_maps_zenodo.R",
  "scripts/07C_make_final_multipanel_zenodo.R",
  "scripts/07D_make_gdm_sem_figures_zenodo.R",
  "scripts/07E_make_supplementary_figures_zenodo.R"
)


# =============================================================================
# 5. BUILD SCRIPT LIST
# =============================================================================

scripts_to_run <- character(0)

if (RUN_MODE == "full") {
  
  scripts_to_run <- c(
    scripts_to_run,
    data_scripts,
    spatial_scripts
  )
  
  if (RUN_EXTRA_GDM_CHECKS) {
    scripts_to_run <- c(
      scripts_to_run,
      extra_gdm_scripts
    )
  }
  
  scripts_to_run <- c(
    scripts_to_run,
    final_gdm_scripts,
    temporal_initial_scripts
  )
  
  if (RUN_MEM_SENSITIVITY) {
    scripts_to_run <- c(
      scripts_to_run,
      mem_script
    )
  }
  
  scripts_to_run <- c(
    scripts_to_run,
    sem_script
  )
}

scripts_to_run <- c(
  scripts_to_run,
  figure_scripts
)


# =============================================================================
# 6. PREFLIGHT: CHECK SCRIPTS
# =============================================================================

missing_scripts <- scripts_to_run[
  !file.exists(scripts_to_run)
]

if (length(missing_scripts) > 0L) {
  
  stop(
    "Missing workflow scripts:\n",
    paste(missing_scripts, collapse = "\n")
  )
}

message(
  "Scripts scheduled: ",
  length(scripts_to_run)
)


# =============================================================================
# 7. PREFLIGHT: CHECK EXISTING MODEL RESULTS
# =============================================================================

# In figures mode, statistical outputs must already exist.
# In full mode, they will be generated by the analysis scripts.

required_model_results <- c(
  
  file.path(
    dir_grid_processed,
    "grid_10km.rds"
  ),
  
  file.path(
    dir_model_data,
    "neighbour_model_df_P2.rds"
  ),
  
  file.path(
    dir_model_data,
    "pairwise_df_P2.rds"
  ),
  
  file.path(
    dir_model_data,
    "temporal_model_df_P1_P2.rds"
  ),
  
  file.path(
    dir_tables,
    "gdm_final",
    "final_gdm_varpart_P2.csv"
  )
)

if (RUN_MODE == "figures") {
  
  missing_results <- required_model_results[
    !file.exists(required_model_results)
  ]
  
  if (length(missing_results) > 0L) {
    
    stop(
      "Missing analysis results:\n",
      paste(missing_results, collapse = "\n"),
      "\nRun the corresponding analysis scripts first."
    )
  }
}


# =============================================================================
# 8. INPUT CHECK FOR FULL WORKFLOW
# =============================================================================

if (RUN_MODE == "full") {
  
  if (!file.exists(spectral_composition_path)) {
    
    stop(
      "Missing Landsat composition CSV:\n",
      spectral_composition_path,
      "\nComplete the Google Earth Engine ",
      "workflow before running full mode."
    )
  }
  
  message(
    "WARNING: Full mode will overwrite existing ",
    "Zenodo processed data, models and figures."
  )
}


# =============================================================================
# 9. EXECUTION HELPER
# =============================================================================

run_script <- function(script_path, step_number, total_steps) {
  
  message("")
  message("==============================================")
  
  message(
    "STEP ",
    step_number,
    "/",
    total_steps,
    ": ",
    basename(script_path)
  )
  
  message("==============================================")
  
  start_time <- Sys.time()
  
  # Existing project scripts use source() and
  # project-level objects. Keep the same execution
  # behaviour as in the original RStudio workflow.
  
  source(
    script_path,
    local = FALSE,
    chdir = FALSE
  )
  
  elapsed_minutes <- as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "mins"
    )
  )
  
  message(
    "Completed: ",
    basename(script_path),
    " (",
    round(elapsed_minutes, 2),
    " min)"
  )
  
  invisible(TRUE)
}


# =============================================================================
# 10. RUN WORKFLOW
# =============================================================================

workflow_start <- Sys.time()

for (step in seq_along(scripts_to_run)) {
  
  run_script(
    script_path = scripts_to_run[[step]],
    step_number = step,
    total_steps = length(scripts_to_run)
  )
}


# =============================================================================
# 11. CHECK MODEL OUTPUTS
# =============================================================================

# Check the core model results in full mode.
# In figures mode these were checked before execution.

missing_model_results <- required_model_results[
  !file.exists(required_model_results)
]

if (length(missing_model_results) > 0L) {
  
  stop(
    "Missing core analysis outputs:\n",
    paste(
      missing_model_results,
      collapse = "\n"
    )
  )
}


# =============================================================================
# 12. CHECK FIGURE OBJECTS
# =============================================================================

# These objects are saved by the publication
# figure scripts and reused by later steps.

required_figure_objects <- c(
  
  file.path(
    dir_output,
    "publication_07A",
    "analysis_plot_objects_zenodo.rds"
  ),
  
  file.path(
    dir_output,
    "publication_07B",
    "analysis_map_objects_zenodo.rds"
  ),
  
  file.path(
    dir_output,
    "publication_07C",
    "multipanel_plot_objects_zenodo.rds"
  ),
  
  file.path(
    dir_output,
    "publication_07D",
    "gdm_sem_figure_objects_zenodo.rds"
  )
)

missing_figure_objects <- required_figure_objects[
  !file.exists(required_figure_objects)
]

if (length(missing_figure_objects) > 0L) {
  
  stop(
    "Missing publication figure objects:\n",
    paste(
      missing_figure_objects,
      collapse = "\n"
    )
  )
}


# =============================================================================
# 13. COMPLETION
# =============================================================================

elapsed_total <- as.numeric(
  difftime(
    Sys.time(),
    workflow_start,
    units = "mins"
  )
)

message("")
message("==============================================")
message("ZENODO WORKFLOW COMPLETED")
message("==============================================")

message("Mode: ", RUN_MODE)

message(
  "Scripts executed: ",
  length(scripts_to_run)
)

message(
  "Elapsed time (minutes): ",
  round(elapsed_total, 2)
)

message("Core model files are present.")
message("Publication figure objects are present.")

if (RUN_MODE == "figures") {
  message("Statistical models were not refitted.")
} else {
  message("Full R analysis pipeline executed.")
}

message(
  "Outputs are stored in Zenodo-specific directories."
)
