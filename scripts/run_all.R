# =============================================================================
# run_all.R
#
# This script runs all analyses in the required order.
# =============================================================================


# =============================================================================
# 0. CHECK PROJECT DIRECTORY
# =============================================================================

if (!file.exists("scripts/00_setup.R")) {
  stop(
    "Wrong working directory. ",
    "Open the SVH_beta_diversity project first."
  )
}


# =============================================================================
# 1. SETTINGS
# =============================================================================

# Set FALSE to skip the computationally intensive sensitivity analyses.
RUN_SENSITIVITY <- TRUE


# =============================================================================
# 2. SETUP AND INPUT CHECKS
# =============================================================================

message("STEP 1: Project setup")

source("scripts/00_setup.R")

message("STEP 2: Checking input data")

source("scripts/01_check_inputs.R")


# =============================================================================
# 3. PREPARE DATA
# =============================================================================

message("STEP 3: Preparing bird and CORINE data")

source("scripts/02_prepare_processed_data.R")

message("STEP 4: Preparing multispectral composition")

source("scripts/02_prepare_spectral_data.R")


# =============================================================================
# 4. MAIN ANALYSES
# =============================================================================

message("STEP 5: Neighbour-cell spatial analysis")

source("scripts/03_spatial_neighbour_analysis.R")


message("STEP 6: Pairwise spatial analysis")

source("scripts/04_spatial_pairwise_analysis.R")


message("STEP 7: Temporal turnover analysis")

source("scripts/05_temporal_turnover_analysis.R")


# =============================================================================
# 5. FIGURES
# =============================================================================

message("STEP 8: Creating analysis figures")

source("scripts/06_make_analysis_figures.R")


message("STEP 9: Creating Venn diagrams")

source("scripts/06b_make_venn_figures.R")


message("STEP 10: Creating maps")

source("scripts/07_make_analysis_maps.R")


# =============================================================================
# 6. SENSITIVITY ANALYSES
# =============================================================================

if (RUN_SENSITIVITY) {
  
  message("STEP 11: Running sensitivity analyses")
  
  source("scripts/08_sensitivity_analyses.R")
  
} else {
  
  message("STEP 11: Sensitivity analyses skipped")
  
}


# =============================================================================
# 7. FINAL MULTIPANEL FIGURES
# =============================================================================

message("STEP 12: Creating final multipanel figures")

source("scripts/09_make_final_multipanel_figures.R")


# =============================================================================
# 8. COMPLETION
# =============================================================================

message("===================================================")
message("ALL ANALYSES COMPLETED SUCCESSFULLY")
message("===================================================")