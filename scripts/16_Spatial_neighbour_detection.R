################
# dependencies #
################
library(dplyr)
library(SpatialExperiment)
library(imcRtools)

source("./Scripts/06_Variables.R")  # Ensure all *_col color vectors are defined here

load(paste0(results_folder, "/05_all_cells_final.RData"))
load(paste0(results_folder, "/02_metadata_roi.Rdata"))

#############
# Variables #
#############

level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed




##########
# Script #
##########
all_cells_combined <- all_cells_combined %>% filter(!grepl(phenotypes_to_exclude, all_cells_combined[[level]]))  
counts <- as.matrix(all_cells_combined[,  ..markers])

# Create the DataFrame for spatial coordinates:
meta_data <- data.frame(
  x = all_cells_combined$`Centroid-0`,
  y = all_cells_combined$`Centroid-1`,
  Cell_id = all_cells_combined$barcode,
  roi = all_cells_combined$roi,
  pheno = all_cells_combined[[level]]
)

meta_data <-inner_join(meta_data, metadata, by = c("roi"))

# Make sure the dimensions of assay and colData align correctly
# by transposing the 'y' matrix if needed:
if (ncol(counts) != ncol(meta_data)) {
  counts <- t(counts)
}

# Create the SpatialExperiment object:
spe <- SpatialExperiment(
  assay = counts, 
  colData = meta_data, 
  spatialCoordsNames = c("x", "y")
)

#spatial analysis
if (analysis == 'knn') {
  spe <- buildSpatialGraph(spe, img_id = "roi", type = "knn", k= knn_n, coords = c("x", "y"))
} else {
  spe <- buildSpatialGraph(spe, img_id = "roi", type = "expansion", threshold = expansion_dist, coords = c("x", "y")) 
}

if (analysis == 'knn') {
  save(spe, file = paste0(results_folder, "/16_spatial_dataframe_", level, "_", analysis, knn_n, ".Rdata"))
} else { 
  save(spe, file = paste0(results_folder, "/16_spatial_dataframe_", level, "_", analysis, expansion_dist, ".Rdata"))
}

if (analysis == 'knn') {
  counts <- countInteractions(spe,
                              group_by = "roi",
                              label = "pheno",
                              colPairName = "knn_interaction_graph",
                              method = c("classic"),
                              patch_size = NULL
  ) %>% as.data.frame()
} else {
  counts <- countInteractions(spe,
                            group_by = "roi",
                            label = "pheno",
                            colPairName = "expansion_interaction_graph",
                            method = c("patch"),
                            patch_size = 1
  ) %>% as.data.frame()
}


#test significance
if (analysis == 'knn') {
  test <- testInteractions(spe,
                           group_by = "roi",
                           label = "pheno",
                           colPairName = "knn_interaction_graph",
                           method = c("classic"),
                           patch_size = NULL,
                           iter = 500,
                           p_threshold = 0.05,
                           #return_samples = FALSE
                           #tolerance = sqrt(.Machine$double.eps),
                           #BPPARAM = SerialParam()
  )
} else {
  test <- testInteractions(spe,
                           group_by = "roi",
                           label = "pheno",
                           colPairName = "expansion_interaction_graph",
                           method = c("classic"),
                           patch_size = NULL,
                           iter = 500,
                           p_threshold = 0.05,
                           #return_samples = FALSE
                           #tolerance = sqrt(.Machine$double.eps),
                           #BPPARAM = SerialParam()
  )
}

test_df <- as.data.frame(test)

names(test_df)[names(test_df) == "group_by"] <- "roi" 
test_df <- inner_join(test_df, metadata, by = c("roi"))

if (analysis == 'knn') {
  save(test_df, file = paste0(results_folder, "/16_Spatial_neighbour_analysis_", level, "_", analysis, knn_n, ".RData"))
} else {
  save(test_df, file = paste0(results_folder, "/16_Spatial_neighbour_analysis_", level, "_", analysis, expansion_dist, ".RData"))
}
