###############################################################
#                                                             #
#     This script contains all changeable variables used      # 
#     in further scripts. Make sure to change any variables   #
#     required throughout the scripts                         #
#                                                             #
###############################################################

################
# dependencies #
################
rm(list = ls())

results_folder <- paste0(getwd(), "/Results")

if (!file.exists(results_folder)) {
  dir.create(results_folder)
}

load(paste0(results_folder, "/05_all_cells_final.RData"))



##############################
# General variables          #
##############################

rois_to_exclude <- c('^ROI069$|^ROI015$|^ROI018$|^ROI041$|^ROI046$|^ROI059$|^ROI063$|^ROI075$')

##############################
# Plotting variables         #
##############################

# Change to intensity columns in all_cells_combined with markers of interest
markers = c(3:41) 
marker_names = colnames(all_cells_combined)[markers]

# Change to phenotypes to exclude from the analyses
phenotypes_to_exclude = c('rtefact|egative|ndefined') 


# Change to colours desired for groups (more colours or variables can be added)
MMR_col <- c("MMRp" = "#1b9e77",
               "MMRd" = "#d95f02")


CMS_col <- c("1" = "yellow",
             "2" = "red",
             "3" = "blue",
             "4" = "darkgreen")


# colours for major lineages, add  more colours if more lineages were added
palette <- c("Bcells" = "yellow",
             "Epithelial" = "#666666",
             "Granulocytes" = "darkgreen",
             "ILC" = "darkred",
             "Macrophages" = "blue",
             "Monocytes" = "lightblue",
             "Tcells" = "red",
             "Stromal_cells" = "#a6761d",
             "Vessels" = "#a6761d",
             "Dendritic cells" = "cyan",
             "PlasmaBcells" = "purple",
             "Undefined" = "black")


##############################
# Spatial analysis variables #
##############################
# choose knn or expansion
analysis <- "expansion"  

# choose distance for expansion analysis
expansion_dist <- 20      

# choose number of neighbours for knn
knn_n <- 5               
