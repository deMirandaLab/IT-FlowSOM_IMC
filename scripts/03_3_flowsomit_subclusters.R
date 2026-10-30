################
# dependencies #
################
results_folder <- file.path(getwd(), "Results/03_FlowSomIt/")

if (!file.exists(results_folder)) {
  dir.create(results_folder)
}

load("Results/03_all_cells_overview.RData")

#############
# Variables #
#############
lymphoid_markers <- c("CD20", "CD3", "CD31", "CD38", "CD4", "CD56", "CD7", "CD8a", "FOXP3",
                      "HLA.DR", "CD11c", "TCRgd", "CD45RO")
myeloid_markers <- c("CD11b", "CD11c", "CD14", "CD15", "CD163", "CD204", "CD68", "HLA.DR", "CD38", "CD56")
stromal_markers <- c("Bcaten", "CD15", "CD31", "CD39", "CD57", "D2.40", "HLA.DR", "Keratin",
                     "Vimentin", "CD45", "CD38", "CD56", "Ki.67", "IDO")
epithelial_markers <- c("Bcaten", "cleavedcaspase", "CD15", "HLA.DR", "IDO",
                        "Keratin", "Ki.67", "TGFb", "Vimentin")


##########
# Script #
##########
num_runs <- 100
fsi_env <- new.env()
x_dim <- 10
y_dim <- 10
sys.source("./Scripts/FlowSomIt/src/B_Lymphoid_clustering.R", envir = fsi_env)

x_dim <- 5
y_dim <- 10
sys.source("./Scripts/FlowSomIt/src/C_Myeloid_clustering.R", envir = fsi_env)
sys.source("./Scripts/FlowSomIt/src/D_Stromal_clustering.R", envir = fsi_env)
sys.source("./Scripts/FlowSomIt/src/E_Epithelial_clustering.R", envir = fsi_env)