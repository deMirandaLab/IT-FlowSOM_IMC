################
# dependencies #
################
results_folder <- file.path(getwd(), "Results/03_FlowSomIt/")
if (!file.exists(results_folder)) {
  dir.create(results_folder)
}

load("Results/02_all_cells_with_metadata.RData")
set.seed(123) 


#############
# Variables #
#############
overview_markers <- c("Bcaten", "CD11b", "CD11c", "CD14", "CD15", "CD20", "CD3", "CD31", "CD38","CD45RO", 
                      "CD68", "CD7", "Keratin", "Vimentin")


##########
# Script #
##########
num_runs <- 100
x_dim <- 5
y_dim <- 10

fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/A_FlowSomIt_overview.R", envir = fsi_env)


