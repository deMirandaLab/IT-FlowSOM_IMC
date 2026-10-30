################
# dependencies #
################
library(dplyr)

results_folder <- paste0(getwd(), "/Results" )  
load(paste0(results_folder, "/01_all_cells_no_metadata.RData"))
metadata <- read.csv(paste0(results_folder, "/01_sample_info.csv"), header = TRUE, sep = ";")


##########
# Script #
##########
save(metadata, file = paste0(results_folder, "/02_metadata_roi.RData"))
metadata_sample <- metadata %>% select(-roi) %>% distinct()
save(metadata_sample, file = paste0(results_folder, "/02_metadata_sample.RData"))

all_cells_combined  <- inner_join(all_cells, metadata , by = c("roi"))
save(all_cells_combined, file = paste0(results_folder, "/02_all_cells_with_metadata.RData"))

