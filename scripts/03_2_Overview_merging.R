################
# dependencies #
################
library(dplyr)

load("./Results/03_all_cells_overview.RData")
results_folder <- file.path(getwd(), "Results/03_FlowSomIt/Overview")


######################
# Variables          #
# adapt for own data #
######################
all_cells_combined$overview_merge <- all_cells_combined$O_x5_y10_nruns100
all_cells_combined <- all_cells_combined %>%
  mutate(overview_merge = case_when(
    overview_merge %in% c(8,9,45,50,6,28,3,4,5,20,40,46,47) ~ "epithelial",
    overview_merge %in% c(10,15,16,19,25,29,30,36,196) ~ "stromal",
    overview_merge %in% c(68,67,57,58,44,54,53,62,43,34,33,24,23,63,21,35,48,22,52,51,61,42,32,31,49,38,41,13,11) ~ "myeloid",
    overview_merge %in% c(791,85,4,14,3,26,2,12,1,17,18,27,37,39,7) ~ "lymphoid",
    overview_merge %in% c(100,99,98) ~ "negative",
    TRUE ~ as.character(overview_merge)))



##########
# Script #
##########
print(table(all_cells_combined$overview_merge))

fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/J_Overview_merging_backend.R", envir = fsi_env)
