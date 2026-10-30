################
# dependencies #
################
library(dplyr)

results_dir <- file.path(getwd(), "Results/03_FlowSomIt/Epithelial")
load(paste0(results_dir, '/all_cells_epithelial_clustering.RData'))
load(paste0("./Results/03_all_cells_overview.RData"))

##########################
# Variables             #
# adapt based on heatmap#
#########################
all_cells_subset$epithelial_merge <- all_cells_subset$epithelial_clusters #choose which column to use for merging

all_cells_subset <- all_cells_subset %>%
  mutate(epithelial_merge = case_when(
    epithelial_merge %in% c(20,25,29,19,30,35,33,24,34,43,48,47,46) ~ 'Epithelial_other',
    epithelial_merge %in% c(5,28,32,27,26) ~ 'Epithelial_Bcat+',
    epithelial_merge %in% c(23,4,22,16,21) ~ 'Epithelial_Bcat+Ki67+',
    epithelial_merge %in% c(44,45,49) ~ 'Epithelial_TGFb+',
    epithelial_merge %in% c(50) ~ 'Epithelial_Bcat+TGFb+',
    epithelial_merge %in% c(15,37) ~ 'Epithelial_HLADR+',
    epithelial_merge %in% c(31) ~ 'Epithelial_HLADR+Ki67+',
    epithelial_merge %in% c(14,9,17,18,12,3,13,8,11,7,2,6,1) ~ 'Epithelial_Ki67+',
    epithelial_merge %in% c(39) ~ 'Epithelial_CD15+',
    epithelial_merge %in% c(36) ~ 'Epithelial_Bcat+CD15+',
    epithelial_merge %in% c(41) ~ 'Epithelial_Bcat+IDO+',
    epithelial_merge %in% c(42,38) ~ 'Epithelial_Caspase+',
    epithelial_merge %in% c(10) ~ 'Negative',
    epithelial_merge %in% c() ~ 'Undefined',
    epithelial_merge %in% c(40) ~ 'Ker_Vim_TBD2',
    TRUE ~ as.character(epithelial_merge)))


##########
# Script #
##########
print(table(all_cells_subset$epithelial_merge))
fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/I_Epithelial_merging_backend.R", envir = fsi_env)
