################
# dependencies #
################
library(dplyr)

results_dir <- file.path(getwd(), "Results/03_FlowSomIt/Stromal")
load(paste0(results_dir, '/all_cells_stromal_clustering.RData'))
load(paste0("./Results/03_all_cells_overview.RData"))

#########################
# Variables             #
# adapt based on heatmap#
#########################
all_cells_subset$stromal_merge <- all_cells_subset$stromal_clusters #choose which column to use for merging

all_cells_subset <- all_cells_subset %>%
  mutate(stromal_merge = case_when(
    stromal_merge %in% c(30,25,20,15,10,5) ~ 'Fibroblasts_VIM+',
    stromal_merge %in% c(33) ~ 'Fibroblasts_PDPN+VIM+',
    stromal_merge %in% c(27,17,21,16,26) ~ 'Fibroblasts_Ki67+VIM+',
    stromal_merge %in% c(29,28,23) ~ 'Fibroblasts_HLADR+VIM+',
    stromal_merge %in% c(32,2,36,31) ~ 'Fibroblasts_TGFb+VIM+',
    stromal_merge %in% c(38,48,49,42,47,46) ~ 'Vessels_CD31+VIM+',
    stromal_merge %in% c(43) ~ 'Vessels_CD31+CD39+VIM+',
    stromal_merge %in% c() ~ 'Vessels_PDPN+',
    stromal_merge %in% c(37,41) ~ 'Vessels_CD31+TGFb+VIM+',
    stromal_merge %in% c(44,1) ~ 'Epithelial_Bcat+Ker+',
    stromal_merge %in% c(40,45,39,12) ~ 'Bcat+',
    stromal_merge %in% c(35,34,18,8,24,14,13,9,4) ~ 'stromal_TBD1',
    stromal_merge %in% c(19,11,6,7,3) ~ 'stromal_TBD2',
    stromal_merge %in% c(22) ~ 'stromal_TBD3',
    stromal_merge %in% c() ~ 'Negative',
    stromal_merge %in% c() ~ 'Undefined',
    stromal_merge %in% c() ~ 'Fibroblasts_CD57+',
    stromal_merge %in% c() ~ 'Dendritic_cells_CD11c-HLADR+',
    TRUE ~ as.character(stromal_merge)))
   

##########
# Script #
########## 
print(table(all_cells_subset$stromal_merge))

fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/H_Stromal_merging_backend.R", envir = fsi_env)
