################
# dependencies #
################
library(dplyr)

results_dir <- file.path(getwd(), "Results/03_FlowSomIt/Myeloid")
load(paste0(results_dir, "/all_cells_myeloid_clustering.RData"))
load(paste0("./Results/03_all_cells_overview.RData"))

#########################
# Variables             #
# adapt based on heatmap#
#########################
all_cells_subset$myeloid_merge <- all_cells_subset$myeloid_clusters #choose which column to use for merging
all_cells_subset <- all_cells_subset %>%
  mutate(myeloid_merge = case_when(
    myeloid_merge %in% c(45,50,40,44,49) ~ 'Granulocytes_CD11b+CD15+',
    myeloid_merge %in% c(35,25,20) ~ 'Monocytes_CD14+CD68-',
    myeloid_merge %in% c(23) ~ 'Monocytes_CD14+CD68-HLADR+',
    myeloid_merge %in% c(24,14,8,7,1) ~ 'Monocytes_CD14+CD68-CD163+CD204+',
    myeloid_merge %in% c() ~ 'Monocytes_CD163+HLADR+',
    myeloid_merge %in% c(30,4,10,5) ~ 'Monocytes_CD14+CD68-CD163+',
    myeloid_merge %in% c(29,15) ~ 'Monocytes_CD11c+CD14+CD68-',
    myeloid_merge %in% c() ~ 'Monocytes_CD11c+HLADR+',
    myeloid_merge %in% c(18,19,12,16) ~ 'Monocytes_CD14+CD68-CD163+CD204+HLADR+',
    myeloid_merge %in% c(39,43,48) ~ 'Macrophages_CD68+',
    myeloid_merge %in% c(22) ~ 'Macrophages_CD68+HLADR+',
    myeloid_merge %in% c(3) ~ 'Macrophages_CD68+CD163+',
    myeloid_merge %in% c(38,13) ~ 'Macrophages_CD68+CD204+',
    myeloid_merge %in% c(2) ~ 'Macrophages_CD68+CD163+CD204+',
    myeloid_merge %in% c() ~ 'Macrophages_CD11c+CD204+',
    myeloid_merge %in% c() ~ 'Macrophages_CD204+HLADR+',
    myeloid_merge %in% c() ~ 'Macrophages_CD204+',
    myeloid_merge %in% c() ~ 'Macrophages_CD163+CD204+HLADR+',
    myeloid_merge %in% c(17,11,6) ~ 'Macrophages_CD11c+CD68+CD163+CD204+HLADR+',
    myeloid_merge %in% c() ~ 'Macrophages_CD11c+CD163+CD204+',
    myeloid_merge %in% c() ~ 'Myeloid_other',
    myeloid_merge %in% c(34,33,32,31,36) ~ 'Dendritic_cells_CD11c+HLADR-',
    myeloid_merge %in% c(26,27,44,40,21) ~ 'Dendritic_cells_CD11c+HLADR+',
    myeloid_merge %in% c() ~ 'Dendritic_cells_CD11c-HLADR+',
    myeloid_merge %in% c(37) ~ 'Myeloid_TBD1',
    myeloid_merge %in% c(9,41) ~ 'Myeloid_TBD2',
    myeloid_merge %in% c(28) ~ 'Myeloid_TBD3',
    myeloid_merge %in% c(42,46) ~ 'Myeloid_TBD4',
    myeloid_merge %in% c(47) ~ 'Myeloid_TBD5',
    myeloid_merge %in% c(41) ~ 'Myeloid_TBD6',
    TRUE ~ as.character(myeloid_merge)))


##########
# Script #
##########
print(table(all_cells_subset$myeloid_merge))

fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/G_Myeloid_merging_backend.R", envir = fsi_env)
