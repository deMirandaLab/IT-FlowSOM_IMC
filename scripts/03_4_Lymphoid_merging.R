################
# dependencies #
################
library(dplyr)

results_dir <- file.path(getwd(), "Results/03_FlowSomIt/Lymphoid")
load(paste0(results_dir, "/all_cells_lymphoid_clustering.RData"))
load(paste0("./Results/03_all_cells_overview.RData"))

#########################
# Variables             #
# adapt based on heatmap#
#########################
all_cells_subset$lymphoid_merge <- all_cells_subset$lymphoid_clusters #choose which column to use for merging
all_cells_subset <- all_cells_subset %>%
  mutate(lymphoid_merge = case_when(
    lymphoid_merge %in% c(69,68,70,89,79,78,88,96,99,100) ~ 'Bcells_CD20+',
    lymphoid_merge %in% c(90) ~ 'Bcells_CD20+HLADR+',
    lymphoid_merge %in% c(59,60) ~ 'Bcells_CD20+CD38+',
    lymphoid_merge %in% c(73,42,72,83,63) ~ 'Tcells_CD3+CD4+CD45RO+',
    lymphoid_merge %in% c() ~ 'Tcells_CD3+CD4+CD38+CD45RO+',
    lymphoid_merge %in% c(62,71,51,61) ~ 'Tcells_CD3+CD4+CD28+CD45RO+',
    lymphoid_merge %in% c(66,33,43,53,52,76) ~ 'Tcells_CD3+CD4+CD45RA+',
    lymphoid_merge %in% c(87) ~ 'Tcells_CD3+CD4+CD28+CD45RA+',
    lymphoid_merge %in% c(84,82) ~ 'Tcells_CD3+CD4+FOXP3+',
    lymphoid_merge %in% c(81) ~ 'Tcells_CD3+GD+TBD',
    lymphoid_merge %in% c(4,54,14,3,13,5,21,12,2,11) ~ 'Tcells_CD3+CD8+CD45RO+',
    lymphoid_merge %in% c(15) ~ 'Tcells_CD3+CD8+CD45RO+HLADR+',
    lymphoid_merge %in% c(34,24) ~ 'Tcells_CD3+CD8+CD45RA+',
    lymphoid_merge %in% c(31,41) ~ 'ILC_CD3-CD7+CD56+',
    lymphoid_merge %in% c(32) ~ 'ILC_CD3-CD7+CD56-',
    lymphoid_merge %in% c(16,6) ~ 'Dendritic_cells_HLADR+CD11c-',
    lymphoid_merge %in% c() ~ 'Dendritic_cells_HLADR+CD11c+',
    lymphoid_merge %in% c() ~ 'Dendritic_cells_HLADR-CD11c+',
    lymphoid_merge %in% c(47,48,37,26,27,38,49,50,40,29) ~ 'PlasmaBcells_CD38+CD138-',
    lymphoid_merge %in% c(39,30) ~ 'PlasmaBcells_CD38+CD138+',
    lymphoid_merge %in% c() ~ 'negative',
    lymphoid_merge %in% c(56,23,55,64,74,22,20) ~ 'undefined',
    lymphoid_merge %in% c(95,94,92,93,91) ~ 'CD45RO_SP',
    lymphoid_merge %in% c(77,67,97,98,86,17) ~ 'CD45RA_SP',
    lymphoid_merge %in% c(35,46) ~ 'lymphoid_TBD1',
    lymphoid_merge %in% c(75,85) ~ 'lymphoid_TBD2',
    lymphoid_merge %in% c(57,36,58,28,18,7,19,8,9,10) ~ 'lymphoid_TBD3',
    lymphoid_merge %in% c(44,45,65) ~ 'lymphoid_TBD4',
    lymphoid_merge %in% c(81) ~ 'lymphoid_TBD5',
    lymphoid_merge %in% c(25) ~ 'lymphoid_TBD6',
    lymphoid_merge %in% c(1) ~ 'lymphoid_TBD7',
    lymphoid_merge %in% c(80) ~ 'lymphoid_TBD8',
    TRUE ~ as.character(lymphoid_merge)))



##########
# Script #
##########
print(table(all_cells_subset$lymphoid_merge))

fsi_env <- new.env()
sys.source("./Scripts/FlowSomIt/src/F_Lymphoid_merging_backend.R", envir = fsi_env)
