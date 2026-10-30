################
# dependencies #
################
library(dplyr)

results_folder <- paste0(getwd(), "/Results" )  
load(paste0(results_folder, "/04_all_cells_qc.Rdata"))


##########
# Script #
##########
#lvl_3
all_cells_combined <- all_cells_combined %>% rename(lvl_3_detailed = Final_clusters)
table(all_cells_combined$lvl_3_detailed)


#lvl_2
all_cells_combined$lvl_2_minor <- all_cells_combined$lvl_3_detailed

all_cells_combined <- all_cells_combined %>%        #if not all groups are represented here, add these
  mutate(lvl_2_minor = case_when(
    grepl('Prol.*pithelial', lvl_2_minor) ~ 'Epithelial_Ki67+',
    grepl('Apoptotic_epithelial', lvl_2_minor) ~ 'Epithelial_Caspase3+',
    grepl('pithelial', lvl_2_minor) ~ 'Epithelial_other',
    grepl('Bcells', lvl_2_minor) ~ 'Bcells',
    grepl('CD31\\+', lvl_2_minor) ~ 'CD31+CD38+cells',
    grepl('CD8\\+', lvl_2_minor) ~ 'Tcells_CD8+',
    grepl('CD4\\+|CD8-', lvl_2_minor) ~ 'Tcells_CD4+',
    grepl('egulatory', lvl_2_minor) ~ 'Tcells_regulatory',
    #grepl('CD7', lvl_2_minor) ~ 'ILC',
    grepl('ranulocytes', lvl_2_minor) ~ 'Granulocytes',
    #grepl('acrophages', lvl_2_minor) ~ 'CD68+_myeloid',
    #grepl('endritic', lvl_2_minor) ~ 'Dendritic_cells',
    grepl('HLA-DR\\+_monocytes', lvl_2_minor) ~ 'CD14+CD68-HLADR+_myeloid',
    grepl('onocytes', lvl_2_minor) ~ 'CD14+CD68-_myeloid',
    grepl('essels', lvl_2_minor) ~ 'Vessels',
    grepl('PDPN.*ibroblasts|CD56\\+_PDPN', lvl_2_minor) ~ 'Stromal_cells_PDPN+',
    grepl('ibroblasts', lvl_2_minor) ~ 'Stromal_cells_PDPN-',
    grepl('egative|ndefined|Artefact|Apoptotic_cells|Prol_Tcells', lvl_2_minor) ~ 'Undefined',
    TRUE ~ lvl_2_minor
  ))

table(all_cells_combined$lvl_2_minor)


#lvl_1
all_cells_combined$lvl_1_major <- all_cells_combined$lvl_3_detailed

all_cells_combined <- all_cells_combined %>%        #if not all groups are represented here, add these
  mutate(lvl_1_major = case_when(
    grepl('pithelial', lvl_1_major) ~ 'Epithelial',
    grepl('PlasmaBcells', lvl_1_major) ~ 'PlasmaBcells',
    grepl('Bcells', lvl_1_major) ~ 'Bcells',
    grepl('CD31\\+', lvl_1_major) ~ 'CD31+CD38+cells',
    grepl('Tcell', lvl_1_major) ~ 'Tcells',
    grepl('ILC', lvl_1_major) ~ 'ILC',
    grepl('ranulocytes', lvl_1_major) ~ 'Granulocytes',
    grepl('acrophages', lvl_1_major) ~ 'Myeloid_CD68+',
    grepl('endritic', lvl_1_major) ~ 'Dendritic_cells',
    grepl('onocytes', lvl_1_major) ~ 'Myeloid_CD14+CD68-',
    grepl('essels', lvl_1_major) ~ 'Vessels',
    grepl('ibroblasts|CD56\\+_PDPN', lvl_1_major) ~ 'Stromal_cells',
    grepl('egative|ndefined|Artefact|Apoptotic_cells', lvl_1_major) ~ 'Undefined',
    TRUE ~ lvl_1_major
  ))

table(all_cells_combined$lvl_1_major)



#lvl_0
all_cells_combined$lvl_0_compartment <- all_cells_combined$lvl_3_detailed

all_cells_combined <- all_cells_combined %>%        #if not all groups are represented here, add these
  mutate(lvl_0_compartment = case_when(
    grepl('epithelial', lvl_0_compartment) ~ 'Epithelial',
    grepl('essels|ibro|PDPN', lvl_0_compartment) ~ 'Stromal',
    grepl('Bcells|acrophage|Tcell|onocyte|CD31|ranulo|ILC', lvl_0_compartment) ~ 'Immune',
    grepl('egative|ndefined|Apoptotic_cells|Artefact', lvl_0_compartment) ~ 'Undefined',
    TRUE ~ lvl_0_compartment
  ))

table(all_cells_combined$lvl_0_compartment)


save(all_cells_combined, file = paste0(results_folder, '/05_all_cells_final.RData'))


