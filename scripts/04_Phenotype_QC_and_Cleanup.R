################
# dependencies #
################
library(ggplot2)
library(dplyr)

results_folder <- paste0(getwd(), "/Results" )  
load(paste0(results_folder, "/03_all_cells_complete.Rdata"))


######################
# Variables          #
# adapt for own data #
######################
image_to_plot = "ROI001"

#example lines:
#all_cells_combined$Final_clusters <- gsub("^Bcat\\+$", "negative", all_cells_combined$Final_clusters)
#all_cells_combined$Final_clusters <- gsub("lymphoid_TBD4", "Tcells_CD3+CD4+CD45RA+", all_cells_combined$Final_clusters)
#all_cells_combined$Final_clusters <- gsub("lymphoid_TBD1", "Undefined", all_cells_combined$Final_clusters)


##########
# Script #
##########
table(all_cells_combined$Final_clusters)
all_cells_combined$Final_clusters[is.na(all_cells_combined$Final_clusters)] <- "negative"
all_cells_combined$major_groups <- all_cells_combined$Final_clusters

all_cells_combined <- all_cells_combined %>%        #if not all groups are represented here, add these
  mutate(major_groups = case_when(
    grepl('TBD', major_groups) ~ major_groups,
    grepl('PlasmaBcells', major_groups) ~ 'PlasmaBcells',
    grepl('Bcells', major_groups) ~ 'Bcells',
    grepl('CD8\\+|CD4\\+|Treg|Tcells', major_groups) ~ 'Tcells',
    grepl('ILC', major_groups) ~ 'ILC',
    grepl('ranulocytes', major_groups) ~ 'Granulocytes',
    grepl('acrophages', major_groups) ~ 'Macrophages',
    grepl('endritic', major_groups) ~ 'Dendritic cells',
    grepl('onocytes', major_groups) ~ 'Monocytes',
    grepl('yeloid', major_groups) ~ 'Myeloid_other',
    grepl('pithelial', major_groups) ~ 'Epithelial cells',
    grepl('tromal|essels|ibroblast', major_groups) ~ 'Stromal cells',
    grepl('CD45', major_groups) ~ 'CD45_single_positive',
    grepl('egative|ndefined|Ki67\\+cells|TGFb\\+cells', major_groups) ~ 'Undefined',
    TRUE ~ major_groups
  ))

table(all_cells_combined$major_groups)


palette <- c(
  "Bcells" = 'grey',
  "Epithelial cells" = 'white',
  "Granulocytes" = 'grey',
  "ILC" = 'grey',
  "Macrophages" = 'grey',
  "Monocytes" = 'grey',
  "Tcells" = 'grey',
  "Stromal cells" = 'grey',
  "Dendritic cells" = 'grey',
  "PlasmaBcells" = 'grey',
  "Myeloid_other" = 'grey',
  "CD45" = 'grey',
  "Melanocytes" = 'grey',
  "Undefined" = 'black'
)

unique_groups <- unique(all_cells_combined$major_groups)
remaining_groups <- setdiff(unique_groups, names(palette))
random_colors <- rgb(runif(length(remaining_groups)), runif(length(remaining_groups)), runif(length(remaining_groups)))
palette <- c(palette, setNames(random_colors, remaining_groups))

all_cells_sample <- all_cells_combined %>% filter(grepl(image_to_plot, roi))
all_cells_sample <- all_cells_sample %>% mutate(row_number = row_number())


ggplot(all_cells_sample, aes(x = `Centroid.0`, y = 1000-`Centroid.1`, color = major_groups)) +
  geom_point() +
  scale_color_manual(values = palette) +
  theme(
    panel.background = element_rect(fill = "black"),
    #legend.position = "none",
    panel.grid = element_blank()
  )



save(all_cells_combined, file = paste0(results_folder, '/04_all_cells_qc.RData'))


