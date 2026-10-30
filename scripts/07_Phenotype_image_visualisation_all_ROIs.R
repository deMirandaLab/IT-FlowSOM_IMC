################
# dependencies #
################
library(ggplot2)
library(dplyr)

source("./Scripts/06_Variables.R")
load(paste0(results_folder, "/05_all_cells_final.RData"))

if (!file.exists(paste0(results_folder, "/07_pheno_images"))) {
  dir.create(paste0(results_folder, "/07_pheno_images"))
}



#############
# Variables #
#############

level <- "lvl_1_major"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed



##########
# Script #
##########

rois <- unique(all_cells_combined$roi)

# Loop through each ROI
for (roi in 1:length(unique(all_cells_combined$roi))) { 
  # Filter data for the current ROI
  name = rois[roi]
  
  all_cells_sample <- all_cells_combined %>% 
    filter(roi == name) %>%
    mutate(row_number = row_number())

  # Create the plot
  plot <- ggplot(all_cells_sample, aes(x = `Centroid-1`, y = 1000-`Centroid-0`,  color = .data[[level]]))  +
    geom_point(size = 0.5) +
    scale_color_manual(values = palette) +
    theme(
      panel.background = element_rect(fill = "black"),
      #legend.position = "none",
      panel.grid = element_blank()
    )
  
  # Save the plot as a PNG file
  ggsave(
    filename = paste0(results_folder, "/07_pheno_images/plot_", name, ".png"), # Save file named with ROI
    plot = plot,
    width = 8, height = 6, dpi = 300, # Adjust dimensions and resolution as needed
    bg = "transparent" # Optional: set background transparency
  )
}
