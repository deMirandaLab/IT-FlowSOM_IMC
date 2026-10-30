################
# dependencies #
################
library(ggplot2)
library(dplyr)
library(viridis)
library(tidyr)

source("./Scripts/06_Variables.R")  

#############
# Variables #
#############
level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed
annotation <- "MMR" 



##########
# Script #
##########
if (analysis == 'knn') {
  load(paste0(results_folder, "/16_Spatial_neighbour_analysis_", level, "_", analysis, knn_n, ".RData"))
} else {
  load(paste0(results_folder, "/16_Spatial_neighbour_analysis_", level, "_", analysis, expansion_dist, ".RData"))
}

test_df <- test_df %>% mutate(ct = replace_na(ct, 0))

test_df <- test_df %>%
  group_by(from_label, to_label, .data[[annotation]]) %>%
  summarise(
    mean_ct = mean(ct, na.rm = TRUE),
    p_mean = mean(p_gt, na.rm = TRUE),
    .groups = "drop"  # optional, prevents nested grouping
  )

pdf(file = paste0(results_folder, "/17_spatial_neighbour_heatmap_", level, "_", annotation,"_", analysis, "_.pdf"), width = 16, height = 8)

ggplot(test_df, aes(x=from_label, y=to_label,  fill=mean_ct)) +
  #scale_y_discrete(limits=pheno_order) + scale_x_discrete(limits=pheno_order) +
  geom_tile() + scale_fill_viridis(option= "viridis", na.value= "yellow", limits=c(0,2)) +
  xlab("Phenotype in neighbourhood") + ylab("Phenotype of interest") +
  guides(fill = guide_colourbar(title= "Average number of neighbours")) +
  geom_point(aes(colour=p_mean)) +
  facet_wrap(as.formula(paste("~", annotation)), scales = "free", ncol = 2) +
  scale_colour_gradient("P-value", low = "white", high = "black", breaks=c(0,0.05, 0.1), limits=c(0,0.1), na.value="transparent") + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), aspect.ratio = 1/1)

dev.off()


