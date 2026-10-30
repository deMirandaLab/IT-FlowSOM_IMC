################
# dependencies #
################
library(ggplot2)
library(dplyr)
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

df <- test_df
df <- df %>% mutate(ct = replace_na(ct, 0))

counts_subset_sum <- df %>%
  group_by(from_label, to_label, .data[[annotation]]) %>%
  summarise(
    mean_ct = mean(ct, na.rm = TRUE),
    mean_pvalue = mean(p_gt, na.rm = TRUE)
  ) %>%
  ungroup()

counts_subset_sum <- counts_subset_sum %>%
  mutate(Significance = ifelse(mean_pvalue < 0.05, "Enriched", NA))

df <- df %>%
  group_by(sample, from_label, to_label, .data[[annotation]]) %>%
  summarise(
    mean_ct = mean(ct, na.rm = TRUE)
  ) %>%
  ungroup()



anno_col <- paste0(annotation, "_col")
total_height <- length(unique(df$from_label)) * 4

pdf(file = paste0(results_folder, "/18_spatial_neighbour_plots_", level, "_", annotation,"_", analysis, "_.pdf"), width = 10, height = total_height)

ggplot(df, aes(x = to_label, y = mean_ct, fill = .data[[annotation]])) +
  geom_point(position = position_dodge(width = 0.75), color = "black", size = 0.5) +
  facet_wrap(~ from_label, ncol = 1, scales = "free") +
  theme_bw() +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, size = 6, hjust = 1), 
        strip.text = element_text(size = 6, color = "black"),
        strip.background = element_blank(),
        legend.position = "right") +
  stat_summary(
    fun.data = function(x) {
      median <- median(x)
      lower_quartile <- quantile(x, 0.25)
      upper_quartile <- quantile(x, 0.75)
      data.frame(y = median, ymin = lower_quartile, ymax = upper_quartile)
    },
    geom = "crossbar",
    position = position_dodge(width = 0.75),
    width = 0.5,
    aes(fill = get(annotation)),
    size = 0.5
  ) +
  geom_text(
    data = counts_subset_sum %>% filter(!is.na(Significance)),
    aes(
      x = to_label,
      y = max(df$mean_ct, na.rm = TRUE) + 0.2, # Adjust label position
      label = Significance,
      group = get(annotation), # Group by pre_anno for separate placement
      color = get(annotation)  # Color the labels by group
    ),
    inherit.aes = FALSE,
    size = 3,
    angle = 90, # Rotate labels
    hjust = 1,
    vjust = 0.5,
    position = position_dodge(width = 0.75)
  ) +
  scale_fill_manual(values = get(anno_col)) +
  scale_color_manual(values = get(anno_col)) +
  ylab("Average number of neighbours")

dev.off()

