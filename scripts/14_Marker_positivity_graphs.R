################
# dependencies #
################
library(ggplot2)
library(dplyr)
library(lemon)

source("./Scripts/06_Variables.R")  


#############
# Variables #
#############
level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed
annotation <- "MMR" 

celltype <- "Tcells_CD8"

plotting_markers <- c(
  "150Nd_Granzyme B", "160Gd_PD-1", "168Er_CD103", "152Sm_Ki-67"
)



##########
# Script #
##########
load(paste0(results_folder, "/13_", level, "_marker_positivity_counts_sample.RData"))
df <- checkpoints_counts_sample

# Filtering
df <- df %>%
  filter(grepl(celltype, pheno)) %>%
  filter(marker %in% plotting_markers)

# Calculate % positive
df$perc_positive <- (df$meanpositive / df$meansample) * 100


# Plot dimensions
ncol <- 4 
num_facets <- length(unique(df$marker))
nrow <- ceiling(num_facets / ncol)
total_height <- nrow * 2.5
anno_col <- paste0(annotation, "_col")

# PDF output
pdf(file = paste0(results_folder, "/14_", level, "_",celltype, "_", annotation, "_marker_positivity_plot.pdf"), width = 8, height = total_height)

ggplot(df, aes(x = .data[[annotation]], y = perc_positive, color = .data[[annotation]])) + 
  geom_jitter(size = 0.75, width = 0.2) + 
  scale_color_manual(values = get(anno_col)) +
  facet_rep_wrap(facets = vars(marker), scales = "free_y", ncol = ncol, repeat.tick.labels = TRUE) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, size = 6, hjust = 1), 
        strip.text = element_text(size = 8, color = "black"),
        strip.background = element_blank(),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5)) + 
  stat_summary(
    fun.data = function(x) {
      median <- median(x)
      lower_quartile <- quantile(x, 0.25)
      upper_quartile <- quantile(x, 0.75)
      data.frame(y = median, ymin = lower_quartile, ymax = upper_quartile)
    },
    geom = "crossbar",
    position = position_dodge(width = 0.9),
    width = 0.5,
    color = "black",
    fill = alpha("white", 0.25),
    size = 0.3
  ) +
  scale_fill_manual(values = anno_col) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  ylab(paste0("percentage marker positive cells of total ", celltype)) +
  ggtitle(paste0("Abundance of marker positive cells in ", celltype))

dev.off()
