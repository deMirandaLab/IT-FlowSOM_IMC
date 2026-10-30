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
annotation <- c("MMR") 

n_hubs <- 10


##########
# Script #
##########
load(paste0(results_folder, "/19_Spatial_neighbourhood_hub_dataframe_",n_hubs, "_", level, "_", analysis, ".Rdata"))

total <- df %>% group_by(sample) %>% summarise(total_hubs = sum(Freq, na.rm=TRUE))
df <- df %>% group_by(sample, Var1, .data[[annotation]]) %>% summarise(Freq_sample = sum(Freq, na.rm=TRUE))
df <- merge(df, total, by = c("sample"))
df$percentage <- (df$Freq / df$total_hubs) * 100


ncol <- 4 
num_facets <- length(unique(df$Var1))
nrow <- ceiling(num_facets / ncol)
total_height <- nrow * 2.5
anno_col <- paste0(annotation, "_col")

pdf(file = paste0(results_folder, "/20_Spatial_neighbourhood_hubs_",n_hubs, "_", level, "_", analysis, "_", annotation, "_percentage_plots.pdf"), width = 8, height = total_height)


ggplot(df, aes(x= .data[[annotation]], y=percentage, color = .data[[annotation]])) + 
  geom_jitter(size = 0.75, width = 0.2) + 
  scale_color_manual(values = get(anno_col)) +
  facet_rep_wrap(facets = vars(Var1), scales="free_y", ncol=ncol, repeat.tick.labels=TRUE) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.x=element_text(angle=45, size=6, hjust=1), 
        strip.text=element_text(size=5, color="black"),
        strip.background = element_blank(),
        legend.position = "none") + 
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
    fill = (alpha("white", 0)),
    #aes(fill = group),
    size = 0.3
  ) +
  scale_fill_manual(values = get(anno_col)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  ylab("Percentage of total number of hubs (%)")


dev.off()
