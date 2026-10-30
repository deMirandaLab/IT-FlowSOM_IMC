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



##########
# Script #
##########
load(paste0(results_folder, "/09_", level, "_counts_sample.RData"))
df <- pheno_counts_sample
df <- df %>% filter(!grepl(phenotypes_to_exclude, pheno)) 

ncol <- 4 
num_facets <- length(unique(df$pheno))
nrow <- ceiling(num_facets / ncol)
total_height <- nrow * 2.5

anno_col <- paste0(annotation, "_col")
# Step 5: Create the PDF with dynamic height
pdf(file = paste0(results_folder, "/11_", level, "_abundance_plots_", annotation,".pdf"), width = 8, height = total_height)


ggplot(df, aes(x= .data[[annotation]], y=meansample, color = .data[[annotation]])) + 
  geom_jitter(size = 0.75, width = 0.2) + 
  scale_color_manual(values = get(anno_col)) +
  facet_rep_wrap(facets = vars(pheno), scales="free_y", ncol=ncol, repeat.tick.labels=TRUE) + 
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
  ylab(expression("Cells/mm"^2))



dev.off()


