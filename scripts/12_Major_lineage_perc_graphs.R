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

annotation <- c("MMR")



##########
# Script #
##########
level <- "lvl_1_major"
load(paste0(results_folder, "/09_", level, "_counts_sample.RData"))
non_immune <- "Undefined|Epi|Stromal"

df <- pheno_counts_sample %>%
  filter(!grepl(non_immune, pheno)) %>%
  select(-totalsample)

total <- df %>% group_by(sample, across(all_of(annotation))) %>% summarise(totalcells = sum(meansample, na.rm=TRUE))
df <- df %>% group_by(pheno, sample, across(all_of(annotation))) %>% summarise(meansample = sum(meansample, na.rm=TRUE))
df <- merge(df, total, by = c("sample", annotation))

df$percentage <- (df$meansample / df$totalcells) * 100


anno_col <- paste0(annotation, "_col")
ncol <- 4 
num_facets <- length(unique(df$pheno))
nrow <- ceiling(num_facets / ncol)
total_height <- nrow * 2.5


pdf(file = paste0(results_folder, "/12_", level, "_percentages_", annotation, ".pdf"), width =8, height = total_height)


ggplot(df, aes(x= .data[[annotation]], y=percentage, color = .data[[annotation]])) + 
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
  ylab("Percentage of total immune cells (%)")


dev.off()
