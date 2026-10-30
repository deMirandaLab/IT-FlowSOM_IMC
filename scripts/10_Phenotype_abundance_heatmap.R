################
# dependencies #
################
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tidyr)

source("./Scripts/06_Variables.R")
load(paste0(results_folder, "/02_metadata_sample.Rdata"))

#############
# Variables #
#############

level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed
annotations <- c("MMR", "CMS") 



##########
# Script #
##########
load(paste0(results_folder, "/09_", level, "_counts_sample.RData"))
df = subset(pheno_counts_sample, select = -c(totalsample))
df <- df %>% filter(!grepl(phenotypes_to_exclude, pheno)) %>%
  pivot_wider(names_from = pheno, values_from = meansample) %>%
  as.data.frame()


anno_values_list <- lapply(annotations, function(a) df[[a]])
names(anno_values_list) <- annotations

anno_colors_list <- lapply(annotations, function(a) get(paste0(a, "_col")))
names(anno_colors_list) <- annotations


variable = ncol(metadata_sample)
df = subset(df, select = -c(1:variable))

df <- as.matrix(df)
df <- scale(df)
df <- t(df)
col_fun = colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
col_fun(seq(-4, 4))


annotation_args <- c(
  anno_values_list,
  list(
    simple_anno_size = unit(2, "mm"),
    annotation_name_gp = gpar(fontsize = 8),
    border = TRUE,
    col = anno_colors_list
  )
)

col_ha <- do.call(columnAnnotation, annotation_args)


pdf(file = paste0(results_folder, "/10_", level, "_abundance_heatmap.pdf"), width = 12, height = 8)

Heatmap(df, col = col_fun,
        name = "Scaled\ncounts",
        column_title = "Phenotype distribution",
        #width = ncol(pheno_abundance) * unit(3, "mm"),
        column_names_gp = gpar(fontsize = 6),
        column_names_rot = 45,
        column_names_centered = FALSE,
        width = ncol(df) * unit(2, "mm"),
        height = nrow(df) * unit(2, "mm"),
        row_names_gp = gpar(fontsize = 6),
        row_names_side = "right",
        show_column_names = FALSE,
        border_gp = gpar(col = "black"),
        cluster_rows = TRUE,
        top_annotation = col_ha,
        #right_annotation = row_ha
)

dev.off()

