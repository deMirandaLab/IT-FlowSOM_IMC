################
# dependencies #
################
library(dplyr)           
library(tidyr)           
library(ComplexHeatmap)  
library(circlize)        
library(viridis)   

source("./Scripts/06_Variables.R")  # Ensure all *_col color vectors are defined here
load(paste0(results_folder, "/02_metadata_sample.Rdata"))


#############
# Variables #
#############
level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed
annotations <- c("MMR", "CMS") 

celltype <- "Tcells_CD8"

plotting_markers <- c(
  "150Nd_Granzyme B", "160Gd_PD-1", "168Er_CD103", "152Sm_Ki-67"
)



##########
# Script #
##########
load(paste0(results_folder, "/13_", level, "_marker_positivity_counts_sample.RData"))
df <- checkpoints_counts_sample

df <- df %>%
  filter(grepl(celltype, pheno)) %>%
  filter(marker %in% plotting_markers)

df$perc_positive <- (df$meanpositive / df$meansample) * 100
df = subset(df, select = -c(meanpositive,meansample))

df <- df %>%
  pivot_wider(names_from = marker, values_from = perc_positive) %>%
  as.data.frame()


anno_values_list <- lapply(annotations, function(a) df[[a]])
names(anno_values_list) <- annotations

anno_colors_list <- lapply(annotations, function(a) get(paste0(a, "_col")))
names(anno_colors_list) <- annotations


variable = ncol(metadata_sample)
df = subset(df, select = -c(1:(variable+1)))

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


pdf(file = paste0(results_folder, "/15_", level, "_",celltype, "_marker_positivity_heatmap.pdf"), width = 8, height = 4)

Heatmap(df, 
        col = viridis(100, option = "inferno"),
        #col = col_fun,
        name = "scaled\ncounts",
        column_title = paste0("Abundance of marker positive cells \n in ", celltype),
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
