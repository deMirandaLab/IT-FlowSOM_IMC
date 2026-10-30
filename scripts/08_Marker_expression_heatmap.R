################
# dependencies #
################
library(ComplexHeatmap)
library(circlize)
library(dplyr)

source("./Scripts/06_Variables.R")
load(paste0(results_folder, "/05_all_cells_final.RData"))

#############
# Variables #
#############

level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed



##########
# Script #
##########

df <- all_cells_combined %>% group_by(.data[[level]]) %>% summarise(across(everything(), mean), .groups = 'drop') %>%
  as.data.frame()

df <- df %>% filter(!grepl(phenotypes_to_exclude, .data[[level]]))

rownames(df) <- df[[level]]
df[is.na(df)] <- 0
df = subset(df, select = c(markers+1))
df <- as.matrix(df)

col_fun = colorRamp2(c(0.05, 0.25, 0.75), c("darkblue", "yellow", "red"))
col_fun(seq(-6, 6))


pdf(file = paste0(results_folder, "/08_marker_expression_heatmap_", level, ".pdf"), width = 12, height = 8)
if (exists("pheno_order")) {
  Heatmap(df,
          col = col_fun,
          name = "relative\nintensity",
          column_title = "Marker expression per phenotype cluster",
          width = ncol(df) * unit(3, "mm"),
          height = nrow(df) * unit(3, "mm"),
          column_names_gp = gpar(fontsize = 8),
          row_names_gp = gpar(fontsize = 8),
          row_order = pheno_order
  )
} else {
  Heatmap(df,
          col = col_fun,
          name = "relative\nintensity",
          column_title = "Marker expression per phenotype cluster",
          width = ncol(df) * unit(3, "mm"),
          height = nrow(df) * unit(3, "mm"),
          column_names_gp = gpar(fontsize = 8),
          row_names_gp = gpar(fontsize = 8),
          cluster_rows = TRUE
  )
}

dev.off()
