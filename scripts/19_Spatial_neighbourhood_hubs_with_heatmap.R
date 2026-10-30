################
# dependencies #
################
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dplyr)
library(SpatialExperiment)
library(imcRtools)

source("./Scripts/06_Variables.R")  
load(paste0(results_folder, "/02_metadata_roi.Rdata"))
load(paste0(results_folder, "/02_metadata_sample.Rdata"))

#############
# Variables #
#############
level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed
annotations <- c("MMR", "CMS") 

n_hubs <- 10



##########
# Script #
##########
if (analysis == 'knn') {
  load(paste0(results_folder, "/16_spatial_dataframe_", level, "_", analysis, knn_n, ".Rdata"))
} else {
  load(paste0(results_folder, "/16_spatial_dataframe_", level, "_", analysis, expansion_dist, ".Rdata"))
}


if (analysis == 'knn') {
  spe <- aggregateNeighbors(spe, 
                            colPairName = "knn_interaction_graph", 
                            aggregate_by = "metadata", 
                            count_by = "pheno")
  
} else {
  spe <- aggregateNeighbors(spe, 
                            colPairName = "expansion_interaction_graph", 
                            aggregate_by = "metadata", 
                            count_by = "pheno")
}



set.seed(220705)

cn_1 <- kmeans(spe$aggregatedNeighbors, centers = n_hubs)
spe$cn_celltypes <- as.factor(cn_1$cluster)



df <- table(spe$cn_celltypes, spe$'pheno') %>% as.data.frame
df <- df %>%
  pivot_wider(names_from = Var1, values_from = Freq, values_fill = 0) %>% as.data.frame()
rownames(df) <- df$Var2
df = subset(df, select = -c(1))
df <- as.matrix(df)
df <- scale(df)
df <- t(df)
col_fun = colorRamp2(c(0,0.5, 1), c("darkblue", "yellow", "red"))
col_fun(seq(-3, 3))


pdf(file = paste0(results_folder, "/19_Spatial_neighbourhood_hubs_phenotype_",n_hubs, "_", level, "_", analysis, "_heatmap.pdf"), width = 10, height = 5)

Heatmap(df, 
        #col = viridis(100, option = "viridis"),
        col = col_fun,
        name = "scaled\ncounts",
        row_title = "Spatial neighbourhood hub",
        row_title_gp = gpar(fontsize = 8),
        row_names_gp = gpar(fontsize = 6),
        column_title = "Phenotype",
        column_title_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 6),
        column_names_rot = 45,
        column_names_centered = FALSE,
        show_column_names = TRUE,
        column_title_side = "bottom",
        row_title_side = "left",
        show_row_names = TRUE,
        row_names_side = "left",
        row_dend_side = "right",
        cluster_columns = TRUE,
        cluster_rows = TRUE,
        width = ncol(df) * unit(2.5, "mm"),
        height = nrow(df) * unit(2.5, "mm")
)

dev.off()



df <- table(spe$cn_celltypes, spe$roi) %>% as.data.frame
names(df)[names(df) == "Var2"] <- "roi"
df <- merge(df, metadata, by = "roi")

save(df, file = paste0(results_folder, "/19_Spatial_neighbourhood_hub_dataframe_",n_hubs, "_", level, "_", analysis, ".Rdata"))

df <- df %>% 
  group_by(sample, Var1, across(all_of(annotations))) %>% 
  summarise(Freq = mean(Freq, na.rm = TRUE), .groups = "drop")

df <- df %>%
  pivot_wider(names_from = Var1, values_from = Freq, values_fill = 0) %>% as.data.frame()

anno_values_list <- lapply(annotations, function(a) df[[a]])
names(anno_values_list) <- annotations

anno_colors_list <- lapply(annotations, function(a) get(paste0(a, "_col")))
names(anno_colors_list) <- annotations

rownames(df) <- df$sample
df = subset(df, select = -c(1:(length(annotations)+1)))

df <- as.matrix(df)
df <- t(df)
df <- scale(df)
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

pdf(file = paste0(results_folder, "/19_Spatial_neighbourhood_hubs_samples_",n_hubs, "_", level, "_", analysis, "_heatmap.pdf"), width = 7, height = 5)


Heatmap(df, 
        col = col_fun,
        #col = viridis(100, option = "viridis"),
        name = "Scaled\nabundance",
        row_title = "Cellular neighbourhoods",
        row_title_gp = gpar(fontsize = 8),
        row_names_gp = gpar(fontsize = 6),
        column_title = "ROI",
        column_title_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 6),
        show_column_names = TRUE,
        column_title_side = "bottom",
        row_title_side = "left",
        show_row_names = TRUE,
        cluster_columns = TRUE,
        cluster_rows = TRUE,
        top_annotation = col_ha,
        width = ncol(df) * unit(2.5, "mm"),
        height = nrow(df) * unit(2.5, "mm")
)


dev.off()

