
all_cells_subset[is.na(all_cells_subset)] <- 0
#cluster expression heatmap
cluster_exp <- all_cells_subset %>% group_by(epithelial_merge) %>% summarise(across(everything(), mean), .groups = 'drop') %>%
  as.data.frame()

rownames(cluster_exp) <- cluster_exp$epithelial_merge
cluster_exp = subset(cluster_exp, select = c(epithelial_markers))
cluster_exp_matrix <- as.matrix(cluster_exp)
#cluster_exp_matrix <- scale(cluster_exp_matrix)

col_fun = colorRamp2(c(0.1, 0.5, 0.75), c("darkblue", "yellow", "red"))
col_fun(seq(-6, 6))

get_unique_filename <- function(base, ext) {
  i <- 1
  fname <- paste0(base, "_", i, ext)
  while (file.exists(fname)) {
    i <- i + 1
    fname <- paste0(base, "_", i, ext)
  }
  return(fname)
}

pdf_filename <- get_unique_filename(
  file.path(results_dir, "Expression_heatmap_epithelial_merge"),
  ".pdf"
)

pdf(file = pdf_filename, width = 10, height = 15)

ht <- Heatmap(cluster_exp_matrix,
        col = col_fun,
        name = "relative\nintensity",
        column_title = "Marker expression per phenotype cluster",
        width = ncol(cluster_exp_matrix) * unit(5, "mm"),
        height = nrow(cluster_exp_matrix) * unit(3, "mm"),
        column_names_gp = gpar(fontsize = 10),
        row_names_gp = gpar(fontsize = 10),
        cluster_rows = TRUE)

draw(ht)
dev.off()


save(all_cells_subset, file = paste0(results_dir, '/all_cells_epithelial_clustering.RData'))

all_cells_combined <- merge(all_cells_combined, all_cells_subset[, c("barcode", "epithelial_merge")], by = "barcode", all.x = TRUE)

all_cells_combined <- all_cells_combined %>% mutate(Final_clusters = coalesce(lymphoid_merge,myeloid_merge, stromal_merge, epithelial_merge))

table(all_cells_combined$Final_clusters)
save(all_cells_combined, file = './Results/03_all_cells_complete.RData')
print("Cluster heatmap and data saved successfully.")