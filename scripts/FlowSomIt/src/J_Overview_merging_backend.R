
df <- all_cells_combined
df[is.na(df)] <- 0

df <- df %>% group_by(overview_merge) %>% summarise(across(everything(), mean), .groups = 'drop') %>%
  as.data.frame()

rownames(df) <- df$overview_merge
df <- subset(df, select = c(overview_markers))
df <- as.matrix(df)


col_fun <- colorRamp2(c(0.05, 0.5, 1), c("darkblue", "yellow", "red"))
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
  file.path(results_folder, "Expression_heatmap_overview_merge"),
  ".pdf"
)

pdf(file = pdf_filename, width = 10, height = 15)

ht <- Heatmap(df,
        col = col_fun,
        name = "relative\nintensity",
        column_title = "Marker expression per phenotype cluster",
        width = ncol(df) * unit(5, "mm"),
        height = nrow(df) * unit(3, "mm"),
        column_names_gp = gpar(fontsize = 10),
        row_names_gp = gpar(fontsize = 10),
        cluster_rows = TRUE,
        na_col = "darkblue")

draw(ht)

dev.off()


save(all_cells_combined, file = "./Results/03_all_cells_overview.RData")

print("Cluster heatmap and data saved successfully.")