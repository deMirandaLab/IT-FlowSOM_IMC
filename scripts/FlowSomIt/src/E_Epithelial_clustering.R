
################
# dependencies #
################
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(FlowSOM)
library(clue)


results_dir = file.path(getwd(), 'Results/03_FlowSomIt/Epithelial')
if (!file.exists(results_dir)) {
  dir.create(results_dir)
}


##########
# Script #
##########
all_cells_subset <- all_cells_combined %>% filter(grepl("epithelial", all_cells_combined$overview_merge))
expression_matrix <- all_cells_subset[, c(epithelial_markers)] #select the columns with expression values
expression_matrix <- expression_matrix %>%  mutate(across(everything(), ~ replace(., is.na(.) | is.nan(.), 0)))  %>% as.matrix() 



all_clusters <- list()

for (i in 1:num_runs) {
  set.seed(i)
  f_som <- FlowSOM(expression_matrix,
                   xdim = x_dim, ydim = y_dim, nClus = 5, rlen = 10, mst = 1)
  all_clusters[[i]] <- GetClusters(f_som)
}

PlotStars(f_som, backgroundValues = f_som$metaclustering,
          equalNodeSize = TRUE)

FlowSOMmary(fsom = f_som,
            plotFile = paste0(results_dir, "/FlowSOMmary_x", x_dim, "_y", y_dim, "_nruns", num_runs,  ".pdf"))

# Function to align clusters using the Hungarian algorithm
align_clusters_hungarian <- function(all_clusters) {
  num_runs <- length(all_clusters)
  num_cells <- length(all_clusters[[1]])
  nclus <- max(unlist(all_clusters))
  
  # Initialize a matrix to store the aligned clusters
  aligned_clusters <- matrix(NA, nrow = num_cells, ncol = num_runs)
  
  # Use the first run as the reference
  reference_clusters <- all_clusters[[1]]
  aligned_clusters[, 1] <- reference_clusters
  
  # Align each subsequent run to the reference
  for (run in 2:num_runs) {
    current_clusters <- all_clusters[[run]]
    cost_matrix <- matrix(0, nrow = nclus, ncol = nclus)
    
    # Build the cost matrix based on cluster overlaps
    for (i in 1:nclus) {
      for (j in 1:nclus) {
        cost_matrix[i, j] <- sum(reference_clusters == i & current_clusters == j)
      }
    }
    
    # Solve the assignment problem
    assignment <- solve_LSAP(cost_matrix, maximum = TRUE)
    
    # Re-label the current clusters based on the optimal assignment
    aligned_clusters[, run] <- sapply(current_clusters, function(cluster) {
      which(assignment == cluster)
    })
  }
  
  return(aligned_clusters)
}

# Align clusters and get aligned clustering results
aligned_clusters <- align_clusters_hungarian(all_clusters)



# Function to determine consensus clustering
consensus_clustering <- function(aligned_clusters) {
  apply(aligned_clusters, 1, function(clusters) {
    as.numeric(names(which.max(table(clusters))))
  })
}

# Get the consensus clustering
consensus_clusters <- consensus_clustering(aligned_clusters)

all_cells_subset$epithelial_clusters <- consensus_clusters
all_cells_subset[is.na(all_cells_subset)] <- 0


#cluster expression heatmap
cluster_exp <- all_cells_subset %>% group_by(epithelial_clusters) %>% summarise(across(everything(), mean), .groups = 'drop') %>%
  as.data.frame()

rownames(cluster_exp) <- cluster_exp$epithelial_clusters
cluster_exp = subset(cluster_exp, select = c(epithelial_markers))
cluster_exp_matrix <- as.matrix(cluster_exp)
#cluster_exp_matrix <- scale(cluster_exp_matrix)

col_fun = colorRamp2(c(0.1, 0.5, 0.75), c("darkblue", "yellow", "red"))
col_fun(seq(-6, 6))


pdf(file = paste0(results_dir, "/Expression_heatmap_epithelial_x", x_dim, "_y", y_dim, "_nruns", num_runs,  "_no_scaling.pdf"),width = 10, height = 15)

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
