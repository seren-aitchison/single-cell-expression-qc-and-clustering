library(tidyverse)

dir.create("results", showWarnings = FALSE)

norm_obj <- readRDS("results/sc_filtered_normalized.rds")
pca_obj  <- readRDS("results/sc_pca_hvg_bundle.rds")

log_mat <- norm_obj$log_norm
scores_df <- pca_obj$scores

# Hierarchical clustering on first 8 PCs (Ward.D2) cut into 4 clusters
pc_mat <- as.matrix(scores_df %>% select(PC1:PC8))
hc_cells <- hclust(dist(pc_mat, method = "euclidean"), method = "ward.D2")
clusters <- cutree(hc_cells, k = 4L)

clustered_cells <- scores_df %>%
  mutate(cluster = paste0("Cluster_", clusters))

write_csv(clustered_cells, "results/sc_clustered_cells.csv")

# Cross-tabulation of inferred clusters vs underlying population labels
cluster_vs_pop <- clustered_cells %>%
  count(cluster, true_population, name = "n_cells") %>%
  pivot_wider(names_from = true_population, values_from = n_cells, values_fill = 0L)

write_csv(cluster_vs_pop, "results/sc_cluster_vs_population.csv")
print(cluster_vs_pop)

# Find top marker genes per cluster using one-vs-rest Welch t-test on log-normalized expression
all_clusters <- sort(unique(clustered_cells$cluster))
gene_cols <- colnames(log_mat)

marker_tbl <- map_dfr(all_clusters, function(cl) {
  in_cl  <- clustered_cells$cluster == cl
  out_cl <- !in_cl

  map_dfr(seq_along(gene_cols), function(j) {
    v1 <- log_mat[in_cl, j]
    v0 <- log_mat[out_cl, j]
    tt <- tryCatch(t.test(v1, v0, var.equal = FALSE), error = function(e) NULL)
    p_val <- if (is.null(tt) || is.na(tt$p.value)) 1.0 else tt$p.value
    tibble(
      cluster = cl,
      gene = gene_cols[j],
      mean_in = mean(v1),
      mean_out = mean(v0),
      log_fc_diff = mean(v1) - mean(v0),
      p_value = p_val
    )
  }) %>%
    mutate(fdr = p.adjust(p_value, method = "BH")) %>%
    arrange(fdr, desc(log_fc_diff)) %>%
    slice_head(n = 10L)
})

write_csv(marker_tbl, "results/sc_top10_cluster_markers.csv")

p_clusters <- ggplot(clustered_cells, aes(x = PC1, y = PC2, color = cluster)) +
  geom_point(alpha = 0.75, size = 1.7) +
  labs(
    title = "Single-Cell PC1 vs. PC2 Colored by Ward.D2 Cluster (k = 4)",
    subtitle = "Clustering performed on top 8 principal components of 200 HVGs",
    x = "PC1",
    y = "PC2",
    color = "Cluster"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sc_pc_clusters.png", plot = p_clusters, width = 8.0, height = 5.2, dpi = 300)
