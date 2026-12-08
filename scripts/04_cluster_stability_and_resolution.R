library(tidyverse)

dir.create("results", showWarnings = FALSE)

pca_obj <- readRDS("results/sc_pca_hvg_bundle.rds")
pc_mat  <- as.matrix(pca_obj$scores %>% select(PC1:PC8))
dist_pc <- dist(pc_mat, method = "euclidean")
hc_fit  <- hclust(dist_pc, method = "ward.D2")

# Compare cluster count resolutions k = 2..7 using within-cluster sum of squares (WSS)
wss_tbl <- map_dfr(2:7, function(k_val) {
  cl_vec <- cutree(hc_fit, k = k_val)
  centers <- rowsum(pc_mat, group = cl_vec) / as.numeric(table(cl_vec))
  assigned_centers <- centers[as.character(cl_vec), , drop = FALSE]
  wss_val <- sum((pc_mat - assigned_centers)^2)

  tibble(
    k_clusters = k_val,
    total_wss = round(wss_val, 2)
  )
})

write_csv(wss_tbl, "results/sc_cluster_resolution_wss.csv")
print(wss_tbl)

p_wss <- ggplot(wss_tbl, aes(x = k_clusters, y = total_wss)) +
  geom_line(linewidth = 1.0, color = "#2b5c8f") +
  geom_point(size = 2.8, color = "#d95f02") +
  scale_x_continuous(breaks = 2:7) +
  labs(
    title = "Clustering Resolution Audit: Total Within-Cluster Sum of Squares",
    subtitle = "Evaluated across k = 2 to 7 clusters on top 8 PCs (Ward.D2 linkage)",
    x = "Number of Clusters (k)",
    y = "Total Within-Cluster Sum of Squares (WSS)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sc_cluster_wss_curve.png", plot = p_wss, width = 7.8, height = 4.8, dpi = 300)
