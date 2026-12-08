library(tidyverse)

dir.create("results", showWarnings = FALSE)

norm_obj <- readRDS("results/sc_filtered_normalized.rds")
log_mat  <- norm_obj$log_norm
clustered_df <- read_csv("results/sc_clustered_cells.csv", show_col_types = FALSE)
markers_df   <- read_csv("results/sc_top10_cluster_markers.csv", show_col_types = FALSE)

# Pick top 5 marker genes per cluster (unique set)
top_markers <- markers_df %>%
  group_by(cluster) %>%
  slice_head(n = 5L) %>%
  ungroup() %>%
  distinct(gene) %>%
  pull(gene)

top_markers <- intersect(top_markers, colnames(log_mat))

# Compute mean log-normalized expression per cluster for selected marker genes
cluster_means <- map_dfr(sort(unique(clustered_df$cluster)), function(cl) {
  idx <- which(clustered_df$cluster == cl)
  sub_m <- log_mat[idx, top_markers, drop = FALSE]
  means_v <- colMeans(sub_m)
  tibble(
    cluster = cl,
    gene = names(means_v),
    mean_log_expr = as.numeric(means_v)
  )
}) %>%
  group_by(gene) %>%
  mutate(
    z_across_clusters = as.numeric(scale(mean_log_expr)),
    z_across_clusters = if_else(is.na(z_across_clusters), 0, z_across_clusters)
  ) %>%
  ungroup()

write_csv(cluster_means, "results/sc_cluster_marker_profiles.csv")

p_mheat <- ggplot(cluster_means, aes(x = cluster, y = gene, fill = z_across_clusters)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#2b5c8f",
    mid = "#f7f7f7",
    high = "#d95f02",
    midpoint = 0
  ) +
  labs(
    title = "Top Cluster Marker Genes: Z-Scaled Mean Expression Across Clusters",
    subtitle = "One-vs-rest top markers aggregated by Ward.D2 cluster",
    x = "Cluster",
    y = "Marker Gene",
    fill = "Z-Score"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 7.5),
    panel.grid = element_blank()
  )

ggsave("results/sc_cluster_marker_heatmap.png", plot = p_mheat, width = 7.5, height = 8.0, dpi = 300)
