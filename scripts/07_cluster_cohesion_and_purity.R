library(tidyverse)

dir.create("results", showWarnings = FALSE)

pca_obj <- readRDS("results/sc_pca_hvg_bundle.rds")
clustered_df <- read_csv("results/sc_clustered_cells.csv", show_col_types = FALSE)

pc_mat <- as.matrix(clustered_df %>% select(PC1:PC8))
dist_mat <- as.matrix(dist(pc_mat, method = "euclidean"))
diag(dist_mat) <- NA_real_

# Per-cell nearest-neighbor distance within same cluster vs closest other cluster
cohesion_tbl <- map_dfr(seq_len(nrow(clustered_df)), function(i) {
  cl_i <- clustered_df$cluster[i]
  same_idx <- which(clustered_df$cluster == cl_i & seq_len(nrow(clustered_df)) != i)
  other_idx <- which(clustered_df$cluster != cl_i)

  intra_dist <- if (length(same_idx) > 0) mean(dist_mat[i, same_idx], na.rm = TRUE) else NA_real_
  inter_dist <- if (length(other_idx) > 0) min(dist_mat[i, other_idx], na.rm = TRUE) else NA_real_

  tibble(
    cell_id = clustered_df$cell_id[i],
    cluster = cl_i,
    mean_intra_dist = round(intra_dist, 3),
    min_inter_dist = round(inter_dist, 3),
    separation_margin = round(inter_dist - intra_dist, 3)
  )
})

write_csv(cohesion_tbl, "results/sc_cell_cohesion_metrics.csv")

purity_tbl <- clustered_df %>%
  count(cluster, true_population, name = "n") %>%
  group_by(cluster) %>%
  mutate(
    cluster_total = sum(n),
    frac = n / cluster_total
  ) %>%
  slice_max(order_by = n, n = 1L, with_ties = FALSE) %>%
  ungroup() %>%
  left_join(
    cohesion_tbl %>%
      group_by(cluster) %>%
      summarise(
        mean_intra_dist = round(mean(mean_intra_dist, na.rm = TRUE), 3),
        mean_separation_margin = round(mean(separation_margin, na.rm = TRUE), 3),
        .groups = "drop"
      ),
    by = "cluster"
  ) %>%
  transmute(
    cluster,
    n_cells = cluster_total,
    dominant_population = true_population,
    purity = round(frac, 3),
    mean_intra_dist,
    mean_separation_margin
  )

write_csv(purity_tbl, "results/sc_cluster_purity_and_cohesion.csv")
print(purity_tbl)

p_coh <- ggplot(cohesion_tbl, aes(x = cluster, y = separation_margin, fill = cluster)) +
  geom_boxplot(alpha = 0.75, outlier.size = 1.3, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  labs(
    title = "Cluster Separation Margin Across Cells (PC1-PC8)",
    subtitle = "Positive values indicate closer proximity to same-cluster peers than nearest foreign cluster",
    x = "Cluster",
    y = "Nearest Foreign Distance minus Mean Intra-Cluster Distance"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sc_cluster_separation_margin.png", plot = p_coh, width = 7.8, height = 4.8, dpi = 300)
