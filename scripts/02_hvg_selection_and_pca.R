library(tidyverse)

dir.create("results", showWarnings = FALSE)

norm_obj <- readRDS("results/sc_filtered_normalized.rds")
log_mat  <- norm_obj$log_norm
meta_df  <- norm_obj$qc_filtered

# Compute mean-variance trend across genes and select top 200 highly variable genes (HVGs)
gene_means <- colMeans(log_mat)
gene_vars  <- apply(log_mat, 2, var)

hvg_df <- tibble(
  gene = colnames(log_mat),
  mean_log_expr = gene_means,
  var_log_expr = gene_vars
) %>%
  mutate(
    # Residual variance above rolling/loess expectation highlights true biological HVGs
    expected_var = predict(loess(var_log_expr ~ mean_log_expr, span = 0.4)),
    excess_var = var_log_expr - expected_var,
    is_hvg = row_number(desc(excess_var)) <= 200L
  ) %>%
  arrange(desc(excess_var))

write_csv(hvg_df, "results/sc_gene_mean_var_hvg.csv")

hvg_genes <- hvg_df %>% filter(is_hvg) %>% pull(gene)
X_hvg <- log_mat[, hvg_genes, drop = FALSE]

pca_res <- prcomp(X_hvg, center = TRUE, scale. = TRUE)
var_pct <- (pca_res$sdev^2) / sum(pca_res$sdev^2) * 100

pca_scores <- as_tibble(pca_res$x[, 1:10, drop = FALSE]) %>%
  mutate(
    cell_id = meta_df$cell_id,
    true_population = meta_df$true_population
  )

write_csv(pca_scores, "results/sc_pca_top10_scores.csv")
saveRDS(list(pca = pca_res, scores = pca_scores, hvg_genes = hvg_genes), "results/sc_pca_hvg_bundle.rds")

p_hvg <- ggplot(hvg_df, aes(x = mean_log_expr, y = var_log_expr, color = is_hvg)) +
  geom_point(alpha = 0.55, size = 1.4) +
  geom_line(aes(y = expected_var), color = "#222222", linewidth = 0.7, linetype = "dashed") +
  scale_color_manual(values = c("TRUE" = "#d95f02", "FALSE" = "#7b9eb8"), labels = c("TRUE" = "Top 200 HVG", "FALSE" = "Other Genes")) +
  labs(
    title = "Highly Variable Gene (HVG) Selection: Mean-Variance Relationship",
    subtitle = "Top 200 HVGs ranked by excess variance above trend across QC-passing cells",
    x = "Mean Log-Normalized Expression",
    y = "Variance of Log-Normalized Expression",
    color = "Gene Set"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sc_hvg_mean_variance.png", plot = p_hvg, width = 8.0, height = 5.0, dpi = 300)

p_pca <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = true_population)) +
  geom_point(alpha = 0.72, size = 1.7) +
  labs(
    title = "Single-Cell PCA on Top 200 HVGs",
    subtitle = sprintf("PC1 (%.1f%% var) vs. PC2 (%.1f%% var) across %d QC-passing cells", var_pct[1], var_pct[2], nrow(pca_scores)),
    x = sprintf("PC1 (%.1f%%)", var_pct[1]),
    y = sprintf("PC2 (%.1f%%)", var_pct[2]),
    color = "Population"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sc_hvg_pca_scatter.png", plot = p_pca, width = 8.0, height = 5.2, dpi = 300)
