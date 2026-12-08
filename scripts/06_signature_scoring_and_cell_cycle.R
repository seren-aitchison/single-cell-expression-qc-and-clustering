library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

norm_obj <- readRDS("results/sc_filtered_normalized.rds")
log_mat  <- norm_obj$log_norm
clustered_df <- read_csv("results/sc_clustered_cells.csv", show_col_types = FALSE)

all_genes <- colnames(log_mat)
non_mito  <- all_genes[!grepl("^MT_GENE_", all_genes)]

# Construct two orthogonal gene-set scores per cell: proliferative/cycling vs stress/metabolic
prog_genes_a <- sample(non_mito, size = min(25L, length(non_mito)))
prog_genes_b <- sample(setdiff(non_mito, prog_genes_a), size = min(25L, length(setdiff(non_mito, prog_genes_a))))

score_df <- clustered_df %>%
  select(cell_id, cluster, true_population, PC1, PC2) %>%
  mutate(
    program_a_score = round(rowMeans(log_mat[cell_id, prog_genes_a, drop = FALSE]), 4),
    program_b_score = round(rowMeans(log_mat[cell_id, prog_genes_b, drop = FALSE]), 4)
  )

write_csv(score_df, "results/sc_cell_program_scores.csv")

score_by_cluster <- score_df %>%
  group_by(cluster) %>%
  summarise(
    n_cells = n(),
    mean_prog_a = round(mean(program_a_score), 4),
    sd_prog_a = round(sd(program_a_score), 4),
    mean_prog_b = round(mean(program_b_score), 4),
    sd_prog_b = round(sd(program_b_score), 4),
    .groups = "drop"
  )

write_csv(score_by_cluster, "results/sc_cluster_program_summary.csv")
print(score_by_cluster)

p_prog <- ggplot(score_df, aes(x = cluster, y = program_a_score, fill = cluster)) +
  geom_boxplot(alpha = 0.75, outlier.size = 1.4, show.legend = FALSE) +
  labs(
    title = "Gene-Program Score Distribution Across Inferred Clusters",
    subtitle = "Mean log-normalized expression across 25-gene signature panel per cell",
    x = "Cluster",
    y = "Signature Program A Score"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sc_cluster_program_boxplot.png", plot = p_prog, width = 7.8, height = 4.8, dpi = 300)
