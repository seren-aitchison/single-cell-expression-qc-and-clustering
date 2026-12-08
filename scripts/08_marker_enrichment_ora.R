library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

norm_obj <- readRDS("results/sc_filtered_normalized.rds")
markers_df <- read_csv("results/sc_top10_cluster_markers.csv", show_col_types = FALSE)

bg_genes <- colnames(norm_obj$log_norm)
N_bg <- length(bg_genes)

# Evaluate hypergeometric enrichment of Cluster_1 top markers across synthetic pathway sets
target_markers <- markers_df %>%
  filter(cluster == "Cluster_1") %>%
  pull(gene) %>%
  unique()

K_hits <- length(intersect(target_markers, bg_genes))

pathways <- list(
  Pathway_Signal_Cascade = unique(c(head(target_markers, 7L), sample(bg_genes, 33L))),
  Pathway_Metabolic_Core = sample(bg_genes, 45L),
  Pathway_Cell_Cycle_Module = unique(c(head(target_markers, 4L), sample(bg_genes, 36L))),
  Pathway_Background_Control = sample(bg_genes, 50L)
)

ora_tbl <- imap_dfr(pathways, function(p_genes, p_name) {
  m_set <- length(intersect(p_genes, bg_genes))
  k_ov  <- length(intersect(p_genes, target_markers))
  exp_v <- if (N_bg > 0) (m_set * K_hits) / N_bg else 0
  ratio <- if (exp_v > 0) k_ov / exp_v else NA_real_
  pval  <- if (m_set > 0 && K_hits > 0) {
    phyper(q = k_ov - 1, m = m_set, n = max(N_bg - m_set, 1), k = K_hits, lower.tail = FALSE)
  } else {
    1.0
  }

  tibble(
    pathway_set = p_name,
    pathway_size = m_set,
    overlap_markers = k_ov,
    expected_overlap = round(exp_v, 2),
    enrichment_ratio = round(ratio, 2),
    p_value = signif(pval, 4)
  )
}) %>%
  mutate(fdr = signif(p.adjust(p_value, method = "BH"), 4)) %>%
  arrange(fdr, desc(enrichment_ratio))

write_csv(ora_tbl, "results/sc_cluster1_marker_ora.csv")
print(ora_tbl)

p_ora_sc <- ggplot(ora_tbl, aes(x = reorder(pathway_set, enrichment_ratio), y = enrichment_ratio, fill = enrichment_ratio)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2fx (n=%d)", enrichment_ratio, overlap_markers)), hjust = -0.1, size = 3.4) +
  coord_flip(ylim = c(0, max(c(ora_tbl$enrichment_ratio, 2), na.rm = TRUE) * 1.25)) +
  labs(
    title = "Over-Representation Analysis of Cluster_1 Top Markers",
    subtitle = "Hypergeometric enrichment ratio across candidate gene modules",
    x = NULL,
    y = "Enrichment Ratio (Observed / Expected)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sc_cluster1_marker_ora.png", plot = p_ora_sc, width = 8.0, height = 4.6, dpi = 300)
