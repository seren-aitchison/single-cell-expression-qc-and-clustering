library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Simulate a single-cell RNA-seq count matrix (600 cells x 800 genes across 4 underlying populations)
n_cells <- 600L
n_genes <- 800L
n_mito  <- 25L

cell_ids <- sprintf("CELL_%04d", seq_len(n_cells))
gene_ids <- c(sprintf("MT_GENE_%02d", seq_len(n_mito)), sprintf("GENE_%04d", seq_len(n_genes - n_mito)))

true_pop <- rep(c("Pop_A", "Pop_B", "Pop_C", "Pop_D"), each = n_cells / 4L)
pop_idx  <- match(true_pop, c("Pop_A", "Pop_B", "Pop_C", "Pop_D"))

# Baseline counts + population-specific marker blocks + low-quality/stressed cells
base_lambda <- matrix(rgamma(n_cells * n_genes, shape = 1.5, rate = 1.0), nrow = n_cells, ncol = n_genes)

# Add distinct expression programs for Pop_A, Pop_B, Pop_C, Pop_D
for (p in 1:4) {
  rows_p <- which(pop_idx == p)
  cols_p <- (25 + (p - 1) * 40 + 1):(25 + p * 40)
  base_lambda[rows_p, cols_p] <- base_lambda[rows_p, cols_p] * 4.5
}

# Inject ~6% stressed / low-library cells with elevated mitochondrial fraction
stress_idx <- sample(seq_len(n_cells), size = round(0.06 * n_cells))
lib_scale  <- runif(n_cells, min = 0.6, max = 1.8)
lib_scale[stress_idx] <- runif(length(stress_idx), min = 0.08, max = 0.25)

counts_mat <- matrix(rpois(n_cells * n_genes, lambda = sweep(base_lambda, 1, lib_scale, `*`)), nrow = n_cells, ncol = n_genes)
counts_mat[stress_idx, seq_len(n_mito)] <- counts_mat[stress_idx, seq_len(n_mito)] + rpois(length(stress_idx) * n_mito, lambda = 18)

rownames(counts_mat) <- cell_ids
colnames(counts_mat) <- gene_ids

lib_size     <- rowSums(counts_mat)
n_detected   <- rowSums(counts_mat > 0)
mito_counts  <- rowSums(counts_mat[, seq_len(n_mito), drop = FALSE])
mito_pct     <- (mito_counts / pmax(lib_size, 1)) * 100

qc_tbl <- tibble(
  cell_id = cell_ids,
  true_population = true_pop,
  lib_size = lib_size,
  n_detected_genes = n_detected,
  mito_pct = round(mito_pct, 2),
  pass_qc = (lib_size >= quantile(lib_size, 0.08)) &
            (n_detected >= quantile(n_detected, 0.08)) &
            (mito_pct <= quantile(mito_pct, 0.92))
)

write_csv(qc_tbl, "results/sc_cell_qc_metrics.csv")

qc_summary <- qc_tbl %>%
  summarise(
    total_cells = n(),
    passed_qc = sum(pass_qc),
    filtered_out = sum(!pass_qc),
    pass_rate_pct = round(mean(pass_qc) * 100, 1),
    median_lib_size = median(lib_size),
    median_detected_genes = median(n_detected_genes),
    median_mito_pct = round(median(mito_pct), 2)
  )

write_csv(qc_summary, "results/sc_qc_summary.csv")
print(qc_summary)

# Save filtered log1p-normalized matrix (CP10k + log1p) for downstream modules
filtered_cells <- qc_tbl %>% filter(pass_qc) %>% pull(cell_id)
sub_counts <- counts_mat[filtered_cells, , drop = FALSE]
cp10k <- sweep(sub_counts, 1, pmax(rowSums(sub_counts), 1), `/`) * 10000
log_norm <- log1p(cp10k)

saveRDS(list(log_norm = log_norm, qc_filtered = qc_tbl %>% filter(pass_qc)), "results/sc_filtered_normalized.rds")

p_qc <- ggplot(qc_tbl, aes(x = lib_size, y = mito_pct, color = pass_qc)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_x_log10() +
  scale_color_manual(values = c("TRUE" = "#2b5c8f", "FALSE" = "#d95f02"), labels = c("TRUE" = "Pass QC", "FALSE" = "Filtered")) +
  labs(
    title = "Single-Cell QC: Library Size vs. Mitochondrial Fraction",
    subtitle = "Low-depth / high-mitochondrial cells flagged prior to normalization and HVG selection",
    x = "Total UMI / Count Depth (log10 scale)",
    y = "Mitochondrial Transcript Share (%)",
    color = "QC Status"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sc_qc_lib_vs_mito.png", plot = p_qc, width = 8.0, height = 5.0, dpi = 300)
