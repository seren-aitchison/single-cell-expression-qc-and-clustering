test_that("QC accounting adds up from cells to clusters", {
  s <- read_result("sc_qc_summary.csv")
  cells <- read_result("sc_cell_qc_metrics.csv")
  expect_equal(s$passed_qc + s$filtered_out, s$total_cells)
  expect_equal(nrow(cells), s$total_cells)
  expect_equal(sum(cells$pass_qc), s$passed_qc)
  expect_equal(round(100 * s$passed_qc / s$total_cells, 1), s$pass_rate_pct)
  expect_equal(nrow(read_result("sc_clustered_cells.csv")), s$passed_qc)
})

test_that("clusters recover distinct simulated populations", {
  p <- read_result("sc_cluster_purity_and_cohesion.csv")
  expect_unit_interval(p$purity)
  expect_gt(mean(p$purity), 0.9)
  expect_equal(length(unique(p$dominant_population)), nrow(p))
})

test_that("within-cluster sum of squares falls as k increases", {
  w <- read_result("sc_cluster_resolution_wss.csv")
  w <- w[order(w$k_clusters), ]
  expect_true(all(diff(w$total_wss) < 0))
})

test_that("marker FDRs are valid and the background set is not enriched", {
  m <- read_result("sc_top10_cluster_markers.csv")
  expect_unit_interval(m$fdr)
  expect_true(all(m$fdr >= m$p_value - 1e-12))
  ora <- read_result("sc_cluster1_marker_ora.csv")
  expect_gt(row_where(ora, "pathway_set", "Background_Control")$fdr, 0.05)
})

test_that("every HVG has positive excess variance", {
  h <- read_result("sc_gene_mean_var_hvg.csv")
  expect_true(all(h$excess_var[h$is_hvg] > 0))
})
