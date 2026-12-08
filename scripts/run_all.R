pipeline_scripts <- c(
  "scripts/01_cell_qc_and_filtering.R",
  "scripts/02_hvg_selection_and_pca.R",
  "scripts/03_clustering_and_markers.R",
  "scripts/04_cluster_stability_and_resolution.R",
  "scripts/05_cluster_marker_heatmap.R",
  "scripts/06_signature_scoring_and_cell_cycle.R",
  "scripts/07_cluster_cohesion_and_purity.R",
  "scripts/08_marker_enrichment_ora.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All single-cell QC and clustering pipeline scripts completed successfully.")
