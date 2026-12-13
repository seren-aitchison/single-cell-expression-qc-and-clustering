# Single-Cell Expression QC, HVG Selection & Clustering in R

[![Reproduce pipeline](https://github.com/seren-aitchison/single-cell-expression-qc-and-clustering/actions/workflows/reproduce.yml/badge.svg)](https://github.com/seren-aitchison/single-cell-expression-qc-and-clustering/actions/workflows/reproduce.yml)

Reproducible R workflow modeling **single-cell transcriptomic quality control**, **CP10k log-normalization**, **excess-variance highly variable gene (`HVG`) selection**, **principal component clustering**, **cluster marker detection**, **resolution (`WSS`) sweeps**, **gene-program scoring**, **cluster purity/cohesion checks**, and **marker over-representation analysis**.

## Scientific Focus & Key Takeaways

* **Cell-Level QC & Normalization:** Filtering low-library-depth and high-mitochondrial-fraction cells removes technical/stressed artifacts before library-size (`CP10k`) and `log1p` normalization.
* **HVG Selection & Low-Dimensional Structure:** Modeling mean-variance trends isolates informative HVGs above baseline noise for PCA and `Ward.D2` hierarchical clustering.
* **Marker & Cluster Diagnostics:** One-vs-rest testing with BH FDR correction identifies cluster markers, while `WSS` sweeps, cluster purity, nearest-foreign separation margins, signature scores, and hypergeometric enrichment (`phyper`) evaluate cluster structure and biological interpretation.

## Pipeline Modules

* `scripts/run_all.R` — Runs all single-cell scripts sequentially with timing and error checks.
* `scripts/01_cell_qc_and_filtering.R` — Library-size, detected-gene, and mitochondrial QC filtering plus `CP10k` `log1p` normalization (`results/sc_cell_qc_metrics.csv`, `results/sc_qc_summary.csv`, `results/sc_filtered_normalized.rds`, `results/sc_qc_lib_vs_mito.png`).
* `scripts/02_hvg_selection_and_pca.R` — Excess-variance HVG selection and PCA on top-200 HVGs (`results/sc_gene_mean_var_hvg.csv`, `results/sc_pca_top10_scores.csv`, `results/sc_pca_hvg_bundle.rds`, `results/sc_hvg_mean_variance.png`, `results/sc_hvg_pca_scatter.png`).
* `scripts/03_clustering_and_markers.R` — `Ward.D2` clustering on PC1-PC8, population cross-tabulation, and one-vs-rest BH-adjusted markers (`results/sc_clustered_cells.csv`, `results/sc_cluster_vs_population.csv`, `results/sc_top10_cluster_markers.csv`, `results/sc_pc_clusters.png`).
* `scripts/04_cluster_stability_and_resolution.R` — Total within-cluster sum of squares across `k = 2..7` (`results/sc_cluster_resolution_wss.csv`, `results/sc_cluster_wss_curve.png`).
* `scripts/05_cluster_marker_heatmap.R` — Z-scaled mean expression heatmap of top cluster markers (`results/sc_cluster_marker_profiles.csv`, `results/sc_cluster_marker_heatmap.png`).
* `scripts/06_signature_scoring_and_cell_cycle.R` — Per-cell gene-program signature scores across clusters (`results/sc_cell_program_scores.csv`, `results/sc_cluster_program_summary.csv`, `results/sc_cluster_program_boxplot.png`).
* `scripts/07_cluster_cohesion_and_purity.R` — Cluster purity, intra-cluster distances, and nearest-foreign separation margins (`results/sc_cell_cohesion_metrics.csv`, `results/sc_cluster_purity_and_cohesion.csv`, `results/sc_cluster_separation_margin.png`).
* `scripts/08_marker_enrichment_ora.R` — Hypergeometric over-representation testing on top cluster markers (`results/sc_cluster1_marker_ora.csv`, `results/sc_cluster1_marker_ora.png`).

## Methodological Safeguards & Caveats

* Marker p-values are adjusted across tested genes via Benjamini-Hochberg FDR; cluster structure is evaluated across multiple `k` resolutions and separation margins rather than assumed from a single cutoff.
* Uses a simulated multi-population single-cell count matrix with injected low-depth/high-mitochondrial cells to test QC, HVG, clustering, and marker workflows end-to-end.

## Reproducibility

    Rscript scripts/run_all.R

## Tests

`tests/testthat/` checks the claims in this README against the regenerated `results/`: models beat their baselines, error-rate and uncertainty summaries are valid, and summary tables agree with the detailed tables they come from. CI runs these tests after every full pipeline run.

    Rscript tests/run_tests.R

## Licence

Code is released under the [MIT Licence](LICENSE). To cite this repository, use [`CITATION.cff`](CITATION.cff).

Third-party datasets used or bundled by this project (for example R package datasets such as survival::lung or ISLR2::NCI60) remain under their original licences and are not covered by this licence.
