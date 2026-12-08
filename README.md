# Single-Cell Expression QC, HVG Selection & Clustering in R

Reproducible R pipeline covering **single-cell quality control** (library depth, detected gene counts, mitochondrial fraction), **CP10k log-normalization**, **highly variable gene (`HVG`) selection**, **PCA dimensionality reduction**, **hierarchical clustering (`Ward.D2`)**, **FDR-adjusted cluster marker identification**, and **cluster resolution (`WSS`) auditing**.

## Pipeline Modules

* `scripts/run_all.R` — Runs all scripts sequentially with timing and error checks.
* `scripts/01_cell_qc_and_filtering.R` — Audits cell-level library size, detected gene count, and mitochondrial fraction, filters low-quality cells, and exports normalized counts (`results/sc_cell_qc_metrics.csv`, `results/sc_qc_summary.csv`, `results/sc_qc_lib_vs_mito.png`).
* `scripts/02_hvg_selection_and_pca.R` — Identifies top-200 highly variable genes via excess variance above a mean-variance trend and computes principal components (`results/sc_gene_mean_var_hvg.csv`, `results/sc_pca_top10_scores.csv`, `results/sc_hvg_mean_variance.png`, `results/sc_hvg_pca_scatter.png`).
* `scripts/03_clustering_and_markers.R` — Clusters cells on top principal components, tabulates cluster-vs-population structure, and identifies top marker genes per cluster with BH FDR correction (`results/sc_clustered_cells.csv`, `results/sc_cluster_vs_population.csv`, `results/sc_top10_cluster_markers.csv`, `results/sc_pc_clusters.png`).
* `scripts/04_cluster_stability_and_resolution.R` — Audits total within-cluster sum of squares across cluster resolutions `k = 2..7` (`results/sc_cluster_resolution_wss.csv`, `results/sc_cluster_wss_curve.png`).

## Key Figures

### Cell QC & Mean-Variance HVG Selection
![Cell QC](results/sc_qc_lib_vs_mito.png)
![HVG Mean Variance](results/sc_hvg_mean_variance.png)

### HVG PCA, Cluster Assignment & Resolution WSS Curve
![HVG PCA](results/sc_hvg_pca_scatter.png)
![PC Clusters](results/sc_pc_clusters.png)
![Cluster WSS Curve](results/sc_cluster_wss_curve.png)

## How to Run Locally

    Rscript scripts/run_all.R
