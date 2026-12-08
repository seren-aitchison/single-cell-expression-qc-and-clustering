# Single-Cell Expression QC, HVG Selection & Clustering in R

Reproducible R pipeline covering **single-cell quality control** (library size, detected genes, mitochondrial share), **CP10k log-normalization**, **highly variable gene (`HVG`) selection**, **PCA**, **hierarchical clustering (`Ward.D2`)**, **FDR-adjusted marker identification**, **cluster resolution (`WSS`) checks**, **marker expression heatmaps**, **gene-program scoring**, **cluster purity & separation margins**, and **marker pathway over-representation analysis**.

## Pipeline Modules

* `scripts/run_all.R` — Runs all scripts sequentially with timing and error checks.
* `scripts/01_cell_qc_and_filtering.R` — Filters low-depth / high-mitochondrial cells and saves normalized expression (`results/sc_cell_qc_metrics.csv`, `results/sc_qc_summary.csv`, `results/sc_qc_lib_vs_mito.png`).
* `scripts/02_hvg_selection_and_pca.R` — Selects top-200 HVGs via excess variance above a mean-variance trend and computes principal components (`results/sc_gene_mean_var_hvg.csv`, `results/sc_pca_top10_scores.csv`, `results/sc_hvg_mean_variance.png`, `results/sc_hvg_pca_scatter.png`).
* `scripts/03_clustering_and_markers.R` — Clusters cells on top PCs, compares clusters to underlying populations, and identifies top marker genes with BH FDR correction (`results/sc_clustered_cells.csv`, `results/sc_cluster_vs_population.csv`, `results/sc_top10_cluster_markers.csv`, `results/sc_pc_clusters.png`).
* `scripts/04_cluster_stability_and_resolution.R` — Evaluates within-cluster sum of squares across `k = 2..7` clusters (`results/sc_cluster_resolution_wss.csv`, `results/sc_cluster_wss_curve.png`).
* `scripts/05_cluster_marker_heatmap.R` — Plots z-scaled mean expression of top cluster marker genes across clusters (`results/sc_cluster_marker_profiles.csv`, `results/sc_cluster_marker_heatmap.png`).
* `scripts/06_signature_scoring_and_cell_cycle.R` — Computes per-cell gene-program signature scores and summarizes distributions by cluster (`results/sc_cell_program_scores.csv`, `results/sc_cluster_program_summary.csv`, `results/sc_cluster_program_boxplot.png`).
* `scripts/07_cluster_cohesion_and_purity.R` — Computes cluster purity, intra-cluster distances, and nearest-foreign separation margins (`results/sc_cell_cohesion_metrics.csv`, `results/sc_cluster_purity_and_cohesion.csv`, `results/sc_cluster_separation_margin.png`).
* `scripts/08_marker_enrichment_ora.R` — Runs hypergeometric over-representation testing on top cluster markers (`results/sc_cluster1_marker_ora.csv`, `results/sc_cluster1_marker_ora.png`).

## Key Figures

### Cell QC & Mean-Variance HVG Selection
![Cell QC](results/sc_qc_lib_vs_mito.png)
![HVG Mean Variance](results/sc_hvg_mean_variance.png)

### HVG PCA, Cluster Assignment & Resolution WSS Curve
![HVG PCA](results/sc_hvg_pca_scatter.png)
![PC Clusters](results/sc_pc_clusters.png)
![Cluster WSS Curve](results/sc_cluster_wss_curve.png)

### Marker Heatmap, Gene Programs, Separation Margin & ORA
![Marker Heatmap](results/sc_cluster_marker_heatmap.png)
![Program Boxplot](results/sc_cluster_program_boxplot.png)
![Separation Margin](results/sc_cluster_separation_margin.png)
![Marker ORA](results/sc_cluster1_marker_ora.png)

## How to Run Locally

    Rscript scripts/run_all.R
