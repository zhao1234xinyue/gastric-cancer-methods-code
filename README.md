# Gastric cancer multi-omics Methods code

This repository contains a framework-level, submission-oriented version of the
analysis code described in the Methods section. Scripts keep the core analysis
calls and key parameters only; debugging, remote submission, breakpoint
handling, and superseded versions are not included.

All paths are configured through environment variables or command-line
arguments. Replace example filenames with the actual submission data paths.

## Modules

### A QC_and_DoubletRemoval
- `Script1_qc_and_doublet.R`: QC thresholds (`pct_mito < 25`, `pct_hb < 5`, `200 < nFeature_RNA < 8000`) and per-sample `scDblFinder` doublet removal.
- `Script2_decontx.R`: per-sample ambient RNA removal using `decontX`; background profiles and contamination rates are estimated independently for each sample.

### B Integration_Benchmark
- `Script1_integration_benchmark.py`: seven-method integration benchmark (Uncorrected, Harmony, BBKNN, scVI, scANVI, Seurat RPCA, FastMNN), `scib_metrics.Benchmarker` evaluation, UMAP and summary heatmaps.
- `Script2_seurat_rpca.R`: Seurat v5 RPCA embedding generation.
- `Script3_fastmnn.R`: FastMNN embedding generation (`k = 20`, `d = 50`).

### C Clustering_Annotation
- `Script1_clustering_annotation.py`: Leiden clustering (`resolution = 0.6`) on the label-independent integrated latent space, followed by marker-score annotation using the final v15 marker panel.
- `Script2_marker_dotplot.R`: marker dotplot for the 14 major cell types using the same v15 panel.

### D inferCNV
- `Script1_infercnv.R`: AGC PMC inferCNV, run separately by platform; non-epithelial reference cells, `cutoff = 0.1`, `denoise = TRUE`, `HMM = TRUE`, `analysis_mode = "subclusters"`.
- `Script2_cnv_burden_reannotation.R`: CNV burden as `mean|expr - 1|`, reference-derived cutoff, and cancer-cell reannotation.

### E CytoTRACE2
- `Script1_cytotrace2.R`: CytoTRACE2 scores computed separately for scRNA-seq and snRNA-seq epithelial cells (`species = "human"`, `ncores = 10`).

### F Trajectory
- `Script1_monocle2.R`: DDRTree ordering, root selection from the highest-CytoTRACE2 stem/proliferative cell, natural-spline pseudotime testing, 20 pseudotime bins, and branch-dependent analysis.
- `Script2_slingshot.R`: Slingshot lineage inference on the integrated UMAP, rooted at stem/proliferative cells.

### G CellChat_NicheNet
- `Script1_cellchat.R`: stage-wise CellChat networks using `type = "triMean"` and permutation testing (`nboot = 100`).
- `Script2_nichenet.R`: NicheNet ligand-activity and ligand-target/receptor analysis with MAST cells as senders and T cells or epithelial cells as receivers.

### H Statistics
- `Script1_composition_stats.R`: sample-level composition testing with Spearman correlation, 999-permutation Kruskal-Wallis test as the primary test, Fisher exact test as a sensitivity analysis, and BH correction applied to permutation P values only.

## Notes

- hdWGCNA and LR-TF-target are described in the Methods but no standalone final
  analysis script was available in the submitted source directory; therefore no
  code directory is created for them.
- The final downstream representation used by the clustering script is the
  label-independent integrated latent space. This avoids circularity from
  supervised label leakage.
- No credentials, hostnames, IP addresses, or absolute local paths are included.
