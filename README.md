# Gastric cancer multi-omics Methods code

Submission-oriented code for the analyses described in the Methods section.
Scripts retain the core analysis calls and key parameters only; debugging,
remote submission, breakpoint handling, and superseded versions are excluded.
All paths are configured through environment variables or command-line
arguments; replace example filenames with the actual submission data paths.

Full numbered citations are listed in the manuscript Methods references.

## Shared batch definition for the integration benchmark

All seven methods in `B Integration_Benchmark` use **one identical batch
definition** for both correction and scIB evaluation:

```
_batch_combined = orig.ident + "_" + Datasets_type
```

`orig.ident` is the sample batch and `Datasets_type` is the scRNA/snRNA
platform batch. The combined key is built before HVG selection in Python and
reconstructed from the same two columns (`BENCH_BATCH_COLUMNS`, default
`orig.ident,Datasets_type`) in both R scripts. The three scripts also use the
same `DF_classification == "Singlet"` barcode whitelist.

| Method | Script | Batch parameter (after correction) |
|---|---|---|
| Uncorrected | `integration_benchmark.py` | `X_pca` baseline, evaluated on `_batch_combined` |
| Harmony | `integration_benchmark.py` | `covariate_cols = [_batch_combined]` |
| BBKNN | `integration_benchmark.py` | `batch_key = _batch_combined` (graph -> 50-D Laplacian eigenmaps) |
| scVI | `integration_benchmark.py` | `batch_key = _batch_combined` |
| scANVI | `integration_benchmark.py`, `scanvi.py` | inherits `_batch_combined` from the loaded scVI model |
| Seurat RPCA | `seurat_rpca.R` | `SplitObject(split.by = "batch_combined")` |
| FastMNN | `fastmnn.R` | `colData(sce)$batch = batch_combined` |

Rationale and provenance: Harmony supports multiple covariates (Korsunsky et
al., Nat Methods 2019); BBKNN constructs a batch-balanced kNN graph rather
than editing PCA coordinates (Polański et al., Bioinformatics 2019), so its
graph is embedded by Laplacian eigenmaps (Belkin & Niyogi, Neural Computation
2003); scVI/scANVI model the batch covariate explicitly (Xu et al., Nat
Methods 2021; Gayoso et al., Nat Methods 2022); RPCA and FastMNN accept a
single batch factor (Butler et al., Nat Biotechnol 2018; Haghverdi et al., Nat
Biotechnol 2018). Benchmark metrics follow scIB (Luecken et al., Nat Methods
2022): overall score = 0.4 * batch correction + 0.6 * biological conservation.

Because the corrected batch key is now shared by all seven methods, the scIB
scores and the heatmap title (`batch: orig.ident x Datasets_type`) must be
regenerated; the previously displayed Extended Data Fig. S1b heatmap was
computed with mixed batch definitions and `batch: Datasets_type`.

## Modules

### A QC_and_DoubletRemoval
- `qc_and_doublet.R`: QC thresholds (`pct_mito < 25`, `pct_hb < 5`, `200 < nFeature_RNA < 8000`) and per-sample `scDblFinder` doublet removal (Germa et al., NAR Genomics and Bioinformatics 2021). No standalone final figure.
- `snRNA_sample_stage.tsv`: sample manifest of the 18 snRNA-seq samples and their disease stage (three samples per stage: Normal, SG/NAG, CAG, IM, EGC, AGC). `X1901048` is a superficial-gastritis (SG/NAG) sample; the code notes SG = NAG in the Methods. Use this manifest with `COMP_STAGE_FIX` / `CNV_STAGE_FIX` to keep the per-stage sample counts of the object in line with the Methods.
- `decontx.R`: per-sample ambient RNA removal using `decontX`; background profiles and contamination rates are estimated independently for each sample (Yang et al., Genome Biol 2020). No standalone final figure.

### B Integration_Benchmark
- `integration_benchmark.py`: seven-method benchmark (Uncorrected, Harmony, BBKNN, scVI, scANVI, Seurat RPCA, FastMNN) under the shared `_batch_combined` key, evaluated with `scib_metrics.Benchmarker` against the curated major cell-type labels (`celltype_major_scVI`); writes the summary heatmap (`benchmark_heatmap_sample_x_platform.png`) and diagnostic UMAPs (`umap_by_batch.png`, `umap_by_celltype.png`). Correspondence: Extended Data Fig. S1b heatmap (to be regenerated under the shared batch key); diagnostic UMAPs are not in the final figures. Scanorama is excluded.
- `seurat_rpca.R`: Seurat v5 RPCA embedding generation on `batch_combined`; supplies the RPCA row of Extended Data Fig. S1b.
- `fastmnn.R`: FastMNN embedding generation (`k = 20`, `d = 50`) on `batch_combined`; supplies the FastMNN row of Extended Data Fig. S1b.
- `scanvi.py`: Stage 2 of the joint scVI -> scANVI workflow. scANVI is initialized from the trained scVI model and supervised by Stage-1 major-subtype labels (`celltype_major_scVI`), inheriting the scVI `_batch_combined` batch setup; produces the 30-dimensional `X_scANVI` latent used for refined major-subtype structure and subsequent fine annotation. No standalone final figure.

### C Clustering_Annotation
- `clustering_annotation.py`: Stage 1 of the joint workflow. Leiden clustering (`resolution = 0.6`) on the 30-dimensional unsupervised scVI latent (`X_scVI`), followed by marker-score annotation of the 14 major cell subtypes. Supplies the embedding and Stage-1 labels for Extended Data Fig. S1a; the two-panel scRNA/snRNA UMAP figure itself is not saved by this script. Fine cell-type annotation (`celltype_L2`) is obtained within each major subtype in `X_scANVI` by subclustering with marker-based manual curation; because curation is manual, no one-shot script is included.
- `marker_dotplot.R`: 14-major-cell-type marker dotplot using the v15 panel. **Not a one-to-one match to Extended Data Fig. S1c**: the gene panel, gene order and colour scale differ from the displayed S1c dotplot; S1c has no corresponding script in this directory.
- `annotation_umap.R`: self-contained inferCNV-based CNV-positive calling and CNV-assisted PMC/Cancer annotation. Infers CNV per platform against non-epithelial references, computes CNV burden as `mean((expr - 1)^2)` and applies a reference-derived 95th-percentile cutoff; PMC-lineage cells are reclassified as PMC or Cancer cell using PMC clusters, CNV positivity and disease stage (scRNA requires a positive CNV call). Its two UMAP outputs are not included in the final figures.
- `stacked_composition_barplot.R`: per-sample 100% stacked composition barplot of the 14 major cell types, ordered by platform and dataset. Not used in the final figures; S1d and the other displayed proportion panels are grouped barplots with sample dots, not stacked bars.
- `cell proportion analysis.R`: sample-level composition testing and grouped barplots (`COMP_STAGE_FIX`, default `X1901048=SG`, so that snRNA-seq stages each hold three samples). One script generates multiple displayed panels: Fig. 3i right (`Epithelial cells (scRNA)`), Extended Data Fig. S3b (`Epithelial cells (snRNA)`), S4 bottom four panels (`T/NK`, `B/Plasma`, `Myeloid`, `MAST`, snRNA), Fig. 4 small inset panels f-i, and S5b (`Stromal cells`, scRNA and snRNA). Panel titles were shortened during final layout.

### D inferCNV
- `Script1_infercnv_run.R`: prepares snRNA-seq and scRNA-seq count matrices, metadata and gene-order files; builds observation/reference annotations; runs `infercnv::CreateInfercnvObject` and `infercnv::run` (`cutoff = 0.1`, `cluster_by_groups = TRUE`, `HMM = FALSE`, `analysis_mode = "samples"`, `denoise = TRUE`, 8 threads; Tirosh et al., Science 2016); computes the per-cell CNV score as `mean((expr - 1)^2)`, the mean-squared deviation of the reference-subtracted, smoothed inferCNV expression from the diploid baseline of 1 (mean-squared CNV signal adapted from Patel et al., Science 2014); calls a cell CNV-positive/malignant (`is_malignant`) when its score exceeds the 95th percentile of the negative-control reference cells (snRNA-seq: normal-stage epithelial cells; scRNA-seq: non-epithelial immune/stromal cells, because the public scRNA-seq datasets contain no normal gastric epithelium); writes per-cell (`cnv_<platform>_per_cell.csv`), subtype x stage, group and threshold (`cnv_thresholds.csv`: `cut_q95`, `n_ref`, `n_obs`, `n_malignant`) tables. `CNV_SKIP_RUN=1` or `CNV_SN_OBJ`/`CNV_SC_OBJ` reuses existing final objects. No standalone final figure; supplies tables for Script2 and Script3.
- `Script2_infercnv_heatmap.R`: Extended Data Fig. S3a right, the two-panel inferCNV heatmap (snRNA-seq / scRNA-seq). Regenerates each panel with `infercnv::plot_cnv` from the final `run.final.infercnv_obj` of the v5 (snRNA) and v6 (scRNA) runs and stacks them vertically.
- `Script3_cnv_summary_figures.R`: generates Fig. 3b (`CNV cell percentage (snRNA)`), Fig. 3c (CNV-positive and all-epithelial composition), and Extended Data Fig. S3e (`CNV positive percentage (scRNA)`), all consistent with the displayed panels. It also generates the base plots for Fig. 3a (`CNV-positive proportion`) and Extended Data Fig. S3d (`snRNA / scRNA malignant cell percentage`); those two displayed panels carry significance brackets, whereas this script is descriptive (means +/- SD, no statistical testing).

### E CytoTRACE2
- `Cytotrace2.R`: CytoTRACE2 scores computed separately for scRNA-seq and snRNA-seq epithelial cells on genes shared with the full-celltype object (`species = "human"`, `ncores = 10`; Gulati et al., Nat Biotechnol 2023). Correspondence: Extended Data Fig. S3g / S3h (stage-stratified violin plots per cell type with pairwise Wilcoxon tests and BH-adjusted significance brackets, consistent) and S3f (partially consistent). UMAP score maps and per-cell-type zoom-ins are not included in the final figures. `CT2_REUSE=1` redraws figures from a previously scored object.

### F Trajectory
- `Script1_monocle2.R`: DDRTree ordering rooted at the highest-CytoTRACE2 stem/proliferative cell (Qiu et al., Nat Methods 2017), cell-type relabel, natural-spline (`sm.ns`) pseudotime testing, 20 pseudotime bins with z-score and Spearman trend direction, ward.D2 gene modules with module mean-z profiles and module-level GO-BP enrichment, BEAM branch-dependent analysis across all branch points with GO-BP enrichment, and trajectory plots. Correspondence: Fig. 3e (cell type), Fig. 3f (pseudotime), Fig. 3g (State colour key). The statistical outputs are not plotted in the final figures.
- `Script2_slingshot.R`: Slingshot lineage inference on the integrated UMAP (Street et al., Nat Biotechnol 2018), rooted at stem/proliferative cells, with stage and cell-type relabel, DBSCAN removal of isolated corner dots, global fixed 12-colour palette, multi-curve pseudotime table and plots. Correspondence: Fig. 3d (five stage UMAPs with black lineage curves; `DRAW_CURVES` default = 1).

### G CellChat_NicheNet
- `Script1_cellchat.R`: stage-wise CellChat networks (Normal/SG/CAG/IM/EGC/AGC, excluding adjacent normal mucosa) on MAST and epithelial subtypes (`celltype_L2`), using the Secreted Signaling subset of `CellChatDB.human`, `type = "triMean"` with `CELLCHAT_NBOOT` permutations (default 100; the objects analysed in the manuscript were generated with 1,000, the value recorded in `object@options$parameter$nboot`), aggregated across integrated/scRNA/snRNA platform sets, with circle and heatmap network plots (Jin et al., Nat Commun 2021). No standalone panel in the final figures; Fig. 2e and Extended Data Fig. S2 are spatial-transcriptomics maps.
- `Script2_nichenet.R`: bidirectional NicheNet ligand-activity analysis between the five MAST subtypes and `KRT17_cancer cells` across IM/EGC/AGC, using directional-up cross-stage genesets (10% detection, >=1 or >=0.5 expression gain), `aupr_corrected` ligand ranking, ligand-target and receptor-activity tables, plus ligand-receptor prior heatmaps, ligand-activity barplots and ligand-target heatmaps (Browaeys et al., Nat Methods 2020). No standalone panel in the final figures.
- `Script3_cellchat_epi_mast_adjacent_permutation_test.R`: cell-level conditional label-permutation test of adjacent-stage changes in epithelial-mast-cell communication (SG in object/file names = NAG in the manuscript). For each of the five adjacent stage pairs, cells of a given cell type from the two stages are pooled and stage labels are reassigned at random 1,000 times (stage sizes fixed); communication probabilities are recomputed under every permutation with the same CellChat estimator (group-level triMean expression, Hill function, co-receptor, agonist and antagonist terms) and summed over sender-receiver subtype combinations. The two-sided empirical P value of the change is (1 + number of permutations with |delta| >= |delta_obs|)/1,001, with Benjamini-Hochberg adjustment across ligand-receptor pairs within each direction and comparison (q < 0.05). Recomputed observed strengths reproduce each object's `net$prob` exactly (max |diff| < 1e-14). Of 1,262 ligand-receptor pairs, 59 had non-zero strength in at least one of the two stages and were tested; 44 changes were significant, and 26 of the 32 changes meeting the effect-size thresholds of the Methods were also significant. Outputs: `Script3_cellchat_epi_mast_adjacent_permutation_significant_pairs.tsv` and `Script3_cellchat_epi_mast_adjacent_permutation_counts.tsv` (plus optional `PERM_*.csv` tables written at run time). No standalone panel in the final figures.

### H Spatial_RCTD
- `Script1_spatial_rctd.R`: RCTD spatial deconvolution (Cable et al., Nat Biotechnol 2022) of 10x Visium data using the annotated scRNA-seq object as reference (`Reference`, `n_max_cells = 2000`, `min_UMI = 500`; `create.RCTD` with `max_cores = 8`, `gene_cutoff = 0.000125`, `fc_cutoff = 0.5`). Runs `doublet` and/or `full` mode, exports per-spot cell-type calls (`_spot_celltype.xls`) and normalized cell-type weights (`_weight_proportion.xls`), with spatial cell-type maps, per-cell-type weight plots and a cell-type weight pie chart; optional marker spatial plots. Final-figure correspondence is not specified here. Input paths are CLI arguments and the `SpatialPlot_v5.R` helper is given via `SPATIAL_PLOT_SCRIPT`.

## Figure-to-code correspondence summary

Panels with **no corresponding script** in this directory:
- Fig. 2: H&E, cell-type and Niche spatial maps, Optimal K = 8, CN1-CN8 streamplot and composition, spatial communication heatmap.
- Fig. 3i left: epithelial 12-subtype UMAP (the NATURE_PAL colour scheme differs from the trajectory scripts).
- Fig. 4 small inset a-e: immune-subtype UMAPs; inset j: composition streamplots.
- Extended Data Fig. S1c: displayed 14-type marker dotplot; S1d: snRNA 14-type proportion barplot.
- Extended Data Fig. S2: spatial gene dotplot, CN1-CN8 composition and streamplots.
- Extended Data Fig. S3a left: 11-epithelial-subtype marker dotplot.
- Extended Data Fig. S4 j-m: four immune/stromal marker dotplots.
- Extended Data Fig. S5a: stromal/endothelial UMAP and marker dotplot; S5c: composition streamplot; S5d: mean cell number per sample barplot.
- Fig. 5: clinical survival and immunostaining panels.

Scripts whose outputs are **not used in any final figure** (retained because
they support the Methods workflow): `A/qc_and_doublet.R`, `A/decontx.R`,
`B/scanvi.py`, `C/annotation_umap.R`, `C/stacked_composition_barplot.R`,
`D/Script1_infercnv_run.R`, `G/Script1_cellchat.R`, `G/Script2_nichenet.R`,
plus the diagnostic UMAP/score-map/zoom-in outputs of
`integration_benchmark.py` and `Cytotrace2.R`.

## Notes

- The LR-TF-target regulatory-network analysis described in the Methods has no
  standalone final analysis script in the submitted source directory; therefore
  no code directory is created for it.
- The GSVA pathway analysis described in the Methods is likewise represented by
  no dedicated script in this repository; the mast-cell GSVA scores were
  computed on sample-level pseudobulk profiles (TMM-normalised log-CPM, GSVA
  `method = "gsva"`, `kcdf = "Gaussian"`) and modelled with limma
  (`lmFit` + `eBayes`, `~ stage index + platform`).
- Integration and annotation follow a single consistent scVI -> scANVI workflow:
  (1) the unsupervised scVI latent space is used for major cell-subtype clustering
  and annotation; (2) scANVI is initialized from the trained scVI model and
  supervised by those Stage-1 major-subtype labels; and (3) within each major
  subtype, subclustering and marker-based manual curation in the resulting
  scANVI latent space yield the fine `celltype_L2` annotations. `celltype_L2`
  is an output of Stage 2/3 only and is never an input to scVI or scANVI.
  Harmony is included in the integration benchmark comparison only; downstream
  clustering, fine annotation and all downstream analyses use the unified
  scVI/scANVI workflow.
- No credentials, hostnames, IP addresses, or absolute local paths are included.
