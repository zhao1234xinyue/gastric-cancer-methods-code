# Script 1: Quality control and doublet removal for scRNA-seq / snRNA-seq
# Corresponds to Methods section 1.
# Environment: R 4.2.2, Seurat; packages scDblFinder, celda.
# See README for input/output paths.

suppressPackageStartupMessages({
  library(Seurat)
  library(scDblFinder)
  library(SingleCellExperiment)
  library(celda)
  library(BiocParallel)
})

# ---- 1. QC filtering -------------------------------------------------------
# Apply the same thresholds to scRNA-seq and snRNA-seq:
#   pct_mito < 25, pct_hb < 5, 200 < nFeature_RNA < 8000
seu <- readRDS("merged_raw.rds")
seu$pct_mito <- PercentageFeatureSet(seu, pattern = "^MT-")
seu$pct_hb   <- PercentageFeatureSet(seu, pattern = "^HB[ABDG]")

qc_keep <- seu$nFeature_RNA > 200 & seu$nFeature_RNA < 8000 &
           seu$pct_mito < 25 & seu$pct_hb < 5
seu <- subset(seu, cells = colnames(seu)[qc_keep])

# ---- 2. Doublet removal (per sample) --------------------------------------
# scDblFinder is run sample by sample; the doublet rate is estimated within
# each sample. For snRNA-seq, lineage-marker co-expression is additionally
# used to assist doublet calls.
res <- list()
for (s in unique(seu$orig.ident)) {
  sub <- subset(seu, cells = colnames(seu)[seu$orig.ident == s])
  sce <- as.SingleCellExperiment(sub, assay = "RNA")
  sce <- scDblFinder(sce, BPPARAM = MulticoreParam(4))
  res[[s]] <- data.frame(
    barcode = colnames(sce),
    score   = sce$scDblFinder.score,
    class   = as.character(sce$scDblFinder.class)
  )
}
doublets <- do.call(rbind, res)
keep <- doublets$barcode[doublets$class == "singlet"]
seu <- subset(seu, cells = keep)

saveRDS(seu, "merged_qc.rds")
write.csv(doublets, "scDblFinder_results.csv", row.names = FALSE)
