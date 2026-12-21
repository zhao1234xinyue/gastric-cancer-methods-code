# Script 2: Ambient RNA removal with DecontX
# Corresponds to Methods section 1.
# Environment: R, celda 1.26.0.
# DecontX is run separately per sample; the background profile and
# contamination rate are estimated independently for each sample.

suppressPackageStartupMessages({
  library(Seurat)
  library(celda)
  library(SingleCellExperiment)
  library(Matrix)
})

set.seed(42)
seu <- readRDS("merged_qc.rds")
DefaultAssay(seu) <- "RNA"

corrected <- list()
contamination <- list()

for (s in unique(seu$orig.ident)) {
  sub <- subset(seu, cells = colnames(seu)[seu$orig.ident == s])
  counts <- GetAssayData(sub, assay = "RNA", layer = "counts")
  sce <- SingleCellExperiment(list(counts = counts))
  sce_d <- decontX(sce, maxIter = 200)

  corrected[[s]] <- assay(sce_d, "decontXcounts")
  contamination[[s]] <- colData(sce_d)$decontX_contamination
}

# Assemble corrected counts back into the Seurat object
cnt_corr <- do.call(cbind, corrected)
cnt_corr <- cnt_corr[, colnames(seu)]
seu[["decontX"]] <- CreateAssay5Object(counts = cnt_corr)
seu$decontX_contamination <- unlist(contamination)[colnames(seu)]

saveRDS(seu, "merged_decontx.rds")
