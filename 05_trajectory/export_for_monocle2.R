# ============================================================
# 导出上皮细胞 Seurat 对象 → monocle2py 输入
#   counts (2000 HVG) → matrix.mtx + features.tsv + barcodes.tsv
#   metadata → meta.csv (含 celltype_v26, Group)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
f <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822/epi_subtype_with_umap.rds"
outdir <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822/monocle2_epi"
dir.create(outdir, showWarnings = FALSE)

obj <- readRDS(f)
cat("cells:", ncol(obj), " genes:", nrow(obj), "\n")
hvg <- VariableFeatures(obj)
cat("HVG:", length(hvg), "\n")
ct <- GetAssayData(obj, assay = "RNA", layer = "counts")   # Assay5 兼容
ct <- ct[hvg, , drop = FALSE]   # genes × cells
cat("counts dim:", paste(dim(ct), collapse = "x"), "\n")

writeMM(ct, file.path(outdir, "matrix.mtx"))
writeLines(rownames(ct), file.path(outdir, "features.tsv"))
writeLines(colnames(ct), file.path(outdir, "barcodes.tsv"))

# metadata
md <- obj@meta.data
keep_cols <- intersect(c("celltype_v26", "Group", "orig.ident", "L2_annotation", "seurat_clusters"),
                       colnames(md))
meta <- md[, keep_cols, drop = FALSE]
meta$cell <- rownames(meta)
write.csv(meta, file.path(outdir, "meta.csv"), row.names = FALSE)
cat("meta cols:", paste(colnames(meta), collapse = ", "), "\n")
cat("=== DONE ===\n")
