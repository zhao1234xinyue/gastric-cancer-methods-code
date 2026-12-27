# ============================================
# FastMNN integration embedding (submission version)
# Figure correspondence: Extended Data Fig. S1b (FastMNN row of the scIB
# 7-method benchmark heatmap); the embedding itself is not plotted separately.
# Shared batch: BENCH_BATCH_COLUMNS (default orig.ident,Datasets_type)
#   -> colData(sce)$batch, identical to _batch_combined in
#   integration_benchmark.py and seu$batch_combined in seurat_rpca.R.
# ============================================
library(batchelor)
library(Seurat)
library(SingleCellExperiment)
library(BiocParallel)

# Configure through environment variables:
#   BENCH_BASE            benchmark working directory
#   BENCH_BATCH_COLUMNS   comma-separated technical batch columns
#   BENCH_CORES           number of cores (default 16)
out_dir <- Sys.getenv("BENCH_BASE", unset = ".")
if (out_dir == ".") {
  stop("Set BENCH_BASE to the batch_benchmark working directory")
}
res_dir <- file.path(out_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- as.integer(Sys.getenv("BENCH_CORES", unset = "16"))

rds_path <- Sys.getenv(
  "BENCH_MERGED_RDS",
  unset = file.path(dirname(out_dir), "merged_with_clinical.rds")
)
# Barcode whitelist only (the cell-type label column is never read or used).
annot_path <- file.path(out_dir, "data", "celltype_L2_barcode_annotation.csv")

cat("=== Loading data ===\n")
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\n")

batch_cols <- trimws(strsplit(Sys.getenv("BENCH_BATCH_COLUMNS",
                                         unset = "orig.ident,Datasets_type"), ",")[[1]])
batch_cols <- batch_cols[nzchar(batch_cols)]
if (length(batch_cols) == 0) stop("BENCH_BATCH_COLUMNS is empty")
for (cc in c(batch_cols, "DF_classification")) {
  if (!cc %in% colnames(seu@meta.data)) stop(paste("Missing meta.data column:", cc))
}

annot <- read.csv(annot_path, stringsAsFactors = FALSE)
keep <- intersect(colnames(seu), annot$barcode)
keep <- intersect(keep, colnames(seu)[seu$DF_classification == "Singlet"])
cat("Retained cells:", length(keep), "\n")
writeLines(keep, file.path(res_dir, "FastMNN_cells.txt"))

DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep)
seu[["SCT"]] <- NULL
seu[["integrated"]] <- NULL

# Merge Seurat v5 layers
cat("=== JoinLayers ===\n")
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
cat("layers:", paste(Layers(seu[["RNA"]]), collapse = ","), "\n")

cat("=== Convert to SCE ===\n")
seu <- NormalizeData(seu, verbose = FALSE)
counts <- GetAssayData(seu, assay = "RNA", layer = "counts")
logdata <- GetAssayData(seu, assay = "RNA", layer = "data")
sce <- SingleCellExperiment(assays = list(counts = counts, logcounts = logdata))
# Shared batch definition from caller-supplied technical batch columns.
batch_parts <- lapply(batch_cols, function(cc) {
  ifelse(is.na(seu@meta.data[[cc]]), "NA", as.character(seu@meta.data[[cc]]))
})
seu$batch_combined <- do.call(paste, c(batch_parts, list(sep = "_")))
colData(sce)$batch <- as.character(seu$batch_combined)

cat("=== Running fastMNN ===\n")
bpparam <- MulticoreParam(ncores)
out <- fastMNN(sce, batch = colData(sce)$batch, k = 20, d = 50, BPPARAM = bpparam)

emb <- reducedDim(out, "corrected")
rownames(emb) <- colnames(sce)
write.csv(emb, file.path(res_dir, "FastMNN_emb.csv"))
cat("Saved embedding:", dim(emb)[1], "x", dim(emb)[2], "\n")

cat("=== FastMNN completed ===\n")
