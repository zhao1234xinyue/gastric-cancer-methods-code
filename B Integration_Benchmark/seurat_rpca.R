# ============================================
# Seurat RPCA integration embedding (submission version)
# Figure correspondence: Extended Data Fig. S1b (RPCA row of the scIB
# 7-method benchmark heatmap); the embedding itself is not plotted separately.
# Shared batch: BENCH_BATCH_COLUMNS (default orig.ident,Datasets_type)
#   -> seu$batch_combined, identical to _batch_combined in
#   integration_benchmark.py and colData(sce)$batch in fastmnn.R.
# ============================================
library(Seurat)
library(dplyr)

# Configure through environment variables:
#   BENCH_BASE            benchmark working directory
#   BENCH_BATCH_COLUMNS   comma-separated technical batch columns
out_dir <- Sys.getenv("BENCH_BASE", unset = ".")
if (out_dir == ".") {
  stop("Set BENCH_BASE to the batch_benchmark working directory")
}
res_dir <- file.path(out_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

batch_benchmark_dir <- file.path(out_dir, "..", "..", "..")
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
writeLines(keep, file.path(res_dir, "SeuratRPCA_cells.txt"))

DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep)
seu[["SCT"]] <- NULL
seu[["integrated"]] <- NULL

# Merge Seurat v5 layers
cat("=== JoinLayers ===\n")
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])

# Shared batch definition from caller-supplied technical batch columns.
batch_parts <- lapply(batch_cols, function(cc) {
  ifelse(is.na(seu@meta.data[[cc]]), "NA", as.character(seu@meta.data[[cc]]))
})
seu$batch_combined <- do.call(paste, c(batch_parts, list(sep = "_")))

cat("=== Split by shared batch:", paste(batch_cols, collapse = " x "), "===\n")
seu_list <- SplitObject(seu, split.by = "batch_combined")
cat("batches:", length(seu_list), "\n")

cat("=== Normalize + HVG + Scale + PCA ===\n")
seu_list <- lapply(seu_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, nfeatures = 4000, verbose = FALSE)
  x <- ScaleData(x, verbose = FALSE)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = 50, verbose = FALSE)
  x
})

cat("=== FindIntegrationAnchors (RPCA) ===\n")
anchors <- FindIntegrationAnchors(
  object.list = seu_list,
  anchor.features = 4000,
  reduction = "rpca",
  dims = 1:50
)

cat("=== IntegrateData ===\n")
seu_integ <- IntegrateData(anchorset = anchors, dims = 1:50)
DefaultAssay(seu_integ) <- "integrated"

cat("=== Scale + PCA ===\n")
seu_integ <- ScaleData(seu_integ, verbose = FALSE)
seu_integ <- RunPCA(seu_integ, npcs = 50, verbose = FALSE)

emb <- Embeddings(seu_integ, reduction = "pca")
write.csv(emb, file.path(res_dir, "SeuratRPCA_emb.csv"))
cat("Saved embedding:", dim(emb)[1], "x", dim(emb)[2], "\n")

cat("=== Seurat RPCA completed ===\n")
