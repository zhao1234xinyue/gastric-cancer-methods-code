# ============================================
# FastMNN integration embedding (submission version)
# Corresponds to Methods section 2: FastMNN batch correction.
# ============================================
library(batchelor)
library(Seurat)
library(SingleCellExperiment)
library(BiocParallel)

# Configure through environment variables:
#   BENCH_BASE  benchmark working directory
#   BENCH_CORES number of cores (default 16)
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
annot_path <- file.path(out_dir, "data", "celltype_L2_barcode_annotation.csv")

cat("=== Loading data ===\n")
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\n")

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
colData(sce)$batch <- as.character(seu$orig.ident)

cat("=== Running fastMNN ===\n")
bpparam <- MulticoreParam(ncores)
out <- fastMNN(sce, batch = colData(sce)$batch, k = 20, d = 50, BPPARAM = bpparam)

emb <- reducedDim(out, "corrected")
rownames(emb) <- colnames(sce)
write.csv(emb, file.path(res_dir, "FastMNN_emb.csv"))
cat("Saved embedding:", dim(emb)[1], "x", dim(emb)[2], "\n")

cat("=== FastMNN completed ===\n")
