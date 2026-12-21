# Script 2: Slingshot lineage inference on the integrated UMAP.
# Corresponds to Methods section 6.
# Environment: R, slingshot, Seurat, SingleCellExperiment.

suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(Seurat)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) >= 1) args[1] else "scRNA"
stage   <- if (length(args) >= 2) args[2] else "AGC"
input_rds <- Sys.getenv("EPI_RDS", "epi_with_umap.rds")
out_root  <- Sys.getenv("SLINGSHOT_OUT", "slingshot_out")
out_dir <- file.path(out_root, paste0(dataset, "_", stage))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(input_rds)
keep <- as.character(obj$Group) == stage
obj <- obj[, keep]

cl <- as.character(obj$celltype_v26)
cl[cl == "Proliferating"] <- "Stem cells"
cl[cl == "PitIM_KRT17"] <- "KRT17_cancer cells"
cl[cl == "IM_enterocyte"] <- "FABP1_enterocytes"
cl[cl == "Pit_Classic"] <- "PMC"
cl[cl == "Pit_inflamed"] <- "Inflamed_PMC"

if (dataset == "snRNA" && stage == "Normal") {
  drop <- c("FABP1_enterocytes", "KRT17_cancer cells", "SPEM", "Goblet")
  keep2 <- !cl %in% drop
  obj <- obj[, keep2]
  cl <- cl[keep2]
}

rd <- as.matrix(obj@reductions$umap@cell.embeddings)
cluster <- as.character(obj$seurat_clusters)
keep3 <- !is.na(cluster) & cluster != "" & !is.na(cl) & cl != ""
rd <- rd[keep3, , drop = FALSE]; cl <- cl[keep3]; cluster <- cluster[keep3]
cnt <- table(cluster)
keep4 <- cluster %in% names(cnt)[cnt >= 3]
rd <- rd[keep4, , drop = FALSE]; cl <- cl[keep4]; cluster <- cluster[keep4]

sce <- SingleCellExperiment(colData = DataFrame(cluster = factor(cluster), celltype = cl))
reducedDims(sce) <- SimpleList(UMAP = rd)
root_cluster <- names(which.max(table(factor(cluster[cl == "Stem cells"]))))
sce <- slingshot(sce, clusterLabels = "cluster", start.clus = root_cluster,
                 reducedDim = "UMAP", use.median = TRUE)

pt <- slingPseudotime(sce)
out <- data.frame(cell = rownames(rd), celltype = cl,
                  Group = stage, as.data.frame(pt))
write.csv(out, file.path(out_dir, paste0(dataset, "_", stage, "_pseudotime.csv")),
          row.names = FALSE)
saveRDS(sce, file.path(out_dir, paste0(dataset, "_", stage, "_slingshot.rds")))
