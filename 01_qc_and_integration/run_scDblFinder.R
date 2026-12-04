# scDblFinder 正式 doublet 检测: 按样本(barcode)逐样本跑, 自动估算每样本双联率(dbr)
suppressPackageStartupMessages({
  library(Seurat); library(scDblFinder); library(SingleCellExperiment); library(BiocParallel)
})
setwd("/home/argo/谷雨26暑假任务/Immune/cell_percent")

seu <- readRDS("anno_celltype_L2_clean_final.rds")
meta <- seu@meta.data
sc <- meta$Dataset_type == "scRNA_seq"
sm <- meta$orig.ident[sc]
cat("scRNA cells:", sum(sc), " samples:", length(unique(sm)), "\n")

res <- list()
for (s in unique(sm)) {
  idx <- which(sc & meta$orig.ident == s)
  n <- length(idx)
  if (n < 30) {
    res[[s]] <- data.frame(barcode = rownames(meta)[idx], score = NA, class = "singlet",
                           n_cells = n, dbr = NA, stringsAsFactors = FALSE)
    cat(sprintf("[%s] n=%d too small -> singlet\n", s, n))
    next
  }
  tryCatch({
    sub <- seu[, idx]
    sce <- as.SingleCellExperiment(sub, assay = "RNA")
    # 自动 dbr (按样本细胞数估算), 正式 doublet 检测
    sce <- scDblFinder(sce, BPPARAM = MulticoreParam(4))
    dbr_val <- metadata(sce)$dbr
    if (is.null(dbr_val)) dbr_val <- NA
    score_v <- sce$scDblFinder.score
    class_v <- as.character(sce$scDblFinder.class)
    if (is.null(score_v)) score_v <- rep(NA, ncol(sce))
    if (is.null(class_v)) class_v <- rep("singlet", ncol(sce))
    res[[s]] <- data.frame(barcode = colnames(sce),
                           score = score_v,
                           class = class_v,
                           n_cells = n, dbr = dbr_val, stringsAsFactors = FALSE)
    nd <- sum(res[[s]]$class == "doublet")
    cat(sprintf("[%s] n=%d doublets=%d (%.1f%%) dbr=%.3f\n", s, n, nd, 100*nd/n, dbr_val))
    rm(sub, sce); gc()
  }, error = function(e) {
    cat(sprintf("[%s] ERROR: %s\n", s, conditionMessage(e)))
    res[[s]] <<- data.frame(barcode = rownames(meta)[idx], score = NA, class = "ERROR",
                            n_cells = n, dbr = NA, stringsAsFactors = FALSE)
  })
}

df <- do.call(rbind, res)
rownames(df) <- NULL
write.csv(df, "scDblFinder_results.csv", row.names = FALSE)
cat("total doublets:", sum(df$class == "doublet"), " (", sprintf("%.2f%%", 100*sum(df$class=="doublet")/nrow(df)), ")\n")
saveRDS(df, "scDblFinder_results.rds")
cat("DONE_DOUBLET\n")
