# 计算候选 GMC marker 在 GMC/PMC 中的表达，用于选定替代 GKN2 的基因
suppressPackageStartupMessages({ library(Seurat) })
B <- "/var/tmp/单细胞多样本主亚群注释"
seu <- readRDS(file.path(B, "最终版本注释结果/Harmony_v4_filtered_v12b.rds"))
md <- seu@meta.data
ct <- as.character(md$cell_type_final_v12b)
mat <- GetAssayData(seu, assay="RNA", layer="data")
allg <- rownames(mat)

cand <- c("MUC6","TFF2","GKN2","GKN1","FUT9","IL33","GDF15","PIGR","AQP5","SOX2",
          "KRT7","KRT8","MUC13","PHGR1","REG1A","REG3A","LIPF","PGC","PGA4","GIF",
          "TFF1","TFF3","MUC5AC","MUC2","ATP4A","ATP4B","CEACAM5","OLFM4","KRT17","VIM")
present <- intersect(cand, allg)
cat("candidates present:", paste(present, collapse=", "), "\n")
cat("candidates absent :", paste(setdiff(cand, allg), collapse=", "), "\n"); flush.console()

types <- c("GMC","PMC")
res <- list()
for (g in present) {
  expr <- as.numeric(mat[g, ])
  for (t in types) {
    idx <- which(ct == t)
    s <- expr[idx]; s <- s[!is.na(s)]
    res[[length(res)+1]] <- data.frame(gene=g, type=t, avg=mean(s), pct=100*mean(s>0), stringsAsFactors=FALSE)
  }
}
df <- do.call(rbind, res)
write.csv(df, file.path(B, "_s66_gmc_candidates.csv"), row.names=FALSE)
cat("saved candidates\n"); flush.console()
writeLines("OK", file.path(B, "_s66_DONE.flag"))
