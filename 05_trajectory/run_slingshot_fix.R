# ============================================================
# 修复 slingshot 根: 尝试用字符 clusterLabels + start.clus 强制根=Mucous_Neck(cluster 9)
# 验证: 各谱系伪时间中, Mucous_Neck 应最小
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(slingshot); library(SingleCellExperiment); library(dplyr)
})
base <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
obj <- readRDS(file.path(base, "scRNA_Monocle3/scRNA_seurat_with_monocle3.rds"))
md <- obj@meta.data
cluster_col <- "RNA_snn_res.0.5"
umap_coords <- Embeddings(obj, "umap"); colnames(umap_coords) <- c("UMAP_1","UMAP_2")
counts <- GetAssayData(obj, layer="counts")
focus <- intersect(c("PGC","MKI67","CDX2","MUC5AC","TFF1"), rownames(counts))
sce <- SingleCellExperiment(assays=list(counts=counts[focus,]), colData=md, reducedDims=list(UMAP=umap_coords))
# clusterLabels 用字符向量 (不用 factor)
colData(sce)$cluster <- as.character(md[[cluster_col]])
root_cell <- names(which.min(obj$cytotrace_score))
root_cluster <- as.character(md[root_cell, cluster_col])
cat("root cluster:", root_cluster, "\n")

sds <- slingshot(sce, clusterLabels="cluster", reducedDim="UMAP",
                 start.clus=root_cluster, allow.breaks=FALSE)
saveRDS(sds, file.path(base, "scRNA_tradeSeq/scRNA_slingshot_sds_fixed.rds"))

cat("lineages:", length(slingLineages(sds)), "\n")
pt <- slingPseudotime(sds)
cat("\n=== 修复后各谱系伪时间中位 (Mucous_Neck 应最小) ===\n")
for (j in seq_len(ncol(pt))) {
  med <- tapply(pt[,j], md$celltype_v26, median, na.rm=TRUE)
  ms <- sort(med)
  cat(sprintf("  L%d: min=%s(%.2f) | Mucous_Neck=%.2f Proliferating=%.2f\n",
              j, names(ms)[1], ms[1], med["Mucous_Neck"], med["Proliferating"]))
}
cat("\n=== fix done ===\n")
