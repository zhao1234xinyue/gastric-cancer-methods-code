# ============================================================
# 任务98: pheatmap 分支表达量热图 + 模块功能富集
# 逻辑 (替代 monocle3 plot_genes_branched_heatmap):
#   1) 定义 IM 分支 vs 癌(增殖/EMT) 分支 (基于分支得分差)
#   2) 分支差异基因 (Wilcoxon, 按分支得分差 top 基因)
#   3) 按 pseudotime bin 构建 基因×bin 表达矩阵 (z-score)
#   4) pheatmap 行聚类 → cutree 分模块
#   5) 每个模块 enrichGO(BP) → p.adjust 最显著前 3 个功能注释标注在旁
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(pheatmap); library(ggplot2); library(dplyr); library(tidyr)
  library(clusterProfiler); library(org.Hs.eg.db); library(RColorBrewer)
})
set.seed(42)
OUTPUT_ROOT <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
IM_GENES <- c("CDX2","KRT20","FABP1","GPA33","CA1","MUC2")
PROLIF_GENES <- c("MKI67","TOP2A","PCNA","CENPF","UBE2C","CKS1B")

run <- function(dataset_name, seurat_path, out_subdir) {
  out_dir <- file.path(OUTPUT_ROOT, out_subdir)
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  cat("\n=====", dataset_name, "=====\n")
  obj <- readRDS(seurat_path)
  md <- obj@meta.data
  pt <- obj$monocle3_pseudotime
  keep <- is.finite(pt)
  cat("finite:", sum(keep), "/", ncol(obj), "\n")
  counts <- GetAssayData(obj, layer="counts")
  expr_log <- as.matrix(log1p(counts[, keep]))
  ptv <- pt[keep]

  # 分支得分
  im_g <- intersect(IM_GENES, rownames(expr_log))
  pr_g <- intersect(PROLIF_GENES, rownames(expr_log))
  im_score <- colMeans(expr_log[im_g, , drop=FALSE])
  pr_score <- colMeans(expr_log[pr_g, , drop=FALSE])
  branch_score <- im_score - pr_score   # >0 IM倾向, <0 增殖/癌倾向
  brk <- c("IM_branch"=ifelse(branch_score > 0, "IM_branch", "Cancer_branch"))

  # 分支差异基因: 用秩相关 (基因表达 vs branch_score 的绝对值) 选驱动基因
  cat("Selecting branch-associated genes (|Spearman r| top 800)...\n")
  cors <- apply(expr_log, 1, function(g) suppressWarnings(cor(g, branch_score, method="spearman")))
  genes_sel <- names(sort(abs(cors), decreasing=TRUE))[1:min(800, length(cors))]
  genes_sel <- genes_sel[!is.na(genes_sel)]

  # 按 pseudotime 排序构建 基因×bin 矩阵 (40 bins)
  NB <- 40
  brks <- seq(min(ptv), max(ptv), length.out=NB+1)
  bin <- cut(ptv, breaks=brks, labels=FALSE, include.lowest=TRUE)
  mat <- sapply(1:NB, function(k) {
    j <- which(bin==k)
    if (length(j)==0) return(rep(NA, length(genes_sel)))
    rowMeans(expr_log[genes_sel, j, drop=FALSE])
  })
  rownames(mat) <- genes_sel
  colnames(mat) <- round((brks[-1]+brks[-NB])/2, 1)
  # z-score per gene
  mat_z <- t(scale(t(mat)))

  # pheatmap (行聚类)
  ph <- pheatmap(mat_z, cluster_cols=FALSE, clustering_method="ward.D2",
                 color=colorRampPalette(c("#2166AC","white","#E64A19"))(100),
                 breaks=seq(-2, 2, length.out=101),
                 main=paste0(dataset_name, " branch-associated gene modules along pseudotime"),
                 fontsize=6, fontsize_row=3, fontsize_col=6,
                 cutree_rows=5,
                 filename=file.path(out_dir, paste0(dataset_name, "_branch_heatmap.png")),
                 width=7, height=12)
  pdf(file.path(out_dir, paste0(dataset_name, "_branch_heatmap.pdf")), width=7, height=12)
  pheatmap(mat_z, cluster_cols=FALSE, clustering_method="ward.D2",
           color=colorRampPalette(c("#2166AC","white","#E64A19"))(100),
           breaks=seq(-2, 2, length.out=101),
           main=paste0(dataset_name, " branch-associated gene modules along pseudotime"),
           fontsize=6, fontsize_row=3, fontsize_col=6, cutree_rows=5)
  dev.off()

  # 行聚类 → 模块
  hc <- hclust(dist(mat_z), method="ward.D2")
  nmod <- 5
  modules <- cutree(hc, k=nmod)
  mod_df <- data.frame(gene=names(modules), module=paste0("M", modules))
  write.csv(mod_df, file.path(out_dir, paste0(dataset_name, "_branch_gene_modules.csv")), row.names=FALSE)

  # 每个模块富集分析
  cat("\nGO enrichment per module (BP, top3 p.adjust):\n")
  enrich_out <- list()
  for (m in unique(mod_df$module)) {
    gs <- mod_df$gene[mod_df$module==m]
    cat("Module", m, ": ", length(gs), "genes\n")
    if (length(gs) < 10) { cat("  <10 genes, skip\n"); next }
    eg <- tryCatch(enrichGO(gene=gs, OrgDb=org.Hs.eg.db, keyType="SYMBOL",
                            ont="BP", pAdjustMethod="BH",
                            pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE),
                   error=function(e) NULL)
    if (is.null(eg) || nrow(as.data.frame(eg))==0) { cat("  no enrichment\n"); next }
    res <- as.data.frame(eg)
    res <- res[order(res$p.adjust), ]
    top3 <- head(res, 3)
    cat("  Top3:\n")
    for (i in seq_len(nrow(top3))) {
      cat(sprintf("    %s (p.adj=%.2e)\n", top3$Description[i], top3$p.adjust[i]))
    }
    top3$module <- m
    enrich_out[[m]] <- top3
  }
  if (length(enrich_out)>0) {
    all_enrich <- do.call(rbind, enrich_out)
    write.csv(all_enrich, file.path(out_dir, paste0(dataset_name, "_branch_module_enrichment_top3.csv")), row.names=FALSE)
  }
  # 模块基因的 IM/增殖方向
  mod_orient <- mod_df %>% mutate(
    direction = ifelse(cors[gene] > 0, "IM", "Cancer/EMT"))
  orient_tab <- table(mod_orient$module, mod_orient$direction)
  cat("\nModule direction (IM vs Cancer/EMT gene count):\n")
  print(orient_tab)
  write.csv(as.data.frame.matrix(orient_tab),
            file.path(out_dir, paste0(dataset_name, "_branch_module_direction.csv")))
  cat("Done:", dataset_name, "\n")
}

run("scRNA", file.path(OUTPUT_ROOT, "scRNA_Monocle3/scRNA_seurat_with_monocle3.rds"), "scRNA_branch_heatmap")
sn_v2 <- file.path(OUTPUT_ROOT, "snRNA_Monocle3_v2/snRNA_seurat_with_monocle3.rds")
if (file.exists(sn_v2)) {
  run("snRNA", sn_v2, "snRNA_branch_heatmap")
} else {
  cat("snRNA v2 not ready yet, will rerun after monocle3 redo.\n")
}
cat("\n=== DONE ===\n")
