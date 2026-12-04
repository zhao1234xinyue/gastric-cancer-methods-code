#!/usr/bin/env Rscript
# ============================================================
# CytoTRACE2 结果重绘 (v4)
# 修改点:
#   1. UMAP 使用 epi_subtype 的原始 UMAP (源自 epi_step6_L2_v28_fixed.rds,
#      通过 barcode 匹配补到 CT2 对象), 不再用重算的 umap_ct2
#   2. across_groups: 每个细胞亚型分面, 面板内两两 Group Wilcoxon + BH 校正,
#      用 stat_pvalue_manual 标注括号星号
#   3. Nature 要求: 尺寸/颜色/点大小
# 输出: 覆盖 epi_trajectory_20260822/{scRNA,snRNA}_CT2/
# ============================================================
options(stringsAsFactors = FALSE)
set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  library(viridisLite)
  library(RColorBrewer)
})

OUTPUT_ROOT <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
EPI_UMAP_RDS <- file.path(OUTPUT_ROOT, "epi_subtype_with_umap.rds")

short_map <- c("Normal"="Normal","Adjacent normal gastric mucosa"="Adjacent",
               "Superficial Gastritis"="SG","Chronic atrophic gastritis"="CAG",
               "Intestinal Metaplasia"="IM","Early cancer"="EGC","Advanced cancer"="AGC")
STAGE_COLS <- c("Normal"="#b0bec5","Adjacent"="#cfd8dc","SG"="#9aa0a6",
                "CAG"="#E8B4D8","IM"="#F4A6C0","EGC"="#F47C5A","AGC"="#E64A19")

theme_nature <- function(base_size=10, base_family="") {
  theme_minimal(base_size=base_size, base_family=base_family) +
    theme(
      panel.grid.major = element_line(color="grey90", linewidth=0.3),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color="black", linewidth=0.5),
      axis.ticks = element_line(color="black", linewidth=0.5),
      axis.text = element_text(color="black", size=8),
      axis.title = element_text(size=9, face="bold"),
      legend.position = "right",
      legend.key.size = unit(0.3, "cm"),
      legend.text = element_text(size=7),
      legend.title = element_text(size=8, face="bold"),
      plot.title = element_text(size=11, face="bold", hjust=0.5),
      plot.subtitle = element_text(size=9, hjust=0.5, color="grey30"),
      panel.background = element_rect(fill="white", color=NA),
      plot.background = element_rect(fill="white", color=NA)
    )
}
save_nature <- function(p, name, w=183, h=110, dir) {
  ggsave(file.path(dir, paste0(name, ".png")), p, width=w, height=h,
         units="mm", dpi=300, bg="white")
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width=w, height=h,
         units="mm", bg="white")
}

# 两两 Wilcoxon + BH 校正 + 括号 y 位置
make_pval_df <- function(sub, stages) {
  pairs <- combn(stages, 2, simplify=FALSE)
  rows <- lapply(pairs, function(p) {
    x <- sub$score[sub$Group_short == p[1]]
    y <- sub$score[sub$Group_short == p[2]]
    pv <- if (length(x)<2 || length(y)<2) NA else {
      if (length(unique(c(x,y)))<2) 1 else suppressWarnings(wilcox.test(x,y)$p.value)
    }
    data.frame(group1=p[1], group2=p[2], p=pv)
  })
  dfp <- do.call(rbind, rows)
  dfp$p.adj <- p.adjust(dfp$p, method="BH")
  dfp$sig <- ifelse(is.na(dfp$p.adj) | dfp$p.adj>=0.05, "",
             ifelse(dfp$p.adj<0.001,"***", ifelse(dfp$p.adj<0.01,"**","*")))
  dfp <- dfp[dfp$sig != "", ]
  if (nrow(dfp) == 0) return(dfp)
  ymax <- max(tapply(sub$score, sub$Group_short, max, na.rm=TRUE))
  step <- max(ymax * 0.10, 0.01)
  dfp$y.position <- ymax + seq_len(nrow(dfp)) * step
  dfp
}

replot_ct2 <- function(dataset_name, ct2_rds_path, umap_src_rds, out_dir) {
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  message("\n===== Replot ", dataset_name, " (original UMAP) =====")
  seurat_obj <- readRDS(ct2_rds_path)
  md <- seurat_obj@meta.data
  message("CT2 cells: ", ncol(seurat_obj))

  # 从 epi 对象提取原始 UMAP 坐标 (barcode 匹配)
  epi_umap_obj <- readRDS(umap_src_rds)
  umap_src <- Embeddings(epi_umap_obj, "umap")
  common <- intersect(colnames(seurat_obj), rownames(umap_src))
  message("Original UMAP matched: ", length(common), " / ", ncol(seurat_obj))
  umap_sub <- umap_src[colnames(seurat_obj), , drop=FALSE]
  colnames(umap_sub) <- c("UMAP_1", "UMAP_2")
  seurat_obj[["umap"]] <- CreateDimReducObject(embeddings=as.matrix(umap_sub),
                                               key="UMAP_", assay=DefaultAssay(seurat_obj))

  all_ct <- sort(unique(md$celltype_v26)); all_ct <- all_ct[!is.na(all_ct)]
  n_ct <- length(all_ct)
  ct_colors <- if (n_ct <= 12) brewer.pal(max(n_ct,3),"Set3") else c(brewer.pal(12,"Set3"),brewer.pal(12,"Paired"))[1:n_ct]
  names(ct_colors) <- all_ct
  stage_levels <- levels(md$Group_short)
  stage_cols <- STAGE_COLS[stage_levels]

  score <- seurat_obj$cytotrace_score
  plot_df <- data.frame(
    UMAP1 = umap_sub[,1], UMAP2 = umap_sub[,2],
    score = score,
    celltype = md$celltype_v26,
    Group_short = md$Group_short
  )
  plot_df <- plot_df[order(plot_df$score), ]

  # ---------- UMAP 图 (原始 umap) ----------
  p1 <- ggplot(plot_df, aes(x=UMAP1, y=UMAP2, color=score)) +
    geom_point(size=0.25, alpha=0.6, shape=16) +
    scale_color_viridis_c(option="C", limits=c(0,0.5), oob=scales::squish,
                          name="CytoTRACE2\nscore") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.text=element_text(size=7), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " CytoTRACE2 score (capped 0.5)"))
  save_nature(p1, paste0(dataset_name, "_umap_cytotrace2_capped0.5"), w=100, h=95, dir=out_dir)

  p1b <- ggplot(plot_df, aes(x=UMAP1, y=UMAP2, color=score)) +
    geom_point(size=0.25, alpha=0.6, shape=16) +
    scale_color_viridis_c(option="C", name="CytoTRACE2\nscore") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.text=element_text(size=7), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " CytoTRACE2 score (full range)"))
  save_nature(p1b, paste0(dataset_name, "_umap_cytotrace2_full"), w=100, h=95, dir=out_dir)

  p2 <- ggplot(plot_df, aes(x=UMAP1, y=UMAP2, color=celltype)) +
    geom_point(size=0.25, alpha=0.6, shape=16) +
    scale_color_manual(values=ct_colors, name="Cell type") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.key.size=unit(0.4,"cm"),
          legend.text=element_text(size=6.5), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " UMAP by cell type"))
  save_nature(p2, paste0(dataset_name, "_umap_celltype"), w=120, h=95, dir=out_dir)

  p3 <- ggplot(plot_df, aes(x=UMAP1, y=UMAP2, color=Group_short)) +
    geom_point(size=0.25, alpha=0.6, shape=16) +
    scale_color_manual(values=stage_cols, name="Group") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.key.size=unit(0.4,"cm")) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " UMAP by group"))
  save_nature(p3, paste0(dataset_name, "_umap_group"), w=120, h=95, dir=out_dir)

  # ---------- celltype × Group 进展图: 分面 + 两两显著性 ----------
  stage_df <- data.frame(cell=rownames(md), celltype=md$celltype_v26,
                         Group_short=md$Group_short, score=score)
  stage_df$celltype <- factor(stage_df$celltype, levels=all_ct)
  stage_df$Group_short <- factor(stage_df$Group_short, levels=stage_levels)

  pval_all <- list()
  for (ct in all_ct) {
    dfp <- make_pval_df(stage_df[stage_df$celltype == ct, ], stage_levels)
    if (nrow(dfp) > 0) { dfp$celltype <- ct; pval_all[[ct]] <- dfp }
  }
  pval_df <- if (length(pval_all)>0) do.call(rbind, pval_all) else NULL

  p4 <- ggplot(stage_df, aes(x=Group_short, y=score, fill=Group_short)) +
    geom_violin(trim=TRUE, scale="width", linewidth=0.2) +
    geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.25) +
    scale_fill_manual(values=stage_cols, name=NULL) +
    facet_wrap(~celltype, ncol=4, scales="free_y") +
    labs(x=NULL, y="CytoTRACE2 score",
         title=paste0(dataset_name, " CytoTRACE2 score across disease groups by cell type"),
         subtitle="Wilcoxon rank-sum test, pairwise BH-adjusted (* P<0.05, ** P<0.01, *** P<0.001)") +
    theme_nature() +
    theme(strip.text=element_text(size=8, face="bold"),
          axis.text.x=element_text(angle=45, hjust=1, size=7),
          legend.position="none",
          panel.spacing=unit(0.35,"cm"))
  if (!is.null(pval_df) && nrow(pval_df) > 0) {
    p4 <- p4 + stat_pvalue_manual(pval_df, label="sig", y.position="y.position",
                                  size=2.6, bracket.size=0.3, tip.length=0.01)
  }
  save_nature(p4, paste0(dataset_name, "_cytotrace2_by_celltype_across_groups"),
              w=183, h=130, dir=out_dir)

  # ---------- 每个 celltype 单独一张图 ----------
  for (ct in all_ct) {
    sub <- stage_df[stage_df$celltype == ct, ]
    dfp <- make_pval_df(sub, stage_levels)
    pct <- ggplot(sub, aes(x=Group_short, y=score, fill=Group_short)) +
      geom_violin(trim=TRUE, scale="width", linewidth=0.2) +
      geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.25) +
      scale_fill_manual(values=stage_cols, name=NULL) +
      scale_y_continuous(expand=expansion(mult=c(0.02, 0.35))) +
      labs(x=NULL, y="CytoTRACE2 score",
           title=paste0(dataset_name, " | ", ct),
           subtitle="Wilcoxon, pairwise BH-adjusted") +
      theme_nature() +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=8),
            legend.position="none")
    if (nrow(dfp) > 0) {
      pct <- pct + stat_pvalue_manual(dfp, label="sig", y.position="y.position",
                                      size=2.8, bracket.size=0.3, tip.length=0.01)
    }
    safe <- gsub("[^A-Za-z0-9_+.-]", "_", ct)
    save_nature(pct, paste0(dataset_name, "_cytotrace2_by_group_", safe),
                w=110, h=95, dir=out_dir)
  }

  message("Done: ", dataset_name)
}

replot_ct2("scRNA", file.path(OUTPUT_ROOT,"scRNA_CT2","scRNA_seurat_with_CT2.rds"),
           EPI_UMAP_RDS, file.path(OUTPUT_ROOT,"scRNA_CT2"))
replot_ct2("snRNA", file.path(OUTPUT_ROOT,"snRNA_CT2","snRNA_seurat_with_CT2.rds"),
           EPI_UMAP_RDS, file.path(OUTPUT_ROOT,"snRNA_CT2"))

message("\n=== DONE: Replot v4 ===\n")
