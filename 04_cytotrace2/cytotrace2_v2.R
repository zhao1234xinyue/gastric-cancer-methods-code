#!/usr/bin/env Rscript
# ============================================================
# CytoTRACE2 分析 (修复版 v2)
# 功能:
#   1. 读取 epi_subtype.rds, 分别对 scRNA / snRNA 上皮细胞计算 CytoTRACE2
#   2. UMAP 得分图 (capped 0.5 + full range)
#   3. 各细胞亚型干性得分箱线图 + Wilcoxon 显著性
#   4. 各细胞亚型随疾病进展的得分图 (参考细胞比例分析格式:
#      x=celltype, fill=Group, scRNA 5 期 / snRNA 6 期, 括号星号)
#   5. 保存 seurat_with_CT2.rds (供 Monocle3 / Slingshot 使用)
# 修复点: 去掉 Arial 字体依赖 (Linux 无该字体导致 invalid font type)
# 输出: trajectory/epi_trajectory_20260822/scRNA_CT2, snRNA_CT2
# ============================================================
options(stringsAsFactors = FALSE)
set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
  library(viridisLite)
  library(RColorBrewer)
  library(ggpubr)
  library(CytoTRACE2)
})

# ---------- 路径 ----------
OUTPUT_ROOT <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
input_rds <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_subtype.rds"
total_rds <- "/home/argo/谷雨26暑假任务/Immune/trajectory/all_finale_celltype_L2.rds"
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)

# ---------- 分组顺序 ----------
sc_order <- c("Superficial Gastritis","Chronic atrophic gastritis",
              "Intestinal Metaplasia","Early cancer","Advanced cancer")
sn_order <- c("Normal","Superficial Gastritis","Chronic atrophic gastritis",
              "Intestinal Metaplasia","Early cancer","Advanced cancer")
short_map <- c("Normal"="Normal","Adjacent normal gastric mucosa"="Adjacent",
               "Superficial Gastritis"="SG","Chronic atrophic gastritis"="CAG",
               "Intestinal Metaplasia"="IM","Early cancer"="EGC","Advanced cancer"="AGC")

# 阶段配色 (与细胞比例分析图一致)
STAGE_COLS <- c("Normal"="#b0bec5","Adjacent"="#cfd8dc","SG"="#9aa0a6",
                "CAG"="#E8B4D8","IM"="#F4A6C0","EGC"="#F47C5A","AGC"="#E64A19")

# ---------- Nature 主题 (去掉 Arial 字体依赖) ----------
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

# 保存尺寸 (Nature 单栏 ~89mm, 双栏 ~183mm; 300dpi)
save_nature <- function(p, name, w=183, h=110, dir) {
  ggsave(file.path(dir, paste0(name, ".png")), p, width=w, height=h,
         units="mm", dpi=300, bg="white")
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width=w, height=h,
         units="mm", bg="white")
}

# ---------- 读取数据 ----------
obj <- readRDS(input_rds)
message("epi object: ", ncol(obj), " cells, ", nrow(obj), " genes")

total_obj <- readRDS(total_rds)
common_genes <- intersect(rownames(obj), rownames(total_obj))
message("Common genes with total object: ", length(common_genes))
obj <- subset(obj, features = common_genes)
rm(total_obj); gc()

# 细胞类型颜色
all_ct <- sort(unique(obj$celltype_v26))
n_ct <- length(all_ct)
if (n_ct <= 12) {
  ct_colors <- brewer.pal(max(n_ct,3), "Set3")
} else {
  ct_colors <- c(brewer.pal(12,"Set3"), brewer.pal(12,"Paired"))[1:n_ct]
}
names(ct_colors) <- all_ct

# ---------- 主分析函数 ----------
run_cytotrace2 <- function(seurat_obj, dataset_name, disease_order, out_subdir) {
  out_dir <- file.path(OUTPUT_ROOT, out_subdir)
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  message("\n===== ", dataset_name, " =====")

  # 过滤 Group
  keep <- seurat_obj$Group %in% disease_order
  seurat_obj <- seurat_obj[, keep]
  md <- seurat_obj@meta.data
  md$Group <- factor(md$Group, levels=disease_order)
  md$Group_short <- factor(short_map[as.character(md$Group)], levels=short_map[disease_order])
  seurat_obj@meta.data <- md
  message("Cells after filtering: ", ncol(seurat_obj))

  # CytoTRACE2
  counts <- GetAssayData(seurat_obj, layer="counts")
  message("Running CytoTRACE2 on ", ncol(seurat_obj), " cells...")
  ct_res <- cytotrace2(counts, species="human", ncores=10)
  score_col <- intersect(c("CytoTRACE2_Score","CT2_score","cytotrace2_score"),
                         colnames(ct_res))[1]
  if (is.na(score_col)) score_col <- grep("core", colnames(ct_res), value=TRUE)[1]
  message("Score column used: ", score_col)
  seurat_obj$cytotrace_score <- ct_res[[score_col]]
  saveRDS(ct_res, file.path(out_dir, paste0(dataset_name, "_cytotrace2_result.rds")))

  score_df <- data.frame(
    cell = rownames(md),
    Group = md$Group,
    Group_short = md$Group_short,
    celltype = md$celltype_v26,
    cytotrace_score = seurat_obj$cytotrace_score,
    stringsAsFactors = FALSE
  )
  write.csv(score_df, file.path(out_dir, paste0(dataset_name, "_cytotrace2_scores.csv")), row.names=FALSE)

  stage_levels <- levels(md$Group_short)
  stage_cols <- STAGE_COLS[stage_levels]

  # ===== 图1: UMAP 得分图 =====
  message("Computing UMAP...")
  seurat_obj <- NormalizeData(seurat_obj, verbose=FALSE)
  seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures=2000, verbose=FALSE)
  hvgs <- VariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj, features=hvgs, verbose=FALSE)
  seurat_obj <- RunPCA(seurat_obj, npcs=30, features=hvgs, verbose=FALSE)
  seurat_obj <- RunUMAP(seurat_obj, dims=1:30, reduction.name="umap_ct2", verbose=FALSE)

  umap_df <- data.frame(
    UMAP1 = Embeddings(seurat_obj,"umap_ct2")[,1],
    UMAP2 = Embeddings(seurat_obj,"umap_ct2")[,2],
    score = seurat_obj$cytotrace_score,
    celltype = seurat_obj$celltype_v26,
    Group_short = seurat_obj$Group_short
  )

  # 按得分排序使高得分点在后
  umap_df <- umap_df[order(umap_df$score), ]

  p1 <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=score)) +
    geom_point(size=0.5, alpha=0.7, shape=16) +
    scale_color_viridis_c(option="C", limits=c(0,0.5), oob=scales::squish,
                          name="CytoTRACE2\nscore") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.text=element_text(size=7), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " CytoTRACE2 score (capped 0.5)"))
  save_nature(p1, paste0(dataset_name, "_umap_cytotrace2_capped0.5"), w=110, h=100, dir=out_dir)

  p1b <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=score)) +
    geom_point(size=0.5, alpha=0.7, shape=16) +
    scale_color_viridis_c(option="C", name="CytoTRACE2\nscore") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.text=element_text(size=7), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " CytoTRACE2 score (full range)"))
  save_nature(p1b, paste0(dataset_name, "_umap_cytotrace2_full"), w=110, h=100, dir=out_dir)

  # UMAP 按细胞类型 (参考用途)
  p1c <- ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=celltype)) +
    geom_point(size=0.5, alpha=0.7, shape=16) +
    scale_color_manual(values=ct_colors, name="Cell type") +
    theme_void() +
    theme(panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA),
          legend.position="right",
          legend.text=element_text(size=6.5), legend.title=element_text(size=8)) +
    coord_fixed(ratio=1) +
    ggtitle(paste0(dataset_name, " UMAP by celltype"))
  save_nature(p1c, paste0(dataset_name, "_umap_celltype"), w=130, h=100, dir=out_dir)

  # ===== 图2: 各细胞亚型干性得分箱线图 =====
  score_df$celltype <- factor(score_df$celltype, levels=all_ct)
  p2 <- ggplot(score_df, aes(x=celltype, y=cytotrace_score, fill=celltype)) +
    geom_boxplot(outlier.size=0.3, linewidth=0.3) +
    scale_fill_manual(values=ct_colors) +
    labs(x=NULL, y="CytoTRACE2 score",
         title=paste0(dataset_name, " CytoTRACE2 score by cell type")) +
    theme_nature() +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=8)) +
    stat_compare_means(method="kruskal.test", label="p.signif",
                       label.x=0.5, label.y=max(score_df$cytotrace_score,na.rm=TRUE)*1.05)
  save_nature(p2, paste0(dataset_name, "_cytotrace2_boxplot_celltype"), w=183, h=110, dir=out_dir)

  # ===== 图3: 按 Group 的干性得分箱线图 =====
  p3 <- ggplot(score_df, aes(x=Group_short, y=cytotrace_score, fill=Group_short)) +
    geom_boxplot(outlier.size=0.3, linewidth=0.3) +
    scale_fill_manual(values=stage_cols) +
    labs(x=NULL, y="CytoTRACE2 score",
         title=paste0(dataset_name, " CytoTRACE2 score across disease groups")) +
    theme_nature() +
    theme(legend.position="none") +
    stat_compare_means(method="kruskal.test", label="p.signif",
                       label.x=0.5, label.y=max(score_df$cytotrace_score,na.rm=TRUE)*1.05)
  save_nature(p3, paste0(dataset_name, "_cytotrace2_boxplot_group"), w=110, h=110, dir=out_dir)

  # ===== 图4: 各细胞亚型随疾病进展 (参考细胞比例分析格式) =====
  # x=celltype, fill=Group, 每个 celltype 内比较各阶段 (vs 首个阶段, Wilcoxon)
  first_stage <- stage_levels[1]
  comparisons <- lapply(stage_levels[-1], function(s) c(first_stage, s))
  p4 <- ggplot(score_df, aes(x=celltype, y=cytotrace_score, fill=Group_short)) +
    geom_violin(trim=TRUE, scale="width", linewidth=0.2, position=position_dodge(0.8)) +
    geom_boxplot(width=0.12, outlier.shape=NA, linewidth=0.25,
                 position=position_dodge(0.8)) +
    scale_fill_manual(values=stage_cols, name=NULL,
                      breaks=stage_levels) +
    labs(x=NULL, y="CytoTRACE2 score",
         title=paste0(dataset_name, " CytoTRACE2 score by cell type across groups"),
         subtitle=paste0("Violin: cells; box: median/IQR; brackets: Wilcoxon vs ",
                         first_stage, " (* P<0.05, ** P<0.01, *** P<0.001)")) +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=8),
          legend.position="top",
          legend.direction="horizontal",
          legend.key.size=unit(0.35,"cm")) +
    stat_compare_means(aes(group=Group_short), method="wilcox.test",
                       label="p.signif", hide.ns=TRUE,
                       comparisons=comparisons, size=2.8)
  save_nature(p4, paste0(dataset_name, "_cytotrace2_by_celltype_across_groups"), w=183, h=130, dir=out_dir)

  # ===== 保存 Seurat 对象 (供 Monocle3/Slingshot) =====
  saveRDS(seurat_obj, file.path(out_dir, paste0(dataset_name, "_seurat_with_CT2.rds")))
  message("Saved: ", dataset_name, "_seurat_with_CT2.rds")
  return(seurat_obj)
}

# ---------- 分别处理 scRNA / snRNA ----------
sc_obj <- subset(obj, Dataset_type == "scRNA_seq")
sn_obj <- subset(obj, Dataset_type == "snRNA_seq")
message("scRNA cells: ", ncol(sc_obj), "; snRNA cells: ", ncol(sn_obj))

if (ncol(sc_obj) > 0) run_cytotrace2(sc_obj, "scRNA", sc_order, "scRNA_CT2")
if (ncol(sn_obj) > 0) run_cytotrace2(sn_obj, "snRNA", sn_order, "snRNA_CT2")

message("\n=== DONE: CytoTRACE2 analysis ===\n")
