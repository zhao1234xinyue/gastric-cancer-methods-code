# ============================================================
# snRNA 重做 Part A: 合并 SPEM -> Chief_Classic_stress
#   + 重新计算 CytoTRACE2 + 重绘 CT2 图 (原始 UMAP)
# 输出: snRNA_CT2_v2/snRNA_seurat_with_CT2_merged.rds
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(CytoTRACE2); library(ggplot2); library(dplyr); library(tidyr)
  library(RColorBrewer)
})
set.seed(42)
OUTPUT_ROOT <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
SRC <- file.path(OUTPUT_ROOT, "snRNA_Monocle3/snRNA_seurat_with_monocle3.rds")
OUTDIR <- file.path(OUTPUT_ROOT, "snRNA_CT2_v2")
dir.create(OUTDIR, recursive=TRUE, showWarnings=FALSE)

sn_order <- c("Normal","Superficial Gastritis","Chronic atrophic gastritis",
              "Intestinal Metaplasia","Early cancer","Advanced cancer")
short_map <- c("Normal"="Normal","Adjacent normal gastric mucosa"="Adjacent",
               "Superficial Gastritis"="SG","Chronic atrophic gastritis"="CAG",
               "Intestinal Metaplasia"="IM","Early cancer"="EGC","Advanced cancer"="AGC")
STAGE_COLS <- c("Normal"="#b0bec5","Adjacent"="#cfd8dc","SG"="#9aa0a6",
                "CAG"="#E8B4D8","IM"="#F4A6C0","EGC"="#F47C5A","AGC"="#E64A19")

theme_nature <- function(base=7) {
  theme_classic(base_size=base) +
    theme(
      axis.line = element_line(linewidth=0.3, color="black"),
      axis.ticks = element_line(linewidth=0.3, color="black"),
      axis.text = element_text(size=base, color="black"),
      axis.title = element_text(size=base+1, color="black"),
      legend.title = element_text(size=base, face="bold"),
      legend.text = element_text(size=base-1),
      plot.title = element_text(size=base+2, face="bold", hjust=0.5),
      plot.subtitle = element_text(size=base, hjust=0.5, color="grey30"),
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

# ---------- 1. 读取 + 合并 SPEM ----------
obj <- readRDS(SRC)
md <- obj@meta.data
cat("cells:", ncol(obj), "\n")
cat("SPEM cells:", sum(md$celltype_v26=="SPEM"), "-> merge to Chief_Classic_stress\n")
obj$celltype_v26 <- as.character(obj$celltype_v26)
obj$celltype_v26[obj$celltype_v26=="SPEM"] <- "Chief_Classic_stress"
obj$celltype_v26 <- factor(obj$celltype_v26)
md <- obj@meta.data
cat("=== celltype after merge ===\n"); print(table(md$celltype_v26))
cat("=== Group ===\n"); print(table(md$Group))

# 确保 Group 是文本且全在 sn_order
md$Group <- as.character(md$Group)
bad <- setdiff(unique(md$Group), sn_order)
if (length(bad) > 0) { cat("WARN: Group values not in sn_order:", paste(bad, collapse=", "), "\n") }
keep <- md$Group %in% sn_order
cat("keep:", sum(keep), "/", nrow(md), "\n")
obj <- obj[, keep]
md <- obj@meta.data
md$Group <- factor(md$Group, levels=sn_order)
md$Group_short <- factor(short_map[as.character(md$Group)], levels=short_map[sn_order])
obj@meta.data <- md
cat("final cells:", ncol(obj), "\n")

# ---------- 2. 重新计算 CytoTRACE2 (对象已存在则跳过) ----------
MERGED_FILE <- file.path(OUTDIR, "snRNA_seurat_with_CT2_merged.rds")
if (file.exists(MERGED_FILE)) {
  cat("Merged CT2 object exists, loading for re-plot...\n")
  obj <- readRDS(MERGED_FILE)
} else {
  cat("Running CytoTRACE2 on", ncol(obj), "cells...\n")
  counts <- GetAssayData(obj, layer="counts")
  ct_res <- cytotrace2(counts, species="human", ncores=10)
  score_col <- intersect(c("CytoTRACE2_Score","CT2_score","cytotrace2_score"),
                         colnames(ct_res))[1]
  if (is.na(score_col)) score_col <- grep("core", colnames(ct_res), value=TRUE)[1]
  cat("Score column:", score_col, "\n")
  obj$cytotrace_score <- ct_res[[score_col]]
  saveRDS(ct_res, file.path(OUTDIR, "snRNA_cytotrace2_result_v2.rds"))

  score_df <- data.frame(cell=rownames(md), Group=md$Group, Group_short=md$Group_short,
                         celltype=md$celltype_v26, cytotrace_score=obj$cytotrace_score)
  write.csv(score_df, file.path(OUTDIR, "snRNA_cytotrace2_scores_v2.csv"), row.names=FALSE)

  # 保存新 CT2 对象 (含原始 umap)
  saveRDS(obj, MERGED_FILE)
  cat("Saved:", MERGED_FILE, "\n")
}
md <- obj@meta.data
score <- obj$cytotrace_score

# ---------- 3. 绘图 (原始 UMAP) ----------
umap_mat <- Embeddings(obj, "umap"); colnames(umap_mat) <- c("UMAP_1","UMAP_2")
score <- obj$cytotrace_score
md <- obj@meta.data
all_ct <- sort(unique(as.character(md$celltype_v26)))
ct_colors <- c(brewer.pal(12,"Set3"),brewer.pal(12,"Paired"))[1:length(all_ct)]
names(ct_colors) <- all_ct
stage_levels <- levels(md$Group_short)
stage_cols <- STAGE_COLS[stage_levels]

# UMAP score
udf <- data.frame(UMAP_1=umap_mat[,1], UMAP_2=umap_mat[,2], score=score)
udf <- udf[order(udf$score), ]
p1 <- ggplot(udf, aes(x=UMAP_1, y=UMAP_2, color=score)) +
  geom_point(size=0.5, alpha=0.7, shape=16) +
  scale_color_viridis_c(option="C", limits=c(0,0.5), oob=scales::squish, name="CytoTRACE2\nscore") +
  theme_void() + theme(panel.background=element_rect(fill="white", color=NA),
                       plot.background=element_rect(fill="white", color=NA)) +
  coord_fixed(ratio=1) +
  ggtitle("snRNA (merged) CytoTRACE2 score")
save_nature(p1, "snRNA_v2_umap_cytotrace2_capped0.5", w=110, h=100, dir=OUTDIR)
p1b <- ggplot(udf, aes(x=UMAP_1, y=UMAP_2, color=score)) +
  geom_point(size=0.5, alpha=0.7, shape=16) +
  scale_color_viridis_c(option="C", name="CytoTRACE2\nscore") +
  theme_void() + theme(panel.background=element_rect(fill="white", color=NA),
                       plot.background=element_rect(fill="white", color=NA)) +
  coord_fixed(ratio=1) + ggtitle("snRNA (merged) CytoTRACE2 score (full range)")
save_nature(p1b, "snRNA_v2_umap_cytotrace2_full", w=110, h=100, dir=OUTDIR)

# UMAP celltype / group
udf2 <- data.frame(UMAP_1=umap_mat[,1], UMAP_2=umap_mat[,2],
                   celltype=as.character(md$celltype_v26), Group=as.character(md$Group_short))
p_ct <- ggplot(udf2, aes(x=UMAP_1, y=UMAP_2, color=celltype)) +
  geom_point(size=0.5, alpha=0.7, shape=16) +
  scale_color_manual(values=ct_colors) +
  theme_void() + theme(panel.background=element_rect(fill="white", color=NA),
                       plot.background=element_rect(fill="white", color=NA),
                       legend.key.size=unit(0.35,"cm"), legend.text=element_text(size=6)) +
  coord_fixed(ratio=1) + ggtitle("snRNA (merged) cell type")
save_nature(p_ct, "snRNA_v2_umap_celltype", w=120, h=100, dir=OUTDIR)
p_grp <- ggplot(udf2, aes(x=UMAP_1, y=UMAP_2, color=Group)) +
  geom_point(size=0.5, alpha=0.7, shape=16) +
  scale_color_manual(values=stage_cols) +
  theme_void() + theme(panel.background=element_rect(fill="white", color=NA),
                       plot.background=element_rect(fill="white", color=NA)) +
  coord_fixed(ratio=1) + ggtitle("snRNA (merged) disease group")
save_nature(p_grp, "snRNA_v2_umap_group", w=110, h=100, dir=OUTDIR)

# boxplot celltype (无显著性)
box_df <- data.frame(celltype=factor(as.character(md$celltype_v26), levels=all_ct), score=score)
p2 <- ggplot(box_df, aes(x=celltype, y=score, fill=celltype)) +
  geom_violin(trim=TRUE, scale="width", linewidth=0.2) +
  geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.25) +
  scale_fill_manual(values=ct_colors) +
  theme_nature() + theme(legend.position="none",
                         axis.text.x=element_text(angle=45, hjust=1, size=7)) +
  labs(x=NULL, y="CytoTRACE2 score", title="snRNA (merged) CytoTRACE2 score by cell type")
save_nature(p2, "snRNA_v2_cytotrace2_boxplot_celltype", w=183, h=110, dir=OUTDIR)

# boxplot group
box_df2 <- data.frame(Group=factor(as.character(md$Group_short), levels=stage_levels), score=score)
p3 <- ggplot(box_df2, aes(x=Group, y=score, fill=Group)) +
  geom_violin(trim=TRUE, scale="width", linewidth=0.2) +
  geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.25) +
  scale_fill_manual(values=stage_cols) +
  theme_nature() + theme(legend.position="none",
                         axis.text.x=element_text(angle=45, hjust=1, size=8)) +
  labs(x=NULL, y="CytoTRACE2 score", title="snRNA (merged) CytoTRACE2 score across groups")
save_nature(p3, "snRNA_v2_cytotrace2_boxplot_group", w=110, h=110, dir=OUTDIR)

# across_groups: 每亚型分面 + 两两 Wilcoxon BH
stage_df <- data.frame(cell=rownames(md), celltype=factor(as.character(md$celltype_v26), levels=all_ct),
                       Group_short=factor(as.character(md$Group_short), levels=stage_levels), score=score)
all_pairs <- combn(stage_levels, 2, simplify=FALSE)
p4 <- ggplot(stage_df, aes(x=Group_short, y=score, fill=Group_short)) +
  geom_violin(trim=TRUE, scale="width", linewidth=0.2) +
  geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.25) +
  scale_fill_manual(values=stage_cols, name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0.02,0.12))) +
  facet_wrap(~celltype, ncol=4, scales="free_y") +
  labs(x=NULL, y="CytoTRACE2 score",
       title="snRNA (merged) CytoTRACE2 score across disease groups by cell type",
       subtitle="Wilcoxon, pairwise BH-adjusted (* P<0.05, ** P<0.01, *** P<0.001)") +
  theme_nature() +
  theme(strip.text=element_text(size=8, face="bold"),
        axis.text.x=element_text(angle=45, hjust=1, size=7),
        legend.position="none", panel.spacing=unit(0.35,"cm"))
# 手动两两 Wilcoxon + BH
sig_list <- list()
for (ct in all_ct) {
  sub <- stage_df[stage_df$celltype==ct, ]
  for (pr in all_pairs) {
    v1 <- sub$score[sub$Group_short==pr[1]]; v2 <- sub$score[sub$Group_short==pr[2]]
    if (length(v1)>=3 && length(v2)>=3) {
      pv <- suppressWarnings(wilcox.test(v1, v2)$p.value)
      sig_list[[length(sig_list)+1]] <- data.frame(celltype=ct, g1=pr[1], g2=pr[2], p=pv)
    }
  }
}
if (length(sig_list)>0) {
  sig_df <- do.call(rbind, sig_list)
  sig_df$q <- p.adjust(sig_df$p, method="BH")
  sig_df$sig <- ifelse(sig_df$q < 0.001, "***", ifelse(sig_df$q < 0.01, "**",
                       ifelse(sig_df$q < 0.05, "*", "")))
  sig_df <- sig_df[sig_df$sig != "", ]
  # 计算括号位置
  ymax_by_ct <- sapply(all_ct, function(ct) max(stage_df$score[stage_df$celltype==ct], na.rm=TRUE))
  dodge <- 0.8; step <- 0.06
  br_seg <- data.frame(); br_txt <- data.frame()
  for (i in seq_len(nrow(sig_df))) {
    r <- sig_df[i, ]; ct <- r$celltype
    xi <- match(ct, all_ct); x1 <- xi - 0.4 + (match(r$g1, stage_levels) - 0.5)/length(stage_levels)*dodge
    x2 <- xi - 0.4 + (match(r$g2, stage_levels) - 0.5)/length(stage_levels)*dodge
    yb <- ymax_by_ct[ct]*1.05 + (i %% 5)*step*ymax_by_ct[ct]
    br_seg <- rbind(br_seg, data.frame(x=x1, xend=x2, y=yb, yend=yb))
    br_seg <- rbind(br_seg, data.frame(x=x1, xend=x1, y=yb, yend=yb-step*ymax_by_ct[ct]*0.4))
    br_seg <- rbind(br_seg, data.frame(x=x2, xend=x2, y=yb, yend=yb-step*ymax_by_ct[ct]*0.4))
    br_txt <- rbind(br_txt, data.frame(x=(x1+x2)/2, y=yb+step*ymax_by_ct[ct]*0.3, label=r$sig))
  }
  p4 <- p4 + geom_segment(data=br_seg, aes(x=x, xend=xend, y=y, yend=yend),
                          inherit.aes=FALSE, linewidth=0.35) +
    geom_text(data=br_txt, aes(x=x, y=y, label=label), inherit.aes=FALSE, size=2.6)
  write.csv(sig_df, file.path(OUTDIR, "snRNA_v2_pairwise_wilcoxon.csv"), row.names=FALSE)
}
save_nature(p4, "snRNA_v2_cytotrace2_by_celltype_across_groups", w=183, h=130, dir=OUTDIR)

cat("\n=== DONE: snRNA CT2 redo (merged) ===\n")
