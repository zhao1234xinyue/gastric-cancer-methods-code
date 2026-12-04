# ============================================================================
# s67_marker_bubble_final.R
# 按用户反馈修正后的主亚群 marker dotplot
#   1) GMC: MUC6 + LIPF   (TFF2/GKN2 在 PMC 反而更高, 弃用; LIPF GMC 3.0x PMC)
#      PMC: GKN1 + TFF1 + MUC5AC
#   2) CD74 / HLA-DRA 仅在 B cell 绘制; JCHAIN 仅在 Plasma 绘制
#      (其余类型这些基因的点删除, 避免背景污染误读)
#   3) 图幅 260 x 210 mm, 气泡上限 6 -> 4.2 mm, 解决行间重叠
#   4) 其余沿用: 单色蓝阶梯, PC=增殖细胞, T cell CD3D/CD2/CD3E
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(scales)
})
set.seed(1234)

BASE <- "/var/tmp/单细胞多样本主亚群注释"
RDS  <- file.path(BASE, "最终版本注释结果/Harmony_v4_filtered_v12b.rds")
DIR_B <- file.path(BASE, "最终版本注释结果/bubble")

genes_by_group <- list(
  "GMC"            = c("MUC6", "LIPF"),                                      # 颈粘液/腺体 (数据特异)
  "PMC"            = c("GKN1", "TFF1", "MUC5AC"),                            # 表面黏液
  "Enteroendocrine"= c("CHGA", "CHGB", "SCG2", "SCG5"),                      # 肠内分泌
  "PC"             = c("MKI67", "STMN1", "TOP2A"),                           # 增殖细胞(用户定义)
  "Cancer cell"    = c("KRT17", "OLFM4", "CEACAM5"),                         # 癌细胞
  "T cell"         = c("CD3D", "CD2", "CD3E"),                               # T 细胞
  "B cell"         = c("MS4A1", "CD79A", "CD74", "HLA-DRA"),                 # B 细胞
  "Plasma"         = c("JCHAIN", "MZB1", "SDC1"),                            # 浆细胞
  "NK"             = c("GNLY", "NKG7", "KLRD1", "GZMB"),                     # NK
  "Macrophage"     = c("CD68", "CD163", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "APOE"),
  "Fibroblast"     = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "VIM"),
  "SMC"            = c("MYH11", "ACTA2", "TAGLN", "CNN1", "MYL9", "PLN", "DES", "ACTG2", "TPM2", "CALD1"),
  "Endothelial"    = c("PECAM1", "CDH5", "CLDN5", "VWF", "ENG", "PLVAP", "RAMP2", "EGFL7", "EMCN"),
  "Mast cell"      = c("TPSAB1", "CPA3", "MS4A2", "GATA2")
)
ct_order <- names(genes_by_group)

cat("=== loading RDS ===\n"); flush.console()
seu <- readRDS(RDS)
md <- seu@meta.data
ct <- as.character(md$cell_type_final_v12b)
mat <- GetAssayData(seu, assay="RNA", layer="data")
allg <- rownames(mat)

used <- unique(unlist(genes_by_group, use.names=FALSE))
cat("marker genes:", length(used), "; missing:", paste(setdiff(used, allg), collapse=", "), "\n"); flush.console()
genes_by_group <- lapply(genes_by_group, function(g) intersect(g, allg))
genes_ordered <- unlist(genes_by_group, use.names=FALSE)

cells_by_ct <- split(seq_len(ncol(seu)), factor(ct, levels=ct_order))
records <- list()
for (g in seq_along(genes_ordered)) {
  expr <- as.numeric(mat[genes_ordered[g], ])
  for (cname in names(cells_by_ct)) {
    cll <- cells_by_ct[[cname]]; if (length(cll)==0) next
    s <- expr[cll]; s <- s[!is.na(s)]
    records[[length(records)+1]] <- data.frame(
      gene=genes_ordered[g], id=cname, avg.exp=mean(s), pct.exp=100*mean(s>0),
      stringsAsFactors=FALSE)
  }
}
pd <- do.call(rbind, records)
pd$avg.exp.scaled <- (pd$avg.exp-min(pd$avg.exp))/(max(pd$avg.exp)-min(pd$avg.exp))*2.5

# ---- 只保留背景基因在指定细胞类型的点 ----
keep_only <- list("CD74"="B cell", "HLA-DRA"="B cell", "JCHAIN"="Plasma")
drop_idx <- logical(nrow(pd))
for (g in names(keep_only)) {
  drop_idx <- drop_idx | (pd$gene==g & pd$id!=keep_only[[g]])
}
cat("masked rows:", sum(drop_idx), "of", nrow(pd), "\n")
pd_plot <- pd[!drop_idx, ]
write.csv(pd_plot, file.path(DIR_B, "dotplot_v14_final_data.csv"), row.names=FALSE)

p <- ggplot(pd_plot, aes(x=factor(id, levels=ct_order), y=factor(gene, levels=genes_ordered))) +
  geom_point(aes(color=avg.exp.scaled, size=pct.exp), shape=16, stroke=0) +
  scale_color_gradient(low="#F7FBFF", high="#08306B", limits=c(0,2.5), oob=scales::squish,
                       name="Avg. Scaled\nExpression") +
  scale_size_continuous(range=c(0.5,4.2), breaks=c(0,25,50,75), name="% Expressed") +
  scale_y_discrete(limits=genes_ordered) + scale_x_discrete(limits=ct_order) +
  labs(x=NULL, y=NULL) + theme_minimal(base_size=8) +
  theme(panel.background=element_rect(fill="white", color=NA),
        plot.background=element_rect(fill="white", color=NA),
        panel.grid=element_blank(), panel.border=element_blank(),
        axis.line=element_line(color="black", linewidth=0.3),
        axis.ticks=element_line(color="black", linewidth=0.3),
        axis.ticks.length=unit(1.5,"pt"),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1, size=8, color="black"),
        axis.text.y=element_text(size=7, color="black", face="italic"),
        legend.position="right", legend.text=element_text(size=6),
        legend.title=element_text(size=6.5, face="bold"),
        legend.key.size=unit(2,"mm"), legend.margin=margin(2,2,2,2),
        plot.margin=margin(6,4,4,4)) +
  guides(color=guide_colorbar(barwidth=unit(2,"mm"), barheight=unit(30,"mm"),
                              ticks.linewidth=0.3, frame.colour="black", frame.linewidth=0.3),
         size=guide_legend(override.aes=list(fill="#08306B", color="#08306B"),
                           keywidth=unit(2,"mm"), keyheight=unit(2,"mm")))

ggsave(file.path(DIR_B, "marker_bubble_v14_final.pdf"), plot=p,
       width=260, height=210, units="mm", device=cairo_pdf, dpi=300, bg="white")
ggsave(file.path(DIR_B, "marker_bubble_v14_final.png"), plot=p,
       width=260, height=210, units="mm", dpi=300, bg="white")
cat("saved v14 PDF/PNG\n"); flush.console()
writeLines("OK", file.path(BASE, "_s67_DONE.flag"))
cat("========== DONE ==========\n")
