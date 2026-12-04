# ============================================================================
# s65_marker_bubble_newpanel.R
# 用用户新提供的 marker panel 重绘主亚群 dotplot (bubble)
#   - 数据: 最终版 Harmony_v4_filtered_v12b.rds, 分组 cell_type_final_v12b
#   - 14 类 -> 新 marker panel; PC 按用户定义 = 增殖细胞 (MKI67/STMN1/TOP2A)
#   - T cell: CD3D/CD2/CD3E (用户原写 CD3D 重复, 改为 CD3E)
#   - 样式沿用 marker_bubble_v12b_full: 单色蓝 #F7FBFF->#08306B, 阶梯分组,
#     无分类标题/分隔线, 260x160 mm, PDF + PNG
#   - 不覆盖旧图, 输出 v13_newpanel
# ============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(scales)
})
set.seed(1234)

BASE <- "/var/tmp/单细胞多样本主亚群注释"
RDS  <- file.path(BASE, "最终版本注释结果/Harmony_v4_filtered_v12b.rds")
DIR_B <- file.path(BASE, "最终版本注释结果/bubble")
dir.create(DIR_B, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- 1. marker panel
# 顺序 = x 轴(左->右) = y 轴(下->上), 形成阶梯
genes_by_group <- list(
  "GMC"            = c("MUC6", "TFF2"),                                      # 颈粘液细胞
  "PMC"            = c("GKN1", "TFF1", "MUC5AC"),                            # 表面黏液细胞
  "Enteroendocrine"= c("CHGA", "CHGB", "SCG2", "SCG5"),                      # 肠内分泌细胞
  "PC"             = c("MKI67", "STMN1", "TOP2A"),                           # 增殖细胞(用户定义 PC)
  "Cancer cell"    = c("KRT17", "OLFM4", "CEACAM5"),                         # 癌细胞
  "T cell"         = c("CD3D", "CD2", "CD3E"),                               # T 细胞
  "B cell"         = c("MS4A1", "CD79A", "CD74", "HLA-DRA"),                 # B 细胞
  "Plasma"         = c("JCHAIN", "MZB1", "SDC1"),                            # 浆细胞
  "NK"             = c("GNLY", "NKG7", "KLRD1", "GZMB"),                     # NK 细胞
  "Macrophage"     = c("CD68", "CD163", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "APOE"), # 巨噬细胞
  "Fibroblast"     = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "VIM"),   # 成纤维细胞
  "SMC"            = c("MYH11", "ACTA2", "TAGLN", "CNN1", "MYL9", "PLN", "DES", "ACTG2", "TPM2", "CALD1"), # 平滑肌细胞
  "Endothelial"    = c("PECAM1", "CDH5", "CLDN5", "VWF", "ENG", "PLVAP", "RAMP2", "EGFL7", "EMCN"), # 内皮细胞
  "Mast cell"      = c("TPSAB1", "CPA3", "MS4A2", "GATA2")                   # 肥大细胞
)
ct_order <- names(genes_by_group)

# ---------------------------------------------------------------- 2. load
cat("=== loading RDS ===\n"); flush.console()
t0 <- Sys.time()
seu <- readRDS(RDS)
cat("loaded in", round(as.numeric(difftime(Sys.time(), t0, units="secs")),1), "sec; dims",
    nrow(seu), "x", ncol(seu), "\n"); flush.console()
md <- seu@meta.data
ct <- as.character(md$cell_type_final_v12b)
mat <- GetAssayData(seu, assay="RNA", layer="data")
allg <- rownames(mat)

# check types / genes
cat("types present:", paste(intersect(ct_order, unique(ct)), collapse="/"), "\n")
cat("types missing:", paste(setdiff(ct_order, unique(ct)), collapse="/"), "\n")
used_genes <- unique(unlist(genes_by_group, use.names=FALSE))
cat("marker genes:", length(used_genes), "; missing:",
    paste(setdiff(used_genes, allg), collapse=", "), "\n"); flush.console()
genes_by_group <- lapply(genes_by_group, function(g) intersect(g, allg))
genes_ordered <- unlist(genes_by_group, use.names=FALSE)
cat("Using", length(genes_ordered), "genes for", length(ct_order), "types\n"); flush.console()

# ---------------------------------------------------------------- 3. compute avg / pct
cells_by_ct <- split(seq_len(ncol(seu)), factor(ct, levels=ct_order))
records <- list()
for (g in seq_along(genes_ordered)) {
  expr <- as.numeric(mat[genes_ordered[g], ])
  for (cname in names(cells_by_ct)) {
    cll <- cells_by_ct[[cname]]; if (length(cll) == 0) next
    s <- expr[cll]; s <- s[!is.na(s)]
    records[[length(records)+1]] <- data.frame(
      gene=genes_ordered[g], id=cname, avg.exp=mean(s), pct.exp=100*mean(s>0),
      stringsAsFactors=FALSE)
  }
}
pd <- do.call(rbind, records)
pd$avg.exp.scaled <- (pd$avg.exp - min(pd$avg.exp)) / (max(pd$avg.exp)-min(pd$avg.exp)) * 2.5
write.csv(pd, file.path(DIR_B, "dotplot_v13_newpanel_data.csv"), row.names=FALSE)
cat("computed", nrow(pd), "rows; scaled range", round(range(pd$avg.exp.scaled),3), "\n"); flush.console()

# ---------------------------------------------------------------- 4. plot (same style as v12b)
p <- ggplot(pd, aes(x=factor(id, levels=ct_order), y=factor(gene, levels=genes_ordered))) +
  geom_point(aes(color=avg.exp.scaled, size=pct.exp), shape=16, stroke=0) +
  scale_color_gradient(low="#F7FBFF", high="#08306B", limits=c(0,2.5), oob=scales::squish,
                       name="Avg. Scaled\nExpression") +
  scale_size_continuous(range=c(0.5,6), breaks=c(0,25,50,75), name="% Expressed") +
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
  guides(color=guide_colorbar(barwidth=unit(2,"mm"), barheight=unit(24,"mm"),
                              ticks.linewidth=0.3, frame.colour="black", frame.linewidth=0.3),
         size=guide_legend(override.aes=list(fill="#08306B", color="#08306B"),
                           keywidth=unit(2,"mm"), keyheight=unit(2,"mm")))

ggsave(file.path(DIR_B, "marker_bubble_v13_newpanel.pdf"), plot=p,
       width=260, height=160, units="mm", device=cairo_pdf, dpi=300, bg="white")
ggsave(file.path(DIR_B, "marker_bubble_v13_newpanel.png"), plot=p,
       width=260, height=160, units="mm", dpi=300, bg="white")
cat("saved bubble PDF/PNG\n"); flush.console()

writeLines("OK", file.path(BASE, "_s65_DONE.flag"))
cat("========== DONE ==========\n")
