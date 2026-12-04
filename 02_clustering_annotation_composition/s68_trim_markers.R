# ============================================================================
# s68_trim_markers.R
# 基于 v14 数据表精简 Fibroblast/SMC/Endothelial 的 marker (各保留 5 个最特异)
#   - Fibroblast: LUM/DCN/COL1A2/COL1A1/COL3A1  (VIM 1.6x 泛表达, 剔除)
#   - SMC:        MYL9/CALD1/ACTA2/TPM2/TAGLN  (PLN/CNN1 ratio高但pct<40%, 剔除)
#   - Endothelial:CLDN5/EMCN/VWF/RAMP2/PLVAP
#   - 其余 11 类不变; 颜色/尺寸沿用 v14 全局尺度; 图幅 260x210mm
#   读 CSV 秒级完成, 不需加载 17GB RDS
# ============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(scales) })

B <- "/var/tmp/单细胞多样本主亚群注释/最终版本注释结果/bubble"
pd_all <- read.csv(file.path(B, "dotplot_v14_final_data.csv"), stringsAsFactors=FALSE)

genes_by_group <- list(
  "GMC"            = c("MUC6", "LIPF"),
  "PMC"            = c("GKN1", "TFF1", "MUC5AC"),
  "Enteroendocrine"= c("CHGA", "CHGB", "SCG2", "SCG5"),
  "PC"             = c("MKI67", "STMN1", "TOP2A"),
  "Cancer cell"    = c("KRT17", "OLFM4", "CEACAM5"),
  "T cell"         = c("CD3D", "CD2", "CD3E"),
  "B cell"         = c("MS4A1", "CD79A", "CD74", "HLA-DRA"),
  "Plasma"         = c("JCHAIN", "MZB1", "SDC1"),
  "NK"             = c("GNLY", "NKG7", "KLRD1", "GZMB"),
  "Macrophage"     = c("CD68", "CD163", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "APOE"),
  "Fibroblast"     = c("LUM", "DCN", "COL1A2", "COL1A1", "COL3A1"),
  "SMC"            = c("MYL9", "CALD1", "ACTA2", "TPM2", "TAGLN"),
  "Endothelial"    = c("CLDN5", "EMCN", "VWF", "RAMP2", "PLVAP"),
  "Mast cell"      = c("TPSAB1", "CPA3", "MS4A2", "GATA2")
)
ct_order <- names(genes_by_group)
genes_ordered <- unlist(genes_by_group, use.names=FALSE)
cat("genes:", length(genes_ordered), "for", length(ct_order), "types\n")

pd <- pd_all[pd_all$gene %in% genes_ordered, ]
write.csv(pd, file.path(B, "dotplot_v15_trimmed_data.csv"), row.names=FALSE)

p <- ggplot(pd, aes(x=factor(id, levels=ct_order), y=factor(gene, levels=genes_ordered))) +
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

ggsave(file.path(B, "marker_bubble_v15_trimmed.pdf"), plot=p,
       width=260, height=210, units="mm", device=cairo_pdf, dpi=300, bg="white")
ggsave(file.path(B, "marker_bubble_v15_trimmed.png"), plot=p,
       width=260, height=210, units="mm", dpi=300, bg="white")
cat("saved v15\n")
writeLines("OK", "/var/tmp/单细胞多样本主亚群注释/_s68_DONE.flag")
