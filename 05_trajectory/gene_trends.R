#!/usr/bin/env Rscript
# 基因表达沿拟时序的趋势图 (补充)
# 1. 按 Group 分平滑曲线 (marker 基因 x=pseudotime, color=Group)
# 2. 按 celltype 分平滑曲线 (x=pseudotime, color=celltype)
# 3. x=celltype, y=基因表达 (boxplot)
# 读取 monocle3 cds.rds
suppressPackageStartupMessages({
  library(monocle3); library(ggplot2); library(dplyr); library(tidyr)
  library(RColorBrewer); library(viridisLite)
})
OUTPUT_ROOT <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"

MARKER_GENES <- c("LGR5","OLFM4","ASCL2","MKI67","TFF1","TFF2",
                  "MUC5AC","MUC6","PGC","CDX2","KRT20","FABP1")
STAGE_COLS <- c("Normal"="#b0bec5","Adjacent"="#cfd8dc","SG"="#9aa0a6",
                "CAG"="#E8B4D8","IM"="#F4A6C0","EGC"="#F47C5A","AGC"="#E64A19")

theme_nature <- function(base_size=10, base_family="") {
  theme_minimal(base_size=base_size, base_family=base_family) +
    theme(panel.grid.major=element_line(color="grey90", linewidth=0.3),
          panel.grid.minor=element_blank(),
          axis.line=element_line(color="black", linewidth=0.5),
          axis.ticks=element_line(color="black", linewidth=0.5),
          axis.text=element_text(color="black", size=8),
          axis.title=element_text(size=9, face="bold"),
          legend.position="right", legend.key.size=unit(0.3,"cm"),
          legend.text=element_text(size=7), legend.title=element_text(size=8),
          plot.title=element_text(size=11, face="bold", hjust=0.5),
          plot.subtitle=element_text(size=9, hjust=0.5, color="grey30"),
          panel.background=element_rect(fill="white", color=NA),
          plot.background=element_rect(fill="white", color=NA))
}
save_nature <- function(p, name, w=183, h=110, dir) {
  ggsave(file.path(dir, paste0(name, ".png")), p, width=w, height=h, units="mm", dpi=300, bg="white")
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width=w, height=h, units="mm", bg="white")
}

run_trends <- function(dataset_name, out_subdir) {
  out_dir <- file.path(OUTPUT_ROOT, out_subdir)
  cds <- readRDS(file.path(out_dir, paste0(dataset_name, "_monocle3_cds.rds")))
  cd <- colData(cds)
  pt <- pseudotime(cds)
  genes <- intersect(MARKER_GENES, rownames(cds))
  message(dataset_name, ": cells=", ncol(cds), " genes=", length(genes))

  expr <- log1p(as.matrix(exprs(cds)[genes, , drop=FALSE]))
  long <- as.data.frame(t(expr))
  long$pseudotime <- pt[rownames(long)]
  long$Group_short <- cd$Group_short[rownames(long)]
  long$celltype <- cd$celltype_v26[rownames(long)]
  long <- pivot_longer(long, -c(pseudotime, Group_short, celltype),
                       names_to="gene", values_to="expr") %>%
    filter(!is.na(expr))

  stage_levels <- levels(cd$Group_short)
  stage_cols <- STAGE_COLS[stage_levels]
  all_ct <- sort(unique(cd$celltype_v26)); all_ct <- all_ct[!is.na(all_ct)]
  ct_colors <- if (length(all_ct) <= 12) brewer.pal(max(length(all_ct),3),"Set3") else c(brewer.pal(12,"Set3"),brewer.pal(12,"Paired"))[1:length(all_ct)]
  names(ct_colors) <- all_ct

  # 散点抽样 + gam 平滑 (避免 loess 对 6 万细胞 O(n^2) 卡死)
  long_sub <- if (nrow(long) > 60000) long[sample(nrow(long), 60000), ] else long

  # ---- 1. 按 Group 分曲线 ----
  p1 <- ggplot(long, aes(x=pseudotime, y=expr, color=Group_short)) +
    geom_point(data=long_sub, size=0.15, alpha=0.25, shape=16) +
    geom_smooth(method="gam", formula=y~s(x, bs="cs"), se=FALSE, linewidth=0.7) +
    scale_color_manual(values=stage_cols, name="Group") +
    facet_wrap(~gene, ncol=4, scales="free_y") +
    labs(x="Pseudotime", y="log1p expression",
         title=paste0(dataset_name, " gene expression along pseudotime (by Group)")) +
    theme_nature() + theme(strip.text=element_text(size=8, face="bold"),
                           panel.spacing=unit(0.3,"cm"))
  save_nature(p1, paste0(dataset_name, "_gene_trends_by_Group"),
              w=183, h=ceiling(length(genes)/4)*42, dir=out_dir)

  # ---- 2. 按 celltype 分曲线 ----
  p2 <- ggplot(long, aes(x=pseudotime, y=expr, color=celltype)) +
    geom_point(data=long_sub, size=0.15, alpha=0.2, shape=16) +
    geom_smooth(method="gam", formula=y~s(x, bs="cs"), se=FALSE, linewidth=0.6) +
    scale_color_manual(values=ct_colors, name="Cell type") +
    facet_wrap(~gene, ncol=4, scales="free_y") +
    labs(x="Pseudotime", y="log1p expression",
         title=paste0(dataset_name, " gene expression along pseudotime (by cell type)")) +
    theme_nature() + theme(strip.text=element_text(size=8, face="bold"),
                           panel.spacing=unit(0.3,"cm"),
                           legend.text=element_text(size=6))
  save_nature(p2, paste0(dataset_name, "_gene_trends_by_celltype"),
              w=183, h=ceiling(length(genes)/4)*42, dir=out_dir)

  # ---- 3. x=celltype, y=表达 (boxplot) ----
  long$celltype <- factor(long$celltype, levels=all_ct)
  p3 <- ggplot(long, aes(x=celltype, y=expr, fill=celltype)) +
    geom_boxplot(outlier.size=0.2, linewidth=0.25) +
    scale_fill_manual(values=ct_colors, guide="none") +
    facet_wrap(~gene, ncol=4, scales="free_y") +
    labs(x=NULL, y="log1p expression",
         title=paste0(dataset_name, " marker gene expression by cell type")) +
    theme_nature() + theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
                           strip.text=element_text(size=8, face="bold"),
                           panel.spacing=unit(0.3,"cm"))
  save_nature(p3, paste0(dataset_name, "_marker_expr_by_celltype"),
              w=183, h=ceiling(length(genes)/4)*42, dir=out_dir)
  message("Done trends: ", dataset_name)
}

for (ds in c("scRNA","snRNA")) {
  dir_ <- file.path(OUTPUT_ROOT, paste0(ds, "_Monocle3"))
  f <- file.path(dir_, paste0(ds, "_monocle3_cds.rds"))
  if (file.exists(f)) {
    run_trends(ds, paste0(ds, "_Monocle3"))
  } else {
    message("cds missing for ", ds)
  }
}
message("DONE\n")
