#!/usr/bin/env Rscript
# ============================================================
# DecontX 背景污染去除 + 全套可视化
# 环境: /home/argo/anaconda3/envs/rncdf/bin/Rscript (celda 1.26.0)
# 输入: MAST/doublet_ambient_QC_scdblonly/seu_mast_scdblonly_clean.rds (6524 cells)
# ============================================================
suppressMessages({
  library(Seurat); library(celda); library(SingleCellExperiment); library(SummarizedExperiment)
  library(Matrix); library(ggplot2); library(dplyr); library(tidyr); library(RColorBrewer)
})
set.seed(42)

OUT <- "/home/argo/谷雨26暑假任务/Immune/MAST/doublet_ambient_QC_decontx"
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
P <- file.path(OUT, "plots"); dir.create(P, showWarnings=FALSE, recursive=TRUE)
INRDS <- "/home/argo/谷雨26暑假任务/Immune/MAST/doublet_ambient_QC_scdblonly/seu_mast_scdblonly_clean.rds"

sv <- function(p, nm, w, h) {
  tryCatch({
    ggsave(file.path(P, paste0(nm, ".pdf")), p, width=w, height=h)
    ggsave(file.path(P, paste0(nm, ".png")), p, width=w, height=h, dpi=300)
    cat("   plot:", nm, "\n")
  }, error=function(e) cat("   [err] ", nm, ": ", conditionMessage(e), "\n", sep=""))
}
th <- theme_bw(base_size=12) + theme(plot.title=element_text(hjust=0.5, size=13),
                                     axis.text.x=element_text(angle=30, hjust=1))

panels <- list(
  mast       = c("KIT","TPSAB1","TPSB2","CPA3","HDC","GATA2","MS4A2","FCER1A","CMA1","IL1RL1","HPGD","LTC4S"),
  epithelial = c("EPCAM","KRT8","KRT18","KRT19","MUC5AC","MUC6","CAPN8","S100P","TFF1","TFF2","CLDN18","VIL1","CDX2","LGALS4","CEACAM5","PHGR1","MUC2","OLFM4"),
  Tcell      = c("CD3D","CD3E","CD3G","CD2","TRAC","TRBC1","IL7R","LCK"),
  Bcell      = c("MS4A1","CD79A","CD79B","IGHM","IGHD","CD19","BANK1","VPREB3"),
  plasma     = c("IGHG1","IGHG2","IGHG4","IGHA1","MZB1","JCHAIN","XBP1","SDC1","DERL3"),
  NK         = c("NCAM1","NKG7","GNLY","KLRD1","KLRB1","PRF1","GZMB","XCL1","XCL2","FCGR3A","NCR1","CD160","KLRC1"),
  myeloid    = c("LYZ","S100A8","S100A9","FCN1","VCAN","CD14","AIF1","TYROBP","C1QA"),
  fibro      = c("COL1A1","COL1A2","COL3A1","COL6A1","DCN","LUM","PDGFRB","ACTA2","TAGLN"),
  endo       = c("PECAM1","VWF","CLDN5","PLVAP","CDH5")
)
leak_nm <- setdiff(names(panels), "mast")

cat(">> loading ...\n")
seu <- readRDS(INRDS)
DefaultAssay(seu) <- "RNA"
md <- seu@meta.data
cat("   input cells:", ncol(seu), "\n")
if (!"subtype5" %in% colnames(md)) md$subtype5 <- as.character(md$celltypeMA)
md$subtype5 <- as.character(md$subtype5)
seu@meta.data <- md
sub_order5 <- c("LTC4S_MAST","RPL_MAST","MYDGF_MAST","CCL5_MAST","HSPA1B_MAST")
sub_order5 <- sub_order5[sub_order5 %in% unique(md$subtype5)]

# ============ UMAP (若无) ============
cat("\n>> UMAP ...\n")
if (is.null(seu@reductions$umap)) {
  cat("   no UMAP, computing ...\n")
  seu <- NormalizeData(seu, verbose=FALSE)
  seu <- FindVariableFeatures(seu, verbose=FALSE)
  seu <- ScaleData(seu, verbose=FALSE)
  seu <- RunPCA(seu, verbose=FALSE)
  seu <- RunUMAP(seu, dims=1:30, verbose=FALSE)
} else {
  cat("   UMAP exists, reuse\n")
}

# ============ DecontX ============
cat("\n>> DecontX ...\n")
cnt <- GetAssayData(seu, assay="RNA", layer="counts")
cat("   counts:", nrow(cnt), "x", ncol(cnt), " sum:", sum(cnt), "\n")
t0 <- Sys.time()
sce <- SingleCellExperiment(list(counts = cnt))
colData(sce)$CellType <- md$subtype5
sce_d <- decontX(sce, z = "CellType", maxIter = 200)
cat("   decontX done in", round(as.numeric(difftime(Sys.time(), t0, units="mins")), 2), "min\n")

dcnt <- assay(sce_d, "decontXcounts")
cont_frac <- as.numeric(colData(sce_d)$decontX_contamination)
cat("   corrected counts:", nrow(dcnt), "x", ncol(dcnt), "\n")
cat("   contamination summary: min=", min(cont_frac), " max=", max(cont_frac),
    " median=", median(cont_frac), "\n")

# 把 corrected counts 加为新 assay
seu[["decontX"]] <- tryCatch(CreateAssay5Object(counts = dcnt),
                              error = function(e) CreateAssayObject(counts = dcnt))
seu <- NormalizeData(seu, assay = "decontX", verbose = FALSE)
seu$decontX_contamination <- cont_frac * 100
seu$decontX_contamination_pct <- cont_frac
saveRDS(seu, file.path(OUT, "seu_mast_decontx.rds"))
cat("   saved seu_mast_decontx.rds\n")

# ============ 谱系指标 ============
gene_metrics <- function(seu_obj, assay_used) {
  m <- seu_obj@meta.data
  ct <- GetAssayData(seu_obj, assay=assay_used, layer="counts")
  lyrs <- Layers(seu_obj[[assay_used]])
  em <- if ("data" %in% lyrs) GetAssayData(seu_obj, assay=assay_used, layer="data") else log1p(ct)
  tot <- as.numeric(Matrix::colSums(ct)); tot[tot==0] <- NA
  rows <- list()
  for (grp in names(panels)) {
    g <- intersect(panels[[grp]], rownames(ct))
    if (length(g)==0) next
    cm <- as.matrix(ct[g, , drop=FALSE])
    for (s in sub_order5) {
      cc <- which(m$subtype5 == s)
      cc <- cc[cc <= ncol(ct)]
      if (length(cc)==0) next
      sc_m <- cm[, cc, drop=FALSE]
      gf <- t(t(sc_m) / tot[cc] * 100)
      rows[[length(rows)+1]] <- data.frame(
        lineage=grp, gene=g, subtype=s,
        avg_exp      = as.numeric(rowMeans(as.matrix(em[g, cc, drop=FALSE]), na.rm=TRUE)),
        pct_exp      = as.numeric(rowMeans(sc_m > 0) * 100),
        mean_umi_pct = as.numeric(rowMeans(gf, na.rm=TRUE)),
        mean_umi     = as.numeric(rowMeans(sc_m, na.rm=TRUE)),
        stringsAsFactors=FALSE)
    }
  }
  do.call(rbind, rows)
}

subtype_leak <- function(seu_obj, assay_used) {
  m <- seu_obj@meta.data
  ct <- GetAssayData(seu_obj, assay=assay_used, layer="counts")
  tot <- as.numeric(Matrix::colSums(ct)); tot[tot==0] <- NA
  d <- data.frame(subtype=m$subtype5, stringsAsFactors=FALSE)
  for (L in names(panels)) {
    g <- intersect(panels[[L]], rownames(ct))
    d[[paste0("pct_", L)]] <- as.numeric(Matrix::colSums(ct[g, , drop=FALSE]) / tot * 100)
  }
  d$leak_pct <- rowSums(d[, paste0("pct_", leak_nm)], na.rm=TRUE)
  d %>% group_by(subtype) %>%
    summarise(n=n(),
              across(all_of(paste0("pct_", names(panels))), ~ median(.x, na.rm=TRUE)),
              med_leak=median(leak_pct, na.rm=TRUE), .groups="drop")
}

cat("\n>> computing metrics ...\n")
gm_before <- gene_metrics(seu, "RNA")
gm_after  <- gene_metrics(seu, "decontX")
sl_before <- subtype_leak(seu, "RNA"); sl_before$stage <- "before_decontx"
sl_after  <- subtype_leak(seu, "decontX"); sl_after$stage  <- "after_decontx"
write.csv(gm_before, file.path(OUT, "dotplot_values_before.csv"), row.names=FALSE)
write.csv(gm_after,  file.path(OUT, "dotplot_values_after.csv"),  row.names=FALSE)
sl_all <- bind_rows(sl_before, sl_after)
write.csv(sl_all, file.path(OUT, "contamination_summary.csv"), row.names=FALSE)

# ============ dotplot ============
cat("\n>> dotplots ...\n")
dotplot_umi <- function(gm, size_col, ttl, nm) {
  dd <- gm
  dd$gene <- factor(dd$gene, levels=rev(unique(unlist(panels))))
  dd$lineage <- factor(dd$lineage, levels=names(panels))
  dd$subtype <- factor(dd$subtype, levels=sub_order5)
  p <- ggplot(dd, aes(subtype, gene, color=avg_exp, size=.data[[size_col]])) +
    geom_point() +
    scale_color_gradientn(colours=c("#F7FBFF","#6BAED6","#2171B5","#08306B"), name="avg exp") +
    scale_size_area(max_size=13, name=ifelse(size_col=="mean_umi_pct", "mean UMI %", "mean UMI")) +
    facet_wrap(~ lineage, nrow=3, scales="free_y") +
    theme_bw(base_size=11) +
    theme(axis.text.x=element_text(angle=45, hjust=1),
          axis.text.y=element_text(size=8),
          panel.spacing=unit(0.9, "lines"),
          strip.background=element_rect(fill="#EEEEEE"),
          plot.title=element_text(hjust=0.5, size=12)) +
    labs(title=ttl, x="", y="")
  sv(p, nm, 15, 11)
}
dotplot_umi(gm_before, "mean_umi_pct", "Before DecontX - bubble area = mean UMI %", "dotplot_umiPct_before")
dotplot_umi(gm_after,  "mean_umi_pct", "After DecontX  - bubble area = mean UMI %", "dotplot_umiPct_after")
dotplot_umi(gm_before, "mean_umi",     "Before DecontX - bubble area = mean UMI count", "dotplot_umiCount_before")
dotplot_umi(gm_after,  "mean_umi",     "After DecontX  - bubble area = mean UMI count", "dotplot_umiCount_after")
dotplot_umi(gm_before, "pct_exp",      "Before DecontX - bubble area = % cells detected", "dotplot_pctExp_before")
dotplot_umi(gm_after,  "pct_exp",      "After DecontX  - bubble area = % cells detected", "dotplot_pctExp_after")

# ============ 亚型级污染柱状图 ============
cat("\n>> contamination bar ...\n")
lc <- sl_all %>% select(subtype, stage, n, med_leak, pct_epithelial, pct_Tcell, pct_Bcell,
                        pct_plasma, pct_NK, pct_myeloid, pct_fibro, pct_endo, pct_mast)
lcl <- lc %>% pivot_longer(c(med_leak, pct_epithelial, pct_Tcell, pct_Bcell, pct_plasma,
                             pct_NK, pct_myeloid, pct_fibro, pct_endo, pct_mast),
                           names_to="lineage", values_to="median_pct")
lcl$stage <- factor(lcl$stage, levels=unique(lcl$stage))
lcl$subtype <- factor(lcl$subtype, levels=sub_order5)
p <- ggplot(lcl, aes(lineage, median_pct, fill=stage)) +
  geom_col(position=position_dodge(0.8), width=0.7) +
  facet_wrap(~ subtype, scales="free_y", nrow=1) +
  scale_fill_manual(values=c("before_decontx"="#8DA0CB", "after_decontx"="#66A61E")) +
  th + labs(title="Median lineage UMI % before / after DecontX", x="", y="% of UMIs")
sv(p, "bar_contamination_before_after", 16, 5)

# ============ 每细胞污染分数 boxplot ============
cat("\n>> contamination boxplot ...\n")
df_cont <- data.frame(subtype = md$subtype5, contamination = cont_frac * 100)
df_cont$subtype <- factor(df_cont$subtype, levels=sub_order5)
p <- ggplot(df_cont, aes(subtype, contamination, fill=subtype)) +
  geom_boxplot(outlier.alpha=0.25, outlier.size=0.6, width=0.6) +
  geom_jitter(width=0.15, alpha=0.15, size=0.4) +
  scale_fill_brewer(palette="Set2") + th + theme(legend.position="none") +
  labs(title="DecontX estimated ambient contamination per cell", x="", y="contamination %")
sv(p, "box_decontX_contamination", 9, 5)

# ============ 关键 marker 散点 (HSPA1B 上皮 / CCL5 T/NK) ============
cat("\n>> marker scatter ...\n")
get_expr <- function(seu_obj, gene, assay) {
  if (!(gene %in% rownames(seu_obj))) return(rep(NA, ncol(seu_obj)))
  as.numeric(GetAssayData(seu_obj, assay=assay, layer="data")[gene, ])
}
for (g in c("EPCAM","KRT18","KRT19","MUC5AC")) {
  v_b <- get_expr(seu, g, "RNA"); v_a <- get_expr(seu, g, "decontX")
  df <- data.frame(before=v_b, after=v_a, subtype=md$subtype5)
  p <- ggplot(df, aes(before, after)) +
    geom_point(aes(color=subtype), alpha=0.3, size=0.6) +
    geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50") +
    scale_color_brewer(palette="Set1") + th + theme(legend.position="right") +
    labs(title=paste0(g, " expression: before vs after DecontX"),
         x="before (logNorm)", y="after (logNorm)")
  sv(p, paste0("scatter_", g, "_before_after"), 8, 6)
}
for (g in c("CD3D","CD3E","NKG7","GNLY")) {
  v_b <- get_expr(seu, g, "RNA"); v_a <- get_expr(seu, g, "decontX")
  df <- data.frame(before=v_b, after=v_a, subtype=md$subtype5)
  p <- ggplot(df, aes(before, after)) +
    geom_point(aes(color=subtype), alpha=0.3, size=0.6) +
    geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50") +
    scale_color_brewer(palette="Set1") + th + theme(legend.position="right") +
    labs(title=paste0(g, " expression: before vs after DecontX"),
         x="before (logNorm)", y="after (logNorm)")
  sv(p, paste0("scatter_", g, "_before_after"), 8, 6)
}

# ============ mast marker 保留度 (DecontX 不应过度削减) ============
cat("\n>> mast signal retention ...\n")
mast_core <- c("TPSAB1","TPSB2","CPA3","KIT","MS4A2","FCER1A")
df_mast <- data.frame()
for (g in mast_core) {
  v_b <- get_expr(seu, g, "RNA"); v_a <- get_expr(seu, g, "decontX")
  df_mast <- rbind(df_mast, data.frame(
    gene=g, before=mean(v_b, na.rm=TRUE), after=mean(v_a, na.rm=TRUE),
    subtype="all", stringsAsFactors=FALSE))
}
df_mast_long <- df_mast %>% select(-subtype) %>% pivot_longer(c(before, after), names_to="stage", values_to="avg_expr")
df_mast_long$stage <- factor(df_mast_long$stage, levels=c("before","after"))
df_mast_long$gene <- factor(df_mast_long$gene, levels=mast_core)
p <- ggplot(df_mast_long, aes(gene, avg_expr, fill=stage)) +
  geom_col(position=position_dodge(0.8), width=0.7) +
  scale_fill_manual(values=c("before"="#8DA0CB", "after"="#66A61E")) +
  th + labs(title="MAST core marker average expression (DecontX retention check)",
            x="", y="mean logNorm expression")
sv(p, "bar_mast_signal_retention", 10, 5)

# ============ UMAP 染色 contamination + 关键 marker ============
cat("\n>> UMAP features ...\n")
if (!is.null(seu@reductions$umap)) {
  p1 <- FeaturePlot(seu, features="decontX_contamination", reduction="umap",
                    cols=c("#F7FBFF","#6BAED6","#2171B5","#08306B")) +
    ggtitle("UMAP: DecontX contamination %") + th
  sv(p1, "umap_contamination", 8, 6)
  for (g in c("EPCAM","KRT18","CD3D","NKG7","TPSAB1","CPA3")) {
    DefaultAssay(seu) <- "RNA"
    p2 <- FeaturePlot(seu, features=g, reduction="umap", order=TRUE,
                      cols=c("#F7FBFF","#6BAED6","#2171B5","#08306B")) +
      ggtitle(paste0("UMAP: ", g, " (raw)")) + th
    sv(p2, paste0("umap_", g, "_before"), 8, 6)
  }
  for (g in c("EPCAM","KRT18","CD3D","NKG7")) {
    DefaultAssay(seu) <- "decontX"
    p3 <- FeaturePlot(seu, features=g, reduction="umap", order=TRUE,
                      cols=c("#F7FBFF","#6BAED6","#2171B5","#08306B")) +
      ggtitle(paste0("UMAP: ", g, " (DecontX)")) + th
    sv(p3, paste0("umap_", g, "_after"), 8, 6)
  }
}

# ============ 细胞级 CSV ============
cat("\n>> cell-level csv ...\n")
keep <- c("subtype5","nCount_RNA","nFeature_RNA","leak_pct","pct_epithelial","pct_Tcell","pct_myeloid",
          "pct_plasma","pct_mast","decontX_contamination")
keep <- intersect(keep, colnames(md))
write.csv(data.frame(barcode=rownames(md), md[, keep], stringsAsFactors=FALSE),
          file.path(OUT, "cell_level_decontx.csv"), row.names=FALSE)
cat("\n===== DONE =====\n")
cat("outdir:", OUT, "\n")
cat("method: DecontX (celda", as.character(packageVersion("celda")), ")\n")
