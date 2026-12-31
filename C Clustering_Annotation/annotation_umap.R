# Figure correspondence: none in the final figures. This script computes
# CNV-assisted PMC/Cancer annotation and writes UMAP_PMC_celltype and
# UMAP_PMC_cancer_highlight; neither UMAP is included in the final figures.
# Supplies the PMC/Cancer labels used by downstream analyses.
# Environment: R 4.2.2, infercnv 1.14.2, Seurat, ggplot2, dplyr.

suppressPackageStartupMessages({
  library(Seurat)
  library(infercnv)
  library(ggplot2)
  library(dplyr)
})

set.seed(1234)
pmc_file    <- Sys.getenv("PMC_RDS", "PMC_merged_reclustered.rds")
full_file   <- Sys.getenv("FULL_RDS", "integrated_annotated.rds")
gene_file   <- Sys.getenv("GENE_ORDER", "gene_order.txt")
infercnv_out <- Sys.getenv("INFERCNV_OUT", "infercnv_out")
out_dir     <- Sys.getenv("PMC_OUT", "pmc_annotation_out")
platforms   <- strsplit(Sys.getenv("PLATFORMS", "scRNA,snRNA"), ",")[[1]]

# Stages submitted to inferCNV; covers the stages needed for cancer calling.
infercnv_stages <- strsplit(Sys.getenv("INFERCNV_STAGES", "IM,EGC,AGC"), ",")[[1]]
dir.create(infercnv_out, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
umap_dir <- file.path(out_dir, "umap")
dir.create(umap_dir, showWarnings = FALSE, recursive = TRUE)

ref_types <- c("T cell", "B cell", "Plasma", "PC", "Macrophage", "Mast cell",
               "NK", "Fibroblast", "Endothelial", "SMC")
cancer_clusters_sc <- c("0", "4", "8", "12", "13")
cancer_clusters_sn <- c("4", "8", "12", "13")
ok_stages <- c("IM", "EGC", "AGC")

fine_pal <- c("B cell" = "#E64B35", "T cell" = "#F39B7F", "NK" = "#B07AA1",
              "Plasma" = "#984EA3", "Macrophage" = "#FDAE6B", "Mast cell" = "#D9A0A0",
              "Endothelial" = "#4DBBD5", "Fibroblast" = "#00A087", "SMC" = "#F0E442",
              "PMC" = "#3C5488", "GMC" = "#4C78A8", "PC" = "#6BAED6",
              "Enteroendocrine" = "#91D1C2", "Cancer cell" = "#B2182B")

stage_map <- c("Adjacent normal gastric mucosa" = "Adjacent", "Normal" = "Normal",
               "Superficial Gastritis" = "SG", "Chronic atrophic gastritis" = "CAG",
               "Intestinal Metaplasia" = "IM", "Early cancer" = "EGC",
               "Advanced cancer" = "AGC")
stage_map_ic <- c("Intestinal Metaplasia" = "IM", "Early cancer" = "EGC",
                  "Advanced cancer" = "AGC")

make_umap <- function(emb, labels, pal, title, fname, alpha = 0.5, size = 0.35) {
  df <- data.frame(UMAP_1 = emb[, 1], UMAP_2 = emb[, 2],
                   ct = factor(labels, levels = intersect(names(pal), unique(labels))),
                   stringsAsFactors = FALSE)
  df <- df[!is.na(df$ct), ]
  cnts <- sort(table(df$ct), decreasing = FALSE)
  df$draw <- as.numeric(factor(df$ct, levels = names(cnts)))
  df <- df[order(df$draw), ]
  p <- ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = ct)) +
    geom_point(size = size, alpha = alpha, shape = 16) +
    scale_color_manual(values = pal[names(pal) %in% levels(df$ct)], drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
    theme_void() +
    theme(panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA),
          legend.position = "right", legend.title = element_blank(),
          legend.text = element_text(size = 10),
          legend.key = element_rect(fill = "white", color = NA),
          legend.key.size = unit(5, "mm")) +
    coord_fixed(ratio = 1) + labs(title = title)
  xr <- range(df$UMAP_1); yr <- range(df$UMAP_2)
  ax <- xr[1] + diff(xr) * 0.04; ay <- yr[1] + diff(yr) * 0.04; al <- diff(xr) * 0.08
  p <- p +
    annotate("segment", x = ax, y = ay, xend = ax + al, yend = ay,
             arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.6) +
    annotate("text", x = ax + al * 1.15, y = ay - 0.4, label = "UMAP 1", size = 4.5, hjust = 0) +
    annotate("segment", x = ax, y = ay, xend = ax, yend = ay + al,
             arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.6) +
    annotate("text", x = ax - 0.5, y = ay + al * 1.15, label = "UMAP 2", size = 4.5, angle = 90, hjust = 0)
  ggsave(file.path(umap_dir, paste0(fname, ".pdf")), p,
         width = 180, height = 120, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(umap_dir, paste0(fname, ".png")), p,
         width = 180, height = 120, units = "mm", dpi = 300, bg = "white")
}

# ---- 1. inferCNV on PMC cells against non-epithelial references -----------
go <- read.delim(gene_file, stringsAsFactors = FALSE, colClasses = "character")
go <- go[grepl("^chr[0-9XY]+$", go$chr), ]
go$start <- as.numeric(go$start); go$end <- as.numeric(go$end)
go <- go[!is.na(go$start) & !is.na(go$end) & go$start <= go$end, ]
go <- go[!duplicated(go$gene), ]

for (plat in platforms) {
  plat_out <- file.path(infercnv_out, plat)
  dir.create(plat_out, showWarnings = FALSE, recursive = TRUE)

  pmc <- readRDS(pmc_file)
  md <- pmc@meta.data
  is_target <- md$stage_short %in% infercnv_stages & md$platform_short == plat
  target_bc <- colnames(pmc)[is_target]
  target_grp <- paste0("cl", md$pmc_cluster[is_target])
  cnt_t <- GetAssayData(pmc, layer = "counts")[, target_bc, drop = FALSE]

  full <- readRDS(full_file)
  mdf <- full@meta.data
  stg <- as.character(mdf$Group)
  stg[stg %in% names(stage_map_ic)] <- stage_map_ic[stg[stg %in% names(stage_map_ic)]]
  plat_v <- as.character(mdf$Datasers_type)
  plat_v[plat_v %in% c("snRNA-seq", "snRNA_seq")] <- "snRNA"
  plat_v[plat_v == "scRNA_seq"] <- "scRNA"
  ct <- as.character(mdf$cell_type_final_v4)
  is_ref <- stg %in% infercnv_stages & plat_v == plat & ct %in% ref_types
  ref_bc <- colnames(full)[is_ref]
  ref_ct <- ct[is_ref]
  ref_bc <- unlist(lapply(ref_types, function(k) {
    v <- ref_bc[ref_ct == k]
    if (!length(v)) return(NULL)
    v[sample.int(length(v), min(120, length(v)))]
  }))
  cnt_r <- GetAssayData(full, layer = "counts")[, ref_bc, drop = FALSE]

  genes <- intersect(intersect(rownames(cnt_t), rownames(cnt_r)), go$gene)
  cnt <- cbind(cnt_r[genes, , drop = FALSE], cnt_t[genes, , drop = FALSE])
  colnames(cnt) <- c(paste0("R_", ref_bc), paste0("T_", target_bc))
  annot <- data.frame(row.names = colnames(cnt),
                      group = c(rep("reference", length(ref_bc)), target_grp))
  gof <- file.path(infercnv_out, paste0("gene_order_", plat, ".txt"))
  write.table(go[go$gene %in% genes, c("gene", "chr", "start", "end")],
              gof, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  ic <- infercnv::CreateInfercnvObject(raw_counts_matrix = cnt, annotations = annot,
                                       gene_order_file = gof, ref_group_names = "reference")
  ic <- infercnv::run(ic, cutoff = 0.1, out_dir = plat_out,
                      cluster_by_groups = TRUE, denoise = TRUE, HMM = TRUE,
                      analysis_mode = "subclusters", num_threads = 20, no_plot = FALSE)
  burden <- colMeans((ic@expr.data - 1)^2)
  res <- data.frame(barcode = sub("^[RT]_", "", colnames(ic@expr.data)),
                    group = annot$group,
                    is_reference = grepl("^R_", colnames(ic@expr.data)),
                    cnv_burden = round(as.numeric(burden), 4))
  write.csv(res, file.path(infercnv_out, paste0("cnv_burden_", plat, ".csv")), row.names = FALSE)
  rm(pmc, full, ic); invisible(gc())
}

# ---- 2. Reference-derived CNV-positive calling ---------------------------
cnv_positive <- list()
for (plat in platforms) {
  f <- file.path(infercnv_out, paste0("cnv_burden_", plat, ".csv"))
  if (!file.exists(f)) next
  d <- read.csv(f, stringsAsFactors = FALSE)
  # Negative-control cells (reference lineages) set the upper limit of normal:/n  # their 95th-percentile CNV score; cells above it are called CNV-positive.
  threshold <- quantile(d$cnv_burden[d$is_reference], 0.95)
  d$cnv_positive <- d$cnv_burden > threshold
  write.csv(d, file.path(infercnv_out, paste0("cnv_burden_", plat, "_called.csv")),
            row.names = FALSE)
  cnv_positive[[plat]] <- setNames(d$cnv_positive, d$barcode)
}

# ---- 3. CNV-assisted cell-type annotation --------------------------------
pmc <- readRDS(pmc_file)
mdp <- pmc@meta.data
cl_col <- if ("pmc_res0.4" %in% colnames(mdp)) "pmc_res0.4" else "pmc_cluster"
cl_vec <- as.character(mdp[[cl_col]]); names(cl_vec) <- colnames(pmc)
rm(pmc, mdp); invisible(gc())

seu <- readRDS(full_file)
ct0 <- as.character(seu@meta.data$cell_type_final_v4)
stg <- stage_map[as.character(seu@meta.data$Group)]; stg[is.na(stg)] <- "other"
plat <- as.character(seu@meta.data$Datasers_type)
plat <- ifelse(is.na(plat), "NA",
               ifelse(grepl("scRNA", plat, ignore.case = TRUE), "scRNA", "snRNA"))
bc <- colnames(seu)

idx <- match(names(cl_vec), bc); ok <- !is.na(idx)
ct <- ct0
cl_m <- cl_vec[ok]
st_m <- stg[idx[ok]]
pl_m <- plat[idx[ok]]
cnv_m <- rep(NA, sum(ok))
for (p in names(cnv_positive)) {
  sel <- pl_m == p
  if (any(sel)) cnv_m[sel] <- cnv_positive[[p]][bc[idx[ok]][sel]]
}
cnv_m <- cnv_m == TRUE

ct[idx[ok]] <- "PMC"
sc_can <- pl_m == "scRNA" & cl_m %in% cancer_clusters_sc & st_m %in% ok_stages &
          !is.na(cnv_m) & cnv_m
sn_can <- pl_m == "snRNA" & cl_m %in% cancer_clusters_sn & st_m %in% ok_stages
ct[idx[ok][sc_can | sn_can]] <- "Cancer cell"

seu@meta.data$cell_type_final_pmc <- ct
write.csv(data.frame(cell = bc, cell_type_final_v4 = ct0,
                     cell_type_final_pmc = ct, Group = as.character(seu@meta.data$Group),
                     stage_short = stg, platform = plat, stringsAsFactors = FALSE),
          file.path(out_dir, "annotation_pmc.csv"), row.names = FALSE)

# ---- 4. UMAP of the CNV-assisted annotation -------------------------------
emb_full <- Embeddings(seu, "umap")[, 1:2]
make_umap(emb_full, ct, fine_pal,
          "UMAP - PMC annotation (inferCNV-assisted)", "UMAP_PMC_celltype")
hl <- ifelse(ct == "Cancer cell", "Cancer cell", "other")
make_umap(emb_full, hl, c("Cancer cell" = "#B2182B", "other" = "#DCDCDC"),
          "UMAP - cancer cells (inferCNV-assisted)", "UMAP_PMC_cancer_highlight",
          alpha = 0.7, size = 0.4)
