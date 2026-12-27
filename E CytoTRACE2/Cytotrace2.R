# Figure correspondence:
#   Extended Data Fig. S3g / S3h (scRNA / snRNA CytoTRACE2 score across disease
#   groups by cell type, consistent) and S3f (partially consistent; the displayed
#   "GetCytoTRACE2 score across disease groups" boxplot is not produced here).
#   UMAP score maps, UMAP by cell type/stage and per-cell-type zoom-ins are not
#   included in the final figures.
#
# Environment: R, Seurat, CytoTRACE2, ggplot2, ggpubr.
#
# Calculates CytoTRACE2 scores separately for scRNA-seq and snRNA-seq epithelial
# cells (restricted to genes shared with the full-celltype object) and draws:
#   1. UMAP score maps (capped at 0.5 and full range), UMAP by cell type / stage
#   2. boxplot of the score per cell type
#   3. violin + boxplot of the score per cell type across disease stages with
#      pairwise Wilcoxon tests and BH-adjusted significance brackets
#   4. per-cell-type zoom-ins of (3)

suppressPackageStartupMessages({
  library(Seurat)
  library(CytoTRACE2)
  library(ggplot2)
  library(ggpubr)
  library(RColorBrewer)
})

set.seed(123)
epi_rds  <- Sys.getenv("EPI_RDS", "epi_subtype.rds")
total_rds <- Sys.getenv("TOTAL_RDS", "all_finale_celltype_L2.rds")
umap_rds <- Sys.getenv("EPI_UMAP_RDS", "epi_subtype_with_umap.rds")
out_root <- Sys.getenv("CT2_OUT", "cytotrace2_out")
ncores   <- as.integer(Sys.getenv("CT2_NCORES", "10"))
reuse    <- Sys.getenv("CT2_REUSE", "0") == "1"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

# Stage order: scRNA-seq has no normal mucosa, snRNA-seq also contains Normal.
sc_stages <- c("Superficial Gastritis", "Chronic atrophic gastritis",
               "Intestinal Metaplasia", "Early cancer", "Advanced cancer")
sn_stages <- c("Normal", sc_stages)
stage_short <- c(Normal = "Normal",
                 "Superficial Gastritis" = "SG",
                 "Chronic atrophic gastritis" = "CAG",
                 "Intestinal Metaplasia" = "IM",
                 "Early cancer" = "EGC",
                 "Advanced cancer" = "AGC")
stage_cols <- c(Normal = "#b0bec5", SG = "#9aa0a6", CAG = "#E8B4D8",
                IM = "#F4A6C0", EGC = "#F47C5A", AGC = "#E64A19")

# Nature-style theme (empty base family: Arial is not available on Linux nodes)
theme_nature <- function(base_size = 10, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          axis.line = element_line(color = "black", linewidth = 0.5),
          axis.ticks = element_line(color = "black", linewidth = 0.5),
          axis.text = element_text(color = "black", size = 8),
          axis.title = element_text(size = 9, face = "bold"),
          legend.key.size = unit(0.3, "cm"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 8, face = "bold"),
          plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 9, hjust = 0.5, color = "grey30"),
          panel.background = element_rect(fill = "white", color = NA),
          plot.background = element_rect(fill = "white", color = NA))
}

save_plot <- function(p, name, w = 183, h = 110, dir) {
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 300, bg = "white")
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", bg = "white")
}

# Twelve cell types -> Set3; more than twelve -> Set3 + Paired.
celltype_palette <- function(cts) {
  n <- length(cts)
  cols <- if (n <= 12) brewer.pal(max(n, 3), "Set3") else
    c(brewer.pal(12, "Set3"), brewer.pal(12, "Paired"))[seq_len(n)]
  setNames(cols, cts)
}

# Pairwise Wilcoxon rank-sum tests within one cell type, BH correction and
# bracket positions stacked above the highest observed score.
pairwise_wilcox <- function(sub, stages) {
  pairs <- combn(stages, 2, simplify = FALSE)
  res <- lapply(pairs, function(pr) {
    x <- sub$score[sub$Group_short == pr[1]]
    y <- sub$score[sub$Group_short == pr[2]]
    pv <- if (length(x) < 2 || length(y) < 2) NA else if (length(unique(c(x, y))) < 2) 1 else
      suppressWarnings(wilcox.test(x, y)$p.value)
    data.frame(group1 = pr[1], group2 = pr[2], p = pv)
  })
  df <- do.call(rbind, res)
  df$p.adj <- p.adjust(df$p, method = "BH")
  df$sig <- ifelse(is.na(df$p.adj) | df$p.adj >= 0.05, "",
            ifelse(df$p.adj < 0.001, "***", ifelse(df$p.adj < 0.01, "**", "*")))
  df <- df[df$sig != "", , drop = FALSE]
  if (nrow(df) == 0) return(df)
  ymax <- max(tapply(sub$score, sub$Group_short, max, na.rm = TRUE))
  df$y.position <- ymax + seq_len(nrow(df)) * max(ymax * 0.10, 0.01)
  df
}

# Score maps, cell-type boxplot and stage-stratified violins for one dataset.
plot_cytotrace2 <- function(seu, dataset, out_dir) {
  md <- seu@meta.data
  cts <- sort(unique(md$celltype_v26)); cts <- cts[!is.na(cts)]
  ct_cols <- celltype_palette(cts)
  stages <- levels(droplevels(factor(md$Group_short, levels = stage_short)))
  cols_by_stage <- stage_cols[stages]

  score <- seu$cytotrace_score
  if (!is.null(seu@reductions$umap)) {
    umap <- Embeddings(seu, "umap")
  } else {
    umap <- Embeddings(seu, "umap_ct2")
  }
  df <- data.frame(UMAP1 = umap[, 1], UMAP2 = umap[, 2], score = score,
                   celltype = md$celltype_v26, Group_short = md$Group_short)
  df <- df[order(df$score), ]  # high scores plotted on top
  umap_lab <- if (!is.null(seu@reductions$umap)) "umap" else "umap_ct2"

  umap_plot <- function(colour_by) {
    ggplot(df, aes(UMAP1, UMAP2, colour = .data[[colour_by]])) +
      geom_point(size = 0.25, alpha = 0.6, shape = 16) +
      theme_void() +
      theme(plot.background = element_rect(fill = "white", colour = NA),
            legend.position = "right", legend.text = element_text(size = 7),
            legend.title = element_text(size = 8)) +
      coord_fixed(ratio = 1)
  }
  p_umap_cap <- umap_plot("score") +
    scale_colour_viridis_c(option = "C", limits = c(0, 0.5), oob = scales::squish,
                           name = "CytoTRACE2\nscore") +
    ggtitle(paste0(dataset, " CytoTRACE2 score (capped 0.5)"))
  save_plot(p_umap_cap, paste0(dataset, "_umap_cytotrace2_capped0.5"),
            w = 100, h = 95, dir = out_dir)
  save_plot(umap_plot("score") +
              scale_colour_viridis_c(option = "C", name = "CytoTRACE2\nscore") +
              ggtitle(paste0(dataset, " CytoTRACE2 score (full range)")),
            paste0(dataset, "_umap_cytotrace2_full"), w = 100, h = 95, dir = out_dir)
  save_plot(umap_plot("celltype") +
              scale_colour_manual(values = ct_cols, name = "Cell type") +
              ggtitle(paste0(dataset, " UMAP by cell type")),
            paste0(dataset, "_umap_celltype"), w = 120, h = 95, dir = out_dir)
  save_plot(umap_plot("Group_short") +
              scale_colour_manual(values = cols_by_stage, name = "Group") +
              ggtitle(paste0(dataset, " UMAP by group")),
            paste0(dataset, "_umap_group"), w = 120, h = 95, dir = out_dir)

  # Boxplot per cell type (Fig. 5f): fill by cell type, no significance marks.
  box_df <- data.frame(celltype = factor(md$celltype_v26, levels = cts),
                       cytotrace_score = score)
  p_box <- ggplot(box_df, aes(celltype, cytotrace_score, fill = celltype)) +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    scale_fill_manual(values = ct_cols) +
    labs(x = NULL, y = "CytoTRACE2 score",
         title = paste0(dataset, " CytoTRACE2 score by cell type")) +
    theme_nature() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  save_plot(p_box, paste0(dataset, "_cytotrace2_boxplot_celltype"),
            w = 183, h = 110, dir = out_dir)

  # Violins per cell type across stages (Fig. 5g): one panel per cell type,
  # pairwise Wilcoxon, BH correction, only significant brackets drawn.
  st <- data.frame(celltype = factor(md$celltype_v26, levels = cts),
                   Group_short = factor(md$Group_short, levels = stages),
                   score = score)
  pvals <- lapply(cts, function(ct) {
    d <- pairwise_wilcox(st[st$celltype == ct, , drop = FALSE], stages)
    if (nrow(d) > 0) d$celltype <- ct
    d
  })
  pval_df <- do.call(rbind, pvals)

  p_stage <- ggplot(st, aes(Group_short, score, fill = Group_short)) +
    geom_violin(trim = TRUE, scale = "width", linewidth = 0.2) +
    geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25) +
    scale_fill_manual(values = cols_by_stage, name = NULL) +
    facet_wrap(~celltype, ncol = 4, scales = "free_y") +
    labs(x = NULL, y = "CytoTRACE2 score",
         title = paste0(dataset, " CytoTRACE2 score across disease groups by cell type"),
         subtitle = "Wilcoxon rank-sum test, pairwise BH-adjusted (* P<0.05, ** P<0.01, *** P<0.001)") +
    theme_nature() +
    theme(strip.text = element_text(size = 8, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          legend.position = "none",
          panel.spacing = unit(0.35, "cm"))
  if (!is.null(pval_df) && nrow(pval_df) > 0) {
    p_stage <- p_stage +
      stat_pvalue_manual(pval_df, label = "sig", y.position = "y.position",
                         size = 2.6, bracket.size = 0.3, tip.length = 0.01)
  }
  save_plot(p_stage, paste0(dataset, "_cytotrace2_by_celltype_across_groups"),
            w = 183, h = 130, dir = out_dir)

  # Per-cell-type zoom-ins of the stage comparison.
  for (ct in cts) {
    sub <- st[st$celltype == ct, , drop = FALSE]
    dp <- pairwise_wilcox(sub, stages)
    p_ct <- ggplot(sub, aes(Group_short, score, fill = Group_short)) +
      geom_violin(trim = TRUE, scale = "width", linewidth = 0.2) +
      geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25) +
      scale_fill_manual(values = cols_by_stage, name = NULL) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.35))) +
      labs(x = NULL, y = "CytoTRACE2 score",
           title = paste0(dataset, " | ", ct),
           subtitle = "Wilcoxon, pairwise BH-adjusted") +
      theme_nature() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            legend.position = "none")
    if (nrow(dp) > 0) {
      p_ct <- p_ct + stat_pvalue_manual(dp, label = "sig", y.position = "y.position",
                                        size = 2.8, bracket.size = 0.3, tip.length = 0.01)
    }
    safe <- gsub("[^A-Za-z0-9_+.-]", "_", ct)
    save_plot(p_ct, paste0(dataset, "_cytotrace2_by_group_", safe),
              w = 110, h = 95, dir = out_dir)
  }
  message("Figures written for ", dataset, " (UMAP: ", umap_lab, ")")
}

# CytoTRACE2 per platform: optional reuse, scoring, UMAP transfer, plotting.
run_dataset <- function(seu, dataset, stages) {
  out_dir <- file.path(out_root, paste0(dataset, "_CT2"))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  rds_file <- file.path(out_dir, paste0(dataset, "_seurat_with_CT2.rds"))
  message("\n===== ", dataset, " =====")

  if (reuse) {
    if (!file.exists(rds_file))
      stop("CT2_REUSE=1 but scored object not found: ", rds_file)
    seu <- readRDS(rds_file)
    if (!"cytotrace_score" %in% colnames(seu@meta.data))
      stop("cytotrace_score missing in ", rds_file)
    # Re-apply stage labelling in case the stored object lacks it.
    md <- seu@meta.data
    md$Group <- factor(as.character(md$Group), levels = stages)
    md$Group_short <- factor(unname(stage_short[as.character(md$Group)]),
                            levels = unname(stage_short[stages]))
    seu@meta.data <- md
    plot_cytotrace2(seu, dataset, out_dir)
    return(invisible(seu))
  }

  keep <- as.character(seu$Group) %in% stages
  seu <- seu[, keep]
  md <- seu@meta.data
  md$Group <- factor(as.character(md$Group), levels = stages)
  md$Group_short <- factor(unname(stage_short[as.character(md$Group)]),
                          levels = unname(stage_short[stages]))
  seu@meta.data <- md
  message("Cells: ", ncol(seu))

  counts <- GetAssayData(seu, layer = "counts")
  res <- cytotrace2(counts, species = "human", ncores = ncores)
  score_col <- intersect(c("CytoTRACE2_Score", "CT2_score", "cytotrace2_score"),
                         colnames(res))[1]
  if (is.na(score_col)) score_col <- grep("core", colnames(res), value = TRUE)[1]
  seu$cytotrace_score <- res[[score_col]]
  saveRDS(res, file.path(out_dir, paste0(dataset, "_cytotrace2_result.rds")))

  write.csv(data.frame(cell = colnames(seu), group = md$Group,
                       group_short = md$Group_short,
                       celltype = md$celltype_v26,
                       score = seu$cytotrace_score),
            file.path(out_dir, paste0(dataset, "_cytotrace2_scores.csv")),
            row.names = FALSE)

  # Original UMAP from the annotation object, matched by barcode; if it is not
  # available, a UMAP is recomputed on the scored cells ("umap_ct2").
  if (file.exists(umap_rds)) {
    umap_src <- Embeddings(readRDS(umap_rds), "umap")
    common <- intersect(colnames(seu), rownames(umap_src))
    if (length(common) > 0) {
      emb <- umap_src[colnames(seu), , drop = FALSE]
      colnames(emb) <- c("UMAP_1", "UMAP_2")
      seu[["umap"]] <- CreateDimReducObject(embeddings = as.matrix(emb),
                                            key = "UMAP_", assay = DefaultAssay(seu))
      message("Original UMAP matched: ", length(common), " / ", ncol(seu))
    }
  }
  if (is.null(seu@reductions$umap)) {
    message("No original UMAP, recomputing embedding for plotting")
    seu <- NormalizeData(seu, verbose = FALSE)
    seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
    hvgs <- VariableFeatures(seu)
    seu <- ScaleData(seu, features = hvgs, verbose = FALSE)
    seu <- RunPCA(seu, npcs = 30, features = hvgs, verbose = FALSE)
    seu <- RunUMAP(seu, dims = 1:30, reduction.name = "umap_ct2", verbose = FALSE)
  }

  saveRDS(seu, rds_file)
  plot_cytotrace2(seu, dataset, out_dir)
  invisible(seu)
}

if (reuse) {
  # Plot-only rerun: the scored objects are read back per platform.
  run_dataset(NULL, "scRNA", sc_stages)
  run_dataset(NULL, "snRNA", sn_stages)
} else {
  obj <- readRDS(epi_rds)
  if (file.exists(total_rds)) {
    ref <- readRDS(total_rds)
    shared <- intersect(rownames(obj), rownames(ref))
    rm(ref); invisible(gc())
    obj <- subset(obj, features = shared)
    message("Shared genes: ", length(shared))
  }

  sc_obj <- obj[, as.character(obj$Dataset_type) == "scRNA_seq"]
  sn_obj <- obj[, as.character(obj$Dataset_type) == "snRNA_seq"]
  message("scRNA cells: ", ncol(sc_obj), "; snRNA cells: ", ncol(sn_obj))
  if (ncol(sc_obj) > 0) run_dataset(sc_obj, "scRNA", sc_stages)
  if (ncol(sn_obj) > 0) run_dataset(sn_obj, "snRNA", sn_stages)
}
message("\n=== DONE: CytoTRACE2 ===\n")
