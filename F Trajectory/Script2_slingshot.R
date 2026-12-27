# Script 2: Slingshot lineage inference on the integrated UMAP.
# Figure correspondence: Fig. 3d (five stage UMAPs coloured by epithelial
# cell type with the black Slingshot lineage curves; DRAW_CURVES default = 1).
#
# Aligned with the remote analysis code (argo):
#   epi_trajectory_20260822/slingshot_final.R
#   (stage relabel, cell-type relabel, snRNA/Normal exclusions, DBSCAN corner-dot
#    removal, global fixed 12-colour palette, multi-curve pseudotime CSV,
#    celltype / pseudotime / per-lineage plots).
#   Black Slingshot lineage curves are retained in Fig. 3d (DRAW_CURVES=1).
#
# Environment: R 4.2.2, slingshot 2.6.0, Seurat 5.5.1, SingleCellExperiment,
#              ggplot2, cowplot, dbscan.
# Usage: Rscript Script2_slingshot.R [dataset] [stage]
#        (defaults to env DATASET="scRNA" / STAGE="AGC")

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  library(dbscan)
})

## ---- input / output configuration -----------------------------------------
args <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) >= 1) args[1] else Sys.getenv("DATASET", "scRNA")
stage   <- if (length(args) >= 2) args[2] else Sys.getenv("STAGE", "AGC")
input_rds <- Sys.getenv("EPI_RDS", "epi_with_umap.rds")
out_root  <- Sys.getenv("SLINGSHOT_OUT", "slingshot_out")
out_dir <- file.path(out_root, paste0(dataset, "_", stage))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ROOT_TYPE <- "Stem cells"
GROUP_COL <- "Group"
REMOVE_CORNER <- !identical(Sys.getenv("REMOVE_CORNER", "1"), "0")
DRAW_CURVES   <- !identical(Sys.getenv("DRAW_CURVES", "1"), "0")
cat("===== slingshot dataset =", dataset, " stage =", stage,
    " root =", ROOT_TYPE, " =====\n")
cat("output dir =", out_dir, "\n")

## ---- fixed 12-colour palette (same across all stages) ---------------------
FIXED_PAL <- c(
  "Stem cells"         = "#D7191C",
  "KRT17_cancer cells" = "#8C510A",
  "SPEM"               = "#E76F51",
  "FABP1_enterocytes"  = "#007F5C",
  "Goblet"             = "#6A3D9A",
  "EEC"                = "#1D3557",
  "MNC"                = "#00B4D8",
  "IL33_MNC"           = "#2A9D8F",
  "PMC"                = "#E9C46A",
  "Inflamed_PMC"       = "#C77DFF",
  "Parietal"           = "#457B9D",
  "Chief cells"        = "#5C6B73"
)
EXTRA_PAL <- c("#FF7F00", "#CAB2D6", "#33A02C", "#FB8072", "#80B1D3")

## ---- DBSCAN removal of isolated bottom-right UMAP dots --------------------
remove_corner_dots <- function(rd, cl, sc, max_remove = 60, verbose = TRUE) {
  n <- nrow(rd)
  if (n < 200) return(list(rd = rd, cl = cl, sc = sc))
  med1 <- median(rd[, 1]); med2 <- median(rd[, 2])
  mad1 <- mad(rd[, 1]);    mad2 <- mad(rd[, 2])
  if (!is.finite(mad1) || mad1 <= 0) mad1 <- stats::sd(rd[, 1])
  if (!is.finite(mad2) || mad2 <= 0) mad2 <- stats::sd(rd[, 2])
  if (!is.finite(mad1) || mad1 <= 0) mad1 <- 1
  if (!is.finite(mad2) || mad2 <= 0) mad2 <- 1
  in_corner <- (rd[, 1] > med1) & (rd[, 2] < med2)
  rm_idx <- integer(0)

  # method 1: global DBSCAN noise, in bottom-right corner and very isolated
  kk <- min(10, n - 1)
  knn_d <- dbscan::kNNdist(rd, k = kk)
  knn_d[!is.finite(knn_d)] <- 0
  eps_est <- stats::median(knn_d)
  if (is.finite(eps_est) && eps_est > 0) {
    mp <- max(5, min(15, floor(n * 0.001)))
    dbres <- dbscan::dbscan(rd, eps = eps_est, minPts = mp)
    noise <- which(dbres$cluster == 0)
    very_iso <- knn_d > 2 * eps_est
    cand <- noise[in_corner[noise] & very_iso[noise]]
    if (length(cand) > 0) rm_idx <- cand
    if (verbose)
      cat("  [corner] global DBSCAN noise:", length(noise),
          " bottom-right + isolated:", length(cand), "\n")
  }

  # method 2 (fallback): DBSCAN inside the bottom-right sub-region only
  if (length(rm_idx) == 0 && sum(in_corner) > 10) {
    sub <- rd[in_corner, , drop = FALSE]
    k2 <- max(1, min(4, nrow(sub) - 1))
    eps2 <- stats::median(dbscan::kNNdist(sub, k = k2))
    if (is.finite(eps2) && eps2 > 0) {
      db2 <- dbscan::dbscan(sub, eps = eps2, minPts = 5)
      nz <- which(db2$cluster == 0)
      if (length(nz) > 0) {
        rm_idx <- which(in_corner)[nz]
        if (verbose) cat("  [corner] sub-region DBSCAN removed:", length(rm_idx), "\n")
      }
    }
  }

  # cap removals: keep only the most bottom-right points
  if (length(rm_idx) > max_remove) {
    corner_score <- (rd[, 1] - med1) / mad1 - (rd[, 2] - med2) / mad2
    ord <- order(corner_score[rm_idx], decreasing = TRUE)
    rm_idx <- rm_idx[ord][seq_len(max_remove)]
    if (verbose) cat("  [corner] capped at", max_remove, "\n")
  }
  if (length(rm_idx) == 0) {
    if (verbose) cat("  [corner] no isolated bottom-right dots\n")
    return(list(rd = rd, cl = cl, sc = sc))
  }
  if (verbose) cat("  [corner] removed bottom-right dots:", length(rm_idx), "\n")
  list(rd = rd[-rm_idx, , drop = FALSE], cl = cl[-rm_idx], sc = sc[-rm_idx])
}

## ---- stage and cell-type relabel maps -------------------------------------
group_relabel_map <- list(
  "Adjacent normal gastric mucosa" = "Adjacent",
  "Advanced cancer"                = "AGC",
  "Chronic atrophic gastritis"     = "CAG",
  "Early cancer"                   = "EGC",
  "Intestinal Metaplasia"          = "IM",
  "Superficial Gastritis"          = "SG",
  "Normal"                         = "Normal"
)
relabel_map <- list(
  "PitIM_KRT17"           = "KRT17_cancer cells",
  "IM_enterocyte"         = "FABP1_enterocytes",
  "Proliferating"         = "Stem cells",
  "Chief_Classic_stress"  = "Chief cells",
  "Chief_Classic _stress" = "Chief cells",
  "Mucous_Neck"           = "MNC",
  "MucousNeck_IL33"       = "IL33_MNC",
  "Mucous_Neck_IL33"      = "IL33_MNC",
  "Pit_Classic"           = "PMC",
  "Pit_inflamed"          = "Inflamed_PMC"
)

## ---- 1. read Seurat object + stage relabel + stage subset ----------------
if (!file.exists(input_rds)) stop("Seurat object not found: ", input_rds)
obj <- readRDS(input_rds)
if (is.null(obj@reductions$umap)) stop("object has no umap reduction")
if (!GROUP_COL %in% colnames(obj@meta.data)) {
  stop("meta.data lacks grouping column '", GROUP_COL, "'")
}
grp <- trimws(as.character(obj@meta.data[[GROUP_COL]]))
for (i in seq_along(group_relabel_map)) {
  old_name <- trimws(names(group_relabel_map)[i]); new_name <- group_relabel_map[[i]]
  idx <- which(grp == old_name)
  if (length(idx) == 0) idx <- grep(old_name, grp, ignore.case = TRUE)
  if (length(idx) > 0) grp[idx] <- new_name
}
obj@meta.data[[GROUP_COL]] <- grp
if (!stage %in% grp) stop("stage '", stage, "' not in Group; available: ",
                          paste(sort(unique(grp)), collapse = ", "))
obj <- obj[, grp == stage]
cat("cells in stage", stage, ":", ncol(obj), "\n")

rd <- as.matrix(obj@reductions$umap@cell.embeddings)
cl <- trimws(as.character(obj@meta.data$celltype_v26))
seurat_clusters <- as.character(obj@meta.data$seurat_clusters)

## ---- 2. cell-type relabel -------------------------------------------------
for (i in seq_along(relabel_map)) {
  old_name <- trimws(names(relabel_map)[i]); new_name <- relabel_map[[i]]
  idx <- which(cl == old_name)
  if (length(idx) == 0) idx <- grep(old_name, cl, ignore.case = TRUE)
  if (length(idx) > 0) cl[idx] <- new_name
}

## ---- 3. snRNA + Normal: drop FABP1_enterocytes/KRT17_cancer cells/SPEM/Goblet
if (dataset == "snRNA" && stage == "Normal") {
  remove_types <- c("FABP1_enterocytes", "KRT17_cancer cells", "SPEM", "Goblet")
  exist <- remove_types[remove_types %in% unique(cl)]
  if (length(exist) > 0) {
    keep_ct <- !cl %in% exist
    cat("snRNA Normal: dropping", sum(!keep_ct), "cells:",
        paste(exist, collapse = ", "), "\n")
    rd <- rd[keep_ct, , drop = FALSE]; cl <- cl[keep_ct]
    seurat_clusters <- seurat_clusters[keep_ct]
  }
}

## ---- 4. basic filters -----------------------------------------------------
bad <- is.na(seurat_clusters) | seurat_clusters == "" | is.na(cl) | cl == ""
if (sum(bad) > 0) {
  rd <- rd[!bad, , drop = FALSE]; cl <- cl[!bad]; seurat_clusters <- seurat_clusters[!bad]
}
cluster_counts <- table(seurat_clusters)
keep_clusters <- names(cluster_counts)[cluster_counts >= 3]
keep_cells <- seurat_clusters %in% keep_clusters
rd <- rd[keep_cells, , drop = FALSE]; cl <- cl[keep_cells]; seurat_clusters <- seurat_clusters[keep_cells]
finite_rows <- apply(rd, 1, function(r) all(is.finite(r)))
if (sum(!finite_rows) > 0) {
  rd <- rd[finite_rows, , drop = FALSE]; cl <- cl[finite_rows]; seurat_clusters <- seurat_clusters[finite_rows]
}

## ---- 5. remove isolated bottom-right dots + re-filter tiny clusters -------
if (REMOVE_CORNER && nrow(rd) > 100) {
  res <- remove_corner_dots(rd, cl, seurat_clusters, max_remove = 60)
  rd <- res$rd; cl <- res$cl; seurat_clusters <- res$sc
  if (nrow(rd) > 0) {
    cc2 <- table(seurat_clusters)
    keep2 <- seurat_clusters %in% names(cc2)[cc2 >= 3]
    if (sum(!keep2) > 0) {
      rd <- rd[keep2, , drop = FALSE]; cl <- cl[keep2]; seurat_clusters <- seurat_clusters[keep2]
    }
  }
}
seurat_clusters <- factor(seurat_clusters)
cat("cells entering slingshot:", nrow(rd), "\n")

## ---- 6. root cluster = cluster with most Stem cells -----------------------
root_mask <- cl == ROOT_TYPE
if (sum(root_mask) == 0) stop("no cells with celltype == '", ROOT_TYPE, "'")
root_cluster <- names(which.max(table(seurat_clusters[root_mask])))
cat("auto-selected root_cluster =", root_cluster, "\n")

## ---- 7. SCE + slingshot (use.median = TRUE) -------------------------------
sce <- SingleCellExperiment(colData = DataFrame(cluster = seurat_clusters, celltype = cl))
colnames(sce) <- rownames(rd)
reducedDims(sce) <- SimpleList(UMAP = as.matrix(rd))
sce <- slingshot(sce, clusterLabels = "cluster", start.clus = root_cluster,
                 reducedDim = "UMAP", use.median = TRUE)
saveRDS(sce, file.path(out_dir, paste0(dataset, "_", stage, "_slingshot.rds")))

## ---- 8. pseudotime (multi-curve) CSV + palette fill -----------------------
pt_mat <- slingPseudotime(sce)
n_curves <- ncol(pt_mat)
if (is.null(colnames(pt_mat))) colnames(pt_mat) <- paste0("curve", seq_len(n_curves))
pt_df <- data.frame(cell = rownames(rd), umap1 = rd[, 1], umap2 = rd[, 2],
                    celltype_v26 = cl, Group = stage)
pt_df <- cbind(pt_df, as.data.frame(pt_mat))
write.csv(pt_df, file.path(out_dir, paste0(dataset, "_", stage, "_slingshot_pseudotime.csv")),
          row.names = FALSE)

cur_types <- sort(unique(cl))
miss <- setdiff(cur_types, names(FIXED_PAL))
if (length(miss) > 0) {
  for (k in seq_along(miss)) {
    FIXED_PAL[miss[k]] <- EXTRA_PAL[(k - 1) %% length(EXTRA_PAL) + 1]
  }
}
write.csv(data.frame(celltype = cur_types, color = unname(FIXED_PAL[cur_types])),
          file.path(out_dir, paste0(dataset, "_", stage, "_celltype_colors.csv")),
          row.names = FALSE)

## ---- 9. plots: celltype, pseudotime (curve1) and per-lineage --------------
plot_df <- data.frame(umap1 = rd[, 1], umap2 = rd[, 2],
                      celltype = cl, pseudotime = as.numeric(pt_mat[, 1]))
crvs <- slingCurves(sce)
all_curves_df <- do.call(rbind, lapply(seq_along(crvs), function(i) {
  s <- crvs[[i]]$s
  data.frame(umap1 = s[, 1], umap2 = s[, 2], curve = i)
}))

p_ct <- ggplot(plot_df, aes(umap1, umap2, color = celltype)) +
  geom_point(size = 0.6, alpha = 0.8) +
  scale_color_manual(values = FIXED_PAL) +
  theme_cowplot(font_size = 18) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "UMAP1", y = "UMAP2",
       title = paste0(dataset, " ", stage, " celltype + lineages"))
if (DRAW_CURVES && nrow(all_curves_df) > 0)
  p_ct <- p_ct + geom_path(data = all_curves_df,
                           aes(x = umap1, y = umap2, group = factor(curve)),
                           inherit.aes = FALSE, color = "black", linewidth = 0.7)
ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_celltype.png")),
       p_ct, width = 8, height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_celltype.pdf")),
       p_ct, width = 8, height = 6, bg = "white")

p_pt <- ggplot(plot_df, aes(umap1, umap2, color = pseudotime)) +
  geom_point(size = 0.6, alpha = 0.8) +
  scale_color_viridis_c(name = "Pseudotime") +
  theme_cowplot(font_size = 18) +
  labs(x = "UMAP1", y = "UMAP2",
       title = paste0(dataset, " ", stage, " pseudotime (curve1) + lineages"))
if (DRAW_CURVES && nrow(all_curves_df) > 0)
  p_pt <- p_pt + geom_path(data = all_curves_df,
                           aes(x = umap1, y = umap2, group = factor(curve)),
                           inherit.aes = FALSE, color = "black", linewidth = 0.7)
ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_pseudotime.png")),
       p_pt, width = 8, height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_pseudotime.pdf")),
       p_pt, width = 8, height = 6, bg = "white")

if (n_curves > 1) {
  for (i in seq_len(n_curves)) {
    dtmp <- data.frame(umap1 = rd[, 1], umap2 = rd[, 2], pt = as.numeric(pt_mat[, i]))
    pp <- ggplot(dtmp, aes(umap1, umap2, color = pt)) +
      geom_point(size = 0.6, alpha = 0.8) +
      scale_color_viridis_c(name = "Pseudotime") +
      theme_cowplot(font_size = 18) +
      labs(x = "UMAP1", y = "UMAP2",
           title = paste0(dataset, " ", stage, " lineage", i))
    if (DRAW_CURVES) {
      crv_i <- crvs[[i]]$s
      pp <- pp + geom_path(data = data.frame(x = crv_i[, 1], y = crv_i[, 2]),
                           aes(x = x, y = y), inherit.aes = FALSE,
                           color = "black", linewidth = 0.7)
    }
    ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_lineage", i, ".png")),
           pp, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_lineage", i, ".pdf")),
           pp, width = 8, height = 6, bg = "white")
  }
}
cat("saved to", out_dir, "\n")
