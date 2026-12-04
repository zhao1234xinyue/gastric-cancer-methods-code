#!/usr/bin/env Rscript
# ============================================================
# slingshot 拟合 + 后处理
#   ① 细胞类型改名 (relabel)
#   ② 疾病分组 Group 改名 -> Adjacent / AGC / CAG / EGC / IM / SG / Normal
#   ③ ★ stage 真正参与细胞筛选 (按 Group 列做 subset)
#   ④ ★ 全局固定配色: 所有 stage 中相同细胞类型颜色一致
#   ⑤ ★ snRNA + Normal: 删除 FABP1_enterocytes / KRT17_cancer cells / SPEM / Goblet
#   ⑥ ★ 删除 UMAP 右下角孤立小散点 (全图 DBSCAN noise ∩ 右下角, 所有 stage 通用)
#   ⑦ use.median = TRUE 绕开 matrixStats useNames bug
#
# 用法: Rscript slingshot_post.R <dataset> <stage>
#   scRNA 可用 stage: Adjacent, AGC, CAG, EGC, IM, SG
#   snRNA 可用 stage: AGC, CAG, EGC, IM, Normal, SG
# 示例: Rscript slingshot_post.R scRNA SG
#       Rscript slingshot_post.R snRNA Normal
# ============================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  library(dbscan)
})

# ============================================================
# ★ 全局固定配色 (所有 stage 共用, 保证同一细胞类型颜色一致)
# ============================================================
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
EXTRA_PAL <- c("#FF7F00","#CAB2D6","#33A02C","#FB8072","#80B1D3")

# ============================================================
# ★ 右下角孤立小散点删除函数
#   判据: 全图 DBSCAN 判为 noise(孤立) 且 位于右下角 且 kNN距离异常大
#   同时限制删除上限, 避免误删主群细胞
# ============================================================
remove_corner_dots <- function(rd, cl, sc, max_remove = 60, verbose = TRUE) {
  n <- nrow(rd)
  if (n < 200) return(list(rd = rd, cl = cl, sc = sc))

  med1 <- median(rd[, 1]); med2 <- median(rd[, 2])
  mad1 <- mad(rd[, 1]);    mad2 <- mad(rd[, 2])
  if (!is.finite(mad1) || mad1 <= 0) mad1 <- stats::sd(rd[, 1])
  if (!is.finite(mad2) || mad2 <= 0) mad2 <- stats::sd(rd[, 2])
  if (!is.finite(mad1) || mad1 <= 0) mad1 <- 1
  if (!is.finite(mad2) || mad2 <= 0) mad2 <- 1

  # 右下角: umap1 大于中位数 且 umap2 小于中位数
  in_corner <- (rd[, 1] > med1) & (rd[, 2] < med2)

  rm_idx <- integer(0)

  # --- 方法1: 全图 DBSCAN, 取 noise 且在右下角且异常孤立的点 ---
  kk <- min(10, n - 1)
  knn_d <- dbscan::kNNdist(rd, k = kk)
  knn_d[!is.finite(knn_d)] <- 0
  eps_est <- stats::median(knn_d)
  if (is.finite(eps_est) && eps_est > 0) {
    mp <- max(5, min(15, floor(n * 0.001)))
    dbres <- dbscan::dbscan(rd, eps = eps_est, minPts = mp)
    noise <- which(dbres$cluster == 0)
    very_iso <- knn_d > 2 * eps_est          # 确实很孤立
    cand <- noise[in_corner[noise] & very_iso[noise]]
    if (length(cand) > 0) rm_idx <- cand
    if (verbose)
      cat("  [corner] 全图DBSCAN noise:", length(noise),
          " 右下+孤立:", length(cand), "\n")
  }

  # --- 方法2 (fallback): 只在右下角子区域跑 DBSCAN 找 noise ---
  if (length(rm_idx) == 0 && sum(in_corner) > 10) {
    sub <- rd[in_corner, , drop = FALSE]
    k2 <- max(1, min(4, nrow(sub) - 1))
    eps2 <- stats::median(dbscan::kNNdist(sub, k = k2))
    if (is.finite(eps2) && eps2 > 0) {
      db2 <- dbscan::dbscan(sub, eps = eps2, minPts = 5)
      nz <- which(db2$cluster == 0)
      if (length(nz) > 0) {
        rm_idx <- which(in_corner)[nz]
        if (verbose) cat("  [corner] 子区域DBSCAN 删除:", length(rm_idx), "\n")
      }
    }
  }

  # --- 限制删除总量 (只删最靠右下的) ---
  if (length(rm_idx) > max_remove) {
    corner_score <- (rd[, 1] - med1)/mad1 - (rd[, 2] - med2)/mad2
    ord <- order(corner_score[rm_idx], decreasing = TRUE)
    rm_idx <- rm_idx[ord][seq_len(max_remove)]
    if (verbose) cat("  [corner] 超过上限, 只删最靠右下的", max_remove, "个\n")
  }

  if (length(rm_idx) == 0) {
    if (verbose) cat("  [corner] 未发现右下角孤立散点\n")
    return(list(rd = rd, cl = cl, sc = sc))
  }

  if (verbose) cat("  [corner] 删除右下角散点:", length(rm_idx), "个\n")
  list(rd = rd[-rm_idx, , drop = FALSE], cl = cl[-rm_idx], sc = sc[-rm_idx])
}

# ============================================================
# 版本诊断
# ============================================================
cat("\n===== 版本诊断 =====\n")
for (p in c("matrixStats","MatrixGenerics","DelayedMatrixStats",
            "sparseMatrixStats","SparseArray","TrajectoryUtils","slingshot")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "未安装")
  cat(sprintf("%-20s %s\n", p, v))
}
cat("====================\n\n")

args <- commandArgs(trailingOnly = TRUE)
dataset <- args[1]
stage   <- args[2]
if (is.na(dataset) || is.na(stage)) {
  stop("usage: Rscript slingshot_post.R <dataset> <stage>")
}

ROOT_TYPE <- "Stem cells"
GROUP_COL <- "Group"

cat("===== slingshot-post dataset =", dataset, " stage =", stage,
    " root =", ROOT_TYPE, " =====\n")

BASE <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
OUT <- file.path(BASE, paste0("slingshot_R_", dataset, "_rerun"), stage)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cat("output dir =", OUT, "\n")

# ============================================================
# 疾病分组改名映射
# ============================================================
group_relabel_map <- list(
  "Adjacent normal gastric mucosa" = "Adjacent",
  "Advanced cancer"                = "AGC",
  "Chronic atrophic gastritis"     = "CAG",
  "Early cancer"                   = "EGC",
  "Intestinal Metaplasia"          = "IM",
  "Superficial Gastritis"          = "SG",
  "Normal"                         = "Normal"
)

# 细胞类型改名映射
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

# ============================================================
# 1. 读取 Seurat 对象
# ============================================================
obj_file <- file.path(BASE, paste0("epi_", dataset, "_with_umap.rds"))
if (!file.exists(obj_file)) stop("Seurat object not found: ", obj_file)

obj <- readRDS(obj_file)
if (is.null(obj@reductions$umap)) stop("object has no umap reduction")

# ============================================================
# 2. 疾病分组改名 + stage 校验 + 真正筛选
# ============================================================
if (!GROUP_COL %in% colnames(obj@meta.data)) {
  stop("meta.data 中找不到分组列 '", GROUP_COL, "'! 现有列: ",
       paste(colnames(obj@meta.data), collapse = ", "))
}

grp <- trimws(as.character(obj@meta.data[[GROUP_COL]]))
for (i in seq_along(group_relabel_map)) {
  old_name <- trimws(names(group_relabel_map)[i])
  new_name <- group_relabel_map[[i]]
  idx <- which(grp == old_name)
  if (length(idx) == 0) idx <- grep(old_name, grp, ignore.case = TRUE, value = FALSE)
  if (length(idx) > 0) grp[idx] <- new_name
}
obj@meta.data[[GROUP_COL]] <- grp

cat("\n===== ", dataset, " 可用疾病分组 (改名后) =====\n", sep = "")
print(table(grp, useNA = "always"))
avail_stages <- sort(unique(grp[!is.na(grp) & grp != ""]))
cat("可用 stage:", paste(avail_stages, collapse = ", "), "\n")

if (!stage %in% grp) {
  cat("\n❌ ERROR: stage '", stage, "' 不在 ", dataset, " 的 Group 列中!\n", sep = "")
  cat("   可用 stage:", paste(avail_stages, collapse = ", "), "\n")
  cat("   提示: scRNA 无 Normal(用 Adjacent); snRNA 才有 Normal\n")
  stop("请从可用 stage 中选择")
}

keep_stage <- grp == stage
cat("\n筛选 stage =", stage, ": 保留", sum(keep_stage), "个细胞 (原有", ncol(obj), "个)\n")
if (sum(keep_stage) < 10) cat("⚠️ WARNING: 该 stage 细胞数 < 10, 可能不足以拟合轨迹\n")
obj <- obj[, keep_stage]
cat("subset 后细胞数:", ncol(obj), "\n")

# ============================================================
# 3. 提取坐标 / 细胞类型
# ============================================================
rd <- as.matrix(obj@reductions$umap@cell.embeddings)
cl <- as.character(obj@meta.data$celltype_v26)
seurat_clusters <- as.character(obj@meta.data$seurat_clusters)
cat("cells:", nrow(rd), "\n")

# ============================================================
# 4. 细胞类型改名 (relabel)
# ============================================================
celltype_vec <- trimws(cl)
for (i in seq_along(relabel_map)) {
  old_name <- trimws(names(relabel_map)[i])
  new_name <- relabel_map[[i]]
  idx <- which(celltype_vec == old_name)
  if (length(idx) == 0) idx <- grep(old_name, celltype_vec, ignore.case = TRUE, value = FALSE)
  if (length(idx) > 0) celltype_vec[idx] <- new_name
}
cl <- celltype_vec
cat("relabel done. celltypes:", paste(sort(unique(cl)), collapse = ", "), "\n")

# ============================================================
# ⑤ snRNA + Normal: 删除指定细胞类型 (用 relabel 后的新名字)
# ============================================================
if (dataset == "snRNA" && stage == "Normal") {
  remove_types <- c("FABP1_enterocytes", "KRT17_cancer cells", "SPEM", "Goblet")
  exist <- remove_types[remove_types %in% unique(cl)]
  if (length(exist) > 0) {
    keep_ct <- !cl %in% exist
    cat("snRNA Normal: 删除细胞类型 [", paste(exist, collapse = ", "),
        "] 共", sum(!keep_ct), "个细胞\n")
    rd <- rd[keep_ct, , drop = FALSE]
    cl <- cl[keep_ct]
    seurat_clusters <- seurat_clusters[keep_ct]
    cat("删除后细胞数:", nrow(rd), "\n")
  } else {
    cat("snRNA Normal: 指定的删除类型均不存在, 跳过\n")
  }
}

# ============================================================
# 5. 基础过滤
# ============================================================
bad <- is.na(seurat_clusters) | seurat_clusters == "" | is.na(cl) | cl == ""
if (sum(bad) > 0) {
  cat("Removing", sum(bad), "cells with NA/empty cluster or celltype\n")
  rd <- rd[!bad, , drop = FALSE]; cl <- cl[!bad]; seurat_clusters <- seurat_clusters[!bad]
}

cluster_counts <- table(seurat_clusters)
keep_clusters <- names(cluster_counts)[cluster_counts >= 3]
cat("keeping clusters with >= 3 cells:", paste(keep_clusters, collapse = ", "), "\n")
keep_cells <- seurat_clusters %in% keep_clusters
rd <- rd[keep_cells, , drop = FALSE]; cl <- cl[keep_cells]; seurat_clusters <- seurat_clusters[keep_cells]

finite_rows <- apply(rd, 1, function(r) all(is.finite(r)))
if (sum(!finite_rows) > 0) {
  cat("Removing", sum(!finite_rows), "cells with non-finite UMAP coords\n")
  rd <- rd[finite_rows, , drop = FALSE]; cl <- cl[finite_rows]; seurat_clusters <- seurat_clusters[finite_rows]
}

# ============================================================
# ⑥ 删除 UMAP 右下角孤立小散点 (所有 dataset/stage 通用)
# ============================================================
REMOVE_CORNER <- TRUE
if (REMOVE_CORNER && nrow(rd) > 100) {
  cat("---- 右下角散点检测 ----\n")
  res <- remove_corner_dots(rd, cl, seurat_clusters, max_remove = 60)
  rd <- res$rd; cl <- res$cl; seurat_clusters <- res$sc

  # 删除后重新过滤 <3 细胞的 cluster
  if (nrow(rd) > 0) {
    cc2 <- table(seurat_clusters)
    keep2 <- seurat_clusters %in% names(cc2)[cc2 >= 3]
    if (sum(!keep2) > 0) {
      cat("re-filtering", sum(!keep2), "cells in tiny clusters after corner removal\n")
      rd <- rd[keep2, , drop = FALSE]; cl <- cl[keep2]; seurat_clusters <- seurat_clusters[keep2]
    }
  }
}

seurat_clusters <- factor(seurat_clusters)
cat("cells entering slingshot:", nrow(rd), "\n")
cat("celltypes:", paste(sort(unique(cl)), collapse = ", "), "\n")

# ============================================================
# 6. 自动识别起点 cluster
# ============================================================
root_mask <- cl == ROOT_TYPE
if (sum(root_mask) == 0) stop("ERROR: no cells with celltype == '", ROOT_TYPE, "'")
root_cluster_table <- table(seurat_clusters[root_mask])
cat("Stem cells cluster distribution:\n"); print(root_cluster_table)
root_cluster <- names(which.max(root_cluster_table))
cat("Auto-selected root_cluster =", root_cluster, "\n")

# ============================================================
# 7. 构建 SCE
# ============================================================
sce <- SingleCellExperiment(
  colData = DataFrame(cluster = seurat_clusters, celltype = cl)
)
colnames(sce) <- rownames(rd)
reducedDims(sce) <- SimpleList(UMAP = as.matrix(rd))

# ============================================================
# 8. 跑 slingshot (use.median=TRUE 绕开 useNames bug)
# ============================================================
cat("Running slingshot with start.clus =", root_cluster, "...\n")
sce <- slingshot(
  sce,
  clusterLabels = "cluster",
  start.clus    = root_cluster,
  reducedDim    = "UMAP",
  use.median    = TRUE
)
saveRDS(sce, file.path(OUT, paste0(dataset, "_", stage, "_slingshot.rds")))

# ============================================================
# 9. 提取 pseudotime
# ============================================================
pt_mat <- slingPseudotime(sce)
n_curves <- ncol(pt_mat)
if (is.null(colnames(pt_mat))) colnames(pt_mat) <- paste0("curve", seq_len(n_curves))
cat("n curves:", n_curves, "\n")

# ============================================================
# 10. 绘图数据 + 固定配色
# ============================================================
plot_df <- data.frame(
  umap1 = rd[, 1], umap2 = rd[, 2],
  celltype = cl, pseudotime = as.numeric(pt_mat[, 1])
)

# 补齐固定配色中缺失的类型 (保证不出现灰色 NA)
cur_types <- sort(unique(plot_df$celltype))
miss <- setdiff(cur_types, names(FIXED_PAL))
if (length(miss) > 0) {
  for (k in seq_along(miss)) {
    FIXED_PAL[miss[k]] <- EXTRA_PAL[(k - 1) %% length(EXTRA_PAL) + 1]
  }
}

pt_df <- data.frame(
  cell = rownames(rd), umap1 = rd[, 1], umap2 = rd[, 2],
  celltype_v26 = cl, Group = stage
)
pt_df <- cbind(pt_df, as.data.frame(pt_mat))
write.csv(pt_df, file.path(OUT, paste0(dataset, "_", stage, "_slingshot_pseudotime.csv")),
          row.names = FALSE)
cat("pseudotime csv (multi-curve) saved\n")

# 输出本 stage 使用的颜色表 (便于核对跨 stage 一致性)
write.csv(
  data.frame(celltype = cur_types,
             color = unname(FIXED_PAL[cur_types])),
  file.path(OUT, paste0(dataset, "_", stage, "_celltype_colors.csv")),
  row.names = FALSE
)

# ============================================================
# 11. 绘图
# ============================================================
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
if (nrow(all_curves_df) > 0)
  p_ct <- p_ct + geom_path(data = all_curves_df,
    aes(x = umap1, y = umap2, group = factor(curve)),
    inherit.aes = FALSE, color = "black", linewidth = 0.7)
ggsave(file.path(OUT, paste0(dataset, "_", stage, "_celltype.png")),
       p_ct, width = 8, height = 6, dpi = 300, bg = "white")
ggsave(file.path(OUT, paste0(dataset, "_", stage, "_celltype.pdf")),
       p_ct, width = 8, height = 6, bg = "white")

p_pt <- ggplot(plot_df, aes(umap1, umap2, color = pseudotime)) +
  geom_point(size = 0.6, alpha = 0.8) +
  scale_color_viridis_c(name = "Pseudotime") +
  theme_cowplot(font_size = 18) +
  labs(x = "UMAP1", y = "UMAP2",
       title = paste0(dataset, " ", stage, " pseudotime (curve1) + lineages"))
if (nrow(all_curves_df) > 0)
  p_pt <- p_pt + geom_path(data = all_curves_df,
    aes(x = umap1, y = umap2, group = factor(curve)),
    inherit.aes = FALSE, color = "black", linewidth = 0.7)
ggsave(file.path(OUT, paste0(dataset, "_", stage, "_pseudotime.png")),
       p_pt, width = 8, height = 6, dpi = 300, bg = "white")
ggsave(file.path(OUT, paste0(dataset, "_", stage, "_pseudotime.pdf")),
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
    crv_i <- crvs[[i]]$s
    pp <- pp + geom_path(data = data.frame(x = crv_i[, 1], y = crv_i[, 2]),
      aes(x = x, y = y), inherit.aes = FALSE, color = "black", linewidth = 0.7)
    ggsave(file.path(OUT, paste0(dataset, "_", stage, "_lineage", i, ".png")),
           pp, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(file.path(OUT, paste0(dataset, "_", stage, "_lineage", i, ".pdf")),
           pp, width = 8, height = 6, bg = "white")
  }
}

cat("post-processing saved to", OUT, "\n")
cat("===== DONE =====\n")