#!/usr/bin/env Rscript
# ============================================================
# monocle2_fix_fast.R (snRNA-Normal 删除指定 celltype + 高区分度配色)
# 用法: Rscript monocle2_fix_fast.R <dataset> <stage>
# 仅在 dataset=snRNA, stage=Normal 时删除 KRT17_cancer cells / FABP1_enterocytes
# ============================================================
options(stringsAsFactors = FALSE)
set.seed(123)
suppressPackageStartupMessages({
  library(monocle); library(ggplot2); library(cowplot)
})
args <- commandArgs(trailingOnly = TRUE)
dataset <- args[1]; stage <- args[2]
if (is.na(dataset) || is.na(stage)) stop("usage: Rscript monocle2_fix_fast.R <dataset> <stage>")
cat("===== fix-fast dataset =", dataset, " stage =", stage, " =====\n")

BASE <- "/home/argo/谷雨26暑假任务/Immune/trajectory/epi_trajectory_20260822"
OUT <- file.path(BASE, paste0("monocle2_R_", dataset), stage)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
rds_file <- file.path(OUT, paste0(dataset, "_", stage, "_cds.rds"))
if (!file.exists(rds_file)) stop("cds.rds not found: ", rds_file)

cds <- readRDS(rds_file)
cat("cells:", ncol(cds), "\n")

# ---- 诊断: 打印精确拼写 ----
cat("\n===== EXACT celltype_v26 spellings =====\n")
print(sort(unique(as.character(pData(cds)$celltype_v26))))
cat("===== END =====\n\n")

# ---- MST + root ----
mst <- minSpanningTree(cds)
cat("MST vertices:", length(igraph::V(mst)), "\n")
closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
stopifnot(!is.null(closest_vertex))
cell_vname <- igraph::V(mst)[closest_vertex[, 1]]$name

root_cell <- NULL
ri <- file.path(OUT, "root_info.csv")
if (file.exists(ri)) {
  rinf <- read.csv(ri, check.names = FALSE, stringsAsFactors = FALSE)
  root_cell <- rinf$root_cell[1]
}
if (is.na(root_cell) || !(root_cell %in% rownames(pData(cds)))) {
  cat("root_cell unavailable, recomputing...\n")
  CYTO_FILE <- if (dataset == "scRNA") {
    "/home/argo/谷雨26暑假任务/Immune/trajectory/scRNA_CT2/scRNA_cytotrace2_scores.csv"
  } else {
    file.path(BASE, "snRNA_CT2/snRNA_cytotrace2_scores.csv")
  }
  ct_scores <- read.csv(CYTO_FILE, check.names = FALSE, stringsAsFactors = FALSE)
  pd <- pData(cds)
  ct_scores <- ct_scores[ct_scores$cell %in% rownames(pd), ]
  prolif <- ct_scores[ct_scores$celltype %in% c("Proliferating", "Stem cells"), ]
  if (nrow(prolif) == 0) stop("no Proliferating cells with CytoTRACE")
  root_cell <- prolif$cell[which.max(prolif$cytotrace_score)]
  cat("recomputed root_cell:", root_cell, "\n")
}

root_vertex <- cell_vname[match(root_cell, rownames(pData(cds)))]
if (is.na(root_vertex)) root_vertex <- igraph::V(mst)$name[1]
cat("root_cell:", root_cell, " -> MST vertex:", root_vertex, "\n")

cc <- monocle:::extract_ddrtree_ordering(cds, root_vertex)
pData(cds)$Pseudotime <- cc[cell_vname, ]$pseudo_time
pData(cds)$State <- as.integer(as.character(cc[cell_vname, ]$cell_state))
cat("States:", paste(sort(unique(cds$State)), collapse = ","), "\n")

# ============================================================
# ★★★ 细胞类型重命名 (relabel) ★★★
# ============================================================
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

if (length(relabel_map) > 0) {
  cat("\n===== Relabeling celltypes =====\n")
  celltype_vec <- as.character(pData(cds)$celltype_v26)
  celltype_vec <- trimws(celltype_vec)
  for (i in seq_along(relabel_map)) {
    old_name <- trimws(names(relabel_map)[i])
    new_name <- relabel_map[[i]]
    idx <- which(celltype_vec == old_name)
    if (length(idx) == 0) idx <- grep(old_name, celltype_vec, ignore.case = TRUE, value = FALSE)
    if (length(idx) > 0) {
      celltype_vec[idx] <- new_name
      cat("  ", old_name, "->", new_name, ":", length(idx), "cells\n")
    } else {
      cat("  WARNING:", old_name, "not found, skip\n")
    }
  }
  pData(cds)$celltype_v26 <- factor(celltype_vec)
  cat("celltypes after relabel:\n")
  print(sort(unique(pData(cds)$celltype_v26)))
}

# ============================================================
# ★★★ 仅在 snRNA + Normal 时删除指定细胞类型 ★★★
# ============================================================
DROP_TYPES <- character(0)
if (dataset == "snRNA" && stage == "Normal") {
  DROP_TYPES <- c("KRT17_cancer cells", "FABP1_enterocytes")
  cat("\n===== [snRNA/Normal] Dropping celltypes =====\n")
  cat("  types to drop:", paste(DROP_TYPES, collapse = ", "), "\n")
  before <- ncol(cds)
  keep <- !as.character(pData(cds)$celltype_v26) %in% DROP_TYPES
  cat("  dropped cells:", sum(!keep), "(of", before, ")\n")
  cds <- cds[, keep]
  cat("  cells after drop:", ncol(cds), "\n")
  # 删除后重新映射 MST / root 相关对象（避免 row 不一致）
  # 注意: 若 root_cell 被删，需重选 root
  if (!root_cell %in% rownames(pData(cds))) {
    cat("  WARNING: root_cell was dropped, re-selecting from remaining Proliferating/Stem cells\n")
    remaining_prolif <- rownames(pData(cds))[
      pData(cds)$celltype_v26 %in% c("Proliferating", "Stem cells")
    ]
    if (length(remaining_prolif) == 0) stop("No Stem/Proliferating cells remain after dropping")
    root_cell <- remaining_prolif[1]
    root_vertex <- cell_vname[match(root_cell, rownames(pData(cds)))]
    if (is.na(root_vertex)) root_vertex <- igraph::V(mst)$name[1]
    cc <- monocle:::extract_ddrtree_ordering(cds, root_vertex)
    pData(cds)$Pseudotime <- cc[cell_vname, ]$pseudo_time
    pData(cds)$State <- as.integer(as.character(cc[cell_vname, ]$cell_state))
    cat("  new root_cell:", root_cell, "\n")
  }
}

# ============================================================
# ★★★ Nature 高区分度统一配色 ★★★
# ============================================================
NATURE_PAL <- c(
  "Stem cells"          = "#D7191C",
  "KRT17_cancer cells"  = "#8C510A",
  "SPEM"                = "#E76F51",
  "FABP1_enterocytes"   = "#007F5C",
  "Goblet"              = "#6A3D9A",
  "EEC"                 = "#1D3557",
  "MNC"                 = "#00B4D8",
  "IL33_MNC"            = "#2A9D8F",
  "PMC"                = "#E9C46A",
  "Inflamed_PMC"        = "#C77DFF",
  "Parietal"            = "#457B9D",
  "Chief cells"         = "#5C6B73"
)
extra_pal <- c("#FF7F00", "#CAB2D6", "#33A02C", "#FB8072", "#80B1D3")

bio_order <- c("Stem cells", "KRT17_cancer cells", "SPEM",
               "FABP1_enterocytes", "Goblet", "EEC",
               "MNC", "IL33_MNC", "PMC", "Inflamed_PMC",
               "Parietal", "Chief cells")
current_types <- unique(as.character(pData(cds)$celltype_v26))

missing_types <- setdiff(current_types, names(NATURE_PAL))
if (length(missing_types) > 0) {
  cat("WARNING: extra types not in NATURE_PAL, using fallback colors:",
      paste(missing_types, collapse = ", "), "\n")
  for (k in seq_along(missing_types)) {
    NATURE_PAL[missing_types[k]] <- extra_pal[(k - 1) %% length(extra_pal) + 1]
  }
}

bio_levels <- intersect(bio_order, current_types)
remaining <- setdiff(current_types, bio_levels)
color_vector <- NATURE_PAL[c(bio_levels, remaining)]

write.csv(data.frame(celltype = names(color_vector), color = unname(color_vector),
                     stringsAsFactors = FALSE),
          file.path(OUT, paste0(dataset, "_", stage, "_celltype_colors.csv")),
          row.names = FALSE)
write.csv(data.frame(celltype = names(NATURE_PAL), color = unname(NATURE_PAL),
                     stringsAsFactors = FALSE),
          file.path(BASE, paste0("monocle2_R_", dataset), "_global_celltype_colors.csv"),
          row.names = FALSE)

# ============================================================
# 保存 (pseudotime.csv 也已剔除被删细胞)
# ============================================================
saveRDS(cds, rds_file)
pt_df <- data.frame(cell = rownames(pData(cds)), Pseudotime = cds$Pseudotime,
                    State = cds$State, celltype_v26 = pData(cds)$celltype_v26)
write.csv(pt_df, file.path(OUT, paste0(dataset, "_", stage, "_pseudotime.csv")), row.names = FALSE)
root_info <- data.frame(
  dataset = dataset, stage = stage, root_cell = root_cell,
  root_state = as.character(pData(cds)[root_cell, "State"]),
  root_method = "Proliferating_max_CytoTRACE (fix-fast)",
  cytotrace_col = "cytotrace_score", top_pct = 0.1, stringsAsFactors = FALSE
)
write.csv(root_info, file.path(OUT, "root_info.csv"), row.names = FALSE)

# ============================================================
# 重绘图
# ============================================================
cat("NA cells in celltype_v26:", sum(is.na(pData(cds)$celltype_v26)), "\n")
pData(cds)$celltype_v26 <- factor(pData(cds)$celltype_v26,
                                   levels = c(bio_levels, remaining))

S_plot <- t(reducedDimS(cds))
plot_df <- data.frame(Dim1 = S_plot[, 1], Dim2 = S_plot[, 2],
                      State = as.character(pData(cds)$State),
                      celltype = pData(cds)$celltype_v26,
                      Pseudotime = as.numeric(pData(cds)$Pseudotime))
draw_base <- function() ggplot(plot_df, aes(Dim1, Dim2)) + geom_point(size = 0.6, alpha = 0.7)
p_state <- draw_base() + aes(color = State) + theme_cowplot(font_size = 22) +
  theme(legend.position = "top") + labs(x = "Component 1", y = "Component 2")
p_ct <- draw_base() + aes(color = celltype) +
  scale_color_manual(values = color_vector, drop = FALSE) +
  theme_cowplot(font_size = 22) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "Component 1", y = "Component 2")
p_pt <- draw_base() + aes(color = Pseudotime) + scale_color_viridis_c() +
  theme_cowplot(font_size = 22) + labs(x = "Component 1", y = "Component 2")
for (ext in c("png", "pdf")) {
  ggsave(file.path(OUT, paste0(dataset, "_", stage, "_State.", ext)), p_state,
         width = 8.5, height = 6, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(dataset, "_", stage, "_celltype.", ext)), p_ct,
         width = 8.5, height = 6, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(dataset, "_", stage, "_pseudotime.", ext)), p_pt,
         width = 8.5, height = 6, dpi = 300, bg = "white")
}
cat("saved to", OUT, "\n")
cat("===== DONE =====\n")