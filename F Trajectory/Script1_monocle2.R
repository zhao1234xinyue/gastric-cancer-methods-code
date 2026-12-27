# Script 1: Monocle2 pseudotime, trajectory-associated genes, gene modules,
# branch-dependent genes (BEAM) and trajectory plots.
# Figure correspondence: Fig. 3e (Component 1/2 by cell type), Fig. 3f
# (Component 1/2 by pseudotime), Fig. 3g (State colour key). The sm.ns,
# gene-module, GO-BP and BEAM outputs are not plotted in the final figures.
#
# Aligned with the remote analysis code (argo):
#   - CytoTRACE2 root selection, DDRTree ordering, cell-type relabel, 12-colour
#     palette, pseudotime CSV and state/celltype/pseudotime plots:
#       epi_trajectory_20260822/monocle2_fix_fast.R
#       (igraph 2.x compatibility patch from monocle_R/monocle2_fix_order.R)
#   - sm.ns natural-spline DEG, 20-bin z-score, Spearman trend direction and
#     ward.D2 gene modules (k = 3:6):
#       /var/tmp/cellchat_merge/mc2_ns_modules.R
#   - final module mean-z profile, per-module GO-BP and heatmap matrix:
#       /var/tmp/cellchat_merge/finalize_smns.R, smns_heat_z.R
#   - BEAM across all branch points (igraph compatibility patch):
#       /var/tmp/cellchat_merge/beam_full3.R
#   - BEAM GO-BP enrichment:
#       /var/tmp/cellchat_merge/beam_go.R
#
# Environment: R 4.2.2, monocle 2.36.9213, clusterProfiler, org.Hs.eg.db,
#              ggplot2, cowplot, igraph 2.3.3, Matrix, dplyr.
# Usage: Rscript Script1_monocle2.R [dataset] [stage]
#        (defaults to env DATASET="scRNA" / STAGE="AGC")

options(stringsAsFactors = FALSE)
set.seed(123)

suppressPackageStartupMessages({
  library(monocle)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(Matrix)
  library(ggplot2)
  library(cowplot)
  library(igraph)
})

## ---- input / output configuration -----------------------------------------
.args <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(.args) >= 1) .args[1] else Sys.getenv("DATASET", "scRNA")
stage   <- if (length(.args) >= 2) .args[2] else Sys.getenv("STAGE", "AGC")
ct2_dir <- Sys.getenv("CT2_OUT", "cytotrace2_out")
out_dir <- Sys.getenv("MONOCLE2_OUT", "monocle2_out")
cores   <- as.integer(Sys.getenv("CORES", "8"))
QVAL    <- as.numeric(Sys.getenv("QVAL", "0.01"))
NBIN    <- as.integer(Sys.getenv("NBIN", "20"))
KS      <- 3:6
FINAL_K_DEFAULT <- c(SG = 6, CAG = 5, IM = 6, EGC = 6, AGC = 6)
FINAL_K <- suppressWarnings(as.integer(Sys.getenv("FINAL_K", "")))
if (is.na(FINAL_K)) FINAL_K <- unname(FINAL_K_DEFAULT[stage])
if (is.na(FINAL_K)) FINAL_K <- 6L

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cat("===== monocle2 dataset =", dataset, " stage =", stage, " =====\n")

cds_file <- file.path(out_dir, paste0(dataset, "_", stage, "_cds.rds"))
if (!file.exists(cds_file)) stop("cds.rds not found: ", cds_file)
cds <- readRDS(cds_file)
cat("cells:", ncol(cds), " genes:", nrow(cds), "\n")

## ---- 1. CytoTRACE2 root cell + DDRTree ordering ---------------------------
# Root = cell with the highest CytoTRACE2 score among Stem cells / Proliferating.
mst <- minSpanningTree(cds)
closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
stopifnot(!is.null(closest_vertex))
closest_vertex <- closest_vertex[rownames(pData(cds)), , drop = FALSE]
cell_vname <- igraph::V(mst)[closest_vertex[, 1]]$name

root_cell <- NA_character_
ri <- file.path(out_dir, "root_info.csv")
if (file.exists(ri)) {
  rinf <- read.csv(ri, check.names = FALSE)
  if ("root_cell" %in% colnames(rinf)) root_cell <- as.character(rinf$root_cell[1])
}
if (is.na(root_cell) || !(root_cell %in% rownames(pData(cds)))) {
  score_file <- file.path(ct2_dir, paste0(dataset, "_CT2"),
                          paste0(dataset, "_cytotrace2_scores.csv"))
  ct <- read.csv(score_file, check.names = FALSE)
  ct <- ct[ct$cell %in% rownames(pData(cds)), ]
  prolif <- ct[ct$celltype %in% c("Proliferating", "Stem cells"), ]
  if (nrow(prolif) == 0) stop("no Proliferating/Stem cells with CytoTRACE2 scores")
  root_cell <- prolif$cell[which.max(prolif$cytotrace_score)]
  cat("recomputed root_cell (max CytoTRACE2 in Stem/Proliferating):", root_cell, "\n")
}

# monocle 2.36.9213 + igraph 2.3.3: extract_ddrtree_ordering still calls
# graph.dfs() / neimode; patch them to igraph::bfs() / mode at runtime.
.fix_extract_ordering <- function() {
  ns_mc <- asNamespace("monocle")
  f <- get("extract_ddrtree_ordering", envir = ns_mc)
  src <- paste(deparse(f), collapse = "\n")
  if (!grepl("graph\\.dfs\\(", src)) return(invisible(FALSE))
  src <- gsub("graph\\.dfs\\(", "igraph::bfs\\(", src)
  src <- gsub("neimode", "mode", src, fixed = TRUE)
  new_f <- eval(parse(text = src))
  environment(new_f) <- environment(f)
  assignInNamespace("extract_ddrtree_ordering", new_f, ns = "monocle")
  invisible(TRUE)
}
.fix_extract_ordering()

root_vertex <- cell_vname[match(root_cell, rownames(pData(cds)))]
if (is.na(root_vertex)) root_vertex <- igraph::V(mst)$name[1]
cat("root_cell:", root_cell, "-> MST vertex:", root_vertex, "\n")
cc <- monocle:::extract_ddrtree_ordering(cds, root_vertex)
pData(cds)$Pseudotime <- cc[cell_vname, ]$pseudo_time
pData(cds)$State <- as.integer(as.character(cc[cell_vname, ]$cell_state))
cat("States:", paste(sort(unique(pData(cds)$State)), collapse = ","), "\n")

## ---- 2. cell-type relabel and stage-specific exclusions -------------------
relabel_map <- c(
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
celltype_vec <- trimws(as.character(pData(cds)$celltype_v26))
for (i in seq_along(relabel_map)) {
  old_name <- trimws(names(relabel_map)[i]); new_name <- relabel_map[[i]]
  idx <- which(celltype_vec == old_name)
  if (length(idx) == 0) idx <- grep(old_name, celltype_vec, ignore.case = TRUE)
  if (length(idx) > 0) celltype_vec[idx] <- new_name
}
pData(cds)$celltype_v26 <- factor(celltype_vec)

if (dataset == "snRNA" && stage == "Normal") {
  DROP_TYPES <- c("KRT17_cancer cells", "FABP1_enterocytes")
  keep <- !as.character(pData(cds)$celltype_v26) %in% DROP_TYPES
  if (any(!keep)) {
    cat("[snRNA/Normal] dropping", sum(!keep), "cells:",
        paste(DROP_TYPES, collapse = ", "), "\n")
    cds <- cds[, keep]
    if (!(root_cell %in% rownames(pData(cds)))) {
      mst <- minSpanningTree(cds)
      closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
      closest_vertex <- closest_vertex[rownames(pData(cds)), , drop = FALSE]
      cell_vname <- igraph::V(mst)[closest_vertex[, 1]]$name
      remaining <- rownames(pData(cds))[
        pData(cds)$celltype_v26 %in% c("Stem cells", "Proliferating")
      ]
      if (length(remaining) == 0) stop("no Stem/Proliferating cells remain after dropping")
      root_cell <- remaining[1]
      root_vertex <- cell_vname[match(root_cell, rownames(pData(cds)))]
      if (is.na(root_vertex)) root_vertex <- igraph::V(mst)$name[1]
      cc <- monocle:::extract_ddrtree_ordering(cds, root_vertex)
      pData(cds)$Pseudotime <- cc[cell_vname, ]$pseudo_time
      pData(cds)$State <- as.integer(as.character(cc[cell_vname, ]$cell_state))
      cat("root_cell was dropped; new root_cell:", root_cell, "\n")
    }
  }
}

## ---- 3. fixed 12-colour cell-type palette (same across all stages) --------
NATURE_PAL <- c(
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
extra_pal <- c("#FF7F00", "#CAB2D6", "#33A02C", "#FB8072", "#80B1D3")
bio_order <- c("Stem cells", "KRT17_cancer cells", "SPEM",
               "FABP1_enterocytes", "Goblet", "EEC",
               "MNC", "IL33_MNC", "PMC", "Inflamed_PMC",
               "Parietal", "Chief cells")
current_types <- unique(as.character(pData(cds)$celltype_v26))
missing_types <- setdiff(current_types, names(NATURE_PAL))
if (length(missing_types) > 0) {
  for (k in seq_along(missing_types)) {
    NATURE_PAL[missing_types[k]] <- extra_pal[(k - 1) %% length(extra_pal) + 1]
  }
}
bio_levels <- intersect(bio_order, current_types)
remaining  <- setdiff(current_types, bio_levels)
color_vector <- NATURE_PAL[c(bio_levels, remaining)]
pData(cds)$celltype_v26 <- factor(as.character(pData(cds)$celltype_v26),
                                   levels = c(bio_levels, remaining))

write.csv(data.frame(celltype = names(color_vector), color = unname(color_vector)),
          file.path(out_dir, paste0(dataset, "_", stage, "_celltype_colors.csv")),
          row.names = FALSE)

## ---- 4. save ordered object, pseudotime table and root info ---------------
saveRDS(cds, cds_file)
pt_df <- data.frame(cell = rownames(pData(cds)), Pseudotime = cds$Pseudotime,
                    State = cds$State, celltype_v26 = pData(cds)$celltype_v26)
write.csv(pt_df, file.path(out_dir, paste0(dataset, "_", stage, "_pseudotime.csv")),
          row.names = FALSE)
root_info <- data.frame(
  dataset = dataset, stage = stage, root_cell = root_cell,
  root_state = as.character(pData(cds)[root_cell, "State"]),
  root_method = "Proliferating_max_CytoTRACE", cytotrace_col = "cytotrace_score",
  top_pct = 0.1
)
write.csv(root_info, file.path(out_dir, "root_info.csv"), row.names = FALSE)

## ---- 5. sm.ns pseudotime-associated genes + 20-bin trend + modules --------
pd <- pData(cds)
keep_pt <- is.finite(pd$Pseudotime)
cat("cells with finite Pseudotime:", sum(keep_pt), "/", nrow(pd), "\n")
cds_fit <- cds[, keep_pt]
pt <- pData(cds_fit)$Pseudotime
expr <- exprs(cds_fit)

deg <- differentialGeneTest(cds_fit, fullModelFormulaStr = "~sm.ns(Pseudotime)",
                            cores = cores)
deg <- as.data.frame(deg)
deg$gene <- rownames(deg)
sig <- deg[!is.na(deg$qval) & deg$qval < QVAL, ]
cat("sm.ns significant genes (q <", QVAL, "):", nrow(sig), "\n")
if (nrow(sig) < 30) stop("too few sm.ns significant genes (<30)")
write.csv(sig, file.path(out_dir, paste0(dataset, "_", stage, "_smns_DEG.csv")),
          row.names = FALSE)

bins <- cut(pt, breaks = NBIN, labels = FALSE)
g <- intersect(sig$gene, rownames(expr))
M <- matrix(NA, nrow = length(g), ncol = NBIN)
for (b in seq_len(NBIN)) {
  cols <- which(bins == b)
  if (length(cols) > 0) M[, b] <- Matrix::rowMeans(expr[g, cols, drop = FALSE])
}
rownames(M) <- g
Z <- t(scale(t(M)))
Z[is.na(Z)] <- 0

rho <- apply(Z, 1, function(v) cor(seq_len(NBIN), v, method = "spearman"))
direction <- ifelse(rho > 0.3, "up", ifelse(rho < -0.3, "down", "transient"))

dm <- dist(scale(Z))
hc <- hclust(dm, method = "ward.D2")
for (k in KS) {
  mod <- cutree(hc, k = k)
  dd <- data.frame(gene = g, module = paste0("M", mod), direction = direction,
                   trend_rho = rho,
                   pval = sig[match(g, sig$gene), "pval"],
                   qval = sig[match(g, sig$gene), "qval"])
  dd <- dd[order(dd$module, -abs(dd$trend_rho)), ]
  write.csv(dd, file.path(out_dir, sprintf("%s_%s_smns_k%d_genes.csv", dataset, stage, k)),
            row.names = FALSE)
}

## ---- 6. final module mean-z, heatmap matrix and per-module GO-BP ----------
dd_final <- read.csv(file.path(out_dir, sprintf("%s_%s_smns_k%d_genes.csv",
                                                dataset, stage, FINAL_K)))
dd_final$label <- paste0(stage, "-", dd_final$module)
g_f <- intersect(dd_final$gene, rownames(expr))
bins <- cut(pt, breaks = NBIN, labels = FALSE)
M <- matrix(NA, nrow = length(g_f), ncol = NBIN)
for (b in seq_len(NBIN)) {
  cols <- which(bins == b)
  if (length(cols) > 0) M[, b] <- Matrix::rowMeans(expr[g_f, cols, drop = FALSE])
}
rownames(M) <- g_f
Z <- t(scale(t(M)))
Z[is.na(Z)] <- 0
modv <- dd_final$module[match(g_f, dd_final$gene)]

MZ <- matrix(NA, nrow = length(unique(modv)), ncol = NBIN)
rownames(MZ) <- paste0(stage, "-", sort(unique(modv)))
for (m in sort(unique(modv))) {
  idx <- which(modv == m)
  MZ[paste0(stage, "-", m), ] <- colMeans(Z[idx, , drop = FALSE])
}
colnames(MZ) <- paste0("bin", seq_len(NBIN))
write.csv(data.frame(module = rownames(MZ), MZ, check.names = FALSE),
          file.path(out_dir, paste0(dataset, "_", stage, "_final_modmean_z.csv")),
          row.names = FALSE)
write.csv(data.frame(bin = seq_len(NBIN),
                     pt_mid = as.numeric(tapply(pt, bins, mean)),
                     n_cell = as.numeric(table(bins))),
          file.path(out_dir, paste0(dataset, "_", stage, "_bin_info.csv")),
          row.names = FALSE)

peak <- apply(Z, 1, function(v) which.max(v))
dd_final$peak <- peak
dd_final <- dd_final[order(dd_final$module, dd_final$peak, -abs(dd_final$trend_rho)), ]
colnames(Z) <- sprintf("b%02d", seq_len(NBIN))
heat_out <- cbind(dd_final[, c("gene", "module", "label", "direction",
                                "trend_rho", "peak")],
                  as.data.frame(Z[dd_final$gene, , drop = FALSE], check.names = FALSE))
write.csv(heat_out, file.path(out_dir, paste0(dataset, "_", stage, "_heat_z.csv")),
          row.names = FALSE)

go_res <- list()
for (m in sort(unique(dd_final$module))) {
  gg <- unique(dd_final$gene[dd_final$module == m])
  if (length(gg) < 5) next
  eg <- tryCatch(bitr(gg, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db),
                 error = function(e) NULL)
  if (is.null(eg) || nrow(eg) < 3) next
  en <- tryCatch(enrichGO(unique(eg$ENTREZID), OrgDb = org.Hs.eg.db, ont = "BP",
                          pvalueCutoff = 0.05, qvalueCutoff = 0.1, readable = TRUE),
                 error = function(e) NULL)
  if (is.null(en) || nrow(as.data.frame(en)) == 0) {
    go_res[[length(go_res) + 1]] <- data.frame(
      stage = stage, module = m, label = paste0(stage, "-", m),
      n_genes = length(gg), term = "NO_ENRICHMENT", padj = NA, geneID = "", Count = 0)
    next
  }
  ed <- as.data.frame(en)
  ed <- ed[order(ed$p.adjust), ]
  for (i in seq_len(min(40, nrow(ed)))) {
    go_res[[length(go_res) + 1]] <- data.frame(
      stage = stage, module = m, label = paste0(stage, "-", m),
      n_genes = length(gg), term = ed$Description[i], padj = ed$p.adjust[i],
      geneID = ed$geneID[i], Count = ed$Count[i])
  }
}
write.csv(bind_rows(go_res), file.path(out_dir, paste0(dataset, "_", stage, "_final_go_BP.csv")),
          row.names = FALSE)

## ---- 7. BEAM branch-dependent genes across all branch points --------------
# monocle 2.36.9213 + igraph 2.3.3: buildBranchCellDataSet uses deprecated
# nei(); patch it to igraph::neighbors() and add the missing match.arg().
.fix_buildBranch <- function() {
  ns_mc <- asNamespace("monocle")
  f <- get("buildBranchCellDataSet", envir = ns_mc)
  src_lines <- deparse(f)
  if (!any(grepl("nei\\(branch_cell\\)", src_lines))) return(invisible(FALSE))
  i_brace <- which(trimws(src_lines) == "{")[1]
  if (!is.na(i_brace)) {
    src_lines <- append(src_lines,
                        "    progenitor_method <- match.arg(progenitor_method)",
                        after = i_brace)
  }
  src <- paste(src_lines, collapse = "\n")
  src <- gsub("suppressWarnings\\(nei\\(branch_cell\\)\\)",
              "suppressWarnings(igraph::neighbors(pr_graph_cell_proj_mst, branch_cell))",
              src)
  new_f <- eval(parse(text = src))
  environment(new_f) <- environment(f)
  unlockBinding("buildBranchCellDataSet", ns_mc)
  assign("buildBranchCellDataSet", new_f, envir = ns_mc)
  lockBinding("buildBranchCellDataSet", ns_mc)
  if ("package:monocle" %in% search()) {
    pe <- as.environment("package:monocle")
    unlockBinding("buildBranchCellDataSet", pe)
    assign("buildBranchCellDataSet", new_f, envir = pe)
    lockBinding("buildBranchCellDataSet", pe)
  }
  invisible(TRUE)
}
.fix_buildBranch()

branch_points <- cds_fit@auxOrderingData[[cds_fit@dim_reduce_type]]$branch_points
cat("branch_points:", paste(branch_points, collapse = ", "), "\n")
beam_sig <- list()
if (length(branch_points) > 0) {
  for (bi in seq_along(branch_points)) {
    cat("-- BEAM branch_point index", bi, "(", branch_points[bi], ")\n")
    res <- tryCatch(BEAM(cds_fit, branch_point = bi, cores = cores, verbose = FALSE),
                    error = function(e) {
                      cat("BEAM error:", conditionMessage(e), "\n"); NULL })
    if (is.null(res)) next
    write.csv(res, file.path(out_dir, sprintf("%s_%s_bp%d_BEAM_all.csv",
                                              dataset, stage, bi)), row.names = FALSE)
    sub <- res[res$qval < QVAL, , drop = FALSE]
    if (nrow(sub) > 0) {
      write.csv(sub, file.path(out_dir, sprintf("%s_%s_bp%d_BEAM_sig.csv",
                                                dataset, stage, bi)), row.names = FALSE)
      beam_sig[[as.character(bi)]] <- sub
    }
    cat("   rows:", nrow(res), " q <", QVAL, ":", sum(res$qval < QVAL, na.rm = TRUE), "\n")
  }
}

## ---- 8. BEAM GO-BP enrichment ---------------------------------------------
beam_go <- list()
for (bi in names(beam_sig)) {
  d <- beam_sig[[bi]]
  gene_col <- if ("gene_short_name" %in% colnames(d)) d$gene_short_name else rownames(d)
  g_b <- unique(gene_col[!is.na(gene_col)])
  g_b <- g_b[nzchar(g_b)]
  if (length(g_b) < 5) next
  eg <- tryCatch(bitr(g_b, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db),
                 error = function(e) NULL)
  if (is.null(eg) || nrow(eg) < 3) next
  en <- tryCatch(enrichGO(unique(eg$ENTREZID), OrgDb = org.Hs.eg.db, ont = "BP",
                          pvalueCutoff = 0.05, qvalueCutoff = 0.1, readable = TRUE),
                 error = function(e) NULL)
  tag <- sprintf("%s_%s_bp%s", dataset, stage, bi)
  if (is.null(en) || nrow(as.data.frame(en)) == 0) {
    beam_go[[length(beam_go) + 1]] <- data.frame(tag = tag, term = "NO_ENRICHMENT",
                                                 padj = NA)
    next
  }
  ed <- as.data.frame(en)
  ed <- ed[order(ed$p.adjust), ]
  for (i in seq_len(min(10, nrow(ed)))) {
    beam_go[[length(beam_go) + 1]] <- data.frame(tag = tag,
                                                 term = ed$Description[i],
                                                 padj = ed$p.adjust[i])
  }
}
write.csv(bind_rows(beam_go), file.path(out_dir, paste0(dataset, "_", stage, "_beam_go_BP.csv")),
          row.names = FALSE)

## ---- 9. trajectory plots (pure scatter; no MST line / root star) ----------
S_plot <- t(reducedDimS(cds))
plot_df <- data.frame(
  Dim1 = S_plot[, 1], Dim2 = S_plot[, 2],
  State = as.character(pData(cds)$State),
  celltype = pData(cds)$celltype_v26,
  Pseudotime = as.numeric(pData(cds)$Pseudotime)
)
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
  ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_State.", ext)), p_state,
         width = 8.5, height = 6, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_celltype.", ext)), p_ct,
         width = 8.5, height = 6, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(dataset, "_", stage, "_pseudotime.", ext)), p_pt,
         width = 8.5, height = 6, dpi = 300, bg = "white")
}
cat("saved to", out_dir, "\n")
