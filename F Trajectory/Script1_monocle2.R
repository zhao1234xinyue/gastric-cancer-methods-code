# Script 1: Monocle2 pseudotime and trajectory-associated genes.
# Corresponds to Methods section 6.
# Environment: R, monocle 2.36.9213, clusterProfiler.

suppressPackageStartupMessages({
  library(monocle)
  library(clusterProfiler)
  library(dplyr)
})

set.seed(123)
ct2_dir <- Sys.getenv("CT2_OUT", "cytotrace2_out")
out_dir <- Sys.getenv("MONOCLE2_OUT", "monocle2_out")
dataset <- Sys.getenv("DATASET", "scRNA")
stage   <- Sys.getenv("STAGE", "AGC")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cds_file <- file.path(out_dir, paste0(dataset, "_", stage, "_cds.rds"))
cds <- readRDS(cds_file)

# Root: cell with the highest CytoTRACE2 score among Stem/Proliferating cells.
score_file <- file.path(ct2_dir, paste0(dataset, "_CT2/",
                                       paste0(dataset, "_scores.csv")))
ct <- read.csv(score_file, stringsAsFactors = FALSE)
ct <- ct[ct$cell %in% rownames(pData(cds)), ]
root_pool <- ct[ct$celltype %in% c("Stem cells", "Proliferating"), ]
root_cell <- root_pool$cell[which.max(root_pool$score)]

mst <- minSpanningTree(cds)
closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
vertex <- igraph::V(mst)[closest[, 1]]$name
root_vertex <- vertex[match(root_cell, rownames(pData(cds)))]
ord <- monocle:::extract_ddrtree_ordering(cds, root_vertex)
pData(cds)$Pseudotime <- ord[vertex, ]$pseudo_time
pData(cds)$State <- as.integer(as.character(ord[vertex, ]$cell_state))

# Trajectory-associated genes: natural-spline model on pseudotime.
deg <- differentialGeneTest(cds, fullModelFormulaStr = "~spline.np(Pseudotime, df = 5)",
                            cores = 4)
deg <- deg[deg$qval < 0.01, ]
write.csv(deg, file.path(out_dir, paste0(dataset, "_", stage, "_deg.rds.txt")),
          row.names = FALSE)

# Pseudotime binning: 20 intervals, then gene-wise z-score and Spearman trend.
pt <- pData(cds)$Pseudotime
bins <- cut(pt, breaks = 20, labels = FALSE)
expr <- as.matrix(exprs(cds)[rownames(deg), , drop = FALSE])
bin_mean <- sapply(seq_len(20), function(b) rowMeans(expr[, bins == b, drop = FALSE]))
z <- t(scale(t(bin_mean)))
rho <- apply(z, 1, function(x) cor.test(x, seq_len(20), method = "spearman")$estimate)
trend <- data.frame(gene = rownames(z), rho = as.numeric(rho),
                    direction = ifelse(rho > 0.3, "up",
                                       ifelse(rho < -0.3, "down", "transient")))
write.csv(trend, file.path(out_dir, paste0(dataset, "_", stage, "_trend.csv")),
          row.names = FALSE)

# Branch-dependent genes at the observed branch points.
beam <- BEAM(cds, branch_point = 1, cores = 4)
beam <- beam[beam$qval < 0.01, ]
go <- enrichGO(gene = rownames(beam), OrgDb = org.Hs.eg.db,
               keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
               pvalueCutoff = 0.05, qvalueCutoff = 0.1)
write.csv(as.data.frame(go), file.path(out_dir, paste0(dataset, "_", stage, "_beam_go.csv")),
          row.names = FALSE)

saveRDS(cds, file.path(out_dir, paste0(dataset, "_", stage, "_ordered_cds.rds")))
