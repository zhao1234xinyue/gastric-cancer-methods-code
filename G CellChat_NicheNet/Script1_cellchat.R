# Script 1: CellChat communication networks by disease stage.
# Corresponds to Methods section 8.
# Environment: R, CellChat, Seurat.

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
})

set.seed(42)
seu_file <- Sys.getenv("ANNOTATED_RDS", "integrated_annotated.rds")
out_root <- Sys.getenv("CELLCHAT_OUT", "cellchat_out")
group_col <- Sys.getenv("GROUP_COL", "Group")
ct_col <- Sys.getenv("CT_COL", "celltype_L1")
stages <- strsplit(Sys.getenv("STAGES", "SG,CAG,IM,EGC,AGC"), ",")[[1]]
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

seu <- readRDS(seu_file)
md <- seu@meta.data

for (g in stages) {
  cells <- rownames(md)[as.character(md[[group_col]]) == g]
  if (!length(cells)) next
  out_dir <- file.path(out_root, g)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  meta <- data.frame(row.names = cells,
                     celltype = factor(as.character(md[cells, ct_col])))
  counts <- as.matrix(GetAssayData(subset(seu, cells = cells),
                                   assay = "RNA", layer = "counts"))

  cc <- createCellChat(counts, meta = meta, group.by = "celltype")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)

  # triMean robust averaging; significance by permutation (100 permutations).
  set.seed(42)
  cc <- computeCommunProb(cc, type = "triMean", nboot = 100)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, file.path(out_dir, "cellchat_object.rds"))

  lr <- subsetCommunication(cc, slot.name = "net")
  write.csv(lr, file.path(out_dir, "LR_pairs.csv"), row.names = FALSE)
  pw <- subsetCommunication(cc, slot.name = "netP")
  write.csv(pw, file.path(out_dir, "pathway_pairs.csv"), row.names = FALSE)
}
