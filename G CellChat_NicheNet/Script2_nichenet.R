# Script 2: NicheNet ligand-activity and ligand-target links.
# Corresponds to Methods section 8.
# Environment: R, nichenetr, Seurat, dplyr.

suppressPackageStartupMessages({
  library(Seurat)
  library(nichenetr)
  library(Matrix)
  library(dplyr)
})

prior_dir <- Sys.getenv("NICHENET_PRIOR", "nichenet_prior")
seu_file  <- Sys.getenv("ANNOTATED_RDS", "integrated_annotated.rds")
out_dir   <- Sys.getenv("NICHENET_OUT", "nichenet_out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lr_network <- readRDS(file.path(prior_dir, "lr_network_human_21122021.rds")) %>%
  distinct(from, to)
ligand_target_matrix <- readRDS(file.path(prior_dir,
                                          "ligand_target_matrix_nsga2r_final.rds"))
weighted_networks <- readRDS(file.path(prior_dir,
                                       "weighted_networks_nsga2r_final.rds"))

seu <- readRDS(seu_file)
seu <- seu[, as.character(seu$Group) != "Adjacent normal gastric mucosa"]
ct1 <- as.character(seu$celltype_L1)
ct2 <- as.character(seu$celltype_L2)

expr <- GetAssayData(seu, assay = "RNA", layer = "data")
fac <- factor(ct2)
design <- sparse.model.matrix(~ 0 + fac)
colnames(design) <- sub("^fac", "", colnames(design))
n <- Matrix::colSums(design)
mean_expr <- as.matrix((expr %*% design) %*% Diagonal(x = 1 / n))
bin <- expr; bin@x <- rep(1, length(bin@x))
pct <- as.matrix((bin %*% design) %*% Diagonal(x = 1 / n))
colnames(mean_expr) <- colnames(pct) <- colnames(design)

masts <- intersect(c("LTC4S_MAST", "MYDGF_MAST", "HSPA1B_MAST", "RPL_MAST", "CCL5_MAST"),
                   colnames(pct))
t_receivers <- unique(ct2)[grepl("CD4|CD8|NK|Treg|ILC|MAIT|gdT|NKT",
                                  unique(ct2), ignore.case = TRUE) &
                             ct1[match(unique(ct2), ct2)] == "Immune"]
epi_receivers <- unique(ct2)[ct1[match(unique(ct2), ct2)] == "Epithelial"]
receivers <- list(Tcells = t_receivers, Epithelial = epi_receivers)

ligands <- unique(lr_network$from)
receptors <- unique(lr_network$to)

for (m in masts) {
  for (rname in names(receivers)) {
    rtypes <- intersect(receivers[[rname]], colnames(pct))
    if (!length(rtypes)) next
    tag <- paste0(m, "__", rname)
    w <- n[rtypes] / sum(n[rtypes])
    mean_r <- as.vector(mean_expr[, rtypes, drop = FALSE] %*% w)
    pct_r <- as.vector(pct[, rtypes, drop = FALSE] %*% w)
    rest <- setdiff(colnames(pct), rtypes)
    w0 <- n[rest] / sum(n[rest])
    mean_o <- as.vector(mean_expr[, rest, drop = FALSE] %*% w0)
    fc <- mean_r - mean_o

    keep <- which(pct_r > 0.10 & fc > 0.25)
    geneset <- names(sort(fc[keep], decreasing = TRUE))[1:min(500, length(keep))]
    background <- rownames(pct)[pmax(pct_r, pct[, m]) > 0.10]
    exp_lig <- intersect(ligands, rownames(pct)[pct[, m] > 0.10])
    exp_rec <- intersect(receptors, rownames(pct)[pct_r > 0.10])

    la <- predict_ligand_activities(geneset = geneset,
                                    background_expressed_genes = background,
                                    ligand_target_matrix = ligand_target_matrix,
                                    potential_ligands = exp_lig) %>% as.data.frame()
    write.csv(la, file.path(out_dir, paste0("nn_", tag, "_ligand_activity.csv")),
              row.names = FALSE)
    top <- head(la[order(-la$aupr_corrected), "test_ligand"], 20)

    ltl <- bind_rows(lapply(top, function(L) {
      x <- get_weighted_ligand_target_links(L, geneset, ligand_target_matrix, n = 250)
      if (nrow(x)) x$ligand <- L
      x
    }))
    lrl <- get_weighted_ligand_receptor_links(top, exp_rec, lr_network,
                                              weighted_networks$lr_sig)
    write.csv(ltl, file.path(out_dir, paste0("nn_", tag, "_ligand_target.csv")),
              row.names = FALSE)
    write.csv(lrl, file.path(out_dir, paste0("nn_", tag, "_ligand_receptor.csv")),
              row.names = FALSE)
  }
}
