#!/usr/bin/env Rscript
## nichenet_mast_stage.R
## Part 2: NicheNet for each MAST subtype (sender) against T cells and epithelial subtypes (receiver).
## Manual nichenetr pipeline on seurat_with_SPEM_v4.rds (Group != Adjacent). Outputs per (MAST,receiver):
##   ligand_activity (top ligands), ligand_target (ligand->downstream gene), ligand_receptor, receptor_target.
suppressMessages({library(Seurat); library(SeuratObject); library(nichenetr); library(Matrix); library(dplyr)})
BASE <- "/home/argo/谷雨26暑假任务/Immune/merge_fine_anno"
PRIOR <- "/home/argo/谷雨26暑假任务/Immune/nichenet_prior"
OUTDIR <- file.path(BASE, "nichenet_mast")
dir.create(OUTDIR, showWarnings=FALSE, recursive=TRUE)

cat("=== load networks ===\n"); flush.console()
lr_network <- readRDS(file.path(PRIOR,"lr_network_human_21122021.rds")) %>% dplyr::distinct(from,to)
ligand_target_matrix <- readRDS(file.path(PRIOR,"ligand_target_matrix_nsga2r_final.rds"))
weighted_networks <- readRDS(file.path(PRIOR,"weighted_networks_nsga2r_final.rds"))
ligands <- unique(lr_network$from); receptors <- unique(lr_network$to)
cat("ligands:",length(ligands)," receptors:",length(receptors)," targets:",ncol(ligand_target_matrix),"\n"); flush.console()

cat("=== load object ===\n"); flush.console()
seu <- readRDS(file.path(BASE,"seurat_with_SPEM_v4.rds"))
keep <- which(as.character(seu@meta.data$Group) != "Adjacent normal gastric mucosa")
seu <- seu[, keep]
ct1 <- as.character(seu@meta.data$celltype_L1)
ct2 <- as.character(seu@meta.data$celltype_L2)
cat("cells:",ncol(seu),"\n"); flush.console()

expr <- tryCatch(GetAssayData(seu, assay="RNA", layer="data"), error=function(e) NULL)
if (is.null(expr) || length(expr)==0) expr <- GetAssayData(seu, assay="RNA", slot="data")
if (is.null(expr) || length(expr)==0) expr <- GetAssayData(seu, assay="RNA", layer="counts")
cat("expr:", nrow(expr),"genes x",ncol(expr),"cells\n"); flush.console()

## per-celltype mean & pct
fac <- factor(ct2)
G <- sparse.model.matrix(~0+fac); colnames(G) <- sub("^fac","",colnames(G))
ncells <- Matrix::colSums(G)
sum_expr <- expr %*% G
mean_expr <- as.matrix(sum_expr %*% Diagonal(x=1/ncells))
bin <- expr; bin@x <- rep(1, length(bin@x))
pct <- as.matrix((bin %*% G) %*% Diagonal(x=1/ncells))
colnames(mean_expr) <- colnames(G); colnames(pct) <- colnames(G)
cat("aggregated celltype x gene matrices done\n"); flush.console()

MASTS <- c("LTC4S_MAST","MYDGF_MAST","HSPA1B_MAST","RPL_MAST","CCL5_MAST")
## receiver definitions
t_types  <- unique(ct2)[grepl("CD4|CD8|^NK|NK_|_NK|NK$|Treg|ILC|MAIT|gdT|NKT|T_cell|Tcell", unique(ct2), ignore.case=TRUE) & ct1[match(unique(ct2), ct2)]=="Immune"]
epi_types <- unique(ct2)[ct1[match(unique(ct2), ct2)]=="Epithelial"]
cat("T receiver types:\n"); print(t_types)
cat("Epi receiver types (n=",length(epi_types),"):\n", sep=""); print(head(epi_types, 40))
recv_defs <- list(Tcells = t_types, Epithelial = epi_types)

writeLines(c(paste("T:",paste(t_types,collapse=",")), paste("Epi:",paste(epi_types,collapse=","))),
           file.path(OUTDIR,"receiver_groups.txt"))

for (m in MASTS) {
  if (!(m %in% colnames(pct))) { cat("skip missing MAST:", m, "\n"); next }
  pct_s <- pct[,m]; mean_s <- mean_expr[,m]
  for (rname in names(recv_defs)) {
    rtypes <- intersect(recv_defs[[rname]], colnames(pct))
    if (length(rtypes)==0) { cat("no receiver types for", rname, "\n"); next }
    tag <- paste0(m, "__", rname)
    cat("=== ", tag, " (recv types=", length(rtypes), ") ===\n", sep=""); flush.console()
    out <- tryCatch({
      wr <- ncells[rtypes]; wr <- wr/sum(wr)
      mean_r <- as.vector(mean_expr[,rtypes,drop=FALSE] %*% wr)
      pct_r  <- as.vector(pct[,rtypes,drop=FALSE] %*% wr)
      rest <- setdiff(colnames(pct), rtypes); wo <- ncells[rest]; wo <- wo/sum(wo)
      mean_o <- as.vector(mean_expr[,rest,drop=FALSE] %*% wo)
      fc <- mean_r - mean_o
      keepg <- which(pct_r > 0.10 & fc > 0.25)
      fc2 <- fc[keepg]; names(fc2) <- rownames(pct)[keepg]
      geneset_oi <- names(sort(fc2, decreasing=TRUE))[1:min(500,length(fc2))]
      background <- rownames(pct)[pmax(pct_r, pct_s) > 0.10]
      exp_lig <- intersect(ligands, rownames(pct)[pct_s > 0.10])
      exp_rec <- intersect(receptors, rownames(pct)[pct_r > 0.10])
      cat("   geneset=",length(geneset_oi)," exp_lig=",length(exp_lig)," exp_rec=",length(exp_rec),"\n",sep=""); flush.console()
      la <- predict_ligand_activities(geneset=geneset_oi, background_expressed_genes=background,
                                      ligand_target_matrix=ligand_target_matrix, potential_ligands=exp_lig)
      la <- as.data.frame(la)
      write.csv(la, file.path(OUTDIR, paste0("nn_",tag,"_ligand_activity.csv")), row.names=FALSE)
      top <- la[order(-la$aupr_corrected), "test_ligand"]; top <- head(top, 20)
      ## ligand -> target
      ltl <- lapply(top, function(L){
        x <- tryCatch(get_weighted_ligand_target_links(ligand=L, geneset=geneset_oi,
                        ligand_target_matrix=ligand_target_matrix, n=250), error=function(e) NULL)
        if (is.null(x) || nrow(x)==0) return(NULL)
        if (!("ligand" %in% colnames(x))) x$ligand <- L
        x
      }) %>% bind_rows()
      if (nrow(ltl)>0) write.csv(ltl, file.path(OUTDIR, paste0("nn_",tag,"_ligand_target.csv")), row.names=FALSE)
      ## ligand -> receptor  (single call with the whole ligand vector)
      lrl <- tryCatch(get_weighted_ligand_receptor_links(best_upstream_ligands=top,
                        expressed_receptors=exp_rec, lr_network=lr_network,
                        weighted_networks_lr_sig=weighted_networks$lr_sig),
                      error=function(e){cat("   lrl err:",conditionMessage(e),"\n"); NULL})
      lrl <- as.data.frame(lrl)
      if (!is.null(lrl) && nrow(lrl)>0) {
        lcol <- if ("ligand" %in% names(lrl)) "ligand" else "from"
        rcol <- if ("receptor" %in% names(lrl)) "receptor" else "to"
        write.csv(lrl, file.path(OUTDIR, paste0("nn_",tag,"_ligand_receptor.csv")), row.names=FALSE)
      }
      ## receptor -> downstream target (via its ligands)
      if (!is.null(ltl) && nrow(ltl)>0 && !is.null(lrl) && nrow(lrl)>0) {
        rt <- list()
        for (R in unique(lrl[[rcol]])) {
          Ls <- unique(lrl[[lcol]][lrl[[rcol]]==R])
          sub <- ltl[ltl$ligand %in% Ls, , drop=FALSE]
          if (nrow(sub)==0) next
          ag <- sub %>% group_by(target) %>% summarise(weight=max(weight), .groups="drop")
          ag$receptor <- R; rt[[R]] <- ag
        }
        rt <- bind_rows(rt)
        if (nrow(rt)>0) write.csv(rt, file.path(OUTDIR, paste0("nn_",tag,"_receptor_target.csv")), row.names=FALSE)
      }
      cat("   wrote", tag, "| top_lig=", length(top), " ltl=", nrow(ltl), " lrl=", nrow(lrl), "\n"); flush.console()
      TRUE
    }, error=function(e){ cat("   ERROR", tag, ":", conditionMessage(e), "\n"); FALSE })
  }
}
cat("NNDONE\n"); flush.console()
