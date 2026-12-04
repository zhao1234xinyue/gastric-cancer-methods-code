#!/usr/bin/env Rscript
## cellchat_mast_stage.R  (v4  robust)
## Per-stage CellChat (EXCLUDE Adjacent normal gastric mucosa) MAST vs all other cell types.
## Object: Seurat 5.5.1 ; celltype=celltype_L2 ; disease stage=Group
suppressMessages({library(Seurat); library(SeuratObject); library(CellChat); library(Matrix)})
BASE <- "/home/argo/谷雨26暑假任务/Immune/merge_fine_anno"
OUTDIR <- file.path(BASE, "cellchat_mast")
dir.create(OUTDIR, showWarnings=FALSE, recursive=TRUE)
if (!exists("CellChatDB.human")) utils::data("CellChatDB", package="CellChat", envir=environment())

cat("=== LOADING ===\n"); flush.console()
seu <- readRDS(file.path(BASE, "seurat_with_SPEM_v4.rds"))
ctcol <- "celltype_L2"; stcol <- "Group"
stage_map <- c("Superficial Gastritis"="Superficial_Gastritis",
               "Chronic atrophic gastritis"="Chronic_atrophic_gastritis",
               "Intestinal Metaplasia"="Intestinal_Metaplasia",
               "Normal"="Normal","Early cancer"="Early_cancer","Advanced cancer"="Advanced_cancer")
mast_pat <- "MAST|Mast|mast"

getmat <- function(sub) {
  m <- tryCatch(GetAssayData(sub, assay="RNA", layer="data"), error=function(e) NULL)
  if (is.null(m) || length(m)==0) m <- tryCatch(GetAssayData(sub, assay="RNA", layer="counts"), error=function(e) NULL)
  if (is.null(m) || length(m)==0) m <- tryCatch(GetAssayData(sub, assay="RNA", slot="data"), error=function(e) NULL)
  if (is.null(m) || length(m)==0) m <- tryCatch(GetAssayData(sub, assay="RNA", slot="counts"), error=function(e) NULL)
  m
}
run_cc <- function(sub, ctcol) {
  mat <- getmat(sub); meta <- sub@meta.data
  cc <- tryCatch(createCellChat(object=mat, meta=meta, group.by=ctcol), error=function(e){cat("  create err:",conditionMessage(e),"\n");NULL})
  if (is.null(cc)) return(NULL)
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type="triMean", trim=0.1, population.size=TRUE, nboot=20)
  cc <- filterCommunication(cc, min.cells=10)
  cc <- computeCommunProbPathway(cc)
  cc <- netAnalysis_computeCentrality(cc)
  cc
}

for (i in seq_along(stage_map)) {
  gval <- names(stage_map)[i]; stag <- stage_map[i]
  res <- tryCatch({
    cat("=== STAGE", stag, "===\n"); flush.console()
    idx <- which(as.character(seu@meta.data[[stcol]])==gval & !is.na(seu@meta.data[[ctcol]]))
    if (length(idx) < 50) { cat("  skip few cells\n"); "skip" } else {
      sub <- seu[, idx]; ct <- as.character(sub@meta.data[[ctcol]])
      tab <- table(ct)
      keep <- union(names(tab)[tab>=15], names(tab)[grepl(mast_pat,names(tab))])
      sub <- sub[, ct %in% keep]; ct <- as.character(sub@meta.data[[ctcol]])
      cat("  cells=", ncol(sub), " types=", length(unique(ct)), "\n"); flush.console()
      cc <- run_cc(sub, ctcol)
      if (is.null(cc)) { cat("  run failed\n"); "fail" } else {
        prob3 <- cc@net$prob
        if (is.null(prob3) || length(dim(prob3))!=3) {
          cat("  !! net$prob missing; names(net)=", paste(names(cc@net),collapse=","), "\n"); "nonet"
        } else {
          cnt3 <- cc@net$count
          if (is.null(cnt3) || length(dim(cnt3))!=3) cnt3 <- (prob3 > 0) * 1
          senders <- rownames(prob3); receivers <- colnames(prob3)
          cnt2 <- apply(cnt3, c(1,2), sum)
          df <- expand.grid(sender=senders, receiver=receivers, stringsAsFactors=FALSE)
          df$count <- as.vector(cnt2); df <- df[df$count>0,]
          write.csv(df, file.path(OUTDIR,paste0("cc_",stag,"_net_count.csv")), row.names=FALSE)
          prob2 <- apply(prob3, c(1,2), function(v) if(any(v>0)) mean(v[v>0]) else 0)
          dfp <- expand.grid(sender=senders, receiver=receivers, stringsAsFactors=FALSE)
          dfp$prob <- as.vector(prob2)
          write.csv(dfp, file.path(OUTDIR,paste0("cc_",stag,"_net_prob.csv")), row.names=FALSE)
          dims <- dim(prob3); el <- data.frame()
          for (a in 1:dims[1]) for (b in 1:dims[2]) for (k in 1:dims[3]) {
            if (prob3[a,b,k] > 0) {
              lr <- dimnames(prob3)[[3]][k]; pr <- strsplit(lr,"_")[[1]]
              el <- rbind(el, data.frame(sender=senders[a], receiver=receivers[b],
                                         ligand=pr[1], receptor=pr[length(pr)], lr=lr,
                                         count=cnt3[a,b,k], prob=prob3[a,b,k]))
            }
          }
          write.csv(el, file.path(OUTDIR,paste0("cc_",stag,"_edges.csv")), row.names=FALSE)
          npath <- 0
          pobj <- cc@netP$count; if (is.null(pobj) || length(dim(pobj))!=3) pobj <- cc@netP$prob
          if (!is.null(pobj) && length(dim(pobj))==3) {
            pways <- dimnames(pobj)[[3]]
            psr <- apply(pobj, c(1,3), sum); mrows <- rownames(psr); pdf <- data.frame()
            masts <- unique(ct)[grepl(mast_pat, unique(ct))]
            for (m in masts) if (m %in% mrows) for (p in pways)
              pdf <- rbind(pdf, data.frame(MAST=m, pathway=p, count=psr[m,p]))
            write.csv(pdf, file.path(OUTDIR,paste0("cc_",stag,"_pathway_MAST.csv")), row.names=FALSE)
            npath <- nrow(pdf)
          }
          cat("  OK", stag, "| edges=", nrow(el), "| pathway rows=", npath, "\n"); flush.console()
          "ok"
        }
      }
    }
  }, error=function(e){ cat("  STAGE ERROR:", conditionMessage(e), "\n"); "err" })
  cat("  -> status:", res, "\n"); flush.console()
}
cat("CCALLDONE\n"); flush.console()
