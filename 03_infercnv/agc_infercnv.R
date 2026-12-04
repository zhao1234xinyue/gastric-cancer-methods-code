suppressMessages({library(Seurat); library(Matrix); library(infercnv); library(ggplot2); library(dplyr)})
set.seed(1234)
PMC  <- "/home/argo/pmc_recluster/PMC_merged_reclustered.rds"
FULL <- "/home/argo/\u8c37\u96e826\u6691\u5047\u4efb\u52a1/plots_task/reannotate_v4/Harmony_v4_filtered_snRNA_fixed.rds"
GO   <- "/home/argo/\u8c37\u96e826\u6691\u5047\u4efb\u52a1/Immune/cnv_output_v2/gene_order.txt"
BASE <- "/home/argo/pmc_agc_infercnv"
OUT  <- file.path(BASE, "snRNA")
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
PLAT <- "snRNA"
PER_CLUSTER <- 100000   # take all snRNA AGC PMC cells
OUT <- file.path(BASE, PLAT)
PER_REF     <- 120
CACHE <- file.path(BASE, paste0("cache_", PLAT, ".rds"))

go <- read.delim(GO, stringsAsFactors=FALSE, colClasses="character")
go <- go[grepl("^chr[0-9XY]+$", go$chr), ]
go$start <- as.numeric(go$start); go$end <- as.numeric(go$end)
go <- go[!is.na(go$start) & !is.na(go$end) & go$start <= go$end, ]
go <- go[!duplicated(go$gene), ]
cat("gene_order usable rows:", nrow(go), " chroms:", length(unique(go$chr)), "\n")

if (file.exists(CACHE)) {
  cat("=== load cached matrix ===\n")
  cc <- readRDS(CACHE); cnt <- cc$cnt; annot <- cc$annot; go2 <- cc$go2; genes <- cc$genes
  cat("cache:", dim(cnt)[1], "x", dim(cnt)[2], "\n")
} else {
  cat("\n=== load PMC reclustered ===\n")
  pmc <- readRDS(PMC)
  mdp <- pmc@meta.data
  is_t <- mdp$stage_short == "AGC" & mdp$platform_short == PLAT
  cl <- as.character(mdp$pmc_cluster)[is_t]
  bc_t <- colnames(pmc)[is_t]
  sel <- unlist(lapply(sort(unique(cl)), function(k) {
    v <- bc_t[cl == k]; v[sample.int(length(v), min(PER_CLUSTER, length(v)))]
  }))
  grp_t <- paste0("cl", as.character(mdp$pmc_cluster)[match(sel, colnames(pmc))])
  cat("target sampled:", length(sel), " groups:", length(unique(grp_t)), "\n")
  cnt_t <- GetAssayData(pmc, layer="counts")[, sel, drop=FALSE]
  rm(pmc); invisible(gc())

  cat("\n=== load FULL object for reference cells ===\n"); t0 <- Sys.time()
  full <- readRDS(FULL)
  cat("loaded in", round(as.numeric(difftime(Sys.time(),t0,units="min")),2), "min\n")
  mdf <- full@meta.data
  stg_map <- c("Intestinal Metaplasia"="IM","Early cancer"="EGC","Advanced cancer"="AGC")
  stg <- as.character(mdf$Group)
  stg_s <- ifelse(stg %in% names(stg_map), stg_map[stg], "other")
  plat <- as.character(mdf$Datasers_type)
  plat[plat %in% "scRNA_seq"] <- "scRNA"
  plat[plat %in% c("snRNA-seq","snRNA_seq")] <- "snRNA"
  ct <- as.character(mdf$cell_type_final_v4)
  REFT <- c("T cell","B cell","Plasma","PC","Macrophage","Mast cell","NK",
            "Fibroblast","Endothelial","SMC")
  is_r <- stg_s == "AGC" & plat == PLAT & ct %in% REFT
  cat("reference pool:", sum(is_r), "\n")
  bc_r <- colnames(full)[is_r]; ctr <- ct[is_r]
  sel_r <- unlist(lapply(REFT, function(k) {
    v <- bc_r[ctr == k]; if (!length(v)) return(NULL)
    v[sample.int(length(v), min(PER_REF, length(v)))]
  }))
  cnt_r <- GetAssayData(full, layer="counts")[, sel_r, drop=FALSE]
  rm(full); invisible(gc())
  cat("reference sampled:", length(sel_r), "\n")

  genes <- intersect(intersect(rownames(cnt_t), rownames(cnt_r)), go$gene)
  cat("shared genes with gene_order:", length(genes), "\n")
  cnt <- cbind(cnt_r[genes, , drop=FALSE], cnt_t[genes, , drop=FALSE])
  colnames(cnt) <- c(paste0("R_", sel_r), paste0("T_", sel))
  cnt <- as.matrix(cnt)
  cat("counts:", dim(cnt)[1], "x", dim(cnt)[2], " size(Mb):", round(object.size(cnt)/1e6), "\n")
  annot <- data.frame(row.names=colnames(cnt), group=c(rep("reference", length(sel_r)), grp_t))
  go2 <- go[go$gene %in% genes, c("gene","chr","start","end")]
  saveRDS(list(cnt=cnt, annot=annot, go2=go2, genes=genes), CACHE)
  cat("cache saved\n")
}
print(table(annot$group))

# gene order file MUST NOT have a header row
GOF <- file.path(BASE, "gene_order_used.txt")
write.table(go2, GOF, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
cat("gene_order_used written (no header):", nrow(go2), "rows\n")

cat("\n=== CreateInfercnvObject ===\n")
ic <- infercnv::CreateInfercnvObject(raw_counts_matrix = cnt,
                                     annotations = annot,
                                     gene_order_file = GOF,
                                     ref_group_names = c("reference"))
rm(cnt); invisible(gc())

cat("=== inferCNV run (HMM, subclusters, 20 threads) ===\n"); t1 <- Sys.time()
ic <- infercnv::run(ic,
                    cutoff = 0.1,
                    out_dir = OUT,
                    cluster_by_groups = TRUE,
                    denoise = TRUE,
                    HMM = TRUE,
                    analysis_mode = "subclusters",
                    num_threads = 20,
                    no_plot = FALSE)
cat("inferCNV finished in", round(as.numeric(difftime(Sys.time(),t1,units="min")),2), "min\n")

ed <- ic@expr.data
burden <- colMeans(abs(ed - 1))
res <- data.frame(barcode = sub("^[RT]_", "", colnames(ed)),
                  group   = annot$group,
                  is_ref  = grepl("^R_", colnames(ed)),
                  cnv_burden = round(burden, 4))
write.csv(res, file.path(BASE, paste0("cnv_burden_", PLAT, ".csv")), row.names=FALSE)
cat("\nburden summary by group:\n")
print(res %>% group_by(group) %>% summarise(n=n(), median=round(median(cnv_burden),4),
        q75=round(quantile(cnv_burden,.75),4), .groups="drop") %>%
      arrange(desc(median)) %>% as.data.frame(), row.names=FALSE)

p <- ggplot(res, aes(x=reorder(group, cnv_burden, FUN=median), y=cnv_burden, fill=is_ref)) +
  geom_boxplot(outlier.size=0.3) + coord_flip() +
  scale_fill_manual(values=c("TRUE"="#9E9E9E","FALSE"="#C0392B"), labels=c("target","reference")) +
  labs(x=NULL, y="CNV burden  mean|expr-1|", fill=NULL,
       title=paste0("AGC ", PLAT, ": inferCNV burden per cluster")) + theme_bw(base_size=11)
ggsave(file.path(BASE, paste0("cnv_burden_", PLAT, ".png")), p, width=8.5, height=7.5, dpi=300, bg="white")
cat("\nINFERCNV DONE\n")
