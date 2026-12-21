# Script 1: inferCNV on AGC PMC cells, run separately by platform.
# Corresponds to Methods section 4.
# Environment: R 4.2.2, infercnv 1.14.2, Seurat.

suppressPackageStartupMessages({
  library(Seurat)
  library(infercnv)
  library(dplyr)
})

set.seed(1234)
pmc_file  <- Sys.getenv("PMC_RDS", "PMC_merged_reclustered.rds")
full_file <- Sys.getenv("FULL_RDS", "integrated_annotated.rds")
gene_file <- Sys.getenv("GENE_ORDER", "gene_order.txt")
out_root  <- Sys.getenv("INFERCNV_OUT", "infercnv_out")
platforms <- strsplit(Sys.getenv("PLATFORMS", "scRNA,snRNA"), ",")[[1]]
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

ref_types <- c("T cell", "B cell", "Plasma", "PC", "Macrophage", "Mast cell",
               "NK", "Fibroblast", "Endothelial", "SMC")

go <- read.delim(gene_file, stringsAsFactors = FALSE, colClasses = "character")
go <- go[grepl("^chr[0-9XY]+$", go$chr), ]
go$start <- as.numeric(go$start)
go$end <- as.numeric(go$end)
go <- go[!is.na(go$start) & !is.na(go$end) & go$start <= go$end, ]
go <- go[!duplicated(go$gene), ]

for (plat in platforms) {
  out_dir <- file.path(out_root, plat)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  pmc <- readRDS(pmc_file)
  md <- pmc@meta.data
  is_target <- md$stage_short == "AGC" & md$platform_short == plat
  target_bc <- colnames(pmc)[is_target]
  target_grp <- paste0("cl", md$pmc_cluster[is_target])
  cnt_t <- GetAssayData(pmc, layer = "counts")[, target_bc, drop = FALSE]

  full <- readRDS(full_file)
  mdf <- full@meta.data
  stage_map <- c("Intestinal Metaplasia" = "IM", "Early cancer" = "EGC",
                 "Advanced cancer" = "AGC")
  stg <- as.character(mdf$Group)
  stg[stg %in% names(stage_map)] <- stage_map[stg[stg %in% names(stage_map)]]
  plat_v <- as.character(mdf$Datasers_type)
  plat_v[plat_v %in% c("snRNA-seq", "snRNA_seq")] <- "snRNA"
  plat_v[plat_v == "scRNA_seq"] <- "scRNA"
  ct <- as.character(mdf$cell_type_final_v4)
  is_ref <- stg == "AGC" & plat_v == plat & ct %in% ref_types
  ref_bc <- colnames(full)[is_ref]
  ref_ct <- ct[is_ref]
  ref_bc <- unlist(lapply(ref_types, function(k) {
    v <- ref_bc[ref_ct == k]
    if (!length(v)) return(NULL)
    v[sample.int(length(v), min(120, length(v)))]
  }))
  cnt_r <- GetAssayData(full, layer = "counts")[, ref_bc, drop = FALSE]

  genes <- intersect(intersect(rownames(cnt_t), rownames(cnt_r)), go$gene)
  cnt <- cbind(cnt_r[genes, , drop = FALSE], cnt_t[genes, , drop = FALSE])
  colnames(cnt) <- c(paste0("R_", ref_bc), paste0("T_", target_bc))
  annot <- data.frame(row.names = colnames(cnt),
                      group = c(rep("reference", length(ref_bc)), target_grp))

  gof <- file.path(out_root, paste0("gene_order_", plat, ".txt"))
  write.table(go[go$gene %in% genes, c("gene", "chr", "start", "end")],
              gof, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  ic <- infercnv::CreateInfercnvObject(raw_counts_matrix = cnt,
                                       annotations = annot,
                                       gene_order_file = gof,
                                       ref_group_names = "reference")
  ic <- infercnv::run(ic, cutoff = 0.1, out_dir = out_dir,
                      cluster_by_groups = TRUE, denoise = TRUE,
                      HMM = TRUE, analysis_mode = "subclusters",
                      num_threads = 20, no_plot = FALSE)

  expr <- ic@expr.data
  burden <- colMeans(abs(expr - 1))
  res <- data.frame(barcode = sub("^[RT]_", "", colnames(expr)),
                    group = annot$group,
                    is_reference = grepl("^R_", colnames(expr)),
                    cnv_burden = round(as.numeric(burden), 4))
  write.csv(res, file.path(out_root, paste0("cnv_burden_", plat, ".csv")), row.names = FALSE)
  rm(pmc, full, ic); invisible(gc())
}
