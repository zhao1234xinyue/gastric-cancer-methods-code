# Script 2: CNV-positive calling and cancer-cell reannotation.
# Corresponds to Methods section 4.
# Environment: R, Seurat, dplyr.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

out_root <- Sys.getenv("INFERCNV_OUT", "infercnv_out")
seu_file <- Sys.getenv("ANNOTATED_RDS", "integrated_annotated.rds")
out_file <- Sys.getenv("REANNOTATED_RDS", "annotated_cnv_reannotated.rds")
platforms <- strsplit(Sys.getenv("PLATFORMS", "scRNA,snRNA"), ",")[[1]]

seu <- readRDS(seu_file)

for (plat in platforms) {
  f <- file.path(out_root, paste0("cnv_burden_", plat, ".csv"))
  if (!file.exists(f)) next
  d <- read.csv(f, stringsAsFactors = FALSE)
  ref <- d$cnv_burden[d$is_reference]
  threshold <- quantile(ref, 0.95)  # reference-derived CNV-positive cutoff
  d$cnv_positive <- d$cnv_burden > threshold
  write.csv(d, file.path(out_root, paste0("cnv_burden_", plat, "_called.csv")),
            row.names = FALSE)

  idx <- intersect(colnames(seu), d$barcode[d$cnv_positive])
  seu$celltype_cnv <- as.character(seu$celltype_L1)
  seu$celltype_cnv[idx] <- "Cancer cell"
}

saveRDS(seu, out_file)
