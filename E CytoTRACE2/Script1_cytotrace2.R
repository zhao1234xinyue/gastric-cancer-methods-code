# Script 1: CytoTRACE2 developmental-potency scores, run separately by platform.
# Corresponds to Methods section 5.
# Environment: R, Seurat, CytoTRACE2.

suppressPackageStartupMessages({
  library(Seurat)
  library(CytoTRACE2)
})

set.seed(123)
input_rds <- Sys.getenv("EPI_RDS", "epi_subtype.rds")
out_root  <- Sys.getenv("CT2_OUT", "cytotrace2_out")
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

sc_stages <- c("Superficial Gastritis", "Chronic atrophic gastritis",
               "Intestinal Metaplasia", "Early cancer", "Advanced cancer")
sn_stages <- c("Normal", sc_stages)

obj <- readRDS(input_rds)

run_ct2 <- function(seu, name, stages, out_subdir) {
  out_dir <- file.path(out_root, out_subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  keep <- as.character(seu$Group) %in% stages
  seu <- seu[, keep]

  counts <- GetAssayData(seu, layer = "counts")
  res <- cytotrace2(counts, species = "human", ncores = 10)
  score_col <- intersect(c("CytoTRACE2_Score", "CT2_score", "cytotrace2_score"),
                         colnames(res))[1]
  if (is.na(score_col)) score_col <- grep("core", colnames(res), value = TRUE)[1]
  seu$cytotrace_score <- res[[score_col]]

  out <- data.frame(cell = colnames(seu),
                    group = as.character(seu$Group),
                    celltype = as.character(seu$celltype_v26),
                    score = seu$cytotrace_score)
  write.csv(out, file.path(out_dir, paste0(name, "_scores.csv")), row.names = FALSE)
  saveRDS(res, file.path(out_dir, paste0(name, "_result.rds")))
  saveRDS(seu, file.path(out_dir, paste0(name, "_seurat_with_CT2.rds")))
  invisible(seu)
}

sc_obj <- subset(obj, Dataset_type == "scRNA_seq")
sn_obj <- subset(obj, Dataset_type == "snRNA_seq")
if (ncol(sc_obj) > 0) run_ct2(sc_obj, "scRNA", sc_stages, "scRNA_CT2")
if (ncol(sn_obj) > 0) run_ct2(sn_obj, "snRNA", sn_stages, "snRNA_CT2")
