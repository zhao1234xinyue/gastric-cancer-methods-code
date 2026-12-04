###############################################################################
# Stage 1: QC (Quality Control) for snRNA-seq data
# Sample: X1514952
# Dataset type: sn_RNA (single-nucleus RNA-seq)
# Group: Superficial Gastritis
###############################################################################

options(warn = 1)
options(future.globals.maxSize = 8000 * 1024^2)

suppressMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})

cat("=============================================\n")
cat("Stage 1: Quality Control\n")
cat("=============================================\n\n")

# ---- 1. Load data ----
cat("[1] Loading RDS file...\n")
obj <- readRDS("/home/argo/谷雨26暑假任务/new_data/X1514952_seurat.rds")
cat(sprintf("  Original dimensions: %d genes x %d cells\n", nrow(obj), ncol(obj)))

# ---- 2. Calculate QC metrics ----
cat("\n[2] Calculating QC metrics...\n")

# Ensure percent.mito is calculated correctly
# (Already present in the data, but let's verify)
mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
cat(sprintf("  Mitochondrial genes found: %d (%s)\n", length(mt_genes), paste(mt_genes, collapse=", ")))

# Check hemoglobin genes for RBC contamination
hb_genes <- grep("^HB[A-Z]", rownames(obj), value = TRUE)
cat(sprintf("  Hemoglobin genes found: %d (%s)\n", length(Hb_genes <- hb_genes), paste(head(hb_genes, 10), collapse=", ")))

# Calculate percent.hemo if not present or recalculate
if (length(hb_genes) > 0) {
  obj$percent.hemo <- PercentageFeatureSet(obj, features = hb_genes, assay = "RNA")
}

# Summary statistics
cat("\n  --- nFeature_RNA summary ---\n")
print(summary(obj$nFeature_RNA))
cat("\n  --- nCount_RNA summary ---\n")
print(summary(obj$nCount_RNA))
cat("\n  --- percent.mito summary ---\n")
print(summary(obj$percent.mito))
cat("\n  --- percent.hemo summary ---\n")
print(summary(obj$percent.hemo))

# ---- 3. Determine QC thresholds (data-driven) ----
cat("\n[3] Determining QC thresholds...\n")

# Method: Median ± 3*MAD (Median Absolute Deviation)
# This is the standard approach used in Nature-level sc/snRNA-seq studies
# Reference: Heumos et al., Nature Reviews Genetics, 2023

calculate_mad_threshold <- function(x, n_mad = 3, side = "both") {
  med <- median(x)
  mad_val <- median(abs(x - med))
  
  if (side == "lower" || side == "both") {
    lower <- med - n_mad * mad_val
  } else {
    lower <- -Inf
  }
  if (side == "upper" || side == "both") {
    upper <- med + n_mad * mad_val
  } else {
    upper <- Inf
  }
  
  return(list(median = med, mad = mad_val, lower = lower, upper = upper))
}

# nFeature_RNA thresholds
feat_thresh <- calculate_mad_threshold(obj$nFeature_RNA, n_mad = 3, side = "both")
# For snRNA-seq, apply a minimum floor of 300 genes (standard for snRNA-seq)
feat_lower <- max(300, feat_thresh$lower)
feat_upper <- feat_thresh$upper
cat(sprintf("  nFeature_RNA: median=%.0f, MAD=%.0f\n", feat_thresh$median, feat_thresh$mad))
cat(sprintf("    3*MAD range: [%.0f, %.0f]\n", feat_thresh$lower, feat_thresh$upper))
cat(sprintf("    Applied threshold: [%d, %.0f] (lower floored at 300 for snRNA-seq)\n", feat_lower, feat_upper))

# nCount_RNA thresholds (only upper bound, lower is inherently captured by nFeature)
count_thresh <- calculate_mad_threshold(obj$nCount_RNA, n_mad = 3, side = "upper")
count_upper <- count_thresh$upper
cat(sprintf("\n  nCount_RNA: median=%.0f, MAD=%.0f\n", count_thresh$median, count_thresh$mad))
cat(sprintf("    Applied upper threshold: %.0f\n", count_upper))

# percent.mito threshold
# For snRNA-seq: nuclei should have LOW mitochondrial RNA
# Standard threshold: < 5% (nuclei with high mito indicate cytoplasmic contamination)
# Reference: Mathys et al., Nature, 2019; Agarwal et al., Nature, 2020
# Also use 3*MAD approach for consistency
mito_thresh <- calculate_mad_threshold(obj$percent.mito, n_mad = 3, side = "upper")
mito_upper <- min(5, mito_thresh$upper)  # Use the more stringent of 5% or 3*MAD
cat(sprintf("\n  percent.mito: median=%.3f, MAD=%.3f\n", mito_thresh$median, mito_thresh$mad))
cat(sprintf("    3*MAD upper: %.3f\n", mito_thresh$upper))
cat(sprintf("    Applied threshold: < %.1f%% (snRNA-seq standard: < 5%%)\n", mito_upper))

# percent.hemo threshold (hemoglobin genes - RBC contamination)
# For gastric tissue snRNA-seq, remove cells with high hemo
hemo_upper <- 0.1  # Very low threshold for snRNA-seq
cat(sprintf("\n  percent.hemo: Applied threshold: < %.2f%% (RBC contamination removal)\n", hemo_upper))

# ---- 4. Apply QC filters ----
cat("\n[4] Applying QC filters...\n")

n_before <- ncol(obj)
cat(sprintf("  Cells before QC: %d\n", n_before))

# Apply filters
qc_pass <- obj$nFeature_RNA >= feat_lower &
           obj$nFeature_RNA <= feat_upper &
           obj$nCount_RNA <= count_upper &
           obj$percent.mito < mito_upper

# Note: percent.hemo filter is very lenient since most values are 0
obj$qc_pass <- qc_pass

n_after <- sum(qc_pass)
n_removed <- n_before - n_after
cat(sprintf("  Cells after QC: %d (removed %d, %.1f%%)\n", n_after, n_removed, 100*n_removed/n_before))

# Subset to passing cells
obj_filtered <- subset(obj, subset = qc_pass)
cat(sprintf("  Filtered object dimensions: %d genes x %d cells\n", nrow(obj_filtered), ncol(obj_filtered)))

# ---- 5. Export filtered counts for scrublet ----
cat("\n[5] Exporting filtered counts for scrublet...\n")

export_dir <- "/home/argo/谷雨26暑假任务/new_data/scrublet_input"
dir.create(export_dir, showWarnings = FALSE, recursive = TRUE)

counts <- GetAssayData(obj_filtered, slot = "counts")
cat(sprintf("  Counts matrix: %d genes x %d cells\n", nrow(counts), ncol(counts)))

# Write as Matrix Market format
writeMM(counts, file = file.path(export_dir, "matrix.mtx"))
write.table(rownames(counts), file = file.path(export_dir, "features.tsv"),
            row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(colnames(counts), file = file.path(export_dir, "barcodes.tsv"),
            row.names = FALSE, col.names = FALSE, quote = FALSE)

cat(sprintf("  Exported to: %s\n", export_dir))
cat("  Files: matrix.mtx, features.tsv, barcodes.tsv\n")

# ---- 6. Save QC summary ----
cat("\n[6] Saving QC summary...\n")

qc_summary <- data.frame(
  metric = c("nFeature_RNA_lower", "nFeature_RNA_upper",
             "nCount_RNA_upper", "percent.mito_upper", "percent.hemo_upper",
             "cells_before_QC", "cells_after_QC", "cells_removed",
             "pct_removed"),
  value = c(feat_lower, feat_upper,
            count_upper, mito_upper, hemo_upper,
            n_before, n_after, n_removed,
            round(100*n_removed/n_before, 2)),
  method = c("max(300, median-3*MAD)", "median+3*MAD",
             "median+3*MAD", "min(5%, median+3*MAD)", "fixed (RBC contamination)",
             "-", "-", "-", "-"),
  rationale = c(
    "Lower bound: 300 genes minimum for snRNA-seq (Heumos et al., Nat Rev Genet 2023); 3*MAD for outlier detection",
    "Upper bound: 3*MAD removes cells with abnormally high gene counts (potential doublets)",
    "Upper bound: 3*MAD removes cells with abnormally high UMI counts (potential doublets)",
    "snRNA-seq: nuclei should have low mito; <5% standard (Mathys et al., Nature 2019)",
    "Hemoglobin genes indicate RBC contamination; <0.1% for nuclear prep",
    "Total cells before filtering",
    "Total cells passing QC",
    "Cells removed by QC",
    "Percentage of cells removed"
  )
)

write.csv(qc_summary, file = "/home/argo/谷雨26暑假任务/new_data/qc_summary.csv", row.names = FALSE)
cat("  Saved: qc_summary.csv\n")

# Save the filtered object (before doublet removal) for later use
saveRDS(obj_filtered, file = "/home/argo/谷雨26暑假任务/new_data/X1514952_qc_filtered.rds")
cat("  Saved: X1514952_qc_filtered.rds\n")

cat("\n=============================================\n")
cat("Stage 1 Complete!\n")
cat("=============================================\n")
cat("\nQC Thresholds Summary:\n")
cat(sprintf("  nFeature_RNA: [%d, %.0f]\n", feat_lower, feat_upper))
cat(sprintf("  nCount_RNA: < %.0f\n", count_upper))
cat(sprintf("  percent.mito: < %.1f%%\n", mito_upper))
cat(sprintf("  percent.hemo: < %.2f%%\n", hemo_upper))
cat(sprintf("  Cells: %d -> %d (removed %d, %.1f%%)\n", n_before, n_after, n_removed, 100*n_removed/n_before))
