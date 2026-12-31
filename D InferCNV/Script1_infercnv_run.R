# Script 1: inferCNV analysis and downstream CNV calling for snRNA-seq and scRNA-seq.
# Figure correspondence: no standalone final figure; writes the inferCNV objects
# and per-cell / summary CNV tables used by Script2_infercnv_heatmap.R
# (Extended Data Fig. S3a right) and Script3_cnv_summary_figures.R
# (Fig. 3a-c, Extended Data Fig. S3d-e).
# Environment: R, infercnv (>= 1.14), Matrix.
#
# Environment variables
#   CNV_SN_COUNTS / CNV_SC_COUNTS  raw count matrix (.rds; genes x cells)
#   CNV_SN_META   / CNV_SC_META    metadata CSV with barcode, celltype_L2, group,
#                                 sample, dataset_type
#   CNV_GENE_ORDER                 four-column gene order file (gene, chr, start, stop)
#   CNV_OUT_ROOT                   output root (default infercnv_results)
#   CNV_SN_OBJ    / CNV_SC_OBJ     optional existing run.final.infercnv_obj to reuse
#   CNV_SKIP_RUN                  1 = reuse objects and only rebuild tables (default 0)
#   CNV_NUM_THREADS                threads for infercnv::run (default 8)
#   CNV_CUTOFF                    gene filtering cutoff (default 0.1)
#   CNV_EPI_TYPES                  comma-separated epithelial subtype names
#   CNV_REF_GROUPS                 groups always treated as references (default Normal)
#   CNV_STAGE_FIX                  sample=stage corrections (default X1901048=SG)
#   CNV_SN_FULL_CSV / CNV_SC_FULL_CSV
#                                 optional full-data per-cell CNV tables used only
#                                 for sample-level malignant fractions
#
# Outputs under CNV_OUT_ROOT
#   cnv_snRNA_per_cell.csv / cnv_scRNA_per_cell.csv
#   cnv_snRNA_summary.csv   / cnv_scRNA_summary.csv (all profiled cell types; heatmaps)
#   cnv_snRNA_summary_subtype_group.csv / cnv_scRNA_summary_subtype_group.csv
#                                 (observation-only subtype x stage summary)
#   malignant_sample_snRNA.csv / malignant_sample_scRNA.csv (when full tables supplied)
#   cnv_thresholds.csv
#   snRNA/infercnv_out/...  / scRNA/infercnv_out/...

suppressPackageStartupMessages({
  library(infercnv)
  library(Matrix)
})

set.seed(123)

out_root <- Sys.getenv("CNV_OUT_ROOT", "infercnv_results")
gene_order <- Sys.getenv("CNV_GENE_ORDER", "gene_order_nohead.txt")
skip_run <- as.integer(Sys.getenv("CNV_SKIP_RUN", "0")) == 1
num_threads <- as.integer(Sys.getenv("CNV_NUM_THREADS", "8"))
cutoff <- as.numeric(Sys.getenv("CNV_CUTOFF", "0.1"))
stage_fix <- Sys.getenv("CNV_STAGE_FIX", "X1901048=SG")

epi_default <- paste(c(
  "Chief_Classic", "Mucous_Neck", "Pit_inflamed", "IM_enterocyte",
  "MucousNeck_IL33", "PitIM_KRT17", "Proliferating", "EEC", "Goblet",
  "Parietal", "Pit_Classic"
), collapse = ",")
epi_types <- strsplit(Sys.getenv("CNV_EPI_TYPES", epi_default), ",")[[1]]
ref_groups <- strsplit(Sys.getenv("CNV_REF_GROUPS", "Normal"), ",")[[1]]
group_levels <- c("SG", "CAG", "IM", "EGC", "AGC", "Normal")
subtype_levels <- c(
  "Chief_Classic", "EEC", "Goblet", "IM_enterocyte", "MucousNeck_IL33",
  "Mucous_Neck", "Parietal", "PitIM_KRT17", "Pit_Classic", "Pit_inflamed",
  "Proliferating"
)

dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(gene_order)) stop("gene order file not found: ", gene_order)

platforms <- list(
  snRNA = list(
    tag = "snRNA", suffix = "snRNA",
    counts = Sys.getenv("CNV_SN_COUNTS", "cnv_snRNA_counts.rds"),
    meta = Sys.getenv("CNV_SN_META", "cnv_snRNA_metadata.csv"),
    obj = Sys.getenv("CNV_SN_OBJ", ""),
    full = Sys.getenv("CNV_SN_FULL_CSV", "")
  ),
  scRNA = list(
    tag = "scRNA", suffix = "scRNA",
    counts = Sys.getenv("CNV_SC_COUNTS", "cnv_scRNA_counts.rds"),
    meta = Sys.getenv("CNV_SC_META", "cnv_scRNA_metadata.csv"),
    obj = Sys.getenv("CNV_SC_OBJ", ""),
    full = Sys.getenv("CNV_SC_FULL_CSV", "")
  )
)

# Apply sample -> stage corrections while retaining the original stage in group_raw.
apply_stage_fix <- function(d) {
  d$group_raw <- d$group
  if (nzchar(stage_fix)) {
    for (kv in strsplit(stage_fix, ",")[[1]]) {
      xy <- strsplit(kv, "=")[[1]]
      if (length(xy) == 2) {
        w <- d$sample == xy[1]
        if (any(w)) d$group[w] <- xy[2]
      }
    }
  }
  # The submitted data use the corrected stage in both group columns.
  d$group_raw <- d$group
  d
}

read_meta <- function(path) {
  if (!file.exists(path)) stop("metadata file not found: ", path)
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("barcode", "celltype_L2", "group", "sample", "dataset_type")
  miss <- setdiff(required, names(d))
  if (length(miss)) stop("metadata is missing columns: ", paste(miss, collapse = ", "))
  if (anyDuplicated(d$barcode)) stop("duplicated barcodes in metadata: ", path)
  apply_stage_fix(d)
}

# Reference cells are non-epithelial cells plus any configured reference group
# (e.g. Normal epithelial cells in the snRNA-seq run).
build_annotations <- function(meta, path) {
  is_ref <- !(meta$celltype_L2 %in% epi_types) | meta$group_raw %in% ref_groups
  annot <- data.frame(cell = meta$barcode,
                      group = ifelse(is_ref, "REF", meta$celltype_L2),
                      stringsAsFactors = FALSE)
  write.table(annot, path, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = FALSE)
  list(path = path, is_ref = is_ref)
}

# Malignant-call rule used for the submitted v5/v6 analysis (negative-control
# anchored, 95th-percentile threshold):
#   CNV score = mean over genes of (modified expression - 1)^2, i.e. the
#               mean-squared deviation from the diploid baseline of 1
#               (the per-cell CNV score of Patel et al., Science 2014).
#   Negative-control (reference) cells are not expected to be malignant, so the
#   95th percentile of their CNV scores is taken as the upper limit of normal;
#   cells above this value are called CNV-positive / malignant.
#   snRNA-seq : reference cells are normal-stage epithelial cells.
#   scRNA-seq : reference cells are non-epithelial (immune/stromal) cells, because
#               the public scRNA-seq datasets contain no normal gastric epithelium.
malignant_cut_q95 <- function(score, ref, prob = 0.95) {
  r <- score[ref]
  if (length(r) < 10) stop("too few reference cells for malignant thresholding")
  list(cut_q95 = unname(stats::quantile(r, prob, names = FALSE)),
       n_ref = length(r))
}

summary_table <- function(d, by) {
  keys <- unique(d[, by, drop = FALSE])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    sel <- rep(TRUE, nrow(d))
    for (nm in by) sel <- sel & d[[nm]] == keys[[nm]][i]
    x <- d[sel, , drop = FALSE]
    data.frame(
      keys[i, , drop = FALSE],
      n_cells = nrow(x),
      n_mal = sum(x$is_malignant),
      pct_mal = 100 * mean(x$is_malignant),
      mean_cnv = mean(x$cnv_score),
      sd_cnv = if (nrow(x) > 1) stats::sd(x$cnv_score) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

order_group <- function(d) {
  d$group <- factor(d$group, levels = group_levels)
  d[order(d$group), , drop = FALSE]
}

# Sample-level malignant fractions. If a full-data per-cell CNV table is supplied,
# use it; otherwise use the (possibly downsampled) inferCNV observation cells.
sample_malignant <- function(obs, full_path, tag) {
  if (nzchar(full_path)) {
    if (!file.exists(full_path)) stop("full CNV table not found: ", full_path)
    x <- read.csv(full_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"is_malignant" %in% names(x))
      stop("full CNV table must contain is_malignant: ", full_path)
    stage_col <- if ("stage" %in% names(x)) "stage" else "group"
    if (!all(c("sample", stage_col) %in% names(x)))
      stop("full CNV table must contain sample and stage/group: ", full_path)
    x$stage <- x[[stage_col]]
  } else {
    x <- obs
    x$stage <- x$group
  }
  keys <- unique(x[, c("sample", "stage"), drop = FALSE])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    sel <- x$sample == keys$sample[i] & x$stage == keys$stage[i]
    data.frame(sample = keys$sample[i], stage = keys$stage[i],
               pct = mean(x$is_malignant[sel]),
               stringsAsFactors = FALSE)
  })
  ans <- do.call(rbind, rows)
  if (nzchar(stage_fix)) {
    for (kv in strsplit(stage_fix, ",")[[1]]) {
      xy <- strsplit(kv, "=")[[1]]
      if (length(xy) == 2) ans$stage[ans$sample == xy[1]] <- xy[2]
    }
  }
  ans[order(ans$stage, ans$sample), , drop = FALSE]
}

run_platform <- function(cfg) {
  message("=== ", cfg$tag, " ===")
  meta <- read_meta(cfg$meta)
  plat_dir <- file.path(out_root, cfg$tag)
  ic_dir <- file.path(plat_dir, "infercnv_out")
  dir.create(ic_dir, showWarnings = FALSE, recursive = TRUE)

  annot <- build_annotations(meta, file.path(plat_dir, "annotations.tsv"))
  write.csv(meta, file.path(plat_dir, "metadata.csv"), row.names = FALSE)

  obj_path <- if (nzchar(cfg$obj)) cfg$obj else file.path(ic_dir, "run.final.infercnv_obj")
  reuse <- skip_run || nzchar(cfg$obj)

  if (reuse) {
    if (!file.exists(obj_path)) stop("infercnv object not found: ", obj_path)
    message("reusing ", obj_path)
    ic <- readRDS(obj_path)
  } else {
    if (!file.exists(cfg$counts)) stop("count matrix not found: ", cfg$counts)
    counts <- readRDS(cfg$counts)
    counts <- counts[, meta$barcode, drop = FALSE]
    saveRDS(counts, file.path(plat_dir, "counts.rds"))
    ic <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = counts,
      annotations_file = annot$path,
      gene_order_file = gene_order,
      ref_group_names = "REF",
      delim = "\t",
      min_max_counts_per_cell = c(100, Inf),
      chr_exclude = c("chrX", "chrY", "chrM")
    )
    ic <- infercnv::run(
      ic,
      cutoff = cutoff,
      out_dir = ic_dir,
      cluster_by_groups = TRUE,
      hclust_method = "ward.D2",
      max_centered_threshold = 3,
      HMM = FALSE,
      analysis_mode = "samples",
      denoise = TRUE,
      noise_filter = NA,
      sd_amplifier = 1.5,
      noise_logistic = FALSE,
      num_threads = num_threads,
      no_plot = FALSE,
      output_format = "pdf",
      plot_chr_scale = FALSE,
      write_expr_matrix = FALSE,
      resume_mode = FALSE
    )
  }

  score <- colMeans((ic@expr.data - 1)^2, na.rm = TRUE)
  if (!all(meta$barcode %in% names(score)))
    stop("infercnv object does not contain all metadata barcodes")
  score <- score[meta$barcode]
  cuts <- malignant_cut_q95(score, annot$is_ref)

  d <- data.frame(
    barcode = meta$barcode,
    celltype_L2 = meta$celltype_L2,
    group_raw = meta$group_raw,
    group = meta$group,
    sample = meta$sample,
    dataset_type = meta$dataset_type,
    cnv_score = as.numeric(score),
    ref = annot$is_ref,
    is_malignant = score > cuts[["cut_q95"]],
    stringsAsFactors = FALSE
  )
  write.csv(d, file.path(out_root, paste0("cnv_", cfg$suffix, "_per_cell.csv")),
            row.names = FALSE)

  obs <- d[!d$ref, , drop = FALSE]
  sg <- order_group(summary_table(obs, "group"))
  sg$sd_cnv <- NULL
  write.csv(sg, file.path(out_root, paste0("cnv_", cfg$suffix, "_summary_group.csv")),
            row.names = FALSE)

  st <- summary_table(obs, "celltype_L2")
  st <- st[order(st$pct_mal, decreasing = TRUE), , drop = FALSE]
  write.csv(st, file.path(out_root, paste0("cnv_", cfg$suffix, "_summary_subtype.csv")),
            row.names = FALSE)

  # Observation-only subtype x stage summary in the original inferCNV subtype order.
  stg_obs <- summary_table(obs, c("celltype_L2", "group"))
  stg_obs <- stg_obs[order(match(stg_obs$celltype_L2, subtype_levels),
                           match(stg_obs$group, group_levels)), , drop = FALSE]
  stg_obs$sd_cnv <- NULL
  write.csv(stg_obs, file.path(out_root, paste0("cnv_", cfg$suffix,
                                                "_summary_subtype_group.csv")),
            row.names = FALSE)

  # The heatmap summary retains every profiled cell type, including reference
  # lineages, so that non-epithelial rows are displayed as in the submitted figure.
  stg <- summary_table(d, c("celltype_L2", "group"))
  stg <- stg[order(stg$celltype_L2, match(stg$group, group_levels)), , drop = FALSE]
  stg$sd_cnv <- NULL
  write.csv(stg, file.path(out_root, paste0("cnv_", cfg$suffix, "_summary.csv")),
            row.names = FALSE)

  if (nzchar(cfg$full)) {
    sm <- sample_malignant(obs, cfg$full, cfg$tag)
    write.csv(sm, file.path(out_root, paste0("malignant_sample_", cfg$suffix, ".csv")),
              row.names = FALSE)
  }

  data.frame(
    platform = cfg$tag,
    cut_q95 = unname(cuts[["cut_q95"]]),
    n_ref = unname(cuts[["n_ref"]]),
    n_obs = nrow(obs),
    n_malignant = sum(obs$is_malignant),
    stringsAsFactors = FALSE
  )
}

threshold_tables <- lapply(platforms, run_platform)
thresholds <- do.call(rbind, threshold_tables)
write.csv(thresholds, file.path(out_root, "cnv_thresholds.csv"), row.names = FALSE)
message("inferCNV tables written to ", normalizePath(out_root))
