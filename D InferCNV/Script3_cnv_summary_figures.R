# Script 3: inferCNV summary figures (CNV-positive proportion, subtype heatmaps,
# CNV-positive composition, malignant fraction per sample).
# Figure correspondence (one script -> multiple panels):
#   Fig. 3b "CNV cell percentage (snRNA)"                      (consistent)
#   Fig. 3c "CNV-positive epithelial cells" / "All epithelial cells" (consistent)
#   Extended Data Fig. S3e "CNV positive percentage (scRNA)"   (consistent)
#   Fig. 3a "CNV-positive proportion"                          (partially consistent)
#   Extended Data Fig. S3d "snRNA / scRNA malignant cell percentage" (partially consistent)
# The two partially consistent panels show significance brackets in the final
# figure; this script plots descriptive means +/- SD without statistical testing.
# Environment: R, ggplot2.
#
# Inputs are the per-cell CNV calls and all-cell subtype x stage summaries written
# by Script1_infercnv_run.R (cnv_<platform>_per_cell.csv and
# cnv_<platform>_summary.csv). The latter retains reference lineages so that the
# heatmaps display the same non-epithelial rows as the submitted figure.
#
# Environment variables
#   CNV_SC_CSV      scRNA per-cell table  (barcode, celltype_L2, group, sample,
#                   dataset_type, cnv_score, ref, is_malignant)
#   CNV_SN_CSV      snRNA per-cell table, same columns
#   CNV_SC_SUMMARY  scRNA subtype x stage table (celltype_L2, group, n_cells,
#                   n_mal, pct_mal, mean_cnv)
#   CNV_SN_SUMMARY  snRNA subtype x stage table, same columns
#   CNV_SN_MALIG    optional per-sample malignant table (sample, stage, pct) for
#                   snRNA; when set, panel a / d use these fractions instead of
#                   recomputing them from the per-cell table
#   CNV_SC_MALIG    optional per-sample malignant table for scRNA
#   CNV_MALIG_FIX   comma-separated sample=stage corrections applied to the
#                   malignant tables (default X1901048=SG; the sample was
#                   mislabelled IM in the original tables). Set to empty to skip.
#   CNV_OUT         output directory (default cnv_figures_out)
#   CNV_POS_COL     per-cell column used as the CNV-positive call
#                   (default is_malignant: CNV score above the 95th percentile of
#                   the negative-control reference cells)
#   CNV_MIN_CELLS   samples with fewer cells are dropped from the per-sample
#                   plots (default 0 = keep all)

suppressPackageStartupMessages({
  library(ggplot2)
})

set.seed(123)
sc_csv  <- Sys.getenv("CNV_SC_CSV", "cnv_scRNA_per_cell.csv")
sn_csv  <- Sys.getenv("CNV_SN_CSV", "cnv_snRNA_per_cell.csv")
sc_sum  <- Sys.getenv("CNV_SC_SUMMARY", "cnv_scRNA_summary.csv")
sn_sum  <- Sys.getenv("CNV_SN_SUMMARY", "cnv_snRNA_summary.csv")
sc_malig <- Sys.getenv("CNV_SC_MALIG", "")
sn_malig <- Sys.getenv("CNV_SN_MALIG", "")
malig_fix <- Sys.getenv("CNV_MALIG_FIX", "X1901048=SG")
out_dir <- Sys.getenv("CNV_OUT", "cnv_figures_out")
pos_col <- Sys.getenv("CNV_POS_COL", "is_malignant")
min_cells <- as.integer(Sys.getenv("CNV_MIN_CELLS", "0"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Display names of the epithelial subtypes (inferCNV L2 names -> figure names).
sub_map <- c(Chief_Classic = "Chief cells", Mucous_Neck = "MNC",
             Pit_inflamed = "Inflamed PMC", MucousNeck_IL33 = "IL33_MNC",
             IM_enterocyte = "FABP1_enterocytes", Proliferating = "Stem cells",
             EEC = "EEC", PitIM_KRT17 = "KRT17_cancer cells",
             Goblet = "Goblet cells", Parietal = "Parietal cells",
             Pit_Classic = "PMC")

# Stage labelling. The scRNA "Superficial Gastritis" group is displayed as NAG;
# snRNA keeps SG separate and shows Normal as HC.
sc_stage <- c(SG = "NAG", CAG = "CAG", IM = "IM", EGC = "EGC", AGC = "AGC")
sn_stage <- c(Normal = "HC", SG = "SG", CAG = "CAG", IM = "IM",
              EGC = "EGC", AGC = "AGC")
stages_a <- c("NAG", "CAG", "IM", "EGC", "AGC")
stage_cols <- c(HC = "#4C72B0", NAG = "#4C72B0", SG = "#55A868", CAG = "#C44E52",
                IM = "#8E44AD", EGC = "#DD8452", AGC = "#C25B9B")

theme_cnv <- function(base_size = 10, box = TRUE) {
  th <- theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(),
          axis.text = element_text(color = "black"),
          axis.title = element_text(size = 9),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
          legend.title = element_blank(),
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.35, "cm"))
  if (!box) {
    # keep only the x and y axes, no surrounding frame
    th <- th + theme(panel.border = element_blank(),
                     axis.line = element_line(colour = "black", linewidth = 0.5))
  }
  th
}

save_panel <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h,
         bg = "white")
}

# Apply user-specified sample -> stage corrections to a malignant table.
apply_malig_fix <- function(d) {
  if (nzchar(malig_fix)) {
    for (kv in strsplit(malig_fix, ",")[[1]]) {
      xy <- strsplit(kv, "=")[[1]]
      if (length(xy) == 2) {
        w <- d$sample == xy[1]
        if (any(w)) d$stage[w] <- xy[2]
      }
    }
  }
  d
}

# Read the per-sample malignant table for a platform (sample, stage, pct), with
# stage corrections applied. Returns NULL when no table is configured.
read_malig <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  d <- read.csv(path, stringsAsFactors = FALSE)
  apply_malig_fix(d)
}

# Per-sample CNV-positive fraction for one platform. When a malignant table is
# supplied it is used directly; otherwise the fraction is recomputed from the
# per-cell table.
sample_fraction <- function(csv, stage_map, malig_path = "") {
  mal <- read_malig(malig_path)
  if (!is.null(mal)) {
    d <- mal[mal$stage %in% names(stage_map), , drop = FALSE]
    return(data.frame(stage = factor(stage_map[d$stage], levels = unname(stage_map)),
                      sample = d$sample, p = d$pct, n = 1,
                      stringsAsFactors = FALSE))
  }
  # all profiled cells are used (the per-sample tables are not restricted to
  # the epithelial targets), so Normal/HC samples are retained as well
  d <- read.csv(csv, stringsAsFactors = FALSE)
  d <- d[d$group %in% names(stage_map), , drop = FALSE]
  d$stage <- factor(stage_map[d$group], levels = unname(stage_map))
  agg <- aggregate(d[[pos_col]], by = list(stage = d$stage, sample = d$sample),
                   FUN = function(x) c(p = mean(x), n = length(x)))
  df <- data.frame(stage = agg$stage, sample = agg$sample,
                   p = agg$x[, "p"], n = agg$x[, "n"])
  df[df$n >= min_cells, , drop = FALSE]
}

# ---------------------------------------------------------------- panel a
# Grouped bars (mean +/- SD) of the per-sample CNV-positive fraction with the
# individual samples overlaid (descriptive only; no statistical testing).
panel_a <- function() {
  sc <- sample_fraction(sc_csv, sc_stage, sc_malig)
  sn <- sample_fraction(sn_csv, sn_stage, sn_malig)
  # snRNA SG is labelled NAG in this panel; Normal/HC samples are not included
  sn <- sn[as.character(sn$stage) != "HC", , drop = FALSE]
  sn_pool <- c(SG = "NAG", CAG = "CAG", IM = "IM", EGC = "EGC", AGC = "AGC")
  sn$stage <- factor(sn_pool[as.character(sn$stage)], levels = stages_a)
  sc$stage <- factor(as.character(sc$stage), levels = stages_a)
  sc$plat <- "scRNA-seq"; sn$plat <- "snRNA-seq"
  d <- rbind(sc, sn)
  d$plat <- factor(d$plat, levels = c("scRNA-seq", "snRNA-seq"))
  d$x <- as.numeric(d$stage)

  st <- do.call(rbind, lapply(split(d, list(d$plat, d$stage), drop = TRUE), function(x) {
    if (!nrow(x)) return(NULL)
    data.frame(plat = x$plat[1], stage = x$stage[1], x = as.numeric(x$stage[1]),
               mean = mean(x$p), sd = if (nrow(x) > 1) sd(x$p) else 0, n = nrow(x))
  }))
  p <- ggplot() +
    geom_col(data = st, aes(x, mean, fill = plat),
             position = position_dodge(width = 0.8), width = 0.75, alpha = 0.85) +
    geom_errorbar(data = st, aes(x, ymin = pmax(mean - sd, 0), ymax = mean + sd,
                                 group = plat),
                  position = position_dodge(width = 0.8), width = 0.15,
                  linewidth = 0.3) +
    geom_point(data = d, aes(x, p, colour = plat),
               position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8,
                                               seed = 1),
               size = 0.6, alpha = 0.75, show.legend = FALSE) +
    scale_fill_manual(values = c("scRNA-seq" = "#9ECAE1", "snRNA-seq" = "#F2C29B")) +
    scale_colour_manual(values = c("scRNA-seq" = "#3182BD", "snRNA-seq" = "#E8A87C")) +
    scale_x_continuous(breaks = seq_along(stages_a), labels = stages_a) +
    labs(x = NULL, y = "CNV-positive proportion") +
    theme_cnv() +
    theme(legend.position = c(0.13, 0.92), legend.background = element_blank(),
          legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 8))
  save_panel(p, "panel_a_cnv_positive_proportion", 5.6, 4.2)
}

# ---------------------------------------------------------------- panels b / e
# Heatmap of the CNV-positive percentage per subtype and stage. Rows are ordered
# by the mean percentage across stages (subtypes with < 10 cells go last).
heatmap_pct <- function(sum_csv, title, name) {
  d <- read.csv(sum_csv, stringsAsFactors = FALSE)
  d <- d[d$group %in% c("SG", "CAG", "IM", "EGC", "AGC"), , drop = FALSE]
  d$sub <- sub_map[d$celltype_L2]
  d$sub[is.na(d$sub)] <- as.character(d$celltype_L2)[is.na(d$sub)]
  d$stage <- factor(ifelse(d$group == "SG", "NAG", d$group),
                    levels = stages_a)
  # missing subtype x stage combinations are absent from the summary table and
  # are shown as 0; subtypes with < 10 cells in total (e.g. PMC) are also set to 0
  d$pct_mal[is.na(d$pct_mal)] <- 0
  ntot <- tapply(d$n_cells, d$sub, sum, na.rm = TRUE)
  d$pct_mal[d$sub %in% names(ntot)[ntot < 10]] <- 0
  wide <- tapply(d$pct_mal, list(d$sub, d$stage), sum)
  wide[is.na(wide)] <- 0
  rows <- names(sort(rowMeans(wide), decreasing = TRUE))
  grid <- expand.grid(stage = levels(d$stage), sub = rows, stringsAsFactors = FALSE)
  d <- merge(grid, d[, c("stage", "sub", "pct_mal")], by = c("stage", "sub"),
             all.x = TRUE)
  d$pct_mal[is.na(d$pct_mal)] <- 0
  d$stage <- factor(d$stage, levels = stages_a)
  d$sub <- factor(d$sub, levels = rev(rows))

  p <- ggplot(d, aes(stage, sub, fill = pct_mal)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = round(pct_mal)), size = 3) +
    scale_fill_gradient(low = "white", high = "#2E6DA4", name = "%",
                        limits = c(0, 100)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_cnv() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.text.y = element_text(size = 8),
          legend.title = element_text(size = 9),
          panel.border = element_rect(colour = "black", fill = NA))
  save_panel(p, name, 4.4, 4.2)
}

# ---------------------------------------------------------------- panel c
# Composition of the epithelial compartment across stages: stacked area of the
# CNV-positive cells (x labelled with the number of CNV-positive cells) and
# stacked bars of all profiled epithelial cells.
panel_c <- function() {
  d <- rbind(read.csv(sc_csv, stringsAsFactors = FALSE),
             read.csv(sn_csv, stringsAsFactors = FALSE))
  if ("ref" %in% colnames(d)) d <- d[!d$ref, , drop = FALSE]
  stg <- c(Normal = "NAG", SG = "NAG", CAG = "CAG", IM = "IM",
           EGC = "EGC", AGC = "AGC")
  d <- d[d$group %in% names(stg), , drop = FALSE]
  d$sub <- sub_map[d$celltype_L2]
  d$sub[is.na(d$sub)] <- as.character(d$celltype_L2)[is.na(d$sub)]
  d$stage <- factor(stg[d$group], levels = stages_a)
  d$pos <- d[[pos_col]]

  avg <- tapply(d$pos, d$sub, mean)
  d$sub <- factor(d$sub, levels = names(sort(avg, decreasing = TRUE)))
  pal <- c("#1F78B4", "#A6CEE3", "#33A02C", "#B2DF8A", "#E31A1C", "#FB9A99",
           "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#B15928", "#B2B2B2")
  cols <- setNames(pal[seq_along(levels(d$sub))], levels(d$sub))

  frac <- function(x) {
    tb <- as.data.frame(table(stage = x$stage, sub = x$sub))
    tb$frac <- tb$Freq / ave(tb$Freq, tb$stage, FUN = sum)
    tb$x <- as.numeric(tb$stage)
    tb
  }
  pos <- frac(d[d$pos, , drop = FALSE])
  all <- frac(d)
  npos <- as.integer(table(d$stage[d$pos])[stages_a])

  p_area <- ggplot(pos, aes(x, frac, fill = sub)) +
    geom_area(position = "stack", alpha = 0.95) +
    scale_fill_manual(values = cols) +
    scale_x_continuous(breaks = seq_along(stages_a),
                       labels = paste0(stages_a, "\n(n=", npos, ")")) +
    scale_y_continuous(labels = function(x) x * 100) +
    labs(x = NULL, y = "Fraction of epithelial cells (%)",
         title = "CNV-positive epithelial cells") +
    theme_cnv()

  nall <- as.integer(table(d$stage)[stages_a])
  p_bar <- ggplot(all, aes(x, frac, fill = sub)) +
    geom_col(width = 0.55, alpha = 0.95) +
    geom_text(data = data.frame(x = seq_along(stages_a), y = 1.06, lab = nall),
              aes(x, y, label = lab), inherit.aes = FALSE, size = 2.6) +
    scale_fill_manual(values = cols) +
    scale_x_continuous(breaks = seq_along(stages_a), labels = stages_a) +
    scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = function(x) x * 100) +
    labs(x = NULL, y = "Fraction of epithelial cells (%)",
         title = "All epithelial cells") +
    theme_cnv()
  save_panel(p_area, "panel_c1_cnv_positive_composition", 5.6, 3.4)
  save_panel(p_bar,  "panel_c2_epithelial_composition", 5.6, 3.4)
}

# ---------------------------------------------------------------- panel d
# Per-sample malignant cell fraction (dots) with mean +/- SD, one panel per
# platform. Axis is fixed to 0..1 with no brackets above the scale.
panel_d <- function() {
  sc <- sample_fraction(sc_csv, sc_stage, sc_malig)
  sn <- sample_fraction(sn_csv, sn_stage, sn_malig)
  sc$stage <- factor(as.character(sc$stage), levels = unname(sc_stage))
  sn$stage <- factor(as.character(sn$stage), levels = unname(sn_stage))
  one <- function(d, lv, ttl, name) {
    st <- aggregate(p ~ stage, d, function(x) c(m = mean(x), s = sd(x)))
    st <- data.frame(stage = factor(as.character(st$stage), levels = lv),
                     mean = st$p[, "m"], sd = st$p[, "s"])
    st$sd[is.na(st$sd)] <- 0
    st$x <- as.numeric(st$stage)
    d$x <- as.numeric(d$stage)
    # axis is strictly 0..1; no brackets are drawn above the 1.0 tick
    p <- ggplot(d, aes(x, p)) +
      geom_jitter(aes(colour = stage), width = 0.18, height = 0, size = 1.4) +
      geom_errorbar(data = st, aes(x, ymin = pmax(mean - sd, 0), ymax = mean + sd),
                    width = 0.25, linewidth = 0.45, inherit.aes = FALSE) +
      scale_colour_manual(values = stage_cols[lv], guide = "none") +
      scale_x_continuous(breaks = seq_along(lv), labels = lv) +
      scale_y_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
      labs(x = NULL, y = "Malignant cell percentage", title = ttl) +
      theme_cnv(box = FALSE) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))
    save_panel(p, name, 3.4, 3.6)
  }
  one(sn, unname(sn_stage), "snRNA", "panel_d1_malignant_snRNA")
  one(sc, unname(sc_stage), "scRNA", "panel_d2_malignant_scRNA")
}

panel_a()
heatmap_pct(sn_sum, "CNV cell percentage (snRNA)", "panel_b_cnv_pct_snRNA")
panel_c()
panel_d()
heatmap_pct(sc_sum, "CNV positive percentage (scRNA)", "panel_e_cnv_pct_scRNA")
message("CNV summary figures written to ", out_dir)
