# Stage-wise cell-subtype composition testing and grouped barplots.
# Figure correspondence (one script -> multiple panels):
#   Fig. 3i right ("Epithelial cells (scRNA)"), Extended Data Fig. S3b
#   ("Epithelial cells (snRNA)"), Extended Data Fig. S4 bottom four panels
#   (T/NK, B/Plasma, Myeloid, MAST cells, snRNA), Fig. 4 small inset panels
#   f-i (T/NK, B/Plasma, Myeloid, MAST cells, snRNA), Extended Data Fig. S5b
#   ("Stromal cells", scRNA and snRNA).
#   Panel titles in the final layout are shortened relative to the script.
# Methods v14 statistics:
#   - global: 999-permutation Kruskal-Wallis test on sample-level subtype
#     proportions (seed 42); empirical P = (1 + #{H >= H_obs}) / 1000
#   - post hoc (only when global P < 0.05): sample-level two-sided Wilcoxon
#     rank-sum tests; BH correction across cell subtypes within each stage pair;
#     q < 0.05 considered significant
#   - Fisher's exact test kept as a sensitivity analysis only (not in BH)
#   - error bars: mean +/- SD (sample-level SD, not SEM); individual samples
#     are overlaid as points. SD is used because the panels show biological
#     variability between samples and stage sample sizes are unbalanced.
# Environment: R, dplyr, tidyr, ggplot2.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

set.seed(42)
perm_b <- 999
alpha  <- 0.05

frac_sc_file <- Sys.getenv("COMP_FRAC_SCRNA", "sample_fraction_scRNA.csv")
frac_sn_file <- Sys.getenv("COMP_FRAC_SNRNA", "sample_fraction_snRNA.csv")
pair_file    <- Sys.getenv("COMP_PAIRWISE_OUT", "pairwise_composition.csv")
global_file  <- Sys.getenv("COMP_GLOBAL_OUT", "global_composition_kw.csv")
out_dir      <- Sys.getenv("COMP_PLOT_OUT", "composition_plots")
platforms    <- strsplit(Sys.getenv("PLATFORMS", "scRNA,snRNA"), ",")[[1]]
stage_fix    <- Sys.getenv("COMP_STAGE_FIX", "")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sc_stages <- c("SG", "CAG", "IM", "EGC", "AGC")
sn_stages <- c("Normal", sc_stages)
stages_by_platform <- list(scRNA = sc_stages, snRNA = sn_stages)
stage_cols <- c("Normal" = "#b0bec5", "SG" = "#9aa0a6", "CAG" = "#E8B4D8",
                "IM" = "#F4A6C0", "EGC" = "#F47C5A", "AGC" = "#E64A19")
dodge_w <- 0.8; bar_w <- 0.7

# Major groups and their constituent subtypes (order defines plot panels).
groups <- list(
  "B/Plasma" = c("Activated B cells", "GC B cells", "Memory B cells", "Naive B cells",
                 "CSM B celss", "MZB1_Plasma cells", "IgA_Plasma cells", "Atypical memory B cells"),
  "T/NK"     = c("CD4_Tn", "CD4_TEFF", "CD4_Treg", "CD8Tn", "CD8Tex", "CD8_Prolifer_T"),
  "Epithelial" = c("IL33_MNC", "Inflamed_PMC", "PMC", "KRT17_cancer cells", "Mucous_Neck", "Parietal",
                   "Chief cells", "SPEM", "FABP1_enterocytes", "EEC", "Goblet", "Stem cells"),
  "Myeloid"  = c("Monocytes", "Neutrophils", "SPP1_TAM", "FOLR2_Macro", "VCAN_Mac", "GPNMB_Mac", "cDC2", "mregDC"),
  "MAST"     = c("CCL5_MAST", "HSPA1B_MAST", "MYDGF_MAST", "RPL_MAST", "LTC4S_MAST"),
  "Stromal"  = c("eCAF", "iCAF_CXCL12", "mCAF", "CXCL14_myCAF", "VSTM2A_myCAF", "vCAF", "Arterial_EC",
                 "Venous_EC", "NDUFA4L2_Pericytes", "SMC", "myoPC", "Myo_Mat_transition", "Classic_EC", "Prolif_EC", "matPC")
)

# Tie-corrected Kruskal-Wallis H statistic.
kw_stat <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]; g <- droplevels(factor(g[ok]))
  k <- nlevels(g); n <- length(x)
  if (k < 2 || n <= k) return(NA_real_)
  n_i <- as.numeric(table(g))
  if (any(n_i == 0)) return(NA_real_)
  r <- rank(x)
  R_i <- as.numeric(tapply(r, g, sum))
  H <- (12 / (n * (n + 1))) * sum(R_i^2 / n_i) - 3 * (n + 1)
  tab <- table(x)
  tie_sum <- sum(as.numeric(tab)^3 - as.numeric(tab))
  C <- 1 - tie_sum / (n^3 - n)
  if (!is.finite(C) || C <= 0) return(NA_real_)
  H / C
}

# 999-permutation Kruskal-Wallis test; empirical P = (1 + #{H >= H_obs}) / 1000.
perm_kw <- function(x, g, B = perm_b) {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]; g <- droplevels(factor(g[ok]))
  h0 <- kw_stat(x, g)
  if (is.na(h0)) return(list(H = NA_real_, p = NA_real_, n = length(x)))
  set.seed(42)
  ge <- 0L
  for (b in seq_len(B)) {
    hb <- kw_stat(x, sample(g))
    if (!is.na(hb) && hb >= h0 - 1e-9) ge <- ge + 1L
  }
  list(H = h0, p = (1 + ge) / (B + 1), n = length(x))
}

wilcox_p <- function(v1, v2) {
  v1 <- v1[!is.na(v1)]; v2 <- v2[!is.na(v2)]
  if (length(v1) < 1 || length(v2) < 1) return(NA_real_)
  if (length(unique(c(v1, v2))) < 2) return(1)
  tryCatch(suppressWarnings(
    wilcox.test(v1, v2, alternative = "two.sided", exact = FALSE)$p.value),
    error = function(e) NA_real_)
}

# Sensitivity analysis only: exact Fisher test on sample-level detection counts.
fisher_p <- function(v1, v2) {
  v1 <- v1[!is.na(v1)]; v2 <- v2[!is.na(v2)]
  if (length(v1) < 2 || length(v2) < 2) return(NA_real_)
  d1 <- sum(v1 > 0); d2 <- sum(v2 > 0)
  tab <- matrix(c(d1, length(v1) - d1, d2, length(v2) - d2), nrow = 2)
  tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_)
}

load_long <- function(frac_file, plat) {
  sf <- read.csv(frac_file, row.names = 1, check.names = FALSE)
  if (nzchar(stage_fix)) {
    for (kv in strsplit(stage_fix, ";", fixed = TRUE)[[1]]) {
      z <- strsplit(kv, "=", fixed = TRUE)[[1]]
      if (length(z) == 2 && z[1] %in% rownames(sf)) sf[z[1], "stage"] <- z[2]
    }
  }
  stages <- stages_by_platform[[plat]]
  cellcols <- setdiff(colnames(sf), "stage")
  long <- as.data.frame(sf); long$sample <- rownames(long)
  long <- long[, c("sample", "stage", cellcols)]
  long <- pivot_longer(long, -c(sample, stage), names_to = "celltype", values_to = "pct")
  long$pct <- as.numeric(long$pct)
  long$stage <- factor(long$stage, levels = stages)
  long
}

empty_pairwise <- function() {
  data.frame(dataset = character(), group = character(), celltype = character(),
             g1 = character(), g2 = character(), n1 = integer(), n2 = integer(),
             mean1 = numeric(), mean2 = numeric(), diff = numeric(),
             global_p = numeric(), p = numeric(), q = numeric(), sig = character(),
             fisher_p = numeric(), stringsAsFactors = FALSE)
}

run_platform <- function(frac_file, plat) {
  long <- load_long(frac_file, plat)
  stages <- stages_by_platform[[plat]]
  g_rows <- list(); p_rows <- list()

  for (gname in names(groups)) {
    types <- intersect(groups[[gname]], unique(long$celltype))
    for (t in types) {
      d <- long[long$celltype == t, ]
      gt <- perm_kw(d$pct, d$stage)
      g_rows[[length(g_rows) + 1]] <- data.frame(
        dataset = plat, group = gname, celltype = t, n_samples = gt$n,
        H = gt$H, global_p = gt$p,
        global_sig = (!is.na(gt$p) && gt$p < alpha), stringsAsFactors = FALSE)
      # Post hoc tests are performed only following a significant global test.
      if (is.na(gt$p) || gt$p >= alpha) next
      for (p in combn(stages, 2, simplify = FALSE)) {
        v1 <- d$pct[d$stage == p[1]]; v2 <- d$pct[d$stage == p[2]]
        v1 <- v1[!is.na(v1)]; v2 <- v2[!is.na(v2)]
        if (length(v1) < 1 || length(v2) < 1) next
        p_rows[[length(p_rows) + 1]] <- data.frame(
          dataset = plat, group = gname, celltype = t,
          g1 = p[1], g2 = p[2], n1 = length(v1), n2 = length(v2),
          mean1 = mean(v1), mean2 = mean(v2), diff = mean(v1) - mean(v2),
          global_p = gt$p, p = wilcox_p(v1, v2), fisher_p = fisher_p(v1, v2),
          stringsAsFactors = FALSE)
      }
    }
  }

  global <- do.call(rbind, g_rows)
  pw <- if (length(p_rows)) do.call(rbind, p_rows) else empty_pairwise()

  if (nrow(pw) > 0) {
    pw$q <- NA_real_
    key <- paste(pw$dataset, pw$g1, pw$g2, sep = "|")
    for (k in unique(key)) {
      idx <- which(key == k)
      pw$q[idx] <- p.adjust(pw$p[idx], method = "BH")
    }
    pw$sig <- ifelse(is.na(pw$q) | pw$q >= alpha, "",
                     ifelse(pw$q < 0.001, "***", ifelse(pw$q < 0.01, "**", "*")))
  } else {
    pw$q <- numeric(0); pw$sig <- character(0)
  }
  list(global = global, pairwise = pw, long = long)
}

stage_to_x <- function(sn, ci, stages)
  ci + (-dodge_w / 2 + (match(sn, stages) - 1 + 0.5) / length(stages) * dodge_w)

make_brackets <- function(br, df_sub, ymax_ref, stages) {
  if (nrow(br) == 0) return(list(seg = data.frame(), txt = data.frame()))
  types <- levels(df_sub$celltype); seg_all <- list(); txt_all <- list()
  step <- max(0.06 * (ymax_ref + 1e-6), 0.6); base <- ymax_ref + step * 0.6
  for (t in names(split(br, br$celltype))) {
    rows <- br[br$celltype == t, ]; ci <- match(t, types); if (is.na(ci)) next
    for (k in seq_len(nrow(rows))) {
      r <- rows[k, ]
      x1 <- stage_to_x(r$g1, ci, stages); x2 <- stage_to_x(r$g2, ci, stages)
      y <- base + (k - 1) * step
      seg_all[[length(seg_all) + 1]] <- data.frame(x = x1, xend = x2, y = y, yend = y)
      seg_all[[length(seg_all) + 1]] <- data.frame(x = x1, xend = x1, y = y, yend = y - step * 0.18)
      seg_all[[length(seg_all) + 1]] <- data.frame(x = x2, xend = x2, y = y, yend = y - step * 0.18)
      txt_all[[length(txt_all) + 1]] <- data.frame(x = (x1 + x2) / 2, y = y + step * 0.12, label = r$sig)
    }
  }
  list(seg = do.call(rbind, seg_all), txt = do.call(rbind, txt_all))
}

mean_sd <- function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- stats::sd(x, na.rm = TRUE)
  data.frame(y = m, ymin = m - s, ymax = m + s)
}

plot_platform <- function(plat, long, pw_all) {
  stages <- stages_by_platform[[plat]]
  for (gname in names(groups)) {
    types <- intersect(groups[[gname]], unique(long$celltype))
    if (length(types) == 0) next
    df_sub <- long %>% filter(celltype %in% types) %>%
      mutate(celltype = factor(celltype, levels = types),
             stage = factor(as.character(stage), levels = stages))
    summ <- df_sub %>% group_by(celltype, stage) %>%
      summarise(n = n(), mean = mean(pct), sd = stats::sd(pct), .groups = "drop")
    sig_df <- pw_all %>% filter(dataset == plat, group == gname, celltype %in% types, sig != "")
    ymax_ref <- max(summ$mean + summ$sd, na.rm = TRUE)
    bk <- make_brackets(sig_df, df_sub, ymax_ref, stages)
    df_pts <- if (nrow(sig_df))
      df_sub %>% filter(!(celltype %in% unique(sig_df$celltype) & pct > ymax_ref)) else df_sub
    p <- ggplot(df_sub, aes(x = celltype, y = pct, fill = stage)) +
      stat_summary(fun = mean, geom = "bar", position = position_dodge(dodge_w), width = bar_w) +
      stat_summary(fun.data = mean_sd, geom = "errorbar", position = position_dodge(dodge_w),
                   width = 0.18, linewidth = 0.4) +
      geom_point(data = df_pts, position = position_jitterdodge(jitter.width = 0.15, dodge.width = dodge_w),
                 size = 0.6, alpha = 0.5, color = "#444444") +
      scale_fill_manual(values = stage_cols, drop = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
      labs(x = NULL, y = "Percentage (%)", title = paste0(gname, " — ", plat),
           subtitle = "Sample-level Wilcoxon with BH q (after 999-permutation Kruskal-Wallis): * q<0.05, ** q<0.01, *** q<0.001; error bars: mean +/- SD",
           fill = NULL) +
      theme_bw(base_size = 11) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            plot.title = element_text(face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 8, color = "grey30", hjust = 0.5),
            legend.position = "top", panel.grid.minor = element_blank())
    if (nrow(bk$seg))
      p <- p + geom_segment(data = bk$seg, aes(x = x, xend = xend, y = y, yend = yend),
                            inherit.aes = FALSE, linewidth = 0.4, color = "#333333") +
        geom_text(data = bk$txt, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                  size = 3.3, color = "#333333")
    safe <- gsub("[^A-Za-z0-9_+.-]", "_", gname)
    fname <- paste0("bar4_", safe, "_", plat)
    ggsave(file.path(out_dir, paste0(fname, ".pdf")), p,
           width = max(180, length(types) * 23 + 50), height = 120, units = "mm", device = cairo_pdf, bg = "white")
    ggsave(file.path(out_dir, paste0(fname, ".png")), p,
           width = max(180, length(types) * 23 + 50), height = 120, units = "mm", dpi = 300, bg = "white")
  }
}

all_global <- list(); all_pw <- list()
for (plat in platforms) {
  frac_file <- if (plat == "scRNA") frac_sc_file else frac_sn_file
  res <- run_platform(frac_file, plat)
  all_global[[plat]] <- res$global
  all_pw[[plat]] <- res$pairwise
  plot_platform(plat, res$long, res$pairwise)
}
write.csv(do.call(rbind, all_global), global_file, row.names = FALSE)
write.csv(do.call(rbind, all_pw), pair_file, row.names = FALSE)
