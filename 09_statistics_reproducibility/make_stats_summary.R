# ============================================================
# 生成最终统计汇总 CSV: 每亚型一行, 含全部证据链统计
# (Spearman / KW置换 / 两两P与Q / Fisher / scCODA + 结论标注)
# 输出: newmethod_figs/stats_summary_scRNA6.csv, stats_summary_snRNA6.csv
# ============================================================
suppressPackageStartupMessages({library(dplyr)})
setwd("/home/argo/谷雨26暑假任务/Immune/cell_percent")

summarize <- function(rs, tag) {
  rs <- rs[order(rs$main, rs$kw_perm_p), ]
  # 列选择与整理
  base_cols <- c("celltype","main","spearman_rho","spearman_p","kw_perm_p")
  if (tag == "scRNA6") {
    pair_cols <- c("vs_CAG_p","vs_IM_p","vs_EGC_p","vs_AGC_p","early_vs_late_p")
    q_cols <- c("vs_CAG_q","vs_IM_q","vs_EGC_q","vs_AGC_q","early_vs_late_q")
    extra <- c("fisher_det_p","sccoda_log2FC","sccoda_incl")
  } else {
    pair_cols <- c("vs_Normal_SG","vs_Normal_CAG","vs_Normal_IM","vs_Normal_EGC","vs_Normal_AGC")
    q_cols <- c("q_Normal_SG","q_Normal_CAG","q_Normal_IM","q_Normal_EGC","q_Normal_AGC")
    extra <- c("fisher_det_p")
  }
  sel <- c(base_cols, pair_cols, q_cols, extra)
  out <- rs[, intersect(sel, colnames(rs))]

  # 显著性结论
  out$kw_sig <- ifelse(as.numeric(out$kw_perm_p) < 0.05, "yes", "no")
  out$spearman_sig <- ifelse(as.numeric(out$spearman_p) < 0.05, "yes", "no")
  out$spearman_dir <- ifelse(as.numeric(out$spearman_rho) > 0, "up", "down")
  # 两两比较最显著 Q
  qq <- out[, q_cols, drop = FALSE]
  qq_num <- sapply(qq, as.numeric)
  out$min_pair_q <- apply(qq_num, 1, min, na.rm = TRUE)
  out$pair_sig <- ifelse(out$min_pair_q < 0.05, "yes", "no")
  # scCODA 标注
  if ("sccoda_incl" %in% colnames(out)) {
    out$sccoda_credible <- ifelse(!is.na(as.numeric(out$sccoda_incl)) &
                                    as.numeric(out$sccoda_incl) > 0.95, "yes", "no")
    out$sccoda_dir <- ifelse(out$sccoda_credible == "yes",
                             ifelse(as.numeric(out$sccoda_log2FC) > 0, "up", "down"), "na")
  }
  out
}

rs1 <- read.csv("robust_stats_scRNA6_noAdj.csv", check.names = FALSE)
rs1$celltype <- gsub("CD163_PhaMacro", "CD163_Macro", rs1$celltype)
s1 <- summarize(rs1, "scRNA6")
write.csv(s1, "newmethod_figs/stats_summary_scRNA6.csv", row.names = FALSE)
cat(sprintf("scRNA6 summary: %d rows -> newmethod_figs/stats_summary_scRNA6.csv\n", nrow(s1)))

rs2 <- read.csv("robust_stats_snRNA6.csv", check.names = FALSE)
rs2$celltype <- gsub("CD163_PhaMacro", "CD163_Macro", rs2$celltype)
s2 <- summarize(rs2, "snRNA6")
write.csv(s2, "newmethod_figs/stats_summary_snRNA6.csv", row.names = FALSE)
cat(sprintf("snRNA6 summary: %d rows -> newmethod_figs/stats_summary_snRNA6.csv\n", nrow(s2)))

cat("\n=== STATS SUMMARY DONE ===\n")
