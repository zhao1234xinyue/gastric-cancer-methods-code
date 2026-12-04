# ============================================================
# snRNA 稳健统计: 6组 (含癌旁=Normal), 18样本
# Normal(3)/SG(2)/CAG(3)/IM(4)/EGC(3)/AGC(3)
# 方法: Spearman(0-5) | KW置换(6组,999) | 全两两(15对比,BH)
#      | 检出率Fisher(6组)
# ============================================================
suppressPackageStartupMessages({
  library(dplyr)
})
setwd("/home/argo/谷雨26暑假任务/Immune/cell_percent")

counts <- read.csv("ppt_20260811/counts_L2_all_snRNA.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("ppt_20260811/meta_snRNA.csv", row.names = 1, check.names = FALSE)
meta <- meta[rownames(counts), ]
# 亚型显示名统一: CD163_PhaMacro -> CD163_Macro
colnames(counts) <- gsub("CD163_PhaMacro", "CD163_Macro", colnames(counts))

# 组映射: snRNA meta 里癌旁为 "Normal"
GRP_MAP <- c("Normal"="Normal", "Superficial Gastritis"="SG",
             "Chronic atrophic gastritis"="CAG", "Intestinal Metaplasia"="IM",
             "Early cancer"="EGC", "Advanced cancer"="AGC")
STAGE_ORDER <- c("Normal","SG","CAG","IM","EGC","AGC")
grp_raw <- GRP_MAP[meta$Group]
grp <- factor(grp_raw, levels = STAGE_ORDER)
stage_num <- as.numeric(grp) - 1  # 0..5
ng <- as.numeric(table(grp))
cat("Samples:", nrow(counts), " Group sizes:", setNames(ng, STAGE_ORDER), "\n")

frac <- as.matrix(counts) / rowSums(counts)
types <- colnames(counts)
N <- nrow(counts)

GROUPS <- list(
  "B cells/Plasma" = c("Activated B","GC B cells","Memory B","Naive B","Pre-plasma",
                       "MZB1(high) Plasma","IgA+ IgM+ Plasma","CXCR4+ Plasma","matPC"),
  "T/NK" = c("CD4TCM","CD4TEM","CD4TH17","CD4Treg","CD4TRM","CD8_Prolif",
             "CD8_Tex","CD8_Tn","CD8_Trm","CD56bright_NK","CD56dim_NK"),
  "Epithelial" = c("Chief_Classic","Parietal","Mucous_Neck","MucousNeck_IL33","Pit_Classic",
                   "Pit_inflamed","PitIM_KRT17","classic_EC","IM_enterocyte","EEC",
                   "Goblet","Proliferating","Proliferation_EC","Chief_Classic_stress"),
  "Myeloid" = c("C1Q_Macro","CD14+ Monocyte","CD163_PhaMacro","FOLR2_Macro",
                "Macrophage_Monocyte","SPP1_TAM","cDC2","mregDC","pDC"),
  "MAST" = c("CCL5_MAST","FOS_MAST","HSPA1B_MAST","MYDGF_MAST","RPL_MAST","TXNIP_MAST"),
  "Stromal" = c("apCAF","eCAF","iCAF_CXCL12","mCAF","myCAF_CXCL14","myCAF_VSTM2A","vCAF",
                "Arterial_EC","Venous_EC","Pericytes_NDUFA4L2","SMC","myoPC","myo_mat_transition")
)
type2main <- unlist(lapply(names(GROUPS), function(g) setNames(rep(g, length(GROUPS[[g]])), GROUPS[[g]])))

cat("Computing per-type statistics (snRNA, 6 groups incl Normal)...\n")
set.seed(42)
perm_n <- 999
perm_labels <- replicate(perm_n, sample(rep(0:5, ng)))

out <- list()
for (t in types) {
  y <- as.numeric(frac[, t])
  rk <- rank(y)

  sp <- cor.test(y, stage_num, method = "spearman")

  compute_H <- function(r, g) {
    g <- as.integer(g)
    ns <- tabulate(g + 1, nbins = 6)
    rs <- sapply(0:5, function(k) sum(r[g == k]))
    ok <- ns > 0
    12 / (N * (N + 1)) * sum((rs^2 / ns)[ok]) - 3 * (N + 1)
  }
  H_obs <- compute_H(rk, stage_num)
  H_perm <- apply(perm_labels, 2, function(g) compute_H(rk, g))
  kw_perm_p <- (sum(H_perm >= H_obs) + 1) / (perm_n + 1)

  # 全两两 15 对比
  pairs_list <- combn(0:5, 2)
  pw_p <- apply(pairs_list, 2, function(ij) {
    a <- y[stage_num == ij[1]]; b <- y[stage_num == ij[2]]
    if (length(a) < 2 || length(b) < 2) NA else suppressWarnings(wilcox.test(a, b)$p.value)
  })
  pw_p[is.na(pw_p)] <- 1
  pw_names <- apply(pairs_list, 2, function(ij) paste0("vs_", STAGE_ORDER[ij[1]+1], "_", STAGE_ORDER[ij[2]+1]))

  det_rate <- sapply(0:5, function(k) mean(y[stage_num == k] > 0))
  tab <- table(grp, y > 0)
  fisher_p <- if (nrow(tab) > 1 && ncol(tab) > 1)
    suppressWarnings(fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value) else NA

  out[[t]] <- c(spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
                kw_perm_p = kw_perm_p,
                setNames(pw_p, pw_names),
                setNames(det_rate, paste0("det_", STAGE_ORDER)),
                fisher_det_p = fisher_p)
}

res <- data.frame(celltype = types, main = type2main[types], do.call(rbind, out), row.names = NULL)
res$main[is.na(res$main)] <- "Other"

# 全两两 BH (全局)
for (col in pw_names) {
  res[[sub("^vs_", "vs_", col)]] <- res[[col]]  # 保留原始 p
  qcol <- sub("^vs_", "q_", col)
  res[[qcol]] <- p.adjust(res[[col]], method = "BH")
}

res$main <- factor(res$main, levels = names(GROUPS))
res <- res[order(res$main, res$kw_perm_p), ]

write.csv(res, "robust_stats_snRNA6.csv", row.names = FALSE)
cat("rows:", nrow(res), "saved robust_stats_snRNA6.csv\n")
cat("\n=== DONE (snRNA, 6 groups incl Normal) ===\n")
