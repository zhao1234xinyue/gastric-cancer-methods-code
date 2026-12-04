# ============================================================
# robust_stats noAdj: 剔除癌旁(Adjacent), 只用 5 组疾病阶段
# SG(6)/CAG(3)/IM(8)/EGC(23)/AGC(49) = 89 样本
# 方法: Spearman(阶段1-5) | KW置换(5组,999) | SG vs 各阶段 Mann-Whitney+BH
#      | 早期(SG+CAG+IM)vs晚期(EGC+AGC) | 检出率Fisher(5组)
# ============================================================
suppressPackageStartupMessages({
  library(dplyr)
})
setwd("/home/argo/谷雨26暑假任务/Immune/cell_percent")

counts <- read.csv("ppt_20260811/counts_L2_all_scRNA6.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("ppt_20260811/meta_scRNA6.csv", row.names = 1, check.names = FALSE)
meta <- meta[rownames(counts), ]
# 亚型显示名统一: CD163_PhaMacro -> CD163_Macro
colnames(counts) <- gsub("CD163_PhaMacro", "CD163_Macro", colnames(counts))

# 剔除癌旁 (stage_num==0)
keep <- meta$stage_num > 0
counts <- counts[keep, ]
meta <- meta[keep, ]
cat("Samples after removing Adjacent:", nrow(counts), "\n")

stage_num <- as.numeric(meta$stage_num)  # 1..5
GRP_NAMES <- c("SG","CAG","IM","EGC","AGC")
STAGE_MAP <- c("1"="SG","2"="CAG","3"="IM","4"="EGC","5"="AGC")
grp <- factor(STAGE_MAP[as.character(stage_num)], levels = GRP_NAMES)
ng <- as.numeric(table(grp))
cat("Group sizes:", setNames(ng, GRP_NAMES), "\n")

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
                   "Goblet","Proliferating","Proliferation_EC"),
  "Myeloid" = c("C1Q_Macro","CD14+ Monocyte","CD163_PhaMacro","FOLR2_Macro",
                "Macrophage_Monocyte","SPP1_TAM","cDC2","mregDC","pDC"),
  "MAST" = c("CCL5_MAST","FOS_MAST","HSPA1B_MAST","MYDGF_MAST","RPL_MAST","TXNIP_MAST"),
  "Stromal" = c("apCAF","eCAF","iCAF_CXCL12","mCAF","myCAF_CXCL14","myCAF_VSTM2A","vCAF",
                "Arterial_EC","Venous_EC","Pericytes_NDUFA4L2","SMC","myoPC","myo_mat_transition")
)
type2main <- unlist(lapply(names(GROUPS), function(g) setNames(rep(g, length(GROUPS[[g]])), GROUPS[[g]])))

# scCODA noAdj (若已生成)
sccoda <- data.frame()
sc_dir <- "sccoda_outputs6_noAdj"
if (dir.exists(sc_dir)) {
  for (g in c("B","T_NK","Epithelial","Myeloid","Stromal")) {
    f <- sprintf("%s/scRNA_L2_in_%s_sccoda_effect.csv", sc_dir, g)
    if (file.exists(f)) {
      d <- read.csv(f, check.names = FALSE)
      d <- d[d$credible == "True" | d$credible == TRUE, , drop = FALSE]
      d[["Cell Type"]] <- gsub("CD163_PhaMacro", "CD163_Macro", d[["Cell Type"]])
      sccoda <- rbind(sccoda, data.frame(celltype = d[["Cell Type"]],
                                         sccoda_log2FC = as.numeric(d[["log2-fold change"]]),
                                         sccoda_incl = as.numeric(d[["Inclusion probability"]]),
                                         stringsAsFactors = FALSE))
    }
  }
} else {
  cat("[warn] sccoda_outputs6_noAdj not found, sccoda columns will be NA\n")
  sccoda <- data.frame(celltype = character(0), sccoda_log2FC = numeric(0),
                       sccoda_incl = numeric(0))
}

cat("Computing per-type statistics (5 groups, no Adjacent)...\n")
set.seed(42)
perm_n <- 999
perm_labels <- replicate(perm_n, sample(rep(1:5, ng)))

out <- list()
for (t in types) {
  y <- as.numeric(frac[, t])
  rk <- rank(y)

  sp <- cor.test(y, stage_num, method = "spearman")

  compute_H <- function(r, g) {
    g <- as.integer(g)
    ns <- tabulate(g, nbins = 5)
    rs <- sapply(1:5, function(k) sum(r[g == k]))
    ok <- ns > 0
    12 / (N * (N + 1)) * sum((rs^2 / ns)[ok]) - 3 * (N + 1)
  }
  H_obs <- compute_H(rk, stage_num)
  H_perm <- apply(perm_labels, 2, function(g) compute_H(rk, g))
  kw_perm_p <- (sum(H_perm >= H_obs) + 1) / (perm_n + 1)

  # 两两: SG(1) vs 各阶段
  pw_p <- sapply(2:5, function(j) {
    a <- y[stage_num == 1]; b <- y[stage_num == j]
    if (length(a) < 2 || length(b) < 2) NA else suppressWarnings(wilcox.test(a, b)$p.value)
  })
  # 早期(SG+CAG+IM=1:3) vs 晚期(EGC+AGC=4:5)
  early <- y[stage_num %in% 1:3]; late <- y[stage_num %in% 4:5]
  el_p <- if (length(early) >= 2 && length(late) >= 2)
    suppressWarnings(wilcox.test(early, late)$p.value) else NA

  det_rate <- sapply(1:5, function(k) mean(y[stage_num == k] > 0))
  tab <- table(grp, y > 0)
  fisher_p <- if (nrow(tab) > 1 && ncol(tab) > 1)
    suppressWarnings(fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value) else NA

  out[[t]] <- c(spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
                kw_perm_p = kw_perm_p,
                setNames(pw_p, c("vs_CAG_p","vs_IM_p","vs_EGC_p","vs_AGC_p")),
                early_vs_late_p = el_p,
                setNames(det_rate, paste0("det_", GRP_NAMES)),
                fisher_det_p = fisher_p)
}

res <- data.frame(celltype = types, main = type2main[types], do.call(rbind, out), row.names = NULL)
res$main[is.na(res$main)] <- "Other"

for (col in c("vs_CAG_p","vs_IM_p","vs_EGC_p","vs_AGC_p","early_vs_late_p")) {
  p <- as.numeric(res[[col]])
  res[[sub("_p$", "_q", col)]] <- p.adjust(p, method = "BH")
}

res <- if (nrow(sccoda) > 0) merge(res, sccoda, by = "celltype", all.x = TRUE) else {
  res$sccoda_log2FC <- NA
  res$sccoda_incl <- NA
  res
}
res$main <- factor(res$main, levels = names(GROUPS))
res <- res[order(res$main, res$kw_perm_p), ]

write.csv(res, "robust_stats_scRNA6_noAdj.csv", row.names = FALSE)
cat("rows:", nrow(res), "saved robust_stats_scRNA6_noAdj.csv\n")
cat("scCODA credible matched:", sum(!is.na(res$sccoda_log2FC)), "\n")
cat("\n=== DONE (noAdj, 5 groups) ===\n")
