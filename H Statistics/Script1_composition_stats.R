# Script 1: Sample-level cell-composition statistics.
# Corresponds to Methods section 10.
# Environment: R, dplyr.
# Inference unit is the sample, not the individual cell.

suppressPackageStartupMessages({ library(dplyr) })

set.seed(42)
counts_file <- Sys.getenv("COMP_COUNTS", "counts_L2.csv")
meta_file   <- Sys.getenv("COMP_META", "meta_samples.csv")
out_file    <- Sys.getenv("COMP_STATS_OUT", "composition_stats.csv")

counts <- read.csv(counts_file, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_file, row.names = 1, check.names = FALSE)[rownames(counts), ]
stage <- as.integer(meta$stage_num)
keep <- stage > 0
counts <- counts[keep, , drop = FALSE]
stage <- stage[keep]

frac <- as.matrix(counts) / rowSums(counts)
types <- colnames(frac)
N <- length(stage)
ng <- tabulate(stage, nbins = 5)
perm_n <- 999
perm_labels <- replicate(perm_n, sample(rep(1:5, ng)))

compute_H <- function(r, g) {
  ns <- tabulate(g, nbins = 5)
  rs <- sapply(1:5, function(k) sum(r[g == k]))
  ok <- ns > 0
  12 / (N * (N + 1)) * sum((rs^2 / ns)[ok]) - 3 * (N + 1)
}

res <- list()
for (t in types) {
  y <- as.numeric(frac[, t])
  rho <- cor.test(y, stage, method = "spearman")
  rk <- rank(y)
  H_obs <- compute_H(rk, stage)
  H_perm <- apply(perm_labels, 2, function(g) compute_H(rk, g))
  perm_p <- (sum(H_perm >= H_obs) + 1) / (perm_n + 1)

  # Fisher exact test is a sensitivity analysis and is not combined with the
  # permutation P value.
  tab <- table(factor(stage), y > 0)
  fisher_p <- if (nrow(tab) > 1 && ncol(tab) > 1)
    fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value else NA

  res[[t]] <- data.frame(celltype = t,
                         spearman_rho = unname(rho$estimate),
                         spearman_p = rho$p.value,
                         perm_p = perm_p,
                         fisher_sensitivity_p = fisher_p)
}

out <- bind_rows(res)
out$perm_q <- p.adjust(out$perm_p, method = "BH")
out <- out[order(out$perm_q), ]
write.csv(out, out_file, row.names = FALSE)
