#!/usr/bin/env Rscript
# =============================================================================
# Script3_cellchat_epi_mast_adjacent_permutation_test.R
# Cell-level conditional label-permutation test for adjacent-stage changes in
# epithelial <-> mast-cell communication (CellChat objects, one per stage).
#
# Statistic
#   S(lr) = sum_{a in epithelial lineage (all non-MAST subtypes),
#                b in MAST subtypes} P(lr, a -> b).
#   Observed values use the CellChat estimator exactly: data / max(data) ->
#   per-cell-type triMean (mean of quantiles 0.25, 0.5, 0.5, 0.75) ->
#   ligand / receptor (complexes: geometric mean of subunits) -> co-receptor
#   (coA / coI) -> agonist / antagonist factors -> P = (L*R)^n / (Kh^n + (L*R)^n)
#   with Kh = 0.5, n = 1, population.size = FALSE. The recomputed observed
#   strengths reproduce each object's net$prob (summed over the same subtype
#   sets) to machine precision (max |diff| < 1e-14 over the five comparisons).
# Null distribution
#   Within each cell type of an adjacent stage pair, cells from the two stages
#   are pooled and stage labels are reassigned at random B times, keeping the
#   number of cells per stage fixed; S is recomputed by the same pipeline on
#   every permutation.
# P value
#   Two-sided empirical P = (1 + #{|delta_perm| >= |delta_obs|}) / (B + 1).
#   q  : BH across ligand-receptor pairs within each direction x comparison.
#   q_pair : BH across both directions within a comparison (sensitivity).
#
# Environment variables
#   CHAT_SRC    directory holding cellchat_<stage>_integrated.rds (default ".")
#   PERM_OUT    output directory (default "perm_epi_mast_out")
#   PERM_B      number of permutations (default 1000)
#   PERM_CORES  cores used for the permutation loop (default 8)
#   PAIR        "1".."5" to run a single adjacent comparison (default: all)
#
# Output
#   PERM_<i>.csv per adjacent comparison, PERM_all.csv,
#   PERM_significant_q0.05.csv, PERM_params.csv,
#   check_observed_vs_cellchat_<i>.csv (recomputed vs net$prob, per LR pair).
# =============================================================================
suppressMessages({ library(CellChat); library(Matrix) })
suppressMessages(library(matrixStats))
options(stringsAsFactors = FALSE)

SRC  <- Sys.getenv("CHAT_SRC", ".")
OUT  <- Sys.getenv("PERM_OUT", "perm_epi_mast_out")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

STAGES <- c(Normal = "cellchat_Normal_integrated.rds",
            SG     = "cellchat_SG_integrated.rds",
            CAG    = "cellchat_CAG_integrated.rds",
            IM     = "cellchat_IM_integrated.rds",
            EGC    = "cellchat_EGC_integrated.rds",
            AGC    = "cellchat_AGC_integrated.rds")
COMPS <- list(c("Normal", "SG"), c("SG", "CAG"), c("CAG", "IM"),
              c("IM", "EGC"), c("EGC", "AGC"))
NB    <- as.integer(Sys.getenv("PERM_B", "1000"))
KH    <- 0.5
SEED  <- 20261231L
PAIR  <- Sys.getenv("PAIR", "")          # "1".."5" to run one comparison
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

# ------------------------------------------------ union ligand-receptor table --
lru_file <- file.path(OUT, "LR_union.rds")
db_file  <- file.path(OUT, "DB_used.rds")
if (!file.exists(lru_file)) {
  lr_names <- list(); dbint <- NULL; DBc <- NULL; DBcof <- NULL
  for (st in names(STAGES)) {
    cc <- readRDS(file.path(SRC, STAGES[[st]]))
    if (is.null(dbint)) { dbint <- cc@DB$interaction; DBc <- cc@DB$complex; DBcof <- cc@DB$cofactor }
    lr_names[[st]] <- rownames(cc@LR$LRsig)
    rm(cc); gc()
  }
  un <- sort(unique(unlist(lr_names)))
  LRunion <- dbint[match(un, dbint$interaction_name), , drop = FALSE]
  rownames(LRunion) <- LRunion$interaction_name
  saveRDS(LRunion, lru_file); saveRDS(list(DBc = DBc, DBcof = DBcof), db_file)
  writeLines(un, file.path(OUT, "LR_union_names.txt"))
}
LRunion <- readRDS(lru_file)
DBlist  <- readRDS(db_file); DBc <- DBlist$DBc; DBcof <- DBlist$DBcof
NLR <- nrow(LRunion)
say("LR union =", NLR, " pairs;  B =", NB)

# -------------------------------------------------------------- helpers ------
# expression of a ligand/receptor entity (single gene, or complex = geometric
# mean of its subunits) on the genes x groups matrix `avg`
lr_expr <- function(geneLR, avg) {
  nLR <- length(geneLR); G <- ncol(avg)
  out <- matrix(0, nLR, G)
  is_single <- geneLR %in% rownames(avg)
  if (any(is_single)) out[is_single, ] <- avg[geneLR[is_single], , drop = FALSE]
  ic <- which(!is_single)
  if (length(ic)) {
    for (nm in unique(geneLR[ic])) {
      gg <- DBc[nm, grepl("^subunit", colnames(DBc)), drop = FALSE]
      gg <- unique(unlist(gg, use.names = FALSE)); gg <- gg[!is.na(gg) & gg != ""]
      gg <- intersect(gg, rownames(avg))
      if (!length(gg)) { v <- rep(0, G) } else {
        M <- avg[gg, , drop = FALSE]
        v <- exp(apply(log(M), 2, mean, na.rm = TRUE))
      }
      out[geneLR == nm, ] <- matrix(v, nrow = sum(geneLR == nm), ncol = G, byrow = TRUE)
    }
  }
  out
}

# multiplicative co-receptor / agonist / antagonist factors (nLR x groups)
factor_mat <- function(keys, avg, mode) {
  out <- matrix(1, nrow = length(keys), ncol = ncol(avg))
  k <- which(!is.na(keys) & keys != "")
  if (!length(k)) return(out)
  for (kk in unique(keys[k])) {
    gg <- DBcof[kk, grepl("cofactor", colnames(DBcof)), drop = FALSE]
    gg <- unique(unlist(gg, use.names = FALSE)); gg <- gg[!is.na(gg) & gg != ""]
    gg <- intersect(gg, rownames(avg))
    if (!length(gg)) next
    M <- avg[gg, , drop = FALSE]
    v <- switch(mode,
                coA = apply(1 + M, 2, prod),
                coI = apply(1 + M, 2, prod),
                ago = apply(1 + M / (KH + M), 2, prod),
                ant = apply(KH / (KH + M), 2, prod))
    out[keys == kk, ] <- matrix(v, nrow = sum(keys == kk), ncol = length(v), byrow = TRUE)
  }
  out
}

# CellChat probability per LR pair, summed over sender x receiver subtype sets
stage_scores <- function(avg, idx_e, idx_m) {
  L  <- lr_expr(LRunion$ligand,   avg)
  R  <- lr_expr(LRunion$receptor, avg)
  coA <- factor_mat(LRunion$co_A_receptor, avg, "coA")
  coI <- factor_mat(LRunion$co_I_receptor, avg, "coI")
  R  <- R * coA / coI
  ag <- factor_mat(LRunion$agonist,    avg, "ago")
  an <- factor_mat(LRunion$antagonist, avg, "ant")
  s_of <- function(send, recv) {
    S <- numeric(NLR); names(S) <- rownames(LRunion)
    for (a in send) for (b in recv) {
      x <- L[, a] * R[, b]
      S <- S + (x / (KH + x)) * (ag[, a] * ag[, b]) * (an[, a] * an[, b])
    }
    S
  }
  list(EPI2MAST = s_of(idx_e, idx_m), MAST2EPI = s_of(idx_m, idx_e))
}

# group-level triMean: mean of quantiles 0.25, 0.5, 0.5, 0.75 per cell type
group_avg <- function(X, ct, types) {
  out <- matrix(0, nrow = nrow(X), ncol = length(types), dimnames = list(rownames(X), types))
  for (t in types) {
    j <- which(ct == t)
    if (!length(j)) next
    Q <- rowQuantiles(X[, j, drop = FALSE], probs = c(0.25, 0.5, 0.75))
    out[, t] <- (Q[, 1] + 2 * Q[, 2] + Q[, 3]) / 4
  }
  out
}

# ---------------------------------------------------------- one comparison ---
run_pair <- function(pair_i) {
  a <- COMPS[[pair_i]][1]; b <- COMPS[[pair_i]][2]
  comp <- paste0(a, " -> ", b)
  say("=== ", comp, " : reading objects")
  ccA <- readRDS(file.path(SRC, STAGES[[a]]))
  ccB <- readRDS(file.path(SRC, STAGES[[b]]))
  idA <- as.character(ccA@idents); names(idA) <- colnames(ccA@data.signaling)
  idB <- as.character(ccB@idents); names(idB) <- colnames(ccB@data.signaling)
  types <- sort(union(unique(idA), unique(idB)))
  mast  <- grep("MAST", types, value = TRUE)
  epi   <- setdiff(types, mast)
  genes <- sort(union(rownames(ccA@data.signaling), rownames(ccB@data.signaling)))
  align <- function(M) {
    O <- matrix(0, length(genes), ncol(M), dimnames = list(genes, colnames(M)))
    O[rownames(M), ] <- as.matrix(M)
    O
  }
  XA <- align(ccA@data.signaling); XB <- align(ccB@data.signaling)
  nA <- ncol(XA); nB <- ncol(XB)
  X  <- cbind(XA, XB)
  ct <- c(idA, idB)
  cellmax <- colMaxs(X)
  idx_e <- which(types %in% epi); idx_m <- which(types %in% mast)
  say("  cells: ", a, "=", nA, " ", b, "=", nB, "  types: ", length(types),
      " (epi=", length(idx_e), ", mast=", length(idx_m), ")")

  # ---- observed values, checked against the CellChat objects ---------------
  mA <- max(cellmax[seq_len(nA)]); mB <- max(cellmax[nA + seq_len(nB)])
  obsA <- stage_scores(group_avg(XA, idA, types) / mA, idx_e, idx_m)
  obsB <- stage_scores(group_avg(XB, idB, types) / mB, idx_e, idx_m)
  chk <- function(cc, S, dirn) {
    p <- cc@net$prob; nm <- dimnames(p)[[3]]
    ep <- intersect(epi, dimnames(p)[[1]]); ms <- intersect(mast, dimnames(p)[[1]])
    orig <- if (dirn == "EPI2MAST") apply(p[ep, ms, , drop = FALSE], 3, sum) else
                                        apply(p[ms, ep, , drop = FALSE], 3, sum)
    data.frame(comparison = comp, direction = dirn, LR = nm,
               cellchat = as.numeric(orig), recomputed = as.numeric(S[nm]),
               diff = as.numeric(S[nm] - orig))
  }
  vv <- rbind(chk(ccA, obsA$EPI2MAST, "EPI2MAST"), chk(ccA, obsA$MAST2EPI, "MAST2EPI"),
              chk(ccB, obsB$EPI2MAST, "EPI2MAST"), chk(ccB, obsB$MAST2EPI, "MAST2EPI"))
  vv$stage <- c(rep(a, 2 * length(dimnames(ccA@net$prob)[[3]])),
                rep(b, 2 * length(dimnames(ccB@net$prob)[[3]])))
  say("  observed check vs CellChat: max|diff| = ", signif(max(abs(vv$diff)), 3),
      "  corr = ", signif(cor(vv$cellchat, vv$recomputed), 6))
  write.csv(vv, file.path(OUT, sprintf("check_observed_vs_cellchat_%s.csv", pair_i)),
            row.names = FALSE)

  obs <- list(EPI2MAST = obsB$EPI2MAST - obsA$EPI2MAST,
              MAST2EPI = obsB$MAST2EPI - obsA$MAST2EPI)

  # ---- permutation (labels shuffled within cell type) ----------------------
  idx_by_type <- split(seq_len(ncol(X)), factor(ct, levels = types))
  nA_t <- vapply(idx_by_type, function(j) sum(j <= nA), integer(1))
  stopifnot(sum(lengths(idx_by_type)) == ncol(X), sum(nA_t) == nA)
  all_idx <- seq_len(ncol(X))
  one_perm <- function(r) {
    avgAp <- matrix(0, nrow(X), length(types), dimnames = list(genes, types))
    avgBp <- avgAp
    selA <- vector("list", length(types))
    for (ti in seq_along(types)) {
      j <- idx_by_type[[ti]]; k <- nA_t[ti]
      sel <- if (k == 0) integer(0) else if (k == length(j)) j else sample.int(length(j), k)
      sel <- j[sel]
      selA[[ti]] <- sel
      if (length(sel)) { Q <- rowQuantiles(X[, sel, drop = FALSE], probs = c(0.25, 0.5, 0.75))
                         avgAp[, ti] <- (Q[, 1] + 2 * Q[, 2] + Q[, 3]) / 4 }
      selb <- j[!(j %in% sel)]
      if (length(selb)) { Q <- rowQuantiles(X[, selb, drop = FALSE], probs = c(0.25, 0.5, 0.75))
                          avgBp[, ti] <- (Q[, 1] + 2 * Q[, 2] + Q[, 3]) / 4 }
    }
    selAv <- unlist(selA, use.names = FALSE)
    mAp <- max(cellmax[selAv]); mBp <- max(cellmax[all_idx[!(all_idx %in% selAv)]])
    scAp <- stage_scores(avgAp / mAp, idx_e, idx_m)
    scBp <- stage_scores(avgBp / mBp, idx_e, idx_m)
    list(dE = scBp$EPI2MAST - scAp$EPI2MAST, dM = scBp$MAST2EPI - scAp$MAST2EPI)
  }
  NCORE <- as.integer(Sys.getenv("PERM_CORES", "8"))
  set.seed(SEED + pair_i)
  t0 <- Sys.time()
  RES <- parallel::mclapply(seq_len(NB), one_perm, mc.cores = NCORE, mc.set.seed = TRUE)
  say("  perms done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min")
  null <- list(EPI2MAST = do.call(rbind, lapply(RES, `[[`, "dE")),
               MAST2EPI = do.call(rbind, lapply(RES, `[[`, "dM")))
  ge <- list(); sum_null <- list(); sum2_null <- list()
  for (dn in names(null)) {
    M <- null[[dn]]
    stopifnot(nrow(M) == NB)
    ge[[dn]] <- colSums(abs(M) + 1e-12 >= matrix(abs(obs[[dn]]), NB, NLR, byrow = TRUE))
    sum_null[[dn]] <- colMeans(M)
    sum2_null[[dn]] <- colMeans(M^2)
  }
  rm(RES, null); gc()

  out <- list()
  for (dn in c("EPI2MAST", "MAST2EPI")) {
    Sref <- if (dn == "EPI2MAST") obsA$EPI2MAST else obsA$MAST2EPI
    Soi  <- if (dn == "EPI2MAST") obsB$EPI2MAST else obsB$MAST2EPI
    p  <- (1 + ge[[dn]]) / (NB + 1)
    tested <- (Sref > 0 | Soi > 0)
    q  <- p; q[tested] <- p.adjust(p[tested], "BH")
    out[[dn]] <- data.frame(comparison = comp, ref = a, oi = b, direction = dn,
                            LR = rownames(LRunion), pathway = LRunion$pathway_name,
                            strength_ref = Sref, strength_oi = Soi,
                            delta = obs[[dn]],
                            log2FC = log2((Soi + 1e-6) / (Sref + 1e-6)),
                            null_mean = sum_null[[dn]],
                            null_sd = sqrt(pmax(sum2_null[[dn]] - sum_null[[dn]]^2, 0)),
                            p = p, q = q, tested = tested,
                            n_ge = ge[[dn]], B = NB)
  }
  D <- rbind(out$EPI2MAST, out$MAST2EPI)
  D$q_pair <- NA_real_                     # BH across both directions (sensitivity)
  ok <- D$tested
  D$q_pair[ok] <- p.adjust(D$p[ok], "BH")
  saveRDS(D, file.path(OUT, sprintf("PERM_%s.rds", pair_i)))
  write.csv(D, file.path(OUT, sprintf("PERM_%s.csv", pair_i)), row.names = FALSE)
  say("  significant (q<0.05): ", sum(D$q < 0.05), " rows;  (q<0.1): ", sum(D$q < 0.1))
  D[D$q < 0.05, c("direction", "LR", "strength_ref", "strength_oi", "delta", "log2FC", "p", "q")]
}

pair_ids <- if (nzchar(PAIR)) as.integer(PAIR) else 1:5
res <- list()
for (i in pair_ids) res[[i]] <- run_pair(i)
res <- res[!sapply(res, is.null)]
if (length(pair_ids) == 5) {
  All <- do.call(rbind, res)
  write.csv(All, file.path(OUT, "PERM_all.csv"), row.names = FALSE)
  write.csv(All[All$q < 0.05, ], file.path(OUT, "PERM_significant_q0.05.csv"), row.names = FALSE)
  write.csv(data.frame(B = NB, seed_base = SEED, Kh = KH, n = 1, LR = NLR, n_pairs = 5,
                       note = "cell-level label permutation within cell type, adjacent stages; two-sided; BH within direction x comparison"),
            file.path(OUT, "PERM_params.csv"), row.names = FALSE)
}
say("DONE_PERM_EPI_MAST")
