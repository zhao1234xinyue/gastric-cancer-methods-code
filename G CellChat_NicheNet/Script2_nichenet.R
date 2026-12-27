# Script 2: NicheNet ligand-activity and ligand-target/receptor analysis.
# Figure correspondence: none (no standalone panel in the final figures;
# Fig. 2e and Extended Data Fig. S2 are spatial-transcriptomics maps).
#
# Aligned with the remote analysis code (argo, /var/tmp):
#   - /var/tmp/_nichenet_mast_v3.R
#       MAST subtypes x KRT17_cancer cells, directional-up cross-stage geneset
#       (EGC/AGC vs IM), ligand activities, receptor activities, target tables
#   - /var/tmp/_nn_lrheatmap_mast_v3.R, /var/tmp/_nn_lrheatmap.R
#       get_weighted_ligand_receptor_links + prepare_ligand_receptor_visualization
#       + make_heatmap_ggplot ligand-receptor prior heatmap
#   - /var/tmp/_nichenet.R
#       ligand activity barplot and ligand-target heatmap figures
#
# Environment: R, nichenetr 2.2.1.1, Matrix, dplyr, ggplot2, ComplexHeatmap.
# Usage: Rscript Script2_nichenet.R
#        (paths configurable via NICHENET_PRIOR / NICHENET_OBJ_DIR / NICHENET_OUT)

suppressPackageStartupMessages({
  library(nichenetr)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
})
options(stringsAsFactors = FALSE)

## ---- input / output configuration -----------------------------------------
prior_dir <- Sys.getenv("NICHENET_PRIOR", "nichenet_prior")
obj_root  <- Sys.getenv("NICHENET_OBJ_DIR", "cellchat_results/by_stage")
out_root  <- Sys.getenv("NICHENET_OUT", "nichenet_mast_v3")
OUT_P1    <- file.path(out_root, "p1_mast_to_krt17")
OUT_P2    <- file.path(out_root, "p2_krt17_to_mast")
FIG       <- file.path(out_root, "figs")
for (d in c(OUT_P1, OUT_P2, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

lr_network <- readRDS(file.path(prior_dir, "lr_network_human_21122021.rds")) %>%
  distinct(from, to)
lr_network$from <- toupper(lr_network$from)
lr_network$to   <- toupper(lr_network$to)
ligand_target_matrix <- readRDS(file.path(prior_dir,
                                          "ligand_target_matrix_nsga2r_final.rds"))
colnames(ligand_target_matrix) <- toupper(colnames(ligand_target_matrix))
rownames(ligand_target_matrix) <- toupper(rownames(ligand_target_matrix))
weighted_networks <- readRDS(file.path(prior_dir,
                                       "weighted_networks_nsga2r_final.rds"))
lr_sig <- weighted_networks$lr_sig %>%
  mutate(from = toupper(from), to = toupper(to))
ltm.genes <- rownames(ligand_target_matrix)
ltm.ligs  <- colnames(ligand_target_matrix)

mk_hm  <- getFromNamespace("make_heatmap_ggplot", "nichenetr")
pltv   <- getFromNamespace("prepare_ligand_receptor_visualization", "nichenetr")
gwltl  <- getFromNamespace("get_weighted_ligand_target_links", "nichenetr")
gwlrl  <- getFromNamespace("get_weighted_ligand_receptor_links", "nichenetr")

# by_stage layout: by_stage/<StageName>/cellchat_<StageName>.rds
stages <- list(
  IM  = list(rds = "Intestinal_Metaplasia/cellchat_Intestinal_Metaplasia.rds", tag = "IM"),
  EGC = list(rds = "Early_cancer/cellchat_Early_cancer.rds",                 tag = "EGC"),
  AGC = list(rds = "Advanced_cancer/cellchat_Advanced_cancer.rds",           tag = "AGC")
)
KRT17 <- "Epithelial|KRT17_cancer cells"
masts <- c("Immune|LTC4S_MAST", "Immune|RPL_MAST", "Immune|CCL5_MAST",
           "Immune|HSPA1B_MAST", "Immune|MYDGF_MAST")
mast_short <- c("LTC4S_MAST", "RPL_MAST", "CCL5_MAST", "HSPA1B_MAST", "MYDGF_MAST")
MIN_PCT <- 0.10
TOP_N_LIG <- 30L
TOP_N_TGT <- 100L
TOP_N_TGT_VIS <- 40L

## ---- expression profile helpers -------------------------------------------
expr_frac <- function(mat, cells, frac = 0.1) {
  if (length(cells) == 0) return(character(0))
  sub <- mat[, colnames(mat) %in% cells, drop = FALSE]
  if (ncol(sub) == 0) return(character(0))
  fr <- Matrix::rowSums(sub > 0) / ncol(sub)
  names(fr)[fr >= frac]
}

extract_profile <- function(obj, ident) {
  expr <- obj@data
  rownames(expr) <- toupper(rownames(expr))
  idents <- as.character(obj@idents)
  cells <- colnames(expr)[idents == ident]
  if (length(cells) == 0) return(NULL)
  sub <- expr[, cells, drop = FALSE]
  list(mean = Matrix::rowMeans(sub), pct = Matrix::rowSums(sub > 0) / length(cells))
}

prof <- list()
for (nm in names(stages)) {
  f <- file.path(obj_root, stages[[nm]]$rds)
  if (!file.exists(f)) stop("CellChat object not found: ", f)
  obj <- readRDS(f)
  prof[[nm]] <- list()
  prof[[nm]][[KRT17]] <- extract_profile(obj, KRT17)
  for (i in seq_along(masts)) prof[[nm]][[masts[i]]] <- extract_profile(obj, masts[i])
  rm(obj); gc(FALSE)
}

## ---- directional-up cross-stage genesets (remote _nichenet_mast_v3.R) ------
gs_krt17 <- (function() {
  M <- NULL; P <- NULL; used <- c()
  for (nm in names(stages)) {
    pr <- prof[[nm]][[KRT17]]; if (is.null(pr)) next
    M <- cbind(M, pr$mean); P <- cbind(P, pr$pct); used <- c(used, nm)
  }
  colnames(M) <- used; colnames(P) <- used
  base <- M[, "IM"]
  up1 <- ((M[, "EGC"] - base) >= 1 & P[, "EGC"] >= MIN_PCT) |
         ((M[, "AGC"] - base) >= 1 & P[, "AGC"] >= MIN_PCT)
  gs <- names(which(up1))
  if (length(gs) < 50) {
    up2 <- ((M[, "EGC"] - base) >= 0.5 & P[, "EGC"] >= MIN_PCT) |
           ((M[, "AGC"] - base) >= 0.5 & P[, "AGC"] >= MIN_PCT)
    gs <- names(which(up2))
  }
  cat(sprintf("  gs_krt17 (up@>=1)=%d final=%d\n", sum(up1), length(gs)))
  gs
})()

geneset_for <- function(ident) {
  M <- NULL; P <- NULL; used <- c()
  for (nm in names(stages)) {
    pr <- prof[[nm]][[ident]]; if (is.null(pr)) next
    M <- cbind(M, pr$mean); P <- cbind(P, pr$pct); used <- c(used, nm)
  }
  if (is.null(M)) return(character(0))
  colnames(M) <- used; colnames(P) <- used
  if (all(c("IM", "EGC", "AGC") %in% colnames(M))) {
    base <- M[, "IM"]
    up1 <- ((M[, "EGC"] - base) >= 1 & P[, "EGC"] >= MIN_PCT) |
           ((M[, "AGC"] - base) >= 1 & P[, "AGC"] >= MIN_PCT)
    gs <- names(which(up1))
    if (length(gs) < 50) {
      up2 <- ((M[, "EGC"] - base) >= 0.5 & P[, "EGC"] >= MIN_PCT) |
             ((M[, "AGC"] - base) >= 0.5 & P[, "AGC"] >= MIN_PCT)
      gs <- names(which(up2))
    }
    cat(sprintf("  gs[%s] 3-stage up@>=1=%d final=%d\n", ident, sum(up1), length(gs)))
    return(gs)
  }
  st <- if ("AGC" %in% colnames(M)) "AGC" else colnames(M)[ncol(M)]
  gs <- names(which(P[, st] >= MIN_PCT & M[, st] >= 0.5))
  if (length(gs) < 50) gs <- names(which(P[, st] >= MIN_PCT))
  cat(sprintf("  gs[%s] single-stage(%s) fallback n=%d\n", ident, st, length(gs)))
  gs
}
gs_mast <- list()
for (i in seq_along(masts)) gs_mast[[mast_short[i]]] <- geneset_for(masts[i])

## ---- core NicheNet pair + figures -----------------------------------------
run_pair_core <- function(obj, tag, snd_ident, snd_short, rec_ident, rec_short,
                          geneset, grp, OUT, direction) {
  expr <- obj@data
  rownames(expr) <- toupper(rownames(expr))
  idents <- as.character(obj@idents)
  rec_cells <- colnames(expr)[idents == rec_ident]
  snd_cells <- colnames(expr)[idents == snd_ident]
  if (length(rec_cells) == 0 || length(snd_cells) == 0) {
    cat("SKIP", grp, "empty cells\n"); return(invisible(NULL))
  }
  eg_rec <- expr_frac(expr, rec_cells, MIN_PCT)
  eg_snd <- expr_frac(expr, snd_cells, MIN_PCT)
  ligands_all <- unique(lr_network$from)
  receptors_all <- unique(lr_network$to)
  expressed_ligands   <- ligands_all[ligands_all %in% eg_snd]
  expressed_receptors <- receptors_all[receptors_all %in% eg_rec]
  pair_ok <- lr_network$from %in% expressed_ligands & lr_network$to %in% expressed_receptors
  potential_ligands <- unique(lr_network$from[pair_ok])
  geneset_f <- geneset[geneset %in% ltm.genes & geneset %in% eg_rec]
  if (length(geneset_f) < 5) geneset_f <- geneset[geneset %in% ltm.genes]
  background <- eg_rec[eg_rec %in% ltm.genes]
  if (length(potential_ligands) == 0 || length(geneset_f) < 5) {
    cat("  -> no valid ligands/geneset\n"); return(invisible(NULL))
  }
  la <- as.data.frame(predict_ligand_activities(
    geneset = geneset_f,
    background_expressed_genes = background,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands))
  acol <- if ("aupr_corrected" %in% names(la)) "aupr_corrected" else "aupr"
  la <- la[order(-la[[acol]]), ]
  la$rank <- seq_len(nrow(la))
  la$population <- snd_short; la$stage <- tag
  top_ligands <- toupper(la$test_ligand[1:min(TOP_N_LIG, nrow(la))])
  top_ligands <- top_ligands[top_ligands %in% ltm.ligs]

  # ---- ligand -> target links ----------------------------------------------
  active_links <- bind_rows(lapply(top_ligands, gwltl, geneset = geneset_f,
                                   ligand_target_matrix = ligand_target_matrix,
                                   n = TOP_N_TGT))
  active_links <- as.data.frame(active_links)
  valcol <- if ("value" %in% names(active_links)) "value" else names(active_links)[3]
  active_links$value <- as.numeric(active_links[[valcol]])
  lig_rec <- lr_network[lr_network$from %in% toupper(active_links$ligand) &
                          lr_network$to %in% expressed_receptors, c("from", "to")]
  colnames(lig_rec) <- c("ligand", "receptor")
  al2 <- merge(active_links, lig_rec, by = "ligand", all.x = TRUE)
  al2 <- al2[!is.na(al2$receptor) & !is.na(al2$target) & al2$target != "", , drop = FALSE]

  lig_tab <- la[la$test_ligand %in% top_ligands,
                c("test_ligand", "auroc", acol, "pearson", "rank")]
  lig_tab$population <- snd_short; lig_tab$stage <- tag
  if (nrow(al2) > 0) {
    rec_score <- al2 %>% group_by(receptor) %>%
      summarise(score = sum(value), nlig = n(), top_lig = first(ligand), .groups = "drop") %>%
      arrange(-score)
    rec_score$population <- snd_short; rec_score$stage <- tag
    rec_score$rank <- seq_len(nrow(rec_score))
  } else {
    rec_score <- data.frame(receptor = character(0), score = numeric(0))
  }
  top_targets <- as.character(active_links$target)
  if (length(top_targets) > 0) {
    top_targets <- top_targets[order(-tapply(active_links$value, top_targets, max))][1:TOP_N_TGT_VIS]
  }
  tgt_tab <- active_links[as.character(active_links$target) %in% top_targets,
                          c("ligand", "target", "value")]
  if (nrow(al2) > 0) {
    rtab <- al2[, c("ligand", "receptor", "target", "value")]
    rtab <- rtab[as.character(rtab$target) %in% top_targets, , drop = FALSE]
  } else {
    rtab <- data.frame(ligand = character(0), receptor = character(0),
                       target = character(0), value = numeric(0))
  }
  write.csv(lig_tab,    file.path(OUT, paste0(grp, "_ligand_activities.csv")), row.names = FALSE)
  if (nrow(rec_score) > 0)
    write.csv(rec_score, file.path(OUT, paste0(grp, "_receptor_activities.csv")), row.names = FALSE)
  write.csv(tgt_tab,    file.path(OUT, paste0(grp, "_ligand_targets.csv")),    row.names = FALSE)
  if (nrow(rtab) > 0)
    write.csv(rtab,     file.path(OUT, paste0(grp, "_receptor_targets.csv")),  row.names = FALSE)

  # ---- ligand-receptor prior heatmap (remote _nn_lrheatmap_mast_v3.R) ------
  if (length(top_ligands) > 0 && length(expressed_receptors) > 0) {
    lr_links <- tryCatch(gwlrl(top_ligands, expressed_receptors, lr_network, lr_sig),
                         error = function(e) NULL)
    if (!is.null(lr_links) && nrow(as.data.frame(lr_links)) > 0) {
      vis <- tryCatch(pltv(lr_links, top_ligands, order_hclust = "both"),
                      error = function(e) NULL)
      if (!is.null(vis) && nrow(vis) > 0) {
        rmax <- apply(vis, 1, max)
        keep <- rmax > 0.5
        if (sum(keep) == 0) {
          keep_n <- min(10, length(rmax))
          keep <- rmax >= sort(rmax, decreasing = TRUE)[keep_n]
        }
        vis <- vis[keep, , drop = FALSE]
        y_name <- if (direction == "RECEPTOR") paste0("Ligands in ", snd_short) else "Ligands in KRT17_cancer cells"
        x_name <- if (direction == "RECEPTOR") "Receptors in KRT17_cancer cells" else paste0("Receptors in ", rec_short)
        p_lr <- mk_hm(t(vis), y_name = y_name, x_name = x_name,
                      color = "mediumvioletred", legend_title = "Prior interaction potential") +
          geom_tile(fill = NA, colour = "black", linewidth = 0.3, show.legend = FALSE) +
          guides(fill = guide_colorbar(direction = "vertical", title.position = "left",
            label.position = "right", barwidth = grid::unit(0.45, "cm"),
            barheight = grid::unit(4, "cm"))) +
          theme(legend.position = "right",
            legend.title = element_text(size = 11, angle = 90, hjust = 0.5, vjust = 0.5, face = "bold"),
            legend.text = element_text(size = 10),
            axis.text.x.top = element_text(vjust = 0.5),
            axis.title.x.top = element_text(size = 15, face = "bold", margin = margin(b = 10)),
            axis.title.y.left = element_text(size = 15, face = "bold"),
            axis.text = element_text(colour = "black"), panel.grid = element_blank())
        ggsave(file.path(FIG, paste0(grp, "_lr_heatmap.pdf")), plot = p_lr,
               width = 7, height = 5, units = "in", bg = "white")
      }
    }
  }

  # ---- ligand activity barplot + ligand-target heatmap (remote _nichenet.R) -
  la_top <- la[1:min(25, nrow(la)), ]
  p1 <- ggplot(la_top, aes(x = reorder(test_ligand, .data[[acol]]), y = .data[[acol]])) +
    geom_bar(stat = "identity", fill = "#2C7FB8") + coord_flip() +
    labs(title = paste0(grp, " | ", snd_short, " -> ", rec_short, ": ligand activity"),
         x = "ligand", y = acol) + theme_minimal(base_size = 10)
  ggsave(file.path(FIG, paste0(grp, "_ligand_activity.pdf")), plot = p1,
         width = 7.5, height = 5.5, units = "in", bg = "white")

  if (nrow(active_links) > 0 && length(top_ligands) > 0 && length(top_targets) > 0) {
    lt_mat <- matrix(0, nrow = length(top_targets), ncol = length(top_ligands),
                     dimnames = list(top_targets, top_ligands))
    idx_r <- match(as.character(active_links$target), top_targets)
    idx_c <- match(as.character(active_links$ligand), top_ligands)
    ok <- !is.na(idx_r) & !is.na(idx_c)
    lt_mat[cbind(idx_r[ok], idx_c[ok])] <- active_links$value[ok]
    p2 <- mk_hm(lt_mat, y_name = "Prioritized ligands", x_name = "Predicted target genes",
                color = "purple", legend_title = "Regulatory potential") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
    ggsave(file.path(FIG, paste0(grp, "_ligand_target_heatmap.pdf")), plot = p2,
           width = 8.5, height = 6.5, units = "in", bg = "white")
  }
  cat(sprintf("  wrote %s (lig=%d rec=%d lt=%d rt=%d)\n", grp,
              nrow(lig_tab), nrow(rec_score), nrow(tgt_tab), nrow(rtab)))
  invisible(NULL)
}

## ---- PART 1: KRT17 receiver, MAST sender ----------------------------------
cat("\n##### PART1: KRT17 receiver, MAST sender #####\n")
for (nm in names(stages)) {
  s <- stages[[nm]]
  obj <- readRDS(file.path(obj_root, s$rds))
  for (i in seq_along(masts)) {
    ms <- mast_short[i]; grp <- paste0("P3_", s$tag, "_", ms, "_to_KRT17")
    tryCatch(run_pair_core(obj, s$tag, snd_ident = masts[i], snd_short = ms,
                           rec_ident = KRT17, rec_short = "KRT17",
                           geneset = gs_krt17, grp = grp, OUT = OUT_P1,
                           direction = "RECEPTOR"),
             error = function(e) cat("ERR P1", s$tag, ms, conditionMessage(e), "\n"))
  }
  rm(obj); gc(FALSE)
}

## ---- PART 2: KRT17 sender, MAST receiver ----------------------------------
cat("\n##### PART2: KRT17 sender, MAST receiver #####\n")
for (nm in names(stages)) {
  s <- stages[[nm]]
  obj <- readRDS(file.path(obj_root, s$rds))
  for (i in seq_along(masts)) {
    ms <- mast_short[i]; grp <- paste0("P3_", s$tag, "_KRT17_to_", ms)
    tryCatch(run_pair_core(obj, s$tag, snd_ident = KRT17, snd_short = "KRT17",
                           rec_ident = masts[i], rec_short = ms,
                           geneset = gs_mast[[ms]], grp = grp, OUT = OUT_P2,
                           direction = "LIGAND"),
             error = function(e) cat("ERR P2", s$tag, ms, conditionMessage(e), "\n"))
  }
  rm(obj); gc(FALSE)
}
cat("DONE_NICHENET_MAST_V3\n")
