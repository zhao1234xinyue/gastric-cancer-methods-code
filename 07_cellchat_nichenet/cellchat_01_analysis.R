# ============================================================
# R/01_analysis.R —— CellChat 分析模块（通用 + 疾病分组）
#
# 输入：cfg（见 config.R）
# 输出：
#   out_dir/<疾病组>/cellchat_object.rds + csv/ + plots/
#   out_dir/summary/*.csv                # 跨疾病组合并表（给 HTML 报告用）
# ============================================================

#' 主入口：按疾病分组逐个跑（或整体跑一次）
#' @return 结果清单 data.frame
run_analysis <- function(cfg) {

  set.seed(cfg$seed)
  ensure_dir(cfg$out_dir)
  ensure_dir(cfg$out_dir, "summary")

  cat(">> [0] 读取 Seurat 对象（只读一次，之后按疾病组切片）...\n")
  cat("    ", cfg$seu_file, "\n")
  seu <- readRDS(cfg$seu_file)
  md  <- seu@meta.data
  cat("    n cells:", ncol(seu), " n genes:", nrow(seu), "\n")

  if (!cfg$ct_col %in% colnames(md)) {
    stop("meta.data 中找不到列 '", cfg$ct_col, "'。含 celltype 的列: ",
         paste(grep("celltype|CellType", colnames(md), value = TRUE), collapse = ", "))
  }

  # ---- 确定要跑哪些疾病组 ----
  if (isTRUE(cfg$split_by)) {
    gcol <- cfg$group_col
    if (!gcol %in% colnames(md)) {
      stop("meta.data 中找不到疾病分组列 '", gcol, "'")
    }
    avail <- sort(unique(as.character(md[[gcol]])))
    avail <- avail[!is.na(avail)]
    groups <- if (is.null(cfg$groups_use)) avail else as.character(cfg$groups_use)
    bad <- setdiff(groups, avail)
    if (length(bad) > 0) {
      cat("   [warn] 这些疾病组在对象里不存在，跳过: ", paste(bad, collapse = ", "), "\n")
      groups <- intersect(groups, avail)
    }
    cat("\n>> 疾病分组列 '", gcol, "' 共 ", length(avail), " 组，本次分析 ",
        length(groups), " 组: ", paste(groups, collapse = " | "), "\n", sep = "")
  } else {
    groups <- "ALL"
  }

  if (length(groups) == 0) stop("没有可分析的疾病组")

  # ---- 逐个疾病组跑 ----
  res <- list()
  for (g in groups) {
    cat("\n####################################################\n")
    cat("# 疾病组: ", g, "\n")
    cat("####################################################\n")
    r <- tryCatch(run_one_group(cfg, seu, g),
                  error = function(e) {
                    cat("   [ERROR] 疾病组 '", g, "' 失败: ",
                        conditionMessage(e), "\n", sep = "")
                    NULL
                  })
    if (!is.null(r)) res[[g]] <- r
  }

  if (length(res) == 0) stop("所有疾病组都跑失败了")

  # ---- 汇总跨疾病组的表 ----
  cat("\n>> 汇总跨疾病组结果 ...\n")
  summarize_all(cfg, res)

  invisible(res)
}


#' 跑单个疾病组
run_one_group <- function(cfg, seu, gname) {

  OUT  <- ensure_dir(cfg$out_dir, safe_name(gname))
  PLOT <- ensure_dir(OUT, "plots")
  CSV  <- ensure_dir(OUT, "csv")
  RDS  <- file.path(OUT, "cellchat_object.rds")

  md <- seu@meta.data
  if (isTRUE(cfg$split_by)) {
    keep_cells_all <- rownames(md)[as.character(md[[cfg$group_col]]) == gname]
  } else {
    keep_cells_all <- rownames(md)
  }
  if (length(keep_cells_all) == 0) stop("该疾病组没有细胞")

  # ---- 复用已有结果 ----
  if (!isTRUE(cfg$overwrite) && file.exists(RDS)) {
    cat(">> 复用已有 cellchat 对象:", RDS, "\n")
    cc <- readRDS(RDS)
    return(list(gname = gname, dir = OUT, cellchat = cc,
                celltype = levels(cc@idents),
                n_cells = length(cc@idents)))
  }

  # ---- 分组推断（显式细胞类型名单）----
  cat(">> [1] 分组推断（显式名单）...\n")
  focus <- cfg$focus_groups
  ct_map <- cfg$celltype_map
  gmap <- infer_groups_by_map(unique(as.character(md[[cfg$ct_col]])),
                              ct_map, exclude = cfg$exclude, focus = focus)
  cat("    各大类细胞类型数:\n")
  for (g in unique(gmap$group)) {
    cat("      ", g, " (", sum(gmap$group == g), ")\n", sep = "")
  }
  grp_of <- setNames(gmap$group, gmap$celltype)

  # 每个细胞的类型（应用合并映射后）
  ct_cell <- as.character(md[[cfg$ct_col]])
  names(ct_cell) <- rownames(md)
  if (!is.null(cfg$merge_map) && length(cfg$merge_map) > 0) {
    for (from in names(cfg$merge_map)) {
      ct_cell[ct_cell == from] <- as.character(cfg$merge_map[[from]])
    }
    # 合并后重新对齐 grp_of
    lv2 <- unique(ct_cell[ct_cell %in% names(grp_of)])
    lv2 <- lv2[!is.na(lv2)]
    gmap2 <- infer_groups_by_map(lv2, ct_map, exclude = cfg$exclude, focus = focus)
    grp_of <- setNames(gmap2$group, gmap2$celltype)
  }

  # ---- 该疾病组内：先按细胞数过滤，再平衡抽样 ----
  ct_sub <- ct_cell[keep_cells_all]
  tab <- table(ct_sub)
  min_n     <- if (is.null(cfg$min_cells_per_type)) 0 else cfg$min_cells_per_type
  min_n_foc <- if (is.null(cfg$min_cells_focus)) min_n else cfg$min_cells_focus

  # focus 大类（本项目 = MAST 的 5 个亚型）用更低门槛：
  # 让稀有的 HSPA1B_MAST / CCL5_MAST / MYDGF_MAST 在细胞数≥min_n_foc 时也能进入分析，
  # 从而能出「以它们为中心」的网络图 / 气泡图（普通 10 会把它们几乎全部滤掉）。
  is_focus_ct <- function(ct) !is.na(grp_of[ct]) && (grp_of[ct] %in% focus)
  keep_ct <- names(tab)[as.integer(tab) >=
      ifelse(names(tab) %in% names(grp_of) & is_focus_ct(names(tab)), min_n_foc, min_n)]
  keep_ct <- intersect(names(grp_of), keep_ct)

  # 按疾病组额外排除（如 Normal 组不该出现癌细胞 / 肠上皮细胞）
  exg <- if (is.list(cfg$exclude_by_group)) cfg$exclude_by_group[[gname]] else NULL
  if (!is.null(exg)) {
    exg <- setdiff(exg, keep_ct[is_focus_ct(keep_ct)])   # 不误删 focus 亚型
    if (length(exg) > 0) {
      cat("    按疾病组排除的类型 (", length(exg), "): ", paste(exg, collapse = ", "), "\n", sep = "")
      keep_ct <- setdiff(keep_ct, exg)
    }
  }

  dropped <- setdiff(names(grp_of), keep_ct)
  if (length(dropped) > 0) {
    cat("    组内细胞数不足而排除的类型 (", length(dropped), "): ",
        paste(dropped, collapse = ", "), "\n", sep = "")
  }

  # 细胞类型排序：按大类分块（同类相邻）；组内按细胞数降序
  if (isTRUE(cfg$order_by_group)) {
    lv_order <- order_by_group_levels(keep_ct, grp_of, tab, cfg$group_order, focus)
  } else {
    lv_order <- keep_ct[order(-as.integer(tab[keep_ct]))]   # 大的在前，保证配色/顺序稳定
  }

  cat("\n>> [2] 平衡抽样（上限 ", cfg$max_cells_per_type, " 细胞/类型）...\n", sep = "")
  keep_cells <- c()
  for (ct in keep_ct) {
    idx <- names(ct_sub)[ct_sub == ct]
    if (length(idx) == 0) next
    if (!is.null(cfg$max_cells_per_type) && length(idx) > cfg$max_cells_per_type) {
      idx <- sample(idx, cfg$max_cells_per_type)
    }
    keep_cells <- c(keep_cells, idx)
  }
  cat("    该疾病组总细胞: ", length(keep_cells), " / 该组可用 ", length(keep_cells_all),
      "，纳入类型 ", length(keep_ct), " 种\n", sep = "")

  meta <- data.frame(row.names = keep_cells,
                     celltype = as.character(ct_cell[keep_cells]),
                     stringsAsFactors = FALSE)
  meta$celltype <- factor(meta$celltype, levels = lv_order)

  cnt_tbl <- sort(table(meta$celltype), decreasing = TRUE)
  write.csv(data.frame(celltype = names(cnt_tbl), n_cells_used = as.integer(cnt_tbl),
                       group = as.character(grp_of[names(cnt_tbl)])),
            file.path(CSV, "celltype_meta.csv"), row.names = FALSE)

  seu_cc <- subset(seu, cells = keep_cells)
  counts <- as.matrix(Seurat::GetAssayData(seu_cc, assay = cfg$assay, layer = "counts"))
  cat("    counts 矩阵: ", nrow(counts), " x ", ncol(counts), "\n", sep = "")
  rm(seu_cc); gc()

  # ---- CellChat 推断 ----
  cat("\n>> [3] CellChat 推断 ...\n")
  cellchat <- createCellChat(object = counts, meta = meta, group.by = "celltype")
  rm(counts); gc()

  cellchat@DB <- if (identical(cfg$db, "mouse")) CellChat::CellChatDB.mouse
                 else                            CellChat::CellChatDB.human
  cat("    DB interactions:", nrow(cellchat@DB$interaction), "\n")

  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  nboot <- if (is.null(cfg$nboot)) 100 else as.integer(cfg$nboot)
  if (is.na(nboot) || nboot < 1) {
    cat("    [warn] nboot=", nboot, " 无效（CellChat 内部 1:nboot 陷阱要求 nboot>=1），自动改为 10\n", sep = "")
    nboot <- 10
  }
  trim <- if (is.null(cfg$prob_trim)) 0.1 else as.numeric(cfg$prob_trim)
  if (is.na(trim) || trim < 0 || trim >= 0.5) trim <- 0.1
  cat("    computing probabilities (", cfg$prob_type,
      if (identical(cfg$prob_type, "truncatedMean")) paste0(", trim=", trim) else "",
      ", nboot=", nboot, ") ...\n", sep = "")
  # [reproducibility] 紧邻 computeCommunProb 重置随机数种子，
  # 隔离上游 RNG 改动（如 sample() 均衡子抽样）对 bootstrap 的影响：
  # 无论上游代码如何变动，bootstrap 始终从同一 seed 出发，显著性判定可复现。
  set.seed(cfg$seed)
  cellchat <- computeCommunProb(cellchat, type = cfg$prob_type,
                                trim = trim, nboot = nboot)

  # ---- force-keep：先留一份「过滤前」的完整网络，供弱信号 LR 对回插 ----
  net_raw    <- cellchat@net
  lrsig_raw  <- cellchat@LR$LRsig
  keep_names <- resolve_force_keep(cfg, lrsig_raw)
  if (length(keep_names) > 0) {
    cat("    [force-keep] 目标 LR 对 ", length(keep_names), " 条: ",
        paste(keep_names, collapse = ", "), "\n", sep = "")
    cat("    [force-keep] 过滤前 net$prob: ",
        paste(dim(net_raw$prob), collapse = " x "), "\n", sep = "")
  }

  cellchat <- filterCommunication(cellchat, min.cells = cfg$min_cells)

  if (length(keep_names) > 0) {
    cat("    [force-keep] 过滤后 net$prob: ",
        paste(dim(cellchat@net$prob), collapse = " x "), "\n", sep = "")
    cellchat <- resplice_force_keep(cellchat, net_raw, lrsig_raw, keep_names)
    cat("    [force-keep] 回插后 net$prob: ",
        paste(dim(cellchat@net$prob), collapse = " x "), "\n", sep = "")
  }
  rm(net_raw, lrsig_raw); gc()

  cellchat <- computeCommunProbPathway(cellchat)

  # 核验：目标通路是否真的进入了通路级结果
  if (length(keep_names) > 0) {
    tp <- unique(as.character(cellchat@LR$LRsig$pathway_name[
      cellchat@LR$LRsig$interaction_name %in% keep_names]))
    pws <- tryCatch(cellchat@netP$pathways, error = function(e) character(0))
    cat("    [force-keep check] 目标所属通路: ", paste(tp, collapse = ", "),
        " → 在 netP 中? ", paste(tp %in% pws, collapse = ", "), "\n", sep = "")
    cat("    [force-keep check] netP 通路总数: ", length(pws), "\n", sep = "")
  }

  cellchat <- aggregateNet(cellchat)

  dir.create(dirname(RDS), recursive = TRUE, showWarnings = FALSE)
  saveRDS(cellchat, RDS)
  cat("    saved:", RDS, "\n")

  # ---- 该组的分析 CSV ----
  cat("\n>> [4] 导出本组 CSV ...\n")
  export_group_csv(cfg, cellchat, gmap, CSV, keep_names = keep_names)

  list(gname = gname, dir = OUT, cellchat = cellchat,
       celltype = levels(cellchat@idents), n_cells = length(cellchat@idents),
       keep_names = keep_names)
}


#' 导出单个疾病组的 CSV（沿用既有格式）
export_group_csv <- function(cfg, cellchat, gmap, CSV, keep_names = NULL) {
  lv <- levels(cellchat@idents)
  focus <- cfg$focus_groups
  focus_types <- lv[lv %in% gmap$celltype[gmap$group %in% focus]]
  other_groups <- setdiff(unique(gmap$group), focus)
  grp_types <- lapply(other_groups, function(g) lv[lv %in% gmap$celltype[gmap$group == g]])
  names(grp_types) <- other_groups

  net_count  <- cellchat@net$count
  net_weight <- cellchat@net$weight
  write.csv(net_count,  file.path(CSV, "net_count_matrix.csv"))
  write.csv(net_weight, file.path(CSV, "net_weight_matrix.csv"))

  for (ms in focus_types) {
    if (!ms %in% rownames(net_count)) next
    nm <- safe_name(ms)
    oc <- net_count[ms, ]; ow <- net_weight[ms, ]
    ic <- net_count[, ms]; iw <- net_weight[, ms]
    partner_grp <- sapply(colnames(net_count), function(x) {
      if (x %in% focus_types) return(focus)
      for (g in other_groups) if (x %in% grp_types[[g]]) return(g)
      return("Other")
    })
    df <- data.frame(partner = colnames(net_count), group = partner_grp,
                     out_count = as.numeric(oc), out_strength = as.numeric(ow),
                     in_count = as.numeric(ic), in_strength = as.numeric(iw),
                     stringsAsFactors = FALSE)
    df <- df[df$partner != ms, ]
    df <- df[order(-df$out_strength), ]
    write.csv(df, file.path(CSV, paste0("communication_", nm, ".csv")), row.names = FALSE)
  }

  # 通路级
  netP <- cellchat@netP
  if (!is.null(netP) && !is.null(netP$prob) && length(dim(netP$prob)) == 3) {
    pw <- netP$prob; pws <- dimnames(pw)[[3]]
    for (ms in focus_types) {
      if (!ms %in% dimnames(pw)[[1]]) next
      pv <- pw[ms, , , drop = TRUE]
      if (is.null(dim(pv))) next
      sm <- colMeans(pv, na.rm = TRUE); ord <- order(-sm)
      write.csv(data.frame(pathway = pws[ord], mean_prob = sm[ord]),
                file.path(CSV, paste0("netP_top_pathways_", safe_name(ms), ".csv")),
                row.names = FALSE)
    }
    pl <- NULL
    for (p in pws) {
      m <- pw[, , p]
      d <- data.frame(pathway = p,
                      sender = rep(rownames(m), times = ncol(m)),
                      receiver = rep(colnames(m), each = nrow(m)),
                      prob = as.vector(m), stringsAsFactors = FALSE)
      d <- d[d$prob > 0 & (d$sender %in% focus_types | d$receiver %in% focus_types), ]
      pl <- rbind(pl, d)
    }
    if (!is.null(pl) && nrow(pl) > 0) {
      write.csv(pl[order(-pl$prob), ], file.path(CSV, "pathway_focus_related.csv"),
                row.names = FALSE)
    }
    write.csv(data.frame(pathway = netP$pathways),
              file.path(CSV, "pathways_list.csv"), row.names = FALSE)
  }

  # LR 级
  lr_all <- tryCatch(subsetCommunication(cellchat, slot.name = "net"),
                     error = function(e) { cat("    subsetCommunication err:", conditionMessage(e), "\n"); NULL })
  if (!is.null(lr_all) && nrow(lr_all) > 0) {
    colnames(lr_all) <- make.names(colnames(lr_all))
    lr_all$focus_involved <- lr_all$source %in% focus_types | lr_all$target %in% focus_types
    write.csv(lr_all, file.path(CSV, "LR_pairs_full.csv"), row.names = FALSE)
    write.csv(lr_all[lr_all$focus_involved, ],
              file.path(CSV, "LR_pairs_focus_related.csv"), row.names = FALSE)
    for (ms in focus_types) {
      nm <- safe_name(ms)
      o <- lr_all[lr_all$source == ms, ]; o <- o[order(-o$prob), ]
      i <- lr_all[lr_all$target == ms, ]; i <- i[order(-i$prob), ]
      if (nrow(o)) write.csv(head(o, 200), file.path(CSV, paste0("outgoing_topLR_", nm, ".csv")), row.names = FALSE)
      if (nrow(i)) write.csv(head(i, 200), file.path(CSV, paste0("incoming_topLR_", nm, ".csv")), row.names = FALSE)
    }
  }

  # ---- 重点 LR 对（LTC4 / CysLTs）单独统计 ----
  # 先算「表达潜能」：这条不依赖 CellChat prob，稀疏数据下也能给出结果
  export_highlight_potential(cfg, cellchat, CSV)
  export_highlight_csv(cfg, cellchat, CSV, keep_names = keep_names)

  invisible(NULL)
}


# ============================================================
# 汇总：把各疾病组的结果合成一张大表，供 HTML 报告使用
# 输出 out_dir/summary/*.csv
# ============================================================
summarize_all <- function(cfg, res) {

  SUM <- ensure_dir(cfg$out_dir, "summary")
  focus <- cfg$focus_groups

  f2o <- NULL    # focus -> 其它（各疾病组）
  lr  <- NULL    # 配体-受体对
  pw  <- NULL    # 通路
  hl  <- NULL    # 重点 LR 对（LTC4 / CysLTs）
  meta_all <- NULL

  for (g in names(res)) {
    r <- res[[g]]
    cc <- r$cellchat
    lv <- levels(cc@idents)

    gmap <- infer_groups_by_map(lv, cfg$celltype_map, exclude = cfg$exclude, focus = focus)
    grp_of <- setNames(gmap$group, gmap$celltype)
    focus_types <- lv[lv %in% gmap$celltype[gmap$group %in% focus]]

    # ---- 细胞类型清单 ----
    gs <- as.integer(table(cc@idents))
    cols <- make_colors(lv, as.character(grp_of[lv]))
    meta_all <- rbind(meta_all, data.frame(
      DiseaseGroup = g, celltype = lv, n_cells = gs[lv],
      group = as.character(grp_of[lv]), color = cols[lv],
      stringsAsFactors = FALSE))

    # ---- focus <-> 其它 ----
    nc <- cc@net$count; nw <- cc@net$weight
    for (ms in intersect(focus_types, rownames(nc))) {
      tg <- setdiff(colnames(nc), ms)
      f2o <- rbind(f2o, data.frame(
        DiseaseGroup = g, focus = ms, focus_group = focus,
        target = tg, target_group = as.character(grp_of[tg]),
        out_count = as.numeric(nc[ms, tg]), out_strength = as.numeric(nw[ms, tg]),
        in_count  = as.numeric(nc[tg, ms]), in_strength  = as.numeric(nw[tg, ms]),
        stringsAsFactors = FALSE))
    }

    # ---- 通路 ----
    netP <- cc@netP
    if (!is.null(netP) && !is.null(netP$prob) && length(dim(netP$prob)) == 3) {
      p3 <- netP$prob; pws <- dimnames(p3)[[3]]
      d <- NULL
      for (p in pws) {
        m <- p3[, , p]
        dd <- data.frame(pathway = p,
                         sender = rep(rownames(m), times = ncol(m)),
                         receiver = rep(colnames(m), each = nrow(m)),
                         prob = as.vector(m), stringsAsFactors = FALSE)
        dd <- dd[dd$prob > 0, ]
        d <- rbind(d, dd)
      }
      if (!is.null(d) && nrow(d)) pw <- rbind(pw, cbind(DiseaseGroup = g, d))
    }

    # ---- 配体-受体对 ----
    lrt <- tryCatch(subsetCommunication(cc, slot.name = "net"),
                    error = function(e) NULL)
    if (!is.null(lrt) && nrow(lrt) > 0) {
      colnames(lrt) <- make.names(colnames(lrt))
      pick <- function(nm) if (nm %in% colnames(lrt)) lrt[[nm]] else NA
      lig <- pick("ligand"); rec <- pick("receptor")
      # 某些版本用 interaction_name_2 存 "ligand - receptor"
      if (all(is.na(lig)) && "interaction_name_2" %in% colnames(lrt)) {
        lig <- sub(" - .*$", "", lrt$interaction_name_2)
        rec <- sub("^.* - ", "", lrt$interaction_name_2)
      }
      base <- data.frame(DiseaseGroup = g,
                         source = pick("source"), target = pick("target"),
                         ligand = lig, receptor = rec,
                         pathway_name = if ("pathway_name" %in% colnames(lrt)) lrt$pathway_name else NA,
                         prob = as.numeric(pick("prob")),
                         pval = as.numeric(pick("pval")),
                         stringsAsFactors = FALSE)
      out_lr <- base[base$source %in% focus_types, ]
      in_lr  <- base[base$target %in% focus_types, ]
      if (nrow(out_lr)) lr <- rbind(lr, cbind(direction = "outgoing", out_lr))
      if (nrow(in_lr))  lr <- rbind(lr, cbind(direction = "incoming",  in_lr))

      # ---- 重点 LR 对（LTC4 / CysLTs）跨疾病组汇总 ----
      hlt <- cfg$highlight_lr
      if (!is.null(hlt) && "interaction_name" %in% colnames(lrt)) {
        hlt <- as.character(hlt); hlt <- hlt[!is.na(hlt) & hlt != ""]
        hs  <- lrt[lrt$interaction_name %in% hlt, , drop = FALSE]
        if (nrow(hs) > 0) {
          gp <- function(d, nm) if (nm %in% colnames(d)) d[[nm]] else NA
          hl <- rbind(hl, data.frame(
            DiseaseGroup     = g,
            interaction_name = as.character(hs$interaction_name),
            pathway_name     = as.character(gp(hs, "pathway_name")),
            source           = as.character(hs$source),
            target           = as.character(hs$target),
            source_group     = as.character(grp_of[as.character(hs$source)]),
            target_group     = as.character(grp_of[as.character(hs$target)]),
            prob             = as.numeric(gp(hs, "prob")),
            pval             = as.numeric(gp(hs, "pval")),
            stringsAsFactors = FALSE))
        }
      }
    }
  }

  if (!is.null(meta_all)) write.csv(meta_all, file.path(SUM, "all_groups_celltype_meta.csv"), row.names = FALSE)
  if (!is.null(f2o)) {
    f2o <- f2o[order(f2o$focus, -f2o$out_strength), ]
    write.csv(f2o, file.path(SUM, "all_groups_focus_to_others.csv"), row.names = FALSE)
  }
  if (!is.null(lr)) {
    lr <- lr[order(lr$direction, lr$source, -lr$prob), ]
    write.csv(lr, file.path(SUM, "all_groups_topLR.csv"), row.names = FALSE)
  }
  if (!is.null(hl)) {
    hl <- hl[order(hl$interaction_name, hl$DiseaseGroup, -hl$prob), ]
    write.csv(hl, file.path(SUM, "all_groups_highlight_LR.csv"), row.names = FALSE)
    cat("    重点 LR 对（LTC4/CysLTs）跨组表行数: ", nrow(hl), "\n")
  } else {
    cat("    [warn] 未生成重点 LR 对跨组表（结果里没有匹配的 interaction_name）\n")
  }
  if (!is.null(pw)) {
    pw <- pw[order(pw$DiseaseGroup, -pw$prob), ]
    write.csv(pw, file.path(SUM, "all_groups_pathway.csv"), row.names = FALSE)
  }

  cat("    summary 文件:\n")
  for (f in list.files(SUM, pattern = "\\.csv$")) {
    cat("      ", file.path(SUM, f), "\n")
  }
  invisible(NULL)
}
