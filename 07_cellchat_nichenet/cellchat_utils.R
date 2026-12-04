# ============================================================
# R/utils.R —— 通用工具函数
# ============================================================

#' 定位 pipeline 根目录（支持脚本被移动位置）
get_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  }
  getwd()
}

#' 文件名安全化（去掉空格/标点）
safe_name <- function(x) gsub("[^A-Za-z0-9]", "_", x)

#' 通用绘图保存：同时出 PDF 和 PNG，全程 tryCatch 保护，防设备泄漏
#' @param f    无参函数，返回 ggplot 或 CellChat 图形对象
#' @param name 文件名（不含扩展名）
#' @param w,h  尺寸（英寸）
#' @param dir  输出目录
make_saver <- function(dir, cfg) {
  # Nature 合规：无衬线字体（优先 Arial/Helvetica）+ 白底；PNG 用 ragg 内嵌 300dpi
  ff <- if (is.character(cfg$font_family) && nzchar(cfg$font_family)) cfg$font_family else "Arial"
  use_ragg <- isTRUE(cfg$use_ragg) && requireNamespace("ragg", quietly = TRUE)
  if (use_ragg) cat("   [dev] PNG 设备 = ragg::agg_png (family=", ff, ", dpi=", cfg$dpi, ")\n", sep = "")
  function(f, name, w, h) {
    render <- function(open_dev) {
      open_dev()
      # ragg 设备不接受 family 参数，字体通过 par(family)（基础绘图/circlize）
      # 与 ggplot theme(base_family) 控制；这里统一设置基础绘图默认字体。
      par(family = ff)
      p <- tryCatch(f(), error = function(e) {
        cat("   [err] ", name, ": ", conditionMessage(e), "\n", sep = ""); NULL })
      if (!is.null(p)) {
        tryCatch(print(p),
                 error = function(e) cat("   [print err] ", name, ": ",
                                         conditionMessage(e), "\n", sep = ""))
      }
      try(grDevices::dev.off(), silent = TRUE)
      invisible(NULL)
    }
    if (isTRUE(cfg$save_pdf)) {
      tryCatch({
        render(function() grDevices::cairo_pdf(file.path(dir, paste0(name, ".pdf")),
                                         width = w, height = h, family = ff))
        cat("   [pdf] ", name, "\n", sep = "")
      }, error = function(e) cat("   [pdf FAIL] ", name, ": ",
                                 conditionMessage(e), "\n", sep = ""))
    }
    if (isTRUE(cfg$save_png)) {
      tryCatch({
        if (use_ragg) {
          render(function() ragg::agg_png(file.path(dir, paste0(name, ".png")),
                                   width = w, height = h, units = "in", res = cfg$dpi,
                                   scaling = 1, background = "white"))
        } else {
          render(function() grDevices::png(file.path(dir, paste0(name, ".png")),
                                   width = round(w * cfg$dpi), height = round(h * cfg$dpi),
                                   res = cfg$dpi, type = "cairo", family = ff, bg = "white"))
        }
        cat("   [png] ", name, "\n", sep = "")
      }, error = function(e) cat("   [png FAIL] ", name, ": ",
                                 conditionMessage(e), "\n", sep = ""))
    }
    while (grDevices::dev.cur() > 1) grDevices::dev.off()
    invisible(NULL)
  }
}

#' 通用分组推断
#' @param lv          字符向量：所有细胞类型名
#' @param patterns    命名向量（组名 -> 正则），按顺序先到先得
#' @param merge_map   可选命名向量：旧名 -> 新名（合并）
#' @param exclude     可选字符向量：要排除的细胞类型
#' @return data.frame(celltype, group)
infer_groups <- function(lv, patterns, merge_map = NULL, exclude = NULL) {
  lv <- as.character(lv)

  # 1) 合并映射
  if (!is.null(merge_map) && length(merge_map) > 0) {
    for (from in names(merge_map)) {
      lv[lv == from] <- as.character(merge_map[[from]])
    }
  }
  lv <- unique(lv[!is.na(lv) & lv != ""])

  # 2) 排除
  if (!is.null(exclude)) lv <- setdiff(lv, as.character(exclude))

  # 3) 按 patterns 顺序分配（先到先得）
  grp <- rep(NA_character_, length(lv))
  for (g in names(patterns)) {
    hit <- grepl(patterns[[g]], lv, ignore.case = TRUE) & is.na(grp)
    grp[hit] <- g
  }

  # 4) 未命中的丢弃
  keep <- !is.na(grp)
  if (any(!keep)) {
    cat("   [warn] 未匹配任何组、已丢弃的细胞类型: ",
        paste(lv[!keep], collapse = ", "), "\n", sep = "")
  }
  d <- data.frame(celltype = lv[keep], group = grp[keep], stringsAsFactors = FALSE)
  # focus 组排在最前
  focus <- names(patterns)[1]
  d <- rbind(d[d$group == focus, ], d[d$group != focus, ])
  rownames(d) <- NULL
  d
}

#' 自动配色：每组一套 palette，组内再细分
make_colors <- function(celltype, group) {
  # 每组候选 palette（组内细胞类型多时自动扩展）
  pal_by_group <- c(
    MAST = "Reds", B = "Blues", Epi = "Set3",
    T_NK = "Greens", T = "Greens", NK = "Purples",
    Myeloid = "Oranges", Stromal = "RdPu", Other = "Paired"
  )
  groups <- unique(group)
  cols <- setNames(rep(NA_character_, length(celltype)), celltype)

  for (g in groups) {
    idx <- which(group == g)
    n <- length(idx)
    pal_name <- if (g %in% names(pal_by_group)) pal_by_group[[g]] else "Set3"
    pal <- tryCatch(RColorBrewer::brewer.pal(9, pal_name),
                    error = function(e) RColorBrewer::brewer.pal(9, "Set3"))
    if (n <= length(pal)) {
      cc <- pal[seq_len(n)]
    } else {
      cc <- grDevices::colorRampPalette(pal)(n)
    }
    cols[celltype[idx]] <- cc
  }
  cols
}

#' 统一配色解析：优先使用【跨阶段全局配色表】（cfg$global_colors，名=细胞类型），
#' 保证同一细胞类型在 7 个疾病阶段的 network 图里颜色完全一致；
#' 若未提供或存在未覆盖类型，则回退到 make_colors()（按组 RColorBrewer 调色板）。
#' @param lv      字符向量：本对象里所有细胞类型名（levels(cellchat@idents)）
#' @param grp_of  命名向量：细胞类型名 -> 大类
#' @param cfg     配置列表（需含 global_colors 字段，可选）
resolve_colors <- function(lv, grp_of, cfg) {
  lv <- as.character(lv)
  g <- NULL
  if (!is.null(cfg$global_colors) && length(cfg$global_colors) > 0) {
    g <- cfg$global_colors[lv]
    if (length(g) == 0 || all(is.na(g))) g <- NULL
  }
  if (is.null(g)) {
    return(make_colors(lv, as.character(grp_of[lv])))
  }
  # 已覆盖的类型用全局色；极少数未登记类型回退到 make_colors，再按 lv 排序拼回
  covered <- lv[!is.na(g)]
  miss    <- setdiff(lv, covered)
  if (length(miss) > 0) {
    extra <- make_colors(miss, as.character(grp_of[miss]))
    g <- c(g[lv %in% covered], extra)
    names(g) <- c(lv[lv %in% covered], miss)
  }
  g[lv]
}

#' 按【显式细胞类型名】推断分组（推荐，换 rds 最省心）
#' @param lv_all   字符向量：对象里所有细胞类型名
#' @param ct_map   命名向量：细胞类型名 -> 大类
#' @param exclude  要排除的细胞类型
#' @return data.frame(celltype, group)，focus 大类排在最前
infer_groups_by_map <- function(lv_all, ct_map, exclude = NULL, focus = NULL) {

  # 1) 合并映射（把旧名改成新名）
  lv_all <- unique(as.character(lv_all))
  lv_all <- lv_all[!is.na(lv_all) & lv_all != ""]
  if (!is.null(exclude)) lv_all <- setdiff(lv_all, as.character(exclude))

  # 2) 只保留在 ct_map 里登记过的类型
  hit <- lv_all %in% names(ct_map)
  if (any(!hit)) {
    cat("   [info] 未在 celltype_map 中登记、已丢弃: ",
        paste(lv_all[!hit], collapse = ", "), "\n", sep = "")
  }
  keep <- lv_all[hit]
  if (length(keep) == 0) stop("没有任何细胞类型命中 celltype_map，请检查配置里的名字是否完全匹配")

  d <- data.frame(celltype = keep,
                  group    = as.character(ct_map[keep]),
                  stringsAsFactors = FALSE)

  # 3) 登记了但对象里没有的类型，提示一下
  miss <- setdiff(names(ct_map), lv_all)
  if (length(miss) > 0) {
    cat("   [info] celltype_map 里登记但本对象中没有: ",
        paste(miss, collapse = ", "), "\n", sep = "")
  }

  # 4) focus 大类排最前
  if (!is.null(focus)) {
    d <- rbind(d[d$group %in% focus, ], d[!d$group %in% focus, ])
  }
  rownames(d) <- NULL
  d
}

#' 只保留与指定细胞类型相关的边（其余置 0），用于 "以 X 为中心" 的网络图
sub_mat <- function(net, focus_cells, all_cells) {
  idx <- c(focus_cells, setdiff(all_cells, focus_cells))
  m <- net[idx, idx, drop = FALSE]
  for (i in seq_len(nrow(m))) {
    for (j in seq_len(ncol(m))) {
      if (idx[i] != focus_cells && idx[j] != focus_cells) m[i, j] <- 0
    }
  }
  m
}

#' 确认目录存在
ensure_dir <- function(...) {
  p <- file.path(...)
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}


# ============================================================
# force-keep：把被 filterCommunication 剔除的弱信号 LR 对强行保留下来
# ============================================================

#' 解析需要强制保留的 LR 对：显式名单 ∪ 指定通路下的全部 LR 对
#' @param cfg   配置列表
#' @param lrsig computeCommunProb 之后的 cellchat@LR$LRsig
#' @return interaction_name 字符向量
resolve_force_keep <- function(cfg, lrsig = NULL) {
  lr <- if (is.null(cfg$force_keep_lr)) character(0) else as.character(cfg$force_keep_lr)
  pw <- if (is.null(cfg$force_keep_pathways)) character(0) else as.character(cfg$force_keep_pathways)
  out <- lr
  if (length(pw) > 0 && !is.null(lrsig) && "pathway_name" %in% colnames(lrsig)) {
    hit <- !is.na(lrsig$pathway_name) & as.character(lrsig$pathway_name) %in% pw
    out <- c(out, as.character(lrsig$interaction_name[hit]))
  }
  out <- out[!is.na(out) & out != ""]
  unique(out)
}

#' 把被 filterCommunication 剔除的 LR 对重新插回 @net 与 @LR$LRsig
#'
#' CellChat 的 filterCommunication(min.cells) 会删除「支持细胞对数 < min.cells」的
#' LR 对，弱信号通路（如 CysLTs）会因此从 @net$prob 里消失，进而
#' computeCommunProbPathway 之后 @netP$pathways 中完全没有该通路，
#' 所有 top-N 通路图 / 通路级 CSV 里都看不到它。
#'
#' 本函数在 filterCommunication 之后、computeCommunProbPathway 之前调用，
#' 把指定 LR 对的 3D 切片与 LRsig 行补回去，使后续聚合与绘图都能看到它们。
#'
#' @param cellchat   filterCommunication 之后的对象
#' @param net_raw    computeCommunProb 之后、filterCommunication 之前的 cellchat@net
#' @param lrsig_raw  同一时刻的 cellchat@LR$LRsig
#' @param keep_names 要保留的 interaction_name
#' @return 修补后的 cellchat
resplice_force_keep <- function(cellchat, net_raw, lrsig_raw, keep_names) {
  if (is.null(keep_names) || length(keep_names) == 0) return(cellchat)
  if (is.null(lrsig_raw) || !"interaction_name" %in% colnames(lrsig_raw)) return(cellchat)
  if (is.null(net_raw) || is.null(cellchat@net$prob)) return(cellchat)

  cur <- cellchat@LR$LRsig$interaction_name
  miss <- setdiff(keep_names, cur)
  if (length(miss) == 0) {
    cat("    [force-keep] 目标 LR 对均已在 net 中，无需回插（",
        length(keep_names), " 条）\n", sep = "")
    return(cellchat)
  }
  miss <- intersect(miss, lrsig_raw$interaction_name)
  if (length(miss) == 0) {
    cat("    [force-keep] 目标 LR 对不在原始 LRsig 中（已被 subsetData 剔除），跳过\n")
    return(cellchat)
  }
  idx <- match(miss, lrsig_raw$interaction_name)
  cat("    [force-keep] 回插 ", length(miss), " 条被过滤掉的 LR 对: ",
      paste(miss, collapse = ", "), "\n", sep = "")

  # 1) LRsig 补行
  cellchat@LR$LRsig <- rbind(cellchat@LR$LRsig, lrsig_raw[idx, , drop = FALSE])

  # 2) @net 中所有「第 3 维 = LR 对」的 3D 数组补切片（prob / pval 等，自动识别）
  for (sl in names(net_raw)) {
    a <- net_raw[[sl]]
    if (!is.array(a) || length(dim(a)) != 3) next
    dn3 <- dimnames(a)[[3]]
    if (is.null(dn3)) next
    j <- which(dn3 %in% miss)
    if (length(j) == 0) next
    cur_a <- cellchat@net[[sl]]
    if (!is.array(cur_a) || length(dim(cur_a)) != 3) next
    if (!identical(dim(cur_a)[1:2], dim(a)[1:2])) next
    add <- a[, , j, drop = FALSE]
    d1 <- dim(cur_a)[1]; d2 <- dim(cur_a)[2]
    d3 <- dim(cur_a)[3]; na <- length(j)
    new <- array(NA_real_, dim = c(d1, d2, d3 + na),
                 dimnames = list(dimnames(cur_a)[[1]], dimnames(cur_a)[[2]],
                                 c(dimnames(cur_a)[[3]], dn3[j])))
    new[, , seq_len(d3)] <- cur_a
    new[, , d3 + seq_len(na)] <- add
    cellchat@net[[sl]] <- new
  }

  # 3) 让 LRsig 行序与 @net$prob 第三维严格对齐（computeCommunProbPathway 依赖它）
  p3 <- dimnames(cellchat@net$prob)[[3]]
  if (!is.null(p3)) {
    ord <- match(p3, cellchat@LR$LRsig$interaction_name)
    if (!any(is.na(ord))) cellchat@LR$LRsig <- cellchat@LR$LRsig[ord, , drop = FALSE]
  }
  invisible(cellchat)
}

#' 取某条 LR 对的配体 / 受体基因
#'
#' 对「非蛋白（代谢物）信号」（annotation = Non-protein Signaling），
#' ligand 列写的是代谢物名（如 LTC4-LTC4S）而不是基因，
#' 真正用来取表达的是 ligand.symbol —— 即合成酶基因（ALOX5AP / LTC4S / ALOX5）。
get_lr_genes <- function(cellchat, interaction_name) {
  it <- tryCatch(cellchat@DB$interaction, error = function(e) NULL)
  if (is.null(it) || !"interaction_name" %in% colnames(it)) return(NULL)
  i <- match(interaction_name, as.character(it$interaction_name))
  if (is.na(i)) return(NULL)
  lig <- if ("ligand.symbol" %in% colnames(it)) as.character(it$ligand.symbol[i]) else NA
  if (is.na(lig) || !nzchar(lig)) lig <- as.character(it$ligand[i])
  rec <- if ("receptor.symbol" %in% colnames(it)) as.character(it$receptor.symbol[i]) else NA
  if (is.na(rec) || !nzchar(rec)) rec <- as.character(it$receptor[i])
  sp <- function(x) { v <- trimws(unlist(strsplit(x, "[,;&]+"))); v[nzchar(v)] }
  list(ligand = sp(lig), receptor = sp(rec))
}

#' 计算指定 LR 对的「表达潜能」矩阵
#'
#' 背景：本数据非常稀疏（Normal 组 2389 条 LR 对里只有 11 条 prob > 0），
#' CYSLTR1/2 仅约 3.5% 的细胞检出、LTC4S 约 1.2%，
#' 因此 CellChat 的通信概率恒为 0——这不是被过滤掉，而是算出来就是 0。
#' 这时用「配体表达 × 受体表达」的潜能值来刻画哪些细胞类型之间具备互作基础。
#'
#' @return list(L, R, mat_mean, mat_det, long, ...)；失败返回 NULL
lr_potential <- function(cellchat, ligand_genes, receptor_genes) {
  lv <- levels(cellchat@idents)
  ds <- cellchat@data.signaling
  id <- cellchat@idents
  lg <- intersect(ligand_genes, rownames(ds))
  rg <- intersect(receptor_genes, rownames(ds))
  if (length(lg) == 0 || length(rg) == 0) return(NULL)

  cellmean <- function(g) sapply(lv, function(k) {
    v <- ds[g, id == k]; if (length(v) == 0) return(0); mean(v, na.rm = TRUE) })
  celldet <- function(g) sapply(lv, function(k) {
    v <- ds[g, id == k]; if (length(v) == 0) return(0); mean(v > 0, na.rm = TRUE) })

  to_mat <- function(x, genes) {
    if (is.null(dim(x))) matrix(as.numeric(x), nrow = length(lv),
                                dimnames = list(lv, genes)) else x
  }
  Lm <- to_mat(sapply(lg, cellmean), lg)
  Ld <- to_mat(sapply(lg, celldet),  lg)
  Rm <- to_mat(sapply(rg, cellmean), rg)
  Rd <- to_mat(sapply(rg, celldet),  rg)

  L <- rowMeans(Lm, na.rm = TRUE); Ld2 <- rowMeans(Ld, na.rm = TRUE)
  R <- rowMeans(Rm, na.rm = TRUE); Rd2 <- rowMeans(Rd, na.rm = TRUE)
  names(L) <- names(Ld2) <- names(R) <- names(Rd2) <- lv

  mat_mean <- outer(L, R, "*");   dimnames(mat_mean) <- list(lv, lv)
  mat_det  <- outer(Ld2, Rd2, "*"); dimnames(mat_det) <- list(lv, lv)

  long <- data.frame(
    sender           = rep(lv, times = length(lv)),
    receiver         = rep(lv, each  = length(lv)),
    ligand_score     = rep(L,   times = length(lv)),
    receptor_score   = rep(R,   each  = length(lv)),
    sender_detect    = rep(Ld2, times = length(lv)),
    receiver_detect  = rep(Rd2, each  = length(lv)),
    potential_mean   = as.vector(mat_mean),
    potential_detect = as.vector(mat_det),
    stringsAsFactors = FALSE)
  long <- long[order(-long$potential_mean), ]

  list(lv = lv, lig_genes = lg, rec_genes = rg,
       L = L, L_det = Ld2, R = R, R_det = Rd2,
       mat_mean = mat_mean, mat_det = mat_det, long = long)
}

#' 导出重点 LR 对的「表达潜能」统计
#'
#' 与 CellChat 概率不同，这一路不依赖 prob —— 即使 prob 因数据稀疏恒为 0，
#' 也能量化「哪些细胞类型具备发送 / 接收 LTC4 信号的表达基础」。
#'
#' 产出（写到该疾病组的 csv/）：
#'   highlight_potential_<LR>_matrix.csv        发送者 × 接收者 潜能矩阵
#'   highlight_potential_<LR>_detect_matrix.csv 同上（用检出率算，抗稀疏）
#'   highlight_potential_<LR>_long.csv          长表（含分组注释）
#'   highlight_potential_gene_scores.csv        每个配体/受体基因的平均表达与检出率
export_highlight_potential <- function(cfg, cellchat, CSV) {
  hl <- if (is.null(cfg$highlight_lr)) character(0) else as.character(cfg$highlight_lr)
  hl <- hl[!is.na(hl) & hl != ""]
  if (length(hl) == 0) return(invisible(NULL))

  lv <- levels(cellchat@idents)
  focus <- cfg$focus_groups
  gmap <- infer_groups_by_map(lv, cfg$celltype_map, exclude = cfg$exclude, focus = focus)
  grp_of <- setNames(gmap$group, gmap$celltype)
  ds <- cellchat@data.signaling

  gene_scores <- NULL
  for (p in hl) {
    g <- get_lr_genes(cellchat, p)
    if (is.null(g)) { cat("    [potential] 取不到基因定义: ", p, "\n", sep = ""); next }
    lp <- lr_potential(cellchat, g$ligand, g$receptor)
    if (is.null(lp)) { cat("    [potential] 基因不在 data.signaling: ", p, "\n", sep = ""); next }

    nm <- safe_name(p)
    write.csv(lp$mat_mean, file.path(CSV, paste0("highlight_potential_", nm, "_matrix.csv")))
    write.csv(lp$mat_det,  file.path(CSV, paste0("highlight_potential_", nm, "_detect_matrix.csv")))

    lo <- lp$long
    lo$sender_group   <- as.character(grp_of[lo$sender])
    lo$receiver_group <- as.character(grp_of[lo$receiver])
    lo <- lo[, c("sender", "sender_group", "receiver", "receiver_group",
                 "ligand_score", "receptor_score",
                 "sender_detect", "receiver_detect",
                 "potential_mean", "potential_detect")]
    write.csv(lo, file.path(CSV, paste0("highlight_potential_", nm, "_long.csv")),
              row.names = FALSE)

    gd <- function(gs, role) data.frame(
      interaction_name = p, role = role, gene = gs,
      mean_expr  = as.numeric(sapply(gs, function(g2) mean(ds[g2, ], na.rm = TRUE))),
      detect_pct = as.numeric(100 * sapply(gs, function(g2) mean(ds[g2, ] > 0, na.rm = TRUE))),
      stringsAsFactors = FALSE)
    gene_scores <- rbind(gene_scores, gd(lp$lig_genes, "ligand"),
                         gd(lp$rec_genes, "receptor"))

    cat("    [potential] ", p, " | 配体=", paste(lp$lig_genes, collapse = "+"),
        " 受体=", paste(lp$rec_genes, collapse = "+"),
        " | 最强 sender=", names(which.max(lp$L)),
        " 最强 receiver=", names(which.max(lp$R)), "\n", sep = "")
  }

  if (!is.null(gene_scores)) {
    write.csv(gene_scores, file.path(CSV, "highlight_potential_gene_scores.csv"),
              row.names = FALSE)
  }
  invisible(gene_scores)
}


#' 导出「重点 LR 对」的单独统计（本次：LTC4-LTC4S → CYSLTR1 / CYSLTR2）
#'
#' 产出（写到该疾病组的 csv/ 目录）：
#'   highlight_LR_all_pairs.csv     —— 两条 LR 对在全部细胞类型间的记录（含分组注释）
#'   highlight_LR_focus_related.csv —— 只保留与 focus（MAST）有关的
#'   highlight_matrix_<LR>.csv      —— 每条 LR 的 sender × receiver 概率矩阵
#'   highlight_long_<LR>.csv        —— 同上长表（只含 prob > 0）
#'   highlight_pathway_CysLTs_*.csv —— 通路级（CysLTs）矩阵与长表
#'   highlight_LR_summary.csv       —— 每条 LR 的汇总（非零细胞类型对数、总强度、最强发送/接收）
export_highlight_csv <- function(cfg, cellchat, CSV, keep_names = NULL) {
  hl <- if (is.null(cfg$highlight_lr)) character(0) else as.character(cfg$highlight_lr)
  hl <- hl[!is.na(hl) & hl != ""]
  if (length(hl) == 0) return(invisible(NULL))

  lv <- levels(cellchat@idents)
  focus <- cfg$focus_groups
  gmap <- infer_groups_by_map(lv, cfg$celltype_map, exclude = cfg$exclude, focus = focus)
  grp_of <- setNames(gmap$group, gmap$celltype)
  focus_types <- lv[lv %in% gmap$celltype[gmap$group %in% focus]]

  lr <- tryCatch(subsetCommunication(cellchat, slot.name = "net"),
                 error = function(e) NULL)
  if (is.null(lr) || nrow(lr) == 0) {
    cat("    [highlight] LR 表为空，跳过重点 LR 统计\n")
    return(invisible(NULL))
  }
  colnames(lr) <- make.names(colnames(lr))
  if (!"interaction_name" %in% colnames(lr)) {
    cat("    [highlight] LR 表缺少 interaction_name，跳过\n")
    return(invisible(NULL))
  }

  sub <- lr[lr$interaction_name %in% hl, , drop = FALSE]
  if (nrow(sub) == 0) {
    cat("    [highlight] 重点 LR 对在结果中无记录: ", paste(hl, collapse = ", "), "\n", sep = "")
    return(invisible(NULL))
  }

  sub$src_group       <- as.character(grp_of[sub$source])
  sub$dst_group       <- as.character(grp_of[sub$target])
  sub$focus_involved  <- sub$source %in% focus_types | sub$target %in% focus_types
  sub <- sub[order(sub$interaction_name, -sub$prob), ]
  write.csv(sub, file.path(CSV, "highlight_LR_all_pairs.csv"), row.names = FALSE)
  write.csv(sub[sub$focus_involved, ],
            file.path(CSV, "highlight_LR_focus_related.csv"), row.names = FALSE)

  hits <- intersect(hl, unique(sub$interaction_name))

  # ---- 每条 LR：sender × receiver 矩阵 + 长表 ----
  for (p in hits) {
    nm <- safe_name(p)
    d  <- sub[sub$interaction_name == p, ]
    m  <- matrix(0, nrow = length(lv), ncol = length(lv), dimnames = list(lv, lv))
    for (k in seq_len(nrow(d))) {
      if (d$source[k] %in% lv && d$target[k] %in% lv) m[d$source[k], d$target[k]] <- d$prob[k]
    }
    write.csv(m, file.path(CSV, paste0("highlight_matrix_", nm, ".csv")))
    long <- data.frame(interaction = p,
                       sender         = rep(lv, times = length(lv)),
                       receiver       = rep(lv, each = length(lv)),
                       sender_group   = rep(as.character(grp_of[lv]), times = length(lv)),
                       receiver_group = rep(as.character(grp_of[lv]), each = length(lv)),
                       prob           = as.vector(m), stringsAsFactors = FALSE)
    long <- long[long$prob > 0, ]
    long <- long[order(-long$prob), ]
    write.csv(long, file.path(CSV, paste0("highlight_long_", nm, ".csv")), row.names = FALSE)
  }

  # ---- 通路级（CysLTs）----
  netP <- tryCatch(cellchat@netP, error = function(e) NULL)
  if (!is.null(netP) && !is.null(netP$prob) && length(dim(netP$prob)) == 3) {
    tp <- tryCatch(unique(as.character(cellchat@LR$LRsig$pathway_name[
      cellchat@LR$LRsig$interaction_name %in% hl])), error = function(e) character(0))
    tp <- tp[!is.na(tp) & tp %in% netP$pathways]
    for (p in tp) {
      mm <- netP$prob[, , p]
      d <- data.frame(pathway = p,
                      sender         = rep(rownames(mm), times = ncol(mm)),
                      receiver       = rep(colnames(mm), each = nrow(mm)),
                      sender_group   = rep(as.character(grp_of[rownames(mm)]), times = ncol(mm)),
                      receiver_group = rep(as.character(grp_of[colnames(mm)]), each = nrow(mm)),
                      prob           = as.vector(mm), stringsAsFactors = FALSE)
      d <- d[d$prob > 0, ]
      d <- d[order(-d$prob), ]
      write.csv(d, file.path(CSV, paste0("highlight_pathway_", safe_name(p), "_long.csv")),
                row.names = FALSE)
      write.csv(mm, file.path(CSV, paste0("highlight_pathway_", safe_name(p), "_matrix.csv")))
    }
  }

  # ---- 每条 LR 的汇总 ----
  sm <- do.call(rbind, lapply(hits, function(p) {
    d  <- sub[sub$interaction_name == p, ]
    d0 <- d[!is.na(d$prob) & d$prob > 0, ]
    data.frame(
      interaction_name          = p,
      pathway                   = if ("pathway_name" %in% colnames(d)) as.character(d$pathway_name[1]) else NA,
      n_celltype_pairs_total    = nrow(d),
      n_celltype_pairs_nonzero  = nrow(d0),
      total_prob                = sum(d$prob, na.rm = TRUE),
      max_prob                  = if (nrow(d)) max(d$prob, na.rm = TRUE) else 0,
      top_sender                = if (nrow(d0)) as.character(d0$source[which.max(d0$prob)]) else NA,
      top_receiver              = if (nrow(d0)) as.character(d0$target[which.max(d0$prob)]) else NA,
      stringsAsFactors = FALSE)
  }))
  write.csv(sm, file.path(CSV, "highlight_LR_summary.csv"), row.names = FALSE)

  cat("    [highlight] 重点 LR 统计: ", nrow(sub), " 条记录 / ",
      length(hits), " 对 -> ", paste(hits, collapse = ", "), "\n", sep = "")
  invisible(sm)
}

# ============================================================
# 细胞类型排序工具（绘图用：同大类相邻，同类成块）
# ============================================================

#' 将细胞类型按大类分块排序：同大类相邻、块内按细胞数降序；
#' 大类顺序由 group_order 决定（focus 大类默认最前）。
order_by_group_levels <- function(cts, grp_of, tab, group_order = NULL, focus = NULL) {
  cts <- intersect(cts, names(grp_of))
  if (length(cts) == 0) return(cts)
  if (is.null(group_order)) {
    group_order <- unique(as.character(grp_of[cts]))
    if (!is.null(focus)) group_order <- c(intersect(focus, group_order), setdiff(group_order, focus))
  }
  extra <- setdiff(unique(as.character(grp_of[cts])), group_order)
  go <- c(group_order, extra)
  res <- c()
  for (g in go) {
    in_g <- cts[as.character(grp_of[cts]) == g]
    if (length(in_g) == 0) next
    ord <- order(-as.integer(tab[in_g]), decreasing = TRUE)
    res <- c(res, in_g[ord])
  }
  res
}

#' 按新的细胞类型顺序重排 CellChat 对象（idents + net 矩阵 + netP），
#' 使 circle / 弦图 / 热图里的细胞类型按大类成块、同亚群相邻。
reorder_cellchat_by_lv <- function(cellchat, lv_new) {
  if (is.null(cellchat@net)) {
    cellchat@idents <- factor(cellchat@idents, levels = lv_new)
    return(cellchat)
  }
  for (sl in names(cellchat@net)) {
    a <- cellchat@net[[sl]]
    if (is.matrix(a) && !is.null(rownames(a)) && all(lv_new %in% rownames(a))) {
      cellchat@net[[sl]] <- a[lv_new, lv_new, drop = FALSE]
    } else if (is.array(a) && length(dim(a)) == 3 &&
               !is.null(dimnames(a)) && !is.null(dimnames(a)[[1]]) &&
               all(lv_new %in% dimnames(a)[[1]])) {
      cellchat@net[[sl]] <- a[lv_new, lv_new, , drop = FALSE]
    }
  }
  if (!is.null(cellchat@netP) && !is.null(cellchat@netP$prob) &&
      length(dim(cellchat@netP$prob)) == 3 &&
      !is.null(dimnames(cellchat@netP$prob)) && !is.null(dimnames(cellchat@netP$prob)[[1]]) &&
      all(lv_new %in% dimnames(cellchat@netP$prob)[[1]])) {
    cellchat@netP$prob <- cellchat@netP$prob[lv_new, lv_new, , drop = FALSE]
  }
  cellchat@idents <- factor(cellchat@idents, levels = lv_new)
  cellchat
}
