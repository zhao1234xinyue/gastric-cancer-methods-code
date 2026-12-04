# ============================================================
# R/03_report.R —— CellChat 流水线 HTML 汇总报告生成模块
#
# 零外部依赖：仅使用 base R（paste0 / read.csv / sprintf 等）。
# 自包含单文件：CSS 全部内联，无 CDN。中文报告，UTF-8。
#
# 用法：
#   source("R/03_report.R")
#   cfg <- list(out_dir = "/path/to/out_dir", top_n_report = 15)
#   run_report(cfg)
#
# 约定（由分析模块产出，本模块只负责读取）：
#   out_dir/summary/all_groups_focus_to_others.csv
#   out_dir/summary/all_groups_topLR.csv
#   out_dir/summary/all_groups_pathway.csv
#   out_dir/summary/all_groups_celltype_meta.csv
#   out_dir/<Group>/plots/*.png      （<Group> = safe_name(疾病组名)）
#   out_dir/<Group>/csv/*.csv
#
# 本模块还会把报告用到的数据再导出到 out_dir/report_tables/。
# ============================================================

# ---- 文件名安全化（与 utils.R 完全一致）----
.rpt_safe_name <- function(x) gsub("[^A-Za-z0-9]", "_", x)

# ---- HTML 转义 ----
.rpt_esc <- function(s) {
  if (is.null(s)) return("")
  s <- as.character(s)
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  s <- gsub(">", "&gt;", s, fixed = TRUE)
  s <- gsub("\"", "&quot;", s, fixed = TRUE)
  s
}

# ---- 安全读 CSV（缺失/空/报错都返回 NULL）----
.rpt_read_csv <- function(p) {
  if (is.null(p) || !file.exists(p)) return(NULL)
  d <- tryCatch(read.csv(p, stringsAsFactors = FALSE, check.names = FALSE),
                error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

# ---- 安全取列（列不存在返回默认值向量）----
.rpt_col <- function(d, name, default = NA) {
  if (is.null(d) || !(name %in% names(d))) {
    if (is.na(default)) rep(NA_character_, nrow(d)) else rep(default, nrow(d))
  } else {
    d[[name]]
  }
}

# ---- 数值格式化（NA -> 空串）----
.rpt_fmt_num <- function(v, digits = 4) {
  if (is.na(v)) return("")
  sprintf(paste0("%.", digits, "g"), v)
}

# ---- 通讯强度 -> 浅红渐变背景 ----
.rpt_bg <- function(v, vmax) {
  if (is.na(v) || is.na(vmax) || vmax <= 0) return("")
  t <- pmax(0, pmin(1, v / vmax))
  r <- round(255 - t * (255 - 197))
  g <- round(255 - t * (255 - 90))
  b <- round(255 - t * (255 - 90))
  sprintf("background-color:rgb(%d,%d,%d)", r, g, b)
}

# ---- 提示/缺失条 ----
.rpt_notice <- function(msg, kind = "info") {
  cls <- if (kind == "warn") "notice warn" else "notice"
  paste0('<div class="', cls, '">', .rpt_esc(msg), '</div>')
}

# ---- 细胞大类色块图例 ----
.rpt_legend <- function(meta) {
  if (is.null(meta)) return("")
  cols <- unique(meta[, c("group", "color")])
  # 按大类聚合（取第一个颜色）
  seen <- list()
  parts <- c('<div class="legend">')
  for (i in seq_len(nrow(cols))) {
    g <- cols$group[i]; c <- cols$color[i]
    if (g %in% names(seen)) next
    seen[[g]] <- TRUE
    parts <- c(parts, paste0('<span class="leg-item"><span class="sw" style="background:',
                             .rpt_esc(c), '"></span>', .rpt_esc(g), '</span>'))
  }
  parts <- c(parts, '</div>')
  paste0(parts, collapse = "")
}

# ---- 概览卡片 ----
.rpt_cards <- function(items) {
  # items: 命名向量 name -> value
  parts <- c('<div class="cards">')
  for (nm in names(items)) {
    parts <- c(parts, paste0('<div class="card"><div class="card-v">',
                             .rpt_esc(items[[nm]]), '</div><div class="card-k">',
                             .rpt_esc(nm), '</div></div>'))
  }
  parts <- c(parts, '</div>')
  paste0(parts, collapse = "")
}

# ---- 跨疾病组通讯强度矩阵（行=对方细胞类型，列=疾病组）----
# 返回 list(html, data)：data 为长表（用于导出 CSV）
.rpt_strength_matrix <- function(f2o, subtype, direction, dgs_all, top_n = NULL) {
  if (is.null(f2o) || nrow(f2o) == 0) return(NULL)
  sub <- f2o[f2o$focus == subtype, ]
  if (nrow(sub) == 0) return(NULL)

  val_col <- if (direction == "outgoing") "out_strength" else "in_strength"
  cnt_col <- if (direction == "outgoing") "out_count"    else "in_count"

  targets <- sort(unique(sub$target))
  if (length(targets) == 0) return(NULL)
  dgs <- sort(intersect(unique(sub$DiseaseGroup), dgs_all))
  if (length(dgs) == 0) dgs <- sort(unique(sub$DiseaseGroup))

  mat  <- matrix(NA_real_, nrow = length(targets), ncol = length(dgs),
                 dimnames = list(targets, dgs))
  cnt  <- matrix(NA_real_, nrow = length(targets), ncol = length(dgs),
                 dimnames = list(targets, dgs))

  for (i in seq_along(targets)) {
    for (j in seq_along(dgs)) {
      idx <- which(sub$target == targets[i] & sub$DiseaseGroup == dgs[j])
      if (length(idx) > 0) {
        mat[i, j]  <- sub[[val_col]][idx[1]]
        cnt[i, j]  <- sub[[cnt_col]][idx[1]]
      }
    }
  }

  # 行按总强度降序
  tot <- apply(mat, 1, function(r) sum(r, na.rm = TRUE))
  targets <- targets[order(-tot)]
  mat <- mat[targets, , drop = FALSE]
  cnt <- cnt[targets, , drop = FALSE]

  vmax <- max(mat, na.rm = TRUE)
  if (is.infinite(vmax) || is.na(vmax)) vmax <- 0
  row_max <- apply(mat, 1, function(r) if (all(is.na(r))) NA else which.max(r))
  col_max <- apply(mat, 2, function(c) if (all(is.na(c))) NA else which.max(c))

  # 导出长表
  long <- data.frame(
    MAST_subtype = subtype,
    direction    = direction,
    target       = rep(targets, each = ncol(mat)),
    DiseaseGroup = rep(colnames(mat), times = nrow(mat)),
    strength     = as.vector(mat),
    count        = as.vector(cnt),
    stringsAsFactors = FALSE
  )
  long <- long[!is.na(long$strength), ]
  if (!is.null(top_n) && nrow(long) > top_n) {
    long <- long[order(-long$strength, na.last = TRUE), ][seq_len(top_n), ]
  }

  # 渲染 HTML
  html <- c('<div class="tbl-wrap"><table class="mat"><thead><tr><th class="rowhead">对方细胞类型',
            ' \\ 疾病组</th>')
  for (dg in dgs) html <- c(html, paste0('<th>', .rpt_esc(dg), '</th>'))
  html <- c(html, '</tr></thead><tbody>')
  for (i in seq_along(targets)) {
    html <- c(html, paste0('<tr><th class="rowhead">', .rpt_esc(targets[i]), '</th>'))
    for (j in seq_along(dgs)) {
      v <- mat[i, j]
      if (is.na(v)) { html <- c(html, '<td class="na">·</td>'); next }
      cls <- "num"
      if ((!is.na(row_max[i]) && j == row_max[i]) ||
          (!is.na(col_max[j]) && i == col_max[j])) cls <- paste0(cls, " cell-max")
      bg <- .rpt_bg(v, vmax)
      html <- c(html, sprintf('<td class="%s" style="%s">%s</td>',
                              cls, bg, .rpt_fmt_num(v)))
    }
    html <- c(html, '</tr>')
  }
  html <- c(html, '</tbody></table></div>')

  list(html = paste0(html, collapse = ""), data = long)
}

# ---- Top 配体-受体对表格（按疾病组拆分，取 top N）----
.rpt_top_lr_table <- function(topLR, subtype, direction, dgs_all, top_n) {
  if (is.null(topLR) || nrow(topLR) == 0) return(NULL)
  if (direction == "outgoing") {
    sub <- topLR[topLR$direction == "outgoing" & topLR$source == subtype, ]
    other_col <- "target"; other_label <- "对方(接收)"
  } else {
    sub <- topLR[topLR$direction == "incoming" & topLR$target == subtype, ]
    other_col <- "source"; other_label <- "对方(发出)"
  }
  if (nrow(sub) == 0) return(NULL)

  res <- data.frame(stringsAsFactors = FALSE)
  for (g in sort(unique(sub$DiseaseGroup))) {
    sg <- sub[sub$DiseaseGroup == g, ]
    sg <- sg[order(-sg$prob, na.last = TRUE), ]
    sg <- head(sg, top_n)
    sg$rank <- seq_len(nrow(sg))
    res <- rbind(res, sg)
  }
  if (nrow(res) == 0) return(NULL)

  html <- c('<div class="tbl-wrap"><table class="lr"><thead><tr>',
            '<th>#</th><th>疾病组</th><th>', other_label, '</th>',
            '<th>配体 (ligand)</th><th>受体 (receptor)</th>',
            '<th>通路</th><th>prob</th><th>pval</th></tr></thead><tbody>')
  for (k in seq_len(nrow(res))) {
    r <- res[k, ]
    other <- if (other_col %in% names(r)) as.character(r[[other_col]]) else ""
    ligand <- if ("ligand" %in% names(r)) as.character(r$ligand) else ""
    receptor <- if ("receptor" %in% names(r)) as.character(r$receptor) else ""
    pw <- if ("pathway_name" %in% names(r)) as.character(r$pathway_name) else ""
    html <- c(html, paste0('<tr><td class="rk">', r$rank, '</td>',
                           '<td>', .rpt_esc(r$DiseaseGroup), '</td>',
                           '<td>', .rpt_esc(other), '</td>',
                           '<td><b>', .rpt_esc(ligand), '</b></td>',
                           '<td><b>', .rpt_esc(receptor), '</b></td>',
                           '<td>', .rpt_esc(pw), '</td>',
                           '<td>', .rpt_fmt_num(r$prob), '</td>',
                           '<td>', .rpt_fmt_num(r$pval), '</td></tr>'))
  }
  html <- c(html, '</tbody></table></div>')
  list(html = paste0(html, collapse = ""), data = res)
}

# ---- 某 MAST 亚型相关的 Top 通路（按 disease group 拆分）----
.rpt_subtype_pathways <- function(pathway, subtype, dgs_all, top_n) {
  if (is.null(pathway) || nrow(pathway) == 0) return(NULL)
  sub <- pathway[pathway$sender == subtype | pathway$receiver == subtype, ]
  if (nrow(sub) == 0) return(NULL)
  res <- data.frame(stringsAsFactors = FALSE)
  for (g in sort(unique(sub$DiseaseGroup))) {
    sg <- sub[sub$DiseaseGroup == g, ]
    sg <- sg[order(-sg$prob, na.last = TRUE), ]
    sg <- head(sg, top_n)
    sg$rank <- seq_len(nrow(sg))
    res <- rbind(res, sg)
  }
  if (nrow(res) == 0) return(NULL)

  html <- c('<div class="tbl-wrap"><table class="pw"><thead><tr>',
            '<th>#</th><th>疾病组</th><th>通路</th>',
            '<th>发送者</th><th>接收者</th><th>prob</th></tr></thead><tbody>')
  for (k in seq_len(nrow(res))) {
    r <- res[k, ]
    html <- c(html, paste0('<tr><td class="rk">', r$rank, '</td>',
                           '<td>', .rpt_esc(r$DiseaseGroup), '</td>',
                           '<td><b>', .rpt_esc(r$pathway), '</b></td>',
                           '<td>', .rpt_esc(r$sender), '</td>',
                           '<td>', .rpt_esc(r$receiver), '</td>',
                           '<td>', .rpt_fmt_num(r$prob), '</td></tr>'))
  }
  html <- c(html, '</tbody></table></div>')
  list(html = paste0(html, collapse = ""), data = res)
}

# ---- 各疾病组 Top 通路总览 ----
.rpt_group_pathways <- function(pathway, dgs_all, top_n) {
  if (is.null(pathway) || nrow(pathway) == 0) return(NULL)
  res <- data.frame(stringsAsFactors = FALSE)
  for (g in sort(unique(pathway$DiseaseGroup))) {
    sg <- pathway[pathway$DiseaseGroup == g, ]
    sg <- sg[order(-sg$prob, na.last = TRUE), ]
    sg <- head(sg, top_n)
    sg$rank <- seq_len(nrow(sg))
    res <- rbind(res, sg)
  }
  if (nrow(res) == 0) return(NULL)
  html <- c('<div class="tbl-wrap"><table class="pw"><thead><tr>',
            '<th>#</th><th>疾病组</th><th>通路</th>',
            '<th>发送者</th><th>接收者</th><th>prob</th></tr></thead><tbody>')
  for (k in seq_len(nrow(res))) {
    r <- res[k, ]
    html <- c(html, paste0('<tr><td class="rk">', r$rank, '</td>',
                           '<td>', .rpt_esc(r$DiseaseGroup), '</td>',
                           '<td><b>', .rpt_esc(r$pathway), '</b></td>',
                           '<td>', .rpt_esc(r$sender), '</td>',
                           '<td>', .rpt_esc(r$receiver), '</td>',
                           '<td>', .rpt_fmt_num(r$prob), '</td></tr>'))
  }
  html <- c(html, '</tbody></table></div>')
  list(html = paste0(html, collapse = ""), data = res)
}

# ---- 重点受配体通路（LTC4 / CysLTs）专节 ----
.rpt_highlight_section <- function(cfg, out_dir, dgs_all, top_n = 20) {
  hl <- if (is.null(cfg$highlight_lr)) character(0) else as.character(cfg$highlight_lr)
  hl <- hl[!is.na(hl) & hl != ""]
  label <- if (is.null(cfg$highlight_label)) "重点受配体对" else cfg$highlight_label

  parts <- c(paste0('<p class="meta-line">本节针对 <b>', .rpt_esc(label),
                    '</b> 做专门统计。<br>',
                    '这两条属于「非蛋白（代谢物）信号」：配体 LTC4 本身不是基因，',
                    '由 <code>LTC4S</code> 等合成酶产生，CellChat 通过 ',
                    '<code>ligand.symbol</code>（ALOX5AP / LTC4S / ALOX5）的表达来代理其信号。<br>',
                    '由于整体信号很弱，它们默认会在 <code>filterCommunication()</code> ',
                    '阶段被剔除、从而在任何 top-N 通路图里都看不到；',
                    '本流程已通过 <b>force-keep</b> 强制保留。</p>'))

  p <- file.path(out_dir, "summary", "all_groups_highlight_LR.csv")
  d <- tryCatch(.rpt_read_csv(p), error = function(e) NULL)
  if (!is.null(d) && length(hl) > 0 && "interaction_name" %in% names(d))
    d <- d[d$interaction_name %in% hl, , drop = FALSE]
  if (!is.null(d) && "prob" %in% names(d))
    d <- d[!is.na(d$prob) & d$prob > 0, , drop = FALSE]
  if (is.null(d) || nrow(d) == 0) {
    parts <- c(parts, .rpt_notice(paste0(
      "CellChat 通信概率表中没有这两条 LR 对的显著记录 —— 本数据非常稀疏，",
      "CYSLTR1/2 仅约 3.5% 的细胞检出、LTC4S 约 1.2%，",
      "CellChat 算出的通信概率恒为 0（并非被过滤）。",
      "下面改用「表达潜能」（配体表达 × 受体表达）来刻画哪些细胞类型之间具备互作基础。"), "warn"))
    d <- NULL
  }

  ias <- if (length(hl) > 0) hl else character(0)
  dgs <- dgs_all

  # ---- ① 基于 CellChat 概率的总体情况（若概率全为 0 则跳过）----
  if (!is.null(d)) {
  parts <- c(parts, '<h3>① 每条受配体对在各疾病组的总体情况（CellChat 概率）</h3>')
  sm <- do.call(rbind, lapply(ias, function(ia) {
    do.call(rbind, lapply(dgs, function(g) {
      x  <- d[d$interaction_name == ia & d$DiseaseGroup == g, , drop = FALSE]
      x0 <- x[!is.na(x$prob) & x$prob > 0, , drop = FALSE]
      data.frame(interaction_name = ia, DiseaseGroup = g,
                 n_pairs_total   = nrow(x),
                 n_pairs_nonzero = nrow(x0),
                 total_prob      = if (nrow(x)) sum(x$prob, na.rm = TRUE) else 0,
                 max_prob        = if (nrow(x)) max(x$prob, na.rm = TRUE) else 0,
                 top_pair        = if (nrow(x0))
                   paste0(x0$source[which.max(x0$prob)], " → ",
                          x0$target[which.max(x0$prob)]) else "—",
                 stringsAsFactors = FALSE)
    }))
  }))
  parts <- c(parts, '<div class="tbl-wrap"><table class="pw"><thead><tr>',
             '<th>受配体对</th><th>疾病组</th><th>细胞类型对总数</th>',
             '<th>非零对数</th><th>总强度</th><th>最大 prob</th>',
             '<th>最强细胞类型对</th></tr></thead><tbody>')
  for (k in seq_len(nrow(sm))) {
    r <- sm[k, ]
    parts <- c(parts, paste0('<tr><td><b>', .rpt_esc(r$interaction_name), '</b></td>',
                             '<td>', .rpt_esc(r$DiseaseGroup), '</td>',
                             '<td>', r$n_pairs_total, '</td>',
                             '<td>', r$n_pairs_nonzero, '</td>',
                             '<td>', .rpt_fmt_num(r$total_prob), '</td>',
                             '<td>', .rpt_fmt_num(r$max_prob), '</td>',
                             '<td>', .rpt_esc(r$top_pair), '</td></tr>'))
  }
  parts <- c(parts, '</tbody></table></div>')

  # ---- ② 具体是哪些细胞类型之间存在互作 ----
  parts <- c(parts, paste0('<h3>② 哪些细胞类型之间存在互作（每组 Top ', top_n, '）</h3>'))
  res <- data.frame(stringsAsFactors = FALSE)
  for (ia in ias) {
    for (g in dgs) {
      x <- d[d$interaction_name == ia & d$DiseaseGroup == g &
               !is.na(d$prob) & d$prob > 0, , drop = FALSE]
      if (nrow(x) == 0) next
      x <- x[order(-x$prob), , drop = FALSE]
      x <- head(x, top_n)
      x$rank <- seq_len(nrow(x))
      res <- rbind(res, x)
    }
  }
  if (nrow(res) == 0) {
    parts <- c(parts, .rpt_notice(
      "这两条 LR 对在所有疾病组中的 prob 均为 0（未检出显著互作）。", "warn"))
  } else {
    parts <- c(parts, '<div class="tbl-wrap"><table class="pw"><thead><tr>',
               '<th>#</th><th>受配体对</th><th>通路</th><th>疾病组</th>',
               '<th>发送者</th><th>接收者</th><th>prob</th><th>pval</th>',
               '</tr></thead><tbody>')
    for (k in seq_len(nrow(res))) {
      r <- res[k, ]
      parts <- c(parts, paste0('<tr><td class="rk">', r$rank, '</td>',
                               '<td><b>', .rpt_esc(as.character(r$interaction_name)), '</b></td>',
                               '<td>', .rpt_esc(as.character(r$pathway_name)), '</td>',
                               '<td>', .rpt_esc(as.character(r$DiseaseGroup)), '</td>',
                               '<td>', .rpt_esc(as.character(r$source)), '</td>',
                               '<td>', .rpt_esc(as.character(r$target)), '</td>',
                               '<td>', .rpt_fmt_num(r$prob), '</td>',
                               '<td>', .rpt_fmt_num(r$pval), '</td></tr>'))
    }
    parts <- c(parts, '</tbody></table></div>')
  }
  }

  # ---- ② 表达潜能：哪些细胞类型之间存在互作基础 ----
  parts <- c(parts, paste0('<h3>② 表达潜能：哪些细胞类型之间存在互作基础（每组 Top ',
                           top_n, '）</h3>'))
  parts <- c(parts, paste0('<p class="meta-line">潜能 = 发送者配体表达 × 接收者受体表达；',
                           '配体取 CellChat 对该代谢物指定的合成酶基因 ',
                           '<code>ALOX5AP / LTC4S / ALOX5</code> 的平均表达。</p>'))
  pot <- NULL
  for (g in dgs_all) {
    for (ia in ias) {
      f <- file.path(out_dir, .rpt_safe_name(g), "csv",
                     paste0("highlight_potential_", .rpt_safe_name(ia), "_long.csv"))
      if (!file.exists(f)) next
      d2 <- tryCatch(.rpt_read_csv(f), error = function(e) NULL)
      if (is.null(d2) || nrow(d2) == 0) next
      d2$DiseaseGroup     <- g
      d2$interaction_name <- ia
      pot <- rbind(pot, d2)
    }
  }
  pres <- NULL
  if (is.null(pot) || nrow(pot) == 0) {
    parts <- c(parts, .rpt_notice(
      "未找到表达潜能表（highlight_potential_*_long.csv）。", "warn"))
  } else {
    pot <- pot[!is.na(pot$potential_mean) & pot$potential_mean > 0, , drop = FALSE]
    if (nrow(pot) == 0) {
      parts <- c(parts, .rpt_notice(
        "表达潜能全部为 0（配体或受体在所有细胞类型中均未检出）。", "warn"))
    } else {
      pres <- data.frame(stringsAsFactors = FALSE)
      for (ia in ias) {
        for (g in dgs_all) {
          x <- pot[pot$interaction_name == ia & pot$DiseaseGroup == g, , drop = FALSE]
          if (nrow(x) == 0) next
          x <- x[order(-x$potential_mean), , drop = FALSE]
          x <- head(x, top_n)
          x$rank <- seq_len(nrow(x))
          pres <- rbind(pres, x)
        }
      }
      parts <- c(parts, '<div class="tbl-wrap"><table class="pw"><thead><tr>',
                 '<th>#</th><th>受配体对</th><th>疾病组</th>',
                 '<th>发送者</th><th>接收者</th>',
                 '<th>配体得分</th><th>受体得分</th><th>潜能</th>',
                 '</tr></thead><tbody>')
      for (k in seq_len(nrow(pres))) {
        r <- pres[k, ]
        parts <- c(parts, paste0('<tr><td class="rk">', r$rank, '</td>',
                                 '<td><b>', .rpt_esc(as.character(r$interaction_name)), '</b></td>',
                                 '<td>', .rpt_esc(as.character(r$DiseaseGroup)), '</td>',
                                 '<td>', .rpt_esc(as.character(r$sender)), '</td>',
                                 '<td>', .rpt_esc(as.character(r$receiver)), '</td>',
                                 '<td>', .rpt_fmt_num(r$ligand_score), '</td>',
                                 '<td>', .rpt_fmt_num(r$receptor_score), '</td>',
                                 '<td>', .rpt_fmt_num(r$potential_mean), '</td></tr>'))
      }
      parts <- c(parts, '</tbody></table></div>')
    }
  }

  # ---- ③ 配体 / 受体基因的表达基础 ----
  gs <- NULL
  for (g in dgs_all) {
    f <- file.path(out_dir, .rpt_safe_name(g), "csv", "highlight_potential_gene_scores.csv")
    if (!file.exists(f)) next
    d3 <- tryCatch(.rpt_read_csv(f), error = function(e) NULL)
    if (is.null(d3) || nrow(d3) == 0) next
    d3$DiseaseGroup <- g
    gs <- rbind(gs, d3)
  }
  if (!is.null(gs) && nrow(gs) > 0) {
    parts <- c(parts, '<h3>③ 配体 / 受体基因的表达基础</h3>',
               '<div class="tbl-wrap"><table class="pw"><thead><tr>',
               '<th>受配体对</th><th>角色</th><th>基因</th><th>疾病组</th>',
               '<th>平均表达</th><th>检出率 %</th></tr></thead><tbody>')
    for (k in seq_len(nrow(gs))) {
      r <- gs[k, ]
      parts <- c(parts, paste0('<tr><td>', .rpt_esc(as.character(r$interaction_name)), '</td>',
                               '<td>', .rpt_esc(as.character(r$role)), '</td>',
                               '<td><b>', .rpt_esc(as.character(r$gene)), '</b></td>',
                               '<td>', .rpt_esc(as.character(r$DiseaseGroup)), '</td>',
                               '<td>', .rpt_fmt_num(r$mean_expr), '</td>',
                               '<td>', .rpt_fmt_num(r$detect_pct, 2), '</td></tr>'))
    }
    parts <- c(parts, '</tbody></table></div>')
  }

  # ---- ④ 相关图片 ----
  parts <- c(parts, '<h3>④ 相关图片</h3>')
  imgs <- c('<div class="gallery">')
  n_img <- 0
  for (g in dgs_all) {
    pdir <- file.path(out_dir, .rpt_safe_name(g), "plots")
    if (!dir.exists(pdir)) next
    fs <- list.files(pdir, pattern = "(highlight|CysLT).*\\.png$", ignore.case = TRUE)
    if (length(fs) == 0) next
    fs <- fs[order(fs)]
    imgs <- c(imgs, paste0('<h4 class="grp">', .rpt_esc(g),
                           ' <span class="cnt">(', length(fs), ' 张)</span></h4>'))
    for (f in fs) {
      rel <- paste0(.rpt_safe_name(g), "/plots/", f)
      imgs <- c(imgs, paste0('<figure><img loading="lazy" src="', .rpt_esc(rel),
                             '" alt="', .rpt_esc(f), '">',
                             '<figcaption>', .rpt_esc(f), '</figcaption></figure>'))
      n_img <- n_img + 1
    }
  }
  imgs <- c(imgs, '</div>')
  if (n_img == 0) {
    parts <- c(parts, .rpt_notice("未找到 highlight / CysLT 相关图片。", "warn"))
  } else {
    parts <- c(parts, imgs)
  }

  dat <- NULL
  if (!is.null(pres) && nrow(pres) > 0) {
    dat <- pres
  } else if (exists("sm", inherits = FALSE) && !is.null(sm) && nrow(sm) > 0) {
    dat <- sm
  }
  list(html = paste0(parts, collapse = ""), data = dat)
}

# ---- 图片画廊：按疾病组 + 文件名前缀分组 ----
.rpt_image_prefix_meta <- function() {
  list(
    net_circle_   = "网络图（圆形 / circle）：展示细胞类型或通路之间的通讯连接关系。",
    net_hierarchy_ = "层级网络图（hierarchy）：以 MAST 为中心、其它细胞类型按层级排布的通讯结构。",
    net_chord_    = "弦图（chord）：双向展示细胞类型两两之间的通讯强度。",
    bubble_       = "气泡图（bubble）：配体-受体对的通信概率（气泡越大概率越高）。",
    heatmap_      = "热图（heatmap）：发送者-接收者通讯强度矩阵 / signaling role 散点。",
    dot_pattern_  = "通信模式图（dot pattern）：识别出的若干通信模式及其成员。",
    other_        = "其它图片"
  )
}

.rpt_classify_prefix <- function(fname, meta) {
  for (p in names(meta)) {
    if (p == "other_") next
    if (substr(fname, 1, nchar(p)) == p) return(p)
  }
  "other_"
}

.rpt_gallery <- function(out_dir, dgs_all) {
  dirs <- tryCatch(list.dirs(out_dir, recursive = FALSE), error = function(e) character(0))
  grp_dirs <- c()
  for (d in dirs) {
    if (basename(d) %in% c("summary", "report_tables")) next
    if (file.exists(file.path(d, "plots"))) grp_dirs <- c(grp_dirs, d)
  }
  if (length(grp_dirs) == 0) {
    return(.rpt_notice("未找到任何疾病组的 plots/ 目录，图片画廊为空。", "warn"))
  }

  # 疾病组原始名（通过 safe_name 反查）
  name_map <- setNames(dgs_all, .rpt_safe_name(dgs_all))
  meta <- .rpt_image_prefix_meta()

  parts <- c('<div class="gallery">')
  # 已知疾病组中 plots 目录缺失的，给出提示
  for (dg in dgs_all) {
    pd <- file.path(out_dir, .rpt_safe_name(dg), "plots")
    if (!file.exists(pd)) {
      parts <- c(parts, .rpt_notice(paste0("疾病组 “", dg,
                       "” 的 plots/ 目录缺失，图片画廊中跳过。"), "warn"))
    }
  }
  for (gd in grp_dirs) {
    plots <- list.files(file.path(gd, "plots"), pattern = "\\.png$",
                        ignore.case = TRUE)
    plots <- plots[order(plots)]
    disp <- basename(gd)
    if (disp %in% names(name_map)) disp <- name_map[[disp]]
    if (length(plots) == 0) {
      parts <- c(parts, paste0('<h4 class="grp">', .rpt_esc(disp),
                               '</h4>', .rpt_notice("该组 plots/ 下没有 PNG 图片。", "warn")))
      next
    }
    parts <- c(parts, paste0('<h4 class="grp">', .rpt_esc(disp),
                             ' <span class="cnt">(', length(plots), ' 张)</span></h4>'))

    # 按前缀分组
    by_prefix <- list()
    for (f in plots) {
      p <- .rpt_classify_prefix(f, meta)
      by_prefix[[p]] <- c(by_prefix[[p]], f)
    }
    for (p in names(meta)) {
      if (is.null(by_prefix[[p]])) next
      files <- by_prefix[[p]]
      parts <- c(parts, paste0('<div class="pgroup"><div class="ptitle">',
                               .rpt_esc(meta[[p]]), ' <span class="cnt">(',
                               length(files), ')</span></div>'))
      for (f in files) {
        rel <- paste0(basename(gd), "/plots/", f)
        parts <- c(parts, paste0('<figure><img loading="lazy" src="',
                                 .rpt_esc(rel), '" alt="', .rpt_esc(f), '">',
                                 '<figcaption>', .rpt_esc(f), '</figcaption></figure>'))
      }
      parts <- c(parts, '</div>')
    }
  }
  parts <- c(parts, '</div>')
  paste0(parts, collapse = "")
}

# ---- CSV 索引区 ----
.rpt_csv_index <- function(out_dir, dgs_all) {
  parts <- c('<div class="csvidx">')
  # summary 下
  sum_dir <- file.path(out_dir, "summary")
  if (file.exists(sum_dir)) {
    cs <- list.files(sum_dir, pattern = "\\.csv$", ignore.case = TRUE)
    cs <- cs[order(cs)]
    if (length(cs) > 0) {
      parts <- c(parts, '<h4>汇总 CSV（summary/）</h4><ul class="csvlist">')
      for (f in cs) {
        parts <- c(parts, paste0('<li><a href="summary/', .rpt_esc(f), '">summary/',
                                 .rpt_esc(f), '</a></li>'))
      }
      parts <- c(parts, '</ul>')
    }
  }
  # 各疾病组 csv/
  name_map <- setNames(dgs_all, .rpt_safe_name(dgs_all))
  for (dg in dgs_all) {
    sd <- file.path(out_dir, .rpt_safe_name(dg), "csv")
    if (!file.exists(sd)) next
    cs <- list.files(sd, pattern = "\\.csv$", ignore.case = TRUE)
    cs <- cs[order(cs)]
    if (length(cs) == 0) next
    disp <- dg
    parts <- c(parts, paste0('<h4>', .rpt_esc(disp), ' 组 CSV</h4><ul class="csvlist">'))
    for (f in cs) {
      rel <- paste0(.rpt_safe_name(dg), "/csv/", f)
      parts <- c(parts, paste0('<li><a href="', .rpt_esc(rel), '">',
                               .rpt_esc(rel), '</a></li>'))
    }
    parts <- c(parts, '</ul>')
  }
  parts <- c(parts, '</div>')
  paste0(parts, collapse = "")
}

# ============================================================
# 主函数
# ============================================================
run_report <- function(cfg) {
  out_dir <- cfg$out_dir
  stopifnot("cfg$out_dir 必须提供" = !is.null(out_dir) && nzchar(out_dir))
  top_n_report <- if (is.null(cfg$top_n_report)) 15L else as.integer(cfg$top_n_report)
  top_n_pathway <- if (is.null(cfg$top_n_pathway)) 10L else as.integer(cfg$top_n_pathway)

  ensure_dir <- function(...) {
    p <- do.call(file.path, as.list(c(...)))
    dir.create(p, showWarnings = FALSE, recursive = TRUE)
    p
  }
  ensure_dir(out_dir, "report_tables")

  # ---------- 读取汇总 CSV ----------
  summary_dir <- file.path(out_dir, "summary")
  f2o_path  <- file.path(summary_dir, "all_groups_focus_to_others.csv")
  topLR_path <- file.path(summary_dir, "all_groups_topLR.csv")
  pw_path   <- file.path(summary_dir, "all_groups_pathway.csv")
  meta_path <- file.path(summary_dir, "all_groups_celltype_meta.csv")

  f2o   <- tryCatch(.rpt_read_csv(f2o_path),
                   error = function(e) NULL)
  topLR <- tryCatch(.rpt_read_csv(topLR_path),
                   error = function(e) NULL)
  pathway <- tryCatch(.rpt_read_csv(pw_path),
                      error = function(e) NULL)
  meta  <- tryCatch(.rpt_read_csv(meta_path),
                    error = function(e) NULL)

  missing_notes <- c()
  if (is.null(f2o))   missing_notes <- c(missing_notes,
                            "未找到 summary/all_groups_focus_to_others.csv，跨疾病组强度表将缺失。")
  if (is.null(topLR)) missing_notes <- c(missing_notes,
                            "未找到 summary/all_groups_topLR.csv，Top 配体-受体对将缺失。")
  if (is.null(pathway)) missing_notes <- c(missing_notes,
                            "未找到 summary/all_groups_pathway.csv，Top 通路将缺失。")
  if (is.null(meta)) missing_notes <- c(missing_notes,
                            "未找到 summary/all_groups_celltype_meta.csv，概览/图例信息将缺失。")

  # ---------- 派生基本信息 ----------
  dgs_all <- character(0)
  if (!is.null(meta)) dgs_all <- unique(meta$DiseaseGroup)
  if (length(dgs_all) == 0 && !is.null(f2o)) dgs_all <- unique(f2o$DiseaseGroup)
  if (length(dgs_all) == 0 && !is.null(topLR)) dgs_all <- unique(topLR$DiseaseGroup)

  mast_subtypes <- character(0)
  if (!is.null(meta)) {
    m <- meta[meta$group == "MAST", ]
    if (nrow(m) > 0) mast_subtypes <- unique(m$celltype)
  }
  if (length(mast_subtypes) == 0 && !is.null(f2o)) {
    mast_subtypes <- unique(f2o$focus)
  }

  n_celltypes <- if (!is.null(meta)) length(unique(meta$celltype)) else NA
  total_cells <- if (!is.null(meta) && "n_cells" %in% names(meta))
    sum(meta$n_cells, na.rm = TRUE) else NA
  seu_path <- if (!is.null(cfg$seu_file) && nzchar(cfg$seu_file))
    cfg$seu_file else "(未在 cfg 中提供 / 见配置文件)"
  gen_time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  # ---------- 累积 HTML 片段 ----------
  body <- c()

  # 标题 + 概览
  body <- c(body, '<h2 id="overview">一、概览</h2>')
  if (length(missing_notes) > 0) {
    for (n in missing_notes) body <- c(body, .rpt_notice(n, "warn"))
  }
  cards <- c(
    "疾病组数"   = as.character(length(dgs_all)),
    "细胞类型数" = if (is.na(n_celltypes)) "—" else as.character(n_celltypes),
    "MAST 亚型数" = as.character(length(mast_subtypes)),
    "总细胞数"   = if (is.na(total_cells)) "—" else format(total_cells, big.mark = ","),
    "Top N"      = as.character(top_n_report)
  )
  body <- c(body, .rpt_cards(cards))
  body <- c(body, paste0('<p class="meta-line">生成时间：<b>', .rpt_esc(gen_time),
                         '</b> ｜ 输入 rds：<code>', .rpt_esc(seu_path), '</code></p>'))
  if (!is.null(meta)) {
    body <- c(body, '<p class="meta-line">细胞大类配色图例：</p>')
    body <- c(body, .rpt_legend(meta))
  }

  # 目录
  toc <- c('<div class="toc"><b>目录</b><ul>',
           '<li><a href="#overview">一、概览</a></li>')
  for (st in mast_subtypes) {
    toc <- c(toc, paste0('<li><a href="#', .rpt_safe_name(st), '">',
                         .rpt_esc(st), ' 亚型详情</a></li>'))
  }
  toc <- c(toc, '<li><a href="#highlight">LTC4 / CysLTs 受配体通路（重点）</a></li>',
           '<li><a href="#pathways">各疾病组 Top 通路</a></li>',
           '<li><a href="#gallery">图片画廊</a></li>',
           '<li><a href="#csvidx">CSV 索引 / 下载</a></li>',
           '</ul></div>')
  body <- c(body, toc)

  # ---------- 每个 MAST 亚型一节 ----------
  partner_export <- data.frame(stringsAsFactors = FALSE)
  lr_export <- data.frame(stringsAsFactors = FALSE)

  if (length(mast_subtypes) == 0) {
    body <- c(body, .rpt_notice("未识别到任何 MAST 亚型，跳过亚型详情。", "warn"))
  }

  for (st in mast_subtypes) {
    body <- c(body, paste0('<h2 id="', .rpt_safe_name(st), '">', .rpt_esc(st),
                           ' 亚型详情</h2>'))

    # 1) 跨疾病组强度矩阵（出 / 入）
    body <- c(body, '<h3>① 该亚型 → 其它细胞类型（MAST 发出，outgoing）</h3>')
    mo <- .rpt_strength_matrix(f2o, st, "outgoing", dgs_all, top_n = NULL)
    if (is.null(mo)) {
      body <- c(body, .rpt_notice("无 outgoing 数据。", "warn"))
    } else {
      body <- c(body, mo$html)
      if (nrow(mo$data) > 0) partner_export <-
        rbind(partner_export, mo$data)
    }

    body <- c(body, '<h3>② 其它细胞类型 → 该亚型（MAST 接收，incoming）</h3>')
    mi <- .rpt_strength_matrix(f2o, st, "incoming", dgs_all, top_n = NULL)
    if (is.null(mi)) {
      body <- c(body, .rpt_notice("无 incoming 数据。", "warn"))
    } else {
      body <- c(body, mi$html)
      if (nrow(mi$data) > 0) partner_export <-
        rbind(partner_export, mi$data)
    }

    # 2) Top 配体-受体对
    body <- c(body, paste0('<h3>③ Top ', top_n_report,
                           ' 配体-受体对（outgoing：该亚型发出）</h3>'))
    lo <- .rpt_top_lr_table(topLR, st, "outgoing", dgs_all, top_n_report)
    if (is.null(lo)) {
      body <- c(body, .rpt_notice("无 outgoing 配体-受体数据。", "warn"))
    } else {
      body <- c(body, lo$html)
      if (nrow(lo$data) > 0) lr_export <- rbind(lr_export, lo$data)
    }

    body <- c(body, paste0('<h3>④ Top ', top_n_report,
                           ' 配体-受体对（incoming：该亚型接收）</h3>'))
    li <- .rpt_top_lr_table(topLR, st, "incoming", dgs_all, top_n_report)
    if (is.null(li)) {
      body <- c(body, .rpt_notice("无 incoming 配体-受体数据。", "warn"))
    } else {
      body <- c(body, li$html)
      if (nrow(li$data) > 0) lr_export <- rbind(lr_export, li$data)
    }

    # 3) 该亚型相关 Top 通路
    body <- c(body, '<h3>⑤ 该亚型相关 Top 通路</h3>')
    sp <- .rpt_subtype_pathways(pathway, st, dgs_all, top_n_pathway)
    if (is.null(sp)) {
      body <- c(body, .rpt_notice("该亚型在 pathway 汇总表中无独立记录（pathway 级别为疾病组粒度），详见下方疾病组总览。", "warn"))
    } else {
      body <- c(body, sp$html)
    }
  }

  # ---------- 重点受配体通路（LTC4 / CysLTs）----------
  body <- c(body, '<h2 id="highlight">二、LTC4 / CysLTs 受配体通路（重点）</h2>')
  hs <- tryCatch(.rpt_highlight_section(cfg, out_dir, dgs_all, top_n_report),
                 error = function(e) {
                   cat("   [warn] 重点 LR 小节生成失败: ", conditionMessage(e), "\n", sep = "")
                   NULL
                 })
  if (!is.null(hs)) body <- c(body, hs$html)

  # ---------- 各疾病组 Top 通路总览 ----------
  body <- c(body, '<h2 id="pathways">三、各疾病组 Top 通路</h2>')
  gp <- .rpt_group_pathways(pathway, dgs_all, top_n_pathway)
  if (is.null(gp)) {
    body <- c(body, .rpt_notice("无 pathway 数据。", "warn"))
  } else {
    body <- c(body, gp$html)
  }

  # ---------- 图片画廊 ----------
  body <- c(body, '<h2 id="gallery">四、图片画廊</h2>')
  body <- c(body, .rpt_gallery(out_dir, dgs_all))

  # ---------- CSV 索引 ----------
  body <- c(body, '<h2 id="csvidx">五、CSV 索引 / 下载</h2>')
  body <- c(body, .rpt_csv_index(out_dir, dgs_all))

  # ---------- 导出报告用 CSV ----------
  rpt_dir <- file.path(out_dir, "report_tables")
  tryCatch({
    if (nrow(partner_export) > 0)
      write.csv(partner_export, file.path(rpt_dir, "report_MAST_top_partners.csv"),
                row.names = FALSE)
    if (nrow(lr_export) > 0)
      write.csv(lr_export, file.path(rpt_dir, "report_MAST_top_LR.csv"),
                row.names = FALSE)
    if (!is.null(hs) && !is.null(hs$data) && nrow(hs$data) > 0)
      write.csv(hs$data, file.path(rpt_dir, "report_highlight_LTC4_CysLTs.csv"),
                row.names = FALSE)
  }, error = function(e) {
    warning("导出 report_tables CSV 失败：", conditionMessage(e))
  })

  # ---------- 组装完整 HTML ----------
  css <- '
    :root { --ink:#222; --muted:#666; --line:#e3e3e3; --accent:#2c3e50; --hi:#c0392b; }
    * { box-sizing: border-box; }
    body { font-family: -apple-system, "Segoe UI", "Microsoft YaHei", Roboto, Helvetica, Arial, sans-serif;
           color: var(--ink); background:#fff; margin:0; padding:0 0 60px; line-height:1.55; }
    header { background: var(--accent); color:#fff; padding:24px 28px; }
    header h1 { margin:0; font-size:22px; }
    header p { margin:6px 0 0; opacity:.85; font-size:13px; }
    .wrap { max-width:1180px; margin:0 auto; padding:0 22px; }
    h2 { border-bottom:2px solid var(--accent); padding-bottom:6px; margin-top:38px; color:var(--accent); }
    h3 { color:#34495e; margin-top:26px; font-size:16px; }
    h4.grp { background:#f4f6f8; padding:8px 12px; border-left:4px solid var(--accent); margin:20px 0 10px; }
    .meta-line { color:var(--muted); font-size:13px; }
    code { background:#f4f6f8; padding:1px 5px; border-radius:3px; font-size:12px; word-break:break-all; }
    .cards { display:flex; flex-wrap:wrap; gap:12px; margin:14px 0; }
    .card { background:#f8fafb; border:1px solid var(--line); border-radius:8px; padding:12px 18px; min-width:120px; }
    .card-v { font-size:22px; font-weight:700; color:var(--accent); }
    .card-k { font-size:12px; color:var(--muted); margin-top:2px; }
    .legend { margin:8px 0 4px; }
    .leg-item { display:inline-flex; align-items:center; margin-right:14px; font-size:13px; }
    .sw { width:14px; height:14px; border-radius:3px; display:inline-block; margin-right:5px; border:1px solid #ccc; }
    .notice { background:#fff8e1; border:1px solid #ffe08a; color:#7a5b00; padding:8px 12px; border-radius:6px; margin:10px 0; font-size:13px; }
    .notice.warn { background:#fdecea; border-color:#f5b7b1; color:#922; }
    .toc { background:#f8fafb; border:1px solid var(--line); border-radius:8px; padding:12px 16px; margin:16px 0; }
    .toc ul { margin:6px 0 0; padding-left:20px; columns:2; }
    .toc a, .csvlist a { color:var(--accent); text-decoration:none; }
    .toc a:hover, .csvlist a:hover { text-decoration:underline; }
    .tbl-wrap { overflow-x:auto; margin:8px 0 14px; }
    table { border-collapse:collapse; font-size:13px; margin:0; }
    table.mat { border:1px solid var(--line); }
    table.mat th, table.mat td { border:1px solid #eee; padding:5px 9px; text-align:center; white-space:nowrap; }
    table.mat th.rowhead { text-align:left; background:#f4f6f8; position:sticky; left:0; }
    table.mat td.na { color:#bbb; }
    table.mat td.num { font-variant-numeric:tabular-nums; }
    table.mat td.cell-max { font-weight:700; box-shadow: inset 0 0 0 2px var(--hi); }
    table.lr, table.pw { border:1px solid var(--line); min-width:680px; }
    table.lr th, table.lr td, table.pw th, table.pw td { border:1px solid #eee; padding:5px 9px; text-align:left; }
    table.lr thead, table.pw thead { background:#f4f6f8; }
    table.lr td.rk, table.pw td.rk { text-align:center; color:var(--muted); }
    .gallery { margin-top:10px; }
    .gallery .pgroup { border:1px solid var(--line); border-radius:8px; padding:10px 12px; margin:12px 0; }
    .gallery .ptitle { font-weight:600; color:#34495e; margin-bottom:8px; }
    .cnt { color:var(--muted); font-weight:400; font-size:12px; }
    .gallery figure { display:inline-block; margin:6px; vertical-align:top; width:300px; }
    .gallery img { width:300px; max-height:300px; object-fit:contain; border:1px solid #eee; background:#fff; }
    .gallery figcaption { font-size:11px; color:var(--muted); margin-top:3px; word-break:break-all; }
    .csvidx ul.csvlist { list-style:none; padding-left:0; }
    .csvidx ul.csvlist li { padding:3px 0; border-bottom:1px dashed #eee; }
  '
  html <- paste0(
    '<!DOCTYPE html>\n<html lang="zh-CN">\n<head>\n',
    '<meta charset="UTF-8">\n',
    '<meta name="viewport" content="width=device-width, initial-scale=1">\n',
    '<title>CellChat 通讯分析汇总报告</title>\n',
    '<style>', css, '</style>\n</head>\n<body>\n',
    '<header><h1>CellChat 细胞间通讯分析汇总报告</h1>\n',
    '<p>肥大细胞（MAST）各亚型与其它细胞类型的通讯 · 胃癌单细胞数据</p></header>\n',
    '<div class="wrap">\n',
    paste0(body, collapse = ""),
    '\n</div>\n</body>\n</html>\n'
  )

  html_path <- file.path(out_dir, "report.html")
  tryCatch({
    con <- file(html_path, open = "wb")
    writeLines(html, con, useBytes = TRUE)
    close(con)
  }, error = function(e) {
    stop("写入 report.html 失败：", conditionMessage(e))
  })

  invisible(html_path)
}
