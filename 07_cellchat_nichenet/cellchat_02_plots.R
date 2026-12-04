# ============================================================
# R/02_plots.R —— 绘图模块（通用）
# 网络图 / 弦图 / 气泡图 / 热图 / 通信模式
# 整合自 cellchat_plots_v2.R + v3 + cc_fix_v5.R 的修复
# ============================================================

run_plots <- function(cfg, cellchat, out_dir = NULL) {

  OUT  <- ensure_dir(if (is.null(out_dir)) cfg$out_dir else out_dir)
  PLOT <- ensure_dir(OUT, "plots")
  CSV  <- ensure_dir(OUT, "csv")
  save_plot <- make_saver(PLOT, cfg)

  # ---- Nature 排版常量 ----
  NAT_DC <- 7.2      # 双栏宽 183 mm
  NAT_SC <- 3.5      # 单栏宽 89 mm
  NAT_H  <- 9.7      # 单页最大高 247 mm
  fig_h  <- function(n, per = 0.18, base = 1, min_h = 4)
    min(NAT_H, max(min_h, per * n + base))

  lv <- levels(cellchat@idents)
  focus <- cfg$focus_groups

  # ---- 重建分组（显式细胞类型名单）----
  gmap <- infer_groups_by_map(lv, cfg$celltype_map, exclude = cfg$exclude, focus = focus)
  grp_of <- setNames(gmap$group, gmap$celltype)
  focus_types <- lv[lv %in% gmap$celltype[gmap$group %in% focus]]
  other_groups <- setdiff(unique(gmap$group), focus)
  grp_types <- lapply(other_groups, function(g) lv[lv %in% gmap$celltype[gmap$group == g]])
  names(grp_types) <- other_groups

  cat(">> 绘图：focus = ", focus, " (", length(focus_types), " 个亚型)\n", sep = "")
  for (g in other_groups) {
    cat("      ", g, " (", length(grp_types[[g]]), ")\n", sep = "")
  }

  groupSize <- as.numeric(table(cellchat@idents)); names(groupSize) <- lv
  # 统一配色：优先使用跨阶段全局配色表（cfg$global_colors），
  # 使同一细胞类型在 7 个疾病阶段的 network 图里颜色完全一致（Nature colorblind-safe）。
  # 注：本版本 CellChat 对象无 @colors 槽位，故统一通过 color.use 参数传给各 netVisual_*。
  cols <- resolve_colors(lv, grp_of, cfg)
  grp_vec <- as.character(grp_of[lv]); names(grp_vec) <- lv

  # ---- 按大类分块排序（同亚群相邻）；即使 rds 里顺序旧也在此对齐 ----
  if (isTRUE(cfg$order_by_group)) {
    lv_new <- order_by_group_levels(lv, grp_of, groupSize, cfg$group_order, focus)
    if (!is.null(lv_new) && length(lv_new) == length(lv) && !identical(lv_new, lv)) {
      cellchat <- reorder_cellchat_by_lv(cellchat, lv_new)
      lv <- lv_new
      cols      <- resolve_colors(lv, grp_of, cfg)
      grp_vec   <- as.character(grp_of[lv]); names(grp_vec) <- lv
      groupSize <- as.numeric(table(cellchat@idents)); names(groupSize) <- lv
      cat("    [order] 已按大类分块重排细胞类型顺序\n")
    }
  }

  # ============================================================
  # 1. circle 网络图
  # ============================================================
  if (isTRUE(cfg$do_network)) {
    cat("\n>> [1] circle network ...\n")

    # 注意：netVisual_circle 没有 group 参数（传了会报 unused argument），
    #       分组信息靠 color.use 体现即可。
    save_plot(function() netVisual_circle(cellchat@net$count,
        vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
        color.use = cols, vertex.label.cex = 0.6, vertex.label.color = "black",
        vertex.size.max = 16, margin = 0.18, text.x = 0, text.y = 1.8,
        title.name = "Number of interactions (all cell types)"),
      "net_circle_all_count", NAT_DC, NAT_DC)

    save_plot(function() netVisual_circle(cellchat@net$weight,
        vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
        color.use = cols, vertex.label.cex = 0.6, vertex.label.color = "black",
        vertex.size.max = 16, margin = 0.18, text.x = 0, text.y = 1.8,
        title.name = "Interaction strength (all cell types)"),
      "net_circle_all_weight", NAT_DC, NAT_DC)

    # 每个 focus 亚型为中心
    for (ms in focus_types) {
      nm <- safe_name(ms)
      mc <- sub_mat(cellchat@net$count,  ms, lv)
      mw <- sub_mat(cellchat@net$weight, ms, lv)
      idx <- c(ms, setdiff(lv, ms))
      gs <- groupSize[idx]; cv <- cols[idx]; gv <- grp_vec[idx]
      save_plot(function() netVisual_circle(mc, vertex.weight = gs, weight.scale = TRUE,
          label.edge = FALSE, color.use = cv, vertex.label.cex = 0.6,
          vertex.label.color = "black", vertex.size.max = 16, margin = 0.18,
          text.x = 0, text.y = 1.8,
          title.name = paste0("Number of interactions - ", ms, " centered")),
        paste0("net_circle_", nm, "_count"), NAT_DC - 0.2, NAT_DC - 0.2)
      save_plot(function() netVisual_circle(mw, vertex.weight = gs, weight.scale = TRUE,
          label.edge = FALSE, color.use = cv, vertex.label.cex = 0.6,
          vertex.label.color = "black", vertex.size.max = 16, margin = 0.18,
          text.x = 0, text.y = 1.8,
          title.name = paste0("Interaction strength - ", ms, " centered")),
        paste0("net_circle_", nm, "_weight"), NAT_DC - 0.2, NAT_DC - 0.2)
    }

    # 通路级 circle
    if (!is.null(cellchat@netP$pathways)) {
      all_pw <- cellchat@netP$pathways
      pw_strength <- sapply(all_pw, function(pw) {
        if (length(dim(cellchat@netP$prob)) == 3) sum(cellchat@netP$prob[, , pw], na.rm = TRUE)
        else sum(cellchat@netP$prob[, pw], na.rm = TRUE)
      })
      top_pw <- names(sort(pw_strength, decreasing = TRUE))[1:min(cfg$top_n_pathway,
                                                                  length(pw_strength))]
      cat("    top pathways: ", paste(top_pw, collapse = ", "), "\n")
      for (pw in top_pw) {
        # netVisual_aggregate 不接受 title.name（内部会自己往下传，重复匹配会报错）；
        # 标题由 signaling 自动生成。
        save_plot(function() netVisual_aggregate(cellchat, signaling = pw, layout = "circle",
            vertex.weight = groupSize, color.use = cols, group = grp_vec,
            vertex.label.cex = 0.6),
          paste0("net_circle_pathway_", safe_name(pw)), 6.8, 6.8)
      }
    }

    # hierarchy：vertex.receiver 用「索引」而非名字（这是 v3/fix_v5 的关键修复）
    cat("\n>> [1b] hierarchy ...\n")
    rcv <- which(lv %in% focus_types)
    if (!is.null(cellchat@netP$pathways)) {
      all_pw <- cellchat@netP$pathways
      pw_strength <- sapply(all_pw, function(pw) {
        if (length(dim(cellchat@netP$prob)) == 3) sum(cellchat@netP$prob[, , pw], na.rm = TRUE)
        else sum(cellchat@netP$prob[, pw], na.rm = TRUE)
      })
      for (pw in names(sort(pw_strength, decreasing = TRUE))[1:min(4, length(pw_strength))]) {
        save_plot(function() netVisual_aggregate(cellchat, signaling = pw, layout = "hierarchy",
            vertex.receiver = rcv, vertex.weight = groupSize, color.use = cols,
            vertex.label.cex = 0.65),
          paste0("net_hierarchy_pathway_", safe_name(pw)), NAT_DC, 6.5)
      }
    }
  }

  # ============================================================
  # 2. 弦图（chord 必须传 net，否则报 "Please assign values to either signaling or net"）
  # ============================================================
  if (isTRUE(cfg$do_chord)) {
    cat("\n>> [2] chord diagram ...\n")
    save_plot(function() netVisual_chord_cell(cellchat, net = cellchat@net$count,
        group = grp_vec, color.use = cols, title.name = "Cell-cell communication (chord)"),
      "net_chord_all", NAT_DC, NAT_DC)
    try(circlize::circos.clear(), silent = TRUE)

    if (!is.null(cellchat@netP$pathways) && length(cellchat@netP$pathways) > 0) {
      all_pw <- cellchat@netP$pathways
      pw_strength <- sapply(all_pw, function(pw) {
        if (length(dim(cellchat@netP$prob)) == 3) sum(cellchat@netP$prob[, , pw], na.rm = TRUE)
        else sum(cellchat@netP$prob[, pw], na.rm = TRUE)
      })
      for (pw in names(sort(pw_strength, decreasing = TRUE))[1:min(3, length(pw_strength))]) {
        save_plot(function() netVisual_chord_cell(cellchat, signaling = pw, group = grp_vec,
            color.use = cols, title.name = paste0(pw, " pathway (chord)")),
          paste0("net_chord_pathway_", safe_name(pw)), NAT_DC, NAT_DC)
        try(circlize::circos.clear(), silent = TRUE)
      }
    }
  }

  # ============================================================
  # 3. LR 气泡图 + LR CSV
  # ============================================================
  lr_all <- NULL
  if (isTRUE(cfg$do_bubble)) {
    cat("\n>> [3] LR table & bubble plots ...\n")
    lr_all <- tryCatch(subsetCommunication(cellchat, slot.name = "net"),
                       error = function(e) {
                         cat("    subsetCommunication err:", conditionMessage(e), "\n"); NULL })
    if (is.null(lr_all) || nrow(lr_all) == 0) {
      cat("    !! no LR table, skip bubble\n")
    } else {
      colnames(lr_all) <- make.names(colnames(lr_all))
      cat("    total LR pairs: ", nrow(lr_all), "\n")

      bubble_one <- function(sources, targets, nm, topN = cfg$top_n_bubble, w = NAT_DC) {
        df <- lr_all[lr_all$source %in% sources & lr_all$target %in% targets, ]
        if (nrow(df) == 0) { cat("    [skip] ", nm, ": no LR\n", sep = ""); return(invisible(NULL)) }
        df <- df[order(-df$prob), ]
        if (nrow(df) > topN) df <- df[1:topN, ]
        # pairLR.use 必须是「单列 data.frame」，列名 interaction_name 或 pathway_name，
        # 传字符向量会报 "pairLR.use should be a data frame with a signle column..."
        pair_use <- data.frame(interaction_name = unique(df$interaction_name),
                               stringsAsFactors = FALSE)
        # 行距与气泡并重：每行更高（避免气泡挤压），气泡整体放大但保持不重叠
        h <- fig_h(nrow(df), 0.11, 1, 3)
        save_plot(function() netVisual_bubble(cellchat, sources.use = sources,
            targets.use = targets, pairLR.use = pair_use, remove.isolate = TRUE,
            thresh = 1, dot.size.min = 2, dot.size.max = 9, font.size = 7),
          nm, w, h)
      }

      # focus <-> 其他各组
      for (g in other_groups) {
        bubble_one(focus_types, grp_types[[g]], paste0("bubble_", focus, "_to_", g))
        bubble_one(grp_types[[g]], focus_types, paste0("bubble_", g, "_to_", focus))
      }
      # focus 出/入全网络
      bubble_one(focus_types, lv, paste0("bubble_", focus, "_outgoing_all"), topN = 50)
      # 每个 focus 亚型单独
      for (ms in focus_types) {
        nm <- safe_name(ms)
        bubble_one(ms, setdiff(lv, ms), paste0("bubble_out_", nm),
                   topN = cfg$top_n_per_focus)
        bubble_one(setdiff(lv, ms), ms, paste0("bubble_in_", nm),
                   topN = cfg$top_n_per_focus)
      }

      # LR CSV
      lr_all$focus_involved <- lr_all$source %in% focus_types |
                               lr_all$target %in% focus_types
      write.csv(lr_all[lr_all$focus_involved, ],
                file.path(CSV, "LR_pairs_focus_related.csv"), row.names = FALSE)
    }
  }

  # ============================================================
  # 3b. 重点 LR 对（LTC4-LTC4S → CYSLTR1 / CYSLTR2）专门图 + 统计
  # ============================================================
  hl <- if (is.null(cfg$highlight_lr)) character(0) else as.character(cfg$highlight_lr)
  hl <- hl[!is.na(hl) & hl != ""]

  if (length(hl) > 0) {
    cat("\n>> [3b] 重点 LR 对专门图: ", paste(hl, collapse = ", "), "\n", sep = "")

    hl_tbl <- lr_all
    if (is.null(hl_tbl) || nrow(hl_tbl) == 0) {
      hl_tbl <- tryCatch(subsetCommunication(cellchat, slot.name = "net"),
                         error = function(e) NULL)
      if (!is.null(hl_tbl) && nrow(hl_tbl) > 0) colnames(hl_tbl) <- make.names(colnames(hl_tbl))
    }

    if (is.null(hl_tbl) || nrow(hl_tbl) == 0 ||
        !"interaction_name" %in% colnames(hl_tbl)) {
      cat("    [skip] 拿不到 LR 表，跳过重点 LR 图\n")
    } else {
      hl_df <- hl_tbl[hl_tbl$interaction_name %in% hl, , drop = FALSE]
      if (nrow(hl_df) == 0) {
        cat("    [skip] 结果中没有这两条 LR 对的记录\n")
      } else {
        hl_df$src_group <- as.character(grp_of[hl_df$source])
        hl_df$dst_group <- as.character(grp_of[hl_df$target])
        write.csv(hl_df[order(hl_df$interaction_name, -hl_df$prob), ],
                  file.path(CSV, "highlight_LR_all_pairs.csv"), row.names = FALSE)

        hits <- intersect(hl, unique(hl_df$interaction_name))

        # ---- 1) 气泡图：只画这两条（thresh=1 = 全部显示，不做 p 值筛选）----
        pair_use <- data.frame(interaction_name = hits, stringsAsFactors = FALSE)
        if (nrow(pair_use) > 0) {
          hh <- fig_h(nrow(hl_df), 0.11, 1, 3)
          save_plot(function() netVisual_bubble(cellchat, sources.use = lv, targets.use = lv,
              pairLR.use = pair_use, remove.isolate = TRUE, thresh = 1,
              dot.size.min = 2, dot.size.max = 9, font.size = 7),
            "bubble_highlight_LR_all", NAT_DC, hh)
          save_plot(function() netVisual_bubble(cellchat, sources.use = focus_types,
              targets.use = lv, pairLR.use = pair_use, remove.isolate = TRUE, thresh = 1,
              dot.size.min = 2, dot.size.max = 9, font.size = 7),
            "bubble_highlight_LR_MAST_outgoing", NAT_DC, hh)
          save_plot(function() netVisual_bubble(cellchat, sources.use = lv,
              targets.use = focus_types, pairLR.use = pair_use, remove.isolate = TRUE, thresh = 1,
              dot.size.min = 2, dot.size.max = 9, font.size = 7),
            "bubble_highlight_LR_MAST_incoming", NAT_DC, hh)
        }

        # ---- 2) 每条 LR 的 sender × receiver 概率热图 + 矩阵 CSV ----
        for (p in hits) {
          nm <- safe_name(p)
          d  <- hl_df[hl_df$interaction_name == p, ]
          m  <- matrix(0, nrow = length(lv), ncol = length(lv), dimnames = list(lv, lv))
          for (k in seq_len(nrow(d))) {
            if (d$source[k] %in% lv && d$target[k] %in% lv) m[d$source[k], d$target[k]] <- d$prob[k]
          }
          write.csv(m, file.path(CSV, paste0("highlight_matrix_", nm, ".csv")))

          ld <- data.frame(sender   = factor(rep(lv, times = length(lv)), levels = lv),
                           receiver = factor(rep(lv, each  = length(lv)), levels = lv),
                           prob     = as.vector(m), stringsAsFactors = FALSE)
          sz <- min(NAT_DC, max(5, 0.26 * length(lv)))
          hw <- sz; hh <- sz
          save_plot(function() ggplot(ld, aes(x = receiver, y = sender, fill = prob)) +
              geom_tile(color = "grey90") +
              scale_fill_gradient(low = "white", high = "#B2182B",
                                  name = "Communication\nprobability") +
              theme_minimal(base_size = 9, base_family = "Arial") +
              theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
                    axis.text.y = element_text(size = 7),
                    panel.grid  = element_blank()) +
              labs(title = paste0("LTC4 / CysLTs: ", p), x = "Receiver", y = "Sender"),
            paste0("heatmap_highlight_", nm), hw, hh)
        }

        # ---- 3) 通路级图（CysLTs）：弦图 + circle ----
        tp <- tryCatch(unique(as.character(cellchat@LR$LRsig$pathway_name[
          cellchat@LR$LRsig$interaction_name %in% hl])), error = function(e) character(0))
        tp <- tp[!is.na(tp)]
        tp <- intersect(tp, tryCatch(cellchat@netP$pathways, error = function(e) character(0)))
        for (p in tp) {
          save_plot(function() netVisual_chord_cell(cellchat, signaling = p, group = grp_vec,
              color.use = cols,
              title.name = paste0(p, " pathway (chord)")),
            paste0("net_chord_pathway_", safe_name(p)), 13, 13)
          try(circlize::circos.clear(), silent = TRUE)
          save_plot(function() netVisual_aggregate(cellchat, signaling = p, layout = "circle",
              vertex.weight = groupSize, color.use = cols, group = grp_vec,
              vertex.label.cex = 0.6),
            paste0("net_circle_pathway_", safe_name(p)), 12, 12)
        }
        if (length(tp) == 0) cat("    [info] CysLTs 未进入 netP，跳过通路级弦图\n")

        # ---- 4) 统计 CSV ----
        sm <- do.call(rbind, lapply(hits, function(p) {
          d  <- hl_df[hl_df$interaction_name == p, ]
          d0 <- d[!is.na(d$prob) & d$prob > 0, ]
          data.frame(interaction_name = p,
                     n_celltype_pairs_total   = nrow(d),
                     n_celltype_pairs_nonzero = nrow(d0),
                     total_prob    = sum(d$prob, na.rm = TRUE),
                     max_prob      = if (nrow(d)) max(d$prob, na.rm = TRUE) else 0,
                     top_sender    = if (nrow(d0)) as.character(d0$source[which.max(d0$prob)]) else NA,
                     top_receiver  = if (nrow(d0)) as.character(d0$target[which.max(d0$prob)]) else NA,
                     stringsAsFactors = FALSE)
        }))
        write.csv(sm, file.path(CSV, "highlight_LR_summary.csv"), row.names = FALSE)
        cat("    [3b] 非零细胞类型对: ",
            paste(sm$interaction_name, sm$n_celltype_pairs_nonzero, sep = "=", collapse = " | "),
            "\n", sep = "")
      }
    }
  }

  # ============================================================
  # 3c. 表达潜能图（LTC4 / CysLTs）—— 不依赖 CellChat prob
  #     数据太稀疏时 prob 恒为 0，用「配体表达 × 受体表达」刻画互作基础
  # ============================================================
  if (length(hl) > 0) {
    cat("\n>> [3c] 表达潜能图（LTC4 / CysLTs）\n")
    for (p in hl) {
      g <- tryCatch(get_lr_genes(cellchat, p), error = function(e) NULL)
      if (is.null(g)) { cat("    [skip] 取不到基因定义: ", p, "\n", sep = ""); next }
      lp <- tryCatch(lr_potential(cellchat, g$ligand, g$receptor), error = function(e) NULL)
      if (is.null(lp)) { cat("    [skip] 基因不在 data.signaling: ", p, "\n", sep = ""); next }
      nm <- safe_name(p)

      # 1) sender × receiver 潜能热图
      ld <- data.frame(sender    = factor(rep(lv, times = length(lv)), levels = lv),
                       receiver  = factor(rep(lv, each  = length(lv)), levels = lv),
                       potential = as.vector(lp$mat_mean), stringsAsFactors = FALSE)
      hw <- max(8, 0.24 * length(lv) + 5)
      hh <- max(7, min(24, 3 + 0.22 * length(lv)))
      save_plot(function() ggplot(ld, aes(x = receiver, y = sender, fill = potential)) +
          geom_tile(color = "grey90") +
          scale_fill_gradient(low = "white", high = "#2166AC",
                              name = "Potential\n(ligand x receptor)") +
          theme_minimal(base_size = 9, base_family = "Arial") +
          theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
                axis.text.y = element_text(size = 7), panel.grid = element_blank()) +
          labs(title = paste0("Signaling potential: ", p), x = "Receiver", y = "Sender"),
        paste0("heatmap_potential_", nm), hw, hh)

      # 2) 各细胞类型的配体 / 受体得分
      sd <- data.frame(celltype = factor(rep(lv, 2), levels = lv),
                       role   = rep(c("Ligand (LTC4 synth.)", "Receptor"), each = length(lv)),
                       score  = c(as.numeric(lp$L[lv]), as.numeric(lp$R[lv])),
                       detect = 100 * c(as.numeric(lp$L_det[lv]), as.numeric(lp$R_det[lv])),
                       stringsAsFactors = FALSE)
      save_plot(function() ggplot(sd, aes(x = score, y = celltype)) +
          geom_point(aes(size = detect, color = role), alpha = 0.9) +
          scale_color_manual(values = c("Ligand (LTC4 synth.)" = "#D6604D",
                                        "Receptor"             = "#4393C3"), name = "") +
          theme_minimal(base_size = 9, base_family = "Arial") +
          theme(axis.text.y = element_text(size = 7), legend.position = "bottom") +
          labs(title = paste0("Ligand / receptor expression: ", p),
               x = "Mean normalized expression", y = "", size = "Detected %"),
        paste0("dot_potential_", nm), NAT_DC - 0.2, fig_h(length(lv), 0.22, 1, 5))

      cat("    [3c] ", p, " → 最强 sender=", names(which.max(lp$L)),
          " 最强 receiver=", names(which.max(lp$R)), "\n", sep = "")
    }
  }

  # ============================================================
  # 4. sender/receiver 热图 + signaling role
  # ============================================================
  if (isTRUE(cfg$do_heatmap)) {
    cat("\n>> [4] heatmaps & signaling role ...\n")
    save_plot(function() netVisual_heatmap(cellchat, measure = "count",
        color.heatmap = "Reds", title.name = "Number of interactions (sender x receiver)"),
      "heatmap_net_count", NAT_DC, fig_h(length(lv), 0.20, 1, 5))
    save_plot(function() netVisual_heatmap(cellchat, measure = "weight",
        color.heatmap = "Reds", title.name = "Interaction strength (sender x receiver)"),
      "heatmap_net_weight", NAT_DC, fig_h(length(lv), 0.20, 1, 5))

    cellchat <- tryCatch(netAnalysis_computeCentrality(cellchat, slot.name = "netP"),
                         error = function(e) {
                           cat("    centrality err:", conditionMessage(e), "\n"); cellchat })
    save_plot(function() netAnalysis_signalingRole_scatter(cellchat,
        title = "Signaling role (outgoing vs incoming)"),
      "scatter_signaling_role", 7.0, 6.5)
  }

  # ============================================================
  # 5. 通信模式（identifyCommunicationPatterns）
  # ============================================================
  if (isTRUE(cfg$do_patterns)) {
    cat("\n>> [5] communication patterns ...\n")
    npw <- if (!is.null(cellchat@netP$pathways)) length(cellchat@netP$pathways) else 0
    if (npw >= 4) {
      for (pat in c("outgoing", "incoming")) {
        cc2 <- tryCatch(identifyCommunicationPatterns(cellchat, pattern = pat,
                                                      k = cfg$n_patterns),
                        error = function(e) {
                          cat("    pattern ", pat, " err: ", conditionMessage(e), "\n", sep = "")
                          NULL })
        if (!is.null(cc2)) {
          cellchat <- cc2
          # 通信模式热图：放大尺寸 + 两轴字号缩小 + x 轴标签旋转，符合 Nature 标准
          ph <- tryCatch(netAnalysis_signalingRole_heatmap(cellchat, pattern = pat,
              title = paste0(toupper(substr(pat, 1, 1)), substr(pat, 2, nchar(pat)),
                             " signaling pattern"), font.size = 6),
            error = function(e) { cat("    pattern heatmap err:", conditionMessage(e), "\n"); NULL })
          if (!is.null(ph) && inherits(ph, "ggplot"))
            ph <- ph + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
                             axis.text.y = element_text(size = 6),
                             axis.title = element_text(size = 7),
                             plot.title = element_text(size = 9))
          if (!is.null(ph))
            save_plot(function() ph, paste0("heatmap_pattern_", pat), NAT_DC, 8.0)
          # 通信模式点图
          pd <- tryCatch(netAnalysis_dot(cellchat, pattern = pat),
            error = function(e) { cat("    pattern dot err:", conditionMessage(e), "\n"); NULL })
          if (!is.null(pd) && inherits(pd, "ggplot"))
            pd <- pd + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
                             axis.text.y = element_text(size = 7),
                             axis.title = element_text(size = 7),
                             plot.title = element_text(size = 9))
          if (!is.null(pd))
            save_plot(function() pd, paste0("dot_pattern_", pat), NAT_DC, 6.8)
        }
      }
      saveRDS(cellchat, file.path(OUT, "cellchat_object_withPatterns.rds"))
    } else {
      cat("    [skip] 通路数 < 4，无法做模式分析\n")
    }
  }

  # ============================================================
  # 6. 汇总 CSV
  # ============================================================
  cat("\n>> [6] summary CSV ...\n")
  write.csv(data.frame(celltype = lv, n_cells = as.integer(groupSize[lv]),
                       group = as.character(grp_of[lv]), color = cols[lv],
                       stringsAsFactors = FALSE),
            file.path(CSV, "celltype_meta.csv"), row.names = FALSE)

  nc <- cellchat@net$count; nw <- cellchat@net$weight
  cell_grp <- function(x) as.character(grp_of[x])
  long <- data.frame(
    sender        = rep(rownames(nc), times = ncol(nc)),
    receiver      = rep(colnames(nc), each = nrow(nc)),
    grp_sender    = rep(cell_grp(rownames(nc)), times = ncol(nc)),
    grp_receiver  = rep(cell_grp(colnames(nc)), each = nrow(nc)),
    count         = as.vector(nc), strength = as.vector(nw),
    stringsAsFactors = FALSE)
  write.csv(long, file.path(CSV, "network_long_all.csv"), row.names = FALSE)
  write.csv(long[long$grp_sender == focus, ],
            file.path(CSV, "network_long_focus_outgoing.csv"), row.names = FALSE)
  write.csv(long[long$grp_receiver == focus, ],
            file.path(CSV, "network_long_focus_incoming.csv"), row.names = FALSE)

  cat(">> 绘图模块完成\n")
  invisible(cellchat)
}
