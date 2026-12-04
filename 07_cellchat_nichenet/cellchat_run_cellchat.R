#!/usr/bin/env Rscript
# ============================================================
# 通用 CellChat pipeline 主入口（v2：显式细胞类型名单 + 疾病分组）
#
# 流程： 分析（按疾病组逐个跑 CellChat）
#        → 绘图（每个疾病组一套图）
#        → 报告（跨疾病组合并 → HTML 汇总 + CSV）
#
# 用法 1（推荐）：改 config.R，然后
#   Rscript run_cellchat.R
#
# 用法 2：命令行临时覆盖
#   Rscript run_cellchat.R --seu=/path/obj.rds --ct-col=celltype_L2 \
#                          --out=/path/out --group-col=Group --groups=Normal,Early_cancer
#
# 用法 3：用预设配置
#   Rscript run_cellchat.R --config=examples/config_MAST_full.R
#
# 常用参数：
#   --config=xxx.R   预设配置文件（绝对路径或相对 pipeline 根目录）
#   --seu / --ct-col / --out / --db / --max-cells / --nboot
#   --group-col=Group        疾病分组列名
#   --groups=Normal,Early_cancer   只跑这些疾病组（逗号分隔）
#   --groups-all             跑全部疾病组
#   --no-split               不分疾病，整体跑一次
#   --overwrite              忽略已有结果重跑
# ============================================================

suppressMessages({
  library(Seurat); library(CellChat); library(ggplot2)
  library(dplyr);  library(RColorBrewer)
})
options(stringsAsFactors = FALSE)

# ---- 定位 pipeline 根目录 ----
args_all <- commandArgs(trailingOnly = FALSE)
m <- grep("^--file=", args_all, value = TRUE)
ROOT <- if (length(m) > 0) dirname(normalizePath(sub("^--file=", "", m[1]))) else getwd()

# ---- 命令行参数解析（必须早于加载 config，因为 --config 决定加载哪个文件）----
parse_args <- function(a) {
  out <- list()
  for (x in a) {
    if (grepl("^--", x)) {
      kv <- sub("^--", "", x)
      if (grepl("=", kv)) {
        k <- sub("=.*$", "", kv); v <- sub("^[^=]*=", "", kv)
        out[[k]] <- v
      } else {
        out[[kv]] <- TRUE
      }
    }
  }
  out
}
opt <- parse_args(commandArgs(trailingOnly = TRUE))

cfg_file <- if (!is.null(opt$config) && !is.logical(opt$config)) opt$config else file.path(ROOT, "config.R")
if (!file.exists(cfg_file) && !is.null(opt$config) && !is.logical(opt$config)) {
  cfg_file <- file.path(ROOT, opt$config)
}
cat(">> config file:", cfg_file, "\n")
source(cfg_file)
source(file.path(ROOT, "R", "utils.R"))
source(file.path(ROOT, "R", "01_analysis.R"))
source(file.path(ROOT, "R", "02_plots.R"))
if (file.exists(file.path(ROOT, "R", "03_report.R"))) {
  source(file.path(ROOT, "R", "03_report.R"))
}

# ---- CLI 覆盖 ----
if (!is.null(opt$seu) && !is.logical(opt$seu))        CFG$seu_file <- opt$seu
if (!is.null(opt[["ct-col"]]))                         CFG$ct_col   <- opt[["ct-col"]]
if (!is.null(opt$out) && !is.logical(opt$out))        CFG$out_dir  <- opt$out
if (!is.null(opt$db) && !is.logical(opt$db))          CFG$db       <- opt$db
if (!is.null(opt[["max-cells"]])) CFG$max_cells_per_type <- as.integer(opt[["max-cells"]])
if (!is.null(opt$nboot))          CFG$nboot <- as.integer(opt$nboot)
if (!is.null(opt[["group-col"]])) CFG$group_col <- opt[["group-col"]]
if (!is.null(opt$groups) && !is.logical(opt$groups)) {
  CFG$groups_use <- strsplit(opt$groups, ",")[[1]]
  CFG$split_by   <- TRUE
}
if (isTRUE(opt[["groups-all"]]))  { CFG$groups_use <- NULL; CFG$split_by <- TRUE }
if (isTRUE(opt[["no-split"]]))    { CFG$split_by <- FALSE }
if (isTRUE(opt$overwrite))        CFG$overwrite <- TRUE

# ---- 打印运行配置 ----
cat("========================================\n")
cat(" CellChat generic pipeline (v2)\n")
cat("========================================\n")
cat(" input rds : ", CFG$seu_file, "\n")
cat(" ct column : ", CFG$ct_col, "\n")
cat(" output    : ", CFG$out_dir, "\n")
cat(" assay/db  : ", CFG$assay, " / ", CFG$db, "\n")
if (isTRUE(CFG$split_by)) {
  cat(" 疾病分组  : 列 '", CFG$group_col, "' → ",
      if (is.null(CFG$groups_use)) "全部" else paste(CFG$groups_use, collapse = ", "), "\n", sep = "")
} else {
  cat(" 疾病分组  : 关闭（整体跑一次）\n")
}
cat(" focus 大类: ", paste(CFG$focus_groups, collapse = ", "), "\n")
cat(" 细胞类型  : ", length(CFG$celltype_map), " 种已登记 → ",
    paste(unique(as.character(CFG$celltype_map)), collapse = ", "), "\n", sep = "")
cat(" 抽样上限  : ", CFG$max_cells_per_type, " 细胞/类型；组内最少 ",
    CFG$min_cells_per_type, " 细胞\n", sep = "")
cat(" nboot     : ", CFG$nboot, "\n")
cat("========================================\n\n")

t0 <- Sys.time()

cat("########## STEP 1/3 : ANALYSIS ##########\n")
res <- run_analysis(CFG)

cat("\n########## STEP 2/3 : PLOTS ##########\n")
for (g in names(res)) {
  cat("\n---- 绘图：", g, " ----\n")
  tryCatch(run_plots(CFG, res[[g]]$cellchat, out_dir = res[[g]]$dir),
           error = function(e) cat("   [ERROR] 绘图失败 '", g, "': ",
                                   conditionMessage(e), "\n", sep = ""))
}

if (isTRUE(CFG$do_report) && exists("run_report")) {
  cat("\n########## STEP 3/3 : HTML REPORT ##########\n")
  tryCatch(run_report(CFG),
           error = function(e) cat("   [ERROR] 报告生成失败: ", conditionMessage(e), "\n"))
} else {
  cat("\n[skip] HTML 报告（do_report=FALSE 或缺少 R/03_report.R）\n")
}

cat("\n===== ALL DONE in ",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min =====\n")
cat("output dir:", CFG$out_dir, "\n")
