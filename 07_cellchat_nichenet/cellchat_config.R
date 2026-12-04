# ============================================================
# config.R —— 通用 CellChat pipeline 配置（v2：显式细胞类型名单 + 疾病分组）
#
# 换 rds / 换细胞类型：只需要改本文件
# ============================================================

CFG <- list(

  # ---------------- 输入 ----------------
  seu_file = "/home/argo/谷雨26暑假任务/Immune/merge_fine_anno/seurat_with_SPEM_v4.rds",

  # 细胞类型注释列名（meta.data 中的列）
  ct_col   = "celltype_L2",

  # 用于 CellChat 的 assay
  assay    = "RNA",

  # ---------------- 疾病分组（本次新需求）----------------
  # 疾病/临床分组列名。seurat_with_SPEM_v4.rds 的 Group 列有 7 个取值：
  #   "Advanced cancer" (142594) | "Adjacent normal gastric mucosa" (59453)
  #   "Early cancer" (50256) | "Intestinal Metaplasia" (39750)
  #   "Chronic atrophic gastritis" (28087) | "Normal" (20933)
  #   "Superficial Gastritis" (20875)
  group_col   = "Group",

  # TRUE  = 按疾病分组，每组单独跑一次 CellChat（每组有自己的 csv/ 和 plots/）
  # FALSE = 不分疾病，把所有细胞合在一起跑一次
  split_by    = TRUE,

  # 要分析的疾病组；NULL = 全部都跑。
  # 先跑一个组验证效果（推荐），确认没问题后再改成 NULL 跑全部。
  groups_use  = NULL,          # NULL = 跑全部 7 组；验证阶段曾用 c("Normal")

  # ---------------- 输出 ----------------
  # out_dir/
  #   ├── summary/          # 跨疾病组合并后的汇总 CSV
  #   ├── report.html       # HTML 汇总报告
  #   ├── report_tables/    # 报告里用到的表格（可直接拿去画图）
  #   └── <疾病组>/         # 每个疾病组：csv/ + plots/ + cellchat_object.rds
  # 注意：本次改用 truncatedMean 后重跑，输出到新目录，保留原 triMean 版本结果便于对照
  out_dir  = "/home/argo/谷雨26暑假任务/Immune/cellchat_MAST_triMean",

  # ============================================================
  # 细胞类型 → 大类的【显式映射】
  #
  # 不用正则！直接写细胞类型名，换 rds 时改成新对象里的名字即可。
  # 左边 = meta.data[[ct_col]] 里的确切细胞类型名
  # 右边 = 你给它归的大类（名字随便起，例如中文也行）
  #
  # 规则：
  #   1. focus_groups 指定的大类 = 中心细胞类型（本项目是 MAST）
  #   2. 没写在下面的细胞类型会被自动丢弃（不会混进分析）
  #   3. 想加新类型，照格式加一行即可
  # ============================================================
  celltype_map = c(

    ##### ---- MAST：肥大细胞（focus 组）----
    "LTC4S_MAST"          = "MAST",
    "RPL_MAST"            = "MAST",
    "MYDGF_MAST"          = "MAST",
    "CCL5_MAST"           = "MAST",
    "HSPA1B_MAST"         = "MAST",

    ##### ---- B 细胞 / 浆细胞 ----
    "Naive B cells"       = "B",
    "Activated B cells"   = "B",
    "Memory B cells"      = "B",
    "Atypical memory B cells" = "B",
    "GC B cells"          = "B",
    "CSM B celss"         = "B",
    "IgA_Plasma cells"    = "B",
    "MZB1_Plasma cells"   = "B",
    "matPC"               = "B",

    ##### ---- 上皮细胞 ----
    "IL33_MNC"            = "Epi",
    "Mucous_Neck"         = "Epi",
    "Inflamed_PMC"        = "Epi",
    "PMC"                 = "Epi",
    "SPEM"                = "Epi",
    "Stem cells"          = "Epi",
    "Chief cells"         = "Epi",
    "EEC"                 = "Epi",
    "FABP1_enterocytes"   = "Epi",
    "KRT17_cancer cells"  = "Epi",
    "Parietal"            = "Epi",
    "Goblet"              = "Epi",

    ##### ---- T 细胞 / NK ----
    "CD4_Tn"              = "T_NK",
    "CD4_Treg"            = "T_NK",
    "CD4_TEFF"            = "T_NK",
    "CD4_TRM"             = "T_NK",
    "CD8Tn"               = "T_NK",
    "CD8TEM"              = "T_NK",
    "CD8TCM"              = "T_NK",
    "CD8TRM"              = "T_NK",
    "CD8Tex"              = "T_NK",
    "CD8_TEFF"            = "T_NK",
    "CD8_GZMK_Tex"        = "T_NK",
    "CD8_Prolifer_T"      = "T_NK",
    "CD56dim_NK"          = "T_NK",
    "CD56bright_NK"       = "T_NK",

    ##### ---- 髓系 ----
    "Neutrophils"         = "Myeloid",
    "Monocytes"           = "Myeloid",
    "GPNMB_Mac"           = "Myeloid",
    "VCAN_Mac"            = "Myeloid",
    "FOLR2_Macro"         = "Myeloid",
    "SPP1_TAM"            = "Myeloid",
    "cDC2"                = "Myeloid",
    "mregDC"              = "Myeloid",
    "pDC"                 = "Myeloid",
    "Myo_Mat_transition"  = "Myeloid",

    ##### ---- 基质 / 内皮 / 血管 ----
    "apCAF"               = "Stromal",
    "iCAF_CXCL12"         = "Stromal",
    "CXCL14_myCAF"        = "Stromal",
    "VSTM2A_myCAF"        = "Stromal",
    "mCAF"                = "Stromal",
    "eCAF"                = "Stromal",
    "myoPC"               = "Stromal",
    "SMC"                 = "Stromal",
    "NDUFA4L2_Pericytes"  = "Stromal",
    "Classic_EC"          = "Stromal",
    "Arterial_EC"         = "Stromal",
    "Venous_EC"           = "Stromal",
    "Prolif_EC"           = "Stromal"
  ),

  # 哪几个大类是 focus（中心细胞类型）。所有"以 X 为中心"的分析和报告都围绕它。
  focus_groups = "MAST",

  # 可选：细胞类型合并（把左边的名字改成右边的，合并后视为同一种）
  # 例如 c("Mucous_Neck" = "IL33_MNC")。NULL = 不合并，各亚型单独保留。
  merge_map = NULL,

  # 可选：显式排除的细胞类型
  exclude = NULL,

  # ---------------- 抽样与过滤 ----------------
  # 每种细胞类型最多取多少细胞（防大群主导）
  max_cells_per_type = 1000,
  # 某个疾病组内，某细胞类型少于这个细胞数就不纳入该组的分析
  # （按疾病拆分后稀有类型可能只剩几个细胞，结果不可靠）
  min_cells_per_type = 10,

  # ---------------- 细胞类型过滤/排序（6 点修复 #4 / #5 / #6）----------------
  # focus 大类（MAST 各亚型）用更低门槛纳入，让稀有亚型（HSPA1B/CCL5/MYDGF_MAST）
  # 在细胞数 >= 5 时也能进入分析，从而能出"以它们为中心"的网络图/气泡图（需求 #5）。
  min_cells_focus = 5,

  # 按疾病组额外排除的细胞类型（需求 #4）：Normal 组不该出现癌细胞 / 肠上皮细胞。
  # 仅对该疾病组生效；不会误删 focus 亚型（代码里已排除 focus 类型）。
  exclude_by_group = list(
    "Normal" = c("KRT17_cancer cells", "FABP1_enterocytes")
  ),

  # 细胞类型排序：同大类相邻成块（MAST/Epi/T_NK/Myeloid/B/Stromal），块内按细胞数降序（需求 #6）。
  order_by_group = TRUE,
  group_order    = c("MAST", "Epi", "T_NK", "Myeloid", "B", "Stromal"),

  # ---------------- CellChat 参数 ----------------
  db          = "human",

  # ---- 基因表达聚合方式（本次弱信号修复的关键改动）----
  # 诊断结论（见 diag_weak2.log / diag_fix.log）：
  #   · 本数据每细胞中位基因数仅 900~1000（约为常规 10x 的 1/3），dropout 极重
  #   · CellChat 默认 triMean = (Q1 + 2×中位数 + Q3)/4，基因在细胞类型内检出率
  #     低于 25% 时三项全为 0 → triMean=0 → 通讯概率=0
  #   · 实测 Normal 组 1438 个 signaling 基因里 1369 个（95.2%）triMean 全 0；
  #     2516 个 LR 对只有 12 个（0.5%）有非零概率，最大概率仅 2e-05
  #   · 换成 truncatedMean 后，可用 LR 对 13 → 149（trim=0.1）；mean 可达 839
  # 最终分析按用户要求改回 CellChat 默认 triMean（(Q1+2×中位数+Q3)/4，标准做法）；
  # 弱信号通路（CysLTs 白三烯）在 triMean 下偏保守（检出率<25% 时三项全 0 → prob≈0），
  # 故保留 truncatedMean 结果在 cellchat_MAST_truncMean 目录供对照。
  prob_type   = "triMean",
  # truncatedMean 的截尾比例（仅 truncatedMean 模式生效；triMean 模式忽略此参数）。
  # 本次用回默认 triMean，故设为 NULL（代码内部回退为 0.1，但 triMean 不使用）。
  prob_trim   = NULL,
  min_cells   = 10,           # filterCommunication 最少细胞数
  n_patterns  = 3,

  # computeCommunProb 的 bootstrap 次数（算 LR 级 p 值），最大耗时来源：
  #   耗时 ≈ 组数² × LR 条数 × nboot
  # 注意：nboot 必须是 >=1 的正整数！nboot=0 会触发 CellChat 内部 `1:0` 陷阱
  #   （1:0 == c(1,0)），导致 bootstrap 循环索引越界崩溃（incorrect number of dimensions）。
  #   若要“不要 p 值”，最小也只能取 nboot=1；正式发表级分析建议 nboot=100。
  #   本验证阶段先用 10（快且能给出初步 p 值），确认全链路后再调大。
  nboot       = 10,

  # ---------------- force-keep 受配体（低信号也强制保留）----------------
  # 背景：CellChat 在 filterCommunication(min.cells) 阶段会剔除「支持细胞对数太少」
  #       的 LR 对。弱信号通路（本项目是 CysLTs）会因此从 @net$prob 中消失，
  #       进而在通路级结果 @netP$pathways 里彻底查不到，也不会出现在任何 top-N 图里。
  #
  # 说明：这两条是「非蛋白（代谢物）信号」，配体写作 LTC4-LTC4S，
  #       CellChat 通过 ligand.symbol（ALOX5AP, LTC4S, ALOX5 合成酶基因）来取表达，
  #       所以它们能正常通过 subsetData，真正被剔除是在 filterCommunication。
  #
  # force_keep_lr       : 显式保留的 interaction_name（CellChatDB 原始名字，原样保留）
  # force_keep_pathways : 整条通路下所有 LR 对一并保留（保证通路级聚合完整）
  # 二者取并集；设为 NULL 或 character(0) 即关闭该功能。
  force_keep_lr       = c("LTC4-LTC4S_CYSLTR1", "LTC4-LTC4S_CYSLTR2"),
  force_keep_pathways = "CysLTs",

  # 单独出图 + 单独统计的 LR 对（本次重点关心的那两条）
  highlight_lr    = c("LTC4-LTC4S_CYSLTR1", "LTC4-LTC4S_CYSLTR2"),
  highlight_label = "LTC4 / CysLTs（LTC4-LTC4S → CYSLTR1 / CYSLTR2）",

  # ---------------- 绘图开关 ----------------
  do_network  = TRUE,   # circle 网络图 + hierarchy
  do_chord    = TRUE,   # 弦图
  do_bubble   = TRUE,   # LR 气泡图
  do_heatmap  = TRUE,   # sender-receiver 热图 + signaling role 散点
  do_patterns = TRUE,   # 通信模式分析

  top_n_pathway = 8,
  top_n_bubble  = 60,
  top_n_per_focus = 40,

  # ---------------- 报告 ----------------
  do_report   = TRUE,   # 生成 HTML 汇总报告
  top_n_report = 15,    # 报告里每个 MAST 亚型展示的 top N 互作/配体-受体对
  top_n_pathway_report = 10,

  # ---------------- 输出格式 ----------------
  save_pdf = TRUE,
  save_png = TRUE,
  dpi      = 300,

  # ---------------- Nature 排版（字体/尺寸）----------------
  font_family = "Arial",   # 无衬线（Nature 优先 Arial/Helvetica）；已上传到 ~/.fonts 并由 fontconfig 映射 sans->Arial
  use_ragg    = TRUE,      # TRUE = PNG 用 ragg::agg_png（内嵌 300dpi 物理尺寸 + 字体），FALSE 退回 base png(cairo)

  # ---------------- 其他 ----------------
  seed      = 42,
  overwrite = FALSE    # TRUE = 忽略已有对象重跑；FALSE = 复用已有 rds
)
