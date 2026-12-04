output_dir <- "/home/argo/谷雨26暑假任务/Immune/Epithe/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

library(Seurat)
library(clustree)
library(ggplot2)
seu_epi<-readRDS("/home/argo/谷雨26暑假任务/Immune/Epithe/seu_Epithelial_sub_Peritonium_removed.rds")

# 2. 标准预处理
# 临时把 warn = 2 关掉
options(warn = 0)

seu_epi <- NormalizeData(seu_epi, verbose = FALSE)
seu_epi <- FindVariableFeatures(seu_epi, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
# 删除旧的 scale.data 层
seu_epi[["RNA"]]@layers$scale.data <- NULL

# 重新 Scale
seu_epi <- ScaleData(seu_epi, verbose = FALSE)

# 再跑 PCA
seu_epi <- RunPCA(seu_epi, npcs = 50, verbose = FALSE)



seu_epi <- FindNeighbors(seu_epi, reduction = "harmony", dims = 1:30, verbose = FALSE)
# 先禁用 parallel 后端干扰（关键！）
options(future.globals.maxSize = 8000 * 1024^2)
RhpcBLASctl::blas_set_num_threads(1)  # 避免 BLAS 线程冲突

# 关掉 warnings as errors（如果之前被 options(warn=2) 打开过）
options(warn = 1)

# 或者直接在 Harmony 前加这句
suppressWarnings({
  seu_epi <- RunHarmony(
    seu_epi,
    group.by.vars = c("Datasers_type", "orig.ident"),
    theta         = c("Datasers_type" = 8, "orig.ident" = 2),
    lambda_gamma  = 0.5,
    dims.use      = 1:30,
    max_iter      = 30,
    verbose       = FALSE   # ← 关掉 verbose 减少输出干扰
  )
})

# 跑完后恢复 BLAS 线程（可选）
RhpcBLASctl::blas_set_num_threads(0)  # 0 = 自动检测
# 3. 多分辨率聚类（0.1 ~ 1.5，步长 0.05，使用 epi_res. 前缀）
for (res in seq(0.1, 1.5, by = 0.05)) {
  seu_epi <- FindClusters(seu_epi, resolution = res, cluster.name = paste0("epi_res.", res), verbose = FALSE)
}

# 4. 绘制 clustree
p_clustree <- clustree(seu_epi, prefix = "epi_res.")
print(p_clustree)
ggsave(file.path(output_dir, "Epi_clustree.pdf"), p_clustree, width = 22, height = 28)

# 5. 打印各分辨率 cluster 数量
cat("\n各分辨率 cluster 数量:\n")
for (res in seq(0.1, 1.5, by = 0.05)) {
  col_name <- paste0("epi_res.", res)
  if (col_name %in% colnames(seu_epi@meta.data)) {
    n_clusters <- length(unique(seu_epi@meta.data[[col_name]]))
    cat("res =", res, ":", n_clusters, "\n")
  }
}
# ============================
# 4. CAF marker 基因集
# ============================
caf_markers <- list(
  BMCs = c("MUC6", "TFF2"), #基底腺黏液细胞
  Chief = c("LIPF", "PGA3", "PGA4","PGC"), #主细胞
  Enterocytes = c("FABP1", "APOA1"), #肠上皮细胞
  EECs = c("CHGA", "CHGB","GAST"), #肠内分泌细胞
  Goblet = c("MUC2", "ITLN1","SPINK4","TFF3"), #杯状细胞
  MSCs = c("OLFM4", "EPHB2", "SOX9"),#化生干细胞样细胞
  Parietal = c("ATP4A", "ATP4B"),#壁细胞
  PMCs = c("DPCR1","GKN1","GKN2","MUC5AC", "TFF1"),#胃小凹黏液细胞
  PMC_like = c("SOX4"), #胃小凹黏液样细胞
  Proliferating = c("MKI67"),#增殖细胞
  Precancerous = c("SOX9", "OLFM4", "MUC2", "MKI67")#癌前细胞
)

all_genes <- unique(unlist(caf_markers))
all_genes <- all_genes[all_genes %in% rownames(seu_epi)]

# 一句话 DotPlot
p<-Seurat::DotPlot(seu_epi, features = all_genes, group.by = "epi_res.0.5", assay = "RNA") +
  ggplot2::scale_color_gradientn(colours = c("blue", "cyan", "yellow", "red")) +
  ggplot2::theme_classic() +
  ggplot2::theme(axis.text.x = element_text(angle = 60, hjust = 1))

p

ggsave( "/tmp/infercnv_epi/epi_cluster_res0.3.pdf", p, width = 10, height = 8)

# 3. FindAllMarkers（严格阈值）
# ============================
cat("\n正在运行 FindAllMarkers ...\n")

markers_raw <- FindAllMarkers(seu_epi, only.pos = TRUE,
                              min.pct = 0.25, logfc.threshold = 0.25,
                              verbose = TRUE)
cat("原始差异基因数:", nrow(markers_raw), "\n")

# 过滤（可选，可根据需要调整阈值）
# ============================
markers_all<-markers_raw 

# ============================
# 2. 筛选 cluster 6 的基因
# ============================
markers <- markers_all %>%
  dplyr::filter(
    cluster ==c("17"),
    p_val_adj    < 0.01,
    avg_log2FC   > 1,
    pct.1        > 0.2
  ) %>%
  dplyr::arrange(desc(avg_log2FC))
cat("严格过滤后差异基因数:", nrow(markers), "\n")

if (nrow(markers) == 0) {
  warning("严格过滤后无差异基因，保存原始结果")
  markers <- markers_raw
}
GENE<-markers$gene
GENE
write.csv(markers, file.path(output_dir, "Fibroblast_res0.4_markers.csv"), row.names = FALSE)
cat("✅ 差异分析结果已保存\n")

saveRDS(seu_epi,"/home/argo/谷雨26暑假任务/Immune/Epithe/epi_clean.rds")
#--------INferCNV---------
seu_epi<-readRDS("/home/argo/谷雨26暑假任务/Immune/Epithe/epi_clean.rds")
library(Seurat)
library(infercnv)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
# 2. 设置 ident
Idents(seu_epi) <- "epi_res.0.5"

print(table(Idents(seu_epi)))

epi_sce<-seu_epi
table(Idents(epi_sce))


epi_sce$cnv <- paste0("C",Idents(epi_sce))
table(epi_sce$cnv)
Idents(epi_sce)=epi_sce$cnv

#筛选分析需要的细胞类型
Endothelial <- readRDS("/home/argo/谷雨26暑假任务/Immune/Stromal/EC/seu_EC_annotated.rds")
table(Endothelial$celltype_final)
T<-readRDS("/home/argo/谷雨26暑假任务/Immune/seu_Tcell_final_annotated.rds")
table(T$celltype_T)
# ============================
# 2. 合并多层 layer（Seurat v5 整合对象关键步骤）
# ============================
seu_epi <- JoinLayers(seu_epi, assay = "RNA")
Endothelial <- JoinLayers(Endothelial, assay = "RNA")
T <- JoinLayers(T, assay = "RNA")

# 验证：每个对象应该只剩一个 layer
cat("seu_epi layers:", Layers(seu_epi, assay = "RNA"), "\n")
cat("Endothelial layers:", Layers(Endothelial, assay = "RNA"), "\n")
cat("T layers:", Layers(T, assay = "RNA"), "\n")

# ============================
# 2. 把 v5 Assay 降级为 v4 Assay（关键步骤）
# ============================
seu_epi@assays$RNA      <- as(seu_epi@assays$RNA, Class = "Assay")
Endothelial@assays$RNA  <- as(Endothelial@assays$RNA, Class = "Assay")
T@assays$RNA        <- as(T@assays$RNA, Class = "Assay")

cat("seu_epi RNA assay 类型:", class(seu_epi@assays$RNA), "\n")
cat("Endothelial RNA assay 类型:", class(Endothelial@assays$RNA), "\n")
cat("T RNA assay 类型:", class(T@assays$RNA), "\n")

# ============================
# 3. 提取 counts（用 LayerData，不用 GetAssayData）
# ============================
epi_counts  <- LayerData(seu_epi, assay = "RNA", layer = "counts")
endo_counts <- LayerData(Endothelial, assay = "RNA", layer = "counts")
T_counts    <- LayerData(T, assay = "RNA", layer = "counts")

cat("epi 维度:", dim(epi_counts), "\n")
cat("Endothelial 维度:", dim(endo_counts), "\n")
cat("T 维度:", dim(T_counts), "\n")

# ============================
# 4. 取共同基因
# ============================
ids <- Reduce(base::intersect,
              list(rownames(epi_counts),
                   rownames(endo_counts),
                   rownames(T_counts)))
cat("共同基因数:", length(ids), "\n")

# ============================
# 5. 取子集
# ============================
epi_sub  <- epi_counts[ids, unique(colnames(epi_counts))]
endo_sub <- endo_counts[ids, unique(colnames(endo_counts))]
T_sub    <- T_counts[ids, unique(colnames(T_counts))]

# ============================
# 6. 每组抽样 500 个细胞
# ============================
set.seed(999)
epi_small  <- epi_sub[, sample(colnames(epi_sub), min(500, ncol(epi_sub)))]
sp1_small  <- endo_sub[, sample(colnames(endo_sub), min(500, ncol(endo_sub)))]
rf1_small  <- endo_sub[, sample(colnames(endo_sub), min(500, ncol(endo_sub)))]
sp2_small  <- T_sub[, sample(colnames(T_sub), min(500, ncol(T_sub)))]
rf2_small  <- T_sub[, sample(colnames(T_sub), min(500, ncol(T_sub)))]

cat("抽样后细胞数:\n")
cat("  epi:", ncol(epi_small), "\n")
cat("  spike-1:", ncol(sp1_small), "\n")
cat("  ref-1:", ncol(rf1_small), "\n")
cat("  spike-2:", ncol(sp2_small), "\n")
cat("  ref-2:", ncol(rf2_small), "\n")


# ============================
# 7. 加前缀后组装（确保列名唯一）
# ============================

# 给每个部分的列名加前缀
colnames(epi_small)  <- paste0("epi_",  colnames(epi_small))
colnames(sp1_small)  <- paste0("sp1_",  colnames(sp1_small))
colnames(rf1_small)  <- paste0("rf1_",  colnames(rf1_small))
colnames(sp2_small)  <- paste0("sp2_",  colnames(sp2_small))
colnames(rf2_small)  <- paste0("rf2_",  colnames(rf2_small))

this_dat_sparse <- cbind(epi_small, sp1_small, rf1_small, sp2_small, rf2_small)
cat("总细胞数:", ncol(this_dat_sparse), "\n")

# 验证列名唯一
sum(duplicated(colnames(this_dat_sparse)))  # 应该是 0


# ============================
# 8. 转 dense + 基因注释
# ============================
dat <- as.matrix(this_dat_sparse)
cat("dat 维度:", dim(dat), "\n")

options(warn = 0)
geneInfor <- annoGene(rownames(dat), "SYMBOL", species = "human")
geneInfor <- geneInfor[order(geneInfor$chr, geneInfor$start),
                       c("SYMBOL", "chr", "start", "end")]
geneInfor <- geneInfor[!duplicated(geneInfor$SYMBOL), ]
rownames(geneInfor) <- geneInfor$SYMBOL

dat <- dat[rownames(dat) %in% geneInfor$SYMBOL, ]
dat <- dat[match(geneInfor$SYMBOL, rownames(dat)), ]
stopifnot(all(rownames(dat) == geneInfor$SYMBOL))
cat("对齐后 dat 维度:", dim(dat), "\n")

# ============================
# 9. 构建 groupinfo
# ============================
phe <- epi_sce@meta.data
matched_idx <- match(colnames(epi_small), phe$rawName)
epi_groups <- as.character(phe$cnv[matched_idx])

groupinfo <- data.frame(
  cell_id = colnames(dat),
  group   = c(epi_groups,
              rep("spike-1", ncol(sp1_small)),
              rep("ref-1",   ncol(rf1_small)),
              rep("spike-2", ncol(sp2_small)),
              rep("ref-2",   ncol(rf2_small))),
  stringsAsFactors = FALSE
)

cat("groupinfo 行数:", nrow(groupinfo), "\n")
stopifnot(nrow(groupinfo) == ncol(dat))
cat("分组统计:\n")
print(table(groupinfo$group))

# ============================
# 10. 写文件到 /tmp
# ============================
out_base <- "/tmp/infercnv_epi"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

expFile    <- file.path(out_base, "expFile.txt")
groupFiles <- file.path(out_base, "groupFiles.txt")
geneFile   <- file.path(out_base, "geneFile.txt")
out_dir    <- file.path(out_base, "infercnv_output")

write.table(dat, file = expFile,
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)
write.table(groupinfo, file = groupFiles,
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
write.table(geneInfor, file = geneFile,
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

cat("✅ 三个文件已保存到", out_base, "\n")

# ============================
# 11. 清空旧缓存，跑 inferCNV
# ============================
# 第一次：只跑到 STEP 14，不跑 HMM
system(paste0("rm -rf ", out_dir, "/*"))

infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = expFile,
  annotations_file  = groupFiles,
  delim             = "\t",
  gene_order_file   = geneFile,
  ref_group_names   = c("ref-1", "ref-2")
)

# 只跑到 STEP 14（不含 STEP 15）
infercnv_obj2 <- tryCatch({
  infercnv::run(
    infercnv_obj,
    cutoff            = 0.1,
    out_dir           = out_dir,
    cluster_by_groups = FALSE,
    hclust_method     = "ward.D2",
    plot_steps        = FALSE,
    denoise           = TRUE,
    HMM               = FALSE    # ← 先不跑 HMM
  )
}, error = function(e) {
  cat("STEP 15 崩了，但 STEP 14 已完成\n")
  # 返回已经算好的对象
  return(infercnv_obj)
})

# 然后手动从 STEP 14 的输出跑 HMM
# （需要看你 inferCNV 版本的具体函数）



# ============================================================
# 从 inferCNV STEP 14 结果计算 CNV score → 映射回 Seurat → 找恶性上皮
# 修复版：正确处理 cell_id 格式，避免 gsub 产生 NA
# ============================================================

library(Seurat)
library(ggplot2)
library(pheatmap)
library(dplyr)

# ============================
# 1. 读入 inferCNV 对象（STEP 14 替代）
# ============================
infer_CNV_obj <- readRDS("/tmp/infercnv_epi/infercnv_output/14_invert_log_transform.infercnv_obj")

expr_mat <- infer_CNV_obj@expr.data
cat("expr_mat 维度:", dim(expr_mat), "\n")
cat("前几个值（应围绕 1 波动）:\n")
print(expr_mat[1:4, 1:4])

# ============================
# 2. 计算参照组的上下界
# ============================
ref_idx <- c(
  infer_CNV_obj@reference_grouped_cell_indices$`ref-1`,
  infer_CNV_obj@reference_grouped_cell_indices$`ref-2`
)

ref_expr <- expr_mat[, ref_idx]
ref_mean <- rowMeans(ref_expr)
ref_sd <- apply(ref_expr, 1, sd)

down <- mean(ref_mean) - 2 * mean(ref_sd)
up   <- mean(ref_mean) + 2 * mean(ref_sd)
oneCopy <- up - down

a1 <- down - 2 * oneCopy
a2 <- down - 1 * oneCopy
a3 <- up + 1 * oneCopy
a4 <- up + 2 * oneCopy

cat("down =", round(down, 3), "up =", round(up, 3), "\n")
cat("a2 =", round(a2, 3), "a3 =", round(a3, 3), "\n")

# ============================
# 3. 给每个位点打分（A~F → 0~2分）
# ============================
cnv_score_mat <- as.matrix(expr_mat)

cnv_calls <- cnv_score_mat
cnv_calls[cnv_score_mat > 0 & cnv_score_mat < a2] <- "A"
cnv_calls[cnv_score_mat >= a2 & cnv_score_mat < down] <- "B"
cnv_calls[cnv_score_mat >= down & cnv_score_mat < up] <- "C"
cnv_calls[cnv_score_mat >= up & cnv_score_mat <= a3] <- "D"
cnv_calls[cnv_score_mat > a3 & cnv_score_mat <= a4] <- "E"
cnv_calls[cnv_score_mat > a4] <- "F"

cnv_pts <- cnv_score_mat
cnv_pts[cnv_calls == "A"] <- 2
cnv_pts[cnv_calls == "B"] <- 1
cnv_pts[cnv_calls == "C"] <- 0
cnv_pts[cnv_calls == "D"] <- 1
cnv_pts[cnv_calls == "E"] <- 2
cnv_pts[cnv_calls == "F"] <- 2

# ============================
# 4. 计算每个细胞的 CNV score
# ============================
cell_cnv_score <- colSums(cnv_pts)
cell_cnv_df <- data.frame(
  cell_id = names(cell_cnv_score),
  cnv_score = cell_cnv_score,
  stringsAsFactors = FALSE
)

cat("CNV score 统计:\n")
print(summary(cell_cnv_df$cnv_score))

# ============================
# 5. 读入 groupinfo
# ============================
groupinfo <- read.table(
  "/tmp/infercnv_epi/groupFiles.txt",
  sep = "\t", col.names = c("cell_id", "group")
)

groupinfo_with_score <- merge(groupinfo, cell_cnv_df, by = "cell_id", all.x = TRUE)

# ============================
# 6. 映射回 epi_sce@meta.data（修复核心）
# ============================
# ============================
# 6. 映射回 epi_sce@meta.data（修复：用行名匹配）
# ============================

# 清除旧列
epi_sce@meta.data$cnv_score <- NULL

# cell_cnv_df$cell_id 就是 expr_mat / infercnv 用的 barcode
# epi_sce 的行名也是 barcode（Seurat 默认）
head(rownames(epi_sce@meta.data))
head(cell_cnv_df$cell_id)

# 直接用行名匹配
matched_idx <- match(rownames(epi_sce@meta.data), cell_cnv_df$cell_id)
epi_sce@meta.data$cnv_score <- cell_cnv_df$cnv_score[matched_idx]

cat("映射结果:\n")
cat("  非 NA:", sum(!is.na(epi_sce@meta.data$cnv_score)), "\n")
cat("  NA:    ", sum(is.na(epi_sce@meta.data$cnv_score)), "\n")

# 如果还是 0，再试：cell_cnv_df$cell_id 可能带 epi_ 前缀
if (sum(!is.na(epi_sce@meta.data$cnv_score)) == 0) {
  cat("尝试去掉 epi_ 前缀再匹配...\n")
  matched_idx2 <- match(
    rownames(epi_sce@meta.data),
    gsub("^epi_", "", cell_cnv_df$cell_id)
  )
  epi_sce@meta.data$cnv_score <- cell_cnv_df$cnv_score[matched_idx2]
  cat("  非 NA:", sum(!is.na(epi_sce@meta.data$cnv_score)), "\n")
}

# ============================
# 7. 箱线图（用 theme_minimal 替代 theme_base）
# ============================
# ============================
# 7.5 epi 内部按 cluster 的箱线图
# ============================
# 确认 cluster 列存在
cluster_col <- "epi_res.0.5"

if (cluster_col %in% colnames(epi_sce@meta.data)) {
  
  # 只取 epi 细胞中有 cnv_score 的
  epi_meta <- epi_sce@meta.data[!is.na(epi_sce@meta.data$cnv_score), ]
  
  # 把 cluster 列取出来
  epi_meta$cluster <- epi_meta[[cluster_col]]
  
  p_box_epi_cluster <- ggplot(epi_meta, aes(x = cluster, y = cnv_score, fill = cluster)) +
    geom_boxplot() +
    theme_minimal() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Epi Cluster", y = "CNV Score", title = "CNV Score by Epi Cluster (Boxplot)")
  ggsave(
    filename = "/tmp/infercnv_epi/cnv_score_all_cells.png",
    plot = p_box_epi_cluster,
    width = 12,
    height = 6,
    dpi = 150
  )
  
} else {
  cat("⚠️ cluster_col 不在 meta.data 中\n")
}

# ============================
# 7.6 所有细胞 CNV score 箱线图（epi 按 cluster 拆分 + Endo + T）
# ============================

# ============================
# 7.6 所有细胞 CNV score 箱线图（修复版）
# ============================

# 1. 从 groupinfo_with_score 里取所有细胞的 cnv_score 和分组
all_cells_df <- groupinfo_with_score[, c("cell_id", "group_label", "cnv_score")]
head(all_cells_df)

# 2. 准备 epi cluster 信息
#    关键：epi_sce 的行名是 "XXX"
#    all_cells_df 里 epi 的 cell_id 是 "epi_XXX"（带前缀）
#    → 给 epi_cluster_df 的 cell_id 也加上 "epi_" 前缀，才能 merge 上
epi_cluster_df <- data.frame(
  cell_id = paste0("epi_", rownames(epi_sce@meta.data)),
  epi_cluster = epi_sce@meta.data[[cluster_col]],
  stringsAsFactors = FALSE
)
head(epi_cluster_df)

# 3. 合并（现在两边 cell_id 格式一致了）
all_cells_df <- merge(all_cells_df, epi_cluster_df, by = "cell_id", all.x = TRUE)

# 验证：epi_cluster 有多少非 NA
cat("epi_cluster 非 NA:", sum(!is.na(all_cells_df$epi_cluster)), "\n")
cat("display_group 分布:\n")
print(table(all_cells_df$display_group, useNA = "ifany"))

# 4. 创建展示用分组列
all_cells_df$display_group <- ifelse(
  all_cells_df$group_label == "epi",
  paste0("epi_", all_cells_df$epi_cluster),
  all_cells_df$group_label
)

# 5. 排序因子
epi_levels <- sort(unique(all_cells_df$display_group[grepl("^epi_", all_cells_df$display_group)]))
all_cells_df$display_group <- factor(
  all_cells_df$display_group,
  levels = c(epi_levels, "Endo", "T")
)

# 6. 画箱线图（直接存文件，不 print）
p_all <- ggplot(all_cells_df, aes(x = display_group, y = cnv_score, fill = display_group)) +
  geom_boxplot() +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold")
  ) +
  labs(
    x = "Cell Group / Cluster",
    y = "CNV Score",
    title = "CNV Score Across All Cells (Epi Clusters + Endo + T)"
  )

ggsave(
  filename = "/tmp/infercnv_epi/cnv1_score_all_cells.png",
  plot = p_all,
  width = 12,
  height = 6,
  dpi = 150
)
cat("✅ 图已保存到 /tmp/infercnv_epi/cnv_score_all_cells.png\n")

# 7. 统计摘要
cat("\n========== 各组 CNV score 中位数 ==========\n")
print(aggregate(cnv_score ~ display_group, data = all_cells_df, FUN = median))
# ============================
# 8. 按 cluster 计算平均 CNV score（base R，无 dplyr 依赖）
# ============================
cluster_col <- "epi_res.0.5"

meta_clean <- epi_sce@meta.data[!is.na(epi_sce@meta.data$cnv_score), ]
cat("\nmeta_clean 行数:", nrow(meta_clean), "\n")

if (nrow(meta_clean) > 0 && cluster_col %in% colnames(meta_clean)) {
  
  cluster_cnv <- aggregate(
    formula = cnv_score ~ meta_clean[[cluster_col]],
    data = meta_clean,
    FUN = mean
  )
  colnames(cluster_cnv) <- c("cluster", "mean_cnv_score")
  cluster_cnv <- cluster_cnv[order(cluster_cnv$mean_cnv_score, decreasing = TRUE), ]
  
  cat("\n========== 各 cluster 平均 CNV score ==========\n")
  print(cluster_cnv)
  
  p_cluster <- ggplot(cluster_cnv, aes(x = cluster, y = mean_cnv_score, fill = mean_cnv_score)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "blue", high = "red") +
    theme_minimal() +
    labs(x = "Cluster", y = "Mean CNV Score", title = "CNV Score by Epi Cluster") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p_cluster)
  
} else {
  cat("⚠️ 条件不满足，跳过 cluster 分析\n")
  cat("  meta_clean 行数:", nrow(meta_clean), "\n")
  cat("  cluster_col 是否存在:", cluster_col %in% colnames(epi_sce@meta.data), "\n")
  cat("  可用列名:\n")
  print(colnames(epi_sce@meta.data))
}

# ============================
# 9. 画高 CNV epi 细胞的热图
# ============================
epi_in_group <- groupinfo[groupinfo$group == "epi", "cell_id"]
epi_cnv_all <- cell_cnv_df[cell_cnv_df$cell_id %in% epi_in_group, ]
epi_cnv_all <- epi_cnv_all[order(epi_cnv_all$cnv_score, decreasing = TRUE), ]

# 取前 200 个（或所有，如果不足 200）
n_top <- min(200, nrow(epi_cnv_all))
top_ids <- epi_cnv_all$cell_id[1:n_top]

# 匹配 expr_mat 的列名
top_barcodes <- intersect(top_ids, colnames(expr_mat))

if (length(top_barcodes) > 0) {
  heatmap_expr <- expr_mat[, top_barcodes, drop = FALSE]
  
  # 按染色体排序
  geneFile <- "/tmp/infercnv_epi/geneFile.txt"
  gene_df <- read.table(geneF)
}                
                        
                        
                        
  # ============================================================
  # 分别提取 Chif-BMCs 和 Mixed → 独立重新聚类
  # 修复策略：从 raw counts 重建干净 Seurat 对象，彻底避开 Assay5 问题
  # ============================================================
  
  library(Seurat)
  library(clustree)
  library(ggplot2)
  
  output_dir <- "/home/argo/谷雨26暑假任务/Immune/Epithe"
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # ============================================================
  # 函数：从干净 counts 重建子集并做完整流程
  # ============================================================
  run_subset_clustering_clean <- function(seu_obj, subset_name, output_dir) {
    
    cat("\n========== 处理:", subset_name, "==========\n")
    
    # 1. 获取目标细胞的 barcode
    cells <- WhichCells(seu_obj, ident = subset_name)
    cat("目标细胞数:", length(cells), "\n")
    
    # 2. 从原始 counts 提取子集（用 LayerData 而非 slot）
    #    这是最安全的取法，适用于 Seurat v5
    raw_counts <- LayerData(seu_obj, assay = "RNA", layer = "counts")
    cat("raw_counts 维度:", dim(raw_counts), "\n")
    
    # 只取目标细胞的列
    sub_counts <- raw_counts[, cells, drop = FALSE]
    cat("sub_counts 维度:", dim(sub_counts), "\n")
    
    # 3. ★★★ 用干净的 counts 从零新建 Seurat 对象 ★★★
    #    这样完全绕开 Assay5，得到一个全新的 Assay 对象
    seu_sub <- CreateSeuratObject(
      counts = sub_counts,
      project = subset_name
    )
    cat("新建 Seurat 对象完成，细胞数:", ncol(seu_sub), "基因数:", nrow(seu_sub), "\n")
    
    # 确认 assay 类型（应该是 Assay，不是 Assay5）
    cat("RNA assay 类型:", class(seu_sub@assays$RNA), "\n")
    
    # 4. Normalize
    seu_sub <- NormalizeData(seu_sub, verbose = FALSE)
    cat("Normalize 完成\n")
    
    # 5. FindVariableFeatures
    seu_sub <- FindVariableFeatures(seu_sub, selection.method = "vst",
                                    nfeatures = 2000, verbose = FALSE)
    cat("高变基因数:", length(VariableFeatures(seu_sub)), "\n")
    
    # 6. Scale
    seu_sub <- ScaleData(seu_sub, verbose = FALSE)
    cat("Scale 完成\n")
    
    # 7. PCA
    seu_sub <- RunPCA(seu_sub, npcs = 50, verbose = FALSE)
    cat("PCA 完成\n")
    
    # 8. 多分辨率聚类 (0.05 ~ 1.0, 步长 0.05)
    res_seq <- seq(0.05, 1.0, by = 0.05)
    for (res in res_seq) {
      cluster_name <- paste0("res.", res)
      seu_sub <- FindNeighbors(seu_sub, reduction = "pca",
                               dims = 1:30, verbose = FALSE)
      seu_sub <- FindClusters(seu_sub, resolution = res,
                              cluster.name = cluster_name, verbose = FALSE)
    }
    cat("多分辨率聚类完成\n")
    
    # 9. clustree
    p_tree <- clustree(seu_sub, prefix = "res.")
    print(p_tree)
    safe_name <- gsub("-", "_", subset_name)
    ggsave(file.path(output_dir, paste0("clustree_", safe_name, ".pdf")),
           p_tree, width = 20, height = 24)
    ggsave(file.path(output_dir, paste0("clustree_", safe_name, ".png")),
           p_tree, width = 20, height = 24, dpi = 150)
    
    # 10. 打印各分辨率 cluster 数量
    cat("\n各分辨率 cluster 数量:\n")
    for (res in res_seq) {
      col_name <- paste0("res.", res)
      if (col_name %in% colnames(seu_sub@meta.data)) {
        n_cl <- length(unique(seu_sub@meta.data[[col_name]]))
        cat("  res =", res, ":", n_cl, "\n")
      }
    }
    
    # 11. UMAP（默认 res.0.3）
    chosen_res <- "res.0.3"
    if (!chosen_res %in% colnames(seu_sub@meta.data)) {
      chosen_res <- paste0("res.", res_seq[1])
    }
    seu_sub <- RunUMAP(seu_sub, reduction = "pca",
                       dims = 1:30, verbose = FALSE)
    Idents(seu_sub) <- chosen_res
    
    p_umap <- DimPlot(seu_sub, reduction = "umap",
                      label = TRUE, pt.size = 0.5, repel = TRUE) +
      ggtitle(paste0(subset_name, " (", chosen_res, ")")) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    print(p_umap)
    ggsave(file.path(output_dir, paste0("umap_", safe_name, "_", chosen_res, ".pdf")),
           p_umap, width = 8, height = 8)
    ggsave(file.path(output_dir, paste0("umap_", safe_name, "_", chosen_res, ".png")),
           p_umap, width = 8, height = 8, dpi = 150)
    
    # 12. 保存
    saveRDS(seu_sub, file.path(output_dir,
                               paste0("seu_epi_", safe_name, "_clustered.rds")))
    cat("✅ ", subset_name, "聚类完成并保存\n")
    
    return(seu_sub)
  }
  
  # ============================================================
  # 检查亚群是否存在
  # ============================================================
  target_groups <- c("Chif-BMCs", "Mixed")
  
  for (g in target_groups) {
    if (!(g %in% unique(seu_epi$celltype_epi))) {
      cat("⚠️", g, "不在 celltype_epi 中\n")
      cat("可用类型:\n")
      print(unique(seu_epi$celltype_epi))
    }
  }
  
  # ============================================================
  # 分别跑 Chif-BMCs 和 Mixed
  # ============================================================
  
  cat("\n>>> 开始处理 Chif-BMCs <<<\n")
  seu_ChifBMCs <- run_subset_clustering_clean(seu_epi, "Chif-BMCs", output_dir)
  
  cat("\n>>> 开始处理 Mixed <<<\n")
  seu_Mixed <- run_subset_clustering_clean(seu_epi, "Mixed", output_dir)
  
  cat("\n========== ✅ 全部完成 ==========\n")
  cat("输出文件在:", output_dir, "\n")
  cat("  - seu_epi_Chif_BMCs_clustered.rds\n")
  cat("  - seu_epi_Mixed_clustered.rds\n")
  cat("  - clustree_Chif_BMCs.pdf/png\n")
  cat("  - clustree_Mixed.pdf/png\n")
  cat("====================================\n")
  
  
  
  caf_markers <- list(
    BMCs = c("MUC6", "TFF2"), #基底腺黏液细胞
    Chief = c("LIPF", "PGA3", "PGA4","PGC"), #主细胞
    Enterocytes = c("FABP1", "APOA1"), #肠上皮细胞
    EECs = c("CHGA", "CHGB","GAST"), #肠内分泌细胞
    Goblet = c("MUC2", "ITLN1","SPINK4","TFF3"), #杯状细胞
    MSCs = c("OLFM4", "EPHB2", "SOX9"),#化生干细胞样细胞
    IM =c("OLFM4","CDX2","LGR5","SOX9","ASCL2"),
    Parietal = c("ATP4A", "ATP4B"),#壁细胞
    PMCs = c("DPCR1","GKN1","GKN2","MUC5AC", "TFF1"),#胃小凹黏液细胞
    PMC_like = c("SOX4"), #胃小凹黏液样细胞
    Proliferating = c("MKI67"),#增殖细胞
    Precancerous = c("SOX9", "OLFM4", "MUC2", "MKI67"),#癌前细胞
    Cancer =c("CEACAM5", "CEACAM6", "MSLN", "SPP1", "MUC4", "MUC5B", "TRIM29", "EPCAM", "KRT8", "KRT18", "CDH1","CD44", "ONECUT2","DKK1","CCNE1","TK1m","MMP7","S100A10","LGALS4"),
    Gastrin_G_cells=c("GAST","CHGA","GHRL","IL8","CXCL3","TMEM2")
  )
  table(seu_mixed_recluster$res.0.3)
  all_genes <- unique(unlist(caf_markers))
  all_genes <- all_genes[all_genes %in% rownames(seu_epi_clean)]
  # ============================
  # 1. 指定细胞类型顺序（按你要求的顺序）
  # ============================
  cell_order <- c(
    "Chief",
    "Enterocytes",
    "EECs",
    "Goblet",
    "IM",
    "Parietal",
    "PMCs",
    "PMC_like",
    "Proliferating",
    "MSCs_CancerPre",
    "Early_MSCs",
    "Gastrin_G_cells"
  )
  
  # 确认哪些在当前对象中存在
  present_types <- cell_order[cell_order %in% levels(seu_epi_clean$celltype_epi_refined)]
  cat("当前存在的细胞类型:\n")
  print(present_types)
  # 3. 设置 celltype 因子水平（控制 DotPlot 的 x 轴顺序）
  # ============================
  seu_epi_clean$celltype_epi_refined <- factor(
    seu_epi_clean$celltype_epi_refined,
    levels = present_types
  )
  
  # ============================
  # 4. 画 DotPlot
  # ============================
  p <- suppressWarnings({
    Seurat::DotPlot(
      seu_epi_clean,
      features  = all_genes,
      group.by  = "celltype_epi_refined",
      assay     = "RNA",
      scale     = TRUE    # 按行 z-score 标准化，颜色更直观
    ) +
      ggplot2::scale_color_gradientn(
        colours = c("blue", "cyan", "yellow", "red"),
        name    = "Scaled expression"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        axis.text.x = element_text(angle = 60, hjust = 1, size = 9),
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text  = element_text(size = 8),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 14)
      ) +
      ggplot2::ggtitle("Marker Genes Across 14 Epithelial Subtypes")
  })
  
  print(p)
  
  # ============================
  # 5. 保存
  # ============================
  output_dir <- "/home/argo/谷雨26暑假任务/Immune/Epithe"
  
  ggsave(file.path(output_dir, "DotPlot_14subtypes.pdf"),
         p, width = 22, height = 10, dpi = 150)
  ggsave(file.path(output_dir, "DotPlot_14subtypes.png"),
         p, width = 22, height = 10, dpi = 300)
  
  cat("✅ DotPlot 已保存 (PDF + PNG)\n")
  cat("\n========== ✅ 完成 ==========\n")

    # 3. FindAllMarkers（严格阈值）
  # ============================
  cat("\n正在运行 FindAllMarkers ...\n")
  Idents(seu_mixed)<-"res.0.2"
  markers_raw <- FindAllMarkers(seu_mixed, only.pos = TRUE,
                                min.pct = 0.25, logfc.threshold = 0.25,
                                verbose = TRUE)
  cat("原始差异基因数:", nrow(markers_raw), "\n")
  
  # 过滤（可选，可根据需要调整阈值）
  # ============================
  markers_all<-markers_raw 
  
  # ============================
  # 2. 筛选 cluster 6 的基因
  # ============================
  markers <- markers_all %>%
    dplyr::filter(
      cluster ==c("4"),
      p_val_adj    < 0.01,
      avg_log2FC   > 1,
      pct.1        > 0.2
    ) %>%
    dplyr::arrange(desc(avg_log2FC))
  cat("严格过滤后差异基因数:", nrow(markers), "\n")
  markers$gene
  if (nrow(markers) == 0) {
    warning("严格过滤后无差异基因，保存原始结果")
    markers <- markers_raw
  }
  GENE<-markers$gene
  GENE
  write.csv(markers, file.path(output_dir, "Fibroblast_res0.4_markers.csv"), row.names = FALSE)
  cat("✅ 差异分析结果已保存\n")
  
  
  # ============================================================
  # 唯一关键修复：build_map 里强制 as.character()
  # ============================================================
  
  library(Seurat)
  library(dplyr)
  
  output_dir <- "/home/argo/谷雨26暑假任务/Immune/Epithe"
  
  # ============================
  # 0. 加载
  # ============================
  seu_Mixed_annotated         <- readRDS(file.path(output_dir, "seu_mixed_annotated.rds"))
  seu_mixed_recluster_annotated <- readRDS(file.path(output_dir, "seu_mixed_recluster_annotated.rds"))
  seu_ChifBMCs_annotated     <- readRDS(file.path(output_dir, "seu_ChifBMCs_annotated.rds"))
  
  
# 7. 保存
# ============================
  # ============================================================
  # 1. 统一 PMC → PMCs
  # ============================================================
  seu_epi_clean$celltype_epi_refined <- gsub("^PMC$", "PMCs", 
                                             seu_epi_clean$celltype_epi_refined)
  
  # 转回 factor
  seu_epi_clean$celltype_epi_refined <- factor(seu_epi_clean$celltype_epi_refined)
  
  # 确认
  cat("修改后分布:\n")
  print(sort(table(seu_epi_clean$celltype_epi_refined), decreasing = TRUE))
  
  # 设置 ident
  Idents(seu_epi_clean) <- "celltype_epi_refined"
        saveRDS(seu_epi_clean, file.path(output_dir, "seu_epi_refined_final.rds"))
        cat("\n✅ 整合完成，已保存为 seu_epi_refined_final.rds\n")
        
        # ============================
        # 8. UMAP 对比
        # ============================
        library(ggplot2)
        library(cowplot)
        epi_colors <- c(
          Early_MSCs                 = "#f7932d",  # 砖红/暗红
          Chief                  = "#ed3e2e",  # 深橙
          EECs                   = "#0d0887",  # 粉紫/洋红偏粉，单独远端簇可用
          Enterocytes            = "#726869",  # 深绿
          Gastrin_G_cells        = "#bebebe",  # 深紫蓝
          Goblet                 = "#79bb56",  # 亮橙
          IM                     = "#139ed3",  # 深紫
          MSCs_CancerPre                   = "#ffd700",  # 中蓝，和 BMCs 深蓝有区别
          Parietal               = "#6ccc06",  # 青绿/深绿松
          PMC_like               = "#7030a0",  # 浅紫蓝
          PMCs                   = "#ec347c",  # 稍深蓝绿感，和 BMCs/MIsc 区分
          Proliferating          = "#4472c4"  # 亮红

        )
        p_old <- DimPlot(seu_epi_clean, reduction = "umap", group.by = "celltype_epi",
                         label = TRUE, pt.size = 0.3, repel = TRUE) +
          ggtitle("Original celltype_epi")
        
        p_new <- DimPlot(seu_epi_clean, reduction = "umap", group.by = "celltype_epi_refined",
                         cols=epi_colors,label = FALSE, pt.size = 1.5, repel = TRUE) +
          ggtitle("Epithelial_celltype")
        p_new
        ggsave(file.path(output_dir, "UMAP_original_vs_refined.pdf"),
               plot_grid(p_old, p_new, ncol = 2), width = 24, height = 10, dpi = 150)
        ggsave(file.path(output_dir, "new UMAP_original_vs_refined.pdf"),
              p_new , width = 24, height = 10, dpi = 150)
        cat("✅ UMAP 对比图已保存\n")
        
    
        
        
        
        # 确认
        cat("=== Mixed_filtered ===\n")
        print(table(seu_Mixed_filtered$celltype))
        cat("\n=== ChifBMCs_annotated ===\n")
        print(table(seu_ChifBMCs_annotated$celltype))
        cat("\n=== Mixed_annotated ===\n")
        print(table(seu_Mixed_annotated$celltype))
        cat("\n=== mixed_recluster_annotated ===\n")
        print(table(seu_mixed_recluster_annotated$celltype))
        
        # ============================
        # 1. 辅助函数
        # ============================
        strip_prefix <- function(x) {
          gsub("^(epi_|sp1_|rf1_|sp2_|rf2_|.*_)", "", x)
        }
        
        build_map <- function(obj, celltype_col = "celltype") {
          # 用 colnames 做 cell_id（最可靠）
          data.frame(
            cell_id  = colnames(obj),
            celltype = as.character(obj@meta.data[[celltype_col]]),
            stringsAsFactors = FALSE
          )
        }
        
        # ============================
        # 2. 构建各层映射表（按优先级从低到高）
        #    后映射的覆盖先映射的
        # ============================
        
        # ---- 第1层：Mixed → Mixed_filtered ----
        map_mixed_filtered <- build_map(seu_Mixed_filtered)
        cat("\n[Map1] Mixed_filtered 细胞数:", nrow(map_mixed_filtered))
        cat("  类型:", paste(unique(map_mixed_filtered$celltype), collapse = ", "), "\n")
        
        # ---- 第2层：ChifBMCs → ChifBMCs_annotated ----
        map_chif <- build_map(seu_ChifBMCs_annotated)
        cat("[Map2] ChifBMCs_annotated 细胞数:", nrow(map_chif))
        cat("  类型:", paste(unique(map_chif$celltype), collapse = ", "), "\n")
        
        # ---- 第3层：ChifBMCs 的 Mixed → Mixed_annotated ----
        map_mixed_anno <- build_map(seu_Mixed_annotated)
        cat("[Map3] Mixed_annotated 细胞数:", nrow(map_mixed_anno))
        cat("  类型:", paste(unique(map_mixed_anno$celltype), collapse = ", "), "\n")
        
        # ---- 第4层：Mixed_annotated 的 Mixed → mixed_recluster_annotated ----
        map_recluster <- build_map(seu_mixed_recluster_annotated)
        cat("[Map4] mixed_recluster_annotated 细胞数:", nrow(map_recluster))
        cat("  类型:", paste(unique(map_recluster$celltype), collapse = ", "), "\n")
        
        # ============================
        # 3. 按优先级合并映射（4 > 3 > 2 > 1）
        #    用 named list，后者覆盖前者
        # ============================
        all_maps <- list(
          map_mixed_filtered,   # 优先级最低
          map_chif,
          map_mixed_anno,
          map_recluster           # 优先级最高
        )
        
        combined <- list()
        for (m in all_maps) {
          for (i in seq_len(nrow(m))) {
            combined[[m$cell_id[i]]] <- m$celltype[i]
          }
        }
        
        combined_df <- data.frame(
          cell_id  = names(combined),
          celltype = unlist(combined),
          stringsAsFactors = FALSE
        )
        
        cat("\n合并后唯一 cell_id 数:", nrow(combined_df), "\n")
        cat("最终类型分布:\n")
        print(table(combined_df$celltype))
        
        # ============================
        # 4. 初始化 seu_epi 新列（character）
        # ============================
        seu_epi$celltype_epi_refined <- as.character(seu_epi$celltype_epi)
        
        cat("\n初始分布:\n")
        print(table(seu_epi$celltype_epi_refined, useNA = "ifany"))
        
        # ============================
        # 5. 映射（只覆盖成功匹配的）
        # ============================
        epi_barcodes <- colnames(seu_epi)
        m <- match(epi_barcodes, combined_df$cell_id)
        
        n_mapped <- sum(!is.na(m))
        cat("\n成功映射:", n_mapped, "/", length(epi_barcodes), "\n")
        
        seu_epi$celltype_epi_refined[!is.na(m)] <- combined_df$celltype[m[!is.na(m)]]
        
        cat("\n映射后分布（含未覆盖）:\n")
        print(table(seu_epi$celltype_epi_refined, useNA = "ifany"))
        
        # ============================
        # ============================
        # 6. 处理未覆盖的细胞（区分"从未提取"和"被删除的 cluster"）
        # ============================
        
        not_mapped <- is.na(m)
        
        # 哪些原始类型被提取过做精细注释？
        extracted_types <- c("Mixed", "Chif-BMCs")
        
        # 情况 A：从未被提取的细胞 → 保持原值（已经在初始化时赋值了）
        never_extracted <- !(seu_epi$celltype_epi %in% extracted_types)
        cat("从未被提取（保留原值）:", sum(never_extracted), "\n")
        
        # 情况 B：被提取过但未匹配上 → 被删除的 cluster → 应该移除
        extracted_and_not_mapped <- not_mapped & (seu_epi$celltype_epi %in% extracted_types)
        cat("被提取但未匹配（被删除的 cluster，将移除）:", sum(extracted_and_not_mapped), "\n")
        
        # 情况 C：被提取且成功匹配 → 已用精细注释覆盖
        extracted_and_mapped <- !not_mapped & (seu_epi$celltype_epi %in% extracted_types)
        cat("被提取且成功匹配（精细注释覆盖）:", sum(extracted_and_mapped), "\n")
        
        # 最终保留的细胞
        cells_to_keep <- never_extracted | !not_mapped
        seu_epi_clean <- seu_epi[, cells_to_keep]
        
        cat("\n最终保留细胞数:", ncol(seu_epi_clean), "\n")
        cat("移除的细胞数:", sum(!cells_to_keep), "\n")
        
        # ============================
        # 7. 统一命名：PMC → PMCs
        # ============================
        seu_epi_clean$celltype_epi_refined <- gsub("^PMC$", "PMCs", 
                                                   seu_epi_clean$celltype_epi_refined)
        
        # ============================
        # 8. 转回 factor
        # ============================
        seu_epi_clean$celltype_epi_refined <- factor(seu_epi_clean$celltype_epi_refined)
        # 1️⃣ 转 character（防止 factor 报错）
        seu_epi_clean$celltype_epi_refined <- as.character(seu_epi_clean$celltype_epi_refined)
        
        # 2️⃣ BMCs → GMCs_OLFM4
        seu_epi_clean$celltype_epi_refined[seu_epi_clean$celltype_epi_refined == "BMCs"] <- "GMCs_OLFM4"
        seu_epi_clean$celltype_epi_refined[seu_epi_clean$celltype_epi_refined == "MSCs"] <- "MSCs_CancerPre"
        seu_epi_clean$celltype_epi_refined[seu_epi_clean$celltype_epi_refined == "Cancer"] <- "Early_MSCs"
        # 3️⃣ 删除 Mixed 细胞
        seu_epi_clean <- seu_epi_clean[, seu_epi_clean$celltype_epi_refined != "Mixed"]
        # 3️⃣ 删除Precancerous细胞
        seu_epi_clean <- seu_epi_clean[, seu_epi_clean$celltype_epi_refined != "Precancerous"]
        seu_epi_clean <- seu_epi_clean[, seu_epi_clean$celltype_epi_refined != "BMCs"]
        seu_epi_clean <- seu_epi_clean[, seu_epi_clean$celltype_epi_refined != "Transitional_Epithelial"]
        # 4️⃣ 转回 factor
        seu_epi_clean$celltype_epi_refined <- factor(seu_epi_clean$celltype_epi_refined)
        
        # ============================
        # 9. 验证
        # ============================
        cat("\n========== 最终分布 ==========\n")
        final_tbl <- sort(table(seu_epi_clean$celltype_epi_refined), decreasing = TRUE)
        print(final_tbl)
        cat("\nNA 数量:", sum(is.na(seu_epi_clean$celltype_epi_refined)), "\n")
        saveRDS(seu_epi_clean, "/home/argo/谷雨26暑假任务/Immune/Epithe/seu_epi_clean_final.rds")
        
        Idents(seu_epi_clean)<-"celltype_epi_refined"
        markers_raw <- FindAllMarkers(seu_epi_clean, only.pos = TRUE,
                                      min.pct = 0.25, logfc.threshold = 0.25,
                                      verbose = TRUE)
        cat("原始差异基因数:", nrow(markers_raw), "\n")
        
        # 过滤（可选，可根据需要调整阈值）
        # ============================
        markers_all<-markers_raw 
        
        # ============================
        # 2. 筛选 cluster 6 的基因
        # ============================
        markers <- markers_all %>%
          dplyr::filter(
            cluster ==c("GMCs_OLFM4"),
            p_val_adj    < 0.01,
            avg_log2FC   > 1,
            pct.1        > 0.2
          ) %>%
          dplyr::arrange(desc(avg_log2FC))
        cat("严格过滤后差异基因数:", nrow(markers), "\n")
        markers$gene
        if (nrow(markers) == 0) {
          warning("严格过滤后无差异基因，保存原始结果")
          markers <- markers_raw
        }
        GENE<-markers$gene
        GENE
        
#---------------------
#提取Chief和PMCs细胞
        # ============================================================
        # 从 seu_epi_clean 提取 Chief / PMCs → 干净 counts 重建 → 重聚类
        # 完全绕开 Assay5，Seurat v5 兼容
        # ============================================================
        
        library(Seurat)
        library(clustree)
        library(ggplot2)
        
        output_dir <- "/home/argo/谷雨26暑假任务/Immune/Epithe"
        dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
        
        # ============================================================
        # 函数：从干净 counts 重建子集并做完整流程
        # ============================================================
        run_subset_clustering_clean <- function(seu_obj, subset_name, output_dir) {
          
          cat("\n========== 处理:", subset_name, "==========\n")
          
          # 1. 获取目标细胞的 barcode
          cells <- WhichCells(seu_obj, ident = subset_name)
          cat("目标细胞数:", length(cells), "\n")
          
          # 2. 从原始 counts 提取子集（LayerData，Seurat v5 安全）
          raw_counts <- LayerData(seu_obj, assay = "RNA", layer = "counts")
          cat("raw_counts 维度:", dim(raw_counts), "\n")
          
          # 只取目标细胞的列
          sub_counts <- raw_counts[, cells, drop = FALSE]
          cat("sub_counts 维度:", dim(sub_counts), "\n")
          
          # 3. ★ 用干净的 counts 从零新建 Seurat 对象（完全绕开 Assay5）
          seu_sub <- CreateSeuratObject(
            counts = sub_counts,
            project = subset_name
          )
          cat("新建 Seurat 对象完成，细胞数:", ncol(seu_sub), "基因数:", nrow(seu_sub), "\n")
          cat("RNA assay 类型:", class(seu_sub@assays$RNA), "\n")
          
          # 4. Normalize
          seu_sub <- NormalizeData(seu_sub, verbose = FALSE)
          cat("Normalize 完成\n")
          
          # 5. FindVariableFeatures
          seu_sub <- FindVariableFeatures(seu_sub, selection.method = "vst",
                                          nfeatures = 2000, verbose = FALSE)
          cat("高变基因数:", length(VariableFeatures(seu_sub)), "\n")
          
          # 6. Scale
          seu_sub <- ScaleData(seu_sub, verbose = FALSE)
          cat("Scale 完成\n")
          
          # 7. PCA
          seu_sub <- RunPCA(seu_sub, npcs = 50, verbose = FALSE)
          cat("PCA 完成\n")
          
          # 8. 多分辨率聚类 (0.05 ~ 1.0, 步长 0.05)
          res_seq <- seq(0.05, 1.0, by = 0.05)
          for (res in res_seq) {
            cluster_name <- paste0("res.", res)
            seu_sub <- FindNeighbors(seu_sub, reduction = "pca",
                                     dims = 1:30, verbose = FALSE)
            seu_sub <- FindClusters(seu_sub, resolution = res,
                                    cluster.name = cluster_name, verbose = FALSE)
          }
          cat("多分辨率聚类完成\n")
          
          # 9. clustree
          p_tree <- clustree(seu_sub, prefix = "res.")
          print(p_tree)
          safe_name <- gsub("[^[:alnum:]_]", "_", subset_name)
          ggsave(file.path(output_dir, paste0("clustree_", safe_name, ".pdf")),
                 p_tree, width = 20, height = 24)
          ggsave(file.path(output_dir, paste0("clustree_", safe_name, ".png")),
                 p_tree, width = 20, height = 24, dpi = 150)
          
          # 10. 打印各分辨率 cluster 数量
          cat("\n各分辨率 cluster 数量:\n")
          for (res in res_seq) {
            col_name <- paste0("res.", res)
            if (col_name %in% colnames(seu_sub@meta.data)) {
              n_cl <- length(unique(seu_sub@meta.data[[col_name]]))
              cat("  res =", res, ":", n_cl, "\n")
            }
          }
          
          # 11. UMAP（默认 res.0.3）
          chosen_res <- "res.0.3"
          if (!chosen_res %in% colnames(seu_sub@meta.data)) {
            chosen_res <- paste0("res.", res_seq[1])
          }
          seu_sub <- RunUMAP(seu_sub, reduction = "pca",
                             dims = 1:30, verbose = FALSE)
          Idents(seu_sub) <- chosen_res
          
          p_umap <- DimPlot(seu_sub, reduction = "umap",
                            label = TRUE, pt.size = 0.5, repel = TRUE) +
            ggtitle(paste0(subset_name, " (", chosen_res, ")")) +
            theme(plot.title = element_text(hjust = 0.5, face = "bold"))
          print(p_umap)
          ggsave(file.path(output_dir, paste0("umap_", safe_name, "_", chosen_res, ".pdf")),
                 p_umap, width = 8, height = 8)
          ggsave(file.path(output_dir, paste0("umap_", safe_name, "_", chosen_res, ".png")),
                 p_umap, width = 8, height = 8, dpi = 150)
          
          # 12. 保存 RDS
          saveRDS(seu_sub, file.path(output_dir, paste0("seu_", safe_name, "_reclustered.rds")))
          cat("✅ 已保存 RDS\n")
          
          return(seu_sub)
        }
        
        # ============================================================
        # 主程序：分别处理 Chief 和 PMCs
        # ============================================================
        
        cat("========== 开始重聚类流程 ==========\n")
        
        # 确认 seu_epi_clean 中有这些 ident
        cat("可用 ident:\n")
        print(table(seu_epi_clean$celltype_epi_refined, useNA = "ifany"))
        
        # ---- 处理 Chief ----
        seu_chief_reclustered <- run_subset_clustering_clean(
          seu_obj = seu_epi_clean,
          subset_name = "Chief",
          output_dir = output_dir
        )
        
        # ---- 处理 PMCs ----
        seu_pmc_reclustered <- run_subset_clustering_clean(
          seu_obj = seu_epi_clean,
          subset_name = "PMCs",
          output_dir = output_dir
        )
        
        cat("\n========== ✅ 全部完成 ==========\n")
        cat("输出文件在:", output_dir, "\n")
        
        
        
        
        
        Idents(seu_chief_reclustered)<-"res.0.3"
        table(seu_chief_reclustered$res.0.3)
        markers_chief <- FindAllMarkers(seu_chief_reclustered, only.pos = TRUE,
                                      min.pct = 0.25, logfc.threshold = 0.25,
                                      verbose = TRUE)
        cat("原始差异基因数:", nrow(markers_raw), "\n")
        
        # 过滤（可选，可根据需要调整阈值）
        # ============================
        markers_all<-markers_raw 
        
        # ============================
        # 2. 筛选 cluster 6 的基因
        # ============================
        markers <- markers_chief %>%
          dplyr::filter(
            cluster ==c("14"),
            p_val_adj    < 0.01,
            avg_log2FC   > 1,
            pct.1        > 0.2
          ) %>%
          dplyr::arrange(desc(avg_log2FC))
        cat("严格过滤后差异基因数:", nrow(markers), "\n")
        markers$gene
        if (nrow(markers) == 0) {
          warning("严格过滤后无差异基因，保存原始结果")
          markers <- markers_raw
        }
        GENE<-markers$gene
        GENE
        
        
        Idents(seu_pmc_reclustered)<-"res.0.1"
        markers_pmc2 <- FindAllMarkers(seu_pmc_reclustered, only.pos = TRUE,
                                      min.pct = 0.25, logfc.threshold = 0.25,
                                      verbose = TRUE)
        cat("原始差异基因数:", nrow(markers_raw), "\n")
        
        # 过滤（可选，可根据需要调整阈值）
        # ============================
        markers_pmc<-markers_raw 
        
        # ============================
        # 2. 筛选 cluster 6 的基因
        # ============================
        markers <- markers_pmc2 %>%
          dplyr::filter(
            cluster ==c("5"),
            p_val_adj    < 0.01,
            avg_log2FC   > 1,
            pct.1        > 0.2
          ) %>%
          dplyr::arrange(desc(avg_log2FC))
        cat("严格过滤后差异基因数:", nrow(markers), "\n")
        markers$gene
        if (nrow(markers) == 0) {
          warning("严格过滤后无差异基因，保存原始结果")
          markers <- markers_raw
        }
        GENE<-markers$gene
        GENE
        class_PMC<-c("MUC5AC","TFF1","GKN1","GKN2")
        DotPlot(seu_pmc_reclustered,features = class_PMC)
        genes_to_plot <- c("MUC5AC", "TFF1", "LIPF", "PGC", "ATP4A", "ATP4B")
        
        df <- FetchData(
          object = seu_pmc_reclustered,
          vars   = c(genes_to_plot, "res.0.45")
        )
        
        # 确认列名
        colnames(df)
        
        # ============================================================
        # 2. 转换为长格式（ggplot2 画小提琴图的标准格式）
        # ============================================================
        df_long <- df %>%
          tidyr::pivot_longer(
            cols      = all_of(genes_to_plot),   # 要画的基因列
            names_to  = "Gene",                  # 新列：基因名
            values_to = "Expression"             # 新列：表达值
          )
        
        # 查看前几行
        head(df_long)
        
        # ============================================================
        # 3. 画小提琴图
        # ============================================================
        p <- ggplot(df_long, 
                    aes(x = Gene, y = Expression, fill = res.0.45)) +
          
          geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
          geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.5) +
          
          theme_classic() +
          theme(
            axis.text.x  = element_text(angle = 45, hjust = 1, size = 11),
            axis.text.y  = element_text(size = 10),
            plot.title   = element_text(hjust = 0.5, face = "bold", size = 14),
            legend.title = element_text(size = 10),
            legend.text  = element_text(size = 9)
          ) +
          labs(
            x     = "Gene",
            y     = "Expression Level (LogNormalized)",
            title = "Marker Expression Across PMCs Subclusters (res = 0.45)",
            fill  = "Cluster"
          )
        
        print(p)
        
#-----------------
        # ============================================================
        # 提取 res.0.45 各 cluster 的 MUC5AC/TFF1/GKN1/GKN2/IL1B 平均表达
        # 并自动标注 PMC_1 / PMC_2 / Transition
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        library(tibble)
        library(knitr)
        library(kableExtra)
        
        # ---------- 0. 参数 ----------
        obj <- seu_pmc_reclustered
        res_col <- "res.0.1"
        genes   <- c("MUC5AC","TFF1","GKN1","GKN2","IL1B")
        
        # ---------- 1. 提取数据 ----------
        mat <- GetAssayData(obj, layer = "data")
        
        # 检查基因
        missing <- setdiff(genes, rownames(mat))
        if (length(missing) > 0) {
          warning("以下基因不在 assay 中: ", paste(missing, collapse = ", "))
          genes <- intersect(genes, rownames(mat))
        }
        
        expr <- mat[genes, , drop = FALSE]
        meta <- obj@meta.data[, res_col, drop = FALSE]
        meta$cell <- colnames(obj)
        
        df <- as.data.frame(t(expr))
        df$cell <- rownames(df)
        df <- dplyr::left_join(df, meta, by = "cell")
        
        # 每个 cluster 的均值
        mean_tbl <- df %>%
          dplyr::group_by(!!sym(res_col)) %>%
          dplyr::summarise(
            n_cells = n(),
            MUC5AC = mean(.data[["MUC5AC"]]),
            TFF1    = mean(.data[["TFF1"]]),
            GKN1    = mean(.data[["GKN1"]]),
            GKN2    = mean(.data[["GKN2"]]),
            IL1B    = mean(.data[["IL1B"]]),
            .groups = "drop"
          ) %>%
          dplyr::arrange(!!sym(res_col)) %>%
          dplyr::mutate(
            PMC_id_score = (MUC5AC + TFF1 + GKN1 + GKN2) / 4
          ) %>%
          dplyr::mutate(
            Annotation = dplyr::case_when(
              MUC5AC >= 0.8 & TFF1 >= 0.8 & GKN1 >= 0.5 & GKN2 >= 0.5 & IL1B < 0.3
              ~ "PMC_1 (Classic)",
              MUC5AC >= 0.4 & TFF1 >= 0.3 & (GKN1 < 0.5 | GKN2 < 0.5) & IL1B >= 0.3
              ~ "PMC_2 (Activated)",
              PMC_id_score >= 0.5 & IL1B >= 0.2 & IL1B < 0.6
              ~ "Transition (PMC_1->PMC_2)",
              PMC_id_score < 0.5 & IL1B < 0.3
              ~ "Low-PMC (check PitIM/other)",
              TRUE ~ "Unclassified"
            )
          ) %>%
          dplyr::mutate(
            Annotation = factor(Annotation, levels = c(
              "PMC_1 (Classic)",
              "Transition (PMC_1->PMC_2)",
              "PMC_2 (Activated)",
              "Low-PMC (check PitIM/other)",
              "Unclassified"
            ))
          ) %>%
          dplyr::arrange(Annotation, desc(PMC_id_score))
        
        # ---------- 2. 打印到控制台 ----------
        cat("\n========== PMC 亚型判定表 (res.0.45) ==========\n\n")
        print(mean_tbl, n = Inf, width = Inf)
        
        # ---------- 3. 写 CSV ----------
        out_csv <- "/home/argo/谷雨26暑假任务/Immune/Epithe/PMC_res0.45_annotation.csv"
        write.csv(mean_tbl, out_csv, row.names = FALSE)
        cat("\n✅ CSV 已保存:", out_csv, "\n")
        
        # ---------- 4. kable 表格（带颜色） ----------
        tbl_kable <- mean_tbl %>%
          dplyr::select(!!sym(res_col), n_cells, MUC5AC, TFF1, GKN1, GKN2, IL1B, Annotation) %>%
          kable(
            digits = 2,
            col.names = c("Cluster","N","MUC5AC","TFF1","GKN1","GKN2","IL1B","Annotation"),
            caption = "PMCs subclusters — marker mean expression & subtype call (res = 0.45)"
          ) %>%
          kableExtra::kable_styling(
            bootstrap_options = c("striped","hover","condensed"),
            full_width = FALSE
          ) %>%
          kableExtra::row_spec(
            row = which(mean_tbl$Annotation == "PMC_1 (Classic)"),
            background = "#C8E6C9"
          ) %>%
          kableExtra::row_spec(
            row = which(mean_tbl$Annotation == "PMC_2 (Activated)"),
            background = "#FFCDD2"
          ) %>%
          kableExtra::row_spec(
            row = which(mean_tbl$Annotation == "Transition (PMC_1->PMC_2)"),
            background = "#FFF9C4"
          ) %>%
          kableExtra::row_spec(
            row = which(mean_tbl$Annotation == "Low-PMC (check PitIM/other)"),
            background = "#E0E0E0"
          )
        
        # 打印 kable
        print(tbl_kable)
        
        # ---------- 5. 写回 Seurat 对象 ----------
        anno_col <- "PMC_anno_res045"
        obj@meta.data[[anno_col]] <- mean_tbl$Annotation[match(
          obj@meta.data[[res_col]], mean_tbl[[res_col]]
        )]
        cat("✅ 已写回 meta.data 列:", anno_col, "\n")
        
        # 各类型计数
        cat("\n========== 各 Annotation 细胞数 ==========\n")
        table(obj@meta.data[[anno_col]])
        
#PMCs细胞注释
        
        # ============================================================
        # PMCs res.0.1 细胞注释 + 过滤 + 验证（dplyr 1.1.0+ 兼容版）
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        library(ggplot2)
        library(cowplot)
        
        # ============================
        # 1. 定义注释映射
        # ============================
        cluster_anno <- c(
          "0"  = "Classic_PMC",
          "1"  = "Classic_PMC",
          "2"  = "Classic_PMC",
          "3"  = "Classic_PMC",
          "4"  = "Classic_PMC",
          "5"  = "PitIM",
          "6"  = "CancerPre_Stem",
          "7"  = "CancerPre_Stem",
          "8"  = "Inflamed_ISG",
          "9"  = "Classic_PMC",
          "10" = "Classic_PMC",
          "11" = "CancerPre_Stem",
          "12" = "Inflamed_ISG"
        )
        
        # ============================
        # 2. 写回 meta.data 新列（修复版）
        # ============================
        # 强制转为字符，避免 factor/numeric 导致的 key 不匹配
        res_char <- as.character(droplevels(as.factor(seu_pmc_reclustered$res.0.1)))
        
        # 手动逐个赋值（终极兼容方案）
        anno_vec <- rep(NA_character_, length(res_char))
        anno_vec[res_char %in% c("0","1","2","3","4","9","10")] <- "Classic_PMC"
        anno_vec[res_char %in% c("8","12")]                     <- "Inflamed_ISG"
        anno_vec[res_char %in% c("6","7","11")]                 <- "CancerPre_Stem"
        anno_vec[res_char == "5"]                               <- "PitIM"
        
        seu_pmc_reclustered$PMC_anno_res01 <- anno_vec
        
        cat("映射结果:\n")
        print(table(anno_vec, useNA = "ifany"))
        
        # ============================
        # 3. 删除 13/14/15（NA 对应的细胞）
        # ============================
        seu_pmc_filtered <- subset(
          seu_pmc_reclustered,
          cells = colnames(seu_pmc_reclustered)[!is.na(seu_pmc_reclustered$PMC_anno_res01)]
        )
        Idents(seu_pmc_filtered) <- "PMC_anno_res01"
        
        cat("\n========== 注释后各类型细胞数 ==========\n")
        print(table(seu_pmc_filtered$PMC_anno_res01))
        
        # ============================
        # 4. 验证：各类型 marker 平均表达
        # ============================
        cat("\n========== Marker 验证 ==========\n")
        
        markers_to_check <- c(
          "MUC5AC", "TFF1", "GKN1", "GKN2",
          "IFITM1", "IFITM2", "IDO1", "CXCL1", "DEFB1", "DUSP2", "UBD",
          "CD44", "ONECUT2", "HOXB4", "NTS", "MMP7", "TMEFF2", "DKK1", "CCNE1",
          "CDX1", "REG4", "TFF3", "OLFM4", "FABP2", "CDH17", "GPA33", "FABP1"
        )
        
        mat <- GetAssayData(seu_pmc_filtered, layer = "data")
        missing_genes <- setdiff(markers_to_check, rownames(mat))
        if (length(missing_genes) > 0) {
          cat("⚠️  以下基因不在 assay 中，将跳过:", paste(missing_genes, collapse = ", "), "\n\n")
          markers_to_check <- intersect(markers_to_check, rownames(mat))
        }
        
        # 提取表达数据
        validation_df <- FetchData(
          seu_pmc_filtered,
          vars = c(markers_to_check, "PMC_anno_res01")
        )
        
        # ★★★ 修复核心：用 ~mean(.x, na.rm=TRUE) 替代直接传 mean ★★★
        val_summary <- validation_df %>%
          group_by(PMC_anno_res01) %>%
          summarise(
            across(all_of(markers_to_check), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop"
          ) %>%
          arrange(factor(PMC_anno_res01,
                         levels = c("Classic_PMC", "Inflamed_ISG", "CancerPre_Stem", "PitIM")))
        
        print(val_summary, n = Inf, width = Inf)
        
        # 保存验证表
        write.csv(
          val_summary,
          "/home/argo/谷雨26暑假任务/Immune/Epithe/PMC_res0.1_validation.csv",
          row.names = FALSE
        )
        cat("✅ 验证表已保存\n")

        # ============================
        # 5. UMAP 可视化
        # ============================
        if (!"umap" %in% names(seu_pmc_filtered@reductions)) {
          cat("Computing UMAP...\n")
          seu_pmc_filtered <- RunUMAP(
            seu_pmc_filtered,
            reduction = "pca",
            dims = 1:30,
            verbose = FALSE
          )
        }
        
        p_umap <- DimPlot(
          seu_pmc_filtered,
          reduction = "umap",
          group.by = "PMC_anno_res01",
          label = TRUE,
          repel = TRUE,
          pt.size = 0.5
        ) +
          ggtitle("PMCs res.0.1 - Annotated Subtypes") +
          theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                legend.title = element_text(size = 10),
                legend.text = element_text(size = 9))
        
        print(p_umap)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/PMC_res0.1_UMAP_annotated.pdf",
          p_umap, width = 10, height = 8, dpi = 150
        )
        cat("UMAP saved\n")
        # ============================
        # 6. 小提琴图（手动 ggplot2，绕开 Seurat VlnPlot bug）
        # ============================
        
        # ============================
        # 6b. 画图（每个基因单独一张，拼起来）
        # ============================
        
        library(patchwork)
        vln_markers <- c("MUC5AC","TFF1","GKN1","IFITM1","IDO1","CXCL1","CD44","ONECUT2","MMP7","CDX1","REG4","TFF3")
        # 每个基因单独画，x 固定为 PMC_anno_res01，y 为表达量
        plot_list <- lapply(vln_markers, function(g) {
          ggplot(df_vln_long %>% dplyr::filter(Gene == g), 
                 aes(x = PMC_anno_res01, y = Expression, fill = PMC_anno_res01)) +
            geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
            geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.3) +
            scale_fill_discrete(guide = "none") +   # 单图不显示图例
            theme_classic() +
            theme(
              axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
              plot.title  = element_text(hjust = 0.5, face = "bold", size = 11)
            ) +
            labs(title = g, x = NULL, y = "Expression")
        })
        
        # 拼成 3 行 4 列
        p_vln <- wrap_plots(plot_list, nrow = 3, ncol = 4) +
          plot_layout(guides = "collect") &   # 收集图例到右下
          theme(legend.position = "bottom")
        
        print(p_vln)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/PMC_res0.1_VlnPlot_markers.pdf",
          p_vln, width = 18, height = 12, dpi = 150
        )
        cat("VlnPlot saved\n")

#----------------------------------------------
#Chief_subcluster
        # ============================================================
        # Chief 亚型自动判定（res.0.3）—— 命名冲突修复版
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        
        obj <- seu_chief_reclustered
        res_col <- "res.0.3"
        
        # ---- 1. 定义文献 marker 集 ----
        classic_markers <- c("LIPF","PGC","PGA3","PGA4","MIST1","CLPS","PNLIPRP2")
        quiescent_markers <- c("ATF4","HSPA5","ATF3","DDIT4")
        paligo_markers <- c("ATF3","RAB7B","DDIT4","CD44","SOX9","TFF2","MUC6")
        prolif_markers <- c("MKI67","TOP2A","UBE2C","CENPA","PPARGC1B","LDHA")
        
        all_mk <- unique(c(classic_markers, quiescent_markers, paligo_markers, prolif_markers))
        
        # ---- 2. 提取表达 ----
        mat <- GetAssayData(obj, layer = "data")
        miss <- setdiff(all_mk, rownames(mat))
        if (length(miss) > 0) {
          cat("Warning: genes not in assay (will be skipped):", paste(miss, collapse = ", "), "\n")
          all_mk <- intersect(all_mk, rownames(mat))
        }
        
        df <- FetchData(obj, vars = c(all_mk, res_col))
        colnames(df)[colnames(df) == res_col] <- "cluster"
        
        # ---- 3. 按 cluster 算均值（全部用 dplyr:: 前缀） ----
        mean_tbl <- df %>%
          dplyr::group_by(cluster) %>%
          dplyr::summarise(
            dplyr::across(dplyr::all_of(all_mk), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop"
          )
        
        # ---- 4. 算各程序 score（用 base R 列索引，彻底避开 select 冲突） ----
        # 找到各 marker 在 mean_tbl 中的列位置
        idx_classic  <- which(colnames(mean_tbl) %in% c("LIPF","PGC","PGA3","PGA4","MIST1"))
        idx_quies    <- which(colnames(mean_tbl) %in% c("ATF4","HSPA5"))
        idx_paligo   <- which(colnames(mean_tbl) %in% c("ATF3","RAB7B","DDIT4","CD44","SOX9"))
        idx_ki67     <- which(colnames(mean_tbl) == "MKI67")
        idx_top2a    <- which(colnames(mean_tbl) == "TOP2A")
        idx_ube2c    <- which(colnames(mean_tbl) == "UBE2C")
        idx_ppargc1b <- which(colnames(mean_tbl) == "PPARGC1B")
        
        score_classic <- rowMeans(mean_tbl[, idx_classic],  na.rm = TRUE)
        score_quies   <- rowMeans(mean_tbl[, idx_quies],    na.rm = TRUE)
        score_paligo  <- rowMeans(mean_tbl[, idx_paligo],   na.rm = TRUE)
        
        ki67    <- mean_tbl[[idx_ki67]]
        top2a   <- if(length(idx_top2a) > 0) mean_tbl[[idx_top2a]] else rep(0, nrow(mean_tbl))
        ube2c   <- if(length(idx_ube2c) > 0) mean_tbl[[idx_ube2c]] else rep(0, nrow(mean_tbl))
        ppargc1b <- if(length(idx_ppargc1b) > 0) mean_tbl[[idx_ppargc1b]] else rep(0, nrow(mean_tbl))
        
        # ---- 5. 逐 cluster 判定 ----
        anno <- character(nrow(mean_tbl))
        for (i in seq_len(nrow(mean_tbl))) {
          if (ki67[i] >= 0.3 && (top2a[i] >= 0.3 || ube2c[i] >= 0.3)) {
            anno[i] <- "Chief_ProliferatingRepair"
          } else if (score_paligo[i] >= 0.3 && ki67[i] < 0.3 && score_classic[i] < 1.0 && score_quies[i] < 0.5) {
            anno[i] <- "Chief_Paligenotic"
          } else if (score_quies[i] >= 0.5 && ki67[i] < 0.1 && score_classic[i] >= 0.5) {
            anno[i] <- "Chief_QuiescentReserve"
          } else if (score_classic[i] >= 1.0 && ki67[i] < 0.1 && score_quies[i] < 0.5) {
            anno[i] <- "Chief_Classic"
          } else {
            anno[i] <- "Chief_Unclassified"
          }
        }
        
        mean_tbl$Chief_anno <- anno
        
        # ---- 6. 写回 Seurat 对象 ----
        map_vec <- mean_tbl$Chief_anno
        names(map_vec) <- mean_tbl$cluster
        
        res_char <- as.character(obj@meta.data[[res_col]])
        obj@meta.data$PMC_Chief_anno <- map_vec[res_char]
        Idents(obj) <- "PMC_Chief_anno"
        
        # ---- 7. 打印验证 ----
        cat("\n========== Chief res.0.3 Annotation Result ==========\n")
        print_cols <- c("cluster", "Chief_anno", "LIPF", "PGC", "MIST1", "ATF4", "HSPA5",
                        "ATF3", "RAB7B", "MKI67", "TOP2A", "UBE2C", "PPARGC1B", "CD44", "SOX9")
        print_cols <- intersect(print_cols, colnames(mean_tbl))
        print(mean_tbl[, print_cols], n = Inf, width = Inf)
        
        cat("\nCell counts per subtype:\n")
        print(table(obj@meta.data$PMC_Chief_anno))
        
        # 存回原变量
        seu_chief_reclustered <- obj
        cat("\nDone. PMC_Chief_anno written to seu_chief_reclustered@meta.data\n")
        
        
        

        
#--------------------------------
#Chief细胞注释
        # ============================================================
        # Chief res.0.3 细胞注释 + 过滤 + 验证
        # 格式与 pmc_annotation_res0.1.R 完全一致
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        library(tidyr)
        library(ggplot2)
        library(cowplot)
        
        # ============================
        # 0. 参数
        # ============================
        obj <- seu_chief_reclustered
        res_col <- "res.0.3"
        
        # ============================
        # 1. 定义注释映射
        # ============================
        cluster_anno <- c(
          "0"  = "Chief_Classic",
          "1"  = "Chief_Classic",
          "2"  = "Chief_Classic",
          "3"  = "Chief_QuiescentReserve",
          "4"  = "Chief_QuiescentReserve",
          "5"  = "Chief_QuiescentReserve",
          "6"  = "Chief_QuiescentReserve",
          "7"  = "Chief_QuiescentReserve",
          "8"  = "Chief_Classic",
          "10" = "Chief_Paligenotic",
          "11" = "Chief_Paligenotic",
          "12" = "Chief_QuiescentReserve",
          "13" = "Chief_QuiescentReserve",
          "15" = "Chief_QuiescentReserve",
          "16" = "Chief_QuiescentReserve"
        )
        # 9, 14 不写 = 删除
        
        # ============================
        # 2. 写回 meta.data 新列
        # ============================
        # 先建空列
        obj@meta.data$Chief_anno_res03 <- NA_character_
        
        # 逐个 cluster 填入（避开 factor/命名向量 key 不匹配的坑）
        for (cl in names(cluster_anno)) {
          idx <- which(as.character(obj@meta.data[[res_col]]) == cl)
          obj@meta.data$Chief_anno_res03[idx] <- cluster_anno[cl]
        }
        
        cat("映射结果:\n")
        print(table(obj@meta.data$Chief_anno_res03, useNA = "ifany"))
        
        # ============================
        # 3. 删除 9 和 14（NA 对应的细胞）
        # ============================
        cells_to_keep <- which(!is.na(obj@meta.data$Chief_anno_res03))
        obj_filtered <- subset(obj, cells = colnames(obj)[cells_to_keep])
        Idents(obj_filtered) <- "Chief_anno_res03"
        
        cat("\n========== 注释后各类型细胞数 ==========\n")
        print(table(obj_filtered@meta.data$Chief_anno_res03))
        
        # ============================
        # 4. 验证：各类型 marker 平均表达
        # ============================
        cat("\n========== Marker 验证 ==========\n")
        
        markers_to_check <- c(
          # Classic
          "LIPF", "PGC", "PGA3", "PGA4", "MIST1",
          # QuiescentReserve
          "ATF4", "HSPA5", "TXN", "ATF3",
          # Paligenotic
          "RAB7B", "CD44", "SOX9", "TFF2", "MUC6",
          # 增殖（应该全低）
          "MKI67", "TOP2A", "UBE2C"
        )
        
        # 只保留 assay 中存在的基因
        mat <- GetAssayData(obj_filtered, layer = "data")
        missing_genes <- setdiff(markers_to_check, rownames(mat))
        if (length(missing_genes) > 0) {
          cat("以下基因不在 assay 中，将跳过:", paste(missing_genes, collapse = ", "), "\n\n")
          markers_to_check <- intersect(markers_to_check, rownames(mat))
        }
        
        # 提取表达 + 注释
        validation_df <- FetchData(
          obj_filtered,
          vars = c(markers_to_check, "Chief_anno_res03")
        )
        
        # 算均值
        val_summary <- validation_df %>%
          dplyr::group_by(Chief_anno_res03) %>%
          dplyr::summarise(
            dplyr::across(dplyr::everything(), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop"
          ) %>%
          dplyr::arrange(factor(Chief_anno_res03,
                                levels = c("Chief_Classic", "Chief_QuiescentReserve", "Chief_Paligenotic")))
        
        print(val_summary, n = Inf, width = Inf)
        
        # 保存验证表
        write.csv(
          val_summary,
          "/home/argo/谷雨26暑假任务/Immune/Epithe/Chief_res0.3_validation.csv",
          row.names = FALSE
        )
        cat("验证表已保存\n")
        
        # ============================
        # 5. UMAP 可视化
        # ============================
        if (!"umap" %in% names(obj_filtered@reductions)) {
          cat("正在计算 UMAP...\n")
          obj_filtered <- RunUMAP(
            obj_filtered,
            reduction = "pca",
            dims = 1:30,
            verbose = FALSE
          )
        }
        
        p_umap <- DimPlot(
          obj_filtered,
          reduction = "umap",
          group.by = "Chief_anno_res03",
          label = TRUE,
          repel = TRUE,
          pt.size = 0.5
        ) +
          ggtitle("Chief res.0.3 - Annotated Subtypes") +
          theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            legend.title = element_text(size = 10),
            legend.text = element_text(size = 9)
          )
        
        print(p_umap)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/Chief_res0.3_UMAP_annotated.pdf",
          p_umap, width = 10, height = 8, dpi = 150
        )
        cat("UMAP 已保存\n")
        

        # ============================
        # 6. 小提琴图（每个基因单独画 + patchwork 拼图）
        # ============================
        library(patchwork)
        
        # 每个基因单独画一张图：x = Subtype，y = Expression
        plot_list <- lapply(vln_markers, function(g) {
          ggplot(df_vln_long %>% dplyr::filter(Gene == g),
                 aes(x = Chief_anno_res03, y = Expression, fill = Chief_anno_res03)) +
            geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
            geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.3) +
            scale_fill_discrete(guide = "none") +   # 单图隐藏图例
            theme_classic() +
            theme(
              axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
              plot.title  = element_text(hjust = 0.5, face = "bold", size = 11)
            ) +
            labs(title = g, x = NULL, y = "Expression")
        })
        
        # 拼成 3 行 3 列
        p_vln <- wrap_plots(plot_list, nrow = 3, ncol = 3) +
          plot_layout(guides = "collect") &
          theme(legend.position = "bottom")
        
        print(p_vln)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/Chief_res0.3_VlnPlot_markers.pdf",
          p_vln, width = 14, height = 10, dpi = 150
        )
        cat("小提琴图已保存\n")
        
        # ============================
        # 7. 赋回原变量
        # ============================
        seu_chief_reclustered <- obj_filtered
        
        cat("\n========== 全部完成 ==========\n")
        cat("seu_chief_reclustered 已更新：\n")
        cat("  - 新增列: meta.data$Chief_anno_res03\n")
        cat("  - 已删除 cluster 9 和 14\n")
        cat("  - Idents 已设为 Chief_anno_res03\n")
        cat("  - 输出文件在: /home/argo/谷雨26暑假任务/Immune/Epithe/\n")
        
        
#----------------------------------
#将chief和pmcs合并到原seurat对象中
        # ============================================================
        # 将 seu_chief_reclustered 和 seu_PMC_reclustered 的精细注释
        # 合并到 seu_epi_clean 中，另起新列，不覆盖原 celltype_epi_refined
        #
        # 前置条件：
        #   - seu_epi_clean          已存在（含 celltype_epi_refined）
        #   - seu_chief_reclustered  已运行 chief_annotation_res0.3.R
        #                                 （含 meta.data$Chief_anno_res03）
        #   - seu_pmc_reclustered    已运行 pmc_annotation_res0.1.R
        #                                 （含 meta.data$PMC_anno_res01）
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        
        # ============================
        # 0. 参数与前置检查
        # ============================
        cat("========== 前置检查 ==========\n")
        cat("seu_epi_clean 细胞数:", ncol(seu_epi_clean), "\n")
        cat("seu_chief_reclustered 细胞数:", ncol(seu_chief_reclustered), "\n")
        cat("seu_pmc_reclustered 细胞数:", ncol(seu_pmc_reclustered), "\n")
        
        if (!"Chief_anno_res03" %in% colnames(seu_chief_reclustered@meta.data)) {
          stop("seu_chief_reclustered 缺少 Chief_anno_res03 列，请先运行 chief_annotation_res0.3.R")
        }
        if (!"PMC_anno_res01" %in% colnames(seu_pmc_reclustered@meta.data)) {
          stop("seu_pmc_reclustered 缺少 PMC_anno_res01 列，请先运行 pmc_annotation_res0.1.R")
        }
        if (!"celltype_epi_refined" %in% colnames(seu_epi_clean@meta.data)) {
          stop("seu_epi_clean 缺少 celltype_epi_refined 列")
        }
        
        # ============================
        # 1. 辅助函数
        # ============================
        build_map <- function(obj, anno_col) {
          data.frame(
            cell_id = colnames(obj),
            refined = as.character(obj@meta.data[[anno_col]]),
            stringsAsFactors = FALSE
          )
        }
        
        # ============================
        # 2. 提取精细注释映射
        # ============================
        cat("\n========== 提取精细注释映射 ==========\n")
        
        map_chief <- build_map(seu_chief_reclustered, "Chief_anno_res03")
        cat("[Chief] 映射数:", nrow(map_chief), "\n")
        cat("  类型:", paste(unique(map_chief$refined), collapse = ", "), "\n")
        
        map_pmc <- build_map(seu_pmc_reclustered, "PMC_anno_res01")
        cat("[PMC] 映射数:", nrow(map_pmc), "\n")
        cat("  类型:", paste(unique(map_pmc$refined), collapse = ", "), "\n")
        
        # ============================
        # 3. 合并为 named list（PMC > Chief 覆盖）
        # ============================
        combined <- list()
        
        # 先放 Chief
        for (i in seq_len(nrow(map_chief))) {
          combined[[map_chief$cell_id[i]]] <- map_chief$refined[i]
        }
        # 再放 PMC（若 cell_id 重叠则覆盖）
        for (i in seq_len(nrow(map_pmc))) {
          combined[[map_pmc$cell_id[i]]] <- map_pmc$refined[i]
        }
        
        cat("\n合并后唯一 cell_id 数:", length(combined), "\n")
        
        # ============================
        # 4. 写入 seu_epi_clean 的【新列】（不碰原列！）
        # ============================
        cat("\n========== 写回新列 ==========\n")
        
        # 新列默认 = 原列的值（未匹配的细胞保留原始注释）
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]] <- 
          as.character(seu_epi_clean@meta.data[["celltype_epi_refined"]])
        
        # 匹配覆盖
        epi_barcodes <- colnames(seu_epi_clean)
        m <- match(epi_barcodes, names(combined))
        
        n_mapped <- sum(!is.na(m))
        cat("成功映射（精细注释覆盖）:", n_mapped, "/", length(epi_barcodes), "\n")
        cat("未映射（保留原注释）:", sum(is.na(m)), "\n")
        
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]][!is.na(m)] <- 
          unlist(combined[m[!is.na(m)]])
        
        # ============================
        # 5. 映射前后对比
        # ============================
        cat("\n========== 映射前后对比 ==========\n")
        
        cat("\n--- 原 celltype_epi_refined 分布（未修改）---\n")
        print(sort(table(seu_epi_clean@meta.data[["celltype_epi_refined"]]), decreasing = TRUE))
        
        cat("\n--- 新 celltype_epi_super_refined 分布 ---\n")
        print(sort(table(seu_epi_clean@meta.data[["celltype_epi_super_refined"]]), decreasing = TRUE))
        
        # ============================
        # 6. 统一命名规范（只改新列）
        # ============================
        cat("\n========== 统一命名规范 ==========\n")
        
        # PMC → PMCs
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]] <- 
          gsub("^PMC$", "PMCs", 
               seu_epi_clean@meta.data[["celltype_epi_super_refined"]])
        
        # BMCs → GMCs_OLFM4
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]][
          seu_epi_clean@meta.data[["celltype_epi_super_refined"]] == "BMCs"
        ] <- "GMCs_OLFM4"
        
        # MSCs → MSCs_CancerPre
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]][
          seu_epi_clean@meta.data[["celltype_epi_super_refined"]] == "MSCs"
        ] <- "MSCs_CancerPre"
        
        # Cancer → Early_MSCs
        seu_epi_clean@meta.data[["celltype_epi_super_refined"]][
          seu_epi_clean@meta.data[["celltype_epi_super_refined"]] == "Cancer"
        ] <- "Early_MSCs"
        
        cat("命名统一完成\n")
        
        # ============================
        # 7. 删除不需要的类型（只从新列 + 对应细胞操作）
        # ============================
        cat("\n========== 清理无效类型 ==========\n")
        
        types_to_remove <- c("Mixed", "Precancerous", "Transitional_Epithelial", "BMCs","Chief","NA")
        
        # 要保留的细胞：新列不在删除列表中
        keep_idx <- !(
          seu_epi_clean@meta.data[["celltype_epi_super_refined"]] %in% types_to_remove
        )
        
        cat("删除的类型:", paste(types_to_remove, collapse = ", "), "\n")
        cat("移除细胞数:", sum(!keep_idx), "\n")
        cat("保留细胞数:", sum(keep_idx), "\n")
        
        seu_epi_clean_filtered <- seu_epi_clean[, keep_idx]
        
        # ============================
        # 8. 确认原列完好 + 最终统计
        # ============================
        cat("\n========== 最终验证 ==========\n")
        
        # 确认原列还在
        cat("\n--- 原列 celltype_epi_refined 前10行（未修改，完好）---\n")
        print(head(seu_epi_clean_filtered@meta.data[, 
                                                    c("celltype_epi_refined", "celltype_epi_super_refined")], 10))
        
        cat("\n--- 新列 celltype_epi_super_refined 最终分布 ---\n")
        final_tbl <- sort(table(seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]]), 
                          decreasing = TRUE)
        print(final_tbl)
        cat("\nNA 数量:", sum(is.na(seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]])), "\n")
        
        na_cells <- is.na(seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]])
        cat("NA 细胞数:", sum(na_cells), "\n")
        
        seu_epi_clean_filtered <- seu_epi_clean_filtered[, !na_cells]
        
        cat("删除后剩余细胞数:", ncol(seu_epi_clean_filtered), "\n")
        cat("剩余 NA 数量:", sum(is.na(seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]])), "\n")
        # ============================
        # 9. 转 factor + 保存
        # ============================
        seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]] <- 
          factor(seu_epi_clean_filtered@meta.data[["celltype_epi_super_refined"]])
        
        saveRDS(seu_epi_clean_filtered, 
                "/home/argo/谷雨26暑假任务/Immune/Epithe/seu_epi_clean_super_refined.rds")
        
        cat("\n========== ✅ 全部完成 ==========\n")
        cat("• 原列 celltype_epi_refined        : 未修改，保留所有原始注释\n")
        cat("• 新列 celltype_epi_super_refined  : Chief/PMC 精细注释合并结果\n")
        cat("• 命名统一: BMCs→GMCs_OLFM4, MSCs→MSCs_CancerPre,\n")
        cat("             Cancer→Early_MSCs, PMC→PMCs\n")
        cat("• 删除类型: Mixed, Precancerous, Transitional_Epithelial, BMCs\n")
        cat("• 对象已保存: seu_epi_clean_super_refined.rds\n")
        cat("• 赋回: seu_epi_clean <- seu_epi_clean_filtered\n")
        
        seu_epi_clean <- seu_epi_clean_filtered
        
        cat("\n最终对象信息:\n")
        cat("  细胞数:", ncol(seu_epi_clean), "\n")
        cat("  新列 levels:\n")
        print(levels(seu_epi_clean@meta.data$celltype_epi_super_refined))
        
        # ============================================================
        # UMAP DimPlot —— celltype_epi_super_refined 精细注释可视化
        # 18 种细胞类型，手动配色，高对比度 + 色盲友好
        # ============================================================
        
        library(Seurat)
        library(dplyr)
        library(ggplot2)
        library(cowplot)
        
        # ============================
        # 0. 前置检查
        # ============================
        if (!"celltype_epi_super_refined" %in% colnames(seu_epi_clean@meta.data)) {
          stop("seu_epi_clean 缺少 celltype_epi_super_refined 列，请先运行 merge_refined_annotations.R")
        }
        
        # 确保是 factor
        seu_epi_clean@meta.data$celltype_epi_super_refined <- 
          factor(seu_epi_clean@meta.data$celltype_epi_super_refined)
        
        target_levels <- levels(seu_epi_clean@meta.data$celltype_epi_super_refined)
        cat("细胞类型数:", length(target_levels), "\n")
        cat("类型:", paste(target_levels, collapse = ", "), "\n")
        
        # ============================
        # 1. 手动配色（严格对齐 factor levels）
        # ============================
        celltype_colors <- c(
          # ---- 红色系（只留 1 个）----
          "CancerPre_Stem"         = "#E63946",  # 亮红  - 恶性前体（唯一红色）
          
          # ---- 蓝色系（2 个，深浅拉开）----
          "Classic_PMC"            = "#1D3557",  # 极深蓝 - PMC 经典
          "Inflamed_ISG"           = "#00B4D8",  # 青蓝   - 炎症（往青偏，远离蓝）
          
          # ---- 绿色系（2 个，色相错开）----
          "EECs"                   = "#2D6A4F",  # 深绿   - 内分泌
          "Enterocytes"            = "#95D5B2",  # 浅薄荷 - 吸收细胞（亮，和深绿反差）
          
          # ---- 紫色系（只留 1 个）----
          "Goblet"                 = "#7B2D8E",  # 鲜明紫 - 杯状（唯一紫色）
          
          # ---- 橙色/黄色系（3 个，拉开明度）----
          "PitIM"                  = "#E76F51",  # 砖橙   - 小凹肠化
          "IM"                     = "#F4A261",  # 浅橙   - 肠化生
          "Chief_Classic"          = "#FFD166",  # 鲜黄   - 成熟 Chief（和橙反差大）
          
          # ---- 深棕/暗色系 ----
          "Chief"                  = "#8B5E3C",  # 棕色   - 未细分 Chief
          "MSCs_CancerPre"         = "#3D0C11",  # 极暗红棕 - 癌前干细胞
          "Early_MSCs"             = "#D00000",  # 纯正红 - 早期癌前（比 CancerPre 更纯红）
          
          # ---- 蓝绿色系 ----
          "Parietal"               = "#48CAE4",  # 天蓝   - 壁细胞（亮青蓝）
          "PMC_like"               = "#023E8A",  # 深海军蓝 - PMC 样
          
          # ---- 粉/洋红系（和紫红拉开）----
          "Chief_QuiescentReserve" = "#F72585",  # 洋红   - 静息储备（鲜明粉）
          "Chief_Paligenotic"      = "#7209B7",  # 深紫蓝 - 去分化（偏蓝紫，远离洋红）
          
          # ---- 单独亮色 ----
          "Gastrin_G_cells"        = "#80B918",  # 黄绿   - G 细胞（和 EECs 绿错开）
          "Proliferating"          = "#9D4EDD"   # 亮紫   - 增殖（鲜明，远离其他）
        )
        
        # 检查：配色向量是否覆盖了所有 levels
        missing_colors <- setdiff(target_levels, names(celltype_colors))
        if (length(missing_colors) > 0) {
          cat("Warning: 以下类型没有配色，将用默认色补充:", paste(missing_colors, collapse = ", "), "\n")
          # 用 viridis 补充缺失的
          library(viridisLite)
          extra_colors <- viridis(length(missing_colors), option = "turbo")
          names(extra_colors) <- missing_colors
          celltype_colors <- c(celltype_colors, extra_colors)
        }
        
        # 确保顺序和 factor levels 一致
        celltype_colors <- celltype_colors[target_levels]
        
        # ============================
        # 2. Seurat DimPlot（标准版，最快）
        # ============================
        cat("\n绘制 DimPlot...\n")
        p_dim <- DimPlot(
          seu_epi_clean_filtered,
          reduction = "umap",
          group.by = "celltype_epi_super_refined",
          cols = celltype_colors,
          label = TRUE,
          repel = TRUE,
          pt.size = 0.5,
          label.size = 4,
          label.box = TRUE
        ) +
          theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
            legend.title = element_text(size = 11, face = "bold"),
            legend.text = element_text(size = 9),
            panel.grid = element_blank()
          )
        
        # 保存
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined.png",
          p_dim, width = 14, height = 10, dpi = 200
        )
        Idents(seu_B)<-"celltype_final"
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined.pdf",
          p_dim, width = 14, height = 10
        )
        cat("DimPlot 已保存 (png + pdf)\n")
        
        # ============================
        # 3. 自定义 ggplot2 版（更精细控制）
        # ============================
        cat("绘制自定义 ggplot2 UMAP...\n")
        
        # 提取 UMAP 坐标 + 注释
        umap_df <- FetchData(
          seu_epi_clean,
          vars = c("umap_1", "umap_2", "celltype_epi_super_refined")
        )
        colnames(umap_df) <- c("UMAP_1", "UMAP_2", "CellType")
        
        # 按细胞数排序（大的画在下面，小的在上面）
        umap_df$CellType <- forcats::fct_rev(umap_df$CellType)
        
        p_custom <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = CellType)) +
          geom_point(size = 0.5, alpha = 0.8) +
          scale_color_manual(values = rev(celltype_colors), name = "Cell Type") +
          theme_classic() +
          theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
            legend.title = element_text(size = 11, face = "bold"),
            legend.text = element_text(size = 9),
            legend.key.height = unit(12, "pt"),
            legend.key.width = unit(12, "pt")
          ) +
          guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
          labs(
            title = "Epithelial Cells — Super Refined Annotation",
            x = "UMAP 1",
            y = "UMAP 2",
            color = "Cell Type"
          )
        
        print(p_custom)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined_custom.png",
          p_custom, width = 14, height = 10, dpi = 200
        )
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined_custom.pdf",
          p_custom, width = 14, height = 10
        )
        cat("自定义 ggplot2 版已保存\n")
        
        # ============================
        # 4. 分面版（每类单独一面板）
        # ============================
        cat("绘制分面版 UMAP...\n")
        
        # 恢复因子水平顺序
        umap_df$CellType <- forcats::fct_rev(umap_df$CellType)  # 恢复原始顺序
        
        p_facet <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = CellType)) +
          geom_point(size = 0.4, alpha = 0.8) +
          facet_wrap(~ CellType, ncol = 6, scales = "free") +
          scale_color_manual(values = celltype_colors, guide = "none") +
          theme_classic() +
          theme(
            strip.text = element_text(face = "bold", size = 10),
            strip.background = element_rect(fill = "grey95", color = NA),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            axis.title = element_blank(),
            panel.spacing = unit(0.3, "lines")
          ) +
          labs(title = "Epithelial Cells — Super Refined Annotation (Faceted)")
        
        print(p_facet)
        
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined_faceted.png",
          p_facet, width = 20, height = 14, dpi = 150
        )
        ggsave(
          "/home/argo/谷雨26暑假任务/Immune/Epithe/UMAP_super_refined_faceted.pdf",
          p_facet, width = 20, height = 14
        )
        cat("分面版已保存\n")
        
        # ============================
        # 5. 细胞数统计表
        # ============================
        cell_counts <- sort(table(seu_epi_clean@meta.data$celltype_epi_super_refined), 
                            decreasing = TRUE)
        cat("\n========== 各类型细胞数 ==========\n")
        print(cell_counts)
        
        write.table(
          data.frame(
            CellType = names(cell_counts),
            Count = as.integer(cell_counts),
            Proportion = round(as.numeric(cell_counts) / sum(cell_counts) * 100, 2)
          ),
          "/home/argo/谷雨26暑假任务/Immune/Epithe/super_refined_cell_counts.txt",
          sep = "\t", row.names = FALSE, quote = FALSE
        )
        cat("细胞数统计已保存\n")
        
        # ============================
        # 6. 完成
        # ============================
        cat("\n========== ✅ 全部完成 ==========\n")
        cat("输出文件:\n")
        cat("  1. UMAP_super_refined.png / .pdf        (标准 DimPlot)\n")
        cat("  2. UMAP_super_refined_custom.png / .pdf (自定义 ggplot2 版)\n")
        cat("  3. UMAP_super_refined_faceted.png / .pdf (分面版)\n")
        cat("  4. super_refined_cell_counts.txt        (细胞数统计)\n")