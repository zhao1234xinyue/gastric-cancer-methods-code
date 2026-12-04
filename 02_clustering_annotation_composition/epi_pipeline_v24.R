# ============================================================
# Pipeline v24: Fixed - 用 LayerData 直接访问 RNA 层
# ============================================================

library(Seurat)
library(tidyverse)
library(patchwork)
library(grid)

set.seed(42)

# ==== HELPER: 通过 LayerData 检查细胞 marker 表达（任意 marker >0 即阳性）====
filter_cells_by_markers <- function(seu, cell_ids, marker_genes, assay_name = "RNA") {
  cat(sprintf("  Checking %d cells for %d markers across layers...\n", 
              length(cell_ids), length(marker_genes)))
  
  pos_cells <- character(0)
  layers <- names(seu@assays[[assay_name]]@layers)
  n_layers <- length(layers)
  
  for (i in seq_along(layers)) {
    ln <- layers[i]
    if (i %% 100 == 0) cat(sprintf("  Layer %d/%d...\n", i, n_layers))
    
    ldata <- LayerData(seu, assay = assay_name, layer = ln)
    cells_in_layer <- intersect(colnames(ldata), cell_ids)
    if (length(cells_in_layer) == 0) next
    
    genes_in_layer <- intersect(marker_genes, rownames(ldata))
    if (length(genes_in_layer) == 0) next
    
    for (g in genes_in_layer) {
      expr_vals <- ldata[g, cells_in_layer, drop = FALSE]
      pos <- cells_in_layer[expr_vals[1, ] > 0]
      pos_cells <- unique(c(pos_cells, pos))
    }
  }
  
  cat(sprintf("  Found %d positive cells out of %d\n", length(pos_cells), length(cell_ids)))
  pos_cells
}

# ==== HELPER: 通过 LayerData 提取子集表达矩阵 ====
extract_expression_matrix <- function(seu, cell_ids, assay_name = "RNA", sample_n = NULL) {
  if (!is.null(sample_n) && length(cell_ids) > sample_n) {
    set.seed(42)
    cell_ids <- sample(cell_ids, sample_n)
    cat(sprintf("  Sampled %d cells\n", length(cell_ids)))
  }
  
  layers <- names(seu@assays[[assay_name]]@layers)
  expr_list <- list()
  cells_processed <- 0
  
  for (i in seq_along(layers)) {
    ln <- layers[i]
    if (i %% 100 == 0) cat(sprintf("  Layer %d/%d...\n", i, length(layers)))
    
    ldata <- LayerData(seu, assay = assay_name, layer = ln)
    cells_in_layer <- intersect(colnames(ldata), cell_ids)
    if (length(cells_in_layer) == 0) next
    
    sub_mat <- ldata[, cells_in_layer, drop = FALSE]
    expr_list[[ln]] <- sub_mat
    cells_processed <- cells_processed + length(cells_in_layer)
    
    if (cells_processed >= length(cell_ids)) break
  }
  
  if (length(expr_list) == 0) return(NULL)
  
  # Find common genes across all extracted matrices
  all_genes <- Reduce(intersect, lapply(expr_list, rownames))
  cat(sprintf("  Common genes across layers: %d\n", length(all_genes)))
  # Subset to common genes before cbind
  expr_list <- lapply(expr_list, function(m) m[all_genes, , drop = FALSE])
  expr_mat <- do.call(cbind, unname(expr_list))
  cat(sprintf("  Extracted: %d genes x %d cells\n", nrow(expr_mat), ncol(expr_mat)))
  expr_mat
}

# ==== HELPER: 判断是否为 Chief 细胞 ====
check_chief <- function(degs, top_n = 30) {
  chief_genes <- c("LIPF", "PGA5", "PGA3", "PGA4", "PGC", "GKN1", "GKN2", 
                   "TFF2", "CHIA", "CTSE", "RAB27A", "CEL", "CPA2", "PNLIPRP1",
                   "RBPJL", "BHLHA15", "MIST1", "SOX9")
  top30 <- head(degs$gene, top_n)
  chief_hits <- intersect(top30, chief_genes)
  list(hits = chief_hits, pct = length(chief_hits)/top_n*100,
       is_chief = length(chief_hits)/top_n*100 >= 20)
}

# ==== MAIN ====
cat("\n============================================================\n")
cat("  PIPELINE V24: Fixed expression extraction via LayerData\n")
cat("============================================================\n\n")

# STEP 1: Load
cat(">>> STEP 1: Loading RDS...\n")
seu <- readRDS("/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/epi_step6_L2_annotated_v22.rds")
cat(sprintf("Loaded: %d cells x %d genes\n", ncol(seu), nrow(seu)))

# STEP 2: Set res=0.35
cat("\n>>> STEP 2: Setting resolution=0.35\n")
seu$cluster_res035 <- as.character(seu@meta.data[["RNA_snn_res.0.35"]])
Idents(seu) <- "cluster_res035"

clust_dist <- table(seu$cluster_res035)
cat("Cluster distribution:\n")
print(clust_dist)

# STEP 3: Marker genes
b_cell_genes <- intersect(c("IGKC", "CD79A", "MS4A1", "CD19", "JCHAIN", "MZB1", "DERL3"), rownames(seu))
immune_genes <- intersect(c("CD3D", "CD3E", "CD3G", "CD2", "CD79A", "MS4A1", "CD14", "CD68", "FCGR3A", "LYZ", "CD163", "CSF1R", "LST1"), rownames(seu))
chief_genes <- intersect(c("LIPF", "PGA5", "PGA3", "PGA4", "PGC", "GKN1", "GKN2", "TFF2", "CHIA", "CTSE", "RAB27A", "CEL", "CPA2", "PNLIPRP1", "RBPJL", "BHLHA15", "MIST1", "SOX9"), rownames(seu))

cat(sprintf("B cell markers: %s\n", paste(b_cell_genes, collapse=", ")))
cat(sprintf("Immune markers: %s\n", paste(immune_genes, collapse=", ")))

# STEP 4: Filter C5 (B cells)
cat("\n============================================================\n")
cat(">>> STEP 4: Filtering C5 - B cell removal (LayerData) ===\n")
cat("============================================================\n")
c5_cells <- WhichCells(seu, idents = "5")
cat(sprintf("C5 total: %d\n", length(c5_cells)))
c5_b_pos <- filter_cells_by_markers(seu, c5_cells, b_cell_genes)
c5_clean <- setdiff(c5_cells, c5_b_pos)
cat(sprintf("C5 B-positive removed: %d, clean: %d\n", length(c5_b_pos), length(c5_clean)))

# STEP 5: Filter C9 (B cells)
cat("\n============================================================\n")
cat(">>> STEP 5: Filtering C9 - B cell removal (LayerData) ===\n")
cat("============================================================\n")
c9_cells <- WhichCells(seu, idents = "9")
cat(sprintf("C9 total: %d\n", length(c9_cells)))
c9_b_pos <- filter_cells_by_markers(seu, c9_cells, b_cell_genes)
c9_clean <- setdiff(c9_cells, c9_b_pos)
cat(sprintf("C9 B-positive removed: %d, clean: %d\n", length(c9_b_pos), length(c9_clean)))

# STEP 6: Filter C10 (Immune)
cat("\n============================================================\n")
cat(">>> STEP 6: Filtering C10 - Immune cell removal (LayerData) ===\n")
cat("============================================================\n")
c10_cells <- WhichCells(seu, idents = "10")
cat(sprintf("C10 total: %d\n", length(c10_cells)))
c10_imm_pos <- filter_cells_by_markers(seu, c10_cells, immune_genes)
c10_clean <- setdiff(c10_cells, c10_imm_pos)
cat(sprintf("C10 Immune-positive removed: %d, clean: %d\n", length(c10_imm_pos), length(c10_clean)))

# STEP 7: DEG analysis for C5 clean
cat("\n============================================================\n")
cat(">>> STEP 7: DEG analysis - C5 clean cells\n")
cat("============================================================\n")

c5_markers <- NULL
c5_is_chief <- FALSE

if (length(c5_clean) > 10) {
  # Build temp Seurat: C5_clean vs background
  # Background: random sample of other cells (not C5, C6, C9, C10, C12, C16)
  exclude_clusters <- c("5", "6", "9", "10", "12", "16")
  exclude_cells <- WhichCells(seu, idents = exclude_clusters)
  all_cells <- colnames(seu)
  bg_cells <- setdiff(all_cells, c(exclude_cells, c5_clean))
  cat(sprintf("Background pool: %d cells\n", length(bg_cells)))
  
  # Extract C5 clean expression
  cat("Extracting C5 clean expression...\n")
  c5_mat <- extract_expression_matrix(seu, c5_clean)
  
  # Extract background expression (sample up to 5000)
  cat("Extracting background expression...\n")
  bg_mat <- extract_expression_matrix(seu, bg_cells, sample_n = 5000)
  
  if (!is.null(c5_mat) && !is.null(bg_mat)) {
    common_genes <- intersect(rownames(c5_mat), rownames(bg_mat))
    merged_mat <- cbind(c5_mat[common_genes, , drop=FALSE], bg_mat[common_genes, , drop=FALSE])
    cat(sprintf("Merged: %d genes x %d cells\n", nrow(merged_mat), ncol(merged_mat)))
    
    temp_seu <- CreateSeuratObject(counts = merged_mat, assay = "RNA")
    temp_seu$group <- factor(c(rep("C5_clean", ncol(c5_mat)), rep("Background", ncol(bg_mat))))
    Idents(temp_seu) <- "group"
    temp_seu <- NormalizeData(temp_seu, verbose = FALSE)
    
    cat("Running FindMarkers (C5_clean vs Background)...\n")
    c5_markers <- FindMarkers(temp_seu, ident.1 = "C5_clean", ident.2 = "Background",
                               only.pos = TRUE, logfc.threshold = 1, min.pct = 0.2)
    c5_markers <- c5_markers %>%
      filter(p_val_adj < 0.01, avg_log2FC > 1, pct.1 > 0.2) %>%
      arrange(desc(avg_log2FC))
    c5_markers$gene <- rownames(c5_markers)
    
    cat(sprintf("C5 DEGs passing filters: %d\n", nrow(c5_markers)))
    cat("\n=== C5 TOP 30 DEGs ===\n")
    print(head(c5_markers[, c("gene", "avg_log2FC", "p_val_adj", "pct.1")], 30))
    
    c5_check <- check_chief(c5_markers)
    c5_is_chief <- c5_check$is_chief
    cat(sprintf("\nC5 Chief hits top30: %s (%.1f%%) => Chief? %s\n",
        paste(c5_check$hits, collapse=", "), c5_check$pct, ifelse(c5_is_chief, "YES", "NO")))
    
    write.csv(c5_markers, "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/DEG_C5_clean_v24.csv", row.names=FALSE)
    
    # Name C5
    top30_genes <- head(c5_markers$gene, 30)
    informative <- grep("^(RP[SL]|MT-|LINC|MIR|AC\\d{5,}|\\.)", top30_genes, value=TRUE, invert=TRUE)
    c5_name <- paste0("C5_", paste(head(informative, 2), collapse="_"))
    cat(sprintf("C5 named: %s\n", c5_name))
    cat(sprintf("Top 30 genes: %s\n", paste(top30_genes, collapse=", ")))
  }
} else {
  cat(sprintf("C5 clean cells too few (%d), skipping DEG\n", length(c5_clean)))
  c5_name <- "C5_Chief_related"
}

# STEP 8: DEG analysis for C9 clean
cat("\n============================================================\n")
cat(">>> STEP 8: DEG analysis - C9 clean cells\n")
cat("============================================================\n")

c9_markers <- NULL
c9_is_chief <- FALSE

if (length(c9_clean) > 10) {
  exclude_clusters <- c("5", "6", "9", "10", "12", "16")
  exclude_cells <- WhichCells(seu, idents = exclude_clusters)
  all_cells <- colnames(seu)
  bg_cells <- setdiff(all_cells, c(exclude_cells, c9_clean))
  
  cat("Extracting C9 clean expression...\n")
  c9_mat <- extract_expression_matrix(seu, c9_clean)
  cat("Extracting background...\n")
  bg_mat <- extract_expression_matrix(seu, bg_cells, sample_n = 5000)
  
  if (!is.null(c9_mat) && !is.null(bg_mat)) {
    common_genes <- intersect(rownames(c9_mat), rownames(bg_mat))
    merged_mat <- cbind(c9_mat[common_genes, , drop=FALSE], bg_mat[common_genes, , drop=FALSE])
    
    temp_seu <- CreateSeuratObject(counts = merged_mat, assay = "RNA")
    temp_seu$group <- factor(c(rep("C9_clean", ncol(c9_mat)), rep("Background", ncol(bg_mat))))
    Idents(temp_seu) <- "group"
    temp_seu <- NormalizeData(temp_seu, verbose = FALSE)
    
    cat("Running FindMarkers...\n")
    c9_markers <- FindMarkers(temp_seu, ident.1 = "C9_clean", ident.2 = "Background",
                               only.pos = TRUE, logfc.threshold = 1, min.pct = 0.2)
    c9_markers <- c9_markers %>%
      filter(p_val_adj < 0.01, avg_log2FC > 1, pct.1 > 0.2) %>%
      arrange(desc(avg_log2FC))
    c9_markers$gene <- rownames(c9_markers)
    
    cat(sprintf("C9 DEGs passing filters: %d\n", nrow(c9_markers)))
    cat("\n=== C9 TOP 30 DEGs ===\n")
    print(head(c9_markers[, c("gene", "avg_log2FC", "p_val_adj", "pct.1")], 30))
    
    c9_check <- check_chief(c9_markers)
    c9_is_chief <- c9_check$is_chief
    cat(sprintf("\nC9 Chief hits top30: %s (%.1f%%) => Chief? %s\n",
        paste(c9_check$hits, collapse=", "), c9_check$pct, ifelse(c9_is_chief, "YES", "NO")))
    
    write.csv(c9_markers, "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/DEG_C9_clean_v24.csv", row.names=FALSE)
    
    top30_genes <- head(c9_markers$gene, 30)
    informative <- grep("^(RP[SL]|MT-|LINC|MIR|AC\\d{5,}|\\.)", top30_genes, value=TRUE, invert=TRUE)
    c9_name <- paste0("C9_", paste(head(informative, 2), collapse="_"))
    cat(sprintf("C9 named: %s\n", c9_name))
    cat(sprintf("Top 30 genes: %s\n", paste(top30_genes, collapse=", ")))
  }
} else {
  cat(sprintf("C9 clean cells too few (%d), skipping DEG\n", length(c9_clean)))
  c9_name <- "C9_Chief_related"
}

# STEP 9: DEG analysis for C10 clean
cat("\n============================================================\n")
cat(">>> STEP 9: DEG analysis - C10 clean cells\n")
cat("============================================================\n")

c10_markers <- NULL
c10_is_chief <- FALSE

if (length(c10_clean) > 10) {
  exclude_clusters <- c("5", "6", "9", "10", "12", "16")
  exclude_cells <- WhichCells(seu, idents = exclude_clusters)
  all_cells <- colnames(seu)
  bg_cells <- setdiff(all_cells, c(exclude_cells, c10_clean))
  
  cat("Extracting C10 clean expression...\n")
  c10_mat <- extract_expression_matrix(seu, c10_clean)
  cat("Extracting background...\n")
  bg_mat <- extract_expression_matrix(seu, bg_cells, sample_n = 5000)
  
  if (!is.null(c10_mat) && !is.null(bg_mat)) {
    common_genes <- intersect(rownames(c10_mat), rownames(bg_mat))
    merged_mat <- cbind(c10_mat[common_genes, , drop=FALSE], bg_mat[common_genes, , drop=FALSE])
    
    temp_seu <- CreateSeuratObject(counts = merged_mat, assay = "RNA")
    temp_seu$group <- factor(c(rep("C10_clean", ncol(c10_mat)), rep("Background", ncol(bg_mat))))
    Idents(temp_seu) <- "group"
    temp_seu <- NormalizeData(temp_seu, verbose = FALSE)
    
    cat("Running FindMarkers...\n")
    c10_markers <- FindMarkers(temp_seu, ident.1 = "C10_clean", ident.2 = "Background",
                                only.pos = TRUE, logfc.threshold = 1, min.pct = 0.2)
    c10_markers <- c10_markers %>%
      filter(p_val_adj < 0.01, avg_log2FC > 1, pct.1 > 0.2) %>%
      arrange(desc(avg_log2FC))
    c10_markers$gene <- rownames(c10_markers)
    
    cat(sprintf("C10 DEGs passing filters: %d\n", nrow(c10_markers)))
    cat("\n=== C10 TOP 30 DEGs ===\n")
    print(head(c10_markers[, c("gene", "avg_log2FC", "p_val_adj", "pct.1")], 30))
    
    c10_check <- check_chief(c10_markers)
    c10_is_chief <- c10_check$is_chief
    cat(sprintf("\nC10 Chief hits top30: %s (%.1f%%) => Chief? %s\n",
        paste(c10_check$hits, collapse=", "), c10_check$pct, ifelse(c10_is_chief, "YES", "NO")))
    
    write.csv(c10_markers, "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/DEG_C10_clean_v24.csv", row.names=FALSE)
    
    top30_genes <- head(c10_markers$gene, 30)
    informative <- grep("^(RP[SL]|MT-|LINC|MIR|AC\\d{5,}|\\.)", top30_genes, value=TRUE, invert=TRUE)
    c10_name <- paste0("C10_", paste(head(informative, 2), collapse="_"))
    cat(sprintf("C10 named: %s\n", c10_name))
    cat(sprintf("Top 30 genes: %s\n", paste(top30_genes, collapse=", ")))
  }
} else {
  cat(sprintf("C10 clean cells too few (%d), skipping DEG\n", length(c10_clean)))
  c10_name <- "C10_Chief_related"
}

# STEP 10: Build final annotation
cat("\n============================================================\n")
cat(">>> STEP 10: Building final L2 annotation\n")
cat("============================================================\n")

# Cells to delete (clusters 6, 12, 16)
delete_clusters <- c("6", "12", "16")
delete_cells <- WhichCells(seu, idents = delete_clusters)
cat(sprintf("Delete cells (C6/C12/C16): %d\n", length(delete_cells)))

# Annotation mapping
annotation_map <- list(
  "0"  = "Pit_inflamed",
  "1"  = "MucousNeck_IL33",
  "2"  = "snRNA_Parietal",
  "3"  = "Chief_Classic_stress",
  "4"  = "Proliferating",
  "5"  = c5_name,
  "7"  = "EEC",
  "8"  = "IM_enterocyte",
  "9"  = c9_name,
  "10" = c10_name,
  "11" = "PitIM_KRT17",
  "13" = "Pit_Classic",
  "14" = "scRNA_Parietal_Cell",
  "15" = "Goblet"
)

# Apply annotations
seu$L2_v24 <- NA_character_
for (cl in names(annotation_map)) {
  cells <- WhichCells(seu, idents = cl)
  seu$L2_v24[cells] <- annotation_map[[cl]]
}

# Mark filtered cells as NA
seu$L2_v24[delete_cells] <- NA_character_
seu$L2_v24[intersect(colnames(seu), c(c5_b_pos, c9_b_pos, c10_imm_pos))] <- NA_character_

cat("\nFinal annotation distribution:\n")
print(table(seu$L2_v24, useNA = "ifany"))

# STEP 11: Nature UMAP
cat("\n============================================================\n")
cat(">>> STEP 11: Nature-style UMAP\n")
cat("============================================================\n")

# Nature journal color palette (NPG palette based)
nature_colors <- c(
  "Pit_inflamed"         = "#E64B35",
  "MucousNeck_IL33"      = "#4DBBD5",
  "snRNA_Parietal"       = "#00A087",
  "Chief_Classic_stress" = "#3C5488",
  "Proliferating"        = "#F39B7F",
  "EEC"                  = "#631879",
  "IM_enterocyte"        = "#008280",
  "PitIM_KRT17"          = "#91D1C2",
  "Pit_Classic"          = "#8491B4",
  "scRNA_Parietal_Cell"  = "#7E6148",
  "Goblet"               = "#FF7F0E"
)

# Add dynamic colors
nature_colors[c5_name] <- "#EE7733"
nature_colors[c9_name] <- "#DC0000"
nature_colors[c10_name] <- "#B09C85"

cat("Color assignments:\n")
for (nm in names(nature_colors)) {
  cat(sprintf("  %s: %s\n", nm, nature_colors[nm]))
}

# Build plot data
umap_coords <- Embeddings(seu, "umap")
plot_data <- data.frame(
  UMAP_1 = umap_coords[, 1],
  UMAP_2 = umap_coords[, 2],
  annotation = seu$L2_v24,
  stringsAsFactors = FALSE
)
plot_data <- plot_data[!is.na(plot_data$annotation), ]

# Determine order
anno_levels <- intersect(
  c("Pit_inflamed", "MucousNeck_IL33", "snRNA_Parietal", "Chief_Classic_stress",
    "Proliferating", c5_name, "EEC", "IM_enterocyte", c9_name, c10_name,
    "PitIM_KRT17", "Pit_Classic", "scRNA_Parietal_Cell", "Goblet"),
  unique(plot_data$annotation))
plot_data$annotation <- factor(plot_data$annotation, levels = anno_levels)

# Shuffle for plotting
set.seed(42)
plot_data <- plot_data[sample(nrow(plot_data)), ]

cat(sprintf("Plotting %d annotated cells\n", nrow(plot_data)))

# Arrow position
x_range <- range(plot_data$UMAP_1)
y_range <- range(plot_data$UMAP_2)
x_pad <- diff(x_range) * 0.08
y_pad <- diff(y_range) * 0.08

p <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2, color = annotation)) +
  geom_point(size = 0.12, alpha = 0.7, shape = 16) +
  scale_color_manual(values = nature_colors, name = "Cell Type") +
  theme_void(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold", margin = margin(b = 8)),
    legend.position = "right",
    legend.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 7.5),
    legend.key.size = unit(0.28, "cm"),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  xlim(x_range[1] - x_pad, x_range[2] + x_pad * 0.5) +
  ylim(y_range[1] - y_pad, y_range[2] + y_pad * 0.5) +
  ggtitle(paste0("Gastric Epithelium L2 Annotation (res=0.35, ", nrow(plot_data), " cells)"))

# Arrow axes at bottom-left (outside data area)
arrow_x <- x_range[1] - x_pad * 0.6
arrow_y <- y_range[1] - y_pad * 0.6
arrow_len <- diff(x_range) * 0.06

p <- p +
  annotate("segment", x = arrow_x, xend = arrow_x + arrow_len,
           y = arrow_y, yend = arrow_y,
           arrow = arrow(type = "closed", length = unit(0.12, "cm")),
           color = "grey30", linewidth = 0.4) +
  annotate("segment", x = arrow_x, xend = arrow_x,
           y = arrow_y, yend = arrow_y + arrow_len * 0.9,
           arrow = arrow(type = "closed", length = unit(0.12, "cm")),
           color = "grey30", linewidth = 0.4) +
  annotate("text", x = arrow_x + arrow_len * 1.15, y = arrow_y - diff(y_range) * 0.008,
           label = "UMAP1", size = 2.8, color = "grey30", hjust = 0) +
  annotate("text", x = arrow_x - diff(x_range) * 0.008, y = arrow_y + arrow_len * 1.1,
           label = "UMAP2", size = 2.8, color = "grey30", hjust = 1, vjust = 0)

# Save
png_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/umap_L2_v24_Nature.png"
pdf_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/umap_L2_v24_Nature.pdf"

ggsave(png_path, p, width = 10, height = 7, dpi = 300, bg = "white")
cat(sprintf("PNG saved: %s\n", png_path))

ggsave(pdf_path, p, width = 10, height = 7, device = cairo_pdf, bg = "white")
cat(sprintf("PDF saved: %s\n", pdf_path))

# STEP 12: Save RDS
cat("\n============================================================\n")
cat(">>> STEP 12: Saving final RDS\n")
cat("============================================================\n")
rds_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/epi_step6_L2_v24.rds"
saveRDS(seu, rds_path)
cat(sprintf("RDS saved: %s\n", rds_path))

# SUMMARY
cat("\n============================================================\n")
cat(">>> PIPELINE V24 COMPLETED\n")
cat("============================================================\n")
cat(sprintf("Cells analyzed: %d\n", ncol(seu)))
cat(sprintf("Annotated: %d\n", sum(!is.na(seu$L2_v24))))
cat(sprintf("Cell types: %d\n", length(unique(na.omit(seu$L2_v24)))))

cat("\n--- C5/C9/C10 Judgment Summary ---\n")
cat(sprintf("C5: %.0f cells, B-removed=%d, clean=%d, Chief=%s\n",
    length(c5_cells), length(c5_b_pos), length(c5_clean), ifelse(c5_is_chief, "YES", "NO")))
cat(sprintf("C9: %.0f cells, B-removed=%d, clean=%d, Chief=%s\n",
    length(c9_cells), length(c9_b_pos), length(c9_clean), ifelse(c9_is_chief, "YES", "NO")))
cat(sprintf("C10: %.0f cells, Imm-removed=%d, clean=%d, Chief=%s\n",
    length(c10_cells), length(c10_imm_pos), length(c10_clean), ifelse(c10_is_chief, "YES", "NO")))

cat("\nDONE\n")
