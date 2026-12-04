# ============================================================
# Finalize v24: Load .qs, fix labels, save RDS with gzip, regenerate UMAP
# ============================================================

library(Seurat)
library(tidyverse)
library(patchwork)

set.seed(42)

cat(">>> Loading .qs file...\n")
seu <- qs::qread("/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/epi_step6_L2_v24_fixed.qs")
cat(sprintf("Loaded: %d cells x %d genes\n", ncol(seu), nrow(seu)))

# Fix any remaining weird labels
seu$L2_v24 <- as.character(seu$L2_v24)
seu$L2_v24[seu$L2_v24 == "C9_"] <- "C9_unresolved"
seu$L2_v24 <- factor(seu$L2_v24)

# Save RDS with faster gzip compression
cat("\n>>> Saving RDS with gzip compression...\n")
rds_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/epi_step6_L2_v24.rds"
saveRDS(seu, rds_path, compress = "gzip")
cat(sprintf("RDS saved: %s\n", rds_path))
cat(sprintf("File size: %s\n", system(paste("ls -lh", rds_path), intern = TRUE)))

# Generate final UMAP
cat("\n>>> Generating final UMAP...\n")

nature_colors <- c(
  "Pit_inflamed"         = "#E64B35",
  "MucousNeck_IL33"      = "#4DBBD5",
  "snRNA_Parietal"       = "#00A087",
  "Chief_Classic_stress" = "#3C5488",
  "Proliferating"        = "#F39B7F",
  "C5_GAST_REG1A"        = "#EE7733",
  "EEC"                  = "#631879",
  "IM_enterocyte"        = "#008280",
  "C9_unresolved"        = "#DC0000",
  "C10_NME2_FABP1"       = "#B09C85",
  "PitIM_KRT17"          = "#91D1C2",
  "Pit_Classic"          = "#8491B4",
  "scRNA_Parietal_Cell"  = "#7E6148",
  "Goblet"               = "#FF7F0E"
)

umap_coords <- Embeddings(seu, "umap")
plot_data <- data.frame(
  UMAP_1 = umap_coords[, 1],
  UMAP_2 = umap_coords[, 2],
  annotation = seu$L2_v24,
  stringsAsFactors = FALSE
)
plot_data <- plot_data[!is.na(plot_data$annotation), ]

anno_levels <- c("Pit_inflamed", "MucousNeck_IL33", "snRNA_Parietal", "Chief_Classic_stress",
                 "Proliferating", "C5_GAST_REG1A", "EEC", "IM_enterocyte", 
                 "C9_unresolved", "C10_NME2_FABP1", "PitIM_KRT17", "Pit_Classic",
                 "scRNA_Parietal_Cell", "Goblet")
anno_levels <- intersect(anno_levels, unique(plot_data$annotation))
plot_data$annotation <- factor(plot_data$annotation, levels = anno_levels)

set.seed(42)
plot_data <- plot_data[sample(nrow(plot_data)), ]

cat(sprintf("Plotting %d cells\n", nrow(plot_data)))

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

png_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/umap_L2_v24_final.png"
pdf_path <- "/home/argo/谷雨26暑假任务/Immune/Epithe/epi_annotation_full/umap_L2_v24_final.pdf"

ggsave(png_path, p, width = 10, height = 7, dpi = 300, bg = "white")
cat(sprintf("PNG saved: %s\n", png_path))
ggsave(pdf_path, p, width = 10, height = 7, device = cairo_pdf, bg = "white")
cat(sprintf("PDF saved: %s\n", pdf_path))

cat("\nDONE\n")
