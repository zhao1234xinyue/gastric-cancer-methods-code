# Script 2: Marker dotplot for the 14 major cell types.
# Figure correspondence: related to Extended Data Fig. S1c (same 14 major
# cell types), but NOT the displayed version: the gene panel, gene order and
# colour scale differ from S1c. S1c has no one-to-one script in this directory.
# Environment: R, Seurat, ggplot2, scales.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(scales)
})

seu_file <- Sys.getenv("ANNOTATED_RDS", "annotated.rds")
out_dir  <- Sys.getenv("DOTPLOT_OUT", "dotplot_out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Final v15 marker panel.
genes_by_group <- list(
  GMC            = c("MUC6", "LIPF"),
  PMC            = c("GKN1", "TFF1", "MUC5AC"),
  Enteroendocrine= c("CHGA", "CHGB", "SCG2", "SCG5"),
  PC             = c("MKI67", "STMN1", "TOP2A"),
  Cancer.cell    = c("KRT17", "OLFM4", "CEACAM5"),
  T.cell         = c("CD3D", "CD2", "CD3E"),
  B.cell         = c("MS4A1", "CD79A", "CD74", "HLA-DRA"),
  Plasma         = c("JCHAIN", "MZB1", "SDC1"),
  NK             = c("GNLY", "NKG7", "KLRD1", "GZMB"),
  Macrophage     = c("CD68", "CD163", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "APOE"),
  Fibroblast     = c("LUM", "DCN", "COL1A2", "COL1A1", "COL3A1"),
  SMC            = c("MYL9", "CALD1", "ACTA2", "TPM2", "TAGLN"),
  Endothelial    = c("CLDN5", "EMCN", "VWF", "RAMP2", "PLVAP"),
  Mast.cell      = c("TPSAB1", "CPA3", "MS4A2", "GATA2")
)

seu <- readRDS(seu_file)
features <- unique(unlist(genes_by_group, use.names = FALSE))
dp <- DotPlot(seu, features = features, group.by = "celltype") +
  scale_color_gradient(low = "#F7FBFF", high = "#08306B",
                       limits = c(0, 2.5), oob = squish,
                       name = "Avg. scaled expression") +
  scale_size_continuous(range = c(0.5, 4.2), name = "% expressed") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

ggsave(file.path(out_dir, "marker_dotplot.pdf"), dp,
       width = 260, height = 210, units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "marker_dotplot.png"), dp,
       width = 260, height = 210, units = "mm", dpi = 300, bg = "white")
