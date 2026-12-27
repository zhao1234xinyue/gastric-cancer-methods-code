# Script 2: inferCNV heatmap (snRNA-seq and scRNA-seq panels).
# Figure correspondence: Extended Data Fig. S3a right (two-panel inferCNV
# heatmap, snRNA-seq / scRNA-seq).
# Environment: R, infercnv (>=1.14), magick (ImageMagick/ghostscript for PDF rasterising).
#
# The heatmap is regenerated with infercnv::plot_cnv from the final infercnv
# objects written by infercnv::run (run.final.infercnv_obj) of the snRNA-seq
# (v5) and scRNA-seq (v6) runs; the two panels are stacked into one figure.
#
# Environment variables
#   CNV_SN_OBJ      snRNA-seq final infercnv object (run.final.infercnv_obj)
#   CNV_SC_OBJ      scRNA-seq final infercnv object
#   CNV_SN_TITLE    panel title for snRNA (default snRNA-seq)
#   CNV_SC_TITLE    panel title for scRNA (default scRNA-seq)
#   CNV_FIG_OUT     output directory (default infercnv_figure2)
#   CNV_PLOT_PNG    also write a single combined PNG (default 1)

suppressPackageStartupMessages({
  library(infercnv)
  library(magick)
})

set.seed(123)
sn_obj <- Sys.getenv("CNV_SN_OBJ", "cnv_v5_infercnv_obj")
sc_obj <- Sys.getenv("CNV_SC_OBJ", "cnv_v6_infercnv_obj")
sn_title <- Sys.getenv("CNV_SN_TITLE", "snRNA-seq")
sc_title <- Sys.getenv("CNV_SC_TITLE", "scRNA-seq")
out_dir <- Sys.getenv("CNV_FIG_OUT", "infercnv_figure2")
write_png <- as.integer(Sys.getenv("CNV_PLOT_PNG", "1")) == 1
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Replot one platform's heatmap from its final infercnv object. plot_cnv
# reproduces the original infercnv.pdf (same auto-threshold and clustering).
# Output is PNG so the two panels can be stacked without PDF rasterising.
replot <- function(obj_path, title, tag) {
  if (!file.exists(obj_path)) stop("infercnv object not found: ", obj_path)
  ic <- readRDS(obj_path)
  od <- file.path(out_dir, tag)
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  infercnv::plot_cnv(
    infercnv_obj = ic,
    out_dir = od,
    title = title,
    obs_title = "Observations (Cells)",
    ref_title = "References (Cells)",
    cluster_by_groups = TRUE,
    plot_chr_scale = FALSE,
    output_filename = "infercnv_heatmap",
    output_format = "png",
    write_expr_matrix = FALSE
  )
  png <- file.path(od, "infercnv_heatmap.png")
  if (!file.exists(png)) stop("plot_cnv did not write ", png)
  message(tag, " heatmap written to ", png)
  png
}

sn_png <- replot(sn_obj, sn_title, "snRNA")
sc_png <- replot(sc_obj, sc_title, "scRNA")

# Stack the two platform panels vertically into Figure 2.
sn_img <- magick::image_read(sn_png)
sc_img <- magick::image_read(sc_png)
# match widths so the two panels align
w <- min(magick::image_info(sn_img)$width, magick::image_info(sc_img)$width)
sn_img <- magick::image_resize(sn_img, paste0(w, "x"))
sc_img <- magick::image_resize(sc_img, paste0(w, "x"))
combined <- magick::image_append(c(sn_img, sc_img), stack = TRUE)

if (write_png)
  magick::image_write(combined, file.path(out_dir, "figure2_infercnv_heatmap.png"))
message("inferCNV heatmap written to ", out_dir)
