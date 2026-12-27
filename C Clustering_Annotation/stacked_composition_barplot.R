# Figure correspondence: none in the final figures. Produces a per-sample
# 100% stacked composition barplot; Extended Data Fig. S1d and the other
# displayed proportion panels are grouped mean +/- SE barplots with sample
# dots, not stacked bars.
# Environment: R 4.2.2, ggplot2, dplyr.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

stack_file <- Sys.getenv("COMP_STACK_CSV", "composition_long.csv")
order_file <- Sys.getenv("COMP_STACK_ORDER", "")
out_dir <- Sys.getenv("COMP_STACK_OUT", "composition_stacked_plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

FAM_ORDER <- c("Epithelial", "Immune", "Stromal")
PALETTE <- c(
  "PMC" = "#4DBBD5", "GMC" = "#E64B35", "Enteroendocrine" = "#F39B7F",
  "PC" = "#8491B4", "Cancer cell" = "#B2182B", "T cell" = "#3C5488",
  "Plasma" = "#E69F00", "B cell" = "#56B4E9", "Macrophage" = "#CC79A7",
  "NK" = "#009E73", "Mast cell" = "#D55E00", "Fibroblast" = "#00A087",
  "Endothelial" = "#7E6148", "SMC" = "#B09C09"
)
SC_DS_COLORS <- c("#1F3B73", "#2E5C9E", "#3D7BC7", "#1F7A8C", "#2E6E9E", "#4A5A9E")
SN_DS_COLORS <- c("#8B1A1A", "#B03030", "#C85858")

d <- read.csv(stack_file, stringsAsFactors = FALSE)
names(d) <- sub("^\ufeff", "", names(d))
d$ctype <- trimws(as.character(d$ctype))
d$sample <- as.character(d$sample)
d$dataset <- as.character(d$dataset)
d$platform <- as.character(d$platform)

# ---- sample order: platform (scRNA then snRNA) > dataset > sample ----------
if (nzchar(order_file) && file.exists(order_file)) {
  sm <- read.csv(order_file, stringsAsFactors = FALSE)
  names(sm) <- sub("^\ufeff", "", names(sm))
  sm <- sm[, c("sample", "dataset", "platform"), drop = FALSE]
} else {
  sm <- unique(d[, c("sample", "dataset", "platform"), drop = FALSE])
}
sm$pord <- ifelse(sm$platform == "scRNA", 0L, 1L)
sm <- sm[order(sm$pord, sm$dataset, sm$sample), , drop = FALSE]
rownames(sm) <- NULL
sm$x <- seq_len(nrow(sm)) - 1L

# ---- cell-type order: major class, then total cells descending -------------
ct_tab <- unique(d[, c("ctype", "ctype_L1"), drop = FALSE])
tot <- aggregate(n ~ ctype, data = d, FUN = sum)
tot <- merge(tot, ct_tab, by = "ctype", all.x = TRUE)
tot <- tot[order(match(tot$ctype_L1, FAM_ORDER), -tot$n), , drop = FALSE]
ctypes <- tot$ctype
d$ctype <- factor(d$ctype, levels = ctypes)

d$x <- sm$x[match(d$sample, sm$sample)]
d <- d[!is.na(d$x), , drop = FALSE]

# ---- dataset blocks ---------------------------------------------------------
ds_list <- by(sm, list(sm$platform, sm$dataset), function(s)
  data.frame(platform = s$platform[1], dataset = s$dataset[1],
             xmin = min(s$x), xmax = max(s$x), count = nrow(s)))
ds_info <- do.call(rbind, ds_list)
rownames(ds_info) <- NULL
ds_info <- ds_info[order(ds_info$platform, ds_info$dataset), , drop = FALSE]

sc_ds <- ds_info[ds_info$platform == "scRNA", , drop = FALSE]
sn_ds <- ds_info[ds_info$platform == "snRNA", , drop = FALSE]
if (nrow(sc_ds)) {
  sc_ds$col <- SC_DS_COLORS[(seq_len(nrow(sc_ds)) - 1L) %% length(SC_DS_COLORS) + 1L]
}

plat_bg <- do.call(rbind, lapply(split(ds_info, ds_info$platform), function(s)
  data.frame(platform = s$platform[1], xmin = min(s$xmin) - 0.8,
             xmax = max(s$xmax) + 0.8, count = sum(s$count))))
plat_bg$xc <- (plat_bg$xmin + plat_bg$xmax) / 2
plat_bg$lab <- paste0(plat_bg$platform, "  (", plat_bg$count, " samples)")
plat_bg$col <- ifelse(plat_bg$platform == "scRNA", "#8B1A1A", "#1F4E79")

gapx <- if (nrow(sc_ds)) max(sc_ds$xmax) + 0.5 else NA_real_

# ---- plot -------------------------------------------------------------------
p <- ggplot() +
  geom_rect(data = plat_bg, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
            fill = "#FAFAFA", color = NA, inherit.aes = FALSE)
if (!is.na(gapx)) {
  p <- p + geom_rect(aes(xmin = gapx - 0.06, xmax = gapx + 0.06, ymin = 0, ymax = 1),
                     fill = "#BBBBBB", color = NA, inherit.aes = FALSE)
}
p <- p +
  geom_col(data = d, aes(x = x, y = prop, fill = ctype), width = 0.92,
           position = position_stack(reverse = TRUE)) +
  scale_x_continuous(limits = c(-1, nrow(sm)), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.30), expand = c(0, 0),
                     breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c("0.00", "0.25", "0.50", "0.75", "1.00")) +
  scale_fill_manual(values = PALETTE, breaks = ctypes, drop = FALSE) +
  labs(x = NULL, y = "Cell fraction", fill = "Cell type",
       title = sprintf("Cell-type composition per sample (scRNA %d / snRNA %d)",
                       sum(sm$platform == "scRNA"), sum(sm$platform == "snRNA")))

# scRNA dataset colour blocks + names
if (nrow(sc_ds)) {
  p <- p +
    geom_rect(data = sc_ds, aes(xmin = xmin - 0.46, xmax = xmax + 0.46,
                                ymin = 1.010, ymax = 1.072),
              fill = sc_ds$col, color = "#333333", linewidth = 0.3,
              inherit.aes = FALSE) +
    geom_text(data = sc_ds, aes(x = (xmin + xmax) / 2, y = 1.078, label = dataset),
              angle = 55, hjust = 0, vjust = 0, size = 2.8,
              color = "#222222", inherit.aes = FALSE)
}
# snRNA continuous colour block
if (nrow(sn_ds)) {
  sn_block <- data.frame(xmin = min(sn_ds$xmin) - 0.5, xmax = max(sn_ds$xmax) + 0.5)
  p <- p +
    geom_rect(data = sn_block, aes(xmin = xmin, xmax = xmax, ymin = 1.010, ymax = 1.072),
              fill = SN_DS_COLORS[1], color = "#333333", linewidth = 0.3,
              inherit.aes = FALSE)
}
# platform labels
p <- p +
  geom_text(data = plat_bg, aes(x = xc, y = 1.18, label = lab),
            color = plat_bg$col, fontface = "bold", size = 4.4,
            inherit.aes = FALSE) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_line(color = "black", linewidth = 0.3),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 12),
    plot.title = element_text(size = 14, hjust = 0.5),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 9),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(file.path(out_dir, "celltype_composition_stacked.pdf"), p,
       width = 26, height = 8.6, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "celltype_composition_stacked.png"), p,
       width = 26, height = 8.6, units = "in", dpi = 300, bg = "white")
