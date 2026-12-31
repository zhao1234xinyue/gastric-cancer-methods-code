# Spatial transcriptomics deconvolution with RCTD (spacexr).
# Reference: scRNA-seq Seurat object; query: 10x Visium spatial transcriptomics
# (either a processed Seurat object with an SCT assay or the raw outs directory).
# Runs RCTD in doublet and/or full mode, exports per-spot cell-type calls and
# normalized cell-type weights, and generates spatial plots and a weight pie chart.
# Figure correspondence: no standalone final figure specified here.
#
# Environment: R, spacexr (RCTD), Seurat, Matrix, tidyverse, patchwork, gtools,
# scatterpie, grid, RColorBrewer, plyr, argparse.
# Usage: Rscript Script1_spatial_rctd.R --scRNA <ref.rds> --ST_mtx <outs_dir> \
#          --outdir <result_dir> --prefix <sample> --ident celltype_L2 \
#          --mode both [--marker <marker.tsv>] [--report <methods_doc.docx>]
#        SpatialPlot_v5.R must be available in the working directory or given
#        via SPATIAL_PLOT_SCRIPT; paths are supplied via CLI arguments.

suppressPackageStartupMessages({
  library(argparse)
})

library(future)
plan("sequential")
options(mc.cores = 4)
options(future.globals.maxSize = 40 * 1024^3)

parser <- ArgumentParser()
parser$add_argument('--scRNA', help='RDS file', required=T)
parser$add_argument("--ST", help="ST data path, Seurat object with SCT assay, .rds file")
parser$add_argument("--ST_mtx", help="ST sparse matrix path, outs directory which include spatial directory")
parser$add_argument('--outdir', help='outdir of result, [default %(default)s]', default='.')
parser$add_argument('--prefix', help='prefix of outdir, [default %(default)s]', default='program')
parser$add_argument('--assay', help='assay in scrna, RNA or SCT, [default %(default)s]', default='RNA')
parser$add_argument("--subset", type="integer", help="subset scrna rds, max number for each cluster: eq 1000, [default %(default)s]", default=1)
parser$add_argument("--subsample", help="sample in scrna used to analysis, split by , [default %(default)s]", default="all")
parser$add_argument("--subcluster", help="celltype in scrna used to analysis, split by , [default %(default)s]", default="all")
parser$add_argument("--ident", help="colname of metadata, used for celltype in scrna, cell.type cluster.type seurat_clusters, [default %(default)s]")
parser$add_argument("--clusterorder", help = "the cluster order in scrna , [default %(default)s]", default='F')
parser$add_argument("--mode", help = "doublet or full or both, doublet for SD, [default %(default)s]", default='both')
parser$add_argument("--marker", help = "marker gene file")
parser$add_argument("--image_alpha", help = "for spatial_featureplot, HE image alpha", default=0.4, type="numeric")
parser$add_argument("--pt_size_factor", help = "for spatial_featureplot, HE image pt_size_factor", default=1.4, type="numeric")
parser$add_argument("--pt_shape", help = "for spatial_featureplot, square: 22, circle: 21 ", default=22, type="numeric")
parser$add_argument("--color", help="one col, color file, [default %(default)s]", default='F')
parser$add_argument("--report", help="optional methods report file to copy into outdir")
args <- parser$parse_args()

suppressPackageStartupMessages({
library(spacexr)
library(Matrix)
library(Seurat)
library(tidyverse)
library(patchwork)
library(gtools)
library(scatterpie)
library(grid)
library(RColorBrewer)
library(plyr)
})

spatial_plot_script <- Sys.getenv("SPATIAL_PLOT_SCRIPT", "SpatialPlot_v5.R")
if (!file.exists(spatial_plot_script)) {
    stop(paste("SpatialPlot helper not found:", spatial_plot_script))
}
source(spatial_plot_script)

createDir <- function(dir){
    if(!dir.exists(dir)){
        dir.create(dir, recursive=T)
    }
}

subsetRDS <- function(seuratObj, subset=list()){
    if(length(subset)!=0){
        meta <- seuratObj@meta.data
        for(name in names(subset)){
            if(subset[[name]][1]!='all'){
                meta <- meta[meta[, name] %in% subset[[name]], ]
            }
            print(unique(meta[, name]))
        }
        seuratObj <- subset(seuratObj, cells=rownames(meta))
    }
    return(seuratObj)
}

editRDS <- function(args){
    seurat_object <- readRDS(args$scRNA)
    if(args$subsample!='all'){
        args$subsample <- unlist(strsplit(args$subsample, split=','))
    }
    if(args$subcluster!='all'){
        args$subcluster <- unlist(strsplit(args$subcluster, split=','))
        seurat_object <- subset(seurat_object, idents=args$subcluster)
    }
    subset_list <- list()
    if(!("sample" %in% colnames(seurat_object@meta.data))){
        seurat_object$sample <- seurat_object$orig.ident
    }
    subset_list$sample <- args$subsample

    seurat_object <- subsetRDS(seurat_object, subset=subset_list)
    if(!is.null(args$ident)){
        Idents(seurat_object) <- seurat_object@meta.data[, args$ident]
    }
    if(args$clusterorder!='F'){
        args$clusterorder <- unlist(strsplit(args$clusterorder, split=','))
        levels(seurat_object) <- args$clusterorder
    }
    if(as.numeric(args$subset) > 1){
        seurat_object <- subset(seurat_object, downsample=as.numeric(args$subset))
    }
    DefaultAssay(seurat_object) <- args$assay
    print(table(Idents(seurat_object)))
    return(seurat_object)
}

getMarker <- function(i, seurat_object, marker){
    marker_name <- marker[marker[,1]==i, 2]
    if(length(marker_name)==0)next
    marker_name <- unlist(strsplit(marker_name, split=","))
    error <- marker_name[!(marker_name %in% rownames(seurat_object))]
    if(length(error)>0){
        print("error marker: ")
        print(paste(error, collapse=", "))
    }
    marker_name <- marker_name[marker_name %in% rownames(seurat_object)] %>% unique()
    return(marker_name)
}

parserMarker <- function(seurat_object, marker, preanno=FALSE, split=FALSE){
    celltype <- levels(seurat_object)
    if(preanno){
        celltype <- marker[,1]
    }
    features <- c()
    features_list <- list()

    for(i in celltype){
        if(!(i %in% marker[,1])){
            print(paste0("not find celltype: ", i))
            next
        }
        marker_name <- getMarker(i, seurat_object, marker)
        features <- c(features, marker_name)
        features_list[[as.character(i)]] <- marker_name
    }

    return(list(features_list, unique(features)))
}

spatial_featureplot <- function(seurat_object, feature, dir){
    for(s in names(seurat_object@images)){
        p <- SpatialPlot(seurat_object, images=s, features = feature, ncol = 1, pt.size.factor=as.numeric(args$pt_size_factor), crop=TRUE, image.alpha=0.4, shape=args$pt_shape) + theme(legend.position = "right")

        feature <- str_replace_all(feature, c("/"="_", " "="_"))
        pdf <- paste0(file.path(dir, args$prefix), '_', feature, '_', s, '_spatialFeature.pdf')
        width <- nchar(feature)/15+6
        plotFunc(p, pdf, pdfwidth=width, pdfheight=6)
    }
}

makeRef <- function(scRNA){
    counts <- GetAssayData(scRNA, slot='counts')
    meta_data <- scRNA@meta.data
    cell_types <- Idents(scRNA)
    cell_types <- factor(cell_types, levels=levels(scRNA))
    nUMI <- meta_data$nCount_RNA
    names(nUMI) <- colnames(scRNA)

    reference <- Reference(counts, cell_types, nUMI, n_max_cells = 2000, min_UMI = 500)

    print(table(reference@cell_types))
    return(reference)
}

makeSpatial <- function(args){
    if(!is.null(args$ST_mtx)){
        stRNA <- Load10X_Spatial(data.dir = args$ST_mtx)
        stRNA <- NormalizeData(stRNA)
    }else if(!is.null(args$ST)){
        stRNA <- readRDS(args$ST)
    }else{
        print("ERROR: ST_mtx or ST must specified")
    }

    counts <- GetAssayData(stRNA, slot='counts')

    coords <- GetTissueCoordinates(stRNA)
    if(all(c("x","y") %in% colnames(coords))){
        coords <- coords[, c("x","y")]
    } else if(all(c("col","row") %in% colnames(coords))){
        coords <- coords[, c("col","row")]
        colnames(coords) <- c("x","y")
    } else if(all(c("imagerow","imagecol") %in% colnames(coords))){
        coords <- coords[, c("imagerow","imagecol")]
        colnames(coords) <- c("x","y")
    } else {
        stop(paste("Unknown spatial coordinate columns:", paste(colnames(coords), collapse=", ")))
    }

    nUMI <- colSums(counts)
    SpatialRNA <- SpatialRNA(coords, counts, nUMI)

    return(list(stRNA, SpatialRNA))
}

plotFunc <- function(pic, pdf, pdfwidth=6, pdfheight=6, png=TRUE){
    pdf(pdf, width=pdfwidth, height=pdfheight, bg='white')
    print(pic)
    dev.off()
    if(png){
        png <- gsub('pdf$', 'png', pdf)
        png(png, width=pdfwidth, height=pdfheight, res=200, units='in')
        print(pic)
        dev.off()
    }
}

getSpatialWidthHeight <- function(seurat_object, p){
    image_info <- dim(GetImage(seurat_object, resolution='hires')$raster)
    image_h <- image_info[1]
    image_w <- image_info[2]
    if(image_w/image_h>1.3){
        height <- 7
        width <- height * image_w/image_h - 1.5
        p <- p & theme(legend.position="bottom")
    }else if(image_w/image_h>0.9){
        height <- 7
        width <- height * image_w/image_h
    }else{
        height <- 10
        width <- height * image_w/image_h + 1.5
    }
    return(list(width, height))
}

UMI_cutoff <- function(nUMI) {
    return (pmax(0.25, 2 - log(nUMI,2) / 5))
}

plot_weights <- function (cell_type_names, puck, resultsdir, weights, minUMI = 100,
    maxUMI = 2e+05, min_val = 0, max_val = 1, counter_barcodes = NULL,
    my_pal = NULL, xlim = NULL, ylim = NULL, size = 1.5, alpha = 1,
    small_point = F)
{
    plots <- vector(mode = "list", length = length(cell_type_names))
    for (i in 1:length(cell_type_names)) {
        cell_type <- cell_type_names[i]
        my_cond <- weights[, cell_type] > UMI_cutoff(puck@nUMI)
        plot_var <- weights[, cell_type]
        names(plot_var) = rownames(weights)
        if (sum(my_cond) > 0)
            p <- plot_puck_wrapper(puck, plot_var, NULL,
                minUMI = minUMI, maxUMI = maxUMI, min_val = min_val,
                max_val = max_val, title = cell_type, my_cond = my_cond,
                counter_barcodes = counter_barcodes, my_pal = my_pal,
                xlim = xlim, ylim = ylim, size = size, alpha = alpha,
                small_point = small_point)
            p <- p + theme(labs(color="weight"), plot.title=element_text(hjust=0.5))

            cell_type <- str_replace_all(cell_type, c(' '='_', '\\/'='_'))
            pdf <- paste0(args$outdir, "/", args$prefix, "_celltype_weights_", cell_type, ".pdf")
            plotFunc(p, pdf, pdfwidth=7, pdfheight=8)
    }
}

plot_weights_pie <- function (proportion, spatial_location, colors = NULL, radius = NULL, outdir = NULL,
    seed = NULL)
{
    res_df <- as.data.frame(proportion)
    res_df <- res_df[, mixedsort(colnames(res_df))]
    location <- as.data.frame(spatial_location)
    if (sum(rownames(res_df) == rownames(location)) != nrow(res_df)) {
        stop("The rownames of proportion data does not match with the rownames of spatial location data")
    }
    colorCandidate = c("#1e77b4", "#ff7d0b", "#ceaaa3", "#2c9f2c",
        "#babc22", "#d52828", "#9267bc", "#8b544c", "#e277c1",
        "#d42728", "#adc6e8", "#97df89", "#fe9795", "#4381bd",
        "#f2941f", "#5aa43a", "#cc4d2e", "#9f83c8", "#91675a",
        "#da8ec8", "#929292", "#c3c237", "#b4e0ea", "#bacceb",
        "#f7c685", "#dcf0d0", "#f4a99f", "#c8bad8", "#F56867",
        "#FEB915", "#C798EE", "#59BE86", "#7495D3", "#D1D1D1",
        "#6D1A9C", "#15821E", "#3A84E6", "#997273", "#787878",
        "#DB4C6C", "#9E7A7A", "#554236", "#AF5F3C", "#93796C",
        "#F9BD3F", "#DAB370", "#877F6C", "#268785", "#f4f1de",
        "#e07a5f", "#3d405b", "#81b29a", "#f2cc8f", "#a8dadc",
        "#f1faee", "#f08080")
    if (is.null(colors)) {
        if (ncol(res_df) > length(colorCandidate)) {
            colors = colorRampPalette(colorCandidate)(ncol(res_df))
        }
        else {
            if (is.null(seed)) {
                iseed = 12345
            }
            else {
                iseed = seed
            }
            set.seed(iseed)
            colors = colorCandidate[sample(1:length(colorCandidate),
                ncol(res_df))]
        }
    }
    else {
        colors = colors
    }
    data <- cbind(res_df, location)
    ct.select <- colnames(res_df)
    if (is.null(radius)) {
        radius <- (max(data$x) - min(data$x)) * (max(data$y) -
            min(data$y))
        radius <- radius/nrow(data)
        radius <- radius/pi
        radius <- sqrt(radius) * 0.85
    }
    else {
        radius <- radius
    }

    p <- suppressMessages(
        ggplot() +
        geom_scatterpie(aes(x = x, y = y, r = radius), data = data, cols = ct.select, color = NA) +
        coord_fixed() +
        coord_flip() +
        scale_x_reverse() +

        scale_fill_manual(values = colors) +
        theme(plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"),
            panel.background = element_blank(), plot.background = element_blank(),
            panel.border = element_rect(colour = "grey89", fill = NA, size = 0.5),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            axis.title = element_blank(),
            legend.title = element_text(size = 16),
            legend.text = element_text(size = 15),
            legend.key = element_rect(colour = "transparent", fill = "white"),
            legend.key.size = unit(0.45, "cm"),
            strip.text = element_text(size = 16),
            legend.position = "bottom") +
        guides(fill = guide_legend(title = "Cell Type")))

    pdf <- paste0(outdir, "/", args$prefix, "_celltype_weights_pie.pdf")
    plotFunc(p, pdf, pdfwidth=9, pdfheight=10)
}

plot_weights_unthreshold <- function (cell_type_names, puck, resultsdir, weights, ylimit = c(0,
    1), counter_barcodes = NULL, my_pal = NULL, xlim = NULL,
    ylim = NULL, size = 1.5, alpha = 1, small_point = F, minUMI = 100,
    maxUMI = 2e+05, min_val = 0, max_val = 1)
{
    plots <- vector(mode = "list", length = length(cell_type_names))
    for (i in 1:length(cell_type_names)) {
        cell_type = cell_type_names[i]
        plot_var <- weights[, cell_type]
        names(plot_var) = rownames(weights)
        if (sum(weights[, cell_type]) > 0)
            p <- plot_puck_wrapper(puck, plot_var, NULL,
                minUMI = minUMI, maxUMI = maxUMI, min_val = min_val,
                max_val = max_val, title = cell_type, counter_barcodes = counter_barcodes,
                my_pal = my_pal, xlim = xlim, ylim = ylim, size = size,
                alpha = alpha, small_point = small_point)
            p <- p +
                theme(labs(color="weight"), plot.title=element_text(hjust=0.5)) +
                coord_flip() +
                coord_fixed()
            cell_type <- str_replace_all(cell_type, c(' '='_', '\\/'='_'))
            pdf <- paste0(args$outdir, "/", args$prefix, "_celltype_weights_unthreshold_", cell_type, ".pdf")
            plotFunc(p, pdf, pdfwidth=7, pdfheight=8)
    }
}

runRCTD <- function(spatialRNA, stRNA, reference){
    print(dim(stRNA))
    myRCTD <- create.RCTD(spatialRNA, reference,
        max_cores = 8, gene_cutoff = 0.000125, fc_cutoff = 0.5, UMI_min = 0, UMI_max = Inf, counts_MIN = 0, UMI_min_sigma = 0)

    print(args$mode)
    if(args$mode=="doublet" || args$mode=="both"){
        mode <- "doublet"
        outdir <- file.path(args$outdir, paste0('mode_', mode))
        createDir(outdir)
        myRCTD <- run.RCTD(myRCTD, doublet_mode = mode)
        save(myRCTD, file=paste0(file.path(outdir, args$prefix), '_RCTD_result_', mode, '.rdata'))
        load(paste0(file.path(outdir, args$prefix), '_RCTD_result_', mode, '.rdata'))

        results <- myRCTD@results
        print(dim(results$results_df))

        results_df <- results$results_df
        merged_df <- merge(results_df[, 1:3], as.matrix(results$weights_doublet), by = "row.names", all = TRUE) %>%
            set_names("barcode", "spot_class", "first_type", "second_type", "first_type_weight", "second_type_weight")
        write.table(merged_df, paste0(file.path(outdir, args$prefix), '_spot_celltype.xls'), sep="\t", row.names=F, quote=F)

        first_type_df <- results_df['first_type']
        if(nrow(results_df) != dim(stRNA)[2]){
            barcode_mis <- colnames(stRNA)[!(colnames(stRNA) %in% rownames(first_type_df))]
            print(barcode_mis)
            first_type_levels <- levels(first_type_df[['first_type']])
            first_type_df[, 'first_type'] <- as.character(first_type_df[, 'first_type'])
            first_type_df[barcode_mis, ] <- 'Unknown'
            first_type_df[, 'first_type'] <- factor(first_type_df[, 'first_type'], levels=c(first_type_levels, 'Unknown'))
        }

        stRNA <- AddMetaData(stRNA, metadata = first_type_df)
        Idents(stRNA) <- stRNA$first_type

        colors <- color[1:length(levels(stRNA))]
        names(colors) <- levels(stRNA)

        p <- SpatialPlot(stRNA, cols = colors, images='slice1', label = FALSE, label.size = 3, ncol = 1, pt.size.factor = as.numeric(args$pt_size_factor), crop=TRUE, image.alpha=0.4, shape=args$pt_shape) &
            guides(fill = guide_legend(override.aes = list(size=4)))
        image <- unlist(getSpatialWidthHeight(stRNA, p))
        ggsave(p, path = outdir, filename = paste0(args$prefix, '_celltype.SpatialDimPlot.png'), device = 'png', width=image[1], height=image[2])
        ggsave(p, path = outdir, filename = paste0(args$prefix, '_celltype.SpatialDimPlot.pdf'), device = 'pdf', width=image[1], height=image[2])

        createDir(file.path(outdir, "plotCelltype_spatial"))
        for(c in levels(stRNA)){
            color_celltype <- colors[c]
            barcode_celltype <- list(names(Idents(stRNA)[Idents(stRNA)==c]))
            names(barcode_celltype) <- c
            p <- SpatialPlot(stRNA, cols = colors, images='slice1', cells.highlight = barcode_celltype, cols.highlight = c(color_celltype, 'grey50'), label = FALSE, label.size = 3, ncol = 1, pt.size.factor = as.numeric(args$pt_size_factor), crop=TRUE, image.alpha=0.4, shape=args$pt_shape) &
                guides(fill = guide_legend(override.aes = list(size=4)))
            ggsave(p, path = file.path(outdir, "plotCelltype_spatial"), filename = paste0(args$prefix, '_celltype.SpatialDimPlot_', c, '.png'), device = 'png', width=image[1], height=image[2])
            ggsave(p, path = file.path(outdir, "plotCelltype_spatial"), filename = paste0(args$prefix, '_celltype.SpatialDimPlot_', c, '.pdf'), device = 'pdf', width=image[1], height=image[2])
        }
    }
    if(args$mode=="full" || args$mode=="both"){
        mode <- "full"
        outdir <- file.path(args$outdir, paste0('mode_', mode))
        createDir(outdir)
        if(args$mode=="both"){
            load(paste0(file.path(file.path(args$outdir, 'mode_doublet'), args$prefix), '_RCTD_result_doublet.rdata'))
        }else{
            myRCTD <- run.RCTD(myRCTD, doublet_mode = mode)
            save(myRCTD, file=paste0(file.path(outdir, args$prefix), '_RCTD_result_', mode, '.rdata'))
            load(paste0(file.path(outdir, args$prefix), '_RCTD_result_', mode, '.rdata'))
        }

        results <- myRCTD@results
        print(dim(results$results_df))

        norm_weights <- as.matrix(normalize_weights(results$weights))
        write.table(norm_weights, paste0(file.path(outdir, args$prefix), '_weight_proportion.xls'), sep="\t", col.names=NA, quote=F)

        cell_type_names <- myRCTD@cell_type_info$info[[2]]
        spatialRNA <- myRCTD@spatialRNA
        plot_weights_pie(norm_weights, spatialRNA@coords, colors = color, radius = 40, outdir = outdir)

        stRNA <- subset(stRNA, cells=rownames(norm_weights))

        if(nrow(norm_weights) != dim(stRNA)[2]){
            barcode_mis <- colnames(stRNA)[!(colnames(stRNA) %in% rownames(norm_weights))]
            print(barcode_mis)
            save(norm_weights, file='norm_weights.rdata')
            add_row <- data.frame(rep(0, ncol(norm_weights)))
            rownames(add_row) <- colnames(norm_weights)
            colnames(add_row) <- barcode_mis
            norm_weights <- rbind(norm_weights, t(add_row))
        }
        stRNA <- AddMetaData(stRNA, metadata = norm_weights)

        createDir(file.path(outdir, "plotWeight_spatial"))
        for(c in colnames(norm_weights)){
            cell_type <- str_replace_all(c, c(' '='_', '\\/'='_'))
            p <- SpatialPlot(stRNA, features = c, pt.size.factor=as.numeric(args$pt_size_factor), crop=TRUE, image.alpha=0.4, shape=args$pt_shape) + theme(legend.position = "right")
            image <- unlist(getSpatialWidthHeight(stRNA, p))
            ggsave(p, path = file.path(outdir, "plotWeight_spatial"), filename = paste0(args$prefix, '_weight.SpatialDimPlot_', cell_type, '.png'), device = 'png', width=image[1], height=image[2])
            ggsave(p, path = file.path(outdir, "plotWeight_spatial"), filename = paste0(args$prefix, '_weight.SpatialDimPlot_', cell_type, '.pdf'), device = 'pdf',  width=image[1], height=image[2])
        }
    }
}

copyReport <- function(filename, outdir){
    if(file.exists(filename)){
        file.copy(filename, outdir, overwrite = TRUE)
    }else{
        print(str_c('Error: ', filename,' report file was not exists'))
    }
}

color <- c("#00CC99", "#F0E685", "#99CC00", "#C75127", "#5050FF", "#CDDEB7","#EE82EE",
"#924822","#FFC20A","#33CC00","#0099CC","#7A65A5","#AE1F63","#D595A7",
"#A9A9A9","#E4AF69","#990080","#14FFB1","#003399", "#FF1463","#D60047",
"#CE3D32","#996600","#809900","#008099","#0A47FF","#660099","#FFD147",
"#339900","#5A655E","#4775FF","#802268","#8B0000","#BBFFFF","#00868B",
"#00008B","#CDBA96","#FF69B4","#3B1B53","#D2B48C","#00FFFF","#836FFF",
"#BA6338","#991A00","#D58F5C","#E7C76F","#CC9900","#749B58","#6BD76B",
"#009966","#00D68F","#5DB1DD","#466983","#837B8D","#612A79","#990033"
)

main <- function(){
    createDir(args$outdir)
    scRNA <- editRDS(args)

    reference <- makeRef(scRNA)

    result <- makeSpatial(args)
    stRNA <- result[[1]]
    spatialRNA <- result[[2]]

    if(!is.null(args$marker)){
        marker <- read.table(args$marker, head=T, sep = "\t", stringsAsFactors=F)
        marker_list <- parserMarker(stRNA, marker, preanno=T)

        feature <- marker_list[[2]]
        feature_list <- marker_list[[1]]

        for(c in names(feature_list)){
            dir <- file.path(args$outdir, 'plotMarker', gsub(' ', '_', c))
            createDir(dir)
            f <- feature_list[[c]]
            llply(f, spatial_featureplot, seurat_object=stRNA, dir=dir)
        }
    }

    runRCTD(spatialRNA, stRNA, reference)

    if(!is.null(args$report)){
        copyReport(args$report, args$outdir)
    }
}

main()
