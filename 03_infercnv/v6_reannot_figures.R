suppressMessages({library(Seurat); library(Matrix); library(ggplot2); library(dplyr); library(tidyr)})
set.seed(1234)
IN  <- "/home/argo/\u8c37\u96e826\u6691\u5047\u4efb\u52a1/plots_task/reannotate_v4/Harmony_v4_filtered_snRNA_fixed.rds"
OUT <- "/home/argo/cnv_reannot_v6"
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

cat("=== STEP 0: load full object ===\n"); t0 <- Sys.time()
obj <- readRDS(IN)
cat("dim:", nrow(obj), "x", ncol(obj), " in",
    round(as.numeric(difftime(Sys.time(),t0,units="min")),2), "min\n")
md <- obj@meta.data
cat("\nGroup labels:\n"); print(table(md$Group, useNA="ifany"))
cat("\nv4 cell types:\n"); print(table(md$cell_type_final_v4))

# ---------- stage / platform ----------
stg_map <- c("Normal"="Normal", "Superficial Gastritis"="SG",
             "Chronic atrophic gastritis"="CAG", "Intestinal Metaplasia"="IM",
             "Early cancer"="EGC", "Advanced cancer"="AGC")
stg <- as.character(md$Group)
stg_s <- ifelse(stg %in% names(stg_map), stg_map[stg], NA_character_)
cat("\nstage_short:\n"); print(table(stg_s, useNA="always"))
plat <- as.character(md$Datasers_type)
plat[plat == "scRNA_seq"] <- "scRNA"
plat[plat %in% c("snRNA-seq","snRNA_seq")] <- "snRNA"
plat[is.na(plat) | !(plat %in% c("scRNA","snRNA"))] <- "unknown"
cat("\nplatform_short:\n"); print(table(plat))

# ---------- CNV-positive barcodes ----------
sc <- read.csv("/home/argo/pmc_agc_infercnv/cnv_burden_scRNA.csv", stringsAsFactors=FALSE)
sn <- read.csv("/home/argo/pmc_agc_infercnv/cnv_burden_snRNA.csv", stringsAsFactors=FALSE)
pos <- unique(c(sc$barcode[!sc$is_ref & sc$cnv_pos_q95],
                sn$barcode[!sn$is_ref & sn$cnv_pos_q95]))
cat("\nCNV-positive cells (per-cell):", length(pos), "\n")
cnv_idx <- na.omit(match(pos, colnames(obj)))
cat("matched into full object:", length(cnv_idx), "\n")
cat("their stage:"); print(table(stg_s[cnv_idx], useNA="always"))
cat("their platform:"); print(table(plat[cnv_idx]))

# ---------- build v6 ----------
v4 <- as.character(md$cell_type_final_v4)
v6 <- v4
# AGC: revoke the discredited v4 snRNA Cancer-cell label
v6[!is.na(stg_s) & stg_s == "AGC" & v6 == "Cancer cell"] <- "PMC"
# CNV-positive cells become the new Cancer cell
v6[cnv_idx] <- "Cancer cell"
# strict version: revoke ALL v4 Cancer cell labels, only CNV defines them
v6s <- ifelse(v4 %in% c("PMC","Cancer cell"), "PMC", v4)
v6s[cnv_idx] <- "Cancer cell"

obj$cell_type_final_v6            <- factor(v6)
obj$cell_type_final_v6_cnvStrict  <- factor(v6s)
obj$cnv_positive                  <- FALSE
obj$cnv_positive[cnv_idx]         <- TRUE
obj$was_cancer_cell_v4            <- v4 == "Cancer cell"
obj$stage_short                   <- factor(stg_s, levels=c("Normal","SG","CAG","IM","EGC","AGC"))
obj$platform_short                <- factor(plat, levels=c("scRNA","snRNA","unknown"))

cat("\nv6 table:\n"); print(sort(table(v6), decreasing=TRUE))
cat("\nv6_strict table:\n"); print(sort(table(v6s), decreasing=TRUE))
cat("\nAGC breakdown (v6):\n"); print(table(v6[!is.na(stg_s) & stg_s=="AGC"], plat[!is.na(stg_s) & stg_s=="AGC"]))
cat("\nold v4 Cancer cell -> new v6 (AGC):\n")
sel <- !is.na(stg_s) & stg_s=="AGC" & v4=="Cancer cell"
print(table(v4[sel], v6[sel]))

# ---------- labels ----------
lab <- data.frame(barcode=colnames(obj),
                  cell_type_final_v4=v4,
                  cell_type_final_v6=v6,
                  cell_type_final_v6_cnvStrict=v6s,
                  stage_short=stg_s, platform_short=plat,
                  cnv_positive=FALSE, was_cancer_cell_v4=(v4=="Cancer cell"))
lab$cnv_positive[cnv_idx] <- TRUE
write.csv(lab, file.path(OUT,"v6_cell_labels.csv"), row.names=FALSE)
cat("\nwrote v6_cell_labels.csv:", nrow(lab), "rows\n")

# ---------- UMAP ----------
cat("\n=== STEP 1: UMAP ===\n")
emb <- Embeddings(obj, "umap")
cts <- sort(unique(v6))
# put Cancer cell last so it is drawn on top
cts_draw <- c(setdiff(cts, "Cancer cell"), "Cancer cell")
pal <- c("#7FC97F","#BEAED4","#FDC086","#FFFF99","#386CB0","#F0027F",
         "#BF5B17","#666666","#1B9E77","#D95F02","#7570B3","#E7298A",
         "#66A61E","#E6AB02","#A6761D","#C0392B","#9E9E9E")
cols <- setNames(rep(pal, length.out=length(cts_draw)), cts_draw)
cols["Cancer cell"] <- "#C0392B"
pd <- data.frame(U1=emb[,1], U2=emb[,2], ct=factor(v6, levels=cts_draw))
ord <- order(pd$ct != "Cancer cell")   # FALSE (cancer) last
pd <- pd[ord, ]
p1 <- ggplot(pd, aes(U1,U2,color=ct)) + geom_point(size=0.06, alpha=0.75) +
  scale_color_manual(values=cols, drop=FALSE) +
  guides(color=guide_legend(override.aes=list(size=3, alpha=1), ncol=2)) +
  labs(title="Gastric cancer atlas - cell_type_final_v6 (CNV-defined Cancer cell)",
       x="UMAP_1", y="UMAP_2", color=NULL) +
  theme_bw(base_size=11) + theme(legend.position="right", panel.grid=element_blank(),
                                  legend.text=element_text(size=8))
ggsave(file.path(OUT,"UMAP_v6.png"), p1, width=12, height=7, dpi=250, bg="white")
ggsave(file.path(OUT,"UMAP_v6.pdf"), p1, width=12, height=7, bg="white")
cat("UMAP_v6 done\n")

hl <- ifelse(v6=="Cancer cell", "Cancer cell (CNV+)", "other")
pd2 <- data.frame(U1=emb[,1], U2=emb[,2], hl=hl)
pd2 <- pd2[order(pd2$hl != "Cancer cell (CNV+)"), ]
p2 <- ggplot(pd2, aes(U1,U2,color=hl)) + geom_point(size=0.06, alpha=0.8) +
  scale_color_manual(values=c("Cancer cell (CNV+)"="#C0392B","other"="#D9D9D9")) +
  guides(color=guide_legend(override.aes=list(size=3,alpha=1))) +
  labs(title="CNV-defined Cancer cells highlighted", x="UMAP_1", y="UMAP_2", color=NULL) +
  theme_bw(base_size=11) + theme(panel.grid=element_blank())
ggsave(file.path(OUT,"UMAP_v6_cancer_highlight.png"), p2, width=9, height=6.5, dpi=250, bg="white")
cat("highlight UMAP done\n")

# ---------- proportions ----------
cat("\n=== STEP 2: proportion plots ===\n")
sub <- data.frame(stage=stg_s, plat=plat, ct=v6)
sub <- sub[!is.na(sub$stage) & sub$plat %in% c("scRNA","snRNA"), ]
agg <- sub %>% count(plat, stage, ct) %>% group_by(plat, stage) %>%
  mutate(pct = 100*n/sum(n)) %>% ungroup()
agg$stage <- factor(agg$stage, levels=c("Normal","SG","CAG","IM","EGC","AGC"))
write.csv(agg, file.path(OUT,"v6_proportions.csv"), row.names=FALSE)
p3 <- ggplot(agg, aes(stage, pct, fill=ct)) + geom_col(width=0.8) +
  facet_wrap(~plat, nrow=1) +
  scale_fill_manual(values=cols, drop=FALSE) +
  labs(x=NULL, y="% of cells", fill=NULL,
       title="Cell-type composition across disease stages (cell_type_final_v6)") +
  theme_bw(base_size=11) + theme(axis.text.x=element_text(angle=30,hjust=1),
                                  legend.text=element_text(size=8))
ggsave(file.path(OUT,"Proportion_v6_stacked.png"), p3, width=13, height=5.8, dpi=300, bg="white")
ggsave(file.path(OUT,"Proportion_v6_stacked.pdf"), p3, width=13, height=5.8, bg="white")

STLV <- c("Normal","SG","CAG","IM","EGC","AGC")
grid <- expand.grid(plat=c("scRNA","snRNA"), stage=STLV, stringsAsFactors=FALSE)
cc0 <- as.data.frame(agg %>% filter(ct=="Cancer cell") %>% select(plat, stage, pct))
cc0$stage <- as.character(cc0$stage)
cc <- merge(grid, cc0, by=c("plat","stage"), all.x=TRUE)
cc$pct[is.na(cc$pct)] <- 0
cc$stage <- factor(cc$stage, levels=STLV)
p4 <- ggplot(cc, aes(stage, pct, fill=plat)) + geom_col(position="dodge", width=0.7) +
  geom_text(aes(label=sprintf("%.1f",pct)), position=position_dodge(0.7), vjust=-0.3, size=2.8) +
  scale_fill_manual(values=c("scRNA"="#2C7FB8","snRNA"="#F4A582")) +
  labs(x=NULL, y="% Cancer cell (of all cells)", fill=NULL,
       title="CNV-defined Cancer cell proportion by stage and platform") +
  theme_bw(base_size=11)
ggsave(file.path(OUT,"Proportion_v6_cancer.png"), p4, width=8, height=4.8, dpi=300, bg="white")
cat("proportion plots done\n")

# ---------- dotplot ----------
cat("\n=== STEP 3: DotPlot ===\n")
MK <- c(
  # epithelial / cancer
  "FABP1","PHGR1","EPCAM","CEACAM5","OLFM4","RBP2","REG4","FABP2",
  "MUC5AC","TFF1","MUC6","TFF2","KRT17","MKI67",
  # immune
  "CD3D","CD3E","TRAC","CD8A","CD4","NKG7","GNLY","KLRD1",
  "MS4A1","CD79A","MZB1","JCHAIN",
  "LYZ","CD68","CD163","MRC1","TPSAB1","CPA3","KIT",
  # stroma
  "PECAM1","VWF","COL1A1","DCN","ACTA2","MYH11",
  # parietal / enteroendocrine
  "ATP4A","ATP4B","PGA3","CHGA"
)
MK <- MK[MK %in% rownames(obj)]
cat("markers used:", length(MK), " missing:", paste(setdiff(c("FABP1","CD3D","MUC5AC"),MK), collapse=","), "\n")
p5 <- DotPlot(obj, features=MK, group.by="cell_type_final_v6") +
  scale_color_gradient(low="#DCE6F1", high="#1F4E79", name="Avg. exp.") +
  labs(x=NULL, y=NULL, title="Marker DotPlot - cell_type_final_v6") +
  theme_bw(base_size=10) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=8, face="italic"),
        axis.text.y=element_text(size=9), panel.grid=element_blank())
ggsave(file.path(OUT,"DotPlot_v6.png"), p5, width=14, height=7, dpi=300, bg="white")
ggsave(file.path(OUT,"DotPlot_v6.pdf"), p5, width=14, height=7, bg="white")
cat("dotplot done\n")

# ---------- save object ----------
cat("\n=== STEP 4: save full re-annotated object ===\n"); t1 <- Sys.time()
saveRDS(obj, file.path(OUT,"Harmony_v4_cnv_reannotated.rds"))
cat("saved in", round(as.numeric(difftime(Sys.time(),t1,units="min")),2), "min\n")
cat("\nV6 ALL DONE\n")
