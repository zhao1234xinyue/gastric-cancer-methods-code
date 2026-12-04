suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})
BASE <- "/home/argo/pmc_agc_infercnv"
OBJ  <- file.path(BASE, "scRNA/14_invert_log_transformHMMi6.infercnv_obj")
cat("=== load STEP14 (linear scale, centered at 1) ===\n")
ic <- readRDS(OBJ)
ed <- ic@expr.data
cat("expr.data:", dim(ed)[1], "genes x", dim(ed)[2], "cells\n")

go <- read.table(file.path(BASE,"gene_order_used.txt"), sep="\t", header=FALSE, stringsAsFactors=FALSE)
colnames(go) <- c("gene","chr","start","end")
go <- go[go$gene %in% rownames(ed), ]
go <- go[match(rownames(ed), go$gene), ]
cat("gene_order aligned:", nrow(go), " identical:", identical(go$gene, rownames(ed)), "\n")

annot <- read.csv(file.path(BASE,"annot_scRNA.csv"), row.names=1, stringsAsFactors=FALSE)
cn <- colnames(ed)
grp <- annot[match(cn, rownames(annot)), "group"]
grp[is.na(grp)] <- ifelse(grepl("^R_", cn[is.na(grp)]), "reference", "unknown")
cat("group NA:", sum(is.na(grp)), " groups:", length(unique(grp)), "\n")

# ---------- 1. per-cell burden ----------
burden <- colMeans(abs(ed - 1))
res <- data.frame(col=cn, barcode=sub("^[RT]_","",cn), group=grp,
                  is_ref=grepl("^R_",cn), cnv_burden=round(burden,4))
ref_b <- res$cnv_burden[res$is_ref]
cut_q95 <- quantile(ref_b, 0.95)
cut_mad <- median(ref_b) + 3*mad(ref_b)
cat("reference: median=", round(median(ref_b),4), " mad=", round(mad(ref_b),4),
    " q95=", round(cut_q95,4), " med+3MAD=", round(cut_mad,4), "\n")
res$cnv_pos_q95 <- res$cnv_burden > cut_q95
res$cnv_pos_mad <- res$cnv_burden > cut_mad
write.csv(res, file.path(BASE,"cnv_burden_scRNA.csv"), row.names=FALSE)

cat("\n=== burden by group (sorted by median) ===\n")
bs <- res %>% group_by(group, is_ref) %>% summarise(
  n=n(), median=round(median(cnv_burden),4), q25=round(quantile(cnv_burden,.25),4),
  q75=round(quantile(cnv_burden,.75),4),
  pct_pos_q95=round(100*mean(cnv_pos_q95),1), pct_pos_mad=round(100*mean(cnv_pos_mad),1),
  .groups="drop") %>% arrange(desc(median)) %>% as.data.frame()
print(bs, row.names=FALSE)
write.csv(bs, file.path(BASE,"cnv_burden_by_group_scRNA.csv"), row.names=FALSE)

# ---------- 2. chromosome-level profile ----------
chrs <- c(paste0("chr",1:22), "chrX", "chrY")
chrs <- chrs[chrs %in% unique(go$chr)]
cmat <- sapply(chrs, function(cc) colMeans(ed[which(go$chr == cc), , drop=FALSE]))
rownames(cmat) <- cn
cat("\nchr matrix:", dim(cmat)[1], "x", dim(cmat)[2], "\n")

prof <- as.data.frame(cmat) %>% mutate(group = grp) %>%
  group_by(group) %>% summarise(across(all_of(chrs), mean), .groups="drop") %>% as.data.frame()
write.csv(prof, file.path(BASE,"cnv_chr_profile_scRNA.csv"), row.names=FALSE)

long <- prof %>% pivot_longer(-group, names_to="chr", values_to="cnv")
long$chr <- factor(long$chr, levels=chrs)
long$group <- factor(long$group, levels=bs$group)
p <- ggplot(long, aes(chr, group, fill=cnv)) +
  geom_tile() + scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=1,
                                     limits=c(0.92,1.08), oob=scales::squish) +
  labs(x=NULL, y=NULL, fill="mean\nrel. expr",
       title="AGC scRNA inferCNV: chromosome-level CNV profile per PMC re-cluster",
       subtitle="values centered at 1.0 ; blue = loss, red = gain") +
  theme_bw(base_size=10) +
  theme(axis.text.x=element_text(angle=90, vjust=0.5, size=7),
        axis.text.y=element_text(size=8), panel.grid=element_blank())
ggsave(file.path(BASE,"cnv_chr_heatmap_scRNA.png"), p, width=10.5, height=6, dpi=300, bg="white")
ggsave(file.path(BASE,"cnv_chr_heatmap_scRNA.pdf"), p, width=10.5, height=6, bg="white")

p2 <- ggplot(res, aes(x=reorder(group, cnv_burden, FUN=median), y=cnv_burden, fill=is_ref)) +
  geom_boxplot(outlier.size=0.2, linewidth=0.3) + coord_flip() +
  geom_hline(yintercept=cut_q95, linetype=2, color="grey25") +
  scale_fill_manual(values=c("TRUE"="#9E9E9E","FALSE"="#B2182B"), labels=c("target","reference")) +
  labs(x=NULL, y="CNV burden  mean|expr-1|", fill=NULL,
       title="AGC scRNA: inferCNV burden per cluster",
       subtitle=paste0("dashed = reference 95th pct (", round(cut_q95,3), ")")) +
  theme_bw(base_size=11) + theme(legend.position="bottom")
ggsave(file.path(BASE,"cnv_burden_box_scRNA.png"), p2, width=8.5, height=7, dpi=300, bg="white")

# ---------- 3. consistency with marker-based calls ----------
CALL <- "/home/argo/pmc_recluster_agc/AGC_cancer_calls.csv"
if (file.exists(CALL)) {
  cd <- read.csv(CALL, stringsAsFactors=FALSE)
  mg <- merge(cd, res, by="barcode"); mg <- mg[mg$platform=="scRNA", ]
  cat("\n=== marker rule x CNV-positive(q95) ===\n")
  for (v in c("call_ge4of7","call_epi_2of4","call_epi_3of4")) {
    cat("\n--", v, "--\n"); print(table(mg[[v]], mg$cnv_pos_q95))
  }
  auc <- function(x,y){ y<-as.logical(y); if(length(unique(y))<2) return(NA)
    r<-rank(x); n1<-sum(y); n0<-sum(!y); (sum(r[y])-n1*(n1+1)/2)/(n1*n0) }
  cat("\nAUC vs CNV-positive:\n")
  for (v in c("n_hit_8","n_hit_agc7","n_hit_cancer4","CancerScore"))
    cat(sprintf("  %-14s AUC=%.3f\n", v, auc(mg[[v]], mg$cnv_pos_q95)))
  cat("\nCNV-positivity rate by call_ge4of7:\n")
  print(as.data.frame(mg %>% group_by(call_ge4of7) %>% summarise(n=n(),
        pct_cnv=round(100*mean(cnv_pos_q95),1), med_burden=round(median(cnv_burden),4), .groups="drop")))
  cat("\nCNV-positivity rate by cluster:\n")
  print(as.data.frame(mg %>% group_by(pmc_cluster) %>% summarise(n=n(),
        pct_cnv=round(100*mean(cnv_pos_q95),1), med_burden=round(median(cnv_burden),4), .groups="drop") %>%
        arrange(desc(med_burden))))
  write.csv(mg, file.path(BASE,"marker_vs_cnv_scRNA.csv"), row.names=FALSE)
}
cat("\nCNV BURDEN DONE\n")
