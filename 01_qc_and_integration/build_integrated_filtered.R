suppressMessages(library(Seurat))
BASE <- "/home/argo/谷雨26暑假任务/Immune/merge_fine_anno"
IN  <- file.path(BASE, "per_stage_rds_v2", "integrated")
OUT <- file.path(BASE, "per_stage_rds_v2", "integrated_filtered")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
safe_save <- function(obj, p) { dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE); saveRDS(obj, p) }

# stages to process (Adjacent excluded per user); use integrated folder stage_safe names
stages <- c("Normal","Superficial Gastritis","Chronic atrophic gastritis",
            "Intestinal Metaplasia","Early cancer","Advanced cancer")
stage_safe <- c("Normal","Superficial_Gastritis","Chronic_atrophic_gastritis",
                "Intestinal_Metaplasia","Early_cancer","Advanced_cancer")

# ---- requested deletion types, with alias mapping to actual celltype_L2 names ----
# (user wrote old names IM_enterocyte/PitIM_KRT17; current L2 uses FABP1_enterocytes/KRT17_cancer cells)
canon <- list(
  Goblet            = "Goblet",
  IM_enterocyte     = c("IM_enterocyte","FABP1_enterocytes"),
  PitIM_KRT17       = c("PitIM_KRT17","KRT17_cancer cells"),
  eCAF              = "eCAF",
  mCAF              = "mCAF",
  VSTM2A_myCAF      = "VSTM2A_myCAF",
  vCAF              = "vCAF",
  NDUFA4L2_Pericytes= "NDUFA4L2_Pericytes",
  Prolif_EC         = "Prolif_EC",
  pDC               = "pDC",
  CCL5_MAST         = "CCL5_MAST",
  MYDGF_MAST        = "MYDGF_MAST",
  CD8Tex            = "CD8Tex",
  CD8_GZMK_Tex      = "CD8_GZMK_Tex",
  CD8_TEFF          = "CD8_TEFF",
  Activated_B_cells = "Activated B cells",
  GC_B_cells        = "GC B cells",
  Memory_B_cells    = "Memory B cells",
  Naive_B_cells     = "Naive B cells",
  CSM_B_cells       = c("CSM B cells","CSM B celss"),
  IgA_Plasma_cells  = "IgA_Plasma cells"
)

drops_for <- function(s) {
  d <- c()
  if (s %in% c("Normal","Superficial Gastritis","Chronic atrophic gastritis"))
    d <- c(d, "Goblet","IM_enterocyte","PitIM_KRT17",
              "eCAF","mCAF","VSTM2A_myCAF","vCAF","NDUFA4L2_Pericytes","Prolif_EC",
              "CCL5_MAST","MYDGF_MAST")
  if (s %in% c("Normal","Superficial Gastritis","Chronic atrophic gastritis","Intestinal Metaplasia"))
    d <- c(d, "pDC","CD8Tex","CD8_GZMK_Tex","CD8_TEFF",
              "Activated_B_cells","GC_B_cells","Memory_B_cells","Naive_B_cells","CSM_B_cells","IgA_Plasma_cells")
  unique(d)
}

del_rows <- list(); man_rows <- list()
for (i in seq_along(stages)) {
  s <- stages[i]; ss <- stage_safe[i]
  f <- file.path(IN, ss, paste0("seurat_integrated_", ss, ".rds"))
  if (!file.exists(f)) { cat("SKIP (no file):", s, "\n"); next }
  obj <- readRDS(f)
  md <- tryCatch(meta.data(obj), error = function(e) NULL)
  if (is.null(md)) md <- tryCatch(obj[[]], error = function(e) NULL)
  if (is.null(md)) md <- tryCatch(obj@meta.data, error = function(e) NULL)
  if (is.null(md)) stop("cannot read meta.data for ", f)
  ct <- as.character(md$celltype_L2)
  levels_present <- unique(ct)
  tech <- md$Dataset_type
  if (is.null(tech)) tech <- md$orig.ident
  if (is.null(tech)) tech <- md$dataset
  tech <- as.character(tech)
  is_sc <- sum(grepl("scRNA", tech, ignore.case = TRUE))
  is_sn <- sum(grepl("snRNA", tech, ignore.case = TRUE))
  is_integrated <- (is_sc > 0 && is_sn > 0)
  n_before <- length(ct)

  req <- drops_for(s)
  keep <- rep(TRUE, length(ct))
  removed_total <- 0
  for (nm in req) {
    aliases <- canon[[nm]]
    hit <- aliases[aliases %in% levels_present]
    if (length(hit) == 0) {
      del_rows[[paste(s, nm, sep = "|")]] <- data.frame(
        stage = s, requested = nm, matched_celltype = "",
        present_before = 0, removed = 0,
        note = "本阶段无此型(或名称不匹配)", stringsAsFactors = FALSE)
      next
    }
    matched <- hit[1]
    present_n <- sum(ct == matched)
    keep[ct == matched] <- FALSE
    removed_total <- removed_total + present_n
    del_rows[[paste(s, nm, sep = "|")]] <- data.frame(
      stage = s, requested = nm, matched_celltype = matched,
      present_before = present_n, removed = present_n,
      note = ifelse(present_n > 0, "已删除", "本阶段无此型"),
      stringsAsFactors = FALSE)
  }
  obj2 <- subset(obj, cells = rownames(md)[keep])
  safe_save(obj2, file.path(OUT, ss, paste0("seurat_integrated_", ss, ".rds")))
  man_rows[[s]] <- data.frame(
    stage = s, stage_safe = ss, n_before = n_before, n_after = n_before - removed_total,
    n_removed = removed_total, n_celltypes_after = length(unique(ct[keep])),
    n_scRNA = is_sc, n_snRNA = is_sn, is_integrated = is_integrated, stringsAsFactors = FALSE)
  cat(sprintf("%s: before=%d after=%d removed=%d types_after=%d scRNA=%d snRNA=%d integrated=%s\n",
              s, n_before, n_before - removed_total, removed_total, length(unique(ct[keep])),
              is_sc, is_sn, is_integrated))
}
write.csv(do.call(rbind, man_rows), file.path(OUT, "integrated_filtered_manifest.csv"), row.names = FALSE)
write.csv(do.call(rbind, del_rows), file.path(OUT, "integrated_filtered_deletions.csv"), row.names = FALSE)
cat("ALL_DONE_INTEGRATED_FILTERED\n")
