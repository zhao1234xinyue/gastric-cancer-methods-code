import paramiko

ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect('HPC_HOST', 22, 'HPC_USER', 'HPC_PASSWORD', timeout=10)

def run(cmd):
    stdin, stdout, stderr = ssh.exec_command(cmd)
    return stdout.read().decode() + stderr.read().decode()

base = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

# 取消卡住的 RPCA v2
print("=== 取消 RPCA v2 (121465) ===")
print(run("scancel 121465 2>&1"))

# RPCA v3: 加 JoinLayers
r_rpca = '''
# ============================================
# Seurat RPCA v3 (JoinLayers + 非Doublet过滤)
# ============================================
library(Seurat)
library(dplyr)

out_dir <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results"
rds_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/merged_with_clinical.rds"
annot_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/data/celltype_L2_barcode_annotation.csv"

cat("=== 加载数据 ===\\n")
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\\n")

annot <- read.csv(annot_path, stringsAsFactors=FALSE)
keep <- intersect(colnames(seu), annot$barcode)
keep <- intersect(keep, colnames(seu)[!seu$DF_classification %in% "Doublet"])
cat("保留 cells:", length(keep), "\\n")
writeLines(keep, file.path(out_dir, "SeuratRPCA_cells.txt"))

DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep)
seu[["SCT"]] <- NULL
seu[["integrated"]] <- NULL

# 关键: JoinLayers 合并 v5 多层
cat("=== JoinLayers ===\\n")
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])

seu$Dataset_fill <- ifelse(is.na(seu$Datasets_name), "NA", as.character(seu$Datasets_name))

cat("=== Split by Dataset ===\\n")
seu_list <- SplitObject(seu, split.by = "Dataset_fill")
cat("batches:", length(seu_list), "\\n")

cat("=== Normalize + HVG + Scale + PCA ===\\n")
seu_list <- lapply(seu_list, function(x) {
  x <- NormalizeData(x, verbose=FALSE)
  x <- FindVariableFeatures(x, nfeatures = 4000, verbose=FALSE)
  x <- ScaleData(x, verbose=FALSE)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = 50, verbose=FALSE)
  x
})

cat("=== FindIntegrationAnchors (RPCA) ===\\n")
anchors <- FindIntegrationAnchors(
  object.list = seu_list,
  anchor.features = 4000,
  reduction = "rpca",
  dims = 1:50
)

cat("=== IntegrateData ===\\n")
seu_integ <- IntegrateData(anchorset = anchors, dims = 1:50)
DefaultAssay(seu_integ) <- "integrated"

cat("=== Scale + PCA ===\\n")
seu_integ <- ScaleData(seu_integ, verbose = FALSE)
seu_integ <- RunPCA(seu_integ, npcs = 50, verbose = FALSE)

emb <- Embeddings(seu_integ, reduction = "pca")
write.csv(emb, file.path(out_dir, "SeuratRPCA_emb.csv"))
cat("保存 embedding:", dim(emb)[1], "x", dim(emb)[2], "\\n")

cat("=== Seurat RPCA 完成 ===\\n")
'''

ssh.exec_command(f"cat > {base}/scripts/rpca_v3.R << 'RSCRIPT_EOF'\n{r_rpca}\nRSCRIPT_EOF")

slurm_rpca = f'''#!/bin/bash
#SBATCH --job-name=rpca_v3
#SBATCH --partition=intel64c
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output={base}/results/rpca_v3_%j.log
#SBATCH --error={base}/results/rpca_v3_%j.err

export OMP_NUM_THREADS=16
source ~/.bashrc
conda activate R44

cd {base}/scripts
Rscript rpca_v3.R
'''

ssh.exec_command(f"cat > {base}/scripts/rpca_v3.slurm << 'SLURM_EOF'\n{slurm_rpca}\nSLURM_EOF")

print("提交 RPCA v3...")
print(run(f"cd {base}/scripts && sbatch rpca_v3.slurm"))

print("\n=== 队列 ===")
print(run("squeue -u HPC_USER 2>/dev/null"))

ssh.close()
