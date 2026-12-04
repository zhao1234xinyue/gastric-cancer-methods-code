import paramiko

ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect('HPC_HOST', 22, 'HPC_USER', 'HPC_PASSWORD', timeout=10)

def run(cmd):
    stdin, stdout, stderr = ssh.exec_command(cmd)
    return stdout.read().decode() + stderr.read().decode()

base = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

# ============ Seurat RPCA (Datasets_name 9 batch) ============
r_rpca = '''
# ============================================
# Seurat RPCA 批次校正 (Datasets_name 9 batch)
# ============================================
library(Seurat)
library(dplyr)

out_dir <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results"
rds_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/merged_with_clinical.rds"
annot_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/data/celltype_L2_barcode_annotation.csv"

cat("=== 加载数据 ===\\n")
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\\n")

# 过滤
annot <- read.csv(annot_path, stringsAsFactors=FALSE)
keep <- intersect(colnames(seu), annot$barcode)
keep <- intersect(keep, colnames(seu)[seu$DF_classification == "Singlet"])
cat("保留 cells:", length(keep), "\\n")
writeLines(keep, file.path(out_dir, "SeuratRPCA_cells.txt"))

# 简化: 只保留counts, 去掉SCT/integrated和多余layers
DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep)
seu[["SCT"]] <- NULL
seu[["integrated"]] <- NULL

# 填充Datasets_name NA
seu$Dataset_fill <- ifelse(is.na(seu$Datasets_name), "NA", as.character(seu$Datasets_name))

# Split by Dataset
cat("=== Split by Dataset ===\\n")
seu_list <- SplitObject(seu, split.by = "Dataset_fill")
cat("batches:", length(seu_list), "\\n")

# 每样本标准化
cat("=== Normalize + HVG + Scale + PCA ===\\n")
seu_list <- lapply(seu_list, function(x) {
  x <- NormalizeData(x, verbose=FALSE)
  x <- FindVariableFeatures(x, nfeatures = 4000, verbose=FALSE)
  x <- ScaleData(x, verbose=FALSE)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = 50, verbose=FALSE)
  x
})

# RPCA anchors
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

# 保存 embedding (按colnames顺序 = 原始细胞顺序)
emb <- Embeddings(seu_integ, reduction = "pca")
write.csv(emb, file.path(out_dir, "SeuratRPCA_emb.csv"))
cat("保存 embedding:", dim(emb)[1], "x", dim(emb)[2], "\\n")

cat("=== Seurat RPCA 完成 ===\\n")
'''

ssh.exec_command(f"cat > {base}/scripts/rpca.R << 'RSCRIPT_EOF'\n{r_rpca}\nRSCRIPT_EOF")

slurm_rpca = f'''#!/bin/bash
#SBATCH --job-name=seurat_rpca
#SBATCH --partition=intel64c
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output={base}/results/rpca_%j.log
#SBATCH --error={base}/results/rpca_%j.err

export OMP_NUM_THREADS=16
source ~/.bashrc
conda activate R44

cd {base}/scripts
Rscript rpca.R
'''

ssh.exec_command(f"cat > {base}/scripts/rpca.slurm << 'SLURM_EOF'\n{slurm_rpca}\nSLURM_EOF")

# ============ FastMNN (orig.ident 161 batch) ============
r_fastmnn = '''
# ============================================
# FastMNN 批次校正 (batchelor, orig.ident)
# ============================================
library(batchelor)
library(Seurat)
library(SingleCellExperiment)

out_dir <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results"
rds_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/merged_with_clinical.rds"
annot_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/data/celltype_L2_barcode_annotation.csv"

cat("=== 加载数据 ===\\n")
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\\n")

# 过滤
annot <- read.csv(annot_path, stringsAsFactors=FALSE)
keep <- intersect(colnames(seu), annot$barcode)
keep <- intersect(keep, colnames(seu)[seu$DF_classification == "Singlet"])
cat("保留 cells:", length(keep), "\\n")
writeLines(keep, file.path(out_dir, "FastMNN_cells.txt"))

DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep)
seu[["SCT"]] <- NULL
seu[["integrated"]] <- NULL

# 转 SCE (用 log-normalized data)
cat("=== 转 SCE ===\\n")
seu <- NormalizeData(seu, verbose=FALSE)
counts <- GetAssayData(seu, assay="RNA", layer="counts")
logdata <- GetAssayData(seu, assay="RNA", layer="data")
sce <- SingleCellExperiment(assays = list(counts = counts, logcounts = logdata))
colData(sce)$batch <- as.character(seu$orig.ident)

# fastMNN
cat("=== 运行 fastMNN ===\\n")
out <- fastMNN(sce, batch = colData(sce)$batch, k = 20, d = 50, 
               BPPARAM = BiocParallel::MulticoreParam(16))

emb <- reducedDim(out, "corrected")
rownames(emb) <- colnames(sce)
write.csv(emb, file.path(out_dir, "FastMNN_emb.csv"))
cat("保存 embedding:", dim(emb)[1], "x", dim(emb)[2], "\\n")

cat("=== FastMNN 完成 ===\\n")
'''

ssh.exec_command(f"cat > {base}/scripts/fastmnn.R << 'RSCRIPT_EOF'\n{r_fastmnn}\nRSCRIPT_EOF")

slurm_fastmnn = f'''#!/bin/bash
#SBATCH --job-name=fastmnn
#SBATCH --partition=intel64c
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output={base}/results/fastmnn_%j.log
#SBATCH --error={base}/results/fastmnn_%j.err

export OMP_NUM_THREADS=16
source ~/.bashrc
conda activate R44

cd {base}/scripts
Rscript fastmnn.R
'''

ssh.exec_command(f"cat > {base}/scripts/fastmnn.slurm << 'SLURM_EOF'\n{slurm_fastmnn}\nSLURM_EOF")

# 提交两个R任务
print("提交 RPCA 任务...")
print(run(f"cd {base}/scripts && sbatch rpca.slurm"))
print("提交 FastMNN 任务...")
print(run(f"cd {base}/scripts && sbatch fastmnn.slurm"))

print("\n=== 当前队列 ===")
print(run("squeue -u HPC_USER 2>/dev/null"))

ssh.close()
