import paramiko

ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect('HPC_HOST', 22, 'HPC_USER', 'HPC_PASSWORD', timeout=10)

def run(cmd):
    stdin, stdout, stderr = ssh.exec_command(cmd)
    return stdout.read().decode() + stderr.read().decode()

base = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

# ============ Seurat RPCA 脚本 ============
r_rpca = '''
# ============================================
# Seurat RPCA 批次校正
# ============================================
library(Seurat)
library(dplyr)

cat("=== 加载数据 ===\\n")
rds_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/merged_with_clinical.rds"
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\\n")

# 过滤: Singlet + 有celltype注释
annot <- read.csv("/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/data/celltype_L2_barcode_annotation.csv", stringsAsFactors=FALSE)
keep_cells <- intersect(colnames(seu), annot$barcode)
keep_cells <- intersect(keep_cells, colnames(seu)[seu$DF_classification == "Singlet"])
cat("保留 cells:", length(keep_cells), "\\n")

# 提取barcode对应的celltype_L2
ct_map <- setNames(annot$celltype_L2, annot$barcode)

# 用SCT或RNA? 用RNA标准化流程
DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep_cells)
seu$celltype_L2 <- ct_map[colnames(seu)]

# Split by orig.ident
cat("=== Split by orig.ident ===\\n")
seu_list <- SplitObject(seu, split.by = "orig.ident")

# 每样本标准化
cat("=== Normalize + HVG + Scale + PCA ===\\n")
seu_list <- lapply(seu_list, function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, nfeatures = 4000)
  x <- ScaleData(x)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = 50)
  x
})

# 找anchors (RPCA)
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

# 保存 embedding
cat("=== 保存 embedding ===\\n")
emb <- Embeddings(seu_integ, reduction = "pca")
out_csv <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results/SeuratRPCA_emb.csv"
write.csv(emb, out_csv)
cat("保存:", out_csv, " dims:", dim(emb)[1], "x", dim(emb)[2], "\\n")

# 保存对象
saveRDS(seu_integ, "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results/SeuratRPCA_seu.rds")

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

# ============ FastMNN 脚本 ============
r_fastmnn = '''
# ============================================
# FastMNN 批次校正 (batchelor)
# ============================================
library(batchelor)
library(Seurat)
library(SingleCellExperiment)
library(Matrix)

cat("=== 加载数据 ===\\n")
rds_path <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/merged_with_clinical.rds"
seu <- readRDS(rds_path)
cat("genes=", nrow(seu), " cells=", ncol(seu), "\\n")

# 过滤
annot <- read.csv("/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/data/celltype_L2_barcode_annotation.csv", stringsAsFactors=FALSE)
keep_cells <- intersect(colnames(seu), annot$barcode)
keep_cells <- intersect(keep_cells, colnames(seu)[seu$DF_classification == "Singlet"])
cat("保留 cells:", length(keep_cells), "\\n")

DefaultAssay(seu) <- "RNA"
seu <- subset(seu, cells = keep_cells)

# 转 SCE
cat("=== 转 SCE ===\\n")
counts <- GetAssayData(seu, assay="RNA", layer="counts")
sce <- SingleCellExperiment(assays = list(counts = counts))
colData(sce)$batch <- as.character(seu$orig.ident)

# 运行 fastMNN
cat("=== 运行 fastMNN ===\\n")
out <- fastMNN(sce, batch = colData(sce)$batch, k = 20, d = 50)
cat("reducedDims:", dim(reducedDim(out, "corrected")), "\\n")

# 保存 embedding
emb <- reducedDim(out, "corrected")
rownames(emb) <- colnames(sce)
out_csv <- "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark/results/FastMNN_emb.csv"
write.csv(emb, out_csv)
cat("保存:", out_csv, "\\n")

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

print("R方法脚本已写入:")
print(f"  RPCA:    {base}/scripts/rpca.slurm")
print(f"  FastMNN: {base}/scripts/fastmnn.slurm")

# 检查 V4 状态
print("\n=== V4 状态 ===")
print(run("squeue -u HPC_USER 2>/dev/null"))
print(run(f"tail -5 {base}/scripts/convert_v4_*.log 2>/dev/null"))

ssh.close()
