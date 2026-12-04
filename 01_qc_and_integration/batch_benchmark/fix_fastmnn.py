import paramiko

ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect('HPC_HOST', 22, 'HPC_USER', 'HPC_PASSWORD', timeout=10)

def run(cmd):
    stdin, stdout, stderr = ssh.exec_command(cmd)
    return stdout.read().decode() + stderr.read().decode()

base = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

# ============ 修复 FastMNN (加 JoinLayers) ============
r_fastmnn = '''
# ============================================
# FastMNN 批次校正 v2 (修复v5多层问题)
# ============================================
library(batchelor)
library(Seurat)
library(SingleCellExperiment)
library(BiocParallel)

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

# 合并 v5 多层 (关键修复!)
cat("=== JoinLayers ===\\n")
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
cat("layers:", paste(Layers(seu[["RNA"]]), collapse=","), "\\n")

cat("=== 转 SCE ===\\n")
seu <- NormalizeData(seu, verbose=FALSE)
counts <- GetAssayData(seu, assay="RNA", layer="counts")
logdata <- GetAssayData(seu, assay="RNA", layer="data")
sce <- SingleCellExperiment(assays = list(counts = counts, logcounts = logdata))
colData(sce)$batch <- as.character(seu$orig.ident)

# fastMNN
cat("=== 运行 fastMNN ===\\n")
bpparam <- MulticoreParam(16)
out <- fastMNN(sce, batch = colData(sce)$batch, k = 20, d = 50, BPPARAM = bpparam)

emb <- reducedDim(out, "corrected")
rownames(emb) <- colnames(sce)
write.csv(emb, file.path(out_dir, "FastMNN_emb.csv"))
cat("保存 embedding:", dim(emb)[1], "x", dim(emb)[2], "\\n")

cat("=== FastMNN 完成 ===\\n")
'''

ssh.exec_command(f"cat > {base}/scripts/fastmnn_v2.R << 'RSCRIPT_EOF'\n{r_fastmnn}\nRSCRIPT_EOF")

slurm_fastmnn = f'''#!/bin/bash
#SBATCH --job-name=fastmnn_v2
#SBATCH --partition=intel64c
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output={base}/results/fastmnn_v2_%j.log
#SBATCH --error={base}/results/fastmnn_v2_%j.err

export OMP_NUM_THREADS=16
source ~/.bashrc
conda activate R44

cd {base}/scripts
Rscript fastmnn_v2.R
'''

ssh.exec_command(f"cat > {base}/scripts/fastmnn_v2.slurm << 'SLURM_EOF'\n{slurm_fastmnn}\nSLURM_EOF")

print("提交 FastMNN v2...")
print(run(f"cd {base}/scripts && sbatch fastmnn_v2.slurm"))

# ============ 诊断主 pipeline ============
print("\n=== 主pipeline进程诊断 ===")
# 检查Python进程CPU/内存 (通过sstat)
print(run(f"sstat -j 121460 --format=JobID,AveCPU,AveRSS,MaxRSS 2>/dev/null"))
print(run("sstat -j 121460 --format=JobID%20,MaxRSS%20,AveCPU%20,NTasks 2>/dev/null"))

# 检查merged_filtered是否已生成(说明已过过滤阶段)
print(run(f"ls -lh {base}/data/merged_filtered.h5ad 2>/dev/null"))

# pipeline日志
print(run(f"wc -c {base}/results/pipeline_121460.log 2>/dev/null"))

ssh.close()
