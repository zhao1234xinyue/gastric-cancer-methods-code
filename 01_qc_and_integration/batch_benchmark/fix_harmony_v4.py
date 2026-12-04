import paramiko

ssh = paramiko.SSHClient()
ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
ssh.connect('HPC_HOST', 22, 'HPC_USER', 'HPC_PASSWORD', timeout=10)

def run(cmd):
    stdin, stdout, stderr = ssh.exec_command(cmd)
    return stdout.read().decode() + stderr.read().decode()

base = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

# 修改 pipeline_v3.py 的 Harmony 部分
# 先下载当前 pipeline_v3.py
with open(r"C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\batch_benchmark_pipeline_v2.py", "r") as f:
    content = f.read()

# 应用之前的所有修改 (过滤 + Harmony)
content = content.replace(
    """if 'DF_classification' in adata.obs.columns:
    n_before = adata.n_obs
    adata = adata[adata.obs['DF_classification'].astype(str) == 'Singlet'].copy()
    print(f"  Doublet过滤: {n_before:,} -> {adata.n_obs:,} ({n_before-adata.n_obs:,} removed)")""",
    """if 'DF_classification' in adata.obs.columns:
    n_before = adata.n_obs
    # 保留 Singlet + NA (非Doublet), 保留snRNA-seq样本(无doublet信息)
    adata = adata[~adata.obs['DF_classification'].astype(str).isin(['Doublet'])].copy()
    print(f"  Doublet过滤: {n_before:,} -> {adata.n_obs:,} ({n_before-adata.n_obs:,} removed)")
    print(f"  Datasers_type: {adata.obs['Datasers_type'].value_counts().to_dict()}")"""
)

content = content.replace(
    """# 3.1 Harmony
print("\\n--- Harmony ---")
import harmonypy
ho = harmonypy.run_harmony(
    adata.obsm['X_pca'].copy(),
    adata.obs,
    [batch_key, batch_key2],
    max_iter_harmony=10,
    theta=2.0,
    nclust=50
)
adata_h = adata.copy()
adata_h.obsm['X_emb'] = ho.Z_corr.T
adata_h.obsm['X_pca_harmony'] = ho.Z_corr.T
sc.pp.neighbors(adata_h, n_neighbors=15, use_rep='X_emb')
sc.tl.umap(adata_h)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_h, resolution=res, key_added=f'leiden_{res}')
results['Harmony'] = adata_h
del ho; gc.collect()""",
    """# 3.1 Harmony (harmonypy 2.0: Z_corr 为 (n_cells, n_pcs), 不转置)
print("\\n--- Harmony ---")
import harmonypy
adata_h = adata.copy()
ho = harmonypy.run_harmony(
    adata_h.obsm['X_pca'].copy(),
    adata_h.obs,
    [batch_key, batch_key2],
    max_iter_harmony=10,
    theta=2.0,
    nclust=50,
    verbose=False
)
adata_h.obsm['X_emb'] = ho.Z_corr
adata_h.obsm['X_pca_harmony'] = ho.Z_corr
sc.pp.neighbors(adata_h, n_neighbors=15, use_rep='X_emb')
sc.tl.umap(adata_h)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_h, resolution=res, key_added=f'leiden_{res}')
results['Harmony'] = adata_h
del ho; gc.collect()"""
)

# 上传为 pipeline_v4.py
cmd = f"cat > {base}/scripts/pipeline_v4.py"
stdin, stdout, stderr = ssh.exec_command(cmd)
stdin.write(content)
stdin.close()
exit_status = stdout.channel.recv_exit_status()
print(f"pipeline_v4.py 上传: exit={exit_status}")

# 验证
print(run(f"grep -n 'X_emb.*= ho.Z_corr' {base}/scripts/pipeline_v4.py"))
print(run(f"grep -n 'verbose=False' {base}/scripts/pipeline_v4.py | head -2"))

# SLURM 脚本
slurm_pipeline = f'''#!/bin/bash
#SBATCH --job-name=batch_bench_v4
#SBATCH --partition=intel64c
#SBATCH -N 1
#SBATCH -n 32
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --output={base}/results/pipeline_v4_%j.log
#SBATCH --error={base}/results/pipeline_v4_%j.err

export OMP_NUM_THREADS=32
export MKL_NUM_THREADS=32
source ~/anaconda3/etc/profile.d/conda.sh
conda activate batch_bench

cd {base}
python -u scripts/pipeline_v4.py
'''

ssh.exec_command(f"cat > {base}/scripts/run_pipeline_v4.slurm << 'SLURM_EOF'\n{slurm_pipeline}\nSLURM_EOF")

print("\n提交主 pipeline v4...")
print(run(f"cd {base}/scripts && sbatch run_pipeline_v4.slurm"))

print("\n=== 队列 ===")
print(run("squeue -u HPC_USER 2>/dev/null"))

ssh.close()
