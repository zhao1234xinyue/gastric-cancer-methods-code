# ============================================================
# 单细胞批次校正方法比较评估 - 主分析脚本
# ============================================================
# 工作目录: batch_benchmark/
# 输入: data/merged_filtered.h5ad (Phase 2 输出)
# 批次键: orig.ident, Datasers_type
# 方法: Uncorrected, Harmony, BBKNN, scVI, scANVI, Scanorama, scPoli
#       + Seurat RPCA (R), FastMNN (R)
# 评估: scIB metrics
# ============================================================

import scanpy as sc
import anndata
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import os, sys, time, warnings, gc, json
warnings.filterwarnings('ignore')

# Paths
BASE = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"
os.chdir(BASE)

print("="*70)
print("单细胞批次校正方法比较评估")
print("="*70)
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
print(f"目录: {BASE}")

# ============================================================
# 1. 加载数据
# ============================================================
print("\n[1/5] 加载预处理数据...")
adata = sc.read_h5ad(f"{BASE}/data/merged_filtered.h5ad")
print(f"  Cells: {adata.n_obs:,}, Genes: {adata.n_vars:,}")
print(f"  batches (orig.ident): {adata.obs['orig.ident'].nunique()}")
print(f"  datatype (Datasers_type): {adata.obs['Datasers_type'].value_counts().to_dict()}")
print(f"  celltype_L2: {adata.obs['celltype_L2'].nunique()}")
print(f"  celltype_L1: {adata.obs['celltype_L1'].nunique()}")

# ============================================================
# 2. 标准预处理
# ============================================================
print("\n[2/5] 标准预处理...")

# 2.1 Normalize
print("  NormalizeTotal...")
sc.pp.normalize_total(adata, target_sum=1e4)

# 2.2 Log1p
print("  Log1p...")
sc.pp.log1p(adata)

# 2.3 HVG selection (top 4000, Seurat v3)
print("  HVG selection (top 4000, Seurat v3)...")
sc.pp.highly_variable_genes(adata, n_top_genes=4000, flavor='seurat_v3',
                             batch_key='orig.ident')
print(f"  HVGs: {adata.var['highly_variable'].sum()}")

# Save raw counts in layers
adata.raw = adata.copy()
adata = adata[:, adata.var['highly_variable']].copy()

# 2.4 Scale
print("  Scale (max_value=10)...")
sc.pp.scale(adata, max_value=10)

# 2.5 PCA
print("  PCA (50 components)...")
sc.tl.pca(adata, n_comps=50, svd_solver='arpack')

# 2.6 KNN
print("  KNN (k=15)...")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=50)

# 2.7 UMAP (baseline uncorrected)
print("  UMAP (uncorrected)...")
sc.tl.umap(adata)

# 2.8 Clustering
print("  Leiden clustering...")
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, key_added=f'leiden_{res}')

# ============================================================
# 3. 批次校正方法
# ============================================================
print("\n[3/5] 批次校正方法...")

methods = {}
batch_key = 'orig.ident'
batch_key2 = 'Datasers_type'
label_key = 'celltype_L2'

results = {}

# 3.0 Uncorrected (baseline)
print("\n--- Uncorrected (基线) ---")
results['Uncorrected'] = adata.copy()

# Helper: combine batch keys
adata.obs['_batch_combined'] = adata.obs[batch_key].astype(str) + '_' + adata.obs[batch_key2].astype(str)

# 3.1 Harmony
print("\n--- Harmony ---")
import harmonypy
ho = harmonypy.run_harmony(
    adata.obsm['X_pca'], 
    adata.obs, 
    ['orig.ident', 'Datasers_type'],
    max_iter_harmony=10,
    theta=2.0,
    nclust=50
)
adata_harmony = adata.copy()
adata_harmony.obsm['X_pca_harmony'] = ho.Z_corr.T
sc.pp.neighbors(adata_harmony, n_neighbors=15, use_rep='X_pca_harmony')
sc.tl.umap(adata_harmony)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_harmony, resolution=res, key_added=f'leiden_{res}')
results['Harmony'] = adata_harmony
gc.collect()

# 3.2 BBKNN
print("\n--- BBKNN ---")
import bbknn
adata_bbknn = adata.copy()
bbknn.bbknn(adata_bbknn, batch_key='orig.ident', n_pcs=50)
sc.tl.umap(adata_bbknn)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_bbknn, resolution=res, key_added=f'leiden_{res}')
results['BBKNN'] = adata_bbknn
gc.collect()

# 3.3 scVI
print("\n--- scVI ---")
import scvi
scvi.settings.seed = 42
adata_scvi = adata.copy()
scvi.model.SCVI.setup_anndata(adata_scvi, batch_key='_batch_combined')
model_scvi = scvi.model.SCVI(adata_scvi, n_latent=30, n_layers=2, n_hidden=128)
model_scvi.train(max_epochs=100, early_stopping=True, early_stopping_patience=10, 
                  plan_kwargs={'lr': 1e-3})
adata_scvi.obsm['X_scVI'] = model_scvi.get_latent_representation()
sc.pp.neighbors(adata_scvi, use_rep='X_scVI')
sc.tl.umap(adata_scvi)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_scvi, resolution=res, key_added=f'leiden_{res}')
results['scVI'] = adata_scvi
gc.collect()

# 3.4 scANVI
print("\n--- scANVI ---")
scvi.settings.seed = 42
adata_scanvi = adata.copy()
scvi.model.SCANVI.setup_anndata(adata_scanvi, batch_key='_batch_combined', 
                                 labels_key=label_key)
model_scanvi = scvi.model.SCANVI(adata_scanvi, n_latent=30, n_layers=2, n_hidden=128,
                                  unlabeled_category='Unknown')
model_scanvi.train(max_epochs=100, early_stopping=True, early_stopping_patience=10)
adata_scanvi.obsm['X_scANVI'] = model_scanvi.get_latent_representation()
sc.pp.neighbors(adata_scanvi, use_rep='X_scANVI')
sc.tl.umap(adata_scanvi)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_scanvi, resolution=res, key_added=f'leiden_{res}')
results['scANVI'] = adata_scanvi
gc.collect()

# 3.5 Scanorama
print("\n--- Scanorama ---")
import scanorama
adata_scanorama = adata.copy()
batches = adata_scanorama.obs['orig.ident'].cat.categories.tolist()
datasets = [adata_scanorama[adata_scanorama.obs['orig.ident'] == b].copy() for b in batches]
genes = adata_scanorama.var_names.tolist()
datasets_corrected = scanorama.correct_scanorama(datasets, genes, dimred=50, return_dimred=True)
corrected = np.concatenate([d[1] for d in datasets_corrected])
order = np.concatenate([np.where(adata_scanorama.obs['orig.ident'] == b)[0] for b in batches])
adata_scanorama.obsm['X_scanorama'] = corrected[np.argsort(order)]
sc.pp.neighbors(adata_scanorama, use_rep='X_scanorama')
sc.tl.umap(adata_scanorama)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_scanorama, resolution=res, key_added=f'leiden_{res}')
results['Scanorama'] = adata_scanorama
gc.collect()

# 3.6 scPoli (if available)
print("\n--- scPoli ---")
try:
    import scpoli
    scvi.settings.seed = 42
    adata_scpoli = adata.copy()
    adata_scpoli.obs['_batch_combined_num'] = adata_scpoli.obs['_batch_combined'].astype('category').cat.codes
    scpoli_model = scpoli.SCPOLI(
        adata=adata_scpoli,
        condition_keys=['_batch_combined_num'],
        cell_type_keys=[label_key] if label_key in adata_scpoli.obs.columns else None,
        embedding_dims=30,
    )
    scpoli_model.train(max_epochs=50)
    adata_scpoli.obsm['X_scPoli'] = scpoli_model.get_latent()
    sc.pp.neighbors(adata_scpoli, use_rep='X_scPoli')
    sc.tl.umap(adata_scpoli)
    for res in [0.5, 1.0, 1.5]:
        sc.tl.leiden(adata_scpoli, resolution=res, key_added=f'leiden_{res}')
    results['scPoli'] = adata_scpoli
    gc.collect()
except Exception as e:
    print(f"  scPoli 失败: {e}")
    # Fallback: skip

# ============================================================
# 4. 可视化
# ============================================================
print("\n[4/5] 生成可视化...")
os.makedirs(f"{BASE}/results/figures", exist_ok=True)

fig, axes = plt.subplots(2, 5, figsize=(25, 10))
axes = axes.flatten()
for i, (name, adata_res) in enumerate(results.items()):
    if i >= len(axes): break
    sc.pl.umap(adata_res, color='_batch_combined' if '_batch_combined' in adata_res.obs else batch_key,
               ax=axes[i], title=name, show=False, legend_loc='none' if i > 0 else 'right margin',
               frameon=False)
plt.tight_layout()
plt.savefig(f"{BASE}/results/figures/umap_by_batch.png", dpi=150, bbox_inches='tight')
plt.close()

fig, axes = plt.subplots(2, 5, figsize=(25, 10))
axes = axes.flatten()
for i, (name, adata_res) in enumerate(results.items()):
    if i >= len(axes): break
    sc.pl.umap(adata_res, color=label_key, ax=axes[i], title=name, show=False,
               legend_loc='none' if i > 0 else 'right margin', frameon=False)
plt.tight_layout()
plt.savefig(f"{BASE}/results/figures/umap_by_celltype.png", dpi=150, bbox_inches='tight')
plt.close()

# ============================================================
# 5. 评估 (scIB)
# ============================================================
print("\n[5/5] 评估指标计算...")

import scib

eval_results = []

for name, adata_res in results.items():
    print(f"\n  评估 {name}...")
    try:
        # 使用 scIB 的集成评估
        metrics = scib.metrics.metrics(
            adata_res,
            adata_pre=adata_res,
            batch_key=batch_key,
            label_key=label_key,
            embed='X_pca',
            cluster_key='leiden_1.0',
            organism='human',
            isolated_labels_asw_=True,
        )
        eval_results.append(metrics)
        metrics.to_csv(f"{BASE}/results/{name}_metrics.csv")
        print(f"    批次校正分数: {metrics.get('batch_correction_score', [np.nan])}")
        print(f"    生物保留分数: {metrics.get('bio_conservation_score', [np.nan])}")
    except Exception as e:
        print(f"    评估失败: {e}")

# 汇总
if eval_results:
    summary = pd.DataFrame(eval_results, index=list(results.keys()))
    summary.to_csv(f"{BASE}/results/summary_metrics.csv")
    print("\n=== 汇总 ===")
    print(summary.to_string())

print("\n=== 完成 ===")
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
