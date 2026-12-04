# ============================================================
# 单细胞批次校正方法比较评估 - 主分析脚本 v2
# ============================================================
# 输入: data/merged_full.h5ad (Phase 2 全量导出)
# 过滤: Python端 (DF_classification==Singlet + celltype_L2映射)
# 批次键: orig.ident, Datasers_type
# 方法: Uncorrected, Harmony, BBKNN, scVI, scANVI, Scanorama
#       + Seurat RPCA (R), FastMNN (R) [独立R任务]
# 评估: scIB metrics (batch 0.4 / bio 0.6)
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

BASE = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"
os.chdir(BASE)

print("="*70)
print("单细胞批次校正方法比较评估 v5")
print("="*70)
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")

# ============================================================
# 1. 加载数据 + Python端过滤
# ============================================================
print("\n[1/6] 加载数据并过滤...")
adata = sc.read_h5ad(f"{BASE}/data/merged_full.h5ad")
print(f"  原始: {adata.n_obs:,} cells, {adata.n_vars:,} genes")

# 1.1 Doublet过滤
if 'DF_classification' in adata.obs.columns:
    n_before = adata.n_obs
    # 保留 Singlet + NA (非Doublet), 保留snRNA-seq样本(无doublet信息)
    adata = adata[~adata.obs['DF_classification'].astype(str).isin(['Doublet'])].copy()
    print(f"  Doublet过滤: {n_before:,} -> {adata.n_obs:,} ({n_before-adata.n_obs:,} removed)")
    print(f"  Datasers_type: {adata.obs['Datasers_type'].value_counts().to_dict()}")

# 1.2 细胞类型注释映射
annot = pd.read_csv(f"{BASE}/data/celltype_L2_barcode_annotation.csv")
annot_map = dict(zip(annot['barcode'], annot['celltype_L2']))
adata.obs['celltype_L2'] = adata.obs_names.map(annot_map)
n_matched = adata.obs['celltype_L2'].notna().sum()
print(f"  注释匹配: {n_matched:,}/{adata.n_obs:,} ({100*n_matched/adata.n_obs:.1f}%)")

# 删除未匹配细胞
adata = adata[adata.obs['celltype_L2'].notna()].copy()
print(f"  删除未匹配: -> {adata.n_obs:,} cells")

# 1.3 添加 celltype_L1
l1_map = {
  'Epithelial': ["Chief_Classic","Chief_Classic_stress","Chief_B","Pit_Classic","Pit_inflamed",
               "PitIM_KRT17","Mucous_Neck","MucousNeck_IL33","Goblet","EEC","Parietal",
               "IM_enterocyte","Proliferating"],
  'Immune': ["CD8_Tn","CD8_Trm","CD8_Tex","CD8_Prolif","CD4TEM","CD4TCM","CD4Treg",
           "CD4TH17","CD4TRM","CD56dim_NK","CD56bright_NK","Naive B","Memory B",
           "Activated B","GC B cells","Plasma_cell","IgA+ IgM+ Plasma","MZB1(high) Plasma",
           "CXCR4+ Plasma","Pre-plasma","CD14+ Monocyte","C1Q_Macro","SPP1_TAM",
           "FOLR2_Macro","CD163_PhaMacro","Macrophage_Monocyte","TXNIP_MAST","RPL_MAST",
           "FOS_MAST","CCL5_MAST","MYDGF_MAST","HSPA1B_MAST","cDC2","mregDC","pDC","Immune_cell"],
  'Stromal': ["apCAF","iCAF_CXCL12","myCAF_CXCL14","myCAF_VSTM2A","vCAF","mCAF","eCAF",
            "SMC","myoPC","matPC","Pericytes_NDUFA4L2","myo_mat_transition",
            "classic_EC","Arterial_EC","Venous_EC","Proliferation_EC"]
}
rev = {}
for l1, l2s in l1_map.items():
    for l2 in l2s:
        rev[l2] = l1
adata.obs['celltype_L1'] = adata.obs['celltype_L2'].map(rev).fillna('Unknown')

print(f"  celltype_L2: {adata.obs['celltype_L2'].nunique()} types")
print(f"  celltype_L1: {adata.obs['celltype_L1'].value_counts().to_dict()}")
print(f"  batches (orig.ident): {adata.obs['orig.ident'].nunique()}")
print(f"  Datasers_type: {adata.obs['Datasers_type'].value_counts().to_dict()}")

# 保存过滤后数据供R方法使用
adata.write_h5ad(f"{BASE}/data/merged_filtered.h5ad")
print("  过滤后数据已保存: merged_filtered.h5ad")

# ============================================================
# 2. 标准预处理
# ============================================================
print("\n[2/6] 标准预处理...")

# 2.1 Normalize + Log1p
adata.layers['counts'] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# 2.2 HVG (Seurat v3, per-batch)
print("  HVG: top 4000 (seurat_v3, per orig.ident)...")
sc.pp.highly_variable_genes(adata, n_top_genes=4000, flavor='seurat_v3',
                             batch_key='orig.ident')
print(f"  HVGs: {int(adata.var['highly_variable'].sum())}")

# 保存 raw (全基因 log-normalized) 供轨迹/HVG-overlap评估用
adata.raw = adata.copy()

# 只保留HVG
adata = adata[:, adata.var['highly_variable']].copy()

# 2.3 Scale + PCA
adata.layers['log_norm'] = adata.X.copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver='arpack')

# 2.4 Baseline graph (uncorrected)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=50)
sc.tl.umap(adata)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, key_added=f'leiden_{res}')

# 2.5 细胞周期评分 (用于 cell-cycle conservation 评估)
cell_cycle_genes = {
    'human': {
        's': ['MCM5','PCNA','TYMS','FEN1','MCM2','MCM4','RRM1','UNG','GINS2','MCM6',
              'CDCA7','DTL','PRIM1','UHRF1','MLF1IP','HELLS','RFC2','RPA2','NASP',
              'RAD51AP1','GMNN','WDR76','SLBP','CCNE2','UBR7','POLD3','MSH2','ATAD2',
              'RAD51','RRM2','CDC45','CDC6','EXO1','TIPIN','DSCC1','BLM','CASP8AP2',
              'USP1','CLSPN','POLA1','CHAF1B','BRIP1','E2F8'],
        'g2m': ['HMGB2','CDK1','NUSAP1','UBE2C','BIRC5','TPX2','TOP2A','NDC80',
               'CKS2','NUF2','CKS1B','MKI67','TMPO','CENPF','TACC3','FAM64A','SMC4',
               'CCNB2','CKAP2L','CKAP2','AURKB','BUB1','KIF11','ANP32E','TUBB4B',
               'GTSE1','KIF20B','HJURP','CDCA3','HN1','CDC20','TTK','CDC25C','KIF2C',
               'RANGAP1','NCAPD2','DLGAP5','CDCA2','CDCA8','ECT2','KIF23','HMMR',
               'AURKA','PSRC1','ANLN','LBR','CKAP5','CENPE','CTCF','NEK2','G2E3',
               'GAS2L3','CBX5','CENPA']
    }
}
try:
    sc.tl.score_genes_cell_cycle(adata, 
        s_genes=cell_cycle_genes['human']['s'],
        g2m_genes=cell_cycle_genes['human']['g2m'])
    print("  Cell cycle scoring: OK")
except Exception as e:
    print(f"  Cell cycle scoring failed: {e}")
    # fallback: 用已有的 Phase/S.Score/G2M.Score
    if 'Phase' in adata.obs.columns:
        print("  使用已有 Phase 列")

# ============================================================
# 3. 批次校正方法 (Python)
# ============================================================
print("\n[3/6] 批次校正方法 (Python)...")

batch_key = 'orig.ident'
batch_key2 = 'Datasers_type'
label_key = 'celltype_L2'

# Combined batch key
adata.obs['_batch_combined'] = adata.obs[batch_key].astype(str) + '_' + adata.obs[batch_key2].astype(str)

results = {}

# 3.0 Uncorrected
print("\n--- Uncorrected (基线) ---")
results['Uncorrected'] = adata.copy()
results['Uncorrected'].write_h5ad(f"{BASE}/results/Uncorrected_raw.h5ad")

# 3.1 Harmony (harmonypy 2.0: Z_corr 为 (n_cells, n_pcs), 不转置)
print("\n--- Harmony ---")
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
adata_h.write_h5ad(f"{BASE}/results/Harmony_raw.h5ad")
del ho; gc.collect()

# 3.2 BBKNN
print("\n--- BBKNN ---")
import bbknn
adata_b = adata.copy()
bbknn.bbknn(adata_b, batch_key=batch_key, n_pcs=50)
sc.tl.umap(adata_b)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_b, resolution=res, key_added=f'leiden_{res}')
adata_b.obsm['X_emb'] = adata_b.obsm['X_pca']  # BBKNN不改embedding, 改graph
results['BBKNN'] = adata_b
adata_b.write_h5ad(f"{BASE}/results/BBKNN_raw.h5ad")
gc.collect()

# 3.3 scVI
print("\n--- scVI ---")
import scvi
scvi.settings.seed = 42
adata_s = adata.copy()
scvi.model.SCVI.setup_anndata(adata_s, batch_key='_batch_combined', layer='counts')
model_s = scvi.model.SCVI(adata_s, n_latent=30, n_layers=2, n_hidden=128)
model_s.train(max_epochs=100, early_stopping=True, early_stopping_patience=15,
              plan_kwargs={'lr': 1e-3})
adata_s.obsm['X_emb'] = model_s.get_latent_representation()
adata_s.obsm['X_scVI'] = adata_s.obsm['X_emb']
sc.pp.neighbors(adata_s, use_rep='X_emb')
sc.tl.umap(adata_s)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_s, resolution=res, key_added=f'leiden_{res}')
results['scVI'] = adata_s
adata_s.write_h5ad(f"{BASE}/results/scVI_raw.h5ad")
model_s.save(f"{BASE}/results/models/scvi/", overwrite=True)
del model_s; gc.collect()

# 3.4 scANVI
print("\n--- scANVI ---")
scvi.settings.seed = 42
adata_a = adata.copy()
# 使用SCVI模型初始化SCANVI (半监督)
model_a = scvi.model.SCANVI.from_scvi_model(
    scvi.model.SCVI.load(f"{BASE}/results/models/scvi/", adata_a),
    unlabeled_category='Unknown',
    labels_key=label_key,
)
model_a.train(max_epochs=50, early_stopping=True, early_stopping_patience=10)
adata_a.obsm['X_emb'] = model_a.get_latent_representation()
adata_a.obsm['X_scANVI'] = adata_a.obsm['X_emb']
sc.pp.neighbors(adata_a, use_rep='X_emb')
sc.tl.umap(adata_a)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_a, resolution=res, key_added=f'leiden_{res}')
results['scANVI'] = adata_a
adata_a.write_h5ad(f"{BASE}/results/scANVI_raw.h5ad")
del model_a; gc.collect()

# 3.5 Scanorama
print("\n--- Scanorama ---")
import scanorama
adata_scan = adata.copy()
batches = adata_scan.obs[batch_key].cat.categories.tolist()
datasets = [adata_scan[adata_scan.obs[batch_key] == b].copy() for b in batches]
# Scanorama 需要 log-normalized 表达矩阵
corrected, _ = scanorama.correct_scanorama(
    [d.layers['log_norm'] for d in datasets],
    genes=adata_scan.var_names.tolist(),
    return_dimred=True
)
# 需要按原始顺序重新组装 (简化: 仅当批次块时使用)
emb = np.zeros((adata_scan.n_obs, corrected[0].shape[1]))
for i, b in enumerate(batches):
    mask = (adata_scan.obs[batch_key] == b).values
    emb[mask] = corrected[i]
adata_scan.obsm['X_emb'] = emb
adata_scan.obsm['X_scanorama'] = emb
sc.pp.neighbors(adata_scan, use_rep='X_emb')
sc.tl.umap(adata_scan)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata_scan, resolution=res, key_added=f'leiden_{res}')
results['Scanorama'] = adata_scan
adata_scan.write_h5ad(f"{BASE}/results/Scanorama_raw.h5ad")
del datasets, corrected; gc.collect()

# ============================================================
# 4. 可视化
# ============================================================
print("\n[4/6] 生成可视化...")
os.makedirs(f"{BASE}/results/figures", exist_ok=True)

n_methods = len(results)
ncol = min(n_methods, 5)
nrow = int(np.ceil(n_methods / ncol))

# UMAP by batch
fig, axes = plt.subplots(nrow, ncol, figsize=(5*ncol, 5*nrow))
axes = np.array(axes).flatten() if n_methods > 1 else [axes]
for i, (name, ar) in enumerate(results.items()):
    sc.pl.umap(ar, color='_batch_combined', ax=axes[i], title=name, show=False,
               legend_loc='none', frameon=False, size=1)
plt.tight_layout()
plt.savefig(f"{BASE}/results/figures/umap_by_batch.png", dpi=150, bbox_inches='tight')
plt.close()

# UMAP by celltype
fig, axes = plt.subplots(nrow, ncol, figsize=(5*ncol, 5*nrow))
axes = np.array(axes).flatten() if n_methods > 1 else [axes]
for i, (name, ar) in enumerate(results.items()):
    sc.pl.umap(ar, color=label_key, ax=axes[i], title=name, show=False,
               legend_loc='none', frameon=False, size=1)
plt.tight_layout()
plt.savefig(f"{BASE}/results/figures/umap_by_celltype.png", dpi=150, bbox_inches='tight')
plt.close()

# 保存所有方法结果
print("  保存各方法结果...")
for name, ar in results.items():
    ar.write_h5ad(f"{BASE}/results/{name}_raw.h5ad")

# ============================================================
# 5. R方法结果合并 (Seurat RPCA, FastMNN)
# ============================================================
print("\n[5/6] 合并R方法结果 (Seurat RPCA, FastMNN)...")
for rmethod in ['SeuratRPCA', 'FastMNN']:
    rpath = f"{BASE}/results/{rmethod}_emb.csv"
    if os.path.exists(rpath):
        print(f"  加载 {rmethod} embedding...")
        emb = pd.read_csv(rpath, index_col=0)
        adata_r = adata.copy()
        # 对齐barcodes
        common = adata_r.obs_names.intersection(emb.index)
        adata_r = adata_r[common].copy()
        emb_aligned = emb.loc[common].values
        adata_r.obsm['X_emb'] = emb_aligned
        sc.pp.neighbors(adata_r, use_rep='X_emb')
        sc.tl.umap(adata_r)
        for res in [0.5, 1.0, 1.5]:
            sc.tl.leiden(adata_r, resolution=res, key_added=f'leiden_{res}')
        results[rmethod] = adata_r
        results[rmethod].write_h5ad(f"{BASE}/results/{rmethod}_raw.h5ad")
    else:
        print(f"  {rmethod}: 结果未找到, 跳过")

# ============================================================
# 6. 评估 (scIB)
# ============================================================
print("\n[6/6] 评估指标计算...")
os.makedirs(f"{BASE}/results", exist_ok=True)

import scib

summary_rows = []

for name, ar in results.items():
    print(f"\n  === 评估 {name} ===")
    try:
        # 确定embedding
        emb_key = 'X_emb' if 'X_emb' in ar.obsm else 'X_pca'
        
        # scIB metrics 单次调用
        res = scib.metrics.metrics(
            ar,
            ar,
            batch_key=batch_key,
            label_key=label_key,
            embed=emb_key,
            cluster_key='leiden_1.0',
            organism='human',
            isolated_labels_asw_=True,
        )
        row = {'method': name}
        if hasattr(res, 'items'):
            for k, v in res.items():
                row[k] = v
        summary_rows.append(row)
        
        # 保存单方法指标
        pd.DataFrame([row]).to_csv(f"{BASE}/results/{name}_metrics.csv", index=False)
        print(f"    batch_correction: {row.get('batch_correction_score', 'N/A')}")
        print(f"    bio_conservation: {row.get('bio_conservation_score', 'N/A')}")
    except Exception as e:
        print(f"    评估失败: {e}")
        import traceback; traceback.print_exc()

# 汇总表
if summary_rows:
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(f"{BASE}/results/summary_metrics.csv", index=False)
    print("\n=== 汇总 ===")
    print(summary.to_string())

    # Overall score = 0.4*batch + 0.6*bio
    if 'batch_correction_score' in summary.columns and 'bio_conservation_score' in summary.columns:
        summary['overall_score'] = 0.4*summary['batch_correction_score'] + 0.6*summary['bio_conservation_score']
        summary = summary.sort_values('overall_score', ascending=False)
        summary.to_csv(f"{BASE}/results/summary_metrics.csv", index=False)
        print("\n=== Overall Score 排名 (0.4 batch + 0.6 bio) ===")
        print(summary[['method', 'batch_correction_score', 'bio_conservation_score', 'overall_score']].to_string())

print("\n=== 全部完成 ===")
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
